#!/usr/bin/env python3
"""ARK master dashboard: a local, read-only progress server.

    python3 tools/dashboard/server.py [--port 8420] [--root PATH]

Then open http://127.0.0.1:8420/

Standard library only. Binds 127.0.0.1. Never writes to the repo. Every data
source is optional: a missing file gives an empty section, a malformed file
gives partial data plus an entry in the "errors" list of /api/state.

Routes
    /                 index.html (+ /app.js, /style.css from this folder)
    /api/state        the summary the page polls (small; ETag / 304 when unchanged)
    /api/experiment?dir=   one experiment in full (checks, metrics, media)
    /api/runs?experiment=  the runs of one experiment group, one row each
    /api/run?dir=     one run with its downsampled metrics.csv charts
    /api/live         the running (else most recent) runs with charts
    /api/doc?path=    raw text of one markdown file under docs/, lab/, handoffs/
    /files/<path>     media under lab/experiments/, lab/samples/, runs/

/api/state is polled every few seconds, so it only carries summaries: runs are
grouped per experiment, large result.json values stay out of it, and every
collector is cached (by file signature and a short time-to-live).

Data sources (all relative to the repo root)
    lab/status.json  docs/STRATEGY.md  docs/DECISIONS.md  docs/adr/*.md
    docs/reviews/*.md  lab/LOG.md  handoffs/CURRENT.md
    lab/experiments/exp-*/{README.md,result*.json,media/}
    runs/*/{progress.json,metrics.csv}  lab/tests.json  lab/samples/  git log
"""
from __future__ import annotations

import argparse
import csv
import errno
import hashlib
import json
import math
import os
import re
import statistics
import subprocess
import sys
import threading
import time
from datetime import datetime
from email.utils import formatdate
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path, PurePosixPath
from urllib.parse import parse_qs, quote, unquote, urlsplit

DASH_DIR = Path(__file__).resolve().parent
DEFAULT_ROOT = DASH_DIR.parents[1]

STATIC = {
    "/": ("index.html", "text/html; charset=utf-8"),
    "/index.html": ("index.html", "text/html; charset=utf-8"),
    "/app.js": ("app.js", "text/javascript; charset=utf-8"),
    "/style.css": ("style.css", "text/css; charset=utf-8"),
}
MEDIA_TYPES = {
    ".png": "image/png", ".gif": "image/gif", ".jpg": "image/jpeg",
    ".jpeg": "image/jpeg", ".webp": "image/webp", ".svg": "image/svg+xml",
    ".mp4": "video/mp4", ".webm": "video/webm",
}
VIDEO_EXTS = {".mp4", ".webm"}
MEDIA_DIRS = (("lab", "experiments"), ("lab", "samples"), ("runs",))
DOC_DIRS = (("docs",), ("lab",), ("handoffs",))
DOC_ROOT_FILES = {"README.md", "CLAUDE.md"}

STATUS_STALE_S = 2 * 3600      # lab/status.json older than this is flagged
RUN_STALE_S = 10 * 60          # a "running" run silent for this long is flagged
MAX_TEXT = 4 * 1024 * 1024     # largest text/JSON file read in full
MAX_LOG_ENTRIES = 200
MAX_DETAILED_RUNS = 8          # runs sent with charts by /api/live
MAX_GROUP_RUNS = 2000          # rows sent by /api/runs for one experiment group
MAX_SAMPLES = 300
NESTED_PREVIEW = 6000          # characters of a nested result.json value sent to the page
FAILED_STATUSES = ("failed", "error", "crashed")
CHART_COLS = 6
CHART_POINTS = 500
# Charted first when present: the invariant (ledger error), then structure, then energy.
PREFERRED_COLS = ["ledger_error", "n_bonds", "n_molecules", "largest_molecule",
                  "entropy_prod", "U", "e_total", "e_in", "e_out", "e_dissipated",
                  "e_stored", "n_atoms"]
LAST_COLS = ("time", "steps_per_sec")      # a straight line against step; charted last
STATE_TTL_S = 1.0
GIT_TTL_S = 10.0
# How long each part of /api/state is reused before its files are looked at again.
TTL = {"status": 1.0, "runs": 2.0, "experiments": 4.0, "samples": 10.0, "tests": 4.0,
       "decisions": 8.0, "strategy": 4.0, "reviews": 8.0, "docs": 15.0, "handoff": 4.0,
       "log": 4.0}

CSP_PAGE = ("default-src 'none'; script-src 'self'; style-src 'self' 'unsafe-inline'; "
            "img-src 'self' data:; media-src 'self'; connect-src 'self'; "
            "base-uri 'none'; form-action 'none'; frame-ancestors 'none'")
CSP_FILE = "default-src 'none'; style-src 'unsafe-inline'; sandbox"


# --------------------------------------------------------------------------
# small helpers

def parse_ts(value):
    """ISO time (or epoch number) -> epoch seconds, or None. Naive = local time."""
    if isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        if not math.isfinite(value) or value <= 0:
            return None
        return float(value) / 1000.0 if value > 1e11 else float(value)
    if not isinstance(value, str):
        return None
    text = value.strip()
    if text[-1:] in ("Z", "z"):
        text = text[:-1] + "+00:00"
    try:
        return datetime.fromisoformat(text).timestamp()
    except (ValueError, OverflowError, OSError):
        return None


def clean(obj, depth=0):
    """Make any parsed JSON safe to re-serialise for a browser (no NaN/Infinity)."""
    if obj is None or isinstance(obj, (bool, int, str)):
        return obj
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else str(obj)
    if depth > 12:
        return "…"
    if isinstance(obj, dict):
        return {str(k): clean(v, depth + 1) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v, depth + 1) for v in obj]
    return str(obj)


def as_str(value, default=""):
    if value is None:
        return default
    if isinstance(value, str):
        return value
    if isinstance(value, float) and not math.isfinite(value):
        return str(value)
    if isinstance(value, (int, float, bool)):
        return str(value)
    return default


def as_num(value):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    return value if math.isfinite(value) else None


def as_list(value):
    return value if isinstance(value, list) else []


def as_dict(value):
    return value if isinstance(value, dict) else {}


def str_list(value, limit=200):
    return [as_str(v) for v in as_list(value)[:limit] if isinstance(v, (str, int, float))]


def media_kind(path):
    return "video" if Path(path).suffix.lower() in VIDEO_EXTS else "image"


def file_url(rel, ts=None):
    url = "/files/" + quote(rel)
    return url + ("?v=%d" % int(ts) if ts else "")


class Reader:
    """Forgiving, cached file access under one root. Never raises."""

    def __init__(self, root):
        self.root = Path(root).resolve()
        self._json = {}      # path -> {"sig", "value", "err"}
        self._csv = {}       # path -> {"sig", "value", "at", "cost"}
        self._derived = {}   # key -> {"sig", "value", "errors", "at"}

    def rel(self, path):
        try:
            return Path(path).relative_to(self.root).as_posix()
        except ValueError:
            return str(path)

    def stat(self, path):
        try:
            st = path.stat()
        except OSError:
            return None
        return st

    def derived(self, key, paths, build, errors, ttl=None):
        """A value computed from files, rebuilt only when one of them changes
        (mtime or size) or `ttl` seconds have passed. `build(errors)` makes it."""
        sig = []
        for p in paths:
            st = self.stat(p)
            sig.append((st.st_mtime_ns, st.st_size) if st else None)
        sig = tuple(sig)
        now = time.time()
        entry = self._derived.get(key)
        if entry is None or entry["sig"] != sig or (ttl is not None and now - entry["at"] >= ttl):
            own = []
            entry = {"sig": sig, "value": build(own), "errors": own, "at": now}
            if len(self._derived) > 5000:
                self._derived.clear()
            self._derived[key] = entry
        errors.extend(entry["errors"])
        return entry["value"]

    def head(self, path, size=4096):
        """The first bytes of a file as text; '' if it cannot be read."""
        try:
            with open(path, "rb") as fh:
                return fh.read(size).decode("utf-8", errors="replace")
        except OSError:
            return ""

    def text(self, path, errors, limit=MAX_TEXT):
        """File contents as str, None if absent. Unreadable -> error + None."""
        try:
            if not path.is_file():
                return None
            with open(path, "rb") as fh:
                data = fh.read(limit + 1)
        except OSError as exc:
            errors.append("%s: cannot read (%s)" % (self.rel(path), exc.strerror or exc))
            return None
        if len(data) > limit:
            errors.append("%s: larger than %d MB, truncated" % (self.rel(path), limit >> 20))
            data = data[:limit]
        return data.decode("utf-8", errors="replace")

    def json(self, path, errors):
        """Parsed JSON, None if absent. On a parse failure the last good copy is
        returned (a writer may be mid-write); the failure is reported once the
        file has been broken for more than a few seconds."""
        st = self.stat(path)
        if st is None:
            self._json.pop(path, None)
            return None
        sig = (st.st_mtime_ns, st.st_size)
        entry = self._json.get(path)
        if entry is None or entry["sig"] != sig:
            previous = entry["value"] if entry else None
            raw = self.text(path, errors)
            if raw is None:
                return previous
            try:
                entry = {"sig": sig, "value": json.loads(raw), "err": None}
            except (ValueError, RecursionError) as exc:
                entry = {"sig": sig, "value": previous,
                         "err": "%s: invalid JSON (%s)" % (self.rel(path), exc)}
            if len(self._json) > 20000:
                self._json.clear()
            self._json[path] = entry
        if entry["err"] and time.time() - st.st_mtime > 5:
            suffix = "; showing last good copy" if entry["value"] is not None else ""
            errors.append(entry["err"] + suffix)
        return entry["value"]

    def metrics(self, path, errors):
        """Downsampled numeric columns of a metrics.csv, None if absent."""
        st = self.stat(path)
        if st is None:
            self._csv.pop(path, None)
            return None
        sig = (st.st_mtime_ns, st.st_size)
        entry = self._csv.get(path)
        now = time.time()
        if entry and (entry["sig"] == sig or now - entry["at"] < 10 * entry["cost"]):
            return entry["value"]     # unchanged, or too costly to re-parse yet
        started = time.time()
        try:
            value = load_metrics(path)
        except (OSError, csv.Error, ValueError) as exc:
            errors.append("%s: cannot parse (%s)" % (self.rel(path), exc))
            value = entry["value"] if entry else None
        if len(self._csv) > 2000:
            self._csv.clear()
        self._csv[path] = {"sig": sig, "value": value, "at": now,
                           "cost": time.time() - started}
        return value


def to_float(cell):
    try:
        value = float(cell)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def load_metrics(path):
    """Read a metrics.csv (header row, first column = step) in one streaming
    pass with bounded memory, keeping an evenly spaced sample of the rows."""
    with open(path, "rb") as fh:
        fh.seek(0, os.SEEK_END)
        size = fh.tell()
        complete = True
        if size:
            fh.seek(-1, os.SEEK_END)
            complete = fh.read(1) in (b"\n", b"\r")
    kept, last, stride, total = [], None, 1, 0
    with open(path, "r", encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader, None)
        if not header:
            return {"x_name": "step", "x": [], "columns": [], "series": {}, "rows": 0,
                    "omitted": []}
        for row in reader:
            if not row:
                continue
            if total % stride == 0:
                kept.append(row)
                if len(kept) > 2 * CHART_POINTS:
                    kept = kept[::2]
                    stride *= 2
            last = row
            total += 1
    if last is not None and kept and kept[-1] is not last:
        kept.append(last)
    if not complete and kept and time.time() - os.path.getmtime(path) < 30:
        kept.pop()                  # final line is probably still being written
        total -= 1
    if len(kept) > CHART_POINTS:    # even pick that keeps the first and last row
        n = len(kept)
        idx = sorted({round(i * (n - 1) / (CHART_POINTS - 1)) for i in range(CHART_POINTS)})
        kept = [kept[i] for i in idx]

    names = [h.strip() for h in header]
    rows = [(to_float(r[0]), r) for r in kept if r]
    rows = [(x, r) for x, r in rows if x is not None]
    xs = [x for x, _ in rows]
    numeric = []
    for col in range(1, len(names)):
        good = bad = 0
        for _, r in rows:
            cell = r[col].strip() if col < len(r) else ""
            if cell == "":
                continue
            if to_float(cell) is None and cell.lower() not in ("nan", "inf", "-inf"):
                bad += 1
            else:
                good += 1
        if good and not bad and names[col]:
            numeric.append(col)
    rank = {name: i for i, name in enumerate(PREFERRED_COLS)}
    numeric.sort(key=lambda c: (rank.get(names[c], len(rank) + (names[c] in LAST_COLS)), c))
    chosen = numeric[:CHART_COLS]
    series = {}
    for col in chosen:
        values = []
        for _, r in rows:
            v = to_float(r[col]) if col < len(r) else None
            values.append(float("%.7g" % v) if v is not None else None)
        series[names[col]] = values
    return {"x_name": names[0] or "step", "x": xs,
            "columns": [names[c] for c in chosen], "series": series,
            "rows": max(total, 0), "omitted": [names[c] for c in numeric[CHART_COLS:]]}


# --------------------------------------------------------------------------
# collectors: one per data source. Each returns plain JSON-able data.

def collect_status(rd, errors, now):
    path = rd.root / "lab" / "status.json"
    raw = rd.json(path, errors)
    if raw is None:
        return None
    if not isinstance(raw, dict):
        errors.append("lab/status.json: expected a JSON object")
        raw = {}
    st = rd.stat(path)
    updated_ts = parse_ts(raw.get("updated"))
    if raw.get("updated") is not None and updated_ts is None:
        errors.append("lab/status.json: cannot parse \"updated\" time %r" % (raw.get("updated"),))
    ref_ts = updated_ts if updated_ts is not None else (st.st_mtime if st else None)
    milestones = []
    for m in as_list(raw.get("milestones"))[:60]:
        if isinstance(m, dict):
            milestones.append({"id": as_str(m.get("id")), "name": as_str(m.get("name")),
                               "status": as_str(m.get("status"), "todo").lower(),
                               "note": as_str(m.get("note"))})
    return {
        "updated": as_str(raw.get("updated")),
        "updated_ts": ref_ts,
        "updated_from_mtime": updated_ts is None,
        "stale": bool(ref_ts is not None and now - ref_ts > STATUS_STALE_S),
        "current_focus": as_str(raw.get("current_focus")),
        "milestones": milestones,
        "next_steps": str_list(raw.get("next_steps")),
        "alerts": str_list(raw.get("alerts")),
    }


DECISION_LINE = re.compile(
    r"^\s*[-*+]\s*\[([^\]]+)\]\(([^)\s]+)\)\s*"
    r"(?:[—–-]+\s*(\d{4}-\d{2}-\d{2})\s*)?(?:[—–-]+\s*)?(.*?)\s*$")


def norm_rel(base_parts, link):
    """Resolve a markdown link relative to a folder; None if it leaves the root."""
    link = link.split("#", 1)[0].split("?", 1)[0]
    if not link or re.match(r"^[a-zA-Z][a-zA-Z0-9+.-]*:", link):
        return None
    parts = [] if link.startswith("/") else list(base_parts)
    for seg in unquote(link).split("/"):
        if seg in ("", "."):
            continue
        if seg == "..":
            if not parts:
                return None
            parts.pop()
        else:
            parts.append(seg)
    return "/".join(parts) if parts else None


def collect_decisions(rd, errors):
    text = rd.text(rd.root / "docs" / "DECISIONS.md", errors)
    items, seen = [], set()
    for line in (text or "").splitlines():
        m = DECISION_LINE.match(line)
        if not m:
            continue
        path = norm_rel(["docs"], m.group(2))
        if path:
            seen.add(path)
        items.append({"id": m.group(1).strip(), "path": path, "date": m.group(3) or "",
                      "summary": m.group(4).strip(), "indexed": True,
                      "exists": bool(path and (rd.root / path).is_file())})
    adr_dir = rd.root / "docs" / "adr"
    try:
        files = sorted(p for p in adr_dir.glob("*.md") if p.is_file())
    except OSError:
        files = []
    for p in files[:500]:
        rel = rd.rel(p)
        if rel in seen:
            continue
        head = ""
        try:
            with open(p, "rb") as fh:
                head = fh.read(1500).decode("utf-8", errors="replace")
        except OSError:
            pass
        title = re.search(r"^#\s+(.+)$", head, re.M)
        date = re.search(r"Date:\s*(\d{4}-\d{2}-\d{2})", head)
        title = title.group(1).strip() if title else p.stem
        num = re.match(r"(\d+)", p.stem)
        ident = "ADR-" + num.group(1) if num else p.stem
        summary = re.sub(r"^ADR[- ]?\d+\s*[:—–-]\s*", "", title)
        items.append({"id": ident, "path": rel, "date": date.group(1) if date else "",
                      "summary": summary, "indexed": False, "exists": True})
    return {"present": text is not None, "items": items}


LOG_HEAD = re.compile(
    r"^##\s+(\d{4}-\d{2}-\d{2})(?:[ T]+(\d{1,2}:\d{2})(?::\d{2})?)?"
    r"(?:\s+[A-Z]{2,5}(?=\s+[—–-]\s|\s*$))?"          # a time-zone word such as EST
    r"\s*(?:[—–:-]+\s*)?(.*?)\s*$")


def collect_log(rd, errors):
    text = rd.text(rd.root / "lab" / "LOG.md", errors)
    if text is None:
        return None
    entries, current, fenced = [], None, False
    for line in text.splitlines():
        if line.lstrip().startswith("```"):
            fenced = not fenced
        if not fenced and line.startswith("## "):
            m = LOG_HEAD.match(line)
            current = {"date": m.group(1) if m else "", "time": (m.group(2) or "") if m else "",
                       "title": (m.group(3) if m else line[3:].strip()), "lines": []}
            entries.append(current)
        elif current is not None:
            current["lines"].append(line)
    for i, e in enumerate(entries):
        e["body"] = "\n".join(e.pop("lines")).strip()
        e["_i"] = i
    if entries and all(e["date"] for e in entries):
        entries.sort(key=lambda e: (e["date"], e["time"].zfill(5), e["_i"]), reverse=True)
    else:
        entries.reverse()       # append-only file: later means newer
    for e in entries:
        del e["_i"]
    return {"total": len(entries), "entries": entries[:MAX_LOG_ENTRIES]}


def collect_handoff(rd, errors):
    path = rd.root / "handoffs" / "CURRENT.md"
    text = rd.text(path, errors)
    if text is None:
        return None
    st = rd.stat(path)
    return {"path": "handoffs/CURRENT.md", "text": text, "ts": st.st_mtime if st else None}


EXP_ID = re.compile(r"(exp-\d+[a-z]?)")
RESULT_SEC = re.compile(r"^#{2,3}[ \t]+(Result\b[^\n]*)\n(.*?)(?=^#{1,3}[ \t]|\Z)", re.M | re.S)
RESULT_NOISE = re.compile(r"Result|Part\s+\w+|EST|UTC|[\d\s:()—–,.-]")
PREREG_LINE = re.compile(r"Preregistered:\s*(\d{4}-\d{2}-\d{2}(?:[ T]\d{1,2}:\d{2})?)")
# result.json keys that are shown in their own place, not in the facts/data tables
RESULT_KNOWN = {"id", "experiment", "title", "status", "summary", "checks", "predictions",
                "hypotheses", "media", "metrics", "pass"}


def norm_checks(value):
    """Checks as a list of {name, pass, detail}. Accepts the list form
    [{name, pass, detail}] and the mapping form {name: {pass, detail}}."""
    out = []
    if isinstance(value, list):
        for c in value[:500]:
            if isinstance(c, dict):
                out.append({"name": as_str(c.get("name")), "pass": c.get("pass") is True,
                            "detail": as_str(c.get("detail"))})
    elif isinstance(value, dict):
        for k, v in list(value.items())[:500]:
            if isinstance(v, dict) and isinstance(v.get("pass"), bool):
                out.append({"name": as_str(k), "pass": v["pass"], "detail": as_str(v.get("detail"))})
            elif isinstance(v, bool):
                out.append({"name": as_str(k), "pass": v, "detail": ""})
    return out


def norm_predictions(*values):
    """Predictions / hypotheses as {name, held (true, false or null), detail}."""
    out = []
    for value in values:
        if isinstance(value, list):
            items = [(as_str(p.get("name")), p) for p in value[:200] if isinstance(p, dict)]
        elif isinstance(value, dict):       # {name: {held, ...}} or {name: true}
            items = [(as_str(k), v if isinstance(v, dict) else {"held": v})
                     for k, v in list(value.items())[:200] if isinstance(v, (dict, bool))]
        else:
            continue
        for name, p in items:
            held = p.get("held") if isinstance(p.get("held"), bool) else None
            detail = as_str(p.get("detail"))
            if p.get("rule") and isinstance(p.get("rule"), str):
                name = "%s: %s" % (name, p["rule"]) if name else p["rule"]
            if not detail:
                bits = ["%s %s" % (k, fmt_scalar(v)) for k, v in p.items()
                        if k not in ("name", "held", "rule", "detail")
                        and isinstance(v, (int, float, str)) and not isinstance(v, bool)]
                detail = ", ".join(bits[:8])
            out.append({"name": name, "held": held, "detail": detail})
    return out


def fmt_scalar(v):
    if isinstance(v, float):
        return "%.6g" % v
    return as_str(v)


def data_rows(mapping):
    """A result.json mapping as table rows. Scalars are sent whole; a nested
    value is sent as the start of its JSON text plus its full size, so a
    megabyte of per-run data never reaches the page."""
    rows = []
    for k, v in list(mapping.items())[:500]:
        if v is None or isinstance(v, (bool, int, float, str)):
            rows.append({"key": as_str(k), "value": v if not isinstance(v, str) else v[:NESTED_PREVIEW]})
            continue
        try:
            text = json.dumps(clean(v), ensure_ascii=False, separators=(", ", ": "))
        except (TypeError, ValueError):
            text = str(v)
        n = len(v) if isinstance(v, (list, dict)) else None
        rows.append({"key": as_str(k), "nested": "list" if isinstance(v, list) else "object",
                     "count": n, "size": len(text), "preview": text[:NESTED_PREVIEW]})
    return rows


def media_item(rd, d, rel_dir, item):
    """One media entry of an experiment. `item` is relative to the experiment
    folder or to its media/ subfolder."""
    parts = PurePosixPath(item).parts
    ok = (not item.startswith("/") and ".." not in parts
          and Path(item).suffix.lower() in MEDIA_TYPES)
    found, st = None, None
    if ok:
        for cand in (parts, ("media",) + parts):
            full = d.joinpath(*cand)
            st = rd.stat(full)
            if st and full.is_file():
                found = cand
                break
    rel = rel_dir + "/" + "/".join(found or parts)
    return {"name": item, "path": rel, "kind": media_kind(item), "exists": bool(found),
            "ts": st.st_mtime if found else None,
            "url": file_url(rel, st.st_mtime) if found else None, "source": d.name}


def build_experiment(rd, d, errors):
    """Everything known about one experiment folder (the /api/experiment body)."""
    rel_dir = rd.rel(d)
    readme = d / "README.md"
    has_readme = readme.is_file()
    head = rd.text(readme, errors, limit=256 * 1024) if has_readme else ""
    head = head or ""
    m = re.search(r"^#\s+(.+)$", head, re.M)
    readme_title = m.group(1).strip() if m else ""
    result_lines = []
    for heading, body in RESULT_SEC.findall(head)[:8]:
        heading = heading.strip()
        if len(RESULT_NOISE.sub("", heading)) < 8:      # "Result (2026-12-19)": say what it was
            para = []
            for line in body.strip().splitlines():
                if not line.strip() or line.lstrip().startswith(("|", "#", "```")):
                    break
                if para and re.match(r"[-*+]\s", line):
                    break                               # the next bullet: keep only the first
                para.append(line.strip())
            text = re.sub(r"^[-*+]\s+", "", " ".join(para))
            if not text or text.startswith("(pending") or text.startswith("Link result.json"):
                continue                                # the template's placeholder
            heading = "%s: %s" % (heading, text if len(text) <= 600 else text[:600].rstrip() + "…")
        result_lines.append(heading)
    prereg = PREREG_LINE.search(head)
    num = EXP_ID.match(d.name)
    dir_id = num.group(1) if num else d.name

    try:
        files = sorted(p for p in d.glob("result*.json") if p.is_file())
    except OSError:
        files = []
    files.sort(key=lambda p: (p.name != "result.json", p.name))
    results, seen_media, media = [], set(), []
    ts = [st.st_mtime for st in [rd.stat(readme)] if st]
    result_error = False
    for f in files[:12]:
        raw = rd.json(f, errors)
        st = rd.stat(f)
        if st:
            ts.append(st.st_mtime)
        if not isinstance(raw, dict):
            if raw is not None:
                errors.append("%s/%s: expected a JSON object" % (rel_dir, f.name))
            result_error = result_error or f.name == "result.json"
            results.append({"file": f.name, "status": "unreadable", "title": "", "summary": "",
                            "id": "", "facts": [], "checks": [], "predictions": [], "data": [],
                            "media": [], "ts": st.st_mtime if st else None})
            continue
        status = as_str(raw.get("status")).lower()
        if not status:
            status = ("passed" if raw["pass"] else "failed") if isinstance(raw.get("pass"), bool) \
                else "analysed"
        facts = [[as_str(k), v if not isinstance(v, str) else v[:400]]
                 for k, v in raw.items()
                 if k not in RESULT_KNOWN and (v is None or isinstance(v, (bool, int, float, str)))]
        nested = {k: v for k, v in raw.items()
                  if k not in RESULT_KNOWN and isinstance(v, (list, dict))}
        data = data_rows(as_dict(raw.get("metrics"))) + data_rows(nested)
        own_media = []
        for item in as_list(raw.get("media"))[:300]:
            if not isinstance(item, str) or not item:
                continue
            mi = media_item(rd, d, rel_dir, item)
            own_media.append(mi)
            if mi["path"] not in seen_media:
                seen_media.add(mi["path"])
                media.append(mi)
        results.append({
            "file": f.name, "status": status, "ts": st.st_mtime if st else None,
            "id": as_str(raw.get("id")) or as_str(raw.get("experiment")),
            "title": as_str(raw.get("title")), "summary": as_str(raw.get("summary")),
            "facts": facts[:60], "checks": norm_checks(raw.get("checks")),
            "predictions": norm_predictions(raw.get("predictions"), raw.get("hypotheses")),
            "data": data, "media": [m["path"] for m in own_media],
        })
    # media files in media/ that no result file lists
    try:
        extra = sorted(p for p in (d / "media").rglob("*")
                       if p.suffix.lower() in MEDIA_TYPES and not p.name.startswith("."))[:400]
    except OSError:
        extra = []
    for p in extra:
        rel = rd.rel(p)
        st = rd.stat(p)
        if rel in seen_media or st is None or not p.is_file():
            continue
        seen_media.add(rel)
        media.append({"name": rel[len(rel_dir) + 1:], "path": rel, "kind": media_kind(p.name),
                      "exists": True, "ts": st.st_mtime, "url": file_url(rel, st.st_mtime),
                      "source": d.name})

    good = [r for r in results if r["status"] != "unreadable"]
    primary = next((r for r in good if r["file"] == "result.json"), None)
    if primary is None and good:
        primary = max(good, key=lambda r: r["ts"] or 0)     # e.g. result-partA1.json
    title = (primary or {}).get("title") or readme_title
    title = re.sub(r"^exp-\d+[a-z]?\s*[:—–-]\s*", "", title)
    checks = (primary or {}).get("checks") or []
    preds = (primary or {}).get("predictions") or []
    track = spec = ""
    for k, v in (primary or {}).get("facts") or []:
        if k == "track":
            track = as_str(v)
        elif k == "spec_version":
            spec = as_str(v)
    return {
        "dir": d.name,
        "id": ((primary or {}).get("id") if primary and primary["file"] == "result.json" else "")
              or dir_id,
        "title": title,
        "status": (primary["status"] if primary else
                   "unreadable" if result_error else
                   "preregistered" if has_readme else "no files yet"),
        "summary": (primary or {}).get("summary") or "",
        "result_lines": result_lines,
        "preregistered": prereg.group(1) if prereg else "",
        "track": track, "spec_version": spec,
        "checks_pass": sum(1 for c in checks if c["pass"]), "checks_total": len(checks),
        "pred_held": sum(1 for p in preds if p["held"] is True),
        "pred_total": sum(1 for p in preds if p["held"] is not None),
        "media": media, "results": results,
        "readme": (rel_dir + "/README.md") if has_readme else None,
        "has_result": bool(results), "result_error": result_error,
        "ts": max(ts) if ts else None,
    }


EXP_LEAN = ("dir", "id", "title", "status", "summary", "result_lines", "preregistered", "track",
            "spec_version", "checks_pass", "checks_total", "pred_held", "pred_total", "readme",
            "has_result", "result_error", "ts")


def collect_experiments(rd, errors):
    """Full records for every lab/experiments/exp-*/ folder. Each one is cached
    until its README, a result file or its list of media files changes, so the
    large result.json files are parsed and summarised once, not on every poll."""
    base = rd.root / "lab" / "experiments"
    try:
        dirs = sorted(p for p in base.glob("exp-*") if p.is_dir())
    except OSError:
        dirs = []
    out = []
    for d in dirs[:500]:
        try:
            files = sorted(p for p in d.glob("result*.json"))
        except OSError:
            files = []
        # The folder and media/ are in the signature so new media files are noticed.
        out.append(rd.derived(("exp", d.name), [d, d / "README.md", d / "media"] + files,
                              lambda errs, d=d: build_experiment(rd, d, errs), errors))
    return out


def lean_experiment(exp):
    row = {k: exp[k] for k in EXP_LEAN}
    row["media_count"] = sum(1 for m in exp["media"] if m["exists"])
    row["result_files"] = [r["file"] for r in exp["results"]]
    return row


def collect_samples(rd, errors, experiments):
    items, seen = [], set()
    for exp in experiments:
        for m in exp["media"]:
            if m["exists"] and m["path"] not in seen:
                seen.add(m["path"])
                items.append({k: m[k] for k in ("name", "path", "kind", "ts", "url", "source")})
    base = rd.root / "lab" / "samples"
    count = 0
    try:
        for dirpath, dirnames, filenames in os.walk(str(base)):
            dirnames[:] = sorted(n for n in dirnames if not n.startswith("."))
            for name in sorted(filenames):
                if name.startswith(".") or Path(name).suffix.lower() not in MEDIA_TYPES:
                    continue
                full = Path(dirpath) / name
                rel = rd.rel(full)
                st = rd.stat(full)
                if st is None or rel in seen:
                    continue
                seen.add(rel)
                items.append({"name": rel[len("lab/samples/"):], "path": rel,
                              "kind": media_kind(name), "ts": st.st_mtime,
                              "url": file_url(rel, st.st_mtime), "source": "lab/samples"})
                count += 1
                if count >= 2000:
                    raise StopIteration
    except StopIteration:
        pass
    except OSError as exc:
        errors.append("lab/samples: cannot list (%s)" % exc)
    items.sort(key=lambda it: it["ts"] or 0, reverse=True)
    sources = {}
    for it in items:
        sources[it["source"]] = sources.get(it["source"], 0) + 1
    return {"total": len(items), "items": items[:MAX_SAMPLES], "sources": sources,
            "videos": sum(1 for it in items if it["kind"] == "video")}


def run_record(rd, name, ppath, st, errors, now):
    """One run from its progress.json, or None if there is no usable file."""
    raw = rd.json(ppath, errors)
    if raw is None:
        return None
    if not isinstance(raw, dict):
        errors.append("runs/%s/progress.json: expected a JSON object" % name)
        return None
    status = as_str(raw.get("status"), "unknown").lower() or "unknown"
    step, total = as_num(raw.get("step")), as_num(raw.get("total_steps"))
    sps = as_num(raw.get("steps_per_sec"))
    started_ts = parse_ts(raw.get("started"))
    updated_ts = parse_ts(raw.get("updated"))
    if updated_ts is None and st:
        updated_ts = st.st_mtime
    frac = None
    if step is not None and total and total > 0:
        frac = max(0.0, min(1.0, step / total))
    stale = bool(status == "running" and updated_ts is not None
                 and now - updated_ts > RUN_STALE_S)
    eta_s = None
    if status == "running" and not stale and step is not None and total and total > step:
        rate = sps
        if not rate and started_ts and updated_ts and updated_ts > started_ts and step > 0:
            rate = step / (updated_ts - started_ts)
        if rate and rate > 0:
            eta_s = (total - step) / rate
    latest_raw = as_dict(raw.get("latest"))
    latest = [[as_str(k), v if isinstance(v, (int, float, str, bool)) else None]
              for k, v in list(latest_raw.items())[:40]]
    ledger = as_num(latest_raw.get("ledger_error"))
    return {
        "dir": name, "run_id": as_str(raw.get("run_id")) or name,
        "experiment": as_str(raw.get("experiment")), "status": status,
        "step": step, "total_steps": total, "frac": frac,
        "started_ts": started_ts, "updated_ts": updated_ts, "stale": stale,
        "atoms": as_num(raw.get("atoms")), "steps_per_sec": sps, "eta_s": eta_s,
        "ledger_error": abs(ledger) if ledger is not None else None,
        "latest": latest,
    }


class RunScanner:
    """One record per runs/*/progress.json, kept cheap for hundreds of runs.

    Only progress.json is ever read (a few hundred bytes); the large files next
    to it are never opened. Each scan lists runs/ once. Runs that are running,
    or have no progress.json yet, are looked at every time. Runs already known
    to have ended are looked at again only on a full sweep every FULL_EVERY_S
    seconds, because their progress.json no longer changes."""

    FULL_EVERY_S = 30.0

    def __init__(self, rd):
        self.rd = rd
        self._known = {}        # run folder name -> (signature, record or None, errors)
        self._full_at = 0.0

    def scan(self, errors, now):
        rd, base = self.rd, self.rd.root / "runs"
        try:
            with os.scandir(str(base)) as it:
                names = [e.name for e in it if not e.name.startswith(".") and e.is_dir()]
        except OSError:
            names = []
        full = now - self._full_at >= self.FULL_EVERY_S
        if full:
            self._full_at = now
        known, runs = {}, []
        for name in names:
            hit = self._known.get(name)
            settled = hit is not None and hit[1] is not None and hit[1]["status"] != "running"
            if not (settled and not full):
                ppath = base / name / "progress.json"
                st = rd.stat(ppath)
                sig = (st.st_mtime_ns, st.st_size) if st else None
                if not (settled and hit[0] == sig):
                    own = []
                    hit = (sig, run_record(rd, name, ppath, st, own, now) if st else None, own)
            known[name] = hit
            errors.extend(hit[2])
            if hit[1] is not None:
                runs.append(hit[1])
        self._known = known     # folders that were removed drop out here
        order = {"running": 0, "failed": 1, "error": 1, "crashed": 1}
        runs.sort(key=lambda r: (order.get(r["status"], 2), -(r["updated_ts"] or 0), r["dir"]))
        return runs


NO_GROUP = "(no experiment)"


def summarize_runs(runs, experiments):
    """The part of /api/state about runs: totals and one row per experiment
    group (runs done / total, speed, worst ledger error), never one row per run."""
    counts, groups = {}, {}
    for r in runs:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
        groups.setdefault(r["experiment"] or NO_GROUP, []).append(r)
    ids = sorted(((e["id"], e) for e in experiments), key=lambda p: -len(p[0]))
    out = []
    for name, rs in groups.items():
        running = [r for r in rs if r["status"] == "running"]
        speeds = [r["steps_per_sec"] for r in (running or rs) if r["steps_per_sec"]]
        steps = [r for r in rs if r["step"] is not None and r["total_steps"]]
        total_steps = sum(r["total_steps"] for r in steps)
        ledgers = [r["ledger_error"] for r in rs if r["ledger_error"] is not None]
        etas = [r["eta_s"] for r in running if r["eta_s"] is not None]
        atoms = [r["atoms"] for r in rs if r["atoms"] is not None]
        exp = next((e for i, e in ids if name == i or name.startswith(i + "-")), None)
        out.append({
            "experiment": name,
            "exp_dir": exp["dir"] if exp else None, "exp_title": exp["title"] if exp else "",
            "total": len(rs),
            "done": sum(1 for r in rs if r["status"] == "done"),
            "running": len(running),
            "failed": sum(1 for r in rs if r["status"] in FAILED_STATUSES),
            "stale": sum(1 for r in rs if r["stale"]),
            "frac": (sum(min(r["step"], r["total_steps"]) for r in steps) / total_steps)
                    if total_steps else None,
            "steps_per_sec": statistics.median(speeds) if speeds else None,
            "ledger_error_max": max(ledgers) if ledgers else None,
            "ledger_checked": len(ledgers),
            "atoms_min": min(atoms) if atoms else None, "atoms_max": max(atoms) if atoms else None,
            "started_ts": min((r["started_ts"] for r in rs if r["started_ts"]), default=None),
            "updated_ts": max((r["updated_ts"] for r in rs if r["updated_ts"]), default=None),
            "eta_s": max(etas) if etas else None,       # stalled runs have no estimate
        })
    out.sort(key=lambda g: (0 if g["running"] else 1, -(g["updated_ts"] or 0), g["experiment"]))
    bad = [r for r in runs if r["status"] in FAILED_STATUSES or r["stale"]]
    return {"total": len(runs), "counts": counts, "stale": sum(r["stale"] for r in runs),
            "failed": sum(1 for r in runs if r["status"] in FAILED_STATUSES),
            "groups": out,
            "problems": [{"dir": r["dir"], "experiment": r["experiment"], "status": r["status"],
                          "stale": r["stale"], "updated_ts": r["updated_ts"]} for r in bad[:20]],
            "last_updated_ts": max((r["updated_ts"] for r in runs if r["updated_ts"]),
                                   default=None)}


QUEUE_HEAD = re.compile(r"queue", re.I)
ORDERED = re.compile(r"^(\d{1,3})[.)]\s+(.*)$")
BOLD_LEAD = re.compile(r"^\*\*(.+?)\*\*\s*(.*)$", re.S)
STRUCK_LEAD = re.compile(r"^~~(.+?)~~\s*(.*)$", re.S)


def collect_strategy(rd, errors):
    """docs/STRATEGY.md: the ranked queue as separate items, plus the headings."""
    path = rd.root / "docs" / "STRATEGY.md"
    text = rd.text(path, errors)
    if text is None:
        return None
    st = rd.stat(path)
    sections, current, fenced = [], None, False
    for line in text.splitlines():
        if line.lstrip().startswith("```"):
            fenced = not fenced
        if not fenced and line.startswith("## "):
            current = {"title": line[3:].strip(), "lines": []}
            sections.append(current)
        elif current is not None:
            current["lines"].append(line)
    queue, queue_title = [], ""
    sec = next((s for s in sections if QUEUE_HEAD.search(s["title"])), None)
    if sec:
        queue_title = sec["title"]
        item = None
        for line in sec["lines"]:
            m = ORDERED.match(line)
            if m:
                item = {"n": int(m.group(1)), "first": [m.group(2)], "rest": [], "in_first": True}
                queue.append(item)
            elif item is not None:
                if not line.strip():
                    item["in_first"] = False
                    item["rest"].append("")
                elif line[:1] in (" ", "\t"):
                    body = re.sub(r"^(?: {1,3}|\t)", "", line)
                    starts_block = re.match(r"\s*([-*+]|\d+[.)])\s", body) or body.startswith("**")
                    if item["in_first"] and not starts_block:
                        item["first"].append(body.strip())
                    else:
                        item["in_first"] = False
                        item["rest"].append(body)
                else:
                    item = None         # a paragraph after the list
        for it in queue:
            lead = " ".join(it.pop("first")).strip()
            it.pop("in_first")
            struck = STRUCK_LEAD.match(lead)        # "~~title~~ what happened": a closed item
            m = BOLD_LEAD.match(lead)
            it["done"] = bool(struck)
            if struck:
                it["title"], it["text"] = struck.group(1).strip(), struck.group(2).strip()
            else:
                it["title"] = (m.group(1) if m else lead).strip()
                it["text"] = (m.group(2) if m else "").strip()
            it["body"] = "\n".join(it.pop("rest")).strip("\n")
    return {"path": "docs/STRATEGY.md", "ts": st.st_mtime if st else None, "text": text,
            "queue_title": queue_title, "queue": queue[:30],
            "sections": [s["title"] for s in sections][:40]}


VERDICT = re.compile(r"^\W*Verdict\s*:\s*(.+)$", re.I | re.M)


def collect_reviews(rd, errors):
    """docs/reviews/*.md: title, date and the verdict line of each review."""
    base = rd.root / "docs" / "reviews"
    try:
        files = sorted((p for p in base.glob("*.md") if p.is_file()), reverse=True)
    except OSError:
        files = []
    out = []

    def build(p):
        head = rd.head(p, 6000)
        title = re.search(r"^#\s+(.+)$", head, re.M)
        title = re.sub(r"^Review\s*[:—–-]\s*", "", title.group(1).strip()) if title else p.stem
        verdict, summary = "", ""
        m = VERDICT.search(head)
        if m:
            # "**Verdict: agree with changes.** Summary" or "Verdict: **agree** — summary"
            line = m.group(1).strip().lstrip("*").strip()
            cut = line.find("**")
            if cut >= 0:
                verdict, summary = line[:cut], line[cut + 2:]
            else:
                parts = re.split(r"\s+[—–-]\s+|\.\s+", line, maxsplit=1)
                verdict, summary = parts[0], parts[1] if len(parts) > 1 else ""
            verdict = verdict.strip().strip("*").rstrip(".").strip()
            summary = re.sub(r"^[\s—–:.-]+", "", summary.strip().strip("*"))
        date = re.match(r"(\d{4}-\d{2}-\d{2})", p.stem)
        st = rd.stat(p)
        return {"path": rd.rel(p), "title": title, "date": date.group(1) if date else "",
                "verdict": verdict[:200], "summary": summary[:600],
                "ts": st.st_mtime if st else None}

    for p in files[:200]:
        out.append(rd.derived(("review", p.name), [p], lambda errs, p=p: build(p), errors))
    return out


DOC_GROUPS = (("docs", "Project"), ("docs/spec", "Spec"), ("docs/adr", "Decision records"),
              ("docs/reviews", "Reviews"), ("docs/research", "Research notes"),
              ("lab", "Lab"), ("handoffs", "Handoffs"), ("handoffs/archive", "Handoff archive"))


def collect_docs(rd, errors):
    """An index of the markdown files the page can open, grouped by folder."""
    def title_of(p):
        m = re.search(r"^#\s+(.+)$", rd.head(p, 600), re.M)
        return m.group(1).strip() if m else ""

    groups = []
    root_files = [rd.root / n for n in sorted(DOC_ROOT_FILES)]
    for rel, label in DOC_GROUPS:
        folder = rd.root.joinpath(*rel.split("/"))
        try:
            files = sorted(p for p in folder.glob("*.md") if p.is_file() and not p.name.startswith("."))
        except OSError:
            files = []
        if rel == "docs":
            files = [p for p in root_files if p.is_file()] + files
        items = []
        for p in files[:300]:
            st = rd.stat(p)
            if st is None:
                continue
            items.append({"path": rd.rel(p), "name": p.name, "ts": st.st_mtime, "size": st.st_size,
                          "title": rd.derived(("doctitle", str(p)), [p],
                                              lambda errs, p=p: title_of(p), errors)})
        if items:
            groups.append({"folder": rel, "label": label, "items": items})
    return groups


def collect_tests(rd, errors):
    raw = rd.json(rd.root / "lab" / "tests.json", errors)
    if raw is None:
        return None
    if not isinstance(raw, dict):
        errors.append("lab/tests.json: expected a JSON object")
        raw = {}
    tests = []
    for t in as_list(raw.get("tests"))[:5000]:
        if isinstance(t, dict):
            tests.append({"name": as_str(t.get("name")),
                          "outcome": as_str(t.get("outcome"), "unknown").lower(),
                          "detail": as_str(t.get("detail"))[:4000]})
    count = lambda o: sum(1 for t in tests if t["outcome"] == o)
    passed, failed = as_num(raw.get("passed")), as_num(raw.get("failed"))
    return {"time": as_str(raw.get("time")), "ts": parse_ts(raw.get("time")),
            "passed": passed if passed is not None else count("passed"),
            "failed": failed if failed is not None else count("failed"),
            "skipped": count("skipped"), "tests": tests}


class Git:
    def __init__(self, root):
        self.root = root
        self._at = 0.0
        self._value = {"commits": [], "note": ""}

    def log(self):
        now = time.time()
        if now - self._at < GIT_TTL_S:
            return self._value
        self._at = now
        self._value = self._read()
        return self._value

    def _read(self):
        if not (self.root / ".git").exists():
            return {"commits": [], "note": "not a git repository"}
        env = dict(os.environ, GIT_OPTIONAL_LOCKS="0", GIT_TERMINAL_PROMPT="0", LC_ALL="C")
        fmt = "%h%x1f%ad%x1f%an%x1f%s%x1e"
        try:
            proc = subprocess.run(
                ["git", "-C", str(self.root), "--no-pager", "log", "-n", "30",
                 "--date=iso-strict", "--pretty=format:" + fmt],
                stdout=subprocess.PIPE, stderr=subprocess.PIPE, stdin=subprocess.DEVNULL,
                timeout=8, env=env)
        except FileNotFoundError:
            return {"commits": [], "note": "git is not installed"}
        except (subprocess.TimeoutExpired, OSError) as exc:
            return {"commits": [], "note": "git log failed (%s)" % exc.__class__.__name__}
        if proc.returncode != 0:
            msg = proc.stderr.decode("utf-8", errors="replace").strip().splitlines()
            return {"commits": [], "note": "git log failed: " + (msg[-1] if msg else "error")}
        commits = []
        for rec in proc.stdout.decode("utf-8", errors="replace").split("\x1e"):
            parts = rec.strip("\n").split("\x1f")
            if len(parts) == 4:
                commits.append({"hash": parts[0], "ts": parse_ts(parts[1]),
                                "author": parts[2], "subject": parts[3]})
        return {"commits": commits, "note": ""}


class Dashboard:
    """Builds the API payloads. One instance per server.

    Every collector runs behind `part()`, which reuses its last result for a
    few seconds (see TTL). The collectors themselves reuse parsed files until
    the file changes, so a poll costs a directory listing and some stat calls.
    """

    def __init__(self, root):
        self.reader = Reader(root)
        self.root = self.reader.root
        self.git = Git(self.root)
        self.scanner = RunScanner(self.reader)
        self._lock = threading.RLock()
        self._parts = {}        # name -> (built_at, value, errors)
        self._at = 0.0
        self._body = b""
        self._etag = ""
        self._live = (0.0, b"")

    def part(self, name, fn, default, errors):
        """Run one collector, cached for TTL[name] seconds. A collector must
        never take the page down: an exception becomes an entry in `errors`."""
        now = time.time()
        hit = self._parts.get(name)
        if hit is None or now - hit[0] >= TTL.get(name, 1.0):
            own = []
            try:
                value = fn(own)
            except Exception as exc:
                own.append("%s: internal error (%s: %s)" % (name, exc.__class__.__name__, exc))
                value = default
            hit = (now, value, own)
            self._parts[name] = hit
        errors.extend(hit[2])
        return hit[1]

    def experiments(self, errors):
        return self.part("experiments", lambda e: collect_experiments(self.reader, e), [], errors)

    def runs(self, errors):
        return self.part("runs", lambda e: self.scanner.scan(e, time.time()), [], errors)

    def state(self):
        errors = []
        now = time.time()
        rd = self.reader
        experiments = self.experiments(errors)
        runs = self.runs(errors)
        try:
            run_summary = summarize_runs(runs, experiments)
        except Exception as exc:
            errors.append("runs: internal error (%s: %s)" % (exc.__class__.__name__, exc))
            run_summary = {"total": 0, "counts": {}, "stale": 0, "failed": 0, "groups": [],
                           "problems": [], "last_updated_ts": None}
        state = {
            "root": str(self.root),
            "status": self.part("status", lambda e: collect_status(rd, e, now), None, errors),
            "strategy": self.part("strategy", lambda e: collect_strategy(rd, e), None, errors),
            "reviews": self.part("reviews", lambda e: collect_reviews(rd, e), [], errors),
            "runs": run_summary,
            "experiments": [lean_experiment(e) for e in experiments],
            "samples": self.part("samples", lambda e: collect_samples(rd, e, experiments),
                                 {"total": 0, "items": [], "sources": {}, "videos": 0}, errors),
            "tests": self.part("tests", lambda e: collect_tests(rd, e), None, errors),
            "decisions": self.part("decisions", lambda e: collect_decisions(rd, e),
                                   {"present": False, "items": []}, errors),
            "handoff": self.part("handoff", lambda e: collect_handoff(rd, e), None, errors),
            "log": self.part("log", lambda e: collect_log(rd, e), None, errors),
            "docs": self.part("docs", lambda e: collect_docs(rd, e), [], errors),
            "git": self.git.log(),
            "limits": {"status_stale_s": STATUS_STALE_S, "run_stale_s": RUN_STALE_S},
        }
        state["errors"] = list(dict.fromkeys(errors))
        return state

    def state_json(self):
        """(body, etag). The ETag covers everything except the server clock, so
        a poll that finds nothing new is answered with an empty 304."""
        with self._lock:
            if time.time() - self._at >= STATE_TTL_S:
                try:
                    core = json.dumps(clean(self.state()), ensure_ascii=False,
                                      allow_nan=False, separators=(",", ":"))
                except Exception as exc:
                    core = json.dumps({"errors": ["state: internal error (%s)" % exc]})
                self._etag = '"%s"' % hashlib.md5(core.encode("utf-8")).hexdigest()
                self._body = ('{"server_now":%.3f,' % time.time() + core[1:]).encode("utf-8")
                self._at = time.time()
            return self._body, self._etag

    def experiment_detail(self, name):
        with self._lock:
            errors = []
            exp = next((e for e in self.experiments(errors) if e["dir"] == name), None)
            if exp is None:
                return None
            groups = summarize_runs(self.runs(errors), [exp])["groups"]
            return dict(exp, run_groups=[g for g in groups if g["exp_dir"] == name])

    def group_runs(self, experiment):
        with self._lock:
            errors = []
            rows = [r for r in self.runs(errors) if (r["experiment"] or NO_GROUP) == experiment]
            lean = [{k: v for k, v in r.items() if k != "latest"} for r in rows[:MAX_GROUP_RUNS]]
            return {"experiment": experiment, "total": len(rows), "runs": lean}

    def run_detail(self, name):
        with self._lock:
            errors = []
            run = next((r for r in self.runs(errors) if r["dir"] == name), None)
            if run is None:
                return None
            charts = self.reader.metrics(self.root / "runs" / name / "metrics.csv", errors)
            return dict(run, charts=charts, errors=errors)

    def live_json(self):
        """The running runs (else the most recent ones) with their charts."""
        with self._lock:
            if time.time() - self._live[0] >= TTL["runs"]:
                errors = []
                runs = self.runs(errors)[:MAX_DETAILED_RUNS]
                detailed = [dict(r, charts=self.reader.metrics(
                    self.root / "runs" / r["dir"] / "metrics.csv", errors)) for r in runs]
                body = json.dumps(clean({"runs": detailed, "errors": errors}), ensure_ascii=False,
                                  separators=(",", ":")).encode("utf-8")
                self._live = (time.time(), body)
            return self._live[1]

    def resolve(self, rel, prefixes, exts, root_files=()):
        """Repo-relative request path -> real file path, or None if not allowed.
        Allowed means: inside one of `prefixes` (or a named root file), an
        allowed extension, no hidden or '..' segments, and still inside that
        prefix after symlinks are resolved."""
        if not rel or "\x00" in rel or "\\" in rel or rel.startswith("/"):
            return None
        parts = tuple(rel.split("/"))
        if any(p in ("", ".", "..") or p.startswith(".") for p in parts):
            return None
        if Path(parts[-1]).suffix.lower() not in exts:
            return None

        def allowed(ps):
            if len(ps) == 1 and ps[0] in root_files:
                return True
            return any(len(ps) > len(pre) and ps[:len(pre)] == pre for pre in prefixes)

        if not allowed(parts):
            return None
        try:
            full = self.root.joinpath(*parts).resolve()
            real = full.relative_to(self.root).parts
        except (OSError, ValueError, RuntimeError):
            return None
        if not allowed(real) or not full.is_file():
            return None
        return full


# --------------------------------------------------------------------------
# HTTP

class Handler(BaseHTTPRequestHandler):
    server_version = "ark-dashboard"
    sys_version = ""
    protocol_version = "HTTP/1.1"
    timeout = 60
    dash = None         # set by make_server
    verbose = False

    def log_message(self, fmt, *args):
        if self.verbose:
            sys.stderr.write("%s %s\n" % (self.log_date_time_string(), fmt % args))

    def do_GET(self):
        self.route(head=False)

    def do_HEAD(self):
        self.route(head=True)

    def route(self, head):
        try:
            self._route(head)
        except (BrokenPipeError, ConnectionResetError, ConnectionAbortedError):
            self.close_connection = True
        except Exception as exc:
            try:
                self.send_json({"error": "internal error: %s" % exc.__class__.__name__}, 500, head)
            except Exception:
                self.close_connection = True

    def _route(self, head):
        host = (self.headers.get("Host") or "").strip().lower()
        hostname = host.rsplit(":", 1)[0] if not host.endswith("]") else host
        if hostname not in ("127.0.0.1", "localhost", "[::1]"):
            return self.send_json({"error": "bad Host header"}, 403, head)
        url = urlsplit(self.path)
        path = url.path
        if path in STATIC:
            name, ctype = STATIC[path]
            return self.send_file(DASH_DIR / name, ctype, head, csp=CSP_PAGE, cache="no-cache")
        if path == "/api/state":
            body, etag = self.dash.state_json()
            if etag and self.headers.get("If-None-Match") == etag:
                self.send_response(304)
                self.send_header("ETag", etag)
                self.send_header("Cache-Control", "no-store")
                self.send_header("Content-Length", "0")
                self.end_headers()
                return
            return self.send_bytes(body, "application/json; charset=utf-8", head, etag=etag)
        if path == "/api/live":
            return self.send_bytes(self.dash.live_json(), "application/json; charset=utf-8", head)
        if path in ("/api/experiment", "/api/run", "/api/runs"):
            query = parse_qs(url.query)
            if path == "/api/runs":
                return self.send_json(self.dash.group_runs(query.get("experiment", [""])[0]),
                                      200, head)
            name = query.get("dir", [""])[0]
            data = (self.dash.experiment_detail(name) if path == "/api/experiment"
                    else self.dash.run_detail(name))
            if data is None:
                return self.send_json({"error": "not found", "dir": name}, 404, head)
            return self.send_json(data, 200, head)
        if path == "/api/doc":
            rel = parse_qs(url.query).get("path", [""])[0]
            full = self.dash.resolve(rel, DOC_DIRS, {".md"}, DOC_ROOT_FILES)
            if full is None:
                return self.send_json({"error": "not found", "path": rel}, 404, head)
            errors = []
            text = self.dash.reader.text(full, errors)
            if text is None:
                return self.send_json({"error": "cannot read", "path": rel}, 404, head)
            return self.send_json({"path": rel, "text": text, "ts": full.stat().st_mtime,
                                   "errors": errors}, 200, head)
        if path.startswith("/files/"):
            rel = unquote(path[len("/files/"):])
            full = self.dash.resolve(rel, MEDIA_DIRS, set(MEDIA_TYPES))
            if full is None:
                return self.send_json({"error": "not found"}, 404, head)
            cache = "private, max-age=86400" if "v=" in url.query else "no-cache"
            return self.send_file(full, MEDIA_TYPES[full.suffix.lower()], head,
                                  csp=CSP_FILE, cache=cache, ranges=True)
        if path == "/favicon.ico":
            return self.send_bytes(b"", "image/x-icon", head, status=204)
        return self.send_json({"error": "not found"}, 404, head)

    def common_headers(self, ctype, length, cache="no-store", csp=None):
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(length))
        self.send_header("Cache-Control", cache)
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        if csp:
            self.send_header("Content-Security-Policy", csp)

    def send_bytes(self, body, ctype, head, status=200, etag=None):
        self.send_response(status)
        self.common_headers(ctype, len(body))
        if etag:
            self.send_header("ETag", etag)
        self.end_headers()
        if not head and body:
            self.wfile.write(body)

    def send_json(self, obj, status, head):
        body = json.dumps(clean(obj), ensure_ascii=False).encode("utf-8")
        self.send_bytes(body, "application/json; charset=utf-8", head, status)

    def send_file(self, full, ctype, head, csp=None, cache="no-cache", ranges=False):
        try:
            fh = open(full, "rb")
        except OSError:
            return self.send_json({"error": "not found"}, 404, head)
        with fh:
            st = os.fstat(fh.fileno())
            size = st.st_size
            start, end, status = 0, size - 1, 200
            rng = self.headers.get("Range") if ranges else None
            m = re.fullmatch(r"bytes=(\d*)-(\d*)", rng.strip()) if rng else None
            if m and (m.group(1) or m.group(2)):
                if m.group(1):
                    start = int(m.group(1))
                    end = min(int(m.group(2)), size - 1) if m.group(2) else size - 1
                else:
                    start = max(0, size - int(m.group(2)))
                if start >= size or start > end:
                    self.send_response(416)
                    self.send_header("Content-Range", "bytes */%d" % size)
                    self.common_headers(ctype, 0, cache, csp)
                    self.end_headers()
                    return
                status = 206
            length = max(0, end - start + 1)
            self.send_response(status)
            self.common_headers(ctype, length, cache, csp)
            self.send_header("Last-Modified", formatdate(st.st_mtime, usegmt=True))
            if ranges:
                self.send_header("Accept-Ranges", "bytes")
            if status == 206:
                self.send_header("Content-Range", "bytes %d-%d/%d" % (start, end, size))
            self.end_headers()
            if head:
                return
            fh.seek(start)
            left = length
            while left > 0:
                chunk = fh.read(min(65536, left))
                if not chunk:
                    break
                self.wfile.write(chunk)
                left -= len(chunk)
            if left:                    # file shrank while being sent
                self.close_connection = True


class Server(ThreadingHTTPServer):
    daemon_threads = True
    allow_reuse_address = True


def make_server(root, port, verbose=False):
    dash = Dashboard(root)
    handler = type("ArkHandler", (Handler,), {"dash": dash, "verbose": verbose})
    return Server(("127.0.0.1", port), handler), dash


def main(argv=None):
    ap = argparse.ArgumentParser(description="ARK master dashboard (local, read-only).")
    ap.add_argument("--port", type=int, default=8420, help="port on 127.0.0.1 (default 8420)")
    ap.add_argument("--root", default=str(DEFAULT_ROOT),
                    help="repo root to read (default: the repo this file lives in)")
    ap.add_argument("--verbose", action="store_true", help="log every request")
    args = ap.parse_args(argv)

    root = Path(args.root).expanduser()
    if not root.is_dir():
        print("error: --root %s is not a directory" % root, file=sys.stderr)
        return 2
    try:
        server, dash = make_server(root, args.port, args.verbose)
    except OSError as exc:
        hint = ("Another dashboard may already be running; try --port."
                if exc.errno == errno.EADDRINUSE else
                "If this ran inside a sandbox, local port binding may be switched off.")
        print("error: cannot listen on 127.0.0.1:%d (%s). %s"
              % (args.port, exc.strerror or exc, hint), file=sys.stderr)
        return 1
    print("ARK dashboard: http://127.0.0.1:%d/   (reading %s, read-only, Ctrl-C to stop)"
          % (server.server_address[1], dash.root), flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
