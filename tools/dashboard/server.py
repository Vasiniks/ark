#!/usr/bin/env python3
"""ARK master dashboard: a local, read-only progress server.

    python3 tools/dashboard/server.py [--port 8420] [--root PATH]

Then open http://127.0.0.1:8420/

Standard library only. Binds 127.0.0.1. Never writes to the repo. Every data
source is optional: a missing file gives an empty section, a malformed file
gives partial data plus an entry in the "errors" list of /api/state.

Routes
    /                 index.html (+ /app.js, /style.css from this folder)
    /api/state        everything the page shows, as one JSON object
    /api/doc?path=    raw text of one markdown file under docs/, lab/, handoffs/
    /files/<path>     media under lab/experiments/, lab/samples/, runs/

Data sources (all relative to the repo root)
    lab/status.json  docs/DECISIONS.md  docs/adr/*.md  lab/LOG.md
    handoffs/CURRENT.md  lab/experiments/exp-*/{README.md,result.json}
    runs/*/{progress.json,metrics.csv}  lab/tests.json  lab/samples/  git log
"""
from __future__ import annotations

import argparse
import csv
import errno
import json
import math
import os
import re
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
MAX_DETAILED_RUNS = 8          # runs shown with charts
MAX_LISTED_RUNS = 300          # further runs shown as table rows
MAX_SAMPLES = 300
CHART_COLS = 6
CHART_POINTS = 500
PREFERRED_COLS = ["e_total", "e_in", "e_out", "e_dissipated", "e_stored",
                  "n_bonds", "n_atoms"]
STATE_TTL_S = 1.0
GIT_TTL_S = 10.0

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
    numeric.sort(key=lambda c: (rank.get(names[c], len(rank)), c))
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
    r"^##\s+(\d{4}-\d{2}-\d{2})(?:[ T]+(\d{1,2}:\d{2})(?::\d{2})?)?\s*(?:[—–:-]+\s*)?(.*?)\s*$")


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


def collect_experiments(rd, errors):
    base = rd.root / "lab" / "experiments"
    try:
        dirs = sorted(p for p in base.glob("exp-*") if p.is_dir())
    except OSError:
        dirs = []
    out = []
    for d in dirs[:500]:
        rel_dir = rd.rel(d)
        raw = rd.json(d / "result.json", errors)
        has_result = raw is not None
        result_error = (not isinstance(raw, dict)) and (d / "result.json").is_file()
        if has_result and not isinstance(raw, dict):
            errors.append("%s/result.json: expected a JSON object" % rel_dir)
        res = as_dict(raw)
        readme = d / "README.md"
        has_readme = readme.is_file()
        title = as_str(res.get("title"))
        if not title and has_readme:
            try:
                with open(readme, "rb") as fh:
                    head = fh.read(4096).decode("utf-8", errors="replace")
                m = re.search(r"^#\s+(.+)$", head, re.M)
                title = m.group(1).strip() if m else ""
            except OSError:
                pass
        num = re.match(r"(exp-\d+)", d.name)
        checks = []
        for c in as_list(res.get("checks"))[:500]:
            if isinstance(c, dict):
                checks.append({"name": as_str(c.get("name")), "pass": c.get("pass") is True,
                               "detail": as_str(c.get("detail"))})
        metrics = [[as_str(k), v if isinstance(v, (int, float, str, bool)) else json.dumps(clean(v))]
                   for k, v in list(as_dict(res.get("metrics")).items())[:500]]
        media = []
        for item in as_list(res.get("media"))[:200]:
            if not isinstance(item, str) or not item:
                continue
            parts = PurePosixPath(item).parts
            ok = (not item.startswith("/") and ".." not in parts
                  and Path(item).suffix.lower() in MEDIA_TYPES)
            full = d / item
            st = rd.stat(full) if ok else None
            exists = bool(st and full.is_file())
            rel = rel_dir + "/" + "/".join(parts)
            media.append({"name": item, "path": rel, "kind": media_kind(item),
                          "exists": exists, "ts": st.st_mtime if exists else None,
                          "url": file_url(rel, st.st_mtime) if exists else None,
                          "source": d.name})
        out.append({
            "dir": d.name,
            "id": as_str(res.get("id")) or (num.group(1) if num else d.name),
            "title": title,
            "status": (as_str(res.get("status")).lower()
                       or ("unreadable" if result_error else
                           "preregistered" if has_readme else "no files yet")),
            "summary": as_str(res.get("summary")),
            "metrics": metrics, "checks": checks, "media": media,
            "readme": (rel_dir + "/README.md") if has_readme else None,
            "has_result": has_result, "result_error": result_error,
        })
    return out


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
    return {"total": len(items), "items": items[:MAX_SAMPLES]}


def collect_runs(rd, errors, now):
    base = rd.root / "runs"
    try:
        dirs = [p for p in base.iterdir() if p.is_dir() and not p.name.startswith(".")]
    except OSError:
        dirs = []
    runs = []
    for d in dirs:
        ppath = d / "progress.json"
        raw = rd.json(ppath, errors)
        if raw is None:
            continue
        if not isinstance(raw, dict):
            errors.append("runs/%s/progress.json: expected a JSON object" % d.name)
            continue
        st = rd.stat(ppath)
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
        latest = [[as_str(k), v if isinstance(v, (int, float, str, bool)) else None]
                  for k, v in list(as_dict(raw.get("latest")).items())[:40]]
        runs.append({
            "dir": d.name, "run_id": as_str(raw.get("run_id")) or d.name,
            "experiment": as_str(raw.get("experiment")), "status": status,
            "step": step, "total_steps": total, "frac": frac,
            "started_ts": started_ts, "updated_ts": updated_ts, "stale": stale,
            "atoms": as_num(raw.get("atoms")), "steps_per_sec": sps, "eta_s": eta_s,
            "latest": latest, "charts": None,
        })
    order = {"running": 0, "failed": 1}
    runs.sort(key=lambda r: (order.get(r["status"], 2), -(r["updated_ts"] or 0), r["dir"]))
    counts = {}
    for r in runs:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
    detailed = runs[:MAX_DETAILED_RUNS]
    for r in detailed:
        r["charts"] = rd.metrics(base / r["dir"] / "metrics.csv", errors)
    listed = runs[MAX_DETAILED_RUNS:MAX_DETAILED_RUNS + MAX_LISTED_RUNS]
    per_exp = {}
    for r in runs:
        if r["experiment"]:
            c = per_exp.setdefault(r["experiment"], {"total": 0, "running": 0})
            c["total"] += 1
            c["running"] += r["status"] == "running"
    return {"total": len(runs), "counts": counts, "stale": sum(r["stale"] for r in runs),
            "detailed": detailed, "listed": listed,
            "not_shown": max(0, len(runs) - len(detailed) - len(listed)),
            "per_experiment": per_exp}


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
    """Builds the /api/state payload. One instance per server."""

    def __init__(self, root):
        self.reader = Reader(root)
        self.root = self.reader.root
        self.git = Git(self.root)
        self._lock = threading.Lock()
        self._at = 0.0
        self._body = b""

    def state(self):
        errors = []
        now = time.time()
        rd = self.reader

        def guard(name, fn, default):
            try:
                return fn()
            except Exception as exc:            # a collector must never take the page down
                errors.append("%s: internal error (%s: %s)" % (name, exc.__class__.__name__, exc))
                return default

        experiments = guard("experiments", lambda: collect_experiments(rd, errors), [])
        state = {
            "server_now": now,
            "root": str(self.root),
            "status": guard("status", lambda: collect_status(rd, errors, now), None),
            "runs": guard("runs", lambda: collect_runs(rd, errors, now),
                          {"total": 0, "counts": {}, "stale": 0, "detailed": [], "listed": [],
                           "not_shown": 0, "per_experiment": {}}),
            "experiments": experiments,
            "samples": guard("samples", lambda: collect_samples(rd, errors, experiments),
                             {"total": 0, "items": []}),
            "tests": guard("tests", lambda: collect_tests(rd, errors), None),
            "decisions": guard("decisions", lambda: collect_decisions(rd, errors),
                               {"present": False, "items": []}),
            "handoff": guard("handoff", lambda: collect_handoff(rd, errors), None),
            "log": guard("log", lambda: collect_log(rd, errors), None),
            "git": guard("git", self.git.log, {"commits": [], "note": "git log failed"}),
            "limits": {"status_stale_s": STATUS_STALE_S, "run_stale_s": RUN_STALE_S},
        }
        state["errors"] = list(dict.fromkeys(errors))
        return state

    def state_json(self):
        with self._lock:
            if time.time() - self._at >= STATE_TTL_S:
                try:
                    body = json.dumps(clean(self.state()), ensure_ascii=False,
                                      allow_nan=False, separators=(",", ":"))
                except Exception as exc:
                    body = json.dumps({"server_now": time.time(),
                                       "errors": ["state: internal error (%s)" % exc]})
                self._body = body.encode("utf-8")
                self._at = time.time()
            return self._body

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
            return self.send_bytes(self.dash.state_json(), "application/json; charset=utf-8", head)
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

    def send_bytes(self, body, ctype, head, status=200):
        self.send_response(status)
        self.common_headers(ctype, len(body))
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
