/* ARK dashboard client. Vanilla JS, no build step.
   Polls /api/state and re-renders only the sections whose data changed. */
'use strict';

const POLL_MS = 5000;
const $ = (id) => document.getElementById(id);

const ui = { showAllLog: false, showAllSamples: false, clockOffset: 0, lastOk: 0, state: null };
const lastKey = {};           // section id -> key of what is on screen
const chartData = new Map();  // run dir -> charts object from the API
let hover = null;             // { run, x } while the pointer is over a chart

// ---------------------------------------------------------------- formatting

const ESC = { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' };
const esc = (s) => String(s === null || s === undefined ? '' : s).replace(/[&<>"']/g, (c) => ESC[c]);
const unesc = (s) => s.replace(/&(amp|lt|gt|quot|#39);/g,
  (m, n) => ({ amp: '&', lt: '<', gt: '>', quot: '"', '#39': "'" }[n]));
const pad = (n) => String(n).padStart(2, '0');
const isNum = (v) => typeof v === 'number' && isFinite(v);
const now = () => Date.now() / 1000 + ui.clockOffset;

function fmtNum(v, sig) {
  if (!isNum(v)) return v === null || v === undefined ? '–' : String(v);
  if (Number.isInteger(v) && Math.abs(v) < 1e15) return v.toLocaleString('en-US');
  const a = Math.abs(v);
  sig = sig || 4;
  if (a >= 1e9 || a < 1e-4) return Number(v.toPrecision(sig)).toExponential().replace('e+', 'e');
  if (a >= Math.pow(10, sig)) return Math.round(v).toLocaleString('en-US');
  return Number(v.toPrecision(sig)).toLocaleString('en-US', { maximumFractionDigits: 12 });
}

function fmtDate(ts) {
  if (!isNum(ts)) return '';
  const d = new Date(ts * 1000);
  return `${d.getFullYear()}-${pad(d.getMonth() + 1)}-${pad(d.getDate())} ${pad(d.getHours())}:${pad(d.getMinutes())}`;
}

function fmtClock(ts) {
  const d = new Date(ts * 1000);
  return `${pad(d.getHours())}:${pad(d.getMinutes())}`;
}

function fmtDur(s) {
  s = Math.max(0, Math.round(s));
  if (s < 60) return `${s} s`;
  if (s < 3600) return `${Math.floor(s / 60)} min`;
  if (s < 86400) return `${Math.floor(s / 3600)} h ${Math.floor((s % 3600) / 60)} min`;
  return `${Math.floor(s / 86400)} d ${Math.floor((s % 86400) / 3600)} h`;
}

// A relative time that tick() keeps current without re-rendering the section.
const ago = (ts, suffix) => isNum(ts)
  ? `<span class="ago" data-ts="${ts}" data-suffix="${esc(suffix === undefined ? ' ago' : suffix)}"></span>` : '';

function tick() {
  const t = now();
  for (const el of document.querySelectorAll('.ago')) {
    const d = t - Number(el.dataset.ts);
    const text = d < -90 ? `in ${fmtDur(-d)}` : fmtDur(d) + el.dataset.suffix;
    if (el.textContent !== text) el.textContent = text;
  }
}

const STATUS_CLASS = {
  done: 'ok', passed: 'ok',
  active: 'on', running: 'on',
  failed: 'bad', blocked: 'bad', error: 'bad',
};
const stClass = (s) => STATUS_CLASS[String(s || '').toLowerCase()] || 'dim';
const stWord = (s) => `<span class="st-${stClass(s)}">${esc(s || 'unknown')}</span>`;
const plural = (n, one, many) => `${fmtNum(n)} ${n === 1 ? one : (many || one + 's')}`;

// ------------------------------------------------------------------ markdown
// Small renderer: headings, lists, bold/italic, code, tables, quotes, links.
// All source text is HTML-escaped before any tag is produced.

const MEDIA_RE = /\.(png|gif|jpe?g|webp|svg|mp4|webm)$/i;
const MEDIA_DIR_RE = /^(lab\/experiments|lab\/samples|runs)\//;
const DOC_DIR_RE = /^(docs|lab|handoffs)\/|^(README|CLAUDE)\.md$/;

function resolvePath(base, rel) {
  rel = rel.split('#')[0].split('?')[0];
  if (!rel) return null;
  const parts = rel.startsWith('/') ? [] : String(base || '').split('/').slice(0, -1);
  for (let seg of rel.split('/')) {
    try { seg = decodeURIComponent(seg); } catch (e) { /* keep as written */ }
    if (seg === '' || seg === '.') continue;
    if (seg === '..') { if (!parts.length) return null; parts.pop(); } else parts.push(seg);
  }
  return parts.length ? parts.join('/') : null;
}

const fileUrl = (path) => '/files/' + path.split('/').map(encodeURIComponent).join('/');

function emph(s) {
  return s
    .replace(/\*\*([^*\n]+?)\*\*/g, '<strong>$1</strong>')
    .replace(/(^|[^\w*])\*([^*\s][^*\n]*?)\*(?![\w*])/g, '$1<em>$2</em>')
    .replace(/(^|[^\w])_([^_\s][^_\n]*?)_(?!\w)/g, '$1<em>$2</em>');
}

function linkHtml(textHtml, hrefEsc, base) {
  const href = unesc(hrefEsc);
  if (/^(https?:\/\/|mailto:)/i.test(href)) {
    return `<a href="${esc(href)}" target="_blank" rel="noopener noreferrer">${textHtml}</a>`;
  }
  if (href.startsWith('#') || /^[a-z][a-z0-9+.-]*:/i.test(href)) return textHtml;
  const path = resolvePath(base, href);
  if (path && /\.md$/i.test(path) && DOC_DIR_RE.test(path)) {
    return `<a href="#" data-doc="${esc(path)}">${textHtml}</a>`;
  }
  if (path && MEDIA_RE.test(path) && MEDIA_DIR_RE.test(path)) {
    const kind = /\.(mp4|webm)$/i.test(path) ? 'video' : 'image';
    return `<a href="${esc(fileUrl(path))}" data-media="${esc(fileUrl(path))}" data-kind="${kind}" data-cap="${esc(path)}">${textHtml}</a>`;
  }
  return textHtml;
}

function mdInline(raw, base) {
  const held = [];
  const hold = (html) => { held.push(html); return `\u0000${held.length - 1}\u0000`; };
  let s = String(raw).replace(/`([^`\n]+)`/g, (m, c) => hold(`<code>${esc(c)}</code>`));
  s = esc(s);
  s = s.replace(/!\[([^\]]*)\]\(([^)\s]+)(?:\s+&quot;[^)]*&quot;)?\)/g, (m, alt, href) => {
    const path = resolvePath(base, unesc(href));
    if (path && MEDIA_RE.test(path) && !/\.(mp4|webm)$/i.test(path) && MEDIA_DIR_RE.test(path)) {
      return hold(`<img src="${esc(fileUrl(path))}" alt="${alt}" loading="lazy">`);
    }
    return alt;
  });
  s = s.replace(/\[([^\]]+)\]\(([^)\s]+)(?:\s+&quot;[^)]*&quot;)?\)/g,
    (m, text, href) => hold(linkHtml(emph(text), href, base)));
  s = emph(s);
  let guard = 0;
  while (s.includes('\u0000') && guard++ < 5) s = s.replace(/\u0000(\d+)\u0000/g, (m, i) => held[+i] || '');
  return s;
}

const LIST_RE = /^(\s*)([-*+]|\d{1,9}[.)])\s+(.*)$/;

function isTableSep(line) {
  if (!line || !line.includes('|') || !line.includes('-')) return false;
  const cells = line.trim().replace(/^\|/, '').replace(/\|$/, '').split('|');
  return cells.every((c) => /^\s*:?-+:?\s*$/.test(c));
}
const tableCells = (line) => line.trim().replace(/^\|/, '').replace(/\|$/, '').split('|').map((c) => c.trim());

function mdList(lines, i, out, base) {
  const stack = [];
  while (i < lines.length) {
    const line = lines[i];
    const m = line.match(LIST_RE);
    if (m) {
      const indent = m[1].replace(/\t/g, '    ').length;
      const tag = /\d/.test(m[2]) ? 'ol' : 'ul';
      while (stack.length && indent < stack[stack.length - 1].indent) out.push(`</li></${stack.pop().tag}>`);
      const top = stack[stack.length - 1];
      if (!top || indent > top.indent) {
        stack.push({ indent, tag });
        out.push(`<${tag}>`);
      } else if (top.tag !== tag) {
        out.push(`</li></${top.tag}><${tag}>`);
        top.tag = tag;
      } else {
        out.push('</li>');
      }
      out.push('<li>' + mdInline(m[3], base));
      i++;
    } else if (line.trim() && /^\s+\S/.test(line)) {
      out.push(' ' + mdInline(line.trim(), base));   // wrapped item text
      i++;
    } else if (!line.trim() && i + 1 < lines.length && LIST_RE.test(lines[i + 1])) {
      i++;                                            // blank line between items
    } else {
      break;
    }
  }
  while (stack.length) out.push(`</li></${stack.pop().tag}>`);
  return i;
}

function md(src, base, shift) {
  shift = shift || 0;
  const lines = String(src === null || src === undefined ? '' : src)
    .replace(/\r\n?/g, '\n').replace(/\u0000/g, '').split('\n');
  const out = [];
  let para = [];
  const flush = () => {
    if (para.length) out.push('<p>' + mdInline(para.join(' '), base) + '</p>');
    para = [];
  };
  let i = 0;
  while (i < lines.length) {
    const line = lines[i];
    let m = line.match(/^\s*(```|~~~)/);
    if (m) {
      flush();
      const buf = [];
      i++;
      while (i < lines.length && !lines[i].trim().startsWith(m[1])) buf.push(lines[i++]);
      i++;
      out.push('<pre><code>' + esc(buf.join('\n')) + '</code></pre>');
      continue;
    }
    if (!line.trim()) { flush(); i++; continue; }
    m = line.match(/^(#{1,6})\s+(.*?)\s*#*\s*$/);
    if (m) {
      flush();
      const lv = Math.min(6, m[1].length + shift);
      out.push(`<h${lv}>${mdInline(m[2], base)}</h${lv}>`);
      i++;
      continue;
    }
    if (/^\s*([-*_])(\s*\1){2,}\s*$/.test(line)) { flush(); out.push('<hr>'); i++; continue; }
    if (line.includes('|') && isTableSep(lines[i + 1])) {
      flush();
      const head = tableCells(line);
      i += 2;
      const rows = [];
      while (i < lines.length && lines[i].includes('|') && lines[i].trim()) rows.push(tableCells(lines[i++]));
      out.push('<table><thead><tr>' + head.map((c) => `<th>${mdInline(c, base)}</th>`).join('') +
        '</tr></thead><tbody>' + rows.map((r) => '<tr>' +
          head.map((_, k) => `<td>${mdInline(r[k] || '', base)}</td>`).join('') + '</tr>').join('') +
        '</tbody></table>');
      continue;
    }
    if (/^\s*>/.test(line)) {
      flush();
      const buf = [];
      while (i < lines.length && /^\s*>/.test(lines[i])) buf.push(lines[i++].replace(/^\s*>\s?/, ''));
      out.push('<blockquote>' + md(buf.join('\n'), base, shift) + '</blockquote>');
      continue;
    }
    if (LIST_RE.test(line)) { flush(); i = mdList(lines, i, out, base); continue; }
    para.push(line.trim());
    i++;
  }
  flush();
  return out.join('\n');
}

// ----------------------------------------------------------- section updates

// Replace a section's HTML only when its data changed, keeping <details> state.
function put(id, key, build) {
  if (lastKey[id] === key) return;
  lastKey[id] = key;
  const el = $(id);
  const open = new Map();
  for (const d of el.querySelectorAll('details[data-k]')) open.set(d.dataset.k, d.open);
  el.innerHTML = build();
  for (const d of el.querySelectorAll('details[data-k]')) {
    if (open.has(d.dataset.k)) d.open = open.get(d.dataset.k);
  }
  for (const v of el.querySelectorAll('video[autoplay]')) {
    v.muted = true;
    const p = v.play();
    if (p && p.catch) p.catch(() => {});
  }
}
const keyOf = (...parts) => JSON.stringify(parts);
const empty = (text) => `<p class="empty">${text}</p>`;

function thumb(m, caption) {
  const inner = m.kind === 'video'
    ? `<video src="${esc(m.url)}" muted loop autoplay playsinline preload="metadata"></video>`
    : `<img src="${esc(m.url)}" alt="" loading="lazy">`;
  return `<a class="thumb" href="${esc(m.url)}" data-media="${esc(m.url)}" data-kind="${esc(m.kind)}" ` +
    `data-cap="${esc(m.path)}"><span class="frame">${inner}</span><span class="cap">${caption}</span></a>`;
}

// -------------------------------------------------------------------- header

function renderHead(s) {
  const st = s.status;
  const errors = s.errors || [];
  put('head', keyOf(st && [st.current_focus, st.updated_ts, st.stale, st.alerts, st.updated_from_mtime], errors), () => {
    let h = '';
    if (!st) {
      h += '<p class="focus dim">No status yet. The run writes <code>lab/status.json</code>.</p>';
    } else {
      h += `<p class="focus">${st.current_focus ? esc(st.current_focus) : '<span class="dim">No current focus set.</span>'}</p>`;
      h += '<p class="meta">Status updated ';
      h += isNum(st.updated_ts)
        ? `${esc(fmtDate(st.updated_ts))} (${ago(st.updated_ts)})${st.updated_from_mtime ? ', from file time' : ''}`
        : 'at an unknown time';
      if (st.stale) {
        h += ` <span class="warn">Stale: lab/status.json has not changed for ${ago(st.updated_ts, '')}. ` +
          'The overnight session may have stopped.</span>';
      }
      h += '</p>';
      if (st.alerts.length) {
        h += `<p class="label">Alerts</p><ul class="alerts">${st.alerts.map((a) => `<li>${esc(a)}</li>`).join('')}</ul>`;
      }
    }
    if (errors.length) {
      h += `<p class="label">Data problems (${errors.length})</p>` +
        `<ul class="problems">${errors.map((e) => `<li>${esc(e)}</li>`).join('')}</ul>`;
    }
    return h;
  });
}

function renderToc(s) {
  const runs = s.runs || {};
  const running = (runs.counts || {}).running || 0;
  const t = s.tests;
  const items = [
    ['milestones', 'Milestones', ''],
    ['runs', 'Live runs', runs.total ? `${running} running of ${runs.total}` : 'none'],
    ['experiments', 'Experiments', String((s.experiments || []).length)],
    ['samples', 'Samples', String((s.samples || {}).total || 0)],
    ['tests', 'Tests', t ? `${fmtNum(t.passed)} passed, ${fmtNum(t.failed)} failed` : 'none', t && t.failed > 0],
    ['decisions', 'Decisions', String(((s.decisions || {}).items || []).length)],
    ['handoff', 'Handoff', ''],
    ['log', 'Lab log', s.log ? String(s.log.total) : '0'],
    ['commits', 'Commits', ''],
  ];
  put('toc', keyOf(items), () => items.map(([id, label, note, bad]) =>
    `<a href="#${id}">${label}${note ? ` <span${bad ? ' class="warn"' : ''}>${esc(note)}</span>` : ''}</a>`).join(''));
}

// ---------------------------------------------------------------- milestones

function renderMilestones(s) {
  const st = s.status;
  put('milestones-body', keyOf(st && [st.milestones, st.next_steps]), () => {
    if (!st || !st.milestones.length) {
      return empty('No milestones listed yet (<code>lab/status.json</code>, field <code>milestones</code>).') +
        (st && st.next_steps.length ? nextSteps(st.next_steps) : '');
    }
    const cells = st.milestones.map((m) =>
      `<div class="ms is-${stClass(m.status)}"><div><strong>${esc(m.id)}</strong> ${esc(m.name)}</div>` +
      `<div>${stWord(m.status)}</div>${m.note ? `<div class="note">${esc(m.note)}</div>` : ''}</div>`).join('');
    return `<div class="track">${cells}</div>` + nextSteps(st.next_steps);
  });
}
const nextSteps = (steps) => steps.length
  ? `<p class="next-label">Next steps</p><ol class="next">${steps.map((x) => `<li>${esc(x)}</li>`).join('')}</ol>` : '';

// ---------------------------------------------------------------------- runs

const CW = 340, CH = 104, PL = 2, PR = 62, PT = 8, PB = 18;   // chart box and paddings

function chartGeom(xs, ys) {
  const pts = [];
  for (let i = 0; i < xs.length; i++) if (isNum(ys[i]) && isNum(xs[i])) pts.push(i);
  if (!pts.length) return null;
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (const x of xs) if (isNum(x)) { x0 = Math.min(x0, x); x1 = Math.max(x1, x); }   // x scale shared by a run's charts
  for (const i of pts) { y0 = Math.min(y0, ys[i]); y1 = Math.max(y1, ys[i]); }
  const lo = y0, hi = y1;
  // A span below float noise (relative 1e-9) is drawn flat, not as a zoomed-in zigzag.
  const floor = Math.max(Math.abs(y0), Math.abs(y1)) * 1e-9;
  const flat = (y1 - y0) <= floor;
  if (flat) { const c = (y0 + y1) / 2, h = Math.abs(c) * 0.05 || 1; y0 = c - h; y1 = c + h; }
  const sx = (x) => PL + (x1 === x0 ? 0.5 : (x - x0) / (x1 - x0)) * (CW - PL - PR);
  const sy = (y) => PT + (1 - (y - y0) / (y1 - y0)) * (CH - PT - PB);
  return { pts, x0, x1, lo, hi, flat, sx, sy };
}

// Format two bounds with enough digits that they read as different numbers.
function fmtBounds(lo, hi) {
  for (let sig = 3; sig <= 9; sig++) {
    const a = fmtNum(lo, sig), b = fmtNum(hi, sig);
    if (a !== b) return [a, b];
  }
  return [fmtNum(lo, 9), fmtNum(hi, 9)];
}

function chartHtml(name, charts) {
  const xs = charts.x, ys = charts.series[name] || [];
  const g = chartGeom(xs, ys);
  const head = (val) => `<div class="chart-head"><strong>${esc(name)}</strong><span class="cval mono">${val}</span></div>`;
  if (!g) return `<div class="chart">${head('no numeric data')}</div>`;
  let d = '', pen = false, prev = -2;
  for (const i of g.pts) {
    d += `${pen && prev === i - 1 ? 'L' : 'M'}${g.sx(xs[i]).toFixed(1)} ${g.sy(ys[i]).toFixed(1)}`;
    pen = true; prev = i;
  }
  const last = g.pts[g.pts.length - 1];
  const [lo, hi] = g.flat ? [null, null] : fmtBounds(g.lo, g.hi);
  const base = CH - PB + 0.5, tx = CW - PR + 8;
  const yLabels = g.flat
    ? `<text x="${tx}" y="${(g.sy(ys[last]) + 3.5).toFixed(1)}">constant</text>`
    : `<text x="${tx}" y="${PT + 4}">${esc(hi)}</text><text x="${tx}" y="${CH - PB}">${esc(lo)}</text>`;
  const lastText = `${fmtNum(ys[last], 6)} at ${charts.x_name} ${fmtNum(xs[last])}`;
  return `<div class="chart" data-col="${esc(name)}">${head(esc(lastText))}` +
    `<svg viewBox="0 0 ${CW} ${CH}" role="img" aria-label="${esc(name)} over ${esc(charts.x_name)}, latest ${esc(lastText)}">` +
    `<line class="axis" x1="${PL}" x2="${CW - PR}" y1="${base}" y2="${base}"/>` +
    `<path class="line" d="${d}"/>` +
    `<circle class="end" cx="${g.sx(xs[last]).toFixed(1)}" cy="${g.sy(ys[last]).toFixed(1)}" r="3.5"/>` +
    `<line class="hair" y1="${PT - 4}" y2="${base}" visibility="hidden"/>` +
    `<circle class="hdot" r="3.5" visibility="hidden"/>` + yLabels +
    `<text x="${PL}" y="${CH - 4}">${esc(fmtNum(g.x0))}</text>` +
    `<text x="${CW - PR}" y="${CH - 4}" text-anchor="end">${esc(fmtNum(g.x1))}</text>` +
    `</svg></div>`;
}

function runHtml(r) {
  const pct = isNum(r.frac) ? (r.frac * 100) : null;
  const cls = r.stale ? 'bad' : stClass(r.status);
  const facts = [];
  if (pct !== null) facts.push(`<strong>${pct.toFixed(pct >= 99.95 || pct === 0 ? 0 : 1)}%</strong>`);
  if (isNum(r.step)) facts.push(`step ${fmtNum(r.step)}${isNum(r.total_steps) ? ' of ' + fmtNum(r.total_steps) : ''}`);
  if (isNum(r.steps_per_sec)) facts.push(`${fmtNum(r.steps_per_sec)} steps/s`);
  if (isNum(r.eta_s)) facts.push(`about ${fmtDur(r.eta_s)} left (done near ${fmtClock(now() + r.eta_s)})`);
  if (isNum(r.atoms)) facts.push(`${fmtNum(r.atoms)} atoms`);
  if (isNum(r.started_ts)) facts.push(`started ${fmtDate(r.started_ts)}`);
  if (r.status !== 'running' && isNum(r.started_ts) && isNum(r.updated_ts) && r.updated_ts >= r.started_ts) {
    facts.push(`ran ${fmtDur(r.updated_ts - r.started_ts)}`);
  }
  if (isNum(r.updated_ts)) facts.push(`${r.status === 'running' ? 'updated' : 'last update'} ${ago(r.updated_ts)}`);
  let h = `<div class="run" data-run="${esc(r.dir)}"><div class="run-head">` +
    `<strong class="mono">${esc(r.run_id)}</strong>${stWord(r.status)}` +
    (r.experiment ? `<span class="dim">${esc(r.experiment)}</span>` : '') +
    (r.stale ? `<span class="warn">No update for ${ago(r.updated_ts, '')}. It may have stalled or crashed.</span>` : '') +
    '</div>';
  h += `<div class="bar is-${cls}"><i style="width:${pct === null ? 0 : pct.toFixed(2)}%"></i></div>`;
  h += `<div>${facts.join(' · ') || '<span class="dim">no progress numbers</span>'}</div>`;
  if (r.latest && r.latest.length) {
    h += '<dl class="latest">' + r.latest.map(([k, v]) =>
      `<div><dt>${esc(k)}</dt> <dd class="mono">${esc(fmtNum(v, 6))}</dd></div>`).join('') + '</dl>';
  }
  const c = r.charts;
  if (c && c.columns && c.columns.length && c.x.length > 1) {
    let charts = `<div class="charts">${c.columns.map((name) => chartHtml(name, c)).join('')}</div>`;
    if (c.omitted && c.omitted.length) {
      charts += `<p class="dim small">Not charted: ${esc(c.omitted.join(', '))}.</p>`;
    }
    // Finished runs keep their charts folded so the running ones stay near the top.
    h += r.status === 'running' ? charts
      : `<details data-k="charts-${esc(r.dir)}"><summary>Charts (${fmtNum(c.rows)} rows in metrics.csv)</summary>${charts}</details>`;
  } else if (c && c.x && c.x.length <= 1) {
    h += '<p class="dim small">metrics.csv has fewer than two rows so far.</p>';
  }
  return h + '</div>';
}

function renderRuns(s) {
  const runs = s.runs || { total: 0, counts: {}, detailed: [], listed: [] };
  put('runs-body', keyOf(runs), () => {
    chartData.clear();
    if (!runs.total) return empty('No runs yet. A run appears here once it writes <code>runs/&lt;name&gt;/progress.json</code>.');
    for (const r of runs.detailed) if (r.charts) chartData.set(r.dir, r.charts);
    const counts = Object.entries(runs.counts).map(([k, n]) => `${fmtNum(n)} ${esc(k)}`).join(', ');
    let h = `<p class="sum">${plural(runs.total, 'run')}: ${counts}.` +
      (runs.stale ? ` <span class="warn">${plural(runs.stale, 'running run')} silent for over ` +
        `${fmtDur(s.limits.run_stale_s)}.</span>` : '') + '</p>';
    h += runs.detailed.map(runHtml).join('');
    if (runs.listed.length) {
      h += '<details data-k="more-runs"><summary>' + plural(runs.listed.length + runs.not_shown, 'more run') +
        '</summary><table><thead><tr><th>Run</th><th>Experiment</th><th>Status</th><th class="num">Progress</th>' +
        '<th class="num">Step</th><th class="num">Steps/s</th><th>Updated</th></tr></thead><tbody>' +
        runs.listed.map((r) => `<tr><td class="mono">${esc(r.run_id)}</td><td>${esc(r.experiment)}</td>` +
          `<td>${stWord(r.status)}${r.stale ? ' <span class="warn">silent</span>' : ''}</td>` +
          `<td class="num">${isNum(r.frac) ? (r.frac * 100).toFixed(1) + '%' : ''}</td>` +
          `<td class="num">${isNum(r.step) ? fmtNum(r.step) : ''}</td>` +
          `<td class="num">${isNum(r.steps_per_sec) ? fmtNum(r.steps_per_sec) : ''}</td>` +
          `<td class="nowrap">${ago(r.updated_ts)}</td></tr>`).join('') + '</tbody></table>' +
        (runs.not_shown ? `<p class="dim small">${fmtNum(runs.not_shown)} older runs not listed.</p>` : '') +
        '</details>';
    }
    return h;
  });
  applyHover();
}

// Crosshair shared by all charts of one run: same step, every metric.
function applyHover() {
  for (const block of document.querySelectorAll('#runs-body .run')) {
    const charts = chartData.get(block.dataset.run);
    const active = hover && hover.run === block.dataset.run && charts;
    let idx = -1;
    if (active) {
      let best = Infinity;
      charts.x.forEach((x, i) => { const d = Math.abs(x - hover.x); if (d < best) { best = d; idx = i; } });
    }
    for (const el of block.querySelectorAll('.chart[data-col]')) {
      const hair = el.querySelector('.hair'), dot = el.querySelector('.hdot'), val = el.querySelector('.cval');
      if (!hair) continue;
      const ys = charts ? charts.series[el.dataset.col] || [] : [];
      const g = active ? chartGeom(charts.x, ys) : null;
      if (!g || idx < 0) {
        hair.setAttribute('visibility', 'hidden');
        dot.setAttribute('visibility', 'hidden');
        if (val.dataset.rest !== undefined) { val.textContent = val.dataset.rest; delete val.dataset.rest; }
        continue;
      }
      if (val.dataset.rest === undefined) val.dataset.rest = val.textContent;
      const px = g.sx(charts.x[idx]).toFixed(1);
      hair.setAttribute('x1', px); hair.setAttribute('x2', px); hair.setAttribute('visibility', 'visible');
      if (isNum(ys[idx])) {
        dot.setAttribute('cx', px); dot.setAttribute('cy', g.sy(ys[idx]).toFixed(1));
        dot.setAttribute('visibility', 'visible');
      } else {
        dot.setAttribute('visibility', 'hidden');
      }
      val.textContent = `${fmtNum(ys[idx], 6)} at ${charts.x_name} ${fmtNum(charts.x[idx])}`;
    }
  }
}

function onChartMove(ev) {
  const svg = ev.target.closest ? ev.target.closest('.chart svg') : null;
  const block = svg && svg.closest('.run');
  const charts = block && chartData.get(block.dataset.run);
  if (!charts) { if (hover) { hover = null; applyHover(); } return; }
  const g = chartGeom(charts.x, charts.x);
  if (!g) return;
  const rect = svg.getBoundingClientRect();
  const px = (ev.clientX - rect.left) / rect.width * CW;
  const f = Math.max(0, Math.min(1, (px - PL) / (CW - PL - PR)));
  hover = { run: block.dataset.run, x: g.x0 + f * (g.x1 - g.x0) };
  applyHover();
}

// --------------------------------------------------------------- experiments

function renderExperiments(s) {
  const exps = s.experiments || [];
  const perExp = (s.runs || {}).per_experiment || {};
  put('experiments-body', keyOf(exps, perExp), () => {
    if (!exps.length) return empty('No experiments yet (<code>lab/experiments/exp-*/</code>).');
    return exps.map((e) => {
      const runs = perExp[e.id] || perExp[e.dir];
      const passed = e.checks.filter((c) => c.pass).length;
      const links = [];
      if (e.readme) links.push(`<a href="#" data-doc="${esc(e.readme)}">Preregistration</a>`);
      if (runs) links.push(`${plural(runs.total, 'run')}${runs.running ? `, ${runs.running} running` : ''}`);
      if (e.result_error) links.push('<span class="warn">result.json is not valid JSON</span>');
      else if (!e.has_result) links.push('no result.json yet');
      let h = `<div class="exp"><div class="exp-head"><strong class="mono">${esc(e.id)}</strong>` +
        `<strong>${esc(e.title || e.dir)}</strong>${stWord(e.status)}` +
        `<span class="dim">${links.join(' · ')}</span></div>`;
      if (e.summary) h += `<p>${esc(e.summary)}</p>`;
      if (e.checks.length || e.metrics.length) {
        h += '<div class="exp-cols"><div>';
        if (e.checks.length) {
          h += `<p class="sub">Checks: ${passed} of ${e.checks.length} pass</p><table class="checks"><tbody>` +
            e.checks.map((c) => `<tr><td>${c.pass ? 'pass' : '<span class="st-bad">FAIL</span>'}</td>` +
              `<td>${esc(c.name)}</td><td class="dim wrap">${esc(c.detail)}</td></tr>`).join('') + '</tbody></table>';
        }
        h += '</div><div>';
        if (e.metrics.length) {
          h += '<p class="sub">Metrics</p><table><tbody>' + e.metrics.map(([k, v]) =>
            `<tr><td>${esc(k)}</td><td class="num mono wrap">${esc(fmtNum(v, 6))}</td></tr>`).join('') + '</tbody></table>';
        }
        h += '</div></div>';
      }
      const shown = e.media.filter((m) => m.exists);
      const missing = e.media.filter((m) => !m.exists);
      if (shown.length) h += `<div class="thumbs">${shown.map((m) => thumb(m, esc(m.name))).join('')}</div>`;
      if (missing.length) {
        h += `<p class="dim small">Listed in result.json but not found: ${esc(missing.map((m) => m.name).join(', '))}.</p>`;
      }
      return h + '</div>';
    }).join('');
  });
}

// ------------------------------------------------------------------- samples

function renderSamples(s) {
  const sm = s.samples || { total: 0, items: [] };
  const LIMIT = 24;
  put('samples-body', keyOf(sm, ui.showAllSamples), () => {
    if (!sm.items.length) {
      return empty('No samples yet. Media listed in an experiment\'s result.json, or any image or video in <code>lab/samples/</code>, shows up here.');
    }
    const items = ui.showAllSamples ? sm.items : sm.items.slice(0, LIMIT);
    let h = '<div class="gallery">' + items.map((m) =>
      thumb(m, `${esc(m.name)}<br>${esc(m.source)}<br>${esc(fmtDate(m.ts))}`)).join('') + '</div>';
    if (sm.items.length > LIMIT) {
      h += `<p class="more"><button type="button" data-toggle="showAllSamples">` +
        (ui.showAllSamples ? `Show newest ${LIMIT}` : `Show all ${sm.items.length}`) + '</button>' +
        (sm.total > sm.items.length ? ` <span class="dim">(${fmtNum(sm.total)} files in total)</span>` : '') + '</p>';
    }
    return h;
  });
}

// --------------------------------------------------------------------- tests

function renderTests(s) {
  const t = s.tests;
  put('tests-body', keyOf(t), () => {
    if (!t) return empty('No test report yet (<code>lab/tests.json</code>).');
    const failed = t.tests.filter((x) => x.outcome === 'failed');
    const row = (x) => `<tr><td class="nowrap">${x.outcome === 'failed' ? '<span class="st-bad">FAIL</span>' : esc(x.outcome)}</td>` +
      `<td class="mono wrap">${esc(x.name)}</td><td class="dim wrap">${esc(x.detail)}</td></tr>`;
    let h = `<p><strong>${fmtNum(t.passed)} passed</strong>, ` +
      (t.failed > 0 ? `<span class="warn">${fmtNum(t.failed)} failed</span>` : '0 failed') +
      (t.skipped ? `, ${fmtNum(t.skipped)} skipped` : '') +
      (isNum(t.ts) ? ` <span class="dim">· ran ${esc(fmtDate(t.ts))} (${ago(t.ts)})</span>`
        : (t.time ? ` <span class="dim">· ran ${esc(t.time)}</span>` : '')) + '</p>';
    if (failed.length) h += `<table><tbody>${failed.map(row).join('')}</tbody></table>`;
    if (t.tests.length) {
      h += `<details data-k="all-tests"><summary>All ${plural(t.tests.length, 'test')}</summary>` +
        `<table><tbody>${t.tests.map(row).join('')}</tbody></table></details>`;
    }
    return h;
  });
}

// ------------------------------------------------- decisions, handoff, log, git

function renderDecisions(s) {
  const d = s.decisions || { items: [] };
  put('decisions-body', keyOf(d), () => {
    if (!d.items.length) return empty('No decisions recorded yet (<code>docs/DECISIONS.md</code>).');
    const num = (x) => { const m = /\d+/.exec(x.id); return m ? Number(m[0]) : -1; };
    const items = d.items.map((x, i) => [x, i]).sort((a, b) => num(b[0]) - num(a[0]) || b[1] - a[1])
      .map((p) => p[0]);                           // highest ADR number (newest) first
    const unindexed = items.filter((x) => !x.indexed).length;
    return '<table><tbody>' + items.map((x) =>
      `<tr><td class="nowrap">${x.path && x.exists
        ? `<a href="#" data-doc="${esc(x.path)}">${esc(x.id)}</a>` : esc(x.id)}</td>` +
      `<td class="nowrap dim">${esc(x.date)}</td><td>${esc(x.summary)}` +
      (x.path && !x.exists ? ' <span class="warn">file missing</span>' : '') +
      (!x.indexed ? ' <span class="dim">(not in DECISIONS.md)</span>' : '') + '</td></tr>').join('') +
      '</tbody></table>' +
      (unindexed && !d.present ? '<p class="dim small">docs/DECISIONS.md does not exist yet; listing files in docs/adr/.</p>' : '');
  });
}

function renderHandoff(s) {
  const h = s.handoff;
  put('handoff-body', keyOf(h), () => {
    if (!h) return empty('No handoff yet (<code>handoffs/CURRENT.md</code>).');
    return `<p class="dim small"><span class="mono">${esc(h.path)}</span> · changed ${esc(fmtDate(h.ts))} (${ago(h.ts)})</p>` +
      `<div class="md">${md(h.text, h.path, 2)}</div>`;
  });
}

function renderLog(s) {
  const log = s.log;
  const LIMIT = 8;
  put('log-body', keyOf(log, ui.showAllLog), () => {
    if (!log) return empty('No lab log yet (<code>lab/LOG.md</code>).');
    if (!log.entries.length) return empty('lab/LOG.md has no entries yet. An entry starts with <code>## YYYY-MM-DD HH:MM — title</code>.');
    const entries = ui.showAllLog ? log.entries : log.entries.slice(0, LIMIT);
    let h = entries.map((e) => `<div class="entry"><h3><span class="mono dim">${esc((e.date + ' ' + e.time).trim())}</span>` +
      `${mdInline(e.title, 'lab/LOG.md')}</h3><div class="md">${md(e.body, 'lab/LOG.md', 3)}</div></div>`).join('');
    if (log.entries.length > LIMIT) {
      h += `<p class="more"><button type="button" data-toggle="showAllLog">` +
        (ui.showAllLog ? `Show newest ${LIMIT}` : `Show all ${log.entries.length} entries`) + '</button>' +
        (log.total > log.entries.length ? ` <span class="dim">(${log.total} in the file)</span>` : '') + '</p>';
    }
    return h;
  });
}

function renderCommits(s) {
  const g = s.git || { commits: [], note: '' };
  put('commits-body', keyOf(g), () => {
    if (!g.commits.length) return empty(esc(g.note || 'No commits.'));
    return '<table><tbody>' + g.commits.map((c) =>
      `<tr><td class="mono nowrap">${esc(c.hash)}</td><td class="nowrap dim">${esc(fmtDate(c.ts))}</td>` +
      `<td class="wrap">${esc(c.subject)}</td></tr>`).join('') + '</tbody></table>';
  });
}

// ------------------------------------------------------------------- polling

// Keep the section at the top of the window in place when content above it changes height.
function keepScroll(fn) {
  let anchor = null, before = 0;
  if (window.scrollY > 0) {
    for (const sec of document.querySelectorAll('main > section')) {
      const r = sec.getBoundingClientRect();
      if (r.bottom > 0) { anchor = sec; before = r.top; break; }
    }
  }
  fn();
  if (anchor) {
    const delta = anchor.getBoundingClientRect().top - before;
    if (Math.abs(delta) > 0.5) window.scrollBy(0, delta);
  }
}

function render(s) {
  ui.state = s;
  keepScroll(() => {
    renderHead(s); renderToc(s); renderMilestones(s); renderRuns(s); renderExperiments(s);
    renderSamples(s); renderTests(s); renderDecisions(s); renderHandoff(s); renderLog(s); renderCommits(s);
    put('foot', keyOf(s.root), () => `Reading <span class="mono">${esc(s.root)}</span> · read-only · refreshes every ${POLL_MS / 1000} s`);
    tick();
  });
}

function setConn(ok) {
  const el = $('conn');
  if (ok) {
    el.className = 'dim';
    el.textContent = `Live · data from ${new Date(ui.lastOk).toLocaleTimeString('en-GB')}`;
  } else {
    el.className = 'warn';
    el.textContent = ui.lastOk
      ? `Dashboard server not responding. Showing data from ${new Date(ui.lastOk).toLocaleTimeString('en-GB')}.`
      : 'Dashboard server not responding.';
  }
}

async function refresh() {
  try {
    const res = await fetch('/api/state', { cache: 'no-store' });
    if (!res.ok) throw new Error('HTTP ' + res.status);
    const s = await res.json();
    if (isNum(s.server_now)) ui.clockOffset = s.server_now - Date.now() / 1000;
    ui.lastOk = Date.now();
    render(s);
    setConn(true);
  } catch (e) {
    setConn(false);
    tick();
  }
}

async function poll() {
  if (!document.hidden) await refresh();   // a hidden tab catches up when it is shown again
  setTimeout(poll, POLL_MS);
}

// ------------------------------------------------------------------ overlays

let docToken = 0;
async function openDoc(path) {
  const token = ++docToken;
  $('doc').hidden = false;
  $('doc-path').textContent = path;
  $('doc-body').innerHTML = '<p class="dim">Loading…</p>';
  try {
    const res = await fetch('/api/doc?path=' + encodeURIComponent(path), { cache: 'no-store' });
    const data = await res.json();
    if (token !== docToken) return;
    $('doc-body').innerHTML = res.ok ? md(data.text, path, 0)
      : `<p class="warn">Cannot open ${esc(path)}: ${esc(data.error || res.status)}.</p>`;
  } catch (e) {
    if (token === docToken) $('doc-body').innerHTML = `<p class="warn">Cannot open ${esc(path)}.</p>`;
  }
  $('doc').querySelector('.panel').scrollTop = 0;
}

function openMedia(url, kind, caption) {
  const box = $('light-media');
  box.textContent = '';
  const el = document.createElement(kind === 'video' ? 'video' : 'img');
  if (kind === 'video') { el.controls = true; el.loop = true; el.muted = true; el.autoplay = true; el.playsInline = true; }
  el.src = url;
  box.appendChild(el);
  $('light-cap').textContent = caption || '';
  $('light').hidden = false;
}

function closeOverlays() {
  $('doc').hidden = true;
  $('light').hidden = true;
  $('light-media').textContent = '';
  docToken++;
}

document.addEventListener('click', (ev) => {
  if (ev.metaKey || ev.ctrlKey || ev.shiftKey || ev.button !== 0) return;
  const t = ev.target;
  const doc = t.closest('[data-doc]');
  if (doc) { ev.preventDefault(); openDoc(doc.dataset.doc); return; }
  const media = t.closest('[data-media]');
  if (media) { ev.preventDefault(); openMedia(media.dataset.media, media.dataset.kind, media.dataset.cap); return; }
  const toggle = t.closest('[data-toggle]');
  if (toggle) { ui[toggle.dataset.toggle] = !ui[toggle.dataset.toggle]; if (ui.state) render(ui.state); return; }
  if (t.closest('[data-close]') || t.classList.contains('overlay') || t.id === 'light-media') closeOverlays();
});
document.addEventListener('keydown', (ev) => { if (ev.key === 'Escape') closeOverlays(); });
document.addEventListener('visibilitychange', () => { if (!document.hidden && Date.now() - ui.lastOk > POLL_MS) refresh(); });
$('runs-body').addEventListener('pointermove', onChartMove);
$('runs-body').addEventListener('pointerleave', () => { if (hover) { hover = null; applyHover(); } });

poll();
