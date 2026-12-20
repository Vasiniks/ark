/* ARK dashboard client. Vanilla JS, no build step.

   One small /api/state poll drives every view; a view asks for more only while
   it is open (an experiment's full result, a run group's rows, chart data).
   Sections are re-rendered only when the data they show has changed. */
'use strict';

const POLL_MS = 5000;
const $ = (id) => document.getElementById(id);

const ui = {
  state: null, etag: '', clockOffset: 0, lastOk: 0,
  route: { name: 'overview', arg: '' },
  refs: { adr: new Map(), exp: new Map(), docs: new Set(), key: '' },
  sampleKind: 'all', sampleSource: 'all', showAllSamples: false, showAllLog: false,
  live: null, liveStamp: '',  // /api/live body while the Runs view is open
  exp: new Map(),             // experiment dir -> { stamp, data }
  group: new Map(),           // group name -> { stamp, data }
  run: new Map(),             // run dir -> /api/run body
  openRuns: new Set(),        // run rows expanded in the group view
  doc: { path: '', data: null, error: '' },
};
const lastKey = {};           // section id -> key of what is on screen
const chartData = new Map();  // run dir -> charts object from the API
let hover = null;             // { run, x } while the pointer is over a chart
let gallery = { items: [], at: 0 };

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

function fmtSize(n) {
  if (!isNum(n)) return '';
  if (n < 1024) return `${n} B`;
  if (n < 1048576) return `${(n / 1024).toFixed(n < 10240 ? 1 : 0)} KB`;
  return `${(n / 1048576).toFixed(1)} MB`;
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
  done: 'ok', passed: 'ok', held: 'ok', decided: 'ok',
  active: 'on', running: 'on', proposed: 'on',
  failed: 'bad', blocked: 'bad', error: 'bad', crashed: 'bad', unreadable: 'bad',
  analysed: 'mid', rejected: 'mid', superseded: 'mid',
};
const stClass = (s) => STATUS_CLASS[String(s || '').toLowerCase()] || 'dim';
// A status is always a word; the mark and colour are only a second cue.
const stWord = (s, cls) => `<span class="st st-${cls || stClass(s)}">${esc(s || 'unknown')}</span>`;
const plural = (n, one, many) => `${fmtNum(n)} ${n === 1 ? one : (many || one + 's')}`;
const docHref = (path) => '#/doc/' + String(path).split('/').map(encodeURIComponent).join('/');
const expHref = (dir) => '#/experiments/' + encodeURIComponent(dir);
const groupHref = (name) => '#/runs/' + encodeURIComponent(name);

// ------------------------------------------------------------------ markdown
// Small renderer: headings, lists, bold/italic, code, tables, quotes, links.
// All source text is HTML-escaped before any tag is produced.

const MEDIA_RE = /\.(png|gif|jpe?g|webp|svg|mp4|webm)$/i;
const MEDIA_DIR_RE = /^(lab\/experiments|lab\/samples|runs)\//;
const DOC_DIR_RE = /^(docs|lab|handoffs)\/|^(README|CLAUDE)\.md$/;
const REF_RE = /((?:docs|lab|handoffs)\/[\w.\/-]+\.md)|(?<![\w\/-])(ADR-\d{3,4}|exp-\d{3}[a-z]?)(?![\w])/g;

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
    .replace(/~~([^~\n]+?)~~/g, '<s>$1</s>')
    .replace(/\*\*([^*\n]+?)\*\*/g, '<strong>$1</strong>')
    .replace(/(^|[^\w*])\*([^*\s][^*\n]*?)\*(?![\w*])/g, '$1<em>$2</em>')
    .replace(/(^|[^\w])_([^_\s][^_\n]*?)_(?!\w)/g, '$1<em>$2</em>');
}

// "ADR-0018", "exp-007" and "docs/STRATEGY.md" in running text become links
// to the record they name, when that record exists.
function refTarget(word) {
  if (word.endsWith('.md')) return ui.refs.docs.has(word) ? docHref(word) : null;
  const adr = ui.refs.adr.get(word);
  if (adr) return docHref(adr);
  const exp = ui.refs.exp.get(word);
  return exp ? expHref(exp) : null;
}
const refLinks = (escaped, wrap, base) => escaped.replace(REF_RE, (m) => {
  const href = refTarget(m);
  return href && href !== docHref(base || '') ? wrap(`<a href="${esc(href)}">${m}</a>`) : m;   // no link to itself
});
// Plain (non-markdown) text with those references linked.
const refs = (text) => refLinks(esc(text), (h) => h);

function linkHtml(textHtml, hrefEsc, base) {
  const href = unesc(hrefEsc);
  if (/^(https?:\/\/|mailto:)/i.test(href)) {
    return `<a href="${esc(href)}" target="_blank" rel="noopener noreferrer">${textHtml}</a>`;
  }
  if (href.startsWith('#') || /^[a-z][a-z0-9+.-]*:/i.test(href)) return textHtml;
  const path = resolvePath(base, href);
  if (path && /\.md$/i.test(path) && DOC_DIR_RE.test(path)) {
    return `<a href="${esc(docHref(path))}">${textHtml}</a>`;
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
  s = refLinks(s, hold, base);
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
// Split a table row on pipes, leaving escaped pipes (\|) inside their cell.
const tableCells = (line) => line.trim().replace(/^\|/, '').replace(/([^\\])\|$/, '$1')
  .split(/(?<!\\)\|/).map((c) => c.trim().replace(/\\\|/g, '|'));

function mdList(lines, i, out, base) {
  const stack = [];
  let afterBlank = false;
  while (i < lines.length) {
    const line = lines[i];
    const m = line.match(LIST_RE);
    if (m) {
      afterBlank = false;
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
      // Text that continues an item. Its indent says which item: one that is
      // indented no deeper than a nested list belongs to that list's parent.
      const indent = line.match(/^\s*/)[0].replace(/\t/g, '    ').length;
      while (stack.length > 1 && indent <= stack[stack.length - 1].indent) out.push(`</li></${stack.pop().tag}>`);
      if (afterBlank) {                               // a further paragraph of the item
        const buf = [];
        while (i < lines.length && lines[i].trim() && /^\s+\S/.test(lines[i]) && !LIST_RE.test(lines[i])) buf.push(lines[i++].trim());
        out.push('<p>' + mdInline(buf.join(' '), base) + '</p>');
        afterBlank = false;
      } else {
        out.push(' ' + mdInline(line.trim(), base));  // wrapped item text
        i++;
      }
    } else if (!line.trim() && i + 1 < lines.length && (LIST_RE.test(lines[i + 1]) || /^\s+\S/.test(lines[i + 1]))) {
      afterBlank = true;                              // blank line inside a list
      i++;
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
      out.push('<div class="scroll"><table><thead><tr>' + head.map((c) => `<th>${mdInline(c, base)}</th>`).join('') +
        '</tr></thead><tbody>' + rows.map((r) => '<tr>' +
          head.map((_, k) => `<td>${mdInline(r[k] || '', base)}</td>`).join('') + '</tr>').join('') +
        '</tbody></table></div>');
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
  if (lastKey[id] === key) return false;
  lastKey[id] = key;
  const el = $(id);
  const open = new Map();
  for (const d of el.querySelectorAll('details[data-k]')) open.set(d.dataset.k, d.open);
  el.innerHTML = build();
  for (const d of el.querySelectorAll('details[data-k]')) {
    if (open.has(d.dataset.k)) d.open = open.get(d.dataset.k);
  }
  return true;
}
const keyOf = (...parts) => JSON.stringify(parts);
const empty = (text) => `<p class="empty">${text}</p>`;
// A section heading: title, an optional count or note, an optional link on the right.
const sh = (title, note, link) => `<header class="sh"><h2>${title}</h2>` +
  (note ? `<span class="sh-note">${note}</span>` : '') + (link ? `<span class="sh-link">${link}</span>` : '') + '</header>';

function thumb(m, caption) {
  const inner = m.kind === 'video'
    ? `<video src="${esc(m.url)}#t=0.1" muted loop playsinline preload="metadata"></video>`
    : `<img src="${esc(m.url)}" alt="" loading="lazy">`;
  return `<a class="thumb" href="${esc(m.url)}" data-media="${esc(m.url)}" data-kind="${esc(m.kind)}" ` +
    `data-cap="${esc(m.path)}"><span class="frame">${inner}</span><span class="cap">${caption}</span></a>`;
}

// ---------------------------------------------------------------- navigation

const NAV = [
  ['overview', 'Overview'], ['strategy', 'Strategy'], null,
  ['experiments', 'Experiments'], ['runs', 'Runs'], ['samples', 'Samples'], null,
  ['decisions', 'Decisions'], ['log', 'Lab log'], ['tests', 'Tests'], ['commits', 'Commits'], null,
  ['docs', 'Documents'],
];
const VIEW_OF = { overview: 'v-overview', strategy: 'v-strategy', experiments: 'v-experiments',
  experiment: 'v-experiment', runs: 'v-runs', group: 'v-group', samples: 'v-samples',
  decisions: 'v-decisions', log: 'v-log', tests: 'v-tests', commits: 'v-commits', docs: 'v-docs', doc: 'v-doc' };

function parseRoute() {
  const parts = location.hash.replace(/^#\/?/, '').split('/').filter(Boolean).map((p) => {
    try { return decodeURIComponent(p); } catch (e) { return p; }
  });
  const name = parts[0] || 'overview';
  const arg = parts.slice(1).join('/');
  if (name === 'experiments' && arg) return { name: 'experiment', arg, nav: 'experiments' };
  if (name === 'runs' && arg) return { name: 'group', arg, nav: 'runs' };
  if (name === 'doc' && arg) return { name: 'doc', arg, nav: arg === 'docs/STRATEGY.md' ? 'strategy' : 'docs' };
  return VIEW_OF[name] && !['experiment', 'group', 'doc'].includes(name)
    ? { name, arg: '', nav: name } : { name: 'overview', arg: '', nav: 'overview' };
}

function renderNav(s) {
  const runs = s.runs || {};
  const running = (runs.counts || {}).running || 0;
  const t = s.tests;
  const docs = (s.docs || []).reduce((n, g) => n + g.items.length, 0);
  const notes = {
    experiments: [String((s.experiments || []).length)],
    runs: running ? [`${running} running`, 'on'] : [fmtNum(runs.total || 0)],
    samples: [String((s.samples || {}).total || 0)],
    decisions: [String(((s.decisions || {}).items || []).length)],
    log: [s.log ? String(s.log.total) : '0'],
    tests: t ? (t.failed > 0 ? [`${fmtNum(t.failed)} failed`, 'bad'] : [fmtNum(t.passed)]) : [''],
    docs: [String(docs)],
  };
  put('nav', keyOf(notes, ui.route.nav), () => NAV.map((item) => {
    if (!item) return '<hr>';
    const [id, label] = item;
    const [note, cls] = notes[id] || [''];
    return `<a href="#/${id}"${ui.route.nav === id ? ' aria-current="page"' : ''}>` +
      `<span>${label}</span>${note ? `<span class="n${cls ? ' st-' + cls : ''}">${esc(note)}</span>` : ''}</a>`;
  }).join(''));
  put('root', keyOf(s.root), () => esc(s.root || ''));
}

// ------------------------------------------------------------------ overview

function attention(s) {
  const items = [];
  const st = s.status, t = s.tests, runs = s.runs || {};
  if (t && t.failed > 0) items.push(`<a href="#/tests">${plural(t.failed, 'test')} failed</a> in the last test run.`);
  const failed = (runs.problems || []).filter((r) => !r.stale);
  const silent = (runs.problems || []).filter((r) => r.stale);
  if (failed.length) {
    items.push(`${plural(runs.failed, 'run')} failed: ` + failed.slice(0, 4).map((r) =>
      `<a class="mono" href="${groupHref(r.experiment || '(no experiment)')}">${esc(r.dir)}</a>`).join(', ') +
      (runs.failed > 4 ? ' and more.' : '.'));
  }
  if (silent.length) {
    items.push(`${plural(runs.stale, 'running run')} silent for over ${fmtDur(s.limits.run_stale_s)} ` +
      `(${silent.slice(0, 3).map((r) => `<span class="mono">${esc(r.dir)}</span>`).join(', ')}). They may have stalled or crashed.`);
  }
  if (st && st.stale) {
    items.push(`<span class="mono">lab/status.json</span> has not changed for ${ago(st.updated_ts, '')}. ` +
      'The focus and next steps below may be out of date, or the session may have stopped.');
  }
  for (const e of s.errors || []) items.push(`Data problem: <span class="mono">${esc(e)}</span>`);
  return items;
}

function renderOverview(s) {
  const st = s.status, runs = s.runs || { groups: [], counts: {} }, t = s.tests;
  const R = ui.refs.key;

  const att = attention(s);
  put('ov-attention', keyOf(att), () => att.length
    ? `<div class="attention" role="status"><h2>Needs attention</h2><ul>${att.map((a) => `<li>${a}</li>`).join('')}</ul></div>` : '');

  put('ov-focus', keyOf(st && [st.current_focus, st.updated_ts, st.updated_from_mtime], R), () => {
    if (!st) return '<p class="focus dim">No status yet. The session writes <code>lab/status.json</code>.</p>';
    return '<p class="eyebrow">Current focus <span class="dim">· status written ' +
      (isNum(st.updated_ts) ? `${esc(fmtDate(st.updated_ts))} (${ago(st.updated_ts)})${st.updated_from_mtime ? ', from file time' : ''}`
        : 'at an unknown time') + '</span></p>' +
      `<p class="focus">${st.current_focus ? refs(st.current_focus) : '<span class="dim">No current focus set.</span>'}</p>`;
  });

  const exps = s.experiments || [];
  const commit = ((s.git || {}).commits || [])[0];
  put('ov-vitals', keyOf(runs.counts, runs.total, runs.failed, runs.stale, runs.last_updated_ts,
    t && [t.passed, t.failed, t.skipped, t.ts, t.time], exps.map((e) => e.status), commit, (s.git || {}).note), () => {
    const running = runs.counts.running || 0;
    const cell = (label, href, big, cls, sub) => `<a class="vital" href="${href}"><span class="vital-label">${label}</span>` +
      `<span class="vital-big${cls ? ' st-' + cls : ''}">${big}</span><span class="vital-sub">${sub}</span></a>`;
    const by = {};
    for (const e of exps) by[e.status] = (by[e.status] || 0) + 1;
    const order = ['failed', 'passed', 'analysed', 'running', 'preregistered'];
    const expSub = Object.keys(by).sort((a, b) => (order.indexOf(a) + 99) % 99 - (order.indexOf(b) + 99) % 99)
      .map((k) => `${by[k]} ${esc(k)}`).join(' · ');
    return '<div class="vitals">' +
      cell('Runs', '#/runs', running ? `${fmtNum(running)} running` : 'Idle', running ? 'on' : '',
        runs.total ? `${fmtNum(runs.counts.done || 0)} finished · ` +
          (runs.failed ? `<span class="st-bad">${fmtNum(runs.failed)} failed</span>` : '0 failed') +
          (!running && isNum(runs.last_updated_ts) ? ` · last ${ago(runs.last_updated_ts)}` : '') : 'no runs yet') +
      cell('Tests', '#/tests', t ? (t.failed > 0 ? `${fmtNum(t.failed)} failed` : `${fmtNum(t.passed)} passed`) : 'No report',
        t && t.failed > 0 ? 'bad' : '',
        t ? (t.failed > 0 ? `${fmtNum(t.passed)} passed` : '0 failed') + (t.skipped ? ` · ${fmtNum(t.skipped)} skipped` : '') +
          (isNum(t.ts) ? ` · ran ${ago(t.ts)}` : '') : 'lab/tests.json is missing') +
      cell('Experiments', '#/experiments', fmtNum(exps.length), '', expSub || 'none yet') +
      cell('Latest commit', '#/commits', commit ? `<span class="mono">${esc(commit.hash)}</span>` : '–', '',
        commit ? `${ago(commit.ts)} · ${esc(commit.subject)}` : esc((s.git || {}).note || 'no commits')) +
      '</div>';
  });

  put('ov-running', keyOf(runs.groups, runs.total), () => {
    const active = runs.groups.filter((g) => g.running > 0);
    if (!runs.total) return sh('Runs') + empty('No runs yet. A run appears once it writes <code>runs/&lt;name&gt;/progress.json</code>.');
    if (active.length) return sh('Running now', '', '<a href="#/runs">All runs</a>') + active.map((g) => groupHtml(g)).join('');
    return sh('Runs', 'nothing is running; most recent group', '<a href="#/runs">All runs</a>') + groupHtml(runs.groups[0]);
  });

  const sg = s.strategy;
  put('ov-queue', keyOf(sg && [sg.queue, sg.queue_title, sg.ts], R), () => {
    if (!sg) return sh('Queue') + empty('No strategy yet (<code>docs/STRATEGY.md</code>).');
    if (!sg.queue.length) return sh('Queue') + empty('docs/STRATEGY.md has no ranked queue section.');
    const m = /^(.*?)\s*\((.+)\)\s*$/.exec(sg.queue_title);
    return sh(esc(m ? m[1] : sg.queue_title), m ? esc(m[2]) : '', '<a href="#/strategy">Strategy</a>') +
      '<ol class="queue">' + sg.queue.map((q) => `<li${q.done ? ' class="is-done"' : ''}><span class="qn">${q.n}</span><div>` +
        `<p>${q.done ? `<s>${mdInline(q.title, sg.path)}</s>` : `<strong>${mdInline(q.title, sg.path)}</strong>`} ${mdInline(q.text, sg.path)}</p>` +
        (q.body ? `<details data-k="q${q.n}"><summary>Details</summary><div class="md">${md(q.body, sg.path, 3)}</div></details>` : '') +
        '</div></li>').join('') + '</ol>';
  });

  put('ov-next', keyOf(st && st.next_steps, R), () => st && st.next_steps.length
    ? sh('Session next steps', 'from lab/status.json') + `<ol class="plain">${st.next_steps.map((x) => `<li><span>${refs(x)}</span></li>`).join('')}</ol>` : '');

  put('ov-alerts', keyOf(st && st.alerts, R), () => st && st.alerts.length
    ? sh('Alerts', String(st.alerts.length)) + `<ul class="alerts">${st.alerts.map((a) => `<li>${refs(a)}</li>`).join('')}</ul>` : '');

  const dec = decisionsSorted(s);
  put('ov-decisions', keyOf(dec.slice(0, 5), dec.length, R), () => {
    if (!dec.length) return sh('Recent decisions') + empty('No decisions recorded yet.');
    return sh('Recent decisions', '', `<a href="#/decisions">All ${dec.length}</a>`) + '<ul class="feed">' +
      dec.slice(0, 5).map((x) => `<li><p class="feed-head">${x.path && x.exists
        ? `<a class="mono" href="${esc(docHref(x.path))}">${esc(x.id)}</a>` : `<span class="mono">${esc(x.id)}</span>`}` +
        `${decTag(x)}<span class="dim">${esc(x.date)}</span></p>` +
        `<p class="clamp">${esc(x.summary)}</p></li>`).join('') + '</ul>';
  });

  const rv = s.reviews || [];
  put('ov-reviews', keyOf(rv.slice(0, 3), rv.length), () => rv.length
    ? sh('Independent reviews', '', `<a href="#/decisions">All ${rv.length}</a>`) + '<ul class="feed">' +
      rv.slice(0, 3).map(reviewItem).join('') + '</ul>' : '');

  const log = s.log;
  put('ov-log', keyOf(log && [log.total, log.entries.slice(0, 5).map((e) => [e.date, e.time, e.title])], R), () => {
    if (!log || !log.entries.length) return sh('Lab log') + empty('No lab log entries yet.');
    return sh('Lab log', '', `<a href="#/log">All ${log.total}</a>`) + '<ul class="feed tight">' +
      log.entries.slice(0, 5).map((e) => `<li><span class="mono dim when">${esc(e.date.slice(5))} ${esc(e.time)}</span>` +
        `<span>${mdInline(e.title, 'lab/LOG.md')}</span></li>`).join('') + '</ul>';
  });

  put('ov-milestones', keyOf(st && st.milestones, R), () => {
    if (!st || !st.milestones.length) return sh('Milestones') + empty('No milestones listed yet (<code>lab/status.json</code>).');
    const done = st.milestones.filter((m) => stClass(m.status) === 'ok').length;
    return sh('Milestones', `${done} of ${st.milestones.length} done`) + '<div class="track">' + st.milestones.map((m) =>
      `<div class="ms is-${stClass(m.status)}"><p class="ms-head"><span class="mono">${esc(m.id)}</span>${stWord(m.status)}</p>` +
      `<p class="ms-name">${esc(m.name)}</p>${m.note ? `<p class="ms-note">${refs(m.note)}</p>` : ''}</div>`).join('') + '</div>';
  });
}

function reviewBody(r) {
  const v = r.verdict.toLowerCase();
  const cls = /disagree|reject|block|unsound/.test(v) ? 'bad' : /change|caveat|partial|condition/.test(v) ? 'on' : 'ok';
  return `<p class="feed-head"><a href="${esc(docHref(r.path))}">${esc(r.title)}</a></p>` +
    `<p>${r.verdict ? `<strong class="st-${cls}">Verdict: ${esc(r.verdict)}.</strong> ` : '<span class="dim">No verdict line. </span>'}` +
    `${refs(r.summary)}</p>`;
}
const reviewItem = (r) => `<li>${reviewBody(r)}</li>`;

// One experiment's runs as a single line of progress: never one row per run.
function groupHtml(g, opts) {
  opts = opts || {};
  const pct = isNum(g.frac) ? g.frac * 100 : null;
  const cls = g.failed || g.stale ? 'bad' : g.running ? 'on' : 'ok';
  const facts = [];
  if (g.running) facts.push(`<span class="st-on">${fmtNum(g.running)} running</span>`);
  if (g.failed) facts.push(`<span class="st-bad">${fmtNum(g.failed)} failed</span>`);
  if (g.stale) facts.push(`<span class="st-bad">${fmtNum(g.stale)} silent</span>`);
  if (isNum(g.steps_per_sec)) facts.push(`${fmtNum(g.steps_per_sec, 3)} steps/s per run (median)`);
  if (isNum(g.atoms_max)) facts.push(g.atoms_min === g.atoms_max ? `${fmtNum(g.atoms_max)} atoms`
    : `${fmtNum(g.atoms_min)}–${fmtNum(g.atoms_max)} atoms`);
  if (isNum(g.ledger_error_max)) facts.push(`worst ledger error ${fmtNum(g.ledger_error_max, 2)}`);
  if (g.running && isNum(g.eta_s)) facts.push(`running ones finish in about ${fmtDur(g.eta_s)} (near ${fmtClock(now() + g.eta_s)})`);
  if (!g.running && isNum(g.started_ts) && isNum(g.updated_ts)) facts.push(`${fmtDate(g.started_ts)} to ${fmtClock(g.updated_ts)}`);
  if (isNum(g.updated_ts)) facts.push(`${g.running ? 'updated' : 'finished'} ${ago(g.updated_ts)}`);
  return `<div class="grp"><div class="grp-head">` +
    (opts.plain ? `<strong class="mono">${esc(g.experiment)}</strong>`
      : `<a class="mono strong" href="${esc(groupHref(g.experiment))}">${esc(g.experiment)}</a>`) +
    (g.exp_dir && !opts.noTitle ? `<a class="grp-title" href="${esc(expHref(g.exp_dir))}">${esc(g.exp_title)}</a>` : '<span class="grp-title"></span>') +
    `<span class="grp-count"><strong>${fmtNum(g.done)}</strong> of ${fmtNum(g.total)} runs done` +
    (pct !== null && pct < 100 ? ` · ${pct.toFixed(1)}% of steps` : '') + '</span></div>' +
    `<div class="bar is-${cls}"><i style="width:${pct === null ? 0 : pct.toFixed(2)}%"></i></div>` +
    `<p class="facts">${facts.join(' · ')}</p></div>`;
}

// ------------------------------------------------------------------ strategy

function toc(target, articleId) {
  const heads = [...$(articleId).querySelectorAll('h2')];
  heads.forEach((h, i) => { h.id = `${articleId}-h${i}`; });
  $(target).innerHTML = heads.length > 2
    ? sh('Contents') + '<ul class="toc">' + heads.map((h) => `<li><a href="#" data-jump="${h.id}">${esc(h.textContent)}</a></li>`).join('') + '</ul>' : '';
}

function renderStrategy(s) {
  const sg = s.strategy;
  put('st-meta', keyOf(sg && sg.ts), () => sg
    ? `<span class="mono">${esc(sg.path)}</span> · changed ${esc(fmtDate(sg.ts))} (${ago(sg.ts)})` : '');
  if (put('st-doc', keyOf(sg && sg.text, ui.refs.key), () => sg ? md(sg.text, sg.path, 0)
    : empty('No strategy yet (<code>docs/STRATEGY.md</code>).'))) toc('st-toc', 'st-doc');
  const rv = s.reviews || [];
  put('st-reviews', keyOf(rv), () => sh('Independent reviews', String(rv.length || '')) + (rv.length
    ? `<ul class="feed">${rv.map(reviewItem).join('')}</ul>` : empty('No reviews yet (<code>docs/reviews/</code>).')));
}

// --------------------------------------------------------------- experiments

const groupsOf = (s, dir) => ((s.runs || {}).groups || []).filter((g) => g.exp_dir === dir);

function renderExperiments(s) {
  const exps = (s.experiments || []).slice().reverse();     // newest first
  put('ex-meta', keyOf(exps.map((e) => e.status)), () => {
    const by = {};
    for (const e of exps) by[e.status] = (by[e.status] || 0) + 1;
    return exps.length ? Object.entries(by).map(([k, n]) => `${n} ${esc(k)}`).join(' · ') + ' · newest first' : '';
  });
  put('ex-list', keyOf(exps, (s.runs || {}).groups, ui.refs.key), () => {
    if (!exps.length) return empty('No experiments yet (<code>lab/experiments/exp-*/</code>).');
    return '<table class="rows"><thead><tr><th>Experiment</th><th>Question and result</th><th>Status</th>' +
      '<th class="num">Checks</th><th class="num">Predictions</th><th class="num">Runs</th><th class="num">Media</th>' +
      '<th>Changed</th></tr></thead><tbody>' + exps.map((e) => {
      const gs = groupsOf(s, e.dir);
      const total = gs.reduce((n, g) => n + g.total, 0), running = gs.reduce((n, g) => n + g.running, 0);
      const result = e.summary ? esc(e.summary) : mdInline(e.result_lines.join(' '), '').replace(/<\/?a[^>]*>/g, '');
      return `<tr data-href="${esc(expHref(e.dir))}"><td class="nowrap"><a class="mono strong" href="${esc(expHref(e.dir))}">${esc(e.id)}</a></td>` +
        `<td><p class="row-title">${esc(e.title || e.dir)}</p>${result ? `<p class="row-sub clamp">${result}</p>` : ''}</td>` +
        `<td class="nowrap">${stWord(e.status)}</td>` +
        `<td class="num nowrap">${e.checks_total ? (e.checks_pass < e.checks_total ? `<span class="st-bad">${e.checks_pass} / ${e.checks_total}</span>` : `${e.checks_pass} / ${e.checks_total}`) : '<span class="dim">–</span>'}</td>` +
        `<td class="num nowrap">${e.pred_total ? `${e.pred_held} / ${e.pred_total} held` : '<span class="dim">–</span>'}</td>` +
        `<td class="num nowrap">${total ? fmtNum(total) + (running ? ` <span class="st-on">(${running} running)</span>` : '') : '<span class="dim">–</span>'}</td>` +
        `<td class="num">${e.media_count || '<span class="dim">–</span>'}</td>` +
        `<td class="nowrap dim">${ago(e.ts)}</td></tr>`;
    }).join('') + '</tbody></table>';
  });
}

function checksTable(checks) {
  return '<table class="kv"><tbody>' + checks.map((c) =>
    `<tr><td class="nowrap">${c.pass ? stWord('pass', 'ok') : stWord('FAIL', 'bad')}</td>` +
    `<td>${refs(c.name)}</td><td class="dim wrap">${refs(c.detail)}</td></tr>`).join('') + '</tbody></table>';
}

function predsTable(preds) {
  return '<table class="kv"><tbody>' + preds.map((p) =>
    `<tr><td class="nowrap">${p.held === true ? stWord('held', 'ok') : p.held === false ? stWord('not held', 'mid') : stWord('open', 'dim')}</td>` +
    `<td>${refs(p.name)}</td><td class="dim wrap">${refs(p.detail)}</td></tr>`).join('') + '</tbody></table>';
}

function dataTable(res, dir) {
  const scalars = res.facts.map(([k, v]) => ({ key: k, value: v })).concat(res.data.filter((d) => !d.nested));
  const nested = res.data.filter((d) => d.nested);
  let h = '';
  if (scalars.length) {
    h += '<table class="kv facts-table"><tbody>' + scalars.map((d) =>
      `<tr><td class="dim">${esc(d.key)}</td><td class="mono wrap">${esc(typeof d.value === 'number' ? fmtNum(d.value, 6) : d.value === null ? 'null' : d.value)}</td></tr>`).join('') +
      '</tbody></table>';
  }
  if (nested.length) {
    h += '<div class="nested">' + nested.map((d) =>
      `<details data-k="n-${esc(dir)}-${esc(res.file)}-${esc(d.key)}"><summary><span class="mono">${esc(d.key)}</span> ` +
      `<span class="dim">${d.nested}${isNum(d.count) ? `, ${plural(d.count, d.nested === 'list' ? 'item' : 'key')}` : ''} · ${fmtSize(d.size)}</span></summary>` +
      `<pre><code>${esc(d.preview)}</code></pre>` +
      (d.size > d.preview.length ? `<p class="dim small">First ${fmtNum(d.preview.length)} of ${fmtNum(d.size)} characters. ` +
        `The full value is in <span class="mono">lab/experiments/${esc(dir)}/${esc(res.file)}</span>.</p>` : '') +
      '</details>').join('') + '</div>';
  }
  return h;
}

function renderExperiment(s) {
  const dir = ui.route.arg;
  const lean = (s.experiments || []).find((e) => e.dir === dir || e.id === dir);
  const hit = lean ? ui.exp.get(lean.dir) : null;
  const d = hit && hit.data;
  put('ex-detail', keyOf(dir, lean, d, lean && groupsOf(s, lean.dir), ui.refs.key), () => {
    const crumb = '<p class="crumb"><a href="#/experiments">Experiments</a> / ';
    if (!lean) return crumb + `${esc(dir)}</p>` + empty('There is no experiment with that name.');
    const e = d || lean;
    let h = crumb + `<span class="mono">${esc(lean.id)}</span></p><header class="vh"><h1>${esc(lean.title || lean.dir)}</h1></header>`;
    const meta = [stWord(lean.status)];
    if (lean.track) meta.push(`Track ${esc(lean.track)}`);
    if (lean.spec_version) meta.push(`spec ${esc(lean.spec_version)}`);
    if (lean.preregistered) meta.push(`preregistered ${esc(lean.preregistered)}`);
    if (isNum(lean.ts)) meta.push(`changed ${ago(lean.ts)}`);
    if (lean.readme) meta.push(`<a href="${esc(docHref(lean.readme))}">Preregistration and notes</a>`);
    h += `<p class="meta-line">${meta.join('<span class="sep">·</span>')}</p>`;
    if (lean.summary) h += `<p class="lede">${refs(lean.summary)}</p>`;
    if (lean.result_lines.length) {
      h += `<ul class="result-lines">${lean.result_lines.map((r) => `<li>${mdInline(r, lean.readme || '')}</li>`).join('')}</ul>`;
    }
    if (!lean.has_result) h += '<p class="dim">No result file yet. The hypothesis is fixed in the preregistration; results appear here once <span class="mono">result.json</span> is written.</p>';
    if (lean.result_error) h += '<p class="st-bad">result.json is not valid JSON.</p>';

    const gs = groupsOf(s, lean.dir);
    if (gs.length) h += `<section>${sh('Runs', String(gs.reduce((n, g) => n + g.total, 0)))}${gs.map((g) => groupHtml(g, { noTitle: true })).join('')}</section>`;
    if (!d) return h + (hit && hit.error ? `<p class="st-bad">${esc(hit.error)}</p>` : '<p class="dim">Loading the result…</p>');

    const primary = d.results.find((r) => r.file === 'result.json') ||
      d.results.filter((r) => r.status !== 'unreadable').sort((a, b) => (b.ts || 0) - (a.ts || 0))[0];
    if (primary && primary.checks.length) {
      const pass = primary.checks.filter((c) => c.pass).length;
      h += `<section>${sh('Checks', `${pass} of ${primary.checks.length} pass`)}${checksTable(primary.checks)}</section>`;
    }
    if (primary && primary.predictions.length) {
      h += `<section>${sh('Predictions', lean.pred_total ? `${lean.pred_held} of ${lean.pred_total} held` : '')}${predsTable(primary.predictions)}</section>`;
    }
    const shown = d.media.filter((m) => m.exists), missing = d.media.filter((m) => !m.exists);
    if (d.media.length) {
      h += `<section>${sh('Media', String(shown.length))}` +
        (shown.length ? `<div class="gallery">${shown.map((m) => thumb(m, `<span class="cap-name">${esc(m.name.replace(/^media\//, ''))}</span>`)).join('')}</div>` : '') +
        (missing.length ? `<p class="dim small">Listed in a result file but not found: ${esc(missing.map((m) => m.name).join(', '))}.</p>` : '') +
        '</section>';
    }
    if (primary && (primary.facts.length || primary.data.length)) {
      h += `<section>${sh('Result data', `<span class="mono">${esc(primary.file)}</span>`)}${dataTable(primary, lean.dir)}</section>`;
    }
    for (const r of d.results) {
      if (r === primary) continue;
      h += `<section>${sh(esc(r.title || r.file), `<span class="mono">${esc(r.file)}</span>`)}` +
        `<p class="meta-line">${stWord(r.status)}${isNum(r.ts) ? `<span class="sep">·</span>written ${esc(fmtDate(r.ts))}` : ''}</p>` +
        (r.summary ? `<p>${refs(r.summary)}</p>` : '') +
        (r.checks.length ? checksTable(r.checks) : '') + (r.predictions.length ? predsTable(r.predictions) : '') +
        (r.facts.length || r.data.length ? `<details data-k="more-${esc(r.file)}"><summary>Result data</summary>${dataTable(r, lean.dir)}</details>` : '') +
        '</section>';
    }
    return h;
  });
}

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

// One run in full: progress, latest values, charts. `fold` keeps charts closed.
function runHtml(r, fold) {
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
    (r.experiment ? `<a class="dim" href="${esc(groupHref(r.experiment))}">${esc(r.experiment)}</a>` : '') +
    (r.stale ? `<span class="st-bad">No update for ${ago(r.updated_ts, '')}. It may have stalled or crashed.</span>` : '') +
    '</div>';
  h += `<div class="bar is-${cls}"><i style="width:${pct === null ? 0 : pct.toFixed(2)}%"></i></div>`;
  h += `<p class="facts">${facts.join(' · ') || 'no progress numbers'}</p>`;
  if (r.latest && r.latest.length) {
    h += '<dl class="latest">' + r.latest.map(([k, v]) =>
      `<div><dt>${esc(k)}</dt> <dd class="mono">${esc(fmtNum(v, 6))}</dd></div>`).join('') + '</dl>';
  }
  const c = r.charts;
  if (c && c.columns && c.columns.length && c.x.length > 1) {
    chartData.set(r.dir, c);
    let charts = `<div class="charts">${c.columns.map((name) => chartHtml(name, c)).join('')}</div>`;
    if (c.omitted && c.omitted.length) {
      charts += `<p class="dim small">Not charted: ${esc(c.omitted.join(', '))}.</p>`;
    }
    // Finished runs keep their charts folded so the running ones stay near the top.
    h += !fold ? charts
      : `<details data-k="charts-${esc(r.dir)}"><summary>Charts (${fmtNum(c.rows)} rows in metrics.csv)</summary>${charts}</details>`;
  } else if (c && c.x && c.x.length <= 1) {
    h += '<p class="dim small">metrics.csv has fewer than two rows so far.</p>';
  }
  return h + '</div>';
}

function renderRuns(s) {
  const runs = s.runs || { total: 0, counts: {}, groups: [] };
  put('ru-meta', keyOf(runs.total, runs.counts, runs.groups.length, runs.stale), () => runs.total
    ? `${plural(runs.total, 'run')} in ${plural(runs.groups.length, 'group')}: ` +
      Object.entries(runs.counts).map(([k, n]) => `${fmtNum(n)} ${esc(k)}`).join(', ') +
      (runs.stale ? ` · <span class="st-bad">${plural(runs.stale, 'running run')} silent for over ${fmtDur(s.limits.run_stale_s)}</span>` : '')
    : '');
  const live = ui.live;
  put('ru-live', keyOf(live, !!runs.total), () => {
    if (!runs.total) return empty('No runs yet. A run appears here once it writes <code>runs/&lt;name&gt;/progress.json</code>.');
    if (!live) return sh('Running now') + '<p class="dim">Loading…</p>';
    const running = live.runs.filter((r) => r.status === 'running');
    return running.length ? sh('Running now', String(running.length)) + running.map((r) => runHtml(r, false)).join('')
      : sh('Running now') + '<p class="dim">Nothing is running.' +
        (isNum(runs.last_updated_ts) ? ` The last run finished ${ago(runs.last_updated_ts)}.` : '') + '</p>';
  });
  put('ru-recent', keyOf(live), () => {
    const rest = live ? live.runs.filter((r) => r.status !== 'running') : [];
    return rest.length ? sh('Most recent finished', `${rest.length} runs`) + rest.map((r) => runHtml(r, true)).join('') : '';
  });
  applyHover();
  put('ru-groups', keyOf(runs.groups), () => {
    if (!runs.groups.length) return '';
    return sh('By experiment', `${runs.groups.length} groups`) +
      '<table class="rows"><thead><tr><th>Group</th><th>Progress</th><th class="num">Done</th><th class="num">Running</th>' +
      '<th class="num">Failed</th><th class="num">Steps/s</th><th class="num">Atoms</th><th class="num">Worst ledger error</th>' +
      '<th>Last update</th></tr></thead><tbody>' + runs.groups.map((g) => {
      const pct = isNum(g.frac) ? g.frac * 100 : 0;
      const cls = g.failed || g.stale ? 'bad' : g.running ? 'on' : 'ok';
      return `<tr data-href="${esc(groupHref(g.experiment))}"><td class="nowrap"><a class="mono strong" href="${esc(groupHref(g.experiment))}">${esc(g.experiment)}</a></td>` +
        `<td class="bar-cell"><div class="bar is-${cls}"><i style="width:${pct.toFixed(2)}%"></i></div></td>` +
        `<td class="num nowrap">${fmtNum(g.done)} / ${fmtNum(g.total)}</td>` +
        `<td class="num">${g.running ? `<span class="st-on">${fmtNum(g.running)}</span>` : '<span class="dim">0</span>'}</td>` +
        `<td class="num">${g.failed ? `<span class="st-bad">${fmtNum(g.failed)}</span>` : '<span class="dim">0</span>'}</td>` +
        `<td class="num">${isNum(g.steps_per_sec) ? fmtNum(g.steps_per_sec, 3) : '<span class="dim">–</span>'}</td>` +
        `<td class="num nowrap">${isNum(g.atoms_max) ? (g.atoms_min === g.atoms_max ? fmtNum(g.atoms_max) : `${fmtNum(g.atoms_min)}–${fmtNum(g.atoms_max)}`) : '<span class="dim">–</span>'}</td>` +
        `<td class="num mono">${isNum(g.ledger_error_max) ? fmtNum(g.ledger_error_max, 2) : '<span class="dim">–</span>'}</td>` +
        `<td class="nowrap dim">${ago(g.updated_ts)}</td></tr>`;
    }).join('') + '</tbody></table>';
  });
}

function renderGroup(s) {
  const name = ui.route.arg;
  const g = ((s.runs || {}).groups || []).find((x) => x.experiment === name);
  put('gr-head', keyOf(name, g), () => {
    const crumb = `<p class="crumb"><a href="#/runs">Runs</a> / <span class="mono">${esc(name)}</span></p>`;
    if (!g) return crumb + empty('There is no run group with that name.');
    return crumb + `<header class="vh"><h1>${g.exp_dir ? esc(g.exp_title) : `Runs of <span class="mono">${esc(name)}</span>`}</h1>` +
      (g.exp_dir ? `<p class="dim"><a href="${esc(expHref(g.exp_dir))}">Open the experiment</a></p>` : '') + '</header>' +
      groupHtml(g, { plain: true, noTitle: true });
  });
  const hit = ui.group.get(name);
  const open = [...ui.openRuns];
  put('gr-runs', keyOf(name, hit && hit.data, open, open.map((d) => ui.run.get(d))), () => {
    if (!g) return '';
    if (!hit || !hit.data) return '<p class="dim">Loading the runs…</p>';
    const rows = hit.data.runs;
    return sh('Runs', String(hit.data.total), '<span class="dim">Select a run for its latest values and charts</span>') +
      '<table class="rows"><thead><tr><th>Run</th><th>Status</th><th class="num">Progress</th><th class="num">Step</th>' +
      '<th class="num">Steps/s</th><th class="num">Atoms</th><th class="num">Ledger error</th><th>Updated</th></tr></thead><tbody>' +
      rows.map((r) => {
        const isOpen = ui.openRuns.has(r.dir);
        const detail = ui.run.get(r.dir);
        return `<tr data-run-row="${esc(r.dir)}"${isOpen ? ' class="is-open"' : ''}><td class="mono nowrap">` +
          `<button type="button" class="link" aria-expanded="${isOpen}">${esc(r.run_id)}</button></td>` +
          `<td class="nowrap">${stWord(r.status)}${r.stale ? ' <span class="st-bad">silent</span>' : ''}</td>` +
          `<td class="num">${isNum(r.frac) ? (r.frac * 100).toFixed(r.frac === 1 ? 0 : 1) + '%' : ''}</td>` +
          `<td class="num">${isNum(r.step) ? fmtNum(r.step) : ''}</td>` +
          `<td class="num">${isNum(r.steps_per_sec) ? fmtNum(r.steps_per_sec) : ''}</td>` +
          `<td class="num">${isNum(r.atoms) ? fmtNum(r.atoms) : ''}</td>` +
          `<td class="num mono">${isNum(r.ledger_error) ? fmtNum(r.ledger_error, 2) : ''}</td>` +
          `<td class="nowrap dim">${ago(r.updated_ts)}</td></tr>` +
          (isOpen ? `<tr class="detail"><td colspan="8">${detail ? runHtml(detail, false) : '<p class="dim">Loading…</p>'}</td></tr>` : '');
      }).join('') + '</tbody></table>' +
      (hit.data.total > rows.length ? `<p class="dim small">${fmtNum(hit.data.total - rows.length)} more runs not listed.</p>` : '');
  });
  applyHover();
}

// Crosshair shared by all charts of one run: same step, every metric.
function applyHover() {
  for (const block of document.querySelectorAll('#main .run')) {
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

// ------------------------------------------------------------------- samples

function renderSamples(s) {
  const sm = s.samples || { total: 0, items: [], sources: {} };
  const LIMIT = 30;
  let items = sm.items;
  if (ui.sampleKind !== 'all') items = items.filter((m) => m.kind === ui.sampleKind);
  if (ui.sampleSource !== 'all') items = items.filter((m) => m.source === ui.sampleSource);
  put('sa-meta', keyOf(sm.total, sm.videos), () => sm.total
    ? `${plural(sm.total, 'file')}: ${plural(sm.videos || 0, 'video')}, ${plural(sm.total - (sm.videos || 0), 'image')} · newest first` : '');
  put('sa-body', keyOf(sm, ui.sampleKind, ui.sampleSource, ui.showAllSamples), () => {
    if (!sm.items.length) {
      return empty('No samples yet. Media of an experiment, or any image or video in <code>lab/samples/</code>, shows up here.');
    }
    const kinds = [['all', 'All'], ['video', 'Videos'], ['image', 'Images']];
    const sources = Object.keys(sm.sources || {}).sort();
    let h = '<div class="filters"><div class="seg" role="group" aria-label="Kind">' + kinds.map(([k, label]) =>
      `<button type="button" data-set="sampleKind" data-value="${k}" aria-pressed="${ui.sampleKind === k}">${label}</button>`).join('') + '</div>' +
      '<label class="dim">From <select data-select="sampleSource"><option value="all">everywhere</option>' +
      sources.map((src) => `<option value="${esc(src)}"${ui.sampleSource === src ? ' selected' : ''}>${esc(src)} (${sm.sources[src]})</option>`).join('') +
      '</select></label>' + `<span class="dim">${plural(items.length, 'file')} shown</span></div>`;
    const shown = ui.showAllSamples ? items : items.slice(0, LIMIT);
    h += shown.length ? '<div class="gallery">' + shown.map((m) =>
      thumb(m, `<span class="cap-name">${esc(m.name.replace(/^media\//, ''))}</span>` +
        `<span>${m.kind === 'video' ? 'video · ' : ''}${esc((/^exp-\d+[a-z]?/.exec(m.source) || [m.source])[0])} · ${esc(fmtDate(m.ts).slice(5))}</span>`)).join('') + '</div>'
      : empty('Nothing matches this filter.');
    if (items.length > LIMIT) {
      h += `<p class="more"><button type="button" data-toggle="showAllSamples">` +
        (ui.showAllSamples ? `Show newest ${LIMIT}` : `Show all ${items.length}`) + '</button>' +
        (sm.total > sm.items.length ? ` <span class="dim">(${fmtNum(sm.total)} files in total)</span>` : '') + '</p>';
    }
    return h;
  });
}

// ------------------------------------------- decisions, log, tests, commits, docs

function decisionsSorted(s) {
  const d = s.decisions || { items: [] };
  const num = (x) => { const m = /\d+/.exec(x.id); return m ? Number(m[0]) : -1; };
  return d.items.map((x, i) => [x, i]).sort((a, b) => num(b[0]) - num(a[0]) || b[1] - a[1]).map((p) => p[0]);
}
const decState = (x) => { const m = /^(REJECTED|PROPOSED|SUPERSEDED|DEPRECATED)\b/i.exec(x.summary); return m ? m[1].toLowerCase() : ''; };
const decTag = (x) => { const st = decState(x); return st ? stWord(st) : ''; };

function renderDecisions(s) {
  const d = s.decisions || { items: [] };
  const items = decisionsSorted(s);
  put('de-meta', keyOf(items.length), () => items.length ? `${plural(items.length, 'record')} · newest first` : '');
  put('de-list', keyOf(d), () => {
    if (!items.length) return empty('No decisions recorded yet (<code>docs/DECISIONS.md</code>).');
    const unindexed = items.filter((x) => !x.indexed).length;
    return '<table class="rows"><thead><tr><th>Record</th><th>Date</th><th>State</th><th>Decision</th></tr></thead><tbody>' + items.map((x) =>
      `<tr${x.path && x.exists ? ` data-href="${esc(docHref(x.path))}"` : ''}><td class="nowrap">${x.path && x.exists
        ? `<a class="mono strong" href="${esc(docHref(x.path))}">${esc(x.id)}</a>` : `<span class="mono">${esc(x.id)}</span>`}</td>` +
      `<td class="nowrap dim">${esc(x.date)}</td><td class="nowrap">${stWord(decState(x) || 'decided')}</td><td>${esc(x.summary)}` +
      (x.path && !x.exists ? ' <span class="st-bad">file missing</span>' : '') +
      (!x.indexed ? ' <span class="dim">(not in DECISIONS.md)</span>' : '') + '</td></tr>').join('') +
      '</tbody></table>' +
      (unindexed && !d.present ? '<p class="dim small">docs/DECISIONS.md does not exist yet; listing files in docs/adr/.</p>' : '');
  });
  const rv = s.reviews || [];
  put('de-reviews', keyOf(rv), () => sh('Independent reviews', String(rv.length || ''),
    '<span class="dim">Each major decision is checked against the evidence before adoption</span>') + (rv.length
    ? `<ul class="feed wide">${rv.map((r) => `<li><span class="mono dim when">${esc(r.date)}</span><div>${reviewBody(r)}</div></li>`).join('')}</ul>`
    : empty('No reviews yet (<code>docs/reviews/</code>).')));
}

function renderLog(s) {
  const log = s.log;
  const LIMIT = 12;
  put('lo-meta', keyOf(log && log.total), () => log ? `${plural(log.total, 'entry', 'entries')} in <span class="mono">lab/LOG.md</span> · newest first` : '');
  put('lo-body', keyOf(log, ui.showAllLog, ui.refs.key), () => {
    if (!log) return empty('No lab log yet (<code>lab/LOG.md</code>).');
    if (!log.entries.length) return empty('lab/LOG.md has no entries yet. An entry starts with <code>## YYYY-MM-DD HH:MM — title</code>.');
    const entries = ui.showAllLog ? log.entries : log.entries.slice(0, LIMIT);
    let h = '', day = null;
    for (const e of entries) {
      const newDay = e.date !== day;
      day = e.date;
      h += `<article class="entry${newDay ? ' new-day' : ''}"><p class="when mono">${newDay ? `<span class="day">${esc(e.date)}</span>` : ''}<span>${esc(e.time)}</span></p>` +
        `<div><h2>${mdInline(e.title, 'lab/LOG.md')}</h2><div class="md">${md(e.body, 'lab/LOG.md', 3)}</div></div></article>`;
    }
    if (log.entries.length > LIMIT) {
      h += `<p class="more"><button type="button" data-toggle="showAllLog">` +
        (ui.showAllLog ? `Show newest ${LIMIT}` : `Show all ${log.entries.length} entries`) + '</button>' +
        (log.total > log.entries.length ? ` <span class="dim">(${log.total} in the file)</span>` : '') + '</p>';
    }
    return h;
  });
}

function renderTests(s) {
  const t = s.tests;
  put('te-meta', keyOf(t && [t.ts, t.time]), () => t ? (isNum(t.ts) ? `ran ${esc(fmtDate(t.ts))} (${ago(t.ts)})` : (t.time ? `ran ${esc(t.time)}` : '')) +
    ' · <span class="mono">lab/tests.json</span>' : '');
  put('te-body', keyOf(t), () => {
    if (!t) return empty('No test report yet (<code>lab/tests.json</code>).');
    const failed = t.tests.filter((x) => x.outcome === 'failed');
    const row = (x) => `<tr><td class="nowrap">${x.outcome === 'failed' ? stWord('FAIL', 'bad') : stWord(x.outcome, x.outcome === 'passed' ? 'ok' : 'dim')}</td>` +
      `<td class="mono wrap">${esc(x.name.replace(/^.*::/, ''))}</td><td class="dim wrap">${esc(x.detail)}</td></tr>`;
    let h = `<p class="lede"><strong>${fmtNum(t.passed)} passed</strong>, ` +
      (t.failed > 0 ? `<strong class="st-bad">${fmtNum(t.failed)} failed</strong>` : '0 failed') +
      (t.skipped ? `, ${fmtNum(t.skipped)} skipped` : '') + '.</p>';
    if (failed.length) {
      h += `<section>${sh('Failed', String(failed.length))}<table class="kv"><tbody>${failed.map((x) =>
        `<tr><td class="nowrap">${stWord('FAIL', 'bad')}</td><td class="mono wrap">${esc(x.name)}</td><td class="dim wrap">${esc(x.detail)}</td></tr>`).join('')}</tbody></table></section>`;
    }
    const files = new Map();
    for (const x of t.tests) {
      const file = x.name.includes('::') ? x.name.split('::')[0] : '(other)';
      if (!files.has(file)) files.set(file, []);
      files.get(file).push(x);
    }
    if (files.size) {
      h += `<section>${sh('By file', `${plural(t.tests.length, 'test')} in ${plural(files.size, 'file')}`)}<div class="filelist">` +
        [...files.entries()].map(([file, xs]) => {
          const bad = xs.filter((x) => x.outcome === 'failed').length;
          const ok = xs.filter((x) => x.outcome === 'passed').length;
          const secs = xs.reduce((n, x) => { const m = /^([\d.]+)s$/.exec(x.detail); return m ? n + Number(m[1]) : n; }, 0);
          return `<details data-k="tf-${esc(file)}"${bad ? ' open' : ''}><summary><span class="mono">${esc(file)}</span>` +
            `<span class="num">${bad ? `<span class="st-bad">${bad} failed</span> · ` : ''}${ok} of ${xs.length} passed</span>` +
            `<span class="num dim">${secs ? secs.toFixed(1) + ' s' : ''}</span></summary>` +
            `<table class="kv"><tbody>${xs.map(row).join('')}</tbody></table></details>`;
        }).join('') + '</div></section>';
    }
    return h;
  });
}

function renderCommits(s) {
  const g = s.git || { commits: [], note: '' };
  put('co-meta', keyOf(g.commits.length), () => g.commits.length ? `latest ${g.commits.length} · newest first` : '');
  put('co-body', keyOf(g, ui.refs.key), () => {
    if (!g.commits.length) return empty(esc(g.note || 'No commits.'));
    return '<table class="rows plain"><thead><tr><th>Commit</th><th>When</th><th>Subject</th></tr></thead><tbody>' + g.commits.map((c) =>
      `<tr><td class="mono nowrap">${esc(c.hash)}</td><td class="nowrap dim">${esc(fmtDate(c.ts))}</td>` +
      `<td class="wrap">${refs(c.subject)}</td></tr>`).join('') + '</tbody></table>';
  });
}

function renderDocs(s) {
  const h = s.handoff, groups = s.docs || [];
  put('do-meta', keyOf(groups.map((g) => g.items.length)), () => {
    const n = groups.reduce((a, g) => a + g.items.length, 0);
    return n ? `${plural(n, 'markdown file')} under docs/, lab/ and handoffs/` : '';
  });
  put('do-handoff', keyOf(h, ui.refs.key), () => sh('Current handoff', h ? `changed ${esc(fmtDate(h.ts))} (${ago(h.ts)})` : '',
    h ? `<a class="mono" href="${esc(docHref(h.path))}">${esc(h.path)}</a>` : '') +
    (h ? `<div class="md prose">${md(h.text, h.path, 0)}</div>` : empty('No handoff yet (<code>handoffs/CURRENT.md</code>).')));
  put('do-library', keyOf(groups), () => groups.map((g, i) =>
    `<section${i ? '' : ' class="first"'}>${sh(esc(g.label), `<span class="mono">${esc(g.folder)}/</span>`)}<ul class="doclist">` +
    g.items.slice().sort((a, b) => g.folder.includes('archive') || g.folder.includes('reviews') ? b.name.localeCompare(a.name) : 0).map((d) =>
      `<li><a href="${esc(docHref(d.path))}">${esc(d.title || d.name)}</a><span class="mono dim">${esc(d.name)}</span></li>`).join('') +
    '</ul></section>').join('') || empty('No documents found.'));
}

function renderDoc() {
  const path = ui.route.arg, doc = ui.doc;
  const ready = doc.path === path ? doc : { data: null, error: '' };
  put('dc-head', keyOf(path, ready.data && ready.data.ts, ready.error), () => {
    return `<div class="crumb-row"><p class="crumb"><a href="#/docs">Documents</a> / <span class="mono">${esc(path)}</span></p>` +
      (ready.data ? `<p class="dim">changed ${esc(fmtDate(ready.data.ts))} (${ago(ready.data.ts)})</p>` : '') + '</div>';
  });
  if (put('dc-body', keyOf(path, ready.data && ready.data.text, ready.error, ui.refs.key), () => ready.error
    ? `<p class="st-bad">Cannot open ${esc(path)}: ${esc(ready.error)}.</p>`
    : ready.data ? md(ready.data.text, path, 0) : '<p class="dim">Loading…</p>')) toc('dc-toc', 'dc-body');
}

// ------------------------------------------------------------------- polling

// Keep the section at the top of the window in place when content above it changes height.
function keepScroll(fn) {
  let anchor = null, before = 0;
  if (window.scrollY > 0) {
    for (const sec of document.querySelectorAll('.view:not([hidden]) section, .view:not([hidden]) article')) {
      const r = sec.getBoundingClientRect();
      if (r.bottom > 0) { anchor = sec; before = r.top; break; }
    }
  }
  fn();
  if (anchor && anchor.isConnected) {
    const delta = anchor.getBoundingClientRect().top - before;
    if (Math.abs(delta) > 0.5) window.scrollBy(0, delta);
  }
}

const RENDER = { overview: renderOverview, strategy: renderStrategy, experiments: renderExperiments,
  experiment: renderExperiment, runs: renderRuns, group: renderGroup, samples: renderSamples,
  decisions: renderDecisions, log: renderLog, tests: renderTests, commits: renderCommits,
  docs: renderDocs, doc: renderDoc };

function render() {
  const s = ui.state;
  if (!s) return;
  ui.refs.adr = new Map(((s.decisions || {}).items || []).filter((x) => x.path && x.exists).map((x) => [x.id, x.path]));
  ui.refs.exp = new Map((s.experiments || []).map((e) => [e.id, e.dir]));
  ui.refs.docs = new Set((s.docs || []).flatMap((g) => g.items.map((d) => d.path))
    .concat((s.experiments || []).map((e) => e.readme).filter(Boolean)));
  ui.refs.key = `${ui.refs.adr.size}/${ui.refs.exp.size}/${ui.refs.docs.size}`;
  keepScroll(() => {
    renderNav(s);
    RENDER[ui.route.name](s);
    tick();
  });
}

function setConn(ok) {
  const el = $('conn');
  const at = ui.lastOk ? new Date(ui.lastOk).toLocaleTimeString('en-GB') : '';
  el.className = ok ? 'live' : 'down';
  el.textContent = ok ? `Live · ${at}` : (at ? `Server not responding. Data from ${at}.` : 'Server not responding.');
  el.title = ok ? `Read-only. Checks for changes every ${POLL_MS / 1000} s.` : '';
}

async function getJson(url) {
  const res = await fetch(url, { cache: 'no-store' });
  const data = await res.json();
  if (!res.ok) throw new Error(data.error || 'HTTP ' + res.status);
  return data;
}

// What the open view needs beyond /api/state. Each piece is fetched again only
// when the summary says it changed (or, for running runs, on every poll).
async function loadExtras() {
  const s = ui.state, r = ui.route;
  if (!s) return;
  if (r.name === 'runs') {
    // Charts of the running runs: every poll while something runs, else only when the set of runs changed.
    const stamp = keyOf(s.runs.total, s.runs.counts, s.runs.last_updated_ts);
    if (!ui.live || (s.runs.counts.running || 0) > 0 || ui.liveStamp !== stamp) {
      ui.live = await getJson('/api/live');
      ui.liveStamp = stamp;
    }
  } else if (r.name === 'group') {
    const g = (s.runs.groups || []).find((x) => x.experiment === r.arg);
    const stamp = g ? keyOf(g.total, g.done, g.running, g.failed, g.updated_ts, g.frac) : '';
    const hit = ui.group.get(r.arg);
    if (g && (!hit || hit.stamp !== stamp)) {
      ui.group.set(r.arg, { stamp, data: await getJson('/api/runs?experiment=' + encodeURIComponent(r.arg)) });
    }
    const rows = ((ui.group.get(r.arg) || {}).data || {}).runs || [];
    for (const dir of ui.openRuns) {
      const row = rows.find((x) => x.dir === dir);
      const have = ui.run.get(dir);
      if (!have || (row && (row.status === 'running' || row.updated_ts !== have.updated_ts))) {
        try { ui.run.set(dir, await getJson('/api/run?dir=' + encodeURIComponent(dir))); } catch (e) { /* row stays "Loading…" */ }
      }
    }
  } else if (r.name === 'experiment') {
    const lean = (s.experiments || []).find((e) => e.dir === r.arg || e.id === r.arg);
    if (!lean) return;
    const stamp = keyOf(lean.ts, lean.status, lean.media_count, lean.result_files);
    const hit = ui.exp.get(lean.dir);
    if (!hit || hit.stamp !== stamp) {
      try { ui.exp.set(lean.dir, { stamp, data: await getJson('/api/experiment?dir=' + encodeURIComponent(lean.dir)) }); }
      catch (e) { ui.exp.set(lean.dir, { stamp, data: null, error: 'Cannot load the result: ' + e.message }); }
    }
  } else if (r.name === 'doc') {
    if (ui.doc.path !== r.arg || (!ui.doc.data && !ui.doc.error)) {
      const path = r.arg;
      ui.doc = { path, data: null, error: '' };
      try { ui.doc = { path, data: await getJson('/api/doc?path=' + encodeURIComponent(path)), error: '' }; }
      catch (e) { ui.doc = { path, data: null, error: e.message }; }
    }
  }
}

let busy = false;
async function refresh() {
  if (busy) return;
  busy = true;
  try {
    const res = await fetch('/api/state', { cache: 'no-store', headers: ui.etag ? { 'If-None-Match': ui.etag } : {} });
    if (res.status !== 304) {
      if (!res.ok) throw new Error('HTTP ' + res.status);
      const s = await res.json();
      if (isNum(s.server_now)) ui.clockOffset = s.server_now - Date.now() / 1000;
      ui.etag = res.headers.get('ETag') || '';
      ui.state = s;
    }
    ui.lastOk = Date.now();
    await loadExtras();
    render();
    setConn(true);
  } catch (e) {
    setConn(false);
    tick();
  } finally {
    busy = false;
  }
}

async function poll() {
  if (!document.hidden) await refresh();   // a hidden tab catches up when it is shown again
  setTimeout(poll, POLL_MS);
}

// ------------------------------------------------------------------- routing

function showRoute() {
  ui.route = parseRoute();
  for (const [name, id] of Object.entries(VIEW_OF)) $(id).hidden = name !== ui.route.name;
  document.title = 'ARK · ' + ({ experiment: ui.route.arg, group: ui.route.arg, doc: ui.route.arg.split('/').pop() }[ui.route.name] ||
    (NAV.find((n) => n && n[0] === ui.route.name) || [0, 'dashboard'])[1]);
}

const scrollMem = new Map();
let lastHash = location.hash, traversing = false;
if (window.navigation) {
  window.navigation.addEventListener('navigate', (ev) => { traversing = ev.navigationType === 'traverse'; });
}

async function onRoute() {
  scrollMem.set(lastHash, window.scrollY);
  lastHash = location.hash;
  showRoute();
  const back = traversing ? scrollMem.get(location.hash) : 0;
  traversing = false;
  render();
  window.scrollTo(0, back || 0);
  try { await loadExtras(); } catch (e) { /* the next poll retries */ }
  render();
  if (back) window.scrollTo(0, back);
}

// ------------------------------------------------------------------ lightbox

function showMedia(i) {
  const n = gallery.items.length;
  gallery.at = (i + n) % n;
  const m = gallery.items[gallery.at];
  const box = $('light-media');
  box.textContent = '';
  const el = document.createElement(m.kind === 'video' ? 'video' : 'img');
  if (m.kind === 'video') { el.controls = true; el.loop = true; el.muted = true; el.autoplay = true; el.playsInline = true; }
  el.src = m.url;
  box.appendChild(el);
  $('light-cap').textContent = (n > 1 ? `${gallery.at + 1} of ${n} · ` : '') + (m.cap || '');
  for (const b of $('light').querySelectorAll('[data-step]')) b.hidden = n < 2;
  $('light').hidden = false;
}

function openMedia(link) {
  const scope = link.closest('.gallery, .md') || link.parentElement;
  const links = [...scope.querySelectorAll('[data-media]')];
  gallery.items = links.map((a) => ({ url: a.dataset.media, kind: a.dataset.kind, cap: a.dataset.cap }));
  showMedia(Math.max(0, links.indexOf(link)));
}

function closeLight() {
  $('light').hidden = true;
  $('light-media').textContent = '';
}

document.addEventListener('click', (ev) => {
  if (ev.metaKey || ev.ctrlKey || ev.shiftKey || ev.button !== 0) return;
  const t = ev.target;
  const media = t.closest('[data-media]');
  if (media) { ev.preventDefault(); openMedia(media); return; }
  const step = t.closest('[data-step]');
  if (step) { showMedia(gallery.at + Number(step.dataset.step)); return; }
  const jump = t.closest('[data-jump]');
  if (jump) { ev.preventDefault(); const el = $(jump.dataset.jump); if (el) el.scrollIntoView({ block: 'start' }); return; }
  const toggle = t.closest('[data-toggle]');
  if (toggle) { ui[toggle.dataset.toggle] = !ui[toggle.dataset.toggle]; render(); return; }
  const set = t.closest('[data-set]');
  if (set) { ui[set.dataset.set] = set.dataset.value; ui.showAllSamples = false; render(); return; }
  const runRow = t.closest('[data-run-row]');
  if (runRow && !t.closest('a')) {
    const dir = runRow.dataset.runRow;
    if (ui.openRuns.has(dir)) ui.openRuns.delete(dir); else ui.openRuns.add(dir);
    render();
    loadExtras().then(render, () => {});
    return;
  }
  if (t.closest('[data-close]') || t.id === 'light' || t.id === 'light-media') { closeLight(); return; }
  const row = t.closest('tr[data-href]');
  if (row && !t.closest('a, button, summary') && !String(window.getSelection())) location.hash = row.dataset.href;
});
document.addEventListener('change', (ev) => {
  const sel = ev.target.closest('[data-select]');
  if (sel) { ui[sel.dataset.select] = sel.value; ui.showAllSamples = false; render(); }
});
document.addEventListener('keydown', (ev) => {
  if ($('light').hidden) return;
  if (ev.key === 'Escape') closeLight();
  else if (ev.key === 'ArrowRight' && gallery.items.length > 1) showMedia(gallery.at + 1);
  else if (ev.key === 'ArrowLeft' && gallery.items.length > 1) showMedia(gallery.at - 1);
});
// Thumbnail videos stay on their first frame and play only under the pointer.
document.addEventListener('pointerover', (ev) => {
  const v = ev.target.closest ? ev.target.closest('.thumb video') : null;
  if (v && v.paused) { const p = v.play(); if (p && p.catch) p.catch(() => {}); }
});
document.addEventListener('pointerout', (ev) => {
  const v = ev.target.closest ? ev.target.closest('.thumb video') : null;
  if (v) v.pause();
});
document.addEventListener('visibilitychange', () => { if (!document.hidden && Date.now() - ui.lastOk > POLL_MS) refresh(); });
window.addEventListener('hashchange', onRoute);
$('main').addEventListener('pointermove', onChartMove);
$('main').addEventListener('pointerleave', () => { if (hover) { hover = null; applyHover(); } });

showRoute();
poll();
