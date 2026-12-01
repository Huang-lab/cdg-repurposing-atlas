#!/usr/bin/env node
/* Layout and behaviour check of the explorer page of version 5, run in the installed Chrome (headless), with no package to install.

usage (repository root):
  node repurposing_v5/atlas_v5/qa/check_pages_v5.mjs [--page FILE] [--out DIR] [--chrome PATH] [--no-sweep] [--no-variants] [--only VIEW] [--width PX] [--theme light|dark] [--slices] [--self-test]

Without --page the script renders the fixture page and the fixture pages of the block D states itself (repurposing_v5/.venv python), into <out>/pages.
With --page it checks that one page (a real build too) and nothing else; the pages of the other block D states are checked only for the fixture.
The widths are 1440 px and 390 px (the page is laid out at that width with the DevTools emulation, so a narrow phone is really 390 px wide); --width gives one other width.

For every view (start, finder, a gene with all groups, a gene with no lead, a gene with evidence and no lead, tried or avoid, test results, safety grades, methods and sources and the
open menu of a narrow screen), at each width and in the light and in the dark theme, it checks:
  - no sideways scroll of the page, no element that leaves its card, no text that is cut off (an element that clips its content),
  - the contrast of every text against its background (4.5 to 1, or 3 to 1 for large text) and, at 600 px and less, the size of every tap target (44 px),
  - the order of the groups on a gene page, "none found" and "no lead meets the bar yet", six numbers with their limits, the order of the blocks on the test page, the four grades,
  - what a reader does: the finder finds a gene by the name of a treatment and filters by what is on record and by the status of the gene, Enter opens a gene, the rows of a gene fold and
    unfold, a gene with two forms opens its second form, the first page opens a gene or says that nothing matches, the tables of tried-or-avoid pairs and of sources filter and show more,
  - every internal link of every view opens a view (the finder alone has 198), every outside link is on the allowlist and opens with rel noopener noreferrer, every download file exists,
  - the theme switch works, nothing outside the page is requested, no script error and no policy violation is raised, no em dash, no word of the version 4 lists of jargon.
The sweep visits all pages of genes and forms (209 in the fixture) at both widths and checks the three layout rules on each.
The pages of the five states of block D (passed, failed, inconclusive for power, could not be built, not scored) are checked on their test view.
Screenshots of every view, width and theme are saved to <out> (default: $CDG_V5_WORK/qa or ~/.cache/cdg_v5_work/qa), outside git.
With --self-test it puts five faults into the page on purpose (a wide element, sideways scroll, cut text, low contrast, a small tap target) and fails when a check does not see one.
With --slices every screenshot is also saved in pieces of 1100 px (narrow) or 1300 px (wide), for looking at a tall page closely.
Exit code 1 when anything fails; the report is <out>/qa_report.json. Without a Chrome the check is skipped (exit code 0, nothing written).
*/
import { spawn, spawnSync } from 'node:child_process';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const HERE = path.dirname(fileURLToPath(import.meta.url));
const ATLAS = path.dirname(HERE);
const REPO = path.resolve(ATLAS, '..', '..');
const args = process.argv.slice(2);
const flag = (name) => args.includes(name);
const value = (name, fallback = null) => (args.includes(name) ? args[args.indexOf(name) + 1] : fallback);

const WORK = process.env.CDG_V5_WORK || path.join(os.homedir(), '.cache', 'cdg_v5_work');
const OUT = path.resolve(value('--out', path.join(WORK, 'qa')));
const WIDTHS = value('--width') ? [Number(value('--width'))] : [1440, 390];
const THEMES = value('--theme') ? [value('--theme')] : ['light', 'dark'];
const ONLY = value('--only');
const SLICES = flag('--slices');
const HEIGHT = { 1440: 900, 390: 844 };

const JARGON = ['MRR', 'Mann-Whitney', 'sealed_C', 'sealed_D', 'dev_v4', 'v3_B_regression', 'blockB', 'G2 ', 'G5 ', 'pChEMBL', 'ordinal stack', 'Separates harmful pairs', 'Unsafe',
  'validated on held-out Block B', 'recall@', 'Recall@', 'contraindication prior', 'overall_priority_score', 'CNS MPO', 'LINCS/GEO', 'substrate of the missing step', 'perturbation hypothesis',
  'peripheral feasibility', 'K1_without', 'ENGINE__', 'stack_v5'];
const VERDICT_PHRASES = ['validated on the secondary endpoint (MRR against popularity)'];   // the scorer's own words are shown as given, each with a plain reading
const ALLOWED_HOSTS = ['pubmed.ncbi.nlm.nih.gov', 'doi.org', 'clinicaltrials.gov'];
const FIXTURE_HOST = 'fixture.invalid';
const NON_COMMERCIAL = 'This work is for non-commercial research use only.';

fs.mkdirSync(OUT, { recursive: true });
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

/* ------------------------------------------------------------------ pages to check */
function python() {
  const venv = path.join(REPO, 'repurposing_v5', '.venv', 'bin', 'python');
  return fs.existsSync(venv) ? venv : 'python3';
}
function render(outDir, extra = []) {
  fs.mkdirSync(outDir, { recursive: true });
  const r = spawnSync(python(), ['-I', path.join(ATLAS, 'render_explorer_v5.py'), '--out', outDir, ...extra], { encoding: 'utf-8', env: { ...process.env, SOURCE_DATE_EPOCH: '1795824000' } });
  if (r.status !== 0) { console.error(r.stdout + r.stderr); throw new Error('the renderer failed'); }
  return path.join(outDir, 'CDG_v5_treatment_hypothesis_explorer.html');
}
function pagesToCheck() {
  if (value('--page')) return [{ name: 'page', file: path.resolve(value('--page')), main: true }];
  const base = path.join(OUT, 'pages');
  const pages = [{ name: 'main', file: render(path.join(base, 'main')), main: true }];
  if (!flag('--no-variants')) {
    const dir = path.join(ATLAS, 'fixtures', 'scorecards');
    for (const f of fs.readdirSync(dir).filter((x) => x.endsWith('.csv')).sort()) {
      const name = f.replace(/^block_d_/, '').replace(/\.csv$/, '');
      pages.push({ name, file: render(path.join(base, name), ['--scorecard', path.join(dir, f)]), main: false });
    }
    // a scorecard that names its blocks as the scorer does: the page must still show plain words
    const raw = fs.readFileSync(path.join(ATLAS, 'fixtures', 'cdg_v5_method_scorecard.csv'), 'utf-8').replaceAll(',D,blind,', ',sealed_D,blind,').replaceAll(',C,used before,', ',sealed_C,used before,');
    const named = path.join(base, 'scorer_names_scorecard.csv');
    fs.mkdirSync(base, { recursive: true });
    fs.writeFileSync(named, raw);
    pages.push({ name: 'scorer_names', file: render(path.join(base, 'scorer_names'), ['--scorecard', named]), main: false });
  }
  return pages;
}

/* ------------------------------------------------------------------ Chrome over the DevTools protocol */
function findChrome() {
  const candidates = [value('--chrome'), process.env.CHROME_PATH, '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome', '/usr/bin/google-chrome', '/usr/bin/google-chrome-stable', '/usr/bin/chromium', '/usr/bin/chromium-browser'].filter(Boolean);
  for (const c of candidates) if (fs.existsSync(c)) return c;
  return null;
}
class Browser {
  async start(chrome) {
    this.profile = fs.mkdtempSync(path.join(os.tmpdir(), 'cdgqa-'));
    this.proc = spawn(chrome, ['--headless=new', '--disable-gpu', '--no-first-run', '--no-default-browser-check', '--remote-debugging-port=0', `--user-data-dir=${this.profile}`, 'about:blank'], { stdio: ['ignore', 'ignore', 'pipe'] });
    const url = await new Promise((resolve, reject) => {
      let buf = '';
      const timer = setTimeout(() => reject(new Error('Chrome did not report a DevTools address')), 30000);
      this.proc.stderr.on('data', (d) => { buf += d.toString(); const m = buf.match(/DevTools listening on (ws:\/\/\S+)/); if (m) { clearTimeout(timer); resolve(m[1]); } });
      this.proc.on('exit', () => { clearTimeout(timer); reject(new Error('Chrome exited early')); });
    });
    this.ws = new WebSocket(url);
    await new Promise((r, j) => { this.ws.addEventListener('open', r); this.ws.addEventListener('error', j); });
    this.id = 0; this.pending = new Map(); this.handlers = [];
    this.ws.addEventListener('message', (e) => {
      const m = JSON.parse(e.data);
      if (m.id && this.pending.has(m.id)) { const { res, rej } = this.pending.get(m.id); this.pending.delete(m.id); if (m.error) rej(new Error(`${m.error.message}`)); else res(m.result); }
      else if (m.method) this.handlers.forEach((h) => h(m));
    });
  }
  send(method, params = {}, sessionId) {
    return new Promise((res, rej) => { const id = ++this.id; this.pending.set(id, { res, rej }); this.ws.send(JSON.stringify({ id, method, params, sessionId })); });
  }
  async stop() {
    try { await this.send('Browser.close'); } catch { /* already gone */ }
    try { this.proc.kill(); } catch { /* already gone */ }
    try { fs.rmSync(this.profile, { recursive: true, force: true }); } catch { /* ignore */ }
  }
}

/* ------------------------------------------------------------------ the checks that run inside the page */
const IN_PAGE = String.raw`
(() => {
  const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
  const desc = (el) => { if (!el || !el.tagName) return '?'; let s = el.tagName.toLowerCase(); if (el.id) s += '#' + el.id; const c = (el.getAttribute('class') || '').split(/\s+/).filter(Boolean).slice(0, 2); if (c.length) s += '.' + c.join('.'); return s; };
  const textOf = (el) => (el.textContent || '').replace(/\s+/g, ' ').trim().slice(0, 50);
  const visible = (el) => { const r = el.getBoundingClientRect(); if (r.width === 0 && r.height === 0) return false; const cs = getComputedStyle(el); return cs.display !== 'none' && cs.visibility !== 'hidden'; };
  const srOnly = (el) => { if (el.closest('.sr-only, .skip')) return true; for (let a = el; a; a = a.parentElement) { const r = a.getBoundingClientRect(); if (r.width <= 1.5 && r.height <= 1.5 && a !== document.body) return true; } return false; };
  const isScroller = (el) => { const cs = getComputedStyle(el); return ['auto', 'scroll', 'hidden', 'clip'].includes(cs.overflowX); };
  const CONTAINERS = '#view, .card, .kpi, .state, .grade-card, details.item, .avoid-item, a.gene-card, .callout, .safety-box, .empty, .note, .dl-list li, details.leftout, .fixture-banner, blockquote.quote, .strip, footer.foot, nav.tabs';

  function pageOverflow() {
    const de = document.documentElement;
    const over = Math.max(de.scrollWidth - de.clientWidth, document.body.scrollWidth - de.clientWidth);
    return over > 1 ? [{ over, scrollWidth: de.scrollWidth, clientWidth: de.clientWidth }] : [];
  }
  function cardOverflow() {
    const bad = [];
    document.querySelectorAll(CONTAINERS).forEach((c) => {
      if (!visible(c) || isScroller(c) && c.id !== 'view') return;
      const cr = c.getBoundingClientRect();
      c.querySelectorAll('*').forEach((el) => {
        if (srOnly(el)) return;
        const r = el.getBoundingClientRect();
        if (r.width === 0 || r.height === 0) return;
        if (!(r.right > cr.right + 0.5 || r.left < cr.left - 0.5)) return;
        for (let a = el.parentElement; a && a !== c; a = a.parentElement) if (isScroller(a)) return;
        if (getComputedStyle(el).position === 'absolute' && el.closest('nav')) return;
        bad.push({ container: desc(c), element: desc(el), text: textOf(el), over: Math.round(Math.max(r.right - cr.right, cr.left - r.left) * 10) / 10 });
      });
    });
    return bad.slice(0, 12);
  }
  function cutText() {
    const bad = [];
    document.querySelectorAll('body *').forEach((el) => {
      if (['INPUT', 'TEXTAREA', 'SELECT', 'SCRIPT', 'STYLE', 'OPTION'].includes(el.tagName) || !visible(el) || srOnly(el)) return;
      const cs = getComputedStyle(el);
      const clips = (cs.overflowX !== 'visible' || cs.overflowY !== 'visible');
      if (clips && (el.scrollWidth > el.clientWidth + 1 || el.scrollHeight > el.clientHeight + 1) && (el.textContent || '').trim()) bad.push({ element: desc(el), text: textOf(el), scroll: [el.scrollWidth, el.clientWidth, el.scrollHeight, el.clientHeight] });
      if (cs.textOverflow === 'ellipsis' || cs.webkitLineClamp && cs.webkitLineClamp !== 'none') bad.push({ element: desc(el), text: textOf(el), why: 'ellipsis or line clamp' });
    });
    return bad.slice(0, 12);
  }
  function parse(c) { const m = /rgba?\(([^)]+)\)/.exec(c); if (!m) return null; const p = m[1].split(/[ ,/]+/).filter(Boolean).map(Number); return { r: p[0], g: p[1], b: p[2], a: p.length > 3 ? p[3] : 1 }; }
  function lin(v) { v /= 255; return v <= 0.03928 ? v / 12.92 : Math.pow((v + 0.055) / 1.055, 2.4); }
  function lum(c) { return 0.2126 * lin(c.r) + 0.7152 * lin(c.g) + 0.0722 * lin(c.b); }
  function blend(fg, bg, a) { return { r: fg.r * a + bg.r * (1 - a), g: fg.g * a + bg.g * (1 - a), b: fg.b * a + bg.b * (1 - a), a: 1 }; }
  function backdrop(el) {
    const stack = [];
    for (let e = el; e; e = e.parentElement) { const cs = getComputedStyle(e); if (cs.backgroundImage !== 'none') return null; const bg = parse(cs.backgroundColor); if (bg && bg.a > 0) { stack.push(bg); if (bg.a === 1) break; } }
    let base = { r: 255, g: 255, b: 255, a: 1 };
    if (!stack.length || stack[stack.length - 1].a < 1) { const b = parse(getComputedStyle(document.body).backgroundColor); if (b) base = b; }
    for (let i = stack.length - 1; i >= 0; i--) base = stack[i].a === 1 ? stack[i] : blend(stack[i], base, stack[i].a);
    return base;
  }
  function opacityOf(el) { let o = 1; for (let e = el; e; e = e.parentElement) o *= Number(getComputedStyle(e).opacity); return o; }
  function contrast() {
    const bad = [], seen = new Set();
    document.querySelectorAll('body *').forEach((el) => {
      if (!visible(el) || srOnly(el) || ['SCRIPT', 'STYLE', 'OPTION'].includes(el.tagName)) return;
      const own = Array.from(el.childNodes).some((n) => n.nodeType === 3 && n.textContent.trim());
      if (!own) return;
      const cs = getComputedStyle(el), fg = parse(cs.color), bg = backdrop(el);
      if (!fg || !bg) return;
      const text = blend({ r: fg.r, g: fg.g, b: fg.b }, bg, fg.a * opacityOf(el));
      const l1 = lum(text), l2 = lum(bg), ratio = (Math.max(l1, l2) + 0.05) / (Math.min(l1, l2) + 0.05);
      const size = parseFloat(cs.fontSize), bold = Number(cs.fontWeight) >= 700;
      const need = (size >= 24 || (size >= 18.66 && bold)) ? 3 : 4.5;
      if (ratio < need) { const key = desc(el) + cs.color + cs.backgroundColor; if (seen.has(key)) return; seen.add(key); bad.push({ element: desc(el), text: textOf(el), ratio: Math.round(ratio * 100) / 100, need }); }
    });
    return bad.slice(0, 12);
  }
  function tapTargets() {
    const bad = [];
    document.querySelectorAll('a[href], button, input:not([type=hidden]), select, summary, [role=button]').forEach((el) => {
      if (!visible(el) || srOnly(el)) return;
      const cs = getComputedStyle(el);
      if (el.tagName === 'A' && cs.display === 'inline') return;       // a link inside a sentence
      const r = el.getBoundingClientRect();
      if (r.height < 43.5 || r.width < 43.5) bad.push({ element: desc(el), text: textOf(el), size: [Math.round(r.width), Math.round(r.height)] });
    });
    return bad.slice(0, 12);
  }
  function links() {
    const internal = new Set(), external = [], files = [];
    document.querySelectorAll('a[href]').forEach((a) => {
      const h = a.getAttribute('href');
      if (h.startsWith('#/')) internal.add(h);
      else if (/^https?:/i.test(h)) external.push({ href: h, target: a.getAttribute('target'), rel: a.getAttribute('rel') || '' });
      else if (!h.startsWith('#')) files.push(h);
    });
    return { internal: [...internal], external, files };
  }
  function text() { return (document.getElementById('view').innerText || ''); }
  async function visit(hash) {
    window.__errors = window.__errors || [];
    location.hash = hash;
    await sleep(60);
    const view = document.getElementById('view');
    return { hash, view: view.getAttribute('data-view'), gene: view.getAttribute('data-gene'), h1: (view.querySelector('h1') || {}).textContent || '', len: (view.innerText || '').length };
  }
  window.__qa = { pageOverflow, cardOverflow, cutText, contrast, tapTargets, links, text, visit, desc };
  return true;
})()
`;

/* ------------------------------------------------------------------ views */
const results = [];
function record(page, width, theme, view, check, items) {
  const list = Array.isArray(items) ? items : (items ? [items] : []);
  results.push({ page, width, theme, view, check, count: list.length, examples: list.slice(0, 4) });
  if (list.length) console.log(`  FAIL ${page} ${width}px ${theme} ${view} ${check}: ${list.length} ${JSON.stringify(list[0]).slice(0, 260)}`);
}

class Tab {
  constructor(browser) { this.b = browser; }
  async open(width, theme) {
    const { targetId } = await this.b.send('Target.createTarget', { url: 'about:blank' });
    this.targetId = targetId;
    const { sessionId } = await this.b.send('Target.attachToTarget', { targetId, flatten: true });
    this.sid = sessionId;
    this.errors = []; this.requests = [];
    this.b.handlers.push((m) => {
      if (m.sessionId !== this.sid) return;
      if (m.method === 'Runtime.exceptionThrown') this.errors.push(m.params.exceptionDetails.exception ? m.params.exceptionDetails.exception.description : m.params.exceptionDetails.text);
      if (m.method === 'Runtime.consoleAPICalled' && ['error', 'assert'].includes(m.params.type)) this.errors.push('console.' + m.params.type + ': ' + m.params.args.map((a) => a.value || a.description).join(' '));
      if (m.method === 'Log.entryAdded' && ['error', 'warning'].includes(m.params.entry.level)) this.errors.push('log ' + m.params.entry.level + ': ' + m.params.entry.text + ' ' + (m.params.entry.url || ''));
      if (m.method === 'Network.requestWillBeSent') this.requests.push(m.params.request.url);
    });
    for (const d of ['Page', 'Runtime', 'Network', 'Log']) await this.send(`${d}.enable`);
    await this.send('Emulation.setDeviceMetricsOverride', { width, height: HEIGHT[width] || 900, deviceScaleFactor: 1, mobile: false });
    await this.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: theme }, { name: 'prefers-reduced-motion', value: 'reduce' }] });
    this.width = width; this.theme = theme;
  }
  send(method, params) { return this.b.send(method, params, this.sid); }
  async eval(expression) {
    const r = await this.send('Runtime.evaluate', { expression, awaitPromise: true, returnByValue: true });
    if (r.exceptionDetails) throw new Error('page error: ' + (r.exceptionDetails.exception ? r.exceptionDetails.exception.description : r.exceptionDetails.text));
    return r.result.value;
  }
  async load(file, hash) {
    await new Promise(async (resolve) => {
      const done = (m) => { if (m.sessionId === this.sid && m.method === 'Page.loadEventFired') { this.b.handlers = this.b.handlers.filter((h) => h !== done); resolve(); } };
      this.b.handlers.push(done);
      await this.send('Page.navigate', { url: 'file://' + file + hash });
    });
    await this.eval(IN_PAGE);
    await sleep(120);
  }
  async visit(hash) { return this.eval(`window.__qa.visit(${JSON.stringify(hash)})`); }
  async shot(name) {
    const height = await this.eval('Math.min(Math.max(document.documentElement.scrollHeight, document.body.scrollHeight), 15000)');
    await this.send('Emulation.setDeviceMetricsOverride', { width: this.width, height, deviceScaleFactor: 1, mobile: false });
    await sleep(80);
    const { data } = await this.send('Page.captureScreenshot', { format: 'png' });
    fs.writeFileSync(path.join(OUT, name + '.png'), Buffer.from(data, 'base64'));
    if (SLICES) {     // pieces of a tall page that stay readable when they are looked at one by one
      const step = this.width <= 600 ? 1100 : 1300;
      for (let y = 0, k = 1; y < height; y += step, k++) {
        const clip = { x: 0, y, width: this.width, height: Math.min(step, height - y), scale: 1 };
        const piece = await this.send('Page.captureScreenshot', { format: 'png', clip });
        fs.writeFileSync(path.join(OUT, `${name}_s${String(k).padStart(2, '0')}.png`), Buffer.from(piece.data, 'base64'));
      }
    }
    await this.send('Emulation.setDeviceMetricsOverride', { width: this.width, height: HEIGHT[this.width] || 900, deviceScaleFactor: 1, mobile: false });
  }
  async close() { try { await this.b.send('Target.closeTarget', { targetId: this.targetId }); } catch { /* gone */ } }
}

async function layoutChecks(tab, page, view, full) {
  const w = tab.width, t = tab.theme;
  record(page, w, t, view, 'no sideways scroll', await tab.eval('window.__qa.pageOverflow()'));
  record(page, w, t, view, 'no element leaves its card', await tab.eval('window.__qa.cardOverflow()'));
  record(page, w, t, view, 'no text is cut off', await tab.eval('window.__qa.cutText()'));
  if (!full) return;
  record(page, w, t, view, 'contrast', await tab.eval('window.__qa.contrast()'));
  if (w <= 600) record(page, w, t, view, 'tap targets', await tab.eval('window.__qa.tapTargets()'));
  const text = await tab.eval('window.__qa.text()');
  let plain = text; VERDICT_PHRASES.forEach((p) => { plain = plain.split(p).join(' '); });
  record(page, w, t, view, 'plain words', JARGON.filter((j) => plain.includes(j)).map((j) => ({ word: j })));
  record(page, w, t, view, 'no em dash', text.includes(String.fromCharCode(0x2014)) ? [{ found: true }] : []);
}

function expect(page, w, t, view, name, ok, detail) { record(page, w, t, view, name, ok ? [] : [{ detail: detail || 'failed' }]); }

/* what a reader does: search and filter the finder, fold the rows of a gene, switch the form of a gene, look a gene up on the first page, show more rows of a long table */
async function behaviours(tab, page) {
  const w = tab.width, t = tab.theme, v = 'behaviour';
  const probe = await tab.eval(`(() => { const d = JSON.parse(document.getElementById('v5data').textContent); const dec = (v) => (typeof v === 'number' ? d.strings[v] : v); const r = d.rows.find((x) => x.group === 1);
    const two = d.genes.find((g) => g.disease_forms.length > 1 && d.rows.some((x) => x.gene === g.gene));
    return { name: dec(r.intervention), gene: r.gene, withPatients: d.genes.filter((g) => g.n_group1 > 0).length, status: d.genes[0].cdg_status_of_gene, withStatus: d.genes.filter((g) => g.cdg_status_of_gene === d.genes[0].cdg_status_of_gene).length,
      two: two ? { gene: two.gene, forms: two.disease_forms } : null, sources: d.sources.length, gene198: d.genes.length,
      checkWords: Object.entries(d.sources.reduce((c, s) => { c[s.check_result] = (c[s.check_result] || 0) + 1; return c; }, {})).sort((a, b) => a[1] - b[1] || (a[0] < b[0] ? -1 : 1)).map((e) => e[0]),
      absentWords: d.meta.enums.sources.check_result.filter((c) => !d.sources.some((s) => s.check_result === c)) }; })()`);
  const set = (id, val, ev) => tab.eval(`(() => { const i = document.getElementById(${JSON.stringify(id)}); i.value = ${JSON.stringify(val)}; i.dispatchEvent(new Event(${JSON.stringify(ev)})); })()`);
  // the finder
  await tab.visit('#/genes');
  await set('f-q', probe.name.toLowerCase(), 'input'); await sleep(40);
  const byName = await tab.eval(`({ cards: document.querySelectorAll('#f-list a.gene-card').length, via: document.querySelectorAll('#f-list .gc-match').length, has: !!document.querySelector('#f-list a.gene-card[data-gene="${probe.gene}"]') })`);
  expect(page, w, t, v, 'the finder finds a gene by the name of a treatment and says how', byName.has && byName.via >= 1, JSON.stringify(byName));
  await set('f-q', '', 'input');
  await set('f-record', 'g1', 'change'); await sleep(40);
  const g1 = await tab.eval("document.querySelectorAll('#f-list a.gene-card').length");
  expect(page, w, t, v, 'the filter for a treatment used in patients keeps those genes only', g1 === probe.withPatients, `${g1} of ${probe.withPatients}`);
  await set('f-record', '', 'change');
  await set('f-cdg', probe.status, 'change'); await sleep(40);
  const st = await tab.eval("document.querySelectorAll('#f-list a.gene-card').length");
  expect(page, w, t, v, 'the filter for the status of the gene keeps those genes only', st === probe.withStatus, `${st} of ${probe.withStatus}`);
  await set('f-cdg', '', 'change'); await sleep(40);
  expect(page, w, t, v, 'the finder lists every gene again when the filters are cleared', (await tab.eval("document.querySelectorAll('#f-list a.gene-card').length")) === probe.gene198);
  // a single match opens the gene with the Enter key
  await set('f-q', probe.gene.toLowerCase(), 'input');
  await tab.eval("document.getElementById('f-q').dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true }))"); await sleep(80);
  expect(page, w, t, v, 'Enter in the finder opens a gene whose symbol is typed', (await tab.eval('location.hash')).startsWith('#/gene/' + probe.gene), await tab.eval('location.hash'));
  // coming back to the finder from a gene puts the reader where the reader was
  await tab.visit('#/genes');
  await set('f-q', '', 'input');                 // the search of the test above is still in the finder
  await tab.eval("window.scrollTo(0, 1500)"); await sleep(40);
  const placed = await tab.eval('window.scrollY');
  await tab.eval("document.querySelectorAll('#f-list a.gene-card')[Math.min(30, document.querySelectorAll('#f-list a.gene-card').length - 1)].click()"); await sleep(80);
  const onGene = await tab.eval("document.getElementById('view').getAttribute('data-view')");
  await tab.eval('history.back()'); await sleep(120);
  const back = await tab.eval('({ view: document.getElementById("view").getAttribute("data-view"), y: window.scrollY })');
  expect(page, w, t, v, 'the back button returns to the finder at the place that the reader left', onGene === 'gene' && back.view === 'genes' && Math.abs(back.y - placed) < 6, JSON.stringify({ placed, onGene, back }));
  // the rows of a gene fold and unfold
  const gene = await tab.visit('#/gene/' + encodeURIComponent(probe.gene));
  const total = await tab.eval("document.querySelectorAll('details.item').length");
  await tab.eval("document.querySelector('button[data-fold=\"close\"]').click()");
  const closed = await tab.eval("document.querySelectorAll('details.item[open]').length");
  await tab.eval("document.querySelector('button[data-fold=\"open\"]').click()");
  const opened = await tab.eval("document.querySelectorAll('details.item[open]').length");
  expect(page, w, t, v, 'collapse all and expand all fold every row', total > 0 && closed === 0 && opened === total, `${total} ${closed} ${opened}`);
  const jump = await tab.eval("(() => { const b = document.querySelector('button[data-jump=\"group-avoid\"]'); b.click(); return !!document.getElementById('group-avoid'); })()");
  expect(page, w, t, v, 'the jump button finds its group', jump && gene.view === 'gene');
  // the forms of a gene
  if (probe.two) {
    await tab.visit('#/gene/' + encodeURIComponent(probe.two.gene));
    const chips = await tab.eval("Array.from(document.querySelectorAll('.card .chips a.chip')).map((a) => a.textContent)");
    expect(page, w, t, v, 'a gene with two forms offers both forms', JSON.stringify(chips) === JSON.stringify(probe.two.forms), JSON.stringify(chips));
    await tab.eval("document.querySelectorAll('.card .chips a.chip')[1].click()"); await sleep(80);
    const now = await tab.eval("document.getElementById('view').getAttribute('data-form')");
    expect(page, w, t, v, 'the second form opens its own page', now === probe.two.forms[1], now);
  }
  // the first page finds a gene
  await tab.visit('#/start');
  await set('start-q', probe.gene.toLowerCase(), 'input');
  await tab.eval("document.getElementById('start-go').click()"); await sleep(80);
  expect(page, w, t, v, 'the first page opens the gene that is typed', (await tab.eval('location.hash')).startsWith('#/gene/' + probe.gene), await tab.eval('location.hash'));
  await tab.visit('#/start');
  await set('start-q', 'zzzz-no-such-gene', 'input');
  await tab.eval("document.getElementById('start-go').click()"); await sleep(60);
  expect(page, w, t, v, 'the first page says when nothing matches', (await tab.eval("document.getElementById('start-msg').textContent")).startsWith('No gene, form or treatment matched'));
  // a long table shows more rows on request
  await tab.visit('#/methods');
  const before = await tab.eval("document.querySelectorAll('#s-body tr').length");
  if (probe.sources > before) {
    await tab.eval("document.querySelector('#s-more button').click()"); await sleep(60);
    const after = await tab.eval("document.querySelectorAll('#s-body tr').length");
    expect(page, w, t, v, 'show more adds rows to the table of sources', after > before && after <= probe.sources, `${before} -> ${after}`);
  }
  // the filter for the result of the check, tried on the rarest result that a record has (the real tables hold no retracted record, the fixture holds all five results)
  if (probe.checkWords.length) {
    const word = probe.checkWords[0];
    await set('s-check', word, 'change'); await sleep(40);
    expect(page, w, t, v, 'the filter for the check result keeps those records only', await tab.eval(`(() => { const rows = Array.from(document.querySelectorAll('#s-body tr')); return rows.length > 0 && rows.every((r) => { const c = r.querySelector('td[data-label="Automatic check"] .tag'); return c && c.textContent === ${JSON.stringify(word)}; }); })()`), word);
  }
  if (probe.absentWords.length) {
    await set('s-check', probe.absentWords[0], 'change'); await sleep(40);
    expect(page, w, t, v, 'a check result that no record has gives the message that no record matches', await tab.eval("(() => { const rows = document.querySelectorAll('#s-body tr'); return rows.length === 1 && !!rows[0].querySelector('td.full') && rows[0].textContent.startsWith('No record matches'); })()"), probe.absentWords[0]);
  }
  await set('s-check', '', 'change');
}

async function runSession(browser, pageInfo, width, theme, state) {
  const tab = new Tab(browser);
  await tab.open(width, theme);
  const page = pageInfo.name, file = pageInfo.file, folder = path.dirname(file);
  try {
    await tab.load(file, '#/start');
    const html = fs.readFileSync(file, 'utf-8');
    const fixture = /"fixture":true/.test(html);
    const data = await tab.eval(`(() => { const d = JSON.parse(document.getElementById('v5data').textContent); return { genes: d.genes.map((g) => ({ gene: g.gene, forms: g.disease_forms, n1: g.n_group1, n2: g.n_group2, n3: g.n_group3, n4: g.n_symptom, na: g.n_avoid })), rows: d.rows.map((r) => ({ gene: r.gene, form: r.disease_form, group: r.group, left: r.left_out })), blind: d.scorecard.filter((r) => r.block_role === 'blind').length }; })()`);
    const g3 = {}; data.rows.forEach((r) => { if (r.group === 3 && !r.left) g3[r.gene] = (g3[r.gene] || 0) + 1; });
    const kinds = (g) => [g.n1 > 0, g.n2 > 0, !!g3[g.gene], g.n4 > 0].filter(Boolean).length;
    const full = data.genes.find((g) => kinds(g) === 4 && g.forms.length === 1) || data.genes.find((g) => kinds(g) === 4) || data.genes.slice().sort((a, b) => kinds(b) - kinds(a))[0];
    const empty = data.genes.find((g) => !g3[g.gene] && g.n1 + g.n2 + g.n4 === 0);                // a gene with nothing on record (real tables may have none)
    const noLeadEvidence = data.genes.find((g) => !g3[g.gene] && g.n1 + g.n2 > 0);
    const views = [['start', '#/start'], ['genes', '#/genes'], ['gene-all-groups', '#/gene/' + encodeURIComponent(full.gene) + '/' + encodeURIComponent(full.forms[0])],
      ['avoid', '#/avoid'], ['tests', '#/tests'], ['safety', '#/safety'], ['methods', '#/methods']];
    if (empty) views.splice(3, 0, ['gene-no-lead', '#/gene/' + encodeURIComponent(empty.gene)]);
    if (noLeadEvidence) views.splice(empty ? 4 : 3, 0, ['gene-evidence-no-lead', '#/gene/' + encodeURIComponent(noLeadEvidence.gene)]);
    if (!empty) console.log('  note: no gene has nothing on record, so the view of a gene with no lead is not checked');
    const internal = new Set(), outside = [], files = new Set();
    // the theme switch, on the first view
    const dark = theme === 'dark';
    const bg0 = await tab.eval('getComputedStyle(document.body).backgroundColor');
    const attr0 = await tab.eval("document.documentElement.getAttribute('data-theme')");
    expect(page, width, theme, 'start', 'the page follows the system theme at first', attr0 === null && bg0 === (dark ? 'rgb(16, 28, 37)' : 'rgb(245, 243, 236)'), `${attr0} ${bg0}`);
    await tab.eval("document.getElementById('btn-theme').click()"); await sleep(60);
    const bg1 = await tab.eval('getComputedStyle(document.body).backgroundColor');
    const attr1 = await tab.eval("document.documentElement.getAttribute('data-theme')");
    expect(page, width, theme, 'start', 'the theme switch changes the theme', attr1 === (dark ? 'light' : 'dark') && bg1 !== bg0, `${attr1} ${bg1}`);
    await tab.eval("document.getElementById('btn-theme').click()"); await sleep(60);
    const bg2 = await tab.eval('getComputedStyle(document.body).backgroundColor');
    expect(page, width, theme, 'start', 'the theme switch goes back', bg2 === bg0, `${bg2} ${bg0}`);
    await tab.eval("document.documentElement.removeAttribute('data-theme'); try { localStorage.removeItem('cdg-v5-theme'); } catch (e) {}");
    for (const [view, hash] of views) {
      if (ONLY && ONLY !== view && !(pageInfo.main === false && view === 'tests')) continue;
      if (!pageInfo.main && view !== 'tests') continue;
      const info = await tab.visit(hash);
      expect(page, width, theme, view, 'the view opens', info.view && info.view !== 'notfound' && info.len > 200, JSON.stringify(info));
      await tab.eval("document.querySelectorAll('details.item, details.card').forEach((d) => { d.open = true; })");
      await layoutChecks(tab, page, view, true);
      const l = await tab.eval('window.__qa.links()');
      l.internal.forEach((h) => internal.add(h)); l.files.forEach((f) => files.add(f));
      l.external.forEach((e) => outside.push(e));
      // what each view must show
      const must = await tab.eval(`(() => { const v = document.getElementById('view'); const q = (s) => v.querySelectorAll(s).length; const t = v.innerText;
        return { kpis: q('.kpi'), kpiLimits: Array.from(v.querySelectorAll('.kpi')).filter((k) => (k.querySelector('.limit') || {}).textContent.trim().length > 20).length, cards: q('a.gene-card'),
        groups: Array.from(v.querySelectorAll('section.group')).map((s) => s.id), items: Array.from(v.querySelectorAll('section.group')).map((s) => s.querySelectorAll('details.item').length),
        empties: Array.from(v.querySelectorAll('section.group')).map((s) => s.querySelector('.empty') ? s.querySelector('.empty').textContent.trim().slice(0, 60) : ''),
        h2: Array.from(v.querySelectorAll('h2')).map((h) => h.textContent.trim().slice(0, 40)), grades: q('.grade-card'), rows: q('table.t tbody tr'), downloads: q('a[download]'), terms: t.includes(${JSON.stringify(NON_COMMERCIAL)}),
        hyp: t.includes('A hypothesis for laboratory testing, not a recommendation.'), banner: !!document.querySelector('.fixture-banner'), states: Array.from(v.querySelectorAll('.state')).map((s) => s.getAttribute('data-state')) }; })()`);
      if (view === 'start') {
        expect(page, width, theme, view, 'six numbers, each with its limit', must.kpis >= 6 && must.kpiLimits === must.kpis, JSON.stringify([must.kpis, must.kpiLimits]));
        expect(page, width, theme, view, 'the terms of use are on the first page', must.terms);
        expect(page, width, theme, view, 'the hypothesis sentence is on the first page', must.hyp);
      }
      if (view === 'genes') expect(page, width, theme, view, 'the finder lists all genes', must.cards === data.genes.length, String(must.cards));
      if (view.startsWith('gene-')) {
        expect(page, width, theme, view, 'groups come in order, then tried or avoid', JSON.stringify(must.groups) === JSON.stringify(['group-1', 'group-2', 'group-3', 'group-4', 'group-avoid']), JSON.stringify(must.groups));
        if (view === 'gene-all-groups') {
          // the fixture has a gene with a row in every group; a real build may have none, and then every group of the gene with the most groups shows rows or says none found
          if (kinds(full) === 4) expect(page, width, theme, view, 'every group of this gene has rows', must.items.slice(0, 4).every((n) => n > 0), JSON.stringify(must.items));
          else expect(page, width, theme, view, 'every group of this gene has rows or says none found', must.items.slice(0, 4).every((n, i) => n > 0 || (must.empties[i] || '').startsWith('None found.')), JSON.stringify([must.items, must.empties]));
        }
        if (view === 'gene-no-lead') expect(page, width, theme, view, 'every group says none found, and group 3 says no lead meets the bar yet', must.empties.slice(0, 4).every((e) => e.startsWith('None found.')) && (await tab.eval("document.querySelector('#group-3 .empty').textContent.includes('No lead meets the bar yet')")), JSON.stringify(must.empties));
        if (view === 'gene-evidence-no-lead') expect(page, width, theme, view, 'group 3 says no lead meets the bar yet', must.empties[2].includes('None found.') && (await tab.eval("document.querySelector('#group-3 .empty').textContent.includes('No lead meets the bar yet')")), JSON.stringify(must.empties));
      }
      if (view === 'avoid') {
        expect(page, width, theme, view, 'the table has rows', must.rows > 0);
        const before = must.rows;
        await tab.eval("(() => { const i = document.getElementById('a-q'); i.value = 'zzzz-no-such'; i.dispatchEvent(new Event('input')); })()"); await sleep(40);
        const after = await tab.eval("document.querySelectorAll('#a-body tr').length");
        expect(page, width, theme, view, 'the search filters the table', after === 1 && before > 1, `${before} -> ${after}`);
        await tab.eval("(() => { const i = document.getElementById('a-q'); i.value = ''; i.dispatchEvent(new Event('input')); })()");
        await tab.eval("document.querySelector('#a-reasons button[data-reason=\"harm\"]').click()"); await sleep(40);
        const harm = await tab.eval("Array.from(document.querySelectorAll('#a-body tr')).every((r) => r.querySelector('.tag').textContent === 'harm')");
        expect(page, width, theme, view, 'the reason filter filters the table', harm);
        await tab.eval("document.querySelector('#a-reasons button[data-reason=\"\"]').click()");
      }
      if (view === 'tests') {
        const h2 = must.h2;
        expect(page, width, theme, view, 'block D comes first, then block C, then the development blocks', /^Block D/.test(h2[0]) && /^Block C/.test(h2[1]) && /^Development/.test(h2[2]), JSON.stringify(h2));
        expect(page, width, theme, view, 'block D shows a plain sentence or its results', pageInfo.main ? must.states.length > 0 : true, JSON.stringify(must.states));
        const hasLiterature = await tab.eval("!!JSON.parse(document.getElementById('v5data').textContent).literature");
        if (hasLiterature) {
          const says = await tab.eval("(() => { const c = document.querySelector('[data-card=literature]'); return !!c && /not a blind test/.test(c.querySelector('h2').textContent) && /never a blind test/.test(c.textContent); })()");
          expect(page, width, theme, view, 'the test on the CDG literature follows the development blocks and says that it is not blind', /CDG literature/.test(h2[3] || '') && says, JSON.stringify(h2));
        }
      }
      if (view === 'safety') expect(page, width, theme, view, 'four grades are explained', must.grades === 4);
      if (view === 'methods') {
        expect(page, width, theme, view, 'five tables can be downloaded', must.downloads === 5, String(must.downloads));
        expect(page, width, theme, view, 'the sources table has rows', must.rows > 0);
      }
      expect(page, width, theme, view, 'the fixture banner is shown on fixture data only', must.banner === fixture, String(must.banner));
      expect(page, width, theme, view, 'the page raised no error', tab.errors.length === 0, JSON.stringify(tab.errors.slice(0, 2)));
      const verdictState = !pageInfo.main && view === 'tests' ? '_' + page : '';
      await tab.shot(`${pageInfo.main ? '' : 'variant_'}${view}${verdictState}_${width}_${theme}`.replace(/^_/, ''));
    }
    if (!pageInfo.main) return;
    if (theme === 'light' && !ONLY) await behaviours(tab, page);
    // the menu on a narrow screen
    if (width <= 860 && !ONLY) {
      await tab.visit('#/start');
      await tab.eval("document.getElementById('btn-menu').click()"); await sleep(60);
      const open = await tab.eval("(() => { const l = document.getElementById('nav-links'); return getComputedStyle(l).display !== 'none' && l.getBoundingClientRect().height > 100; })()");
      expect(page, width, theme, 'menu', 'the menu opens', open);
      await layoutChecks(tab, page, 'menu', true);
      await tab.shot(`menu_${width}_${theme}`);
      await tab.eval("document.getElementById('btn-menu').click()");
    }
    // every internal link of every view opens a view, and the gene pages are swept at both widths in the light theme and at the narrow width in the dark one
    if (state.sweep && !ONLY) {
      const wanted = [...internal].sort();
      if (theme === 'light' || width <= 600) {
        let bad = [], pages = 0;
        for (const hash of wanted) {
          const info = await tab.visit(hash);
          pages++;
          if (!info.view || info.view === 'notfound' || info.len < 100) bad.push({ hash, info });
          if (hash.startsWith('#/gene/')) {
            const o = await tab.eval('[window.__qa.pageOverflow(), window.__qa.cardOverflow(), window.__qa.cutText()]');
            if (o.some((x) => x.length)) bad.push({ hash, overflow: o.map((x) => x[0]) });
          }
        }
        record(page, width, theme, 'sweep', `all ${pages} internal links open a view and the gene pages hold the layout rules`, bad);
        state.swept = (state.swept || 0) + pages;
      }
    }
    // outside links and downloads
    const badOut = [];
    outside.forEach((e) => {
      let u; try { u = new URL(e.href); } catch { badOut.push({ href: e.href, why: 'not a URL' }); return; }
      const ok = u.protocol === 'https:' && (ALLOWED_HOSTS.includes(u.hostname) || (fixture && u.hostname === FIXTURE_HOST));
      if (!ok) badOut.push({ href: e.href, why: 'host not on the allowlist' });
      if (e.target !== '_blank' || !/noopener/.test(e.rel) || !/noreferrer/.test(e.rel)) badOut.push({ href: e.href, why: 'opens without rel noopener noreferrer' });
    });
    record(page, width, theme, 'links', 'every outside link is on the allowlist', badOut);
    const missing = [...files].filter((f) => !fs.existsSync(path.join(folder, f)));
    record(page, width, theme, 'links', 'every download file exists next to the page', missing.map((f) => ({ file: f })));
    record(page, width, theme, 'network', 'nothing outside the page was requested', tab.requests.filter((u) => !u.startsWith('file:') && !u.startsWith('data:') && !u.startsWith('about:')).map((u) => ({ url: u })));
    state.outside = (state.outside || 0) + outside.length;
  } finally {
    await tab.close();
  }
}

/* ------------------------------------------------------------------ self-test: the checks must see a fault that is put in on purpose */
async function selfTest(browser) {
  const file = render(path.join(OUT, 'pages', 'selftest'));
  const tab = new Tab(browser);
  await tab.open(390, 'light');
  const wanted = { 'an element wider than its card': 'cardOverflow', 'a page that scrolls sideways': 'pageOverflow', 'text that is cut off': 'cutText', 'text with low contrast': 'contrast', 'a tap target that is too small': 'tapTargets' };
  try {
    await tab.load(file, '#/start');
    await tab.visit('#/start');
    await tab.eval(`(() => {
      const card = document.querySelector('.card');
      card.insertAdjacentHTML('beforeend', '<div style="width:900px;height:20px;background:#c00">wide</div>');
      card.insertAdjacentHTML('beforeend', '<div style="width:60px;height:20px;overflow:hidden;white-space:nowrap">a long text that is cut off at the edge</div>');
      card.insertAdjacentHTML('beforeend', '<p style="color:#bbb;background:#fff;margin:0">text with low contrast</p>');
      card.insertAdjacentHTML('beforeend', '<button type="button" style="width:20px;height:20px;min-height:0;padding:0">x</button>');
    })()`);
    let ok = true;
    for (const [what, fn] of Object.entries(wanted)) {
      const found = await tab.eval(`window.__qa.${fn}()`);
      console.log(`  ${found.length ? 'seen   ' : 'MISSED '} ${what}`);
      ok = ok && found.length > 0;
    }
    return ok;
  } finally {
    await tab.close();
  }
}

/* ------------------------------------------------------------------ main */
const chrome = findChrome();
if (!chrome) {
  console.log('layout check SKIPPED: no Chrome or Chromium found (give its path with --chrome or CHROME_PATH). Only the checks of tests/test_v5_explorer.py can run.');
  process.exit(0);
}
const browser = new Browser();
if (flag('--self-test')) {
  try { await browser.start(chrome); const ok = await selfTest(browser); console.log(ok ? 'self-test passed: every injected fault was seen' : 'self-test FAILED: a fault was not seen'); process.exitCode = ok ? 0 : 1; } finally { await browser.stop(); }
  process.exit(process.exitCode || 0);
}
const pages = pagesToCheck();
const state = { sweep: !flag('--no-sweep') };
const started = Date.now();
try {
  await browser.start(chrome);
  for (const pageInfo of pages) {
    for (const width of WIDTHS) {
      for (const theme of THEMES) {
        console.log(`checking ${pageInfo.name} at ${width}px in the ${theme} theme`);
        await runSession(browser, pageInfo, width, theme, state);
      }
    }
  }
} finally {
  await browser.stop();
}
const failed = results.filter((r) => r.count > 0);
fs.writeFileSync(path.join(OUT, 'qa_report.json'), JSON.stringify({ chrome, pages: pages.map((p) => p.name), widths: WIDTHS, themes: THEMES, checks: results.length, failed: failed.length, swept: state.swept || 0, outsideLinks: state.outside || 0, seconds: Math.round((Date.now() - started) / 1000), results: failed }, null, 1));
console.log(`\n${results.length} checks, ${failed.length} failed, ${state.swept || 0} pages swept, ${state.outside || 0} outside links seen; screenshots and report in ${OUT}`);
process.exit(failed.length ? 1 : 0);
