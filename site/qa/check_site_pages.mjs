#!/usr/bin/env node
/* Layout and behaviour check of the public pages of the site folder, run in the installed Chrome (headless), with no package to install.

usage (repository root):
  node site/qa/check_site_pages.mjs [--out DIR] [--chrome PATH] [--site DIR] [--only NAME] [--width PX] [--theme light|dark] [--slices] [--self-test]

It checks the landing page, the progression page, the archived explorers of versions 4 and 5, and the latest explorer of version 6, as they are served from
`standalone_reports/` (--site gives another folder), at 1440 px and 390 px (the page is laid out at that width with the DevTools emulation) in the light and in the dark theme.
For every page, width and theme it checks:
  - no sideways scroll of the page, no element that leaves its card, no text that is cut off (a scrolling table region that a reader can focus is allowed),
  - the contrast of every text against its background (4.5 to 1, or 3 to 1 for large text) and, at 600 px and less, the size of every tap target (44 px; for the archived explorer of version 4,
    which is frozen, only its banner),
  - nothing is requested from outside the page (only file, data and about addresses), no script error and no policy violation is raised, no em dash in the text,
  - every link of the page: a file that exists next to it, a part of the page (#id) that exists, an address inside an explorer that the explorer opens, and an outside link only to PubMed,
    a DOI, a trial registry or the repository, with rel noopener noreferrer when it opens a new window.
What a reader does is checked too: the gene finder of the landing page opens a gene page of the explorer of version 6, lists several matches and says when nothing matches;
the progression page re-draws its charts from their buttons and switches its theme; the banners of the archived explorers link to the explorer of version 6 and say that they are archived;
and every tab and sample gene page of the version 5 and version 6 explorers renders in plain English without layout or contrast defects.
Screenshots of every page, width and theme are saved to <out> (default: $CDG_V6_WORK/qa_site or ~/.cache/cdg_v6_work/qa_site), outside git; with --slices every screenshot is also saved in
pieces of 1100 px (narrow) or 1300 px (wide), for looking at a tall page closely.
With --self-test it puts five faults into the landing page on purpose (a wide element, sideways scroll, cut text, low contrast, a small tap target) and fails when a check does not see one.
Exit code 1 when anything fails; the report is <out>/qa_report.json. Without a Chrome the check is skipped (exit code 0, nothing written).
*/
import { spawn } from 'node:child_process';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const HERE = path.dirname(fileURLToPath(import.meta.url));
const REPO = path.resolve(HERE, '..', '..');
const args = process.argv.slice(2);
const flag = (name) => args.includes(name);
const value = (name, fallback = null) => (args.includes(name) ? args[args.indexOf(name) + 1] : fallback);

const WORK = process.env.CDG_V6_WORK || process.env.CDG_V5_WORK || path.join(os.homedir(), '.cache', 'cdg_v6_work');
const OUT = path.resolve(value('--out', path.join(WORK, 'qa_site')));
const SITE = path.resolve(value('--site', path.join(REPO, 'standalone_reports')));
const WIDTHS = value('--width') ? [Number(value('--width'))] : [1440, 390];
const THEMES = value('--theme') ? [value('--theme')] : ['light', 'dark'];
const ONLY = value('--only');
const SLICES = flag('--slices');
const HEIGHT = { 1440: 900, 390: 844 };
const EXPLORER_V6 = 'CDG_v6_drug_repurposing_explorer.html';
const DECK_V6 = 'CDG_v6_results_deck.html';
const EXPLORER_V5 = 'CDG_v5_treatment_hypothesis_explorer.html';
const EXPLORER_V4 = 'CDG_v4_drug_repurposing_explorer.html';
const ROUTES = {
  [EXPLORER_V6]: ['overview', 'start', 'results', 'genes', 'avoid', 'bench', 'tests', 'safety', 'methods'],
  [EXPLORER_V5]: ['start', 'genes', 'avoid', 'tests', 'safety', 'methods'],
  [EXPLORER_V4]: ['overview', 'results', 'genes', 'bench', 'methods'],
};
const ALLOWED_OUTSIDE = [/^https:\/\/pubmed\.ncbi\.nlm\.nih\.gov\//, /^https:\/\/doi\.org\//, /^https:\/\/clinicaltrials\.gov\//, /^https:\/\/github\.com\/Huang-lab\/cdg-repurposing-atlas(\/|$)/];
// The names that a reader must never see: all underscored columns across the tables of versions 5 and 6, plus the names of internal models, blocks and files.
const COLUMN_NAMES = ['G1_power', 'G2_skill', 'G3_adjacency', 'G3_beats_baselines', 'G3_popularity', 'G3b_mrr_vs_popularity', 'G4_enrichment', 'G5_safety', 'allele_stratum', 'also_approved_drug', 'approval_basis', 'approval_status', 'architecture_class', 'biochemical_role', 'black_box_warning', 'block_role', 'cdg_evidence_level', 'cdg_evidence_quote', 'cdg_evidence_records', 'cdg_literature_status', 'cdg_status_of_gene', 'chaperone_eligible', 'check_result', 'chembl_id', 'cns_mpo_5', 'conflicting_evidence', 'contra_covered', 'contra_mw_p', 'diff_vs_adj', 'diff_vs_pop', 'disease_form', 'disease_forms', 'donor_loading_note', 'drug_name', 'evidence_basis', 'evidence_level', 'evidence_quote', 'evidence_records', 'evidence_tier', 'first_group1', 'first_group2', 'first_group3', 'gain_drop_top2', 'gain_jackknife_min', 'gain_vs_shuffle', 'gene_shuffle_p', 'gene_specific_score', 'group_label', 'hypothesis_statement', 'intervention_kind', 'k1_score', 'label_ids', 'library_id', 'mean_percentile_rank', 'mechanism_rationale', 'mpr_cluster_balanced', 'mrr_diff_vs_pop', 'n_avoid', 'n_group1', 'n_group2', 'n_group3', 'n_known_missense', 'n_library', 'n_supporting_engines', 'n_symptom', 'n_tried_or_avoid', 'n_verified_cdg_interventions', 'negative_note', 'number_treated', 'nutrient_name', 'organ_flags', 'outcome_kind', 'overall_priority_score', 'p_beats_adj', 'p_beats_pop', 'p_mrr_vs_pop', 'pos_covered', 'pos_total', 'power_class', 'primary_engine', 'primary_layer', 'primary_layer_hit_rate', 'rank_in_group', 'rank_within_gene', 'reason_type', 'reciprocal_rank', 'recommended_bench_assay', 'record_id', 'record_type', 'registered_test_passed', 'rows_citing', 'rule_family', 'rule_tested', 'rule_track_record', 'safety_grade', 'safety_reasons', 'safety_sentences', 'safety_summary', 'shuffle_p', 'split_role', 'status_statement', 'strict_covered', 'study_design', 'supporting_engines', 'therapeutic_id', 'top10_fold', 'top10_hits', 'top10_recall', 'top1_recall', 'top25_recall', 'top5_recall', 'top_approved_drug', 'top_approved_drug_safety', 'top_approved_drug_tier', 'top_clean_nutrient', 'top_clean_nutrient_safety', 'top_clean_nutrient_tier', 'v6_clean_nutrients', 'v6_exploratory_tx_drugs', 'v6_mechanistic_or_ev_drugs', 'v6_total_approved_drugs', 'variants_concerned'];
const SCORE_CODES = ['e_level', 'MRR', 'Mann-Whitney', 'sealed_C', 'sealed_D', 'dev_v4', 'v3_B_regression', 'blockB', 'pChEMBL', 'ordinal stack', 'K1_without', 'ENGINE__', 'stack_v5', 'stack_v6', 'PROTOCOL_FROZEN', 'library_v4', 'V4_devonly', 'V4_genespec', 'D_v6_approved', 'N_v6_nutr', 'NOT_GRADED', '.csv', '.json', '.py', 'cdg_198_', 'cdg_v5_', 'cdg_v6_'];
const SHOWN_AS_GIVEN = ['validated on the secondary endpoint (MRR against popularity)'];
const DOWNLOAD_LINE = /^cdg_[a-z0-9_]+\.csv \u00b7 /;
const CODE_WORDS = [/\bK1\b/, /\bP1\b/, /\bP2\b/, /\bG2 /, /\bG5 /];
const PAGES = [
  { name: 'landing', file: 'index.html' },
  { name: 'progression', file: 'CDG_progression.html' },
  { name: 'v4_archive', file: EXPLORER_V4, tapScope: '#archive-banner' },
  { name: 'v5_archive', file: EXPLORER_V5 },
  { name: 'v6_explorer', file: EXPLORER_V6 },
].filter((p) => !ONLY || p.name === ONLY);
const CHECK_V6_DECK = !ONLY || ONLY === 'v6_deck';

fs.mkdirSync(OUT, { recursive: true });
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

/* ------------------------------------------------------------------ Chrome over the DevTools protocol */
function findChrome() {
  const candidates = [value('--chrome'), process.env.CHROME_PATH, '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome', '/usr/bin/google-chrome', '/usr/bin/google-chrome-stable', '/usr/bin/chromium', '/usr/bin/chromium-browser'].filter(Boolean);
  for (const c of candidates) if (fs.existsSync(c)) return c;
  return null;
}
class Browser {
  async start(chrome) {
    this.profile = fs.mkdtempSync(path.join(os.tmpdir(), 'cdgsite-'));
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
  const desc = (el) => { if (!el || !el.tagName) return '?'; let s = el.tagName.toLowerCase(); if (el.id) s += '#' + el.id; const c = (el.getAttribute('class') || '').split(/\s+/).filter(Boolean).slice(0, 2); if (c.length) s += '.' + c.join('.'); return s; };
  const textOf = (el) => (el.textContent || '').replace(/\s+/g, ' ').trim().slice(0, 60);
  const visible = (el) => { const r = el.getBoundingClientRect(); if (r.width === 0 && r.height === 0) return false; const cs = getComputedStyle(el); return cs.display !== 'none' && cs.visibility !== 'hidden'; };
  const srOnly = (el) => { if (el.closest('.sr-only, .skip')) return true; for (let a = el; a; a = a.parentElement) { const r = a.getBoundingClientRect(); if (r.width <= 1.5 && r.height <= 1.5 && a !== document.body) return true; } return false; };
  const scrolls = (el) => { const cs = getComputedStyle(el); return ['auto', 'scroll'].includes(cs.overflowX); };
  const CONTAINERS = '.card, .subcard, .kpi, .status, .banner, .archive-banner, .find, .prog-bar, .tstep, .cf-row, .trust, .strip, header, footer, nav';

  function pageOverflow() {
    const de = document.documentElement;
    const over = Math.max(de.scrollWidth - de.clientWidth, document.body.scrollWidth - de.clientWidth);
    return over > 1 ? [{ over, scrollWidth: de.scrollWidth, clientWidth: de.clientWidth }] : [];
  }
  function cardOverflow() {
    const bad = [];
    document.querySelectorAll(CONTAINERS).forEach((c) => {
      if (!visible(c) || scrolls(c)) return;
      const cr = c.getBoundingClientRect();
      c.querySelectorAll('*').forEach((el) => {
        if (srOnly(el)) return;
        const r = el.getBoundingClientRect();
        if (r.width === 0 || r.height === 0) return;
        if (!(r.right > cr.right + 0.5 || r.left < cr.left - 0.5)) return;
        for (let a = el.parentElement; a && a !== c; a = a.parentElement) if (scrolls(a)) return;
        bad.push({ container: desc(c), element: desc(el), text: textOf(el), over: Math.round(Math.max(r.right - cr.right, cr.left - r.left) * 10) / 10 });
      });
    });
    return bad.slice(0, 12);
  }
  function cutText() {
    const bad = [];
    document.querySelectorAll('body *').forEach((el) => {
      if (['INPUT', 'TEXTAREA', 'SELECT', 'SCRIPT', 'STYLE', 'OPTION'].includes(el.tagName) || !visible(el) || srOnly(el) || scrolls(el)) return;
      const cs = getComputedStyle(el);
      const clips = (cs.overflowX !== 'visible' || cs.overflowY !== 'visible');
      if (clips && (el.scrollWidth > el.clientWidth + 1 || el.scrollHeight > el.clientHeight + 1) && (el.textContent || '').trim()) bad.push({ element: desc(el), text: textOf(el), scroll: [el.scrollWidth, el.clientWidth, el.scrollHeight, el.clientHeight] });
      if (cs.textOverflow === 'ellipsis' || (cs.webkitLineClamp && cs.webkitLineClamp !== 'none')) bad.push({ element: desc(el), text: textOf(el), why: 'ellipsis or line clamp' });
    });
    return bad.slice(0, 12);
  }
  function scrollRegions() {
    const bad = [];
    document.querySelectorAll('body *').forEach((el) => {
      if (!visible(el) || !scrolls(el) || el.scrollWidth <= el.clientWidth + 1) return;
      if (el.getAttribute('tabindex') !== '0' || !(el.getAttribute('aria-label') || '').trim()) bad.push({ element: desc(el), tabindex: el.getAttribute('tabindex'), label: el.getAttribute('aria-label') });
    });
    return bad;
  }
  function parse(c) { const m = /rgba?\(([^)]+)\)/.exec(c); if (!m) return null; const p = m[1].split(/[ ,/]+/).filter(Boolean).map(Number); return { r: p[0], g: p[1], b: p[2], a: p.length > 3 ? p[3] : 1 }; }
  function lin(v) { v /= 255; return v <= 0.03928 ? v / 12.92 : Math.pow((v + 0.055) / 1.055, 2.4); }
  function lum(c) { return 0.2126 * lin(c.r) + 0.7152 * lin(c.g) + 0.0722 * lin(c.b); }
  function blend(fg, bg, a) { return { r: fg.r * a + bg.r * (1 - a), g: fg.g * a + bg.g * (1 - a), b: fg.b * a + bg.b * (1 - a), a: 1 }; }
  function backdrop(el) {
    const stack = [];
    for (let e = el; e; e = e.parentElement) { const cs = getComputedStyle(e); if (cs.backgroundImage !== 'none' && e !== document.documentElement) return null; const bg = parse(cs.backgroundColor); if (bg && bg.a > 0) { stack.push(bg); if (bg.a === 1) break; } }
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
  function tapTargets(scope) {
    const bad = [];
    (scope ? document.querySelectorAll(scope + ' a[href], ' + scope + ' button') : document.querySelectorAll('a[href], button, input:not([type=hidden]), select, summary, [role=button]')).forEach((el) => {
      if (!visible(el) || srOnly(el)) return;
      const cs = getComputedStyle(el);
      if (el.tagName === 'A' && cs.display === 'inline') return;
      const r = el.getBoundingClientRect();
      if (r.height < 43.5 || r.width < 43.5) bad.push({ element: desc(el), text: textOf(el), size: [Math.round(r.width), Math.round(r.height)] });
    });
    return bad.slice(0, 12);
  }
  function links() {
    return Array.from(document.querySelectorAll('a[href]')).map((a) => ({ href: a.getAttribute('href'), text: textOf(a), target: a.getAttribute('target'), rel: a.getAttribute('rel') || '' }));
  }
  function ids() { return Array.from(document.querySelectorAll('[id]')).map((e) => e.id); }
  function text() { return document.body.innerText || ''; }
  window.__qa = { pageOverflow, cardOverflow, cutText, scrollRegions, contrast, tapTargets, links, ids, text, desc };
  return true;
})()
`;

/* ------------------------------------------------------------------ results */
const results = [];
function record(page, width, theme, check, items) {
  const list = Array.isArray(items) ? items : (items ? [items] : []);
  results.push({ page, width, theme, check, count: list.length, examples: list.slice(0, 4) });
  if (list.length) console.log(`  FAIL ${page} ${width}px ${theme} ${check}: ${list.length} ${JSON.stringify(list[0]).slice(0, 260)}`);
}
function expect(page, width, theme, check, ok, detail) { record(page, width, theme, check, ok ? [] : [{ detail: detail || 'failed' }]); }

class Tab {
  constructor(browser) { this.b = browser; }
  async open(width, theme) {
    const { targetId } = await this.b.send('Target.createTarget', { url: 'about:blank' });
    this.targetId = targetId;
    const { sessionId } = await this.b.send('Target.attachToTarget', { targetId, flatten: true });
    this.sid = sessionId;
    this.errors = []; this.requests = [];
    this.handler = (m) => {
      if (m.sessionId !== this.sid) return;
      if (m.method === 'Runtime.exceptionThrown') this.errors.push(m.params.exceptionDetails.exception ? m.params.exceptionDetails.exception.description : m.params.exceptionDetails.text);
      if (m.method === 'Runtime.consoleAPICalled' && ['error', 'assert'].includes(m.params.type)) this.errors.push('console.' + m.params.type + ': ' + m.params.args.map((a) => a.value || a.description).join(' '));
      if (m.method === 'Log.entryAdded' && ['error', 'warning'].includes(m.params.entry.level)) this.errors.push('log ' + m.params.entry.level + ': ' + m.params.entry.text + ' ' + (m.params.entry.url || ''));
      if (m.method === 'Network.requestWillBeSent') this.requests.push(m.params.request.url);
    };
    this.b.handlers.push(this.handler);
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
  async load(file, hash = '') {
    await new Promise(async (resolve) => {
      const done = (m) => { if (m.sessionId === this.sid && m.method === 'Page.loadEventFired') { this.b.handlers = this.b.handlers.filter((h) => h !== done); resolve(); } };
      this.b.handlers.push(done);
      await this.send('Page.navigate', { url: 'file://' + file + hash });
    });
    await this.eval(IN_PAGE);
    await sleep(200);
  }
  async shot(name) {
    const height = await this.eval('Math.min(Math.max(document.documentElement.scrollHeight, document.body.scrollHeight), 15000)');
    await this.send('Emulation.setDeviceMetricsOverride', { width: this.width, height, deviceScaleFactor: 1, mobile: false });
    await sleep(80);
    const { data } = await this.send('Page.captureScreenshot', { format: 'png' });
    fs.writeFileSync(path.join(OUT, name + '.png'), Buffer.from(data, 'base64'));
    if (SLICES) {
      const step = this.width <= 600 ? 1100 : 1300;
      for (let y = 0, k = 1; y < height; y += step, k++) {
        const clip = { x: 0, y, width: this.width, height: Math.min(step, height - y), scale: 1 };
        const piece = await this.send('Page.captureScreenshot', { format: 'png', clip });
        fs.writeFileSync(path.join(OUT, `${name}_s${String(k).padStart(2, '0')}.png`), Buffer.from(piece.data, 'base64'));
      }
    }
    await this.send('Emulation.setDeviceMetricsOverride', { width: this.width, height: HEIGHT[this.width] || 900, deviceScaleFactor: 1, mobile: false });
  }
  async close() {
    this.b.handlers = this.b.handlers.filter((h) => h !== this.handler);
    try { await this.b.send('Target.closeTarget', { targetId: this.targetId }); } catch { /* gone */ }
  }
}

/* ------------------------------------------------------------------ the checks of one page */
function checkLinks(page, w, t, file, linkList, ids) {
  const missing = [], badOutside = [], badRoute = [], noRel = [];
  for (const l of linkList) {
    const h = l.href;
    if (/^https?:/i.test(h)) {
      if (!ALLOWED_OUTSIDE.some((re) => re.test(h))) badOutside.push({ href: h });
      if (l.target === '_blank' && !/noopener/.test(l.rel)) noRel.push({ href: h });
      continue;
    }
    if (/^(mailto|javascript|data):/i.test(h)) { badOutside.push({ href: h }); continue; }
    const [target, hash] = h.split('#');
    if (!target) {
      if (hash && !ids.includes(hash) && !hash.startsWith('/')) missing.push({ href: h, why: 'no element with that id' });
      continue;
    }
    const full = path.resolve(path.dirname(file), target);
    if (!fs.existsSync(full)) { missing.push({ href: h, why: 'no such file' }); continue; }
    if (hash && ROUTES[path.basename(full)]) {
      const parts = hash.replace(/^\/?/, '').split('/');
      const ok = parts[0] === 'gene' ? parts.length >= 2 && /^[A-Za-z0-9-]+$/.test(decodeURIComponent(parts[1])) : ROUTES[path.basename(full)].includes(parts[0]);
      if (!ok) badRoute.push({ href: h });
    } else if (hash && path.basename(full) !== path.basename(file)) {
      const text = fs.readFileSync(full, 'utf-8');
      if (!new RegExp(`id=["']${hash.replace(/[^A-Za-z0-9_-]/g, '')}["']`).test(text)) missing.push({ href: h, why: 'no element with that id in the other page' });
    }
  }
  record(page, w, t, 'every link of the page resolves', missing);
  record(page, w, t, 'outside links go only to PubMed, a DOI, a trial registry or the repository', badOutside);
  record(page, w, t, 'a link that opens a new window has rel noopener', noRel);
  record(page, w, t, 'every address inside an explorer is one that it opens', badRoute);
}

async function layoutChecks(tab, name, file, tapScope) {
  const w = tab.width, t = tab.theme;
  record(name, w, t, 'no sideways scroll', await tab.eval('window.__qa.pageOverflow()'));
  record(name, w, t, 'no element leaves its card', await tab.eval('window.__qa.cardOverflow()'));
  record(name, w, t, 'no text is cut off', await tab.eval('window.__qa.cutText()'));
  record(name, w, t, 'a scrolling region can be reached with the keyboard and has a name', await tab.eval('window.__qa.scrollRegions()'));
  record(name, w, t, 'contrast', await tab.eval('window.__qa.contrast()'));
  if (w <= 600) record(name, w, t, tapScope ? 'tap targets of the banner' : 'tap targets', await tab.eval(`window.__qa.tapTargets(${JSON.stringify(tapScope || null)})`));
  const text = await tab.eval('window.__qa.text()');
  record(name, w, t, 'no em dash', text.includes(String.fromCharCode(0x2014)) ? [{ found: true }] : []);
  const outside = tab.requests.filter((u) => !/^(file|data|about|blob):/.test(u));
  record(name, w, t, 'nothing is requested from outside the page', outside.map((u) => ({ url: u })));
  record(name, w, t, 'no script error and no policy violation', tab.errors.map((e) => ({ error: String(e).slice(0, 200) })));
  checkLinks(name, w, t, file, await tab.eval('window.__qa.links()'), await tab.eval('window.__qa.ids()'));
}

/* what a reader does */
async function landingBehaviour(tab, file) {
  const w = tab.width, t = tab.theme, name = 'landing';
  const submit = async (q) => tab.eval(`(() => { const i = document.getElementById('gene'); i.value = ${JSON.stringify(q)}; document.getElementById('find').dispatchEvent(new Event('submit', { cancelable: true })); return true; })()`);
  await tab.load(file);
  await submit('transporter'); await sleep(80);
  const several = await tab.eval("document.getElementById('msg').textContent");
  expect(name, w, t, 'the finder lists several matches', /\d+ genes match:/.test(several), several);
  await tab.load(file);
  await submit('zzzzqqq'); await sleep(80);
  const none = await tab.eval("document.getElementById('msg').textContent");
  expect(name, w, t, 'the finder says when nothing matches', /No CDG gene or disorder matches/.test(none), none);
  await tab.load(file);
  await submit('');
  expect(name, w, t, 'the finder asks for a gene when the box is empty', /Type a gene symbol/.test(await tab.eval("document.getElementById('msg').textContent")));
  for (const q of ['PMM2', 'pmm2-cdg', 'NGLY1-CDDG']) {
    await tab.load(file);
    await submit(q);
    await sleep(500);
    const href = await tab.eval('location.href');
    const sym = q.split('-')[0].toUpperCase();
    expect(name, w, t, `the finder opens the gene page of the explorer of version 6 for "${q}"`, href.endsWith(`${EXPLORER_V6}#/gene/${sym}`), href);
    const shown = await tab.eval("(() => { const v = document.getElementById('view'); return v ? v.getAttribute('data-gene') : null; })()");
    expect(name, w, t, `the explorer shows the gene page of ${sym}`, shown === sym, String(shown));
  }
}

async function progressionBehaviour(tab, file) {
  const w = tab.width, t = tab.theme, name = 'progression';
  await tab.load(file);
  const before = await tab.eval("document.querySelectorAll('#blockb-charts .cf-row').length");
  expect(name, w, t, 'the charts of block B are drawn', before > 10, String(before));
  await tab.eval("document.querySelector('button[data-k=\"25\"]').click()");
  await sleep(80);
  const pressed = await tab.eval("(() => { const b = document.querySelector('button[data-k=\"25\"]'); return b && b.getAttribute('aria-pressed') === 'true'; })()");
  expect(name, w, t, 'a button of the chart re-draws it with that choice', pressed === true);
  await tab.eval("document.querySelector('button[data-u=\"gene\"]').click()");
  await sleep(80);
  expect(name, w, t, 'the second control of the chart re-draws it too', await tab.eval("document.querySelector('button[data-u=\"gene\"]').getAttribute('aria-pressed') === 'true'"));
  const now = await tab.eval("(() => { const c = document.documentElement.getAttribute('data-theme'); return c ? c === 'dark' : matchMedia('(prefers-color-scheme: dark)').matches; })()");
  await tab.eval("document.getElementById('btn-theme').click()");
  await sleep(60);
  const after = await tab.eval("document.documentElement.getAttribute('data-theme')");
  expect(name, w, t, 'the theme switch changes the theme', after === (now ? 'light' : 'dark'), `${now} -> ${after}`);
  await tab.eval("document.getElementById('btn-theme').click()");
  await tab.eval("(() => { try { localStorage.removeItem('cdg-atlas-theme'); } catch (e) {} document.documentElement.removeAttribute('data-theme'); })()");
  const jump = await tab.eval("Array.from(document.querySelectorAll('nav.jump a')).map((a) => a.getAttribute('href').slice(1))");
  const ids = await tab.eval('window.__qa.ids()');
  expect(name, w, t, 'every entry of the jump bar leads to a section', jump.length >= 9 && jump.every((j) => ids.includes(j)), JSON.stringify(jump.filter((j) => !ids.includes(j))));
}

async function archiveBehaviour(tab, file, name, verNumber) {
  const w = tab.width, t = tab.theme;
  await tab.load(file);
  const banner = await tab.eval("(() => { const b = document.getElementById('archive-banner'); if (!b) return null; const a = b.querySelector('a'); const r = b.getBoundingClientRect(); return { text: b.innerText, href: a && a.getAttribute('href'), top: r.top, visible: r.height > 20 }; })()");
  expect(name, w, t, 'the banner is the first thing on the page and says that the page is archived', !!banner && banner.visible && banner.top <= 1 && /archived/i.test(banner.text), JSON.stringify(banner));
  expect(name, w, t, 'the banner says that version 6 is the latest', !!banner && /version 6 is the latest/i.test(banner.text), JSON.stringify(banner));
  expect(name, w, t, 'the banner links to the explorer of version 6', !!banner && banner.href === EXPLORER_V6, JSON.stringify(banner));
  const title = await tab.eval('document.title');
  expect(name, w, t, 'the title says that the page is archived', /archived/i.test(title), title);
  const visibleText = await tab.eval('window.__qa.text()');
  const latestRe = new RegExp(`\\blatest (version|release) \\(v(ersion )?${verNumber}\\)`, 'i');
  expect(name, w, t, `no visible text still calls version ${verNumber} the latest`, !latestRe.test(visibleText), (visibleText.match(/.{0,40}\blatest\b.{0,40}/gi) || []).slice(0, 4).join(' | '));
}

async function explorerViewsCheck(tab, file, name, hashes, checkAllLayouts) {
  const w = tab.width, t = tab.theme;
  await tab.load(file);
  const strip = await tab.eval("Array.from(document.querySelectorAll('.site-links a')).map((a) => a.getAttribute('href'))");
  expect(name, w, t, 'the strip links to the landing page and the progression page', strip.includes('index.html') && strip.includes('CDG_progression.html'), JSON.stringify(strip));
  for (const hash of hashes) {
    await tab.eval(`location.hash = ${JSON.stringify(hash)}`);
    await sleep(120);
    if (checkAllLayouts) {
      record(name, w, t, `no sideways scroll on ${hash}`, await tab.eval('window.__qa.pageOverflow()'));
      record(name, w, t, `no element leaves its card on ${hash}`, await tab.eval('window.__qa.cardOverflow()'));
      record(name, w, t, `no text is cut off on ${hash}`, await tab.eval('window.__qa.cutText()'));
      record(name, w, t, `scroll regions accessible on ${hash}`, await tab.eval('window.__qa.scrollRegions()'));
      record(name, w, t, `contrast on ${hash}`, await tab.eval('window.__qa.contrast()'));
      if (w <= 600) record(name, w, t, `tap targets on ${hash}`, await tab.eval('window.__qa.tapTargets(null)'));
    }
    await tab.eval("document.querySelectorAll('details').forEach((d) => { d.open = true; })");
    const techLabels = await tab.eval("Array.from(document.querySelectorAll('details.tech dt')).map((e) => e.textContent).join('\\n')");
    await tab.eval("document.querySelectorAll('details.tech').forEach((d) => { d.style.display = 'none'; })");
    await sleep(40);
    let text = ((await tab.eval("document.body.innerText")) + '\n' + techLabels).split('\n').filter((line) => !DOWNLOAD_LINE.test(line)).join('\n');
    SHOWN_AS_GIVEN.forEach((phrase) => { text = text.split(phrase).join(' '); });
    const seen = [...COLUMN_NAMES, ...SCORE_CODES].filter((word) => text.includes(word)).map((word) => ({ word })).concat(CODE_WORDS.filter((re) => re.test(text)).map((re) => ({ word: String(re) })));
    record(name, w, t, `plain words on ${hash}`, seen);
    record(name, w, t, `no em dash on ${hash}`, text.includes(String.fromCharCode(0x2014)) ? [{ found: true }] : []);
  }
}

async function v6DeckCheck(browser, file) {
  const name = 'v6_deck';
  if (!fs.existsSync(file)) { record(name, 1920, 'light', 'the slide deck exists', [{ file }]); return; }
  console.log('checking v6_deck across all slides at 1920x1080 and interactive controls at 1440px');
  const tab = new Tab(browser);
  await tab.open(1920, 'light');
  await tab.send('Emulation.setDeviceMetricsOverride', { width: 1920, height: 1080, deviceScaleFactor: 1, mobile: false });
  await tab.load(file, '?qa');
  const n = await tab.eval('window.__n');
  expect(name, 1920, 'light', 'deck has slides and exposes QA harness', typeof n === 'number' && n >= 20, String(n));
  const overflowIssues = [], contrastIssues = [], svgIssues = [], jargonIssues = [], emDashSlides = [];
  for (let i = 0; i < n; i++) {
    await tab.eval(`window.__show(${i}, false)`);
    const rep = await tab.eval(`(() => {
      const f = document.querySelector('.frame.on');
      const sec = f.querySelector('section');
      const sr = sec.getBoundingClientRect();
      const foot = sec.querySelector('.refs') || sec.querySelector('.src') || sec.querySelector('.pg');
      const footTop = foot ? foot.getBoundingClientRect().top : sr.bottom;
      const ov = [], sv = [];
      if (sec.scrollHeight > sec.clientHeight + 2) ov.push({ slide: ${i + 1}, id: f.getAttribute('data-id'), scrollH: sec.scrollHeight, clientH: sec.clientHeight });
      if (sec.scrollWidth > sec.clientWidth + 2) ov.push({ slide: ${i + 1}, id: f.getAttribute('data-id'), scrollW: sec.scrollWidth, clientW: sec.clientWidth });
      for (const ch of sec.children) {
        if (ch.matches('.src, .refs, .pg')) continue;
        const r = ch.getBoundingClientRect();
        if (r.bottom > footTop - 4) ov.push({ slide: ${i + 1}, id: f.getAttribute('data-id'), overlap: Math.round(r.bottom - footTop) });
        if (r.right > sr.right + 1 || r.left < sr.left - 1) ov.push({ slide: ${i + 1}, id: f.getAttribute('data-id'), hEscape: [Math.round(r.left), Math.round(r.right)] });
      }
      sec.querySelectorAll('svg').forEach((svg) => {
        const svr = svg.getBoundingClientRect();
        if (svr.right > sr.right + 1 || svr.bottom > footTop - 2) sv.push({ slide: ${i + 1}, id: f.getAttribute('data-id'), bounds: true });
        svg.querySelectorAll('text').forEach((t) => {
          const tr = t.getBoundingClientRect();
          if (tr.right > svr.right + 4 || tr.left < svr.left - 4) sv.push({ slide: ${i + 1}, id: f.getAttribute('data-id'), text: t.textContent.trim().slice(0, 30) });
        });
      });
      return { id: f.getAttribute('data-id'), ov, sv, text: sec.innerText || '' };
    })()`);
    overflowIssues.push(...rep.ov);
    svgIssues.push(...rep.sv);
    const con = await tab.eval('window.__qa.contrast()');
    if (con.length) contrastIssues.push({ slide: i + 1, id: rep.id, first: con[0] });
    if (rep.text.includes(String.fromCharCode(0x2014))) emDashSlides.push({ slide: i + 1, id: rep.id });
    const seenJ = [...COLUMN_NAMES, ...SCORE_CODES].filter((w) => rep.text.includes(w)).concat(CODE_WORDS.filter((re) => re.test(rep.text)).map((re) => String(re)));
    if (seenJ.length) jargonIssues.push({ slide: i + 1, id: rep.id, words: seenJ });
  }
  record(name, 1920, 'light', 'no slide overflow or footer collision across all slides', overflowIssues);
  record(name, 1920, 'light', 'no SVG text clipping across all slides', svgIssues);
  record(name, 1920, 'light', 'contrast across all slides', contrastIssues);
  record(name, 1920, 'light', 'plain words across all slides', jargonIssues);
  record(name, 1920, 'light', 'no em dash across all slides', emDashSlides);
  const outside = tab.requests.filter((u) => !/^(file|data|about|blob):/.test(u));
  record(name, 1920, 'light', 'nothing is requested from outside the deck', outside.map((u) => ({ url: u })));
  record(name, 1920, 'light', 'no script error and no policy violation in deck', tab.errors.map((e) => ({ error: String(e).slice(0, 200) })));
  checkLinks(name, 1920, 'light', file, await tab.eval('window.__qa.links()'), await tab.eval('window.__qa.ids()'));
  await tab.close();

  // Interactive toolbar & overview grid check at 1440x900
  const ui = new Tab(browser);
  await ui.open(1440, 'light');
  await ui.load(file);
  const c1 = await ui.eval("document.getElementById('count').textContent");
  expect(name, 1440, 'light', 'starts at slide 1', c1.startsWith('1 / '), c1);
  await ui.eval("document.getElementById('next').click()");
  const c2 = await ui.eval("document.getElementById('count').textContent");
  expect(name, 1440, 'light', 'next button advances to slide 2', c2.startsWith('2 / '), c2);
  await ui.eval("const s = document.getElementById('sections'); s.value = '3'; s.dispatchEvent(new Event('change'));");
  const cJump = await ui.eval("document.getElementById('count').textContent");
  expect(name, 1440, 'light', 'section selector jumps forward', !cJump.startsWith('2 / '), cJump);
  await ui.eval("document.getElementById('gridbtn').click()");
  const inGrid = await ui.eval("document.body.classList.contains('grid')");
  expect(name, 1440, 'light', 'overview button opens thumbnail grid', inGrid === true);
  await ui.close();
}

/* faults that the checks must see */
async function selfTest(browser) {
  const file = path.join(SITE, 'index.html');
  const faults = {
    'a wide element': "(() => { const d = document.createElement('div'); d.textContent = 'wide'; d.style.cssText = 'width:2000px;height:20px'; document.querySelector('.status').appendChild(d); })()",
    'sideways scroll': "(() => { document.body.style.minWidth = '3000px'; })()",
    'cut text': "(() => { const p = document.querySelector('.lede'); p.style.cssText = 'height:20px;overflow:hidden'; p.textContent = 'a very long sentence '.repeat(60); })()",
    'low contrast': "(() => { const p = document.querySelector('.lede'); p.style.color = '#cccccc'; })()",
    'a small tap target': "(() => { const a = document.querySelector('.chip'); a.style.cssText = 'display:block;min-height:0;height:20px;width:20px;padding:0;overflow:hidden'; })()",
  };
  const checks = { 'a wide element': 'cardOverflow', 'sideways scroll': 'pageOverflow', 'cut text': 'cutText', 'low contrast': 'contrast', 'a small tap target': 'tapTargets' };
  let failed = 0;
  for (const [fault, code] of Object.entries(faults)) {
    const tab = new Tab(browser); await tab.open(390, 'light'); await tab.load(file); await tab.eval(code);
    const seen = await tab.eval(`window.__qa.${checks[fault]}()`);
    const ok = seen.length > 0;
    console.log(`  self-test ${fault}: ${ok ? 'seen' : 'NOT SEEN'}`);
    if (!ok) failed++;
    await tab.close();
  }
  return failed;
}

/* ------------------------------------------------------------------ main */
const chrome = findChrome();
if (!chrome) { console.log('No Chrome found: the check of the site pages is skipped.'); process.exit(0); }
const started = Date.now();
const browser = new Browser();
await browser.start(chrome);
let exit = 0;
try {
  if (flag('--self-test')) {
    const failed = await selfTest(browser);
    console.log(failed ? `self-test FAILED: ${failed} fault(s) not seen` : 'self-test passed: every fault was seen');
    exit = failed ? 1 : 0;
  } else {
    for (const page of PAGES) {
      const file = path.join(SITE, page.file);
      if (!fs.existsSync(file)) { record(page.name, 0, '-', 'the page exists', [{ file }]); continue; }
      for (const theme of THEMES) {
        for (const width of WIDTHS) {
          console.log(`checking ${page.name} at ${width}px in the ${theme} theme`);
          const tab = new Tab(browser);
          await tab.open(width, theme);
          await tab.load(file);
          await layoutChecks(tab, page.name, file, page.tapScope);
          await tab.shot(`${page.name}_${width}_${theme}`);
          await tab.close();
          const again = new Tab(browser);
          await again.open(width, theme);
          if (page.name === 'landing') await landingBehaviour(again, file);
          if (page.name === 'progression') await progressionBehaviour(again, file);
          if (page.name === 'v4_archive') await archiveBehaviour(again, file, 'v4_archive', 4);
          if (page.name === 'v5_archive') {
            await archiveBehaviour(again, file, 'v5_archive', 5);
            await explorerViewsCheck(again, file, 'v5_archive', ['#/start', '#/genes', '#/avoid', '#/tests', '#/safety', '#/methods', '#/gene/MPI', '#/gene/PMM2', '#/gene/A4GALT', '#/gene/CAD', '#/gene/TMEM165', '#/gene/SLC26A2', '#/gene/GALE'], false);
          }
          if (page.name === 'v6_explorer') {
            await explorerViewsCheck(again, file, 'v6_explorer', ['#/overview', '#/results', '#/genes', '#/avoid', '#/bench', '#/safety', '#/methods', '#/gene/MPI', '#/gene/PMM2', '#/gene/PGM1', '#/gene/CAD', '#/gene/SLC35A2', '#/gene/SLC35C1', '#/gene/DHDDS', '#/gene/NGLY1', '#/gene/GALE'], true);
          }
          await again.close();
        }
      }
    }
    if (CHECK_V6_DECK) await v6DeckCheck(browser, path.join(SITE, DECK_V6));
    const failed = results.filter((r) => r.count > 0).length;
    fs.writeFileSync(path.join(OUT, 'qa_report.json'), JSON.stringify({ chrome, site: SITE, widths: WIDTHS, themes: THEMES, checks: results.length, failed, seconds: Math.round((Date.now() - started) / 1000), results }, null, 1));
    console.log(`\n${results.length} checks, ${failed} failed; screenshots and report in ${OUT}`);
    exit = failed ? 1 : 0;
  }
} finally {
  await browser.stop();
}
process.exit(exit);
