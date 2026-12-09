#!/usr/bin/env node
/* Layout and behaviour check of the published pages, in the installed Chrome, with nothing to install.

usage (repository root):
  node site/qa/check_pages.mjs [--site DIR] [--chrome PATH] [--only NAME]

It opens each served page at 1440 px and at 390 px, in the light theme and the dark one, and checks the things a reader notices and a unit test cannot see:
  - the page reports no error while it loads, and the gene browser actually renders a gene;
  - nothing scrolls sideways, nothing escapes the card it is in, and no text is cut off;
  - every piece of text clears the usual contrast bar against what is behind it, in both themes;
  - every tap target is at least 44 px on a narrow screen;
  - every link inside the site goes to a file that is served.
The slides are a fixed canvas rather than a page that reflows, so they are checked slide by slide at their own size, and their controls are checked at the
sizes a reader opens them at.
A browser result depends on the machine, so this is run by hand rather than in continuous integration, as it was for the earlier site.
*/
import { spawn } from 'node:child_process';
import fs from 'node:fs';
import path from 'node:path';
import http from 'node:http';

const HERE = path.dirname(new URL(import.meta.url).pathname);
const REPO = path.resolve(HERE, '..', '..');
const args = process.argv.slice(2);
const value = (flag, fallback) => { const i = args.indexOf(flag); return i >= 0 ? args[i + 1] : fallback; };
const SITE = path.resolve(value('--site', path.join(REPO, 'standalone_reports')));
const ONLY = value('--only', '');
const CHROME = value('--chrome', '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome');
const PAGES = ['index.html', 'explorer.html', 'benchmark.html'].filter((p) => !ONLY || p.includes(ONLY));
const DECK = !ONLY || 'deck.html'.includes(ONLY);
const WIDTHS = [1440, 390];
const THEMES = ['light', 'dark'];

const results = [];
const check = (name, ok, detail = '') => {
  results.push({ name, ok });
  if (!ok) console.log(`  FAILED  ${name}${detail ? ': ' + detail : ''}`);
};
const found = (name, list) => check(name, list.length === 0, JSON.stringify(list).slice(0, 700));

function serve() {
  const types = { '.html': 'text/html', '.csv': 'text/csv', '.json': 'application/json', '.txt': 'text/plain' };
  const server = http.createServer((req, res) => {
    const name = decodeURIComponent(req.url.split('?')[0]);
    const file = path.join(SITE, name === '/' ? 'index.html' : name);
    if (!file.startsWith(SITE) || !fs.existsSync(file) || fs.statSync(file).isDirectory()) { res.writeHead(404); res.end(); return; }
    res.writeHead(200, { 'content-type': types[path.extname(file)] || 'application/octet-stream' });
    fs.createReadStream(file).pipe(res);
  });
  return new Promise((resolve) => server.listen(0, '127.0.0.1', () => resolve(server)));
}

function chrome(port) {
  const proc = spawn(CHROME, [
    '--headless=new', `--remote-debugging-port=${port}`, '--no-first-run', '--no-default-browser-check',
    '--disable-gpu', '--hide-scrollbars', '--user-data-dir=' + fs.mkdtempSync('/tmp/cdgqa-'),
    'about:blank',
  ], { stdio: ['ignore', 'ignore', 'pipe'] });
  return new Promise((resolve, reject) => {
    let buffer = '';
    const timer = setTimeout(() => reject(new Error('Chrome did not start; pass --chrome PATH')), 20000);
    proc.stderr.on('data', (d) => {
      buffer += d.toString();
      const match = buffer.match(/DevTools listening on (ws:\/\/\S+)/);
      if (match) { clearTimeout(timer); resolve({ proc, url: match[1] }); }
    });
  });
}

async function connect(url) {
  const socket = new globalThis.WebSocket(url);
  await new Promise((resolve, reject) => { socket.onopen = resolve; socket.onerror = reject; });
  let id = 0;
  const waiting = new Map();
  const events = [];
  socket.onmessage = (event) => {
    const message = JSON.parse(event.data);
    if (message.id && waiting.has(message.id)) { waiting.get(message.id)(message); waiting.delete(message.id); }
    else if (message.method) { events.push(message); }
  };
  const send = (method, params = {}, sessionId) => new Promise((resolve) => {
    const n = ++id;
    waiting.set(n, resolve);
    socket.send(JSON.stringify({ id: n, method, params, sessionId }));
  });
  return { send, events, close: () => socket.close() };
}

/* ------------------------------------------------------------------ the checks that run inside the page */
const IN_PAGE = String.raw`
(() => {
  const desc = (el) => { if (!el || !el.tagName) return '?'; let s = el.tagName.toLowerCase(); if (el.id) s += '#' + el.id;
    const c = (el.getAttribute('class') || '').split(/\s+/).filter(Boolean).slice(0, 2); if (c.length) s += '.' + c.join('.'); return s; };
  const textOf = (el) => (el.textContent || '').replace(/\s+/g, ' ').trim().slice(0, 60);
  const visible = (el) => { const r = el.getBoundingClientRect(); if (r.width === 0 && r.height === 0) return false;
    const cs = getComputedStyle(el); return cs.display !== 'none' && cs.visibility !== 'hidden'; };
  const srOnly = (el) => { if (el.closest('.sr-only, .skip')) return true;
    for (let a = el; a; a = a.parentElement) { const r = a.getBoundingClientRect(); if (r.width <= 1.5 && r.height <= 1.5 && a !== document.body) return true; } return false; };
  const scrolls = (el) => ['auto', 'scroll'].includes(getComputedStyle(el).overflowX);
  const CONTAINERS = '.card, .kpi, .banner, .strip, .side, .lead, .step, .lim-row, .dcard, .panel, .plot-row, header, footer, nav';

  function pageOverflow() {
    const de = document.documentElement;
    const over = Math.max(de.scrollWidth - de.clientWidth, document.body.scrollWidth - de.clientWidth);
    return over > 1 ? [{ over, scrollWidth: de.scrollWidth, clientWidth: de.clientWidth }] : [];
  }
  function cardOverflow(root) {
    const bad = [];
    (root || document).querySelectorAll(CONTAINERS).forEach((c) => {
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
    return bad.slice(0, 8);
  }
  function cutText(root) {
    const bad = [];
    (root || document.body).querySelectorAll('*').forEach((el) => {
      if (['INPUT', 'TEXTAREA', 'SELECT', 'SCRIPT', 'STYLE', 'OPTION'].includes(el.tagName) || !visible(el) || srOnly(el) || scrolls(el)) return;
      const cs = getComputedStyle(el);
      const clips = cs.overflowX !== 'visible' || cs.overflowY !== 'visible';
      if (clips && (el.scrollWidth > el.clientWidth + 1 || el.scrollHeight > el.clientHeight + 1) && (el.textContent || '').trim()) {
        bad.push({ element: desc(el), text: textOf(el), scroll: [el.scrollWidth, el.clientWidth, el.scrollHeight, el.clientHeight] });
      }
      if (cs.textOverflow === 'ellipsis') bad.push({ element: desc(el), text: textOf(el), why: 'ellipsis' });
    });
    return bad.slice(0, 8);
  }
  const parse = (c) => { const m = /rgba?\(([^)]+)\)/.exec(c); if (!m) return null;
    const p = m[1].split(/[ ,/]+/).filter(Boolean).map(Number); return { r: p[0], g: p[1], b: p[2], a: p.length > 3 ? p[3] : 1 }; };
  const lin = (v) => { v /= 255; return v <= 0.03928 ? v / 12.92 : Math.pow((v + 0.055) / 1.055, 2.4); };
  const lum = (c) => 0.2126 * lin(c.r) + 0.7152 * lin(c.g) + 0.0722 * lin(c.b);
  const blend = (fg, bg, a) => ({ r: fg.r * a + bg.r * (1 - a), g: fg.g * a + bg.g * (1 - a), b: fg.b * a + bg.b * (1 - a), a: 1 });
  function backdrop(el) {
    const stack = [];
    for (let e = el; e; e = e.parentElement) {
      const cs = getComputedStyle(e);
      if (cs.backgroundImage !== 'none' && e !== document.documentElement) return null;
      const bg = parse(cs.backgroundColor);
      if (bg && bg.a > 0) { stack.push(bg); if (bg.a === 1) break; }
    }
    let base = { r: 255, g: 255, b: 255, a: 1 };
    if (!stack.length || stack[stack.length - 1].a < 1) { const b = parse(getComputedStyle(document.body).backgroundColor); if (b) base = b; }
    for (let i = stack.length - 1; i >= 0; i--) base = stack[i].a === 1 ? stack[i] : blend(stack[i], base, stack[i].a);
    return base;
  }
  const opacityOf = (el) => { let o = 1; for (let e = el; e; e = e.parentElement) o *= Number(getComputedStyle(e).opacity); return o; };
  function contrast(root) {
    const bad = [], seen = new Set();
    (root || document.body).querySelectorAll('*').forEach((el) => {
      if (!visible(el) || srOnly(el) || ['SCRIPT', 'STYLE', 'OPTION'].includes(el.tagName)) return;
      if (!Array.from(el.childNodes).some((n) => n.nodeType === 3 && n.textContent.trim())) return;
      const cs = getComputedStyle(el), fg = parse(cs.color), bg = backdrop(el);
      if (!fg || !bg) return;
      const text = blend({ r: fg.r, g: fg.g, b: fg.b }, bg, fg.a * opacityOf(el));
      const ratio = (Math.max(lum(text), lum(bg)) + 0.05) / (Math.min(lum(text), lum(bg)) + 0.05);
      const size = parseFloat(cs.fontSize), bold = Number(cs.fontWeight) >= 700;
      const need = (size >= 24 || (size >= 18.66 && bold)) ? 3 : 4.5;
      if (ratio >= need) return;
      const key = desc(el) + cs.color + cs.backgroundColor;
      if (seen.has(key)) return;
      seen.add(key);
      bad.push({ element: desc(el), text: textOf(el), ratio: Math.round(ratio * 100) / 100, need });
    });
    return bad.slice(0, 8);
  }
  function tapTargets() {
    const bad = [];
    document.querySelectorAll('a[href], button, input:not([type=hidden]), select, summary, [role=button]').forEach((el) => {
      if (!visible(el) || srOnly(el)) return;
      if (el.tagName === 'A' && getComputedStyle(el).display === 'inline') return;
      const r = el.getBoundingClientRect();
      if (r.height < 43.5 || r.width < 43.5) bad.push({ element: desc(el), text: textOf(el), size: [Math.round(r.width), Math.round(r.height)] });
    });
    return bad.slice(0, 8);
  }
  function links() {
    return Array.from(document.querySelectorAll('a[href]')).map((a) => a.getAttribute('href'))
      .filter((h) => h && !/^(https?:|mailto:|#)/.test(h));
  }
  // A row of cards that stops short of the right edge of its grid leaves empty space beside it, such as four cards and then two, or three and then a lone narrow one.
  // A card that is the whole row ends at the edge, so it is not found. Only the grids of cards are looked at: the numbers, and the pairs and triples of cards.
  function partEmptyRows() {
    const bad = [];
    document.querySelectorAll('.kpis, .cols2, .cols3').forEach((grid) => {
      if (!visible(grid)) return;
      const box = grid.getBoundingClientRect(), style = getComputedStyle(grid);
      const edge = box.right - parseFloat(style.paddingRight || '0') - parseFloat(style.borderRightWidth || '0');
      const ends = new Map();
      Array.from(grid.children).forEach((child) => {
        if (!visible(child)) return;
        const r = child.getBoundingClientRect();
        const row = Math.round(r.top);
        ends.set(row, Math.max(ends.get(row) || 0, r.right));
      });
      Array.from(ends.values()).forEach((end, index, all) => {
        if (end < edge - 2) bad.push({ grid: desc(grid), row: index + 1, of: all.length, emptyBeside: Math.round(edge - end) });
      });
    });
    return bad;
  }
  window.__qa = { pageOverflow, cardOverflow, cutText, contrast, tapTargets, links, partEmptyRows, text: () => document.body.innerText || '' };
  return true;
})()
`;

async function main() {
  const server = await serve();
  const base = `http://127.0.0.1:${server.address().port}/`;
  const { proc, url } = await chrome(9400 + (process.pid % 400));
  const cdp = await connect(url);
  const { result: { targetId } } = await cdp.send('Target.createTarget', { url: 'about:blank' });
  const { result: { sessionId } } = await cdp.send('Target.attachToTarget', { targetId, flatten: true });
  await cdp.send('Runtime.enable', {}, sessionId);
  await cdp.send('Log.enable', {}, sessionId);

  const served = new Set(fs.readdirSync(SITE, { recursive: true }).map((p) => String(p).replace(/\\/g, '/')));
  const evaluate = async (expression) => {
    const { result: { result } } = await cdp.send('Runtime.evaluate', { expression, returnByValue: true, awaitPromise: true }, sessionId);
    return result && result.value;
  };
  const open = async (page, width, height, theme, hash = '') => {
    await cdp.send('Emulation.setDeviceMetricsOverride', { width, height, deviceScaleFactor: 1, mobile: width < 600 }, sessionId);
    await cdp.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: theme }] }, sessionId);
    // A page is opened from nothing, so that what one check left in it (a search typed, a gene chosen) cannot be what the next check finds: a change of the address alone does not reload a page.
    await cdp.send('Page.navigate', { url: 'about:blank' }, sessionId);
    const before = cdp.events.length;
    await cdp.send('Page.navigate', { url: base + page + hash }, sessionId);
    await new Promise((r) => setTimeout(r, 900));
    await evaluate(IN_PAGE);
    // A browser asks for a site icon on its own, and these pages deliberately have none, so that one request is not a fault of the page.
    return cdp.events.slice(before)
      .filter((e) => e.method === 'Log.entryAdded' && e.params.entry.level === 'error')
      .filter((e) => !/favicon/.test(e.params.entry.url || e.params.entry.text || ''))
      .map((e) => e.params.entry.text);
  };

  for (const page of PAGES) {
    for (const width of WIDTHS) {
      for (const theme of THEMES) {
        const at = `${page} ${width} ${theme}`;
        console.log(`checking ${at}`);
        const errors = await open(page, width, 900, theme, page === 'explorer.html' ? '#/gene/PMM2' : '');
        check(`${at}: loads without an error`, errors.length === 0, errors.join('; '));
        found(`${at}: nothing scrolls sideways`, await evaluate('window.__qa.pageOverflow()'));
        found(`${at}: nothing escapes the card it is in`, await evaluate('window.__qa.cardOverflow()'));
        found(`${at}: no text is cut off`, await evaluate('window.__qa.cutText()'));
        found(`${at}: no row of cards is left part empty`, await evaluate('window.__qa.partEmptyRows()'));
        found(`${at}: every text clears the contrast bar`, await evaluate('window.__qa.contrast()'));
        if (width < 600) found(`${at}: every tap target is big enough`, await evaluate('window.__qa.tapTargets()'));
        const text = await evaluate('window.__qa.text()');
        check(`${at}: has text`, text.length > 400, `${text.length} characters`);
        check(`${at}: states the terms of use`, /non-commercial research use only/i.test(text));
        for (const link of new Set(await evaluate('window.__qa.links()'))) {
          check(`${page}: ${link} is served`, served.has(link.replace(/^\//, '').split('#')[0]));
        }
        if (page === 'explorer.html') {
          const gene = await evaluate("(document.getElementById('g-main')||{}).textContent || ''");
          check(`${at}: the gene page renders`, gene.length > 300, `${gene.length} characters`);
          check(`${at}: the gene asked for is the gene shown`, /PMM2/.test(gene));
          // The page is opened on a gene, but a reader opens the first section, the overview, before any gene, so every section is scanned as a page is: a section that is only opened is not a section that was looked at.
          // A section is known to have opened by something only it holds, so that an error or an empty state that happens to use the word is not taken for it: the six numbers of the overview, the list of genes, and the words of the others.
          const SECTIONS = [['#/overview', { count: '#view .kpis .kpi', least: 6 }], ['#/genes', { count: '#g-list .sym', least: 100 }], ['#/avoid', { text: 'avoid' }], ['#/rules', { text: 'rule' }], ['#/methods', { text: 'method' }]];
          for (const [tab, wants] of SECTIONS) {
            await evaluate(`location.hash = ${JSON.stringify(tab)}`);
            await new Promise((r) => setTimeout(r, 300));
            const shown = await evaluate("(document.getElementById('view')||{}).textContent || ''");
            const held = wants.count ? await evaluate(`document.querySelectorAll(${JSON.stringify(wants.count)}).length`) : 0;
            check(`${at}: ${tab} opens its section`, wants.count ? held >= wants.least : new RegExp(wants.text, 'i').test(shown), wants.count ? `${held} of ${wants.least} (${wants.count})` : shown.slice(0, 80));
            await evaluate(IN_PAGE);
            const section = `${at}, section ${tab.slice(2)}`;
            found(`${section}: nothing escapes a card`, await evaluate('window.__qa.cardOverflow()'));
            found(`${section}: no text is cut off`, await evaluate('window.__qa.cutText()'));
            found(`${section}: no row of cards is left part empty`, await evaluate('window.__qa.partEmptyRows()'));
            found(`${section}: every text clears the contrast bar`, await evaluate('window.__qa.contrast()'));
            if (width < 600) found(`${section}: every tap target is big enough`, await evaluate('window.__qa.tapTargets()'));
          }
          // A lead whose figure may be partly what its method was given says so in its row and in its opened body. The gene is found from the data the page carries, so that this stays true of whichever gene it is.
          const marked = await evaluate(`(() => {
            const data = JSON.parse(document.getElementById('data').textContent);
            for (const symbol of Object.keys(data.genes).sort()) {
              const shown = data.genes[symbol].t.drug;
              if ((shown.main || []).slice(0, 5).some((x) => data.kinds.drug[data.kind_names[x.c]].leak.length)) return symbol;
            }
            return '';
          })()`);
          check(`${at}: the data has a gene whose first leads carry the overlap caution`, marked !== '');
          if (marked) {
            await evaluate(`location.hash = ${JSON.stringify('#/gene/' + marked)}`);
            await new Promise((r) => setTimeout(r, 450));
            await evaluate(IN_PAGE);
            const flags = await evaluate("Array.from(document.querySelectorAll('#g-main details.lead .perf .tag-flag')).map((e) => e.textContent)");
            check(`${at}: a lead of ${marked} carries the caution tag, in these words`, flags.length > 0 && flags.every((f) => f === 'possible overlap'), JSON.stringify(flags));
            await evaluate("(() => { const d = Array.from(document.querySelectorAll('#g-main details.lead')).find((x) => x.querySelector('.tag-flag')); if (d) d.open = true; })()");
            const opened = await evaluate("(() => { const d = Array.from(document.querySelectorAll('#g-main details.lead')).find((x) => x.open && x.querySelector('.tag-flag')); return d ? d.textContent : ''; })()");
            check(`${at}: the opened lead of ${marked} says what the overlap is`, /Possible overlap, counted on/.test(opened) && /was given|may have been given|upper limit/.test(opened), opened.slice(0, 160));
            found(`${at}: nothing escapes the opened lead`, await evaluate('window.__qa.cardOverflow()'));
            found(`${at}: no text of the opened lead is cut off`, await evaluate('window.__qa.cutText()'));
            found(`${at}: every text of the opened lead clears the contrast bar`, await evaluate('window.__qa.contrast()'));
          }
          await evaluate("location.hash = '#/gene/PMM2'");
          await new Promise((r) => setTimeout(r, 300));
          // An address names a gene, and that gene is the one shown: in whatever case the symbol is written, however the list was searched, and however badly the address is escaped.
          const shownGene = async (hash) => {
            await evaluate(`location.hash = ${JSON.stringify(hash)}`);
            await new Promise((r) => setTimeout(r, 350));
            return evaluate("((document.querySelector('#g-main h2') || {}).textContent || '').split(' ')[0]");
          };
          // Each example under the search bar opens its own gene, and SLC35A2 is one of them.
          await evaluate("location.hash = '#/overview'");
          await new Promise((r) => setTimeout(r, 300));
          const chips = await evaluate("Array.from(document.querySelectorAll('#view .card:has(#o-q) a.chip')).map((a) => [a.textContent, a.getAttribute('href')])");
          check(`${at}: SLC35A2 is an example under the search bar of the overview`, chips.some(([name]) => name === 'SLC35A2'), JSON.stringify(chips));
          check(`${at}: every example of the overview links to its own gene`, chips.length > 0 && chips.every(([name, href]) => href === `#/gene/${name}`), JSON.stringify(chips));
          check(`${at}: the example SLC35A2 opens the gene SLC35A2`, (await shownGene('#/gene/SLC35A2')) === 'SLC35A2');
          await evaluate("location.hash = '#/genes'");
          await new Promise((r) => setTimeout(r, 250));
          const mixed = await evaluate("Array.from(document.querySelectorAll('#g-list .sym')).map((e) => e.textContent).filter((s) => s !== s.toUpperCase())");
          for (const symbol of mixed || []) {
            check(`${at}: ${symbol} opens from its own address`, (await shownGene('#/gene/' + encodeURIComponent(symbol))) === symbol);
            check(`${at}: ${symbol} opens from an address in capitals`, (await shownGene('#/gene/' + encodeURIComponent(symbol.toUpperCase()))) === symbol);
            check(`${at}: ${symbol} opens from an address in lower case`, (await shownGene('#/gene/' + encodeURIComponent(symbol.toLowerCase()))) === symbol);
          }
          await evaluate("(() => { const box = document.getElementById('g-q'); if (box) { box.value = 'zzzz no such lead'; box.dispatchEvent(new Event('input')); } })()");
          check(`${at}: a link to a gene shows that gene, whatever was typed in the search`, (await shownGene('#/gene/MPI')) === 'MPI');
          for (const bad of ['%E0%A4%A', 'NOSUCHGENE']) {
            await open(page, width, 900, theme, `#/gene/${bad}`);
            const shown = await evaluate("(document.getElementById('view') || {}).textContent || ''");
            check(`${at}: an address that names no gene says so (${bad})`, /No gene matches that/.test(shown), shown.slice(0, 80));
          }
        }
        if (page === 'index.html') {
          const chips = await evaluate("Array.from(document.querySelectorAll('.findgene a.chip')).map((a) => [a.textContent, a.getAttribute('href')])");
          check(`${at}: SLC35A2 is an example under the search bar`, chips.some(([name]) => name === 'SLC35A2'), JSON.stringify(chips));
          check(`${at}: every example under the search bar links to its own gene`, chips.length > 0 && chips.every(([name, href]) => href === `explorer.html#/gene/${name}`), JSON.stringify(chips));
          for (const typed of ['c18orf32', 'C18orf32', ' mpi ']) {
            const looked = await evaluate(`(() => { const box = document.getElementById('gene'); box.value = ${JSON.stringify(typed)}; box.dispatchEvent(new Event('input')); return { msg: document.getElementById('msg').textContent, href: document.getElementById('go').getAttribute('href') }; })()`);
            const symbol = typed.trim().toLowerCase() === 'mpi' ? 'MPI' : 'C18orf32';
            check(`${at}: "${typed}" is found, and named as the data names it`, looked && looked.msg === '' && looked.href === `explorer.html#/gene/${symbol}`, JSON.stringify(looked));
          }
        }
      }
    }
  }

  if (DECK) {
    console.log('checking deck.html slide by slide at its own size');
    await open('deck.html', 1920, 1080, 'light', '?qa');
    const slides = await evaluate('window.__n || 0');
    check('deck.html: the slides are there', slides > 0, String(slides));
    for (let i = 0; i < slides; i++) {
      await evaluate(`window.__show(${i})`);
      await new Promise((r) => setTimeout(r, 90));
      const at = `deck.html slide ${i + 1}`;
      found(`${at}: nothing escapes the slide`, await evaluate("window.__qa.cardOverflow(document.querySelector('.frame.on'))"));
      found(`${at}: no text is cut off`, await evaluate("window.__qa.cutText(document.querySelector('.frame.on'))"));
      found(`${at}: every text clears the contrast bar`, await evaluate("window.__qa.contrast(document.querySelector('.frame.on'))"));
    }
    for (const width of WIDTHS) {
      const at = `deck.html ${width}`;
      console.log(`checking ${at}`);
      const errors = await open('deck.html', width, 900, 'light');
      check(`${at}: loads without an error`, errors.length === 0, errors.join('; '));
      found(`${at}: nothing scrolls sideways`, await evaluate('window.__qa.pageOverflow()'));
      if (width < 600) found(`${at}: every control is big enough to tap`, await evaluate('window.__qa.tapTargets()'));
      await evaluate("document.getElementById('next').click()");
      await new Promise((r) => setTimeout(r, 150));
      check(`${at}: the next control moves on`, (await evaluate("document.getElementById('count').textContent")).startsWith('2 / '));
      await evaluate("document.getElementById('gridbtn').click()");
      await new Promise((r) => setTimeout(r, 150));
      check(`${at}: the overview control opens the grid`, await evaluate("document.body.classList.contains('grid')"));
      for (const link of new Set(await evaluate('window.__qa.links()'))) {
        check(`deck.html: ${link} is served`, served.has(link.replace(/^\//, '').split('#')[0]));
      }
    }
  }

  cdp.close(); proc.kill(); server.close();
  const failed = results.filter((r) => !r.ok).length;
  console.log(`\n${results.length} checks, ${failed} failed`);
  process.exit(failed ? 1 : 0);
}

main().catch((e) => { console.error(e.message); process.exit(2); });
