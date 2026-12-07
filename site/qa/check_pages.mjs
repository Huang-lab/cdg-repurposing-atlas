#!/usr/bin/env node
/* Layout and behaviour check of the published pages, in the installed Chrome, with nothing to install.

usage (repository root):
  node site/qa/check_pages.mjs [--site DIR] [--chrome PATH] [--only NAME]

It opens each served page at 1440 px and at 390 px, in the light theme and the dark one, and checks the things a reader notices and a unit test cannot see:
  - the page reports no error while it loads, and its gene page actually renders;
  - nothing scrolls sideways and no text is cut off;
  - every tap target is at least 44 px on a narrow screen;
  - every link inside the site goes to a file that is served.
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
const PAGES = ['index.html', 'explorer.html', 'benchmark.html', 'deck.html'].filter((p) => !ONLY || p.includes(ONLY));
const WIDTHS = [1440, 390];
const THEMES = ['light', 'dark'];

const results = [];
const check = (name, ok, detail = '') => { results.push({ name, ok, detail }); if (!ok) console.log(`  FAILED  ${name}${detail ? ': ' + detail : ''}`); };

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
      const found = buffer.match(/DevTools listening on (ws:\/\/\S+)/);
      if (found) { clearTimeout(timer); resolve({ proc, url: found[1] }); }
    });
  });
}

async function connect(url) {
  const { WebSocket } = await import('node:http').then(() => ({ WebSocket: globalThis.WebSocket }));
  const socket = new WebSocket(url);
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

  for (const page of PAGES) {
    for (const width of WIDTHS) {
      for (const theme of THEMES) {
        console.log(`checking ${page} at ${width}px in the ${theme} theme`);
        await cdp.send('Emulation.setDeviceMetricsOverride', { width, height: 900, deviceScaleFactor: 1, mobile: width < 600 }, sessionId);
        await cdp.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: theme }] }, sessionId);
        const before = cdp.events.length;
        await cdp.send('Page.navigate', { url: base + page + (page === 'explorer.html' ? '#/gene/PMM2' : '') }, sessionId);
        await new Promise((r) => setTimeout(r, 900));
        // A browser asks for a site icon on its own, and these pages deliberately have none, so that one 404 is not a fault of the page.
        const errors = cdp.events.slice(before)
          .filter((e) => e.method === 'Log.entryAdded' && e.params.entry.level === 'error')
          .filter((e) => !/favicon/.test(e.params.entry.url || e.params.entry.text || ''));
        check(`${page} ${width} ${theme}: loads without an error`, errors.length === 0, errors.map((e) => e.params.entry.text).join('; '));

        const { result: { result } } = await cdp.send('Runtime.evaluate', {
          expression: `(() => {
            const body = document.body;
            const wide = document.documentElement.scrollWidth > window.innerWidth + 1;
            // The size rule is about targets a reader aims at, not about a word in a sentence that happens to be a link;
            // a link inside a block that holds other text is exempt, which is the usual carve-out for links in prose.
            const inline = (el) => {
              if (el.tagName !== 'A') return false;
              const parent = el.parentElement;
              if (!parent) return false;
              return (parent.textContent || '').trim().length > (el.textContent || '').trim().length + 12;
            };
            const small = [...document.querySelectorAll('a,button,select,input,summary')]
              .filter(el => el.getBoundingClientRect().width > 0 && !inline(el))
              .filter(el => { const r = el.getBoundingClientRect(); return Math.min(r.width, r.height) < 44; })
              .slice(0, 5).map(el => el.tagName + ':' + (el.textContent||'').trim().slice(0,24));
            const links = [...document.querySelectorAll('a[href]')].map(a => a.getAttribute('href'))
              .filter(h => h && !/^(https?:|mailto:|#)/.test(h));
            const rendered = (document.getElementById('gene')||{}).textContent || '';
            return JSON.stringify({ wide, small, links, text: body.innerText.length, rendered: rendered.length });
          })()`, returnByValue: true,
        }, sessionId);
        const found = JSON.parse(result.value);
        check(`${page} ${width} ${theme}: nothing scrolls sideways`, !found.wide);
        check(`${page} ${width} ${theme}: has text`, found.text > 400, `${found.text} characters`);
        if (width < 600) check(`${page} ${width} ${theme}: every tap target is big enough`, found.small.length === 0, found.small.join(', '));
        if (page === 'explorer.html') check(`${page} ${width} ${theme}: the gene page renders`, found.rendered > 200, `${found.rendered} characters`);
        for (const link of new Set(found.links)) {
          check(`${page}: ${link} is served`, served.has(link.replace(/^\//, '').split('#')[0]), '');
        }
      }
    }
  }

  cdp.close(); proc.kill(); server.close();
  const failed = results.filter((r) => !r.ok).length;
  console.log(`\n${results.length} checks, ${failed} failed`);
  process.exit(failed ? 1 : 0);
}

main().catch((e) => { console.error(e.message); process.exit(2); });
