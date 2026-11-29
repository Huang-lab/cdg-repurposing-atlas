"""Write the results deck as one standalone HTML file (atlas tool).

Usage: python -I make_deck_html.py <deck dir (deck.json, deck.css, slides/)> <fonts_embed.css> <out.html> [references.json slide_sources.json]
With the last two arguments every slide that slide_sources.json names gets a line "Papers and data" with links to the sources (ids of references.json, or pmid:<number>, doi:<doi> and nct:<id> of its papers).
Slides keep their native 1920 x 1080 size and are scaled to the window; data, styles, fonts and script are inline, so the file opens from disk and offline.
Keys: arrows, space, page up and down, home, end; g for the overview grid; f for full screen. Print or save as PDF gives one slide per page.
"""
import base64
import html
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from deck_common import SECTION_NAMES, ext_link  # noqa: E402

deck_dir, fonts, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
REFS, LIT, SLIDE_REFS = {}, {}, {}
if len(sys.argv) > 5:
    rj = json.loads(Path(sys.argv[4]).read_text(encoding="utf-8"))
    REFS = {r["id"]: r for r in rj["refs"]}
    for x in rj["lit"]:
        LIT[x["key"]] = x
        if x["pmid"]:
            LIT[f"pmid:{x['pmid']}"] = x
        if x["doi"]:
            LIT[f"doi:{x['doi'].lower()}"] = x
        LIT[f"nct:{x['key']}"] = x
    SLIDE_REFS = json.loads(Path(sys.argv[5]).read_text(encoding="utf-8"))
dj = json.loads((deck_dir / "deck.json").read_text(encoding="utf-8"))
css = (deck_dir / "deck.css").read_text(encoding="utf-8")
order = dj["order"]


def footer_label(short: str) -> str:
    """A database paper is cited as 'Authors year, Journal (Resource)'; the line of links under a slide names the resource and nothing else."""
    m = re.fullmatch(r".* \d{4}, [^()]+ \(([^()]+)\)", short)
    return m.group(1) if m else short


def paper_links(sid: str) -> str:
    """The line of links under a slide's footer: curated sources by id, papers by pmid:<number> or doi:<doi>, trials by nct:<id>."""
    out = []
    for tok in SLIDE_REFS.get(sid, []):
        tok = tok.lower() if tok.startswith("doi:") else tok
        if tok in REFS:
            out.append(ext_link(REFS[tok]["url"], footer_label(REFS[tok]["s"])))
        elif tok in LIT:
            x = LIT[tok]
            out.append(ext_link(x["url"], f"PMID {x['pmid']}" if tok.startswith("pmid:") else (f"doi:{x['doi']}" if tok.startswith("doi:") else x["key"])))
        else:
            raise SystemExit(f"slide {sid}: unknown source {tok!r} in slide_sources.json")
    return f'<p class="refs">Papers and data: {"; ".join(out)}</p>\n' if out else ""


frames = []
titles = []
for n, sid in enumerate(order, 1):
    sec = (deck_dir / "slides" / f"{sid}.html").read_text(encoding="utf-8")
    # images are files of deck/assets and become data URIs, so that the page needs nothing outside itself
    sec = re.sub(r'src="assets/([^"/]+)"', lambda m: 'src="data:image/%s;base64,%s"' % (m.group(1).rsplit(".", 1)[-1].replace("jpg", "jpeg"), base64.b64encode((deck_dir / "assets" / m.group(1)).read_bytes()).decode("ascii")), sec)
    sec = sec.replace('<p class="pg"></p>', paper_links(sid) + '<p class="pg"></p>', 1)
    # a slide needs nothing from outside: every image is a data URI, and the only other references are in-page anchors and outbound links that open in a new tab
    assert not re.search(r'src="(?!data:)', sec), f"slide {sid} loads something from outside the page"
    for tag in re.findall(r"<[a-zA-Z][^>]*\bhref=[^>]*>", sec):
        assert tag.startswith("<a ") and (re.search(r'href="#[^"]*"', tag) or (re.search(r'href="https://[^"]+"', tag) and 'target="_blank"' in tag and 'rel="noopener noreferrer"' in tag)), f"slide {sid}: unsafe link {tag[:100]}"
    sec = re.sub(r'<p class="pg"></p>', f'<p class="pg" data-n="{n}"></p>', sec)
    m = re.search(r"<h[12][^>]*>(.*?)</h[12]>", sec, re.S)
    t = re.sub(r"<[^>]+>", "", m.group(1)).strip() if m else sid
    titles.append(t)
    frames.append(f'<div class="frame" data-id="{sid}" data-n="{n}" role="group" aria-label="Slide {n}: {html.escape(t, quote=True)}">{sec}</div>')

starts = {}
for key, v in dj["sections"].items():
    if v["start"] in order:
        starts[order.index(v["start"])] = SECTION_NAMES.get(key, key)
menu = [[i, name] for i, name in sorted(starts.items())]

base = """
* { margin: 0; }
.frame > section { box-sizing: border-box; }
.frame > section { font: 32px/1.2 'Public Sans', Arial, sans-serif; }
.frame > section h1 { font-size: 96px; font-weight: 600 } .frame > section h2 { font-weight: 600 } .frame > section h3 { font-weight: 600 }
.frame p, .frame li, .frame h1, .frame h2, .frame h3, .frame td, .frame th { overflow-wrap: break-word; text-wrap: pretty }
.frame table { width: 100%; border-collapse: separate; border-spacing: 0; border: solid #0003; border-width: 2px 0 0 2px }
.frame th, .frame td { padding: .35em .6em; text-align: left; border: solid #0003; border-width: 0 2px 2px 0 }
.pg::after { content: attr(data-n) !important; }
.frame a { color: inherit; }
"""
viewer = """
html, body { height: 100%; background: #0c1820; overflow: hidden; font-family: 'Public Sans', system-ui, sans-serif; }
:root { --s: 1; --bar: 46px; }
#stage { position: fixed; left: 0; top: 0; right: 0; bottom: var(--bar); display: grid; place-items: center; }
.frame { display: none; position: relative; width: calc(1920px * var(--s)); height: calc(1080px * var(--s)); flex: none; }
.frame.on { display: block; }
.frame > section { position: absolute; left: 0; top: 0; width: 1920px !important; height: 1080px !important; transform: scale(var(--s)); transform-origin: 0 0; overflow: hidden !important; isolation: isolate; counter-increment: none; }
#bar { position: fixed; left: 0; right: 0; bottom: 0; height: var(--bar); background: #14232F; color: #EDEAE0; display: flex; align-items: center; gap: 10px; padding: 0 12px; font-size: 14px; }
#bar button, #bar select { font: inherit; color: #EDEAE0; background: #1D303C; border: 1px solid #35505F; border-radius: 8px; padding: 5px 12px; cursor: pointer; }
#bar button:hover, #bar select:hover { background: #26404F; }
#bar button:focus-visible, #bar select:focus-visible { outline: 2px solid #6DB6D4; outline-offset: 2px; }
#bar .sp { flex: 1; } #bar .hint { color: #A9B7C2; font-size: 12.5px; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
#count { font-variant-numeric: tabular-nums; min-width: 70px; text-align: center; }
#progress { position: fixed; left: 0; bottom: var(--bar); height: 3px; background: #6DB6D4; width: 0; }
body.grid { overflow: auto; }
body.grid #stage { position: static; display: grid; grid-template-columns: repeat(auto-fill, calc(1920px * 0.17)); gap: 18px; padding: 18px 18px 70px; justify-content: center; place-items: start; }
body.grid .frame { display: block; --s: 0.17; cursor: pointer; outline: 3px solid transparent; border-radius: 4px; }
body.grid .frame.on { outline-color: #6DB6D4; }
body.grid .frame::after { content: attr(data-n); position: absolute; left: 6px; top: 4px; background: #14232F; color: #EDEAE0; font-size: 12px; padding: 1px 7px; border-radius: 999px; }
body.qa #bar, body.qa #progress { display: none; } body.qa #stage { bottom: 0; }
@media print {
  @page { size: 1920px 1080px; margin: 0; }
  html, body { height: auto; overflow: visible; background: #fff; }
  #bar, #progress, #live { display: none !important; } #stage { position: static; display: block; }
  .frame, body.grid .frame { display: block !important; --s: 1 !important; width: 1920px; height: 1080px; break-after: page; page-break-after: always; outline: 0; }
  body.grid .frame::after { display: none; }
  .frame:last-child, body.grid .frame:last-child { break-after: auto; page-break-after: auto; }
}
"""
js = """
(function () {
  var frames = Array.prototype.slice.call(document.querySelectorAll('.frame'));
  var N = frames.length, cur = 0, MENU = %s;
  var qa = /[?&]qa/.test(location.search);
  if (qa) document.body.classList.add('qa');
  var bar = document.getElementById('bar'), count = document.getElementById('count'), prog = document.getElementById('progress'), live = document.getElementById('live');
  function fit() {
    var bh = qa ? 0 : bar.offsetHeight;
    var s = qa ? 1 : Math.min(window.innerWidth / 1920, (window.innerHeight - bh) / 1080);
    document.documentElement.style.setProperty('--s', Math.max(0.05, s));
    document.documentElement.style.setProperty('--bar', bh + 'px');
  }
  function show(i, push) {
    cur = Math.max(0, Math.min(N - 1, i));
    frames.forEach(function (f, k) { f.classList.toggle('on', k === cur); });
    count.textContent = (cur + 1) + ' / ' + N;
    prog.style.width = (100 * (cur + 1) / N) + '%%';
    live.textContent = frames[cur].getAttribute('aria-label');
    document.getElementById('sections').value = String(sectionOf(cur));
    if (push !== false) { try { history.replaceState(null, '', '#' + (cur + 1)); } catch (e) { /* file URLs may refuse */ } }
    if (document.body.classList.contains('grid')) frames[cur].scrollIntoView({ block: 'nearest' });
  }
  function sectionOf(i) { var k = 0; MENU.forEach(function (m, j) { if (m[0] <= i) k = j; }); return k; }
  function go(d) { show(cur + d); }
  function grid(on) { document.body.classList.toggle('grid', on); if (!on) fit(); else frames[cur].scrollIntoView({ block: 'center' }); }
  document.addEventListener('keydown', function (e) {
    if (e.metaKey || e.ctrlKey || e.altKey) return;
    var k = e.key;
    if (k === 'ArrowRight' || k === 'PageDown' || k === ' ' || k === 'Enter') { e.preventDefault(); go(1); }
    else if (k === 'ArrowLeft' || k === 'PageUp' || k === 'Backspace') { e.preventDefault(); go(-1); }
    else if (k === 'Home') { show(0); } else if (k === 'End') { show(N - 1); }
    else if (k === 'g' || k === 'G') { grid(!document.body.classList.contains('grid')); }
    else if (k === 'Escape') { grid(false); }
    else if (k === 'f' || k === 'F') { if (document.fullscreenElement) document.exitFullscreen(); else document.documentElement.requestFullscreen && document.documentElement.requestFullscreen(); }
  });
  document.getElementById('stage').addEventListener('click', function (e) {
    var f = e.target.closest('.frame');
    if (document.body.classList.contains('grid')) { if (f) { show(frames.indexOf(f)); grid(false); } return; }
    if (e.target.closest('a')) return;
    var r = this.getBoundingClientRect();
    if (e.clientX < r.left + r.width * 0.3) go(-1); else go(1);
  });
  var tx = null;
  document.addEventListener('touchstart', function (e) { tx = e.touches[0].clientX; }, { passive: true });
  document.addEventListener('touchend', function (e) { if (tx == null) return; var dx = e.changedTouches[0].clientX - tx; if (Math.abs(dx) > 60) go(dx < 0 ? 1 : -1); tx = null; }, { passive: true });
  document.getElementById('prev').addEventListener('click', function () { go(-1); });
  document.getElementById('next').addEventListener('click', function () { go(1); });
  document.getElementById('gridbtn').addEventListener('click', function () { grid(!document.body.classList.contains('grid')); });
  document.getElementById('fs').addEventListener('click', function () { if (document.fullscreenElement) document.exitFullscreen(); else document.documentElement.requestFullscreen && document.documentElement.requestFullscreen(); });
  var sel = document.getElementById('sections');
  MENU.forEach(function (m, j) { var o = document.createElement('option'); o.value = String(j); o.textContent = m[1]; sel.appendChild(o); });
  sel.addEventListener('change', function () { show(MENU[+sel.value][0]); });
  window.addEventListener('resize', fit);
  window.addEventListener('hashchange', function () { var h = location.hash.slice(1); var i = /^\\d+$/.test(h) ? +h - 1 : frames.map(function (f) { return f.getAttribute('data-id'); }).indexOf(h); if (i >= 0) show(i, false); });
  var h0 = location.hash.slice(1), start = /^\\d+$/.test(h0) ? +h0 - 1 : Math.max(0, frames.map(function (f) { return f.getAttribute('data-id'); }).indexOf(h0));
  fit(); show(start, false);
  if (qa) { window.__show = show; window.__n = N; }
})();
""" % json.dumps(menu)

page = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{html.escape(dj.get('title', 'Results review'))}</title>
<style>{fonts.read_text(encoding='utf-8')}</style>
<style>{base}</style>
<style>{css}</style>
<style>{viewer}</style>
</head>
<body>
<div id="stage" role="main" aria-label="Slides">
{chr(10).join(frames)}
</div>
<div id="progress"></div>
<nav aria-label="Slide controls"><div id="bar" role="toolbar" aria-label="Slide controls">
  <button id="prev" type="button" aria-label="Previous slide">&larr;</button><span id="count">1 / {len(order)}</span><button id="next" type="button" aria-label="Next slide">&rarr;</button>
  <select id="sections" aria-label="Jump to a section"></select>
  <button id="gridbtn" type="button" title="Overview (g)">Overview</button><button id="fs" type="button" title="Full screen (f)">Full screen</button>
  <span class="sp"></span><span class="hint">Arrow keys, space, g for overview, f for full screen; print for one slide per page</span>
</div></nav>
<div id="live" class="sr" style="position:absolute;left:-9999px" aria-live="polite"></div>
<script>{js}</script>
</body>
</html>
"""
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(page, encoding="utf-8")
print(f"{out} {out.stat().st_size / 1e6:.2f} MB, {len(order)} slides")
