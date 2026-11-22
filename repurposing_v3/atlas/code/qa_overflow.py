"""Text-overflow check of every pathway map and every deck slide, run in headless Chrome with the fonts embedded in the pages.

usage: python -I qa_overflow.py <atlas.json> <fonts_embed.css> <CDG_results_review.html> <result.json> [--atlas-page CDG_treatment_hypothesis_atlas.html] [chrome]

Maps: each of the SVG maps is laid out in a 1200 px page; every text of a node must lie inside the node's box (0.5 px tolerance)
and every edge label must be at most 78 px wide.
Slides: each slide is laid out at 1920 x 1080 (the viewer's ?qa mode); no element may end below the slide's text area
or right of its margin, the source footer and the line of links above it must not wrap or overlap, and the slide must not scroll.
Atlas page (with --atlas-page): the standalone page is opened in a frame of 390 px (a phone) and of 1280 px width, every route is visited (all tabs, every gene page, every Other methods page)
and the page must not scroll sideways and must raise no script error.
A frame is used because headless Chrome never gives a viewport narrower than 500 px; the check records the width that the page itself saw and fails when it differs from the requested one.
It also lets the page build its table of leads and its table of sources (the button at the top right) and compares the bytes with cdg_nutrient_leads.csv and cdg_sources.csv next to the page.
The result file lists the counts and the first offenders; the exit code is 1 when anything overflows or the browser run fails.
Chrome is found on the usual macOS and Linux paths or given as the last argument; without a browser the check is skipped (exit code 0, nothing written).
"""
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import render_svg  # noqa: E402

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "google-chrome", "google-chrome-stable", "chromium", "chromium-browser",
]

MAP_SCRIPT = """<pre id="res"></pre><script>
window.addEventListener("load",function(){document.fonts.ready.then(function(){
var bad=[];document.querySelectorAll(".m").forEach(function(m){var i=m.getAttribute("data-i");
 m.querySelectorAll(".mp-node").forEach(function(g){var r=g.querySelector("rect").getBBox();
  g.querySelectorAll("text").forEach(function(t){var b=t.getBBox(); if(t.classList.contains("mp-x")) return;
   if(b.x<r.x-0.5||b.x+b.width>r.x+r.width+0.5||b.y<r.y-0.5||b.y+b.height>r.y+r.height+0.5){bad.push([i,t.textContent.slice(0,30),Math.round(b.width),Math.round(r.width)])}})});
 var edge=[];m.querySelectorAll(".mp-elabel").forEach(function(t){var b=t.getBBox(); if(b.width>78) edge.push([i,t.textContent,Math.round(b.width)])}); bad=bad.concat(edge.map(function(e){return ["edge"].concat(e)}));
});
document.getElementById("res").textContent="RES "+JSON.stringify({n:document.querySelectorAll(".m").length,bad:bad.length,sample:bad.slice(0,25)})+" END";});});
</script>"""

SLIDE_SCRIPT = """<script>window.addEventListener("load",function(){document.fonts.ready.then(function(){setTimeout(function(){
var bad=[],n=window.__n;
for(var i=0;i<n;i++){window.__show(i,false);var f=document.querySelectorAll(".frame")[i];var s=f.querySelector("section");var sr=s.getBoundingClientRect();var dark=s.classList.contains("dark");var lim=dark?953:921;var iss=[];
 s.querySelectorAll("*").forEach(function(el){var cs=getComputedStyle(el);if(cs.position==="absolute")return;if(el.closest(".src")||el.closest(".pg")||el.closest(".refs"))return;var r=el.getBoundingClientRect();if(r.width===0||r.height===0)return;var b=Math.round(r.bottom-sr.top),rt=Math.round(r.right-sr.left);
  if(b>lim)iss.push(["bottom",b,el.tagName+"."+el.className]);if(rt>1793)iss.push(["right",rt,el.tagName+"."+el.className]);});
 var src=s.querySelector(".src");if(src){var r=src.getBoundingClientRect();if(r.height>40)iss.push(["src-wraps",Math.round(r.height)]);}
 var rf=s.querySelector(".refs");if(rf){var rr=rf.getBoundingClientRect();if(rr.height>36)iss.push(["refs-wraps",Math.round(rr.height)]);var sc=s.querySelector(".src");if(sc&&rr.bottom>sc.getBoundingClientRect().top)iss.push(["refs-over-src"]);if(Math.round(rr.top-sr.top)<lim)iss.push(["refs-over-content",Math.round(rr.top-sr.top)]);}
 if(s.scrollHeight>1081||s.scrollWidth>1921)iss.push(["scroll",s.scrollHeight,s.scrollWidth]);
 if(iss.length)bad.push([i+1,f.getAttribute("data-id"),iss.slice(0,3)]);}
var o=document.createElement("pre");o.id="qares";o.textContent="QA "+JSON.stringify({slides:n,bad:bad.length,detail:bad})+" END";document.body.appendChild(o);},800);});});</script>"""


PAGE_HEAD = "<script>window.__errs=[];window.addEventListener('error',function(e){window.__errs.push(String(e.message))});</script>"
PAGE_SCRIPT = """<script>window.addEventListener("load",function(){document.fonts.ready.then(function(){
var D=JSON.parse(document.getElementById('data').textContent);
var routes=['start','findings','nutrients','routes','methods','how','sources','sources/txgnn_paper','methods/matrix/ALDOB','methods/d2/G6PC3','methods/l1000/ALDOB'];
D.genes.forEach(function(g){routes.push('genes/'+g.g)});
(D.methods?D.methods.methods:[]).forEach(function(m){routes.push('methods/'+m.key)});
if(D.conf){routes.push('confidence');D.conf.methods.forEach(function(m){routes.push('confidence/'+m.key)});['ladder','recall','gene','gates','weigh','cdg','pub-txgnn','pub-orevid','pub-matrix','pub-l1000','pub-flux'].forEach(function(a){routes.push('confidence/'+a)});}
var bad=[],i=0,seen=window.innerWidth,csvSha=null,srcSha=null,confSha=null,wSha=null;
function grab(h,btn){var cap=null,oc=URL.createObjectURL,ok=HTMLAnchorElement.prototype.click;
 URL.createObjectURL=function(b){cap=b;return 'blob:none';};HTMLAnchorElement.prototype.click=function(){};
 try{location.hash=h;document.getElementById(btn||'csv').click();}finally{URL.createObjectURL=oc;HTMLAnchorElement.prototype.click=ok;}
 return cap?cap.arrayBuffer().then(function(buf){return crypto.subtle.digest('SHA-256',buf);}).then(function(d){return Array.prototype.map.call(new Uint8Array(d),function(x){return ('0'+x.toString(16)).slice(-2);}).join('');}):Promise.resolve(null);}
grab('#/findings').then(function(s){csvSha=s;});grab('#/sources').then(function(s){srcSha=s;});if(D.conf)grab('#/confidence').then(function(s){confSha=s;});
function step(){
 function fin(){var host=window.parent!==window?window.parent.document:document;var o=host.createElement('pre');o.id='qapage';o.textContent='PG '+JSON.stringify({routes:routes.length,bad:bad.length,detail:bad.slice(0,12),errors:window.__errs.slice(0,5),seen_width:seen,csv_sha256:csvSha,sources_csv_sha256:srcSha,
confidence_csv_sha256:confSha,weights_csv_sha256:wSha})+' END';host.body.appendChild(o);}
 if(i>=routes.length){if(D.conf){grab(location.hash,'wcsv2').then(function(s){wSha=s;fin();});}else fin();return;}
 var r=routes[i++];location.hash='#/'+r;
 setTimeout(function(){var de=document.documentElement;var over=de.scrollWidth-de.clientWidth;if(over>1)bad.push([r,over]);step();},20);}
step();});});</script>"""


def find_chrome(arg: str | None) -> str | None:
    for c in ([arg] if arg else []) + CHROME_CANDIDATES:
        p = shutil.which(c) or (c if Path(c).exists() else None)
        if p:
            return p
    return None


def dump_dom(chrome: str, url: str, profile: Path, budget_ms: int = 30000, size: str = "1920,1080") -> str:
    cmd = [chrome, "--headless=new", "--disable-gpu", "--hide-scrollbars", "--disable-ipc-flooding-protection", f"--user-data-dir={profile}", f"--window-size={size}",
           f"--virtual-time-budget={budget_ms}", "--dump-dom", url]
    out = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
    return out.stdout


def check_page(chrome: str, page: Path, tmp: Path, width: int) -> dict:
    """Open the standalone atlas page at one width and visit every route; report sideways scrolling and script errors."""
    html = page.read_text(encoding="utf-8")
    html = html.replace("<head>", "<head>" + PAGE_HEAD, 1)
    j = html.rfind("</body>")
    inner = json.dumps(html[:j] + PAGE_SCRIPT + html[j:]).replace("</", "<\\/")          # a JavaScript string; "<\/" keeps the page's own script tags from closing the host's script
    host = ("<!doctype html><meta charset=utf-8><body style=\"margin:0\"><iframe id=f style=\"border:0;width:%dpx;height:900px\"></iframe><script>var H=%s;var d=document.getElementById('f').contentDocument;d.open();d.write(H);d.close();</script>"
            % (width, inner))
    f = tmp / f"page_{width}.html"
    f.write_text(host, encoding="utf-8")
    m = re.search(r"PG (\{.*\}) END", dump_dom(chrome, f.as_uri(), tmp / f"profile_page_{width}", budget_ms=120000, size="1400,900"), re.S)
    r = json.loads(m.group(1).replace("&quot;", '"')) if m else {"error": "no result from the browser"}
    r["width"] = width
    if "error" not in r and r.get("seen_width") != width:
        r["error"] = f"the page saw a viewport of {r.get('seen_width')} px, not {width} px"
    for key, name, got in (("csv_matches_file", "cdg_nutrient_leads.csv", "csv_sha256"), ("sources_csv_matches_file", "cdg_sources.csv", "sources_csv_sha256"),
                           ("confidence_csv_matches_file", "cdg_method_confidence.csv", "confidence_csv_sha256"), ("weights_csv_matches_file", "cdg_compound_weights.csv", "weights_csv_sha256")):
        table = page.parent / name                                  # the button of the tab must save the bytes of the file next to the page
        if "error" not in r and table.exists():
            r[key] = r.pop(got, None) == hashlib.sha256(table.read_bytes()).hexdigest()
    return r


def main() -> int:
    args = sys.argv[1:]
    atlas_page = None
    if "--atlas-page" in args:
        k = args.index("--atlas-page")
        atlas_page = Path(args[k + 1])
        del args[k:k + 2]
    atlas_json, fonts_css, deck_html, result_json = (Path(a) for a in args[:4])
    chrome = find_chrome(args[4] if len(args) > 4 else None)
    if chrome is None:
        print("overflow check SKIPPED: no Chrome or Chromium found (pass its path as the fifth argument)")
        return 0
    atlas = json.loads(atlas_json.read_text(encoding="utf-8"))
    css = fonts_css.read_text(encoding="utf-8")
    result: dict = {"maps": None, "slides": None, "page": None}
    with tempfile.TemporaryDirectory(prefix="atlas_qa_") as tmp:
        tmp_p = Path(tmp)
        body = "".join(f'<div class="m" data-i="{i}">{s}</div>' for i, s in enumerate(atlas["svgs"]))
        maps = (f"<!doctype html><meta charset=utf-8><style>{css}\n{render_svg.MAP_CSS}\n"
                "body{font-family:'Public Sans';margin:0;width:1200px}.m{border-bottom:1px solid #ccc}</style>" + body + MAP_SCRIPT)
        (tmp_p / "maps.html").write_text(maps, encoding="utf-8")
        m = re.search(r"RES (\{.*\}) END", dump_dom(chrome, (tmp_p / "maps.html").as_uri(), tmp_p / "profile1"), re.S)
        result["maps"] = json.loads(m.group(1).replace("&quot;", '"')) if m else {"error": "no result from the browser"}
        deck = deck_html.read_text(encoding="utf-8")
        i = deck.rfind("</body>")
        (tmp_p / "deck.html").write_text(deck[:i] + SLIDE_SCRIPT + deck[i:], encoding="utf-8")
        m = re.search(r"QA (\{.*\}) END", dump_dom(chrome, (tmp_p / "deck.html").as_uri() + "?qa", tmp_p / "profile2"), re.S)
        result["slides"] = json.loads(m.group(1).replace("&quot;", '"')) if m else {"error": "no result from the browser"}
        if atlas_page is not None:
            result["page"] = [check_page(chrome, atlas_page, tmp_p, w) for w in (390, 1280)]
    result_json.write_text(json.dumps(result, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    mp, sl = result["maps"], result["slides"]
    ok = bool(mp) and mp.get("bad") == 0 and bool(sl) and sl.get("bad") == 0
    msg = f"maps checked {mp.get('n')}, with overflow {mp.get('bad')}; slides checked {sl.get('slides')}, with overflow {sl.get('bad')}"
    if result["page"] is not None:
        for r in result["page"]:
            good = r.get("bad") == 0 and not r.get("errors") and "error" not in r and r.get("csv_matches_file", True) and r.get("sources_csv_matches_file", True) and r.get("confidence_csv_matches_file", True) and r.get("weights_csv_matches_file", True)
            if "error" in r:
                msg += f"; page at {r['width']} px: {r['error']}"
            ok = ok and good
            msg += f"; page at {r['width']} px: {r.get('routes')} routes, sideways scroll on {r.get('bad')}, script errors {len(r.get('errors') or [])}, table of the button equals the file {r.get('csv_matches_file')}"
            msg += f", sources table equals the file {r.get('sources_csv_matches_file')}, confidence table equals the file {r.get('confidence_csv_matches_file')}, weights table equals the file {r.get('weights_csv_matches_file')}"
    print(msg)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
