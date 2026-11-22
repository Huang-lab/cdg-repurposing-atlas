"""Write the "Contents" slide of the results deck, the second slide (atlas tool).

usage: python -I make_contents_slide.py <deck dir>
It lists the sections of deck.json with their slide numbers and a link to the first slide of each, and says where to start.
The slide is put second in deck.json when it is not there yet, so run it after the other slide writers; run twice it gives the same file.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from deck_common import SECTION_NAMES, e, ea, head, section  # noqa: E402

deck_dir = Path(sys.argv[1])
dj_path = deck_dir / "deck.json"
dj = json.loads(dj_path.read_text(encoding="utf-8"))
order = [s for s in dj["order"] if s != "contents"]
order.insert(1, "contents")
dj["order"] = order
starts = sorted((order.index(v["start"]), key, v) for key, v in dj["sections"].items() if v["start"] in order)
rows = []
for j, (i0, key, v) in enumerate(starts):
    i1 = (starts[j + 1][0] if j + 1 < len(starts) else len(order)) - 1
    rng = f"{i0 + 1}" if i1 == i0 else f"{i0 + 1} to {i1 + 1}"
    shade = ' style="background:#ECE8DC"' if j % 2 else ""
    rows.append(f'<tr{shade}><td><a href="#{ea(v["start"])}"><b>{e(SECTION_NAMES.get(key, key))}</b></a></td><td>{rng}</td><td>{e(v["description"])}</td></tr>')
tbl = ('<table class="tbl" style="font-size:20px"><tr style="background:#14232F"><th style="width:21%; color:#F5F3EC">Section (a link)</th><th style="width:10%; color:#F5F3EC">Slides</th><th style="width:69%; color:#F5F3EC">What it holds</th></tr>'
       + "".join(rows) + "</table>")
name = {k: SECTION_NAMES.get(k, k) for k in dj["sections"]}
rng_of = {key: (i0 + 1, (starts[j + 1][0] if j + 1 < len(starts) else len(order))) for j, (i0, key, v) in enumerate(starts)}


def span(key: str) -> str:
    a, b = rng_of[key]
    return f"{a} to {b}" if b > a else f"{a}"


body = (head("Contents", "Where to find what in this deck") + tbl +
        f'<p class="small">Start with the summary (slide {order.index("summary") + 1}), then {e(name["validation"].lower())} ({span("validation")}), {e(name["other"].lower())} ({span("other")}) and {e(name["confidence"].lower())} ({span("confidence")}); '
        f'{e(name["method"].lower())} ({span("method")}) says how the numbers are made, {e(name["sources"].lower())} ({span("sources")}) links the sources. The sections between are the earlier stages in the order they were done.</p>')
(deck_dir / "slides" / "contents.html").write_text(section("contents", body, "Click a section name to jump to it; the same sections are in the menu at the bottom", gap=26), encoding="utf-8")
dj_path.write_text(json.dumps(dj, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
print(json.dumps({"sections": len(rows), "slides": len(order)}))
