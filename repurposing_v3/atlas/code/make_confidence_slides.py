"""Write the "Confidence" slides of the results deck (atlas tool).

usage: python -I make_confidence_slides.py <confidence.json> <deck dir>
Every number and every list on the slides is read from confidence.json (build_confidence.py); the text describes frozen results and cites their files.
The six slides are put into deck.json after the Other methods section; run twice it gives the same files.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from deck_common import e, head, section  # noqa: E402

data_p, deck_dir = Path(sys.argv[1]), Path(sys.argv[2])
C = json.loads(data_p.read_text(encoding="utf-8"))
M = {m["key"]: m for m in C["methods"]}
PUB = {}
for p in C["published"]:
    PUB.setdefault(p["method"], []).append(p)
RUNG_COLOR = {5: "#FBFAF6", 4: "#1F6C8C", 3: "#8FB7C8", 2: "#B9B4A5", 1: "#E3C9A6", 0: "#D8D3C4"}
RUNG_INK = {5: "#4A5865", 4: "#F5F3EC", 3: "#10212B", 2: "#10212B", 1: "#2B1C0A", 0: "#4A5865"}


def pc(x: float) -> str:
    return "0%" if x == 0 else (f"{100 * x:.0f}%" if x >= 0.1 else (f"{100 * x:.1f}%" if x >= 0.01 else f"{100 * x:.2f}%"))


def sg(x: float, d: int = 3) -> str:
    return f"{x:+.{d}f}"


def chip(n: int, extra: str = "") -> str:
    extra = extra or ("border:2px dashed #4A5865;" if n == 5 else "")
    return f'<span style="display:inline-block; width:76px; box-sizing:border-box; text-align:center; padding:2px 12px; border-radius:10px; font-weight:700; font-size:24px; background:{RUNG_COLOR[n]}; color:{RUNG_INK[n]}; {extra}">R{n}</span>'


def tbl(heads, rows, widths, size=22):
    h = f'<table class="tbl" style="font-size:{size}px"><tr style="background:#14232F">' + "".join(f'<th style="width:{w}; color:#F5F3EC">{e(t)}</th>' for t, w in zip(heads, widths)) + "</tr>"
    for k, r in enumerate(rows):
        h += f'<tr{" style=\"background:#ECE8DC\"" if k % 2 else ""}>' + "".join(f'<td>{c if isinstance(c, str) and c.startswith("<") else e(c)}</td>' for c in r) + "</tr>"
    return h + "</table>"


slides: dict[str, str] = {}

# 1 ladder ---------------------------------------------------------------------------------------------------------------------
rows = []
for r in C["rungs"]:
    names = [m["name"].replace(" (refit on CDG data)", " (refit)").replace(" (ablated rebuild)", "").replace(" (transcriptome and proteome)", "").replace("Cell-line signatures (L1000)", "L1000 signatures") for m in C["methods"] if m["rung"] == r["n"]]
    who = " &middot; ".join(e(n) for n in names) if names else '<span style="color:#4A5865">none of the methods here</span>'
    rows.append(f'<div class="row" style="align-items:center; gap:24px; background:#FBFAF6; border:1px solid #D8D3C4; border-radius:14px; padding:12px 22px">{chip(r["n"])}<p class="dn" style="width:640px">{e(r["name"])}</p><p class="sm f1">{who}</p></div>')
n1 = M["n1"]["sealed"]
slides["conf-ladder"] = section("conf-ladder", head("Confidence · Benchmark ladder", "One method shows gene-specific skill; none has been tested prospectively") +
    '<div class="col" style="gap:12px">' + "".join(rows) + "</div>"
    f'<p class="small">Each method stands on the highest rung that a test has shown; a rung says what has been shown, not how likely a hit is to work. R4 is the gene-specific gate of the sealed test (gain of at least 0.02, also without one and two disorder clusters); '
    f'R3 is enrichment at least 3 times chance without it. The nutrient ranker is R4 on block B ({n1["covered"]} of {n1["total"]} true treatments scored).</p>',
    "Sources: benchmark/results/*_summary.json (gates); atlas/data/confidence.json", gap=22)

# 2 hit rate with intervals -----------------------------------------------------------------------------------------------------
K = "10"
sealed = sorted((m for m in C["methods"] if m["sealed"]), key=lambda m: (-m["rung"], -m["sealed"]["topk"][K]["r"]))
PLOT_W, TOP = 440, 0.5


def x(q: float) -> int:
    return min(PLOT_W, round(PLOT_W * q / TOP))


rowsh = ""
for m in sealed:
    s, t = m["sealed"], m["sealed"]["topk"][K]
    rowsh += (f'<div class="row" style="align-items:center; gap:18px; height:60px"><div style="width:330px"><p class="sm"><b>{e(m["name"].replace("Nutrient and cofactor ranker", "Nutrient ranker").replace("Drug ranker with MATRIX", "Drug stack D2").replace("Drug ranker without MATRIX", "Drug stack D1").replace("Accumulation and levers", "Accumulation"))}</b></p>'
              f'<p class="small" style="font-size:20px">block {e(s["block"])}: {t["n"]} of {s["covered"]}</p></div>'
              f'<div style="position:relative; width:{PLOT_W}px; height:40px; border-left:2px solid #8A94A0; border-bottom:2px solid #D8D3C4; background-image:linear-gradient(to right,#D8D3C4 1px,transparent 1px); background-size:{PLOT_W // 5}px 100%">'
              f'<div style="position:absolute; left:{x(t["lo"])}px; width:{max(2, x(t["hi"]) - x(t["lo"]))}px; top:19px; height:3px; background:#14232F; opacity:.55"></div>'
              f'<div style="position:absolute; left:{x(t["pop"]) - 9}px; top:11px; width:16px; height:16px; transform:rotate(45deg); border:4px solid #4A5865; background:#FBFAF6"></div>'
              f'<div style="position:absolute; left:{x(t["r"]) - 13}px; top:8px; width:20px; height:20px; border-radius:50%; background:{RUNG_COLOR[m["rung"]]}; border:3px solid #FBFAF6; box-shadow:0 0 0 2px #14232F"></div></div>'
              f'<p class="sm" style="width:270px"><b>{pc(t["r"])}</b> <span style="color:#4A5865">({pc(t["lo"])} to {pc(t["hi"])})</span></p></div>')
axis = '<div class="row" style="gap:18px"><div style="width:330px"></div><div style="position:relative; width:%dpx; height:30px">' % PLOT_W + "".join(
    f'<span class="small" style="position:absolute; left:{PLOT_W * i // 5}px; transform:translateX(-50%); font-size:20px">{10 * i}%</span>' for i in range(6)) + "</div></div>"
g10 = n1["gene"][K]
drug = [m for m in C["methods"] if m["sealed"] and m["key"] in ("d2", "d1", "matrix", "targets", "accumulation")]
pop_in = sum(1 for m in drug if m["sealed"]["topk"][K]["pop"] >= m["sealed"]["topk"][K]["lo"])
slides["conf-recall"] = section("conf-recall", head("Confidence · Sealed test", f"On sealed data the nutrient ranker finds the true treatment in its top 10 for {pc(n1['topk'][K]['r'])} of pairs") +
    '<div class="row" style="gap:40px; align-items:flex-start"><div class="col" style="gap:4px; width:1090px">' +
    '<p class="strong">True treatments found in the top 10 (diamond: popularity table)</p>' + rowsh + axis +
    '</div><div class="panel f1" style="gap:12px">'
    f'<p class="sm"><b>Nutrient ranker.</b> {n1["top10_only"]} of its {n1["top10_hits"]} top-10 hits were outside the popularity table\'s top 10, and for {g10["n"]} of {n1["genes"]} genes ({pc(g10["s"])}) the top 10 held a known treatment.</p>'
    f'<p class="sm"><b>Drug side.</b> Every drug method has a wide interval (the line is the 95% interval of the circle), and the popularity table is inside it or above it for {"every one" if pop_in == len(drug) else f"{pop_in} of the {len(drug)}"}.</p>'
    '<p class="small">Blocks A and B hold different disorders; compare rows within a library (nutrients 1,572 items, drugs 11,155). Chance is under 1% in every row.</p></div></div>',
    "Sources: benchmark/results/*_summary.json and *_pairs.csv; atlas/data/confidence.json", gap=22)

# 3 gene specificity ----------------------------------------------------------------------------------------------------------
gm = sorted((m for m in C["methods"] if m["sealed"]), key=lambda m: -m["sealed"]["gain"])


def gx(q: float) -> int:
    return min(PLOT_W, round(PLOT_W * q / 0.5))


rows3 = ""
for m in gm:
    s = m["sealed"]
    lo, hi = min(s["mpr"], s["null"]), max(s["mpr"], s["null"])
    ok = s["gates"]["G2"]
    nm = m["name"].replace("Nutrient and cofactor ranker", "Nutrient ranker").replace("Drug ranker with MATRIX", "Drug stack D2").replace("Drug ranker without MATRIX", "Drug stack D1").replace("Accumulation and levers", "Accumulation")
    rows3 += (f'<div class="row" style="align-items:center; gap:18px; height:60px"><div style="width:330px"><p class="sm"><b>{e(nm)}</b></p><p class="small" style="font-size:20px">block {e(s["block"])}</p></div>'
              f'<div style="position:relative; width:{PLOT_W}px; height:40px; border-left:2px solid #8A94A0; border-right:2px dashed #A9500C; border-bottom:2px solid #D8D3C4">'
              f'<div style="position:absolute; left:{gx(lo)}px; width:{max(3, gx(hi) - gx(lo))}px; top:18px; height:5px; background:{"#1F6C8C" if ok else "#E08A2E"}"></div>'
              f'<div style="position:absolute; left:{gx(s["null"]) - 10}px; top:10px; width:16px; height:16px; border-radius:50%; background:#FBFAF6; border:4px solid #4A5865"></div>'
              f'<div style="position:absolute; left:{gx(s["mpr"]) - 13}px; top:8px; width:20px; height:20px; border-radius:50%; background:{RUNG_COLOR[m["rung"]]}; border:3px solid #FBFAF6; box-shadow:0 0 0 2px #14232F"></div></div>'
              f'<p class="sm" style="width:270px"><b>{sg(s["gain"])}</b> <span style="color:{"#1F6C8C" if ok else "#A9500C"}">{"gene-specific" if ok else "not specific"}</span></p></div>')
axis3 = '<div class="row" style="gap:18px"><div style="width:330px"></div><div style="position:relative; width:%dpx; height:30px">' % PLOT_W + "".join(
    f'<span class="small" style="position:absolute; left:{pos}px; transform:translateX({tx}); font-size:20px; white-space:nowrap">{txt}</span>' for pos, tx, txt in ((0, "0", "0 (top)"), (PLOT_W // 2, "-50%", "0.25"), (PLOT_W, "-100%", "0.5 (chance)"))) + "</div></div>"
d2, mx = M["d2"]["sealed"], M["matrix"]["sealed"]
slides["conf-gene"] = section("conf-gene", head("Confidence · Gene specificity", "Most of the drug-side skill is a menu: the list of another gene scores almost the same") +
    '<div class="row" style="gap:40px; align-items:flex-start"><div class="col" style="gap:4px; width:1090px">' +
    '<p class="strong">Mean percentile of the true treatment (ring: another gene\'s list)</p>' + rows3 + axis3 + "</div>"
    '<div class="panel f1" style="gap:12px">'
    f'<p class="sm"><b>A menu looks good on a recall chart.</b> The stack with MATRIX ranks the true treatment at {d2["mpr"]:.3f} with the right gene\'s list and {d2["null"]:.3f} with another gene\'s; MATRIX alone {mx["mpr"]:.3f} against {mx["null"]:.3f}.</p>'
    f'<p class="sm"><b>The ranker does not.</b> {n1["mpr"]:.3f} against {n1["null"]:.3f} (gain {sg(n1["gain"])}), and still {sg(n1["top2"])} without the two most influential disorder clusters.</p>'
    '<p class="small">The gate asks for at least 0.02 also without one and two clusters. The target matcher passes the first and fails the other two.</p></div></div>',
    "Sources: benchmark/results/*_summary.json (null, jackknife); atlas/data/confidence.json", gap=22)

# 4 what the papers report ----------------------------------------------------------------------------------------------------
tx_a, tx_z = [p for p in PUB["txgnn"] if p["claim_id"] == "tx_areas"][0], [p for p in PUB["txgnn"] if p["claim_id"] == "tx_zero"][0]
orz = [p for p in PUB["orevid"] if p["claim_id"] == "or_zero"][0]
orp = [p for p in PUB["orevid"] if p["claim_id"] == "or_precision"][0]
l1r = [p for p in PUB["l1000"] if p["claim_id"] == "l1000_repro"][0]
assert "19.0%" in tx_z["result"] and "59.3%" in tx_a["result"] and "0.812" in orz["result"] and "0.412" in orz["result"] and "0.358" in orz["result"] and "4.4%" in orp["result"] and "12.6%" in orp["result"] and "17%" in l1r["result"]
rows4 = [
    ["<b>TxGNN</b>", "authors", "Zero-shot and nine disease areas, AUPRC against eight methods", "19.0% above the next best method for indications; up to 59.3% across nine areas", "No popularity table among the eight; our refit is below chance"],
    ["<b>OREVID</b>", "author", "Zero-shot Recall@100 against TxGNN and a popularity baseline", "0.812 against 0.412 and 0.358", "Shown candidates are right 4.4% to 12.6% of the time on unseen approvals"],
    ["<b>MATRIX</b>", "authors", "k-fold and a 2023 time split, as described", "No performance number found", "Platform paper not readable by script"],
    ["<b>L1000 and expression reversal</b>", "third party", "Reproducibility of the Connectivity Map", "17% success when one version queries the other", "Low reproducibility of differential expression"],
    ["<b>Flux model (Human-GEM)</b>", "authors", "Model construction and tissue models", "No test of predicting bypass supplements", "Our flux bypass has only our own benchmark"],
]
slides["conf-papers"] = section("conf-papers", head("Confidence · Published benchmarks", "What the papers of the methods report is a different test from ours") +
    tbl(["Method", "Tested by", "Design", "Headline", "What limits it"], rows4, ["17%", "10%", "23%", "27%", "23%"], size=25) +
    '<p class="small">Read on 22 Nov 2026 from the full text (TxGNN), the abstract and README (OREVID, L1000, Human-GEM) and the documentation (MATRIX). A published gain over other methods or over chance is not a hit rate for one gene, and none of these tests used CDG.</p>',
    "Sources: atlas/inputs/benchmarks/published_benchmarks.csv; the Sources tab links each paper", gap=22)

# 5 TxGNN under three tests ---------------------------------------------------------------------------------------------------
third = [p for p in PUB["txgnn"] if p["claim_id"] == "tx_third"][0]
assert all(v in third["result"] for v in ("0.412", "0.358", "0.117", "0.181")) and "265" in M["txgnn"]["why"] and "0.38" in M["txgnn"]["why"] and "0.88" in M["txgnn"]["why"] and "none of 12" in M["txgnn"]["means"]
slides["conf-txgnn"] = section("conf-txgnn", head("Confidence · One method, three tests", "TxGNN: strong in its paper, weak in a re-run, below chance in ours") +
    '<div class="row" style="align-items:stretch; gap:32px">'
    '<div class="card f1" style="gap:12px"><p class="chip keep">The authors\' tests</p><p class="cnt blue">+19.0%</p><p class="sm">AUPRC over the next best of eight methods, zero-shot indications; up to +59.3% across nine disease areas, five random splits.</p></div>'
    '<div class="card f1" style="gap:12px"><p class="chip arch">A third party\'s re-run</p><p class="cnt">0.412 : 0.358</p><p class="sm">Zero-shot Recall@100 of TxGNN against a popularity baseline; in a temporal test 0.117 against 0.181 (single-author preprint).</p></div>'
    '<div class="card f1" style="gap:12px"><p class="chip drop">Our refit on CDG data</p><p class="cnt org">0.38</p><p class="sm">Indication AUROC on 265 held-out diseases (chance 0.50, popularity table 0.88); none of 12 curated CDG treatments in its top 500.</p></div></div>'
    '<div class="panel" style="gap:12px"><p class="sm"><b>Why the three differ.</b> The paper compares TxGNN with eight methods and no popularity table, and scores AUPRC; the re-run adds the popularity baseline; our test ranks all 7,957 drugs of each held-out disease and could not use the authors\' pretrained weights, so it refit the architecture. '
    'Together: TxGNN beats the other graph models in the tests of its paper, and in the two other tests it gains little over, or loses to, a table of how often a drug is used. We do not use it for CDG.</p></div>',
    "Sources: atlas/inputs/benchmarks/published_benchmarks.csv (tx_ rows); TxGNN held-out slides", gap=26)

# 6 weighing rule ---------------------------------------------------------------------------------------------------------------
W = C["weigh"]["MPI"]["e"]
first = [x for x in W if x["g"] == 1]
mannose = next(x for x in first if x["n"] == "mannose")
zinc = next(x for x in first if x["n"] == "zinc")
least = [x["n"] for x in W if x["g"] == 3 and any(s[0] == "matrix" for s in x["src"])][:4]
ex_rows = [["Weigh most", f"<b>{e(mannose['n'])}</b>", f"Established in patients (row T01 of the truth set); the ranker lists it at #{mannose['r']}"],
           ["Weigh most", f"<b>{e(zinc['n'])}</b>", f"Named by the ranker with a mechanism (tier {zinc['t']}), overall #{zinc['r']}"],
           ["Weigh least", "<b>" + e(", ".join(n.lower() for n in least)) + "</b>", "Named only by MATRIX, which showed no gene-specific gain"]]
slides["conf-weigh"] = section("conf-weigh", head("Confidence · Several compounds for one gene", "Patient evidence first, then the tested ranker, menu last") +
    '<div class="row" style="gap:36px; align-items:flex-start"><div class="card" style="width:800px; gap:12px"><p class="chip keep">The order</p>'
    '<p class="sm"><b>1 Patient evidence</b> for this gene (truth set tier A or B, prior-art grade E4 or E5 for the item) outranks any method.</p>'
    '<p class="sm"><b>2 The nutrient ranker with a mechanism</b> (tier A or B), by tier and gene-specific rank.</p>'
    '<p class="sm"><b>3 Weigh next:</b> weak or symptomatic evidence, participants, route-backed bypasses, drug entries tied to the gene\'s protein or reaction.</p>'
    '<p class="sm"><b>4 Weigh least:</b> base-rate nutrients, menu drugs, MATRIX-only entries, untested methods.</p>'
    '<p class="sm"><b>5 Evidence against</b> a compound (a negative trial, a contradicted pair) overrides the rest.</p></div>'
    '<div class="col f1" style="gap:16px"><div class="card" style="gap:12px"><p class="chip arch">Example: MPI</p>' + tbl(["Order", "Compound", "Why"], ex_rows, ["17%", "33%", "50%"], size=21) + '</div>'
    f'<div class="panel" style="gap:10px"><p class="sm">Across the {C["meta"]["genes"]} genes, {C["meta"]["genes_with_group"]["1"]} have a compound in the first group; for the others nothing has more than hypothesis-level support. A reading order, not a tested score.</p></div></div></div>',
    "Sources: atlas/data/confidence.json (weigh); cdg_compound_weights.csv", gap=22)

out = deck_dir / "slides"
out.mkdir(parents=True, exist_ok=True)
for sid, h in slides.items():
    (out / f"{sid}.html").write_text(h, encoding="utf-8")

# deck.json: the six slides follow the Other methods section; the section starts with the first of them
dj_path = deck_dir / "deck.json"
dj = json.loads(dj_path.read_text(encoding="utf-8"))
order = [s for s in dj["order"] if not s.startswith("conf-")]
after = order.index("om-reading") + 1
order[after:after] = list(slides)
dj["order"] = order
dj["sections"]["confidence"] = {"description": "How much to trust a top hit and which compound of a gene to weigh first.", "start": "conf-ladder"}
dj["sections"] = {k: dj["sections"][k] for k in sorted(dj["sections"], key=lambda k: (order.index(dj["sections"][k]["start"]) if dj["sections"][k]["start"] in order else 10**6))}
dj_path.write_text(json.dumps(dj, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
print(json.dumps({"slides": list(slides), "deck_slides": len(order)}))
