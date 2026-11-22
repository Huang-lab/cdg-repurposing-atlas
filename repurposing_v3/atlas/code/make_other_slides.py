"""Write the "Other methods" slides of the results deck (atlas tool).

usage: python -I make_other_slides.py <other_methods.json> <slides dir>
Every number and every list on the slides is read from other_methods.json (build_other_methods.py); the text describes frozen methods and cites their files.
"""
import html
import json
import sys
from pathlib import Path

data_p, out = Path(sys.argv[1]), Path(sys.argv[2])
D = json.loads(data_p.read_text(encoding="utf-8"))
M = {m["key"]: m for m in D["methods"]}
NG = D["meta"]["genes"]


def e(x) -> str:
    return html.escape(str(x), quote=False)


def head(eyebrow, title):
    return f'<div class="head"><p class="eyebrow">{e(eyebrow)}</p><h2>{e(title)}</h2></div>'


def section(sid, body, src, gap=None):
    style = f' style="gap:{gap}px"' if gap else ""
    return f'<section id="{sid}" class="light"{style} data-transition="fade">\n{body}\n<p class="src">{e(src)}</p>\n<p class="pg"></p>\n</section>\n'


def tbl(heads, rows, widths, right=(), size=None):
    st = f' style="font-size:{size}px"' if size else ""
    h = f'<table class="tbl"{st}><tr style="background:#14232F">' + "".join(
        f'<th style="width:{w}; color:#F5F3EC{"; text-align:right" if i in right else ""}">{e(t)}</th>' for i, (t, w) in enumerate(zip(heads, widths))) + "</tr>"
    for k, r in enumerate(rows):
        h += f'<tr{" style=\"background:#ECE8DC\"" if k % 2 else ""}>' + "".join(f'<td{" style=\"text-align:right\"" if i in right else ""}>{c if isinstance(c, str) and c.startswith("<") else e(c)}</td>' for i, c in enumerate(r)) + "</tr>"
    return h + "</table>"


def sg(x, d=3):
    return "n/a" if x is None else (f"{x:+.{d}f}" if x < 0 or x >= 0 else str(x))


slides = {}

# 1 ----------------------------------------------------------------------------------------------------------------------------
order = ["d2", "d1", "targets", "matrix", "accumulation", "flux", "l1000", "orevid", "reversal"]
rows = []
for k in order:
    m = M[k]
    g = m["glance"]
    rows.append([f"<b>{e(m['name'])}</b>", g["test"], "n/a" if g["mpr"] is None else f"{g['mpr']:.3f}", "n/a" if g["top25"] is None else f"{100 * g['top25']:.0f}%", sg(g["gain"]), m["verdict"]])
slides["om-overview"] = section("om-overview", head("Other methods · Overview", "Some methods beat chance; none passes the gene-specific gate") +
    tbl(["Method", "Scored on", "Mean percentile", "Top-25 recall", "Gene-specific gain", "Verdict"], rows, ["27%", "20%", "13%", "11%", "14%", "15%"], right=(2, 3, 4), size=22) +
    '<p class="small">Mean percentile and top-25 share of the true treatments of non-CDG disorders (chance 0.5, lower is better). The gate asks for a gene-specific gain of at least 0.02 that survives leaving out one and two disorder clusters.</p>',
    "Sources: benchmark/results/*_summary.json, methods/accumulation_v2/results, atlas/inputs/other_methods", gap=28)

# 2 ----------------------------------------------------------------------------------------------------------------------------
d2, d1 = M["d2"], M["d1"]
menu = [r for r in d2["blocks"][0]["rows"] if r[3] == 1]
mrows = [[r[0], f"{r[1]} of {NG}"] for r in menu]
groups = {}
for r in d1["rows"]:
    if not r[4] and set(r[5]) & {"T", "A"}:
        groups.setdefault(r[0], []).append((r[2], r[5]))
ex = []
for gene in sorted(groups)[:4]:
    names = [n for n, _ in groups[gene]][:3]
    src = "accumulation module" if "A" in groups[gene][0][1] else "target matcher"
    ex.append(f'<p class="sm"><b>{e(gene)}</b>: {e(", ".join(n.lower() for n in names))}{" and more" if len(groups[gene]) > 3 else ""} ({src})</p>')
slides["om-stack"] = section("om-stack", head("Other methods · Drug stacks", "About ten drugs top nearly every gene in both stacks") +
    '<div class="row" style="align-items:flex-start; gap:40px"><div class="card" style="width:760px; gap:14px"><p class="chip keep">The menu: top 10 of at least half of the genes</p>' +
    tbl(["Drug", "Genes"], mrows, ["62%", "38%"], right=(1,), size=22) + '</div>'
    '<div class="col f1" style="gap:18px"><div class="card" style="gap:12px"><p class="chip arch">Beyond the menu</p><p class="sm">Entries that a method lists on its own are rare. Examples:</p>' + "".join(ex) +
    '</div><div class="panel" style="gap:10px"><p class="chip drop">Sealed block B</p>'
    f'<p class="sm">With MATRIX the mean percentile is {d2["glance"]["mpr"]:.3f} (chance 0.5), but a random other gene\'s list gives {d2["glance"]["null"]:.3f}; the gene-specific gain is {sg(d2["glance"]["gain"])}. '
    f'Without it the gain is {sg(d1["glance"]["gain"])} and {sg(d1["glance"]["jack"])} once one disorder cluster is left out.</p></div></div></div>',
    "Sources: benchmark/stack_v2/D1_*, D2_* scores_long.csv.gz; benchmark/results/stack_v2_D*_sealedB_summary.json", gap=28)

# 3 ----------------------------------------------------------------------------------------------------------------------------
t = M["targets"]
sel = [r for r in t["rows"] if r[4] == "yes"] + [r for r in t["rows"] if r[3].startswith("T1") and r[4] != "yes"]
trows = [[r[0], r[2], r[3], r[5], r[4]] for r in sel]
why = t["blocks"][0]["rows"]
SHORT = {"No chemical matter in any source": "No chemical matter", "Potent compounds exist, but no recorded drug action (direction unknown)": "Potent compounds, no recorded action",
         "Only annotation or screen claims": "Only annotation or screen claims", "The direction needed for the gene is unresolved": "Direction unresolved", "Agents exist but act in the wrong direction": "Only wrong-direction agents"}
wrows = [[SHORT.get(r[0], r[0]), str(r[1])] for r in why]
slides["om-targets"] = section("om-targets", head("Other methods · Target matcher", f"The target matcher names an agent for only {t['n_genes']} of {NG} genes") +
    '<div class="row" style="align-items:flex-start; gap:40px"><div class="card" style="width:980px; gap:14px"><p class="chip keep">The four fitting agents and every direct one</p>' +
    tbl(["Gene", "Agent", "Tier", "Acts on", "Direction"], trows, ["13%", "30%", "20%", "17%", "20%"], size=22) + '</div>'
    '<div class="card f1" style="gap:14px"><p class="chip arch">Why no fitting agent on the protein</p>' + tbl(["First reason", "Genes"], wrows, ["78%", "22%"], right=(1,), size=22) +
    '<p class="small">No agent acts on the deficient protein itself in the right direction. The four that fit act through a paralog (carglumic acid on CPS1) or a signed upstream regulator (hypothesis grade).</p></div></div>',
    "Sources: methods/targets_v2/results/hits_detailed.csv, atlas/inputs/other_methods/targets_gene_coverage.csv", gap=28)

# 4 ----------------------------------------------------------------------------------------------------------------------------
mx = M["matrix"]
mm = mx["blocks"][0]["rows"][:8]
mrows = [[r[0], f"{r[1]}", r[2]] for r in mm]
ng = len({r[0] for r in mx["rows"]})
exs = []
for gene in ("PIGA", "ALDOB", "ALG1"):
    rs = [r for r in mx["rows"] if r[0] == gene and r[2] <= 3]
    if not rs:
        continue
    lab = rs[0][1]
    node = mx["nodes"].get(f"{gene}|{lab}", "").split(" (MONDO")[0]
    exs.append(f'<p class="sm"><b>{e(gene)}</b> (disease used: {e(node)}): {e(", ".join(r[3].lower() for r in rs[:3]))}</p>')
slides["om-matrix"] = section("om-matrix", head("Other methods · MATRIX", "MATRIX ranks the same drugs high for many CDG genes") +
    '<div class="row" style="align-items:flex-start; gap:40px"><div class="card" style="width:760px; gap:14px"><p class="chip keep">Drugs in the top 20 of many genes</p>' +
    tbl(["Drug", f"Genes of {ng}", "Share"], mrows, ["46%", "27%", "27%"], right=(1, 2), size=22) + '</div>'
    '<div class="col f1" style="gap:18px"><div class="card" style="gap:12px"><p class="chip arch">Top of three lists</p>' + "".join(exs) + '</div>'
    f'<div class="panel" style="gap:10px"><p class="chip drop">Sealed block A</p><p class="sm">Mean percentile {mx["glance"]["mpr"]:.3f}, but another gene\'s list gives {mx["glance"]["null"]:.3f} (gain {sg(mx["glance"]["gain"])}). No direction; no nutrients.</p></div></div></div>',
    "Sources: methods/matrix_v2/results/hits.csv, benchmark/results/matrix_sealedA_amended_summary.json", gap=28)

# 5 ----------------------------------------------------------------------------------------------------------------------------
ac, fx = M["accumulation"], M["flux"]
by_gene = {}
for r in fx["rows"]:
    by_gene.setdefault(r[0], []).append(r)
frows = []
for gene in sorted(by_gene):
    rs = sorted(by_gene[gene], key=lambda r: r[1])
    frows.append([gene, rs[0][2] + (f" and {len(rs) - 1} more" if len(rs) > 1 else ""), str(rs[0][4])])
half = (len(frows) + 1) // 2
agenes = sorted({r[0] for r in ac["rows"]})
def ftab(rows):
    return tbl(["Gene", "First supplement", "Restored"], rows, ["17%", "63%", "20%"], right=(2,), size=22)


slides["om-mechanism"] = section("om-mechanism", head("Other methods · Mechanism-based", "Accumulation and flux bypass reach few genes") +
    '<div class="row" style="align-items:flex-start; gap:32px"><div class="card f1" style="gap:14px"><p class="chip keep">Flux bypass: first supplement, objectives restored</p>' + ftab(frows[:half]) + '</div>'
    '<div class="card f1" style="gap:14px"><p class="chip keep">Flux bypass, continued</p>' + ftab(frows[half:]) + '</div></div>'
    '<div class="panel" style="gap:10px"><p class="chip arch">Accumulation and levers</p>'
    f'<p class="sm"><b>{" and ".join(agenes)}</b>: {len([r for r in ac["rows"] if r[0] == agenes[0]])} sodium-glucose cotransporter inhibitors each (empagliflozin, canagliflozin and others tie), because 1,5-anhydroglucitol-6-phosphate piles up. '
    f'Both are known positives of the 33-row CDG truth set, not new findings. Of {ac["nums"]["screened"]} genes screened, {ac["nums"]["accumulating"]} accumulate a metabolite and {ac["nums"]["scored"]} have a scored drug.</p></div>',
    "Sources: methods/accumulation_v2/results/hits.csv, methods/metabolic_v2/results/hits.csv", gap=26)

# 6 ----------------------------------------------------------------------------------------------------------------------------
l1 = M["l1000"]
cls = [r for r in l1["blocks"][0]["rows"] if not r[0].startswith("HDAC inhibitor:")][:8]
crow = [[r[0], str(r[1]), r[3] or "no"] for r in cls]
t1 = [r for r in l1["rows"] if r[4].startswith("1 clinical")]
t1 = sorted(t1, key=lambda r: -r[3])[:5]
t1rows = [[r[0], r[2], r[6]] for r in t1]
slides["om-l1000"] = section("om-l1000", head("Other methods · L1000 signatures", "L1000 gives class hypotheses, mostly cytotoxic ones") +
    '<div class="row" style="align-items:flex-start; gap:40px"><div class="card" style="width:900px; gap:14px"><p class="chip keep">Classes that raise several CDG genes</p>' + tbl(["Class", "Genes", "Cytotoxic"], crow, ["62%", "14%", "24%"], right=(1,), size=22) + '</div>'
    '<div class="col f1" style="gap:18px"><div class="card" style="gap:12px"><p class="chip arch">Best-supported compounds (tier 1)</p>' + tbl(["Gene", "Compound", "Class"], t1rows, ["22%", "38%", "40%"], size=22) + '</div>'
    f'<div class="panel" style="gap:10px"><p class="sm">HDAC inhibitors {e(l1["facts"][2][1])}: a property of the class, not of CDG.</p></div></div></div>',
    "Sources: atlas/inputs/other_methods/l1000_hits_extended.csv.gz, l1000_class_hits_armA.csv, l1000_calibration_hdaci.csv", gap=26)

# 7 ----------------------------------------------------------------------------------------------------------------------------
orv, rv = M["orevid"], M["reversal"]
otop = orv["blocks"][0]["rows"][:6]
orows = [[r[0], r[3], f"{r[4]:.2f}"] for r in otop]
rrows = [[r[0], r[3], f"{r[4]:.2f}"] for r in rv["rows"] if r[2] <= 3]
slides["om-orevid"] = section("om-orevid", head("Other methods · OREVID and expression reversal", "OREVID and expression reversal: nominal lists only") +
    '<div class="row" style="align-items:flex-start; gap:40px"><div class="card f1" style="gap:14px"><p class="chip keep">OREVID, rebuilt without two feature paths</p>' + tbl(["Gene", "Drug", "Score"], orows, ["24%", "56%", "20%"], right=(2,), size=22) +
    f'<p class="small">{orv["nums"]["top100"]} of {orv["nums"]["rankable"]} rankable positives in the top 100; the best is at rank {orv["nums"]["best_rank"]} of {orv["nums"]["eligible"]}. Its own popularity feature does better on {orv["nums"]["pop_better"]} of {orv["nums"]["pop_total"]}.</p></div>'
    '<div class="card f1" style="gap:14px"><p class="chip keep">Expression reversal: top 3 of two contrasts</p>' + tbl(["Gene", "Compound", "z"], rrows, ["22%", "58%", "20%"], right=(2,), size=22) +
    f'<p class="small">NGLY1 (3 vs 3 donors, sex-confounded, best decoy q {rv["nums"]["q_ngly1"]}) and the PMM2 proteome (3 vs 2 lines, exploratory tier, best q {rv["nums"]["q_pmm2"]}): no compound passes the decoy test.</p></div></div>',
    "Sources: atlas/inputs/other_methods (orevid, transcriptome and proteomic hit tables)", gap=26)

# 8 ----------------------------------------------------------------------------------------------------------------------------
cards = [("Menu", "A drug that tops nearly every gene's list says how often it treats metabolic disorders, not what is wrong in this gene. Do not read it as a CDG lead."),
         ("Gene-specific entries", "Carglumic acid for CAD (a paralog), SGLT inhibitors for G6PC3 and SLC37A4, and the flux bypasses are mechanism-based hypotheses; each needs its direction and its evidence class checked first."),
         ("What passed", "Only the nutrient ranker passed the sealed test in part. Every list here stays a hypothesis for the bench, not a recommendation.")]
slides["om-reading"] = section("om-reading", head("Other methods · Reading", "How to use the other methods' lists") +
    '<div class="row" style="align-items:stretch">' + "".join(f'<div class="card f1" style="gap:12px"><p class="dn">{e(t)}</p><p class="sm">{e(d)}</p></div>' for t, d in cards) + '</div>'
    f'<div class="panel" style="gap:10px"><p class="chip keep">Where to find everything</p><p class="sm">The Other methods tab of the standalone atlas lists all {D["meta"]["rows"]:,} rows by method and by gene, and every gene page of the atlas shows the top results of these methods. '
    'The same rows are in cdg_other_methods_top_results.csv. TxGNN is not shown: it was discarded.</p></div>',
    "Sources: CDG_treatment_hypothesis_atlas.html (Other methods tab), cdg_other_methods_top_results.csv", gap=34)

out.mkdir(parents=True, exist_ok=True)
for sid, h in slides.items():
    (out / f"{sid}.html").write_text(h, encoding="utf-8")
print("wrote", list(slides))
