"""Write the 'How it works' slides of the results deck (atlas tool).

Usage: python -I make_method_slides.py <atlas.json> <leads.json> <qa dir> <slides dir>
Numbers that come from data (tier counts, route quality) are read from the build outputs; the text describes frozen methods and cites their files.
"""
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import render_svg as RS  # noqa: E402

atlas_p, leads_p, qa_dir, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])
A = json.loads(atlas_p.read_text(encoding="utf-8"))
LD = json.loads(leads_p.read_text(encoding="utf-8"))
M = A["meta"]
sp = M["specific_tiers"]


def qa_counts(name):
    rows = list(csv.DictReader(open(qa_dir / name, encoding="utf-8")))
    return sum(r["pass"] == "yes" for r in rows), len(rows)


tuned_ok, tuned_n = qa_counts("textbook_routes_result.csv")
held_ok, held_n = qa_counts("textbook_routes_heldout_result.csv")
first_ok, first_n = qa_counts("textbook_routes_heldout_result_first_run.csv")


def head(eyebrow, title):
    return f'<div class="head"><p class="eyebrow">{eyebrow}</p><h2>{title}</h2></div>'


def section(sid, body, src, gap=None):
    style = f' style="gap:{gap}px"' if gap else ""
    return f'<section id="{sid}" class="light"{style} data-transition="fade">\n{body}\n<p class="src">{src}</p>\n<p class="pg"></p>\n</section>\n'


def lead_svg(gene, item, width=None):
    for l in LD:
        if l.get("gene") == gene and l.get("item") == item and l.get("scene"):
            s = RS.render(l["scene"], f"{gene} and {item}")
            if width:
                s = s.replace('class="mp-svg"', f'class="mp-svg" style="width:{width}px;max-width:100%;height:auto"', 1)
                import re
                s = re.sub(r' width="\d+"', "", s, count=1)
            return s
    raise KeyError((gene, item))


slides = {}

# 1 ----------------------------------------------------------------------------------------------------------------------------
cards = [("1", "Library and genes", "1,572 nutrients, cofactors and metals; 3,395 genes. Frozen before any label."),
         ("2", "Evidence layers", "Public annotation becomes evidence for each gene and item."),
         ("3", "Additive score", "Layers are weighted and summed. The weights are frozen."),
         ("4", "Stack", "A regression adds two base-rate priors and a reaction flag."),
         ("5", "Rank and explain", "Items are ranked per gene; the atlas adds role, route and tier.")]
slides["how-overview"] = section("how-overview", head("How it works · The nutrient ranker", "Five steps turn a gene into a ranked list of nutrients") +
    '<div class="row" style="align-items:stretch">' + "".join(f'<div class="card f1" style="gap:10px"><p class="cnt blue">{n}</p><p class="dn">{t}</p><p class="sm">{d}</p></div>' for n, t, d in cards) + '</div>' +
    '<div class="row"><div class="panel f1" style="gap:10px"><p class="chip keep">What the sealed test scored</p><p class="sm">Steps 1 to 4, frozen on development data. Blocks A and B scored the result once each.</p></div>'
    '<div class="panel f1" style="gap:10px"><p class="chip arch">What came afterwards</p><p class="sm">Step 5 explains the rows and changes no rank. For CDG genes the release model is the same ranker, refit on every labelled block.</p></div></div>',
    "Sources: cofactors_v2/PROTOCOL_V2.md, harness/stack.py, benchmark_v2/release", gap=36)

# 2 ----------------------------------------------------------------------------------------------------------------------------
rows = [("UniProt cofactor or ligand", "Cofactor comments, bound ligands, activators", "Mn2+ for B4GALT7", "Whether it limits the enzyme"),
        ("Variants near the site", "Disease variants within 6 Å of a cofactor site", "5 of 22 near NAD in UGDH (p = 0.66)", "Rescue by the cofactor"),
        ("Reaction products", "Products of the gene's reactions in the physiological direction", "Mannose-6-P for MPI", "Whether it can be given"),
        ("Transported species", "Transport reactions and the precursors of their sugars", "UDP-galactose and galactose for SLC35A2", "Saturation; null alleles"),
        ("CTD records", "Curated chemical-gene records, mostly toxicology", "Selenium and CHST3", "Mechanism and direction"),
        ("Reaction adjacency", "Substrates, products and cofactors of the gene's enzymes", "UDP for A4GALT", "Help or harm")]
tbl = '<table class="tbl"><tr style="background:#14232F"><th style="width:20%; color:#F5F3EC">Layer</th><th style="width:34%; color:#F5F3EC">Reads</th><th style="width:27%; color:#F5F3EC">Example</th><th style="width:19%; color:#F5F3EC">Blind to</th></tr>' + "".join(
    f'<tr{" style=\"background:#ECE8DC\"" if i % 2 else ""}><td><b>{a}</b></td><td>{b}</td><td>{c}</td><td>{d}</td></tr>' for i, (a, b, c, d) in enumerate(rows)) + "</table>"
slides["how-layers"] = section("how-layers", head("How it works · Evidence layers", "Six layers read public annotation; each has a blind spot") + tbl +
    '<p class="small">Pathway records and cofactor keywords add a weaker tie. All layers come from UniProt 2026_04, Rhea, ChEBI, AlphaFold, ClinVar and CTD; their weights were tuned on development data only.</p>',
    "Sources: cofactors_v2/PROTOCOL_V2.md and results/stage1 (layer_counts.json), data/MANIFEST.tsv", gap=30)

# 3 ----------------------------------------------------------------------------------------------------------------------------
w = [("UniProt tier (7 points for tier 1 down to 1)", "0.5"), ("Disease variants near the site (up to 4)", "0.5"), ("Pathway route (up to 3)", "0.5"), ("Cofactor keyword", "1"),
     ("Reaction product", "1"), ("Transported species", "1"), ("Pathway end product", "4"), ("Pathway substrate (subtracted)", "1"), ("Substrate", "0")]
wt = '<table class="tbl" style="font-size:24px"><tr style="background:#14232F"><th style="color:#F5F3EC">Layer (points)</th><th style="width:110px; color:#F5F3EC">Weight</th></tr>' + "".join(
    f'<tr{" style=\"background:#ECE8DC\"" if i % 2 else ""}><td>{a}</td><td><b>{b}</b></td></tr>' for i, (a, b) in enumerate(w)) + "</table>"
coef = [("Popularity prior", 0.59), ("Contraindication prior", 0.15), ("Reaction adjacency", 0.14), ("Sweep rank in the gene", 0.13), ("Sweep listed", 0.13)]
bars = "".join(f'<div class="row" style="gap:16px; align-items:center"><p class="sm" style="width:290px">{n}</p><div class="bar blue" style="width:{int(v / 0.59 * 300)}px; height:26px"></div><p class="sm b600">{v:.2f}</p></div>' for n, v in coef)
slides["how-score"] = section("how-score", head("How it works · Score and stack", "A frozen sum of layers, then a regression adds two priors") +
    '<div class="row" style="align-items:flex-start; gap:40px"><div class="card" style="width:780px; gap:14px"><p class="chip keep">Additive score</p>' + wt +
    '</div><div class="card f1" style="gap:16px"><p class="chip keep">Stack: logistic regression</p>' + bars +
    '<p class="small">Standardised coefficients of the release model. The popularity prior is the strongest baseline, so the stack uses it on purpose and the test asks for gain beyond it.</p></div></div>',
    "Sources: cofactors_v2/config/weights_tuned.json, benchmark_v2/release/nutr_release/coefficients.csv, harness/stack.py", gap=28)

# 4 ----------------------------------------------------------------------------------------------------------------------------
slides["how-example"] = section("how-example", head("How it works · A worked example", "Why manganese ranks first for B4GALT7 and for TMEM165") +
    '<div class="row" style="align-items:stretch; gap:32px">'
    '<div class="card f1" style="gap:12px"><p class="chip keep">B4GALT7 and manganese</p>'
    '<p class="sm">UniProt: cofactor Mn(2+), experimental, tier 1 = 7 points.</p><p class="sm">0.5 × 7 = 3.5</p><p class="sm">Cofactor keyword "Manganese": 1 × 1 = 1.0</p>'
    '<p class="sm"><b>Sweep score 4.5</b>, first of 11 listed items.</p><p class="sm">The stack adds the rank in the gene, the listed flag and the prior (2 other clusters use manganese): release score 5.44.</p>'
    '<p class="strong">Rank 1 of 1,572; tier A</p></div>'
    '<div class="card f1" style="gap:12px"><p class="chip keep">TMEM165 and manganese</p>'
    '<p class="sm">UniProt: transports Mn(2+), non-experimental, tier 2 = 6 points.</p><p class="sm">0.5 × 6 = 3.0; transport route 0.5 × 3 = 1.5</p><p class="sm">Transported species: 1 × 1 = 1.0</p>'
    '<p class="sm"><b>Sweep score 5.5</b>, first of 14 listed items.</p><p class="sm">Release score 4.55. The pair is in the 33-row CDG truth, so it is in-sample.</p>'
    '<p class="strong">Rank 1 of 1,572; tier A</p></div></div>'
    '<div class="panel" style="gap:10px"><p class="chip arch">What the score does not say</p><p class="sm">Whether manganese limits either protein, or what dose is safe: the EFSA adult safe level is 8 mg a day, and no lead carries a dose.</p></div>',
    "Sources: score_components.csv.gz, cdg_nutrient_hits_v3.csv, safety_flags.csv", gap=30)

# 5 ----------------------------------------------------------------------------------------------------------------------------
svg = lead_svg("MPI", "mannose", 860)
steps = [("Model.", "Human-GEM v2.1.1 with the CDG extension: 12,877 reactions."), ("Graph.", "Metabolites are nodes. ATP, NAD(P)H, CoA, thioredoxin, tRNA, leaving groups and carbon hubs never link two steps; a nucleotide keeps its base."),
         ("Search.", "Cheapest route from the supplement; conjugation and reverse steps are penalised or barred."),
         ("Check.", "The route's reactions run alone in a linear program; a co-substrate paired with a co-product fails."), ("Role.", "The route ends where the lead acts: product, cofactor, transported species or substrate.")]
slides["how-maps"] = section("how-maps", head("How it works · Pathway maps", "A map is a route in a model, checked for stoichiometry") +
    '<div class="row" style="gap:36px; align-items:stretch"><div class="col" style="width:900px; gap:16px"><div class="card" style="padding:24px 24px 16px; gap:10px">' + svg +
    '<p class="small">MPI and mannose: the supplement reaches the product MPI normally makes without passing MPI. A dashed arrow with ✕ is the blocked step.</p>'
    '<div class="row" style="gap:12px; flex-wrap:wrap; align-items:center; padding-top:6px">'
    '<span class="chip" style="background:#1F6C8C; color:#F5F3EC; font-size:22px">supplement</span><span class="chip" style="background:#FBFAF6; border:2px solid #8A94A0; font-size:22px">step</span>'
    '<span class="chip" style="background:#D6E6EE; border:2px solid #1F6C8C; font-size:22px">target</span><span class="chip" style="background:#FBEFE2; border:2px solid #A9500C; font-size:22px">deficient gene</span>'
    '<span class="chip" style="background:#ECE8DC; border:2px dotted #8A94A0; font-size:22px">downstream</span></div></div>'
    '<div class="panel" style="gap:8px"><p class="chip arch">Read by a model, not by an expert</p><p class="sm">A language model read 194 sampled records in four rounds, and every class of error became a rule. Errors remain, and no glycosylation biochemist has read the maps yet.</p></div></div>'
    '<div class="col f1" style="gap:12px">' + "".join(f'<p class="sm"><b>{a}</b> {b}</p>' for a, b in steps) +
    f'<div class="panel" style="gap:8px; flex:1"><p class="chip keep">Route quality</p><p class="sm">{tuned_ok} of {tuned_n} textbook routes reproduced (the set it was tuned on). On {held_n} written before the first run: {first_ok} at first, {held_ok} after two fixes.</p></div></div></div>',
    "Sources: atlas_v3/code/modelgraph.py, qa/textbook_routes_result.csv, qa/textbook_routes_heldout_result.csv", gap=28)

# 6 ----------------------------------------------------------------------------------------------------------------------------
frows = [("Flux bypass", "Knock out a gene in Human-GEM, find what is lost, test each supplement", "Block A gain +0.015; not validated", "No kinetics, dose or cofactor view"),
         ("Accumulation", "What piles up when a gene is lost, and which inhibitor lowers it", "Three pairs carry the gain", "Reaches few genes"),
         ("Target matcher", "Drugs with a recorded action on the gene, a paralog or a regulator", "Dev MPR 0.494 (chance 0.5)", "Names an agent for 284 of 3,395 genes"),
         ("MATRIX", "Published drug-disease scores for the gene's disease", "Block B gain +0.006", "One fixed menu; no direction or safety"),
         ("PMM2 docking", "Stability of PMM2 variants with chaperone candidates", "Not scored", "7 of 8 papers unobtainable"),
         ("GLM101 proteome", "Re-analysis of a public proteome for protein-level rescue", "No validated rescue signal", "Channel layout reconstructed")]
ftbl = '<table class="tbl"><tr style="background:#14232F"><th style="width:17%; color:#F5F3EC">Method</th><th style="width:37%; color:#F5F3EC">What it computes</th><th style="width:25%; color:#F5F3EC">Sealed result</th><th style="width:21%; color:#F5F3EC">Falls short because</th></tr>' + "".join(
    f'<tr{" style=\"background:#ECE8DC\"" if i % 2 else ""}><td><b>{a}</b></td><td>{b}</td><td>{c}</td><td>{d}</td></tr>' for i, (a, b, c, d) in enumerate(frows)) + "</table>"
slides["how-flux"] = section("how-flux", head("How it works · The other methods", "The other methods: what each one computes") + ftbl +
    '<p class="small">Each method was frozen with hashes and scored by the same scorer; failures are reported as not validated.</p>',
    "Sources: READMEs and benchmark results of each method folder", gap=30)

# 7 ----------------------------------------------------------------------------------------------------------------------------
slides["how-sealed"] = section("how-sealed", head("How it works · Scoring", "A percentile, a null and five gates decide each method") +
    '<div class="row" style="align-items:stretch; gap:32px"><div class="card f1" style="gap:12px"><p class="chip keep">Scoring one pair</p>'
    '<p class="sm">Rank all 1,572 items for the gene. A true treatment in 12th place gets percentile (11 + 0.5) / 1,572 = 0.007; chance is 0.5.</p>'
    '<p class="sm">Average over pairs; ties count against top-k recall.</p>'
    '<p class="sm">Gene-shuffle null: rank the items for another gene; gain = observed minus null.</p>'
    '<p class="sm">Cluster bootstrap for intervals; drop one or two disorders at a time.</p>'
    '<p class="sm">Baselines: popularity (own disorder left out) and reaction adjacency.</p></div>'
    '<div class="card f1" style="gap:12px"><p class="chip keep">Gates on block A</p>'
    '<p class="sm"><b>Power.</b> At least 20 covered positives.</p><p class="sm"><b>Skill.</b> Percentile below 0.5, shuffle p below 0.01, gain of at least 0.02 that survives dropping disorders.</p>'
    '<p class="sm"><b>Baselines.</b> Beats both, p below 0.05.</p><p class="sm"><b>Enrichment.</b> Top-10 recall at least 3 times chance.</p><p class="sm"><b>Safety.</b> Contraindicated pairs rank worse.</p></div></div>'
    '<div class="panel" style="gap:10px"><p class="chip arch">Verdict ladder</p><p class="sm">Validated; partly validated (skill and baselines pass, safety does not); not validated; inconclusive (power). Block B was opened once, for five frozen rankers.</p></div>',
    "Sources: shared/SPEC_BENCHMARK_V2.md sections 5 to 7, harness/score.py, AMENDMENT1_RECORD.txt", gap=28)

# 8 ----------------------------------------------------------------------------------------------------------------------------
lit = [("1", "Pairs", "116 hits, 189 matched controls and 16 calibration pairs."), ("2", "Records", "Public abstracts and trial records, searched by gene and compound name."),
       ("3", "Blind grades", "Graders see records, not labels. Levels E0 (nothing) to E5 (established)."), ("4", "Checks", "8 of 8 textbook positives at E4 or higher; second grader agreed on 23 of 24."),
       ("5", "Plan", "Hashed before retrieval: Fisher test, gene-level bootstrap, Holm.")]
slides["how-lit"] = section("how-lit", head("How it works · Literature check", "A blind check asks whether hits beat matched random pairs") +
    '<div class="row" style="align-items:stretch">' + "".join(f'<div class="card f1" style="gap:10px"><p class="cnt blue">{n}</p><p class="dn">{t}</p><p class="sm">{d}</p></div>' for n, t, d in lit) + '</div>' +
    '<div class="panel" style="gap:10px"><p class="chip keep">Controls and result</p><p class="sm">Controls are the same compound paired with another gene, and the same gene paired with a popularity-matched compound. '
    'Primary criterion (E3 or higher, a disease model or patients) is not met: 0 in every group. Secondary (E2 or higher): 13 of 72 specific hits against 0 of 72 controls, p&nbsp;=&nbsp;0.0001.</p></div>',
    "Sources: litcheck/RUBRIC.md, ANALYSIS_PLAN.md, benchmark_v2/results/litcheck_v3_summary.md", gap=34)

# 9 ----------------------------------------------------------------------------------------------------------------------------
tiers = [("A", "Route-backed", sp["A"], "supplement with a computed route or direct mechanism"), ("B", "Mechanism, weaker", sp["B"], "annotation without a route, or a precursor-only item"),
         ("C", "Reaction participant", sp["C"], "UDP, phosphate, a degradative product: not a rescue"), ("D", "Curated record only", sp["D"], "toxicology record, no mechanism"), ("E", "Generic list", M["tiers"]["E"], "base-rate items, no gene evidence")]
trows = "".join(f'<div class="row" style="gap:16px; align-items:baseline"><p class="chip {"keep" if t in "AB" else "arch"}" style="flex:none; width:46px; text-align:center">{t}</p><p class="sm" style="flex:none; width:96px; text-align:right"><b>{n:,}</b></p><p class="sm"><b>{name}.</b> {d}</p></div>' for t, name, n, d in tiers)
svg9 = lead_svg("SLC35A2", "galactose", 760)
slides["how-atlas"] = section("how-atlas", head("How it works · Reading the atlas", "Five tiers say how much weight a lead can bear") +
    '<div class="row" style="gap:40px; align-items:flex-start"><div class="col" style="gap:14px; width:820px">' + trows +
    '<p class="small">Read a map left to right: supplement, enzymes on the arrows, then the place where it acts. The deficient gene is orange; a dashed arrow with ✕ is the blocked step.</p></div>'
    '<div class="card f1" style="padding:20px; gap:8px">' + svg9 + '<p class="small">SLC35A2 and galactose: the carrier moves UDP-galactose into the Golgi; galactose is its salvage precursor.</p></div></div>'
    '<div class="panel" style="gap:10px"><p class="chip keep">Where to start</p><p class="sm">Findings lists tiers A and B by mechanism; open a lead for its map, caveats and papers. Genes, Nutrients and Routes give one gene, nutrient or precursor each; Other methods and Sources cover the rest.</p></div>',
    "Source: CDG_treatment_hypothesis_atlas.html (standalone page; data, fonts and script are inline)", gap=24)

out.mkdir(parents=True, exist_ok=True)
for sid, html in slides.items():
    (out / f"{sid}.html").write_text(html, encoding="utf-8")
print("wrote", list(slides))
