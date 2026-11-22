"""Build the data of the Confidence tab: how much to trust a top hit of each method, and which compound of a gene to weigh first (atlas tool).

usage: python -I build_confidence.py <root: package folder or build tree> <atlas.json> <other_methods.json> <references.json> <out confidence.json> <out methods csv> <out weights csv>

What it reads
  the scorer summaries and pair files of the sealed test (benchmark/results): the numbers of every chart are those of the summaries, and the pair files give what the summaries do not hold
  (the popularity table's recall, the share of genes whose list holds a known treatment, and how many top-10 hits the popularity table would not have shown)
  the ablation of the nutrient ranker (benchmark/ablation_A), the blinded literature check, the 33-row CDG truth set
  inputs/benchmarks/published_benchmarks.csv: what the papers of the methods report, each row with its source (an id of references.csv or a PubMed id of literature.csv)
What it writes
  confidence.json  the rungs, one record per method, the published benchmarks and, for every gene, its compounds in the order of the weighing rule
  two tables:      the methods (the file behind the button of the Confidence tab) and the weights of every compound of every gene
The weighing rule is a reading rule and not a tested score: it orders the compounds of a gene by the strongest evidence that names them, using what the sealed test shows for the method that names them.
"""
from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from layout import Layout  # noqa: E402

root, atlas_p, om_p, refs_p, out_json, out_methods_csv, out_weights_csv = (Path(a) for a in sys.argv[1:8])
lay = Layout(root)
atlas = json.loads(atlas_p.read_text(encoding="utf-8"))
OM = json.loads(om_p.read_text(encoding="utf-8"))
REFS = json.loads(refs_p.read_text(encoding="utf-8"))
RES = lay.bench / "results"
SEED = 20261119
KS = (1, 5, 10, 25, 100)
EM_DASH = chr(0x2014)
OMM = {m["key"]: m for m in OM["methods"]}
NG = len(atlas["genes"])


def jload(p: Path):
    return json.loads(p.read_text(encoding="utf-8"))


def pct(x: float) -> str:
    return f"{100 * x:.0f}%"


def sg(x: float, d: int = 3) -> str:
    return f"{x:+.{d}f}"


# ---------------------------------------------------------------------------------------------------------------------------------
# the rungs of the benchmark ladder
# ---------------------------------------------------------------------------------------------------------------------------------
RUNGS = [
    {"n": 5, "name": "Tested prospectively", "text": "Predictions of the method were tested at the bench or in patients and the result is reported.", "rule": "none of the methods here has reached this rung"},
    {"n": 4, "name": "Gene-specific skill on sealed data", "text": "Passed the gene-specific gate of the sealed test: a gain over a list of another gene of at least 0.02 that survives leaving out one and two disorder clusters, and it beats both baselines.",
     "rule": "gate G2 passed"},
    {"n": 3, "name": "Beats chance on sealed data, not gene-specific", "text": "Finds the true treatments of other disorders far above chance (top-10 recall at least 3 times chance), but the same entries rank high for any gene or it does not beat a popularity table.",
     "rule": "gate G4 passed, G2 failed"},
    {"n": 2, "name": "Tested here, no usable signal", "text": "Scored on the sealed test with no enrichment and no gene-specific gain, or worse than chance on its own held-out diseases.", "rule": "scored, G4 failed (or below chance)"},
    {"n": 1, "name": "Not scored on a sealed test", "text": "Only the 33-row CDG truth set, which was known when the methods were built and is descriptive, and the published benchmarks of the method or of its kind.", "rule": "not scored"},
    {"n": 0, "name": "No benchmark", "text": "No ranked list and no test.", "rule": "no list"},
]

# the sealed score that decides the rung of a method (the same scorer summaries that the Other methods tab quotes)
SEALED = {
    "n1": ("stack_v2_N1_nutr_primary_sealedB", "B"),
    "d2": ("stack_v2_D2_drug_with_matrix_sealedB", "B"),
    "d1": ("stack_v2_D1_drug_without_matrix_sealedB", "B"),
    "matrix": ("matrix_sealedA_amended", "A"),
    "targets": ("targets_sealedA_amended", "A"),
    "flux": ("metabolic_v2_sealedA_amended", "A"),
    "accumulation": ("accumulation_sealedA_amended", "A"),
}


def load_pairs(name: str) -> pd.DataFrame:
    p = pd.read_csv(RES / f"{name}_pairs.csv")
    p = p[(p["covered"] == True) & p["label"].isin(["positive_strict", "positive_weak"])].copy()   # noqa: E712  the covered true treatments (the scorer's positives)
    p["rank"] = p["n_gt"] + p["n_eq"]                                                                  # ties count against the method, as in the scorer
    p["prank"] = p["pop_n_gt"] + p["pop_n_eq"]
    return p


def boot_share(n_c: np.ndarray, s_c: np.ndarray, rng: np.random.Generator, nboot: int = 10000) -> tuple[float, float]:
    """95% interval of a share of genes by a bootstrap over disorder clusters (a cluster is never split)."""
    idx = rng.integers(0, len(n_c), size=(nboot, len(n_c)))
    sh = s_c[idx].sum(axis=1) / n_c[idx].sum(axis=1)
    return float(np.quantile(sh, 0.025)), float(np.quantile(sh, 0.975))


def sealed_record(key: str) -> dict:
    name, block = SEALED[key]
    d = jload(RES / f"{name}_summary.json")
    p = load_pairs(name)
    sk, cov, bl, ct, gate = d["skill"], d["coverage"], d["baselines"], d.get("contraindicated", {}), d["gate"]
    assert len(p) == cov["positives_covered"] and p["gene"].nunique() == sk["n_genes"], f"{name}: the pair file and the summary disagree"
    rng = np.random.default_rng(SEED)
    topk, gene = {}, {}
    gcl = p.groupby("gene").agg(cl=("cluster_id", "first"), best=("rank", "min"), pbest=("prank", "min"))
    clusters = sorted(gcl["cl"].unique())
    for k in KS:
        t = sk["topk"][str(k)]
        mine = float((p["rank"] <= k).mean())
        assert abs(mine - t["recall"]) < 1e-9, f"{name}: recall at {k} of the pair file ({mine}) is not the scorer's ({t['recall']})"
        topk[str(k)] = {"r": round(t["recall"], 4), "lo": round(t["ci"][0], 4), "hi": round(t["ci"][1], 4), "pop": round(float((p["prank"] <= k).mean()), 4), "chance": round(t["expected_random"], 5), "n": int(round(t["recall"] * len(p)))}
        for col, tag in (("best", "s"), ("pbest", "p")):
            ok = (gcl[col] <= k)
            n_c = np.array([int((gcl["cl"] == c).sum()) for c in clusters], dtype=float)
            s_c = np.array([int(ok[gcl["cl"] == c].sum()) for c in clusters], dtype=float)
            lo, hi = boot_share(n_c, s_c, rng)
            gene.setdefault(str(k), {})[tag] = round(float(ok.mean()), 4)
            if tag == "s":
                gene[str(k)]["lo"], gene[str(k)]["hi"], gene[str(k)]["n"] = round(lo, 4), round(hi, 4), int(ok.sum())
    top10_hits = int((p["rank"] <= 10).sum())
    only10 = int(((p["rank"] <= 10) & (p["prank"] > 10)).sum())
    rec = {"name": name, "block": block, "lib": d["n_library"], "covered": cov["positives_covered"], "total": cov["positives_total"], "genes": sk["n_genes"], "clusters": sk["n_clusters"],
           "topk": topk, "gene": gene, "top10_hits": top10_hits, "top10_only": only10,
           "mpr": round(sk["mpr"], 4), "mpr_ci": [round(x, 4) for x in sk["mpr_ci"]] if "mpr_ci" in sk else None, "null": round(sk["gene_shuffle"]["null_mean"], 4),
           "null_ci": [round(x, 4) for x in sk["gene_shuffle"]["null_ci"]] if "null_ci" in sk["gene_shuffle"] else None, "pop_mpr": round(bl["popularity"]["baseline_mpr"], 4),
           "gain": round(sk["gain_vs_gene_shuffle_null"], 4), "jack": round(sk["gain_jackknife_min"], 4), "top2": round(sk["gain_drop_top2_clusters"], 4),
           "gates": {"G1": bool(gate["G1_power"]), "G2": bool(gate["G2_skill"]), "G3": bool(gate["G3_beats_baselines"]), "G4": bool(gate["G4_enrichment"]), "G5": bool(gate["G5_safety"])},
           "verdict": gate["verdict"], "contra_n": ct.get("n_covered"), "contra_p": None if ct.get("mannwhitney_p") is None else float(f"{ct['mannwhitney_p']:.3g}"), "positives_per_gene": round(len(p) / sk["n_genes"], 2)}
    return rec


S = {k: sealed_record(k) for k in SEALED}


def rung_of(rec: dict) -> int:
    g = rec["gates"]
    return 4 if g["G2"] else (3 if g["G4"] else 2)


# ---------------------------------------------------------------------------------------------------------------------------------
# the published benchmarks (inputs/benchmarks/published_benchmarks.csv), checked against the source registry
# ---------------------------------------------------------------------------------------------------------------------------------
BENCH_CSV = lay.inputs / "benchmarks" / "published_benchmarks.csv"
ref_ids = {r["id"] for r in REFS["refs"]}
lit_pmids = {f"pmid:{x['pmid']}" for x in REFS["lit"] if x.get("pmid")}
published = []
with open(BENCH_CSV, newline="", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        if r["source"] not in ref_ids and r["source"] not in lit_pmids:
            raise SystemExit(f"published benchmark {r['claim_id']}: the source {r['source']!r} is neither an id of references.csv nor a paper of literature.csv")
        for k, v in r.items():
            if EM_DASH in v or re.search(r"\bnan\b", v):
                raise SystemExit(f"published benchmark {r['claim_id']}: column {k} has an em dash or nan")
        published.append(r)
PUB = {}
for r in published:
    PUB.setdefault(r["method"], []).append(r["claim_id"])

# ---------------------------------------------------------------------------------------------------------------------------------
# the ablation of the nutrient ranker (block A) and the blinded literature check
# ---------------------------------------------------------------------------------------------------------------------------------
abl = pd.read_csv(lay.bench / "ablation_A" / "ablation_table.csv")
ablation = [{"name": r["ranker"], "top10": round(float(r["top10"]), 3), "top1": round(float(r["top1"]), 3), "gain": round(float(r["gain"]), 3), "mpr": round(float(r["mpr"]), 3)} for _, r in abl.iterrows()]
lit_summary = jload(RES / "litcheck_v3_summary.json")
cmp1, cmp2, cmp3 = lit_summary["comparisons"][:3]
assert cmp1["comparison"].startswith("P1") and cmp2["comparison"].startswith("P2") and cmp3["comparison"].startswith("P3")
cdg_check = {"hits": cmp1["n_hits"], "e2_hits": cmp1["E2plus"]["hits"], "e2_other_gene": cmp1["E2plus"]["controls"], "e2_matched": cmp2["E2plus"]["controls"], "e3_hits": cmp1["E3plus"]["hits"],
             "e3_controls": [cmp1["E3plus"]["controls"], cmp2["E3plus"]["controls"]], "p_e2": float(f"{cmp1['E2plus']['fisher_p_one_sided']:.2g}"), "generic_hits": cmp3["n_hits"], "generic_e2": cmp3["E2plus"]["hits"],
             "pairs": lit_summary["n_pairs"], "decision": lit_summary["decision_P1"], "classes": {k: [v["n"], v["E2plus"]] for k, v in lit_summary["S_hits_by_evidence_class"].items()}}

_sb = jload(lay.om_inputs / "scoreboard_summary.json")
cdg_check["truth33"] = {"total": _sb["positives_total"], "recovered": _sb["union_recovered_all_methods"], "nutrient_total": _sb["nutrient_family_positives"], "nutrient_recovered": _sb["nutrient_family_recovered_union"]}

# ---------------------------------------------------------------------------------------------------------------------------------
# facts of the leads that the texts quote
# ---------------------------------------------------------------------------------------------------------------------------------
LEADS = atlas["leads"]
LEAD_RANK = {(l["g"], l["item"]): l["rank"] for l in LEADS}
for gi in (("MPI", "mannose"), ("PGM1", "galactose"), ("CAD", "uridine"), ("GFUS", "\u03b1-L-fucose")):
    assert gi in LEAD_RANK, f"lead {gi} is not in the atlas"


def n1_texts(s: dict) -> tuple[str, str, list[str]]:
    t10, t1 = s["topk"]["10"], s["topk"]["1"]
    g10 = s["gene"]["10"]
    means = (f"For the {s['covered']} true nutrient treatments of non-CDG disorders that the ranker could score (sealed block {s['block']}), the true one was in its top 10 for {pct(t10['r'])} and at rank 1 for {pct(t1['r'])}, "
             f"against {pct(t10['pop'])} (top 10) for a popularity table and {100 * t10['chance']:.1f}% by chance. {s['top10_only']} of the {s['top10_hits']} top-10 hits were not in the popularity table's top 10, so its gene-specific evidence adds to the base-rate list. "
             f"For {g10['n']} of {s['genes']} genes ({pct(g10['s'])}) the top 10 held at least one known treatment.")
    why = f"Gene-specific gain {sg(s['gain'])} ({sg(s['jack'])} without one disorder cluster, {sg(s['top2'])} without two) and it beats the popularity table and reaction adjacency."
    cav = [f"It does not rank contraindicated pairs lower than treatments ({s['contra_n']} pairs, p = {s['contra_p']}), so a hit needs its own safety review.",
           "The CDG table comes from the same method refit on every labelled block; that refit was not itself scored (the evidence is the block B result of the frozen ranker).",
           f"Only {s['covered']} of {s['total']} sealed positives were in its library; the others (mostly drugs) cannot be found by it.",
           f"No outcome of its CDG hits is known. In the blinded literature check {cdg_check['e2_hits']} of the gene-specific hits had mechanism-level prior art (the protein's own substrate, cofactor or product) and none had disease-level evidence.",
           f"It ranks the established bypass treatments low in its own lists (mannose for MPI #{LEAD_RANK[('MPI', 'mannose')]}, galactose for PGM1 #{LEAD_RANK[('PGM1', 'galactose')]}, uridine for CAD #{LEAD_RANK[('CAD', 'uridine')]}); the flux model names them."]
    return means, why, cav


def drug_means(key: str) -> tuple[str, str]:
    s = S[key]
    t10, t25 = s["topk"]["10"], s["topk"]["25"]
    near = f"(n = {s['covered']}, block {s['block']})"
    if key == "d2":
        return (f"The true treatment was in its top 10 for {pct(t10['r'])} and in its top 25 for {pct(t25['r'])} {near}, against {pct(t10['pop'])} for a popularity table at the top 10. A list of another gene gives a mean percentile of {s['null']:.3f} against {s['mpr']:.3f} for the right gene "
                f"(gain {sg(s['gain'])}), so most of the skill is a menu of {OM['meta']['menu_d2']} drugs that top nearly every gene's list.",
                f"G4 enrichment passed (top-10 recall {pct(t10['r'])}, chance {100 * t10['chance']:.2f}%); G2 failed (gain {sg(s['gain'])}, {sg(s['jack'])} without one disorder cluster).")
    if key == "d1":
        return (f"Without MATRIX the true treatment was in its top 10 for {pct(t10['r'])} {near}, against {pct(t10['pop'])} for a popularity table. The gene-specific gain is {sg(s['gain'])} but {sg(s['jack'])} once one disorder cluster is left out, "
                f"and it does not beat the popularity table by the gate.",
                f"G4 enrichment passed (top-10 recall {pct(t10['r'])}); G2 failed ({sg(s['jack'])} without one cluster) and it does not beat the popularity table.")
    if key == "matrix":
        return (f"The true treatments of other disorders have a mean percentile of {s['mpr']:.3f} (chance 0.5), but a list of another gene gives {s['null']:.3f}: the gene-specific gain is {sg(s['gain'])}. "
                f"Only {pct(t10['r'])} of them are in its top 10 {near}, while a popularity table gets {pct(t10['pop'])}. Contraindicated drugs rank as high as treatments (p = {s['contra_p']}) and it has no direction of effect.",
                f"G4 enrichment passed (top-25 recall {pct(t25['r'])}); G2 failed (gain {sg(s['gain'])}, {sg(s['jack'])} without one disorder cluster).")
    if key == "targets":
        n_g = OMM["targets"]["n_genes"]
        return (f"When it names an agent, the entry is not a menu entry: its {s['top10_hits']} top-10 hits ({pct(t10['r'])} of {s['covered']} covered treatments, block {s['block']}) were all outside the popularity table's top 10, and a popularity table gets {pct(t10['pop'])}. "
                f"But it is silent for most genes (on CDG it names an agent for {n_g} of {NG} genes; on the sealed block the list held a known treatment for {pct(s['gene']['10']['s'])} of genes), "
                f"its gain does not survive leaving out two disorder clusters ({sg(s['top2'])}) and its mean percentile is {s['mpr']:.3f}.",
                f"G4 enrichment passed (top-10 recall {pct(t10['r'])}); G2 failed ({sg(s['top2'])} without two clusters) and it does not beat the popularity table.")
    if key == "flux":
        return (f"On block A the true treatment was in its top 10 for {pct(t10['r'])} ({t10['n']} of {s['covered']}; chance {100 * t10['chance']:.1f}%); the gene-specific gain is {sg(s['gain'])} and {sg(s['top2'])} without two disorder clusters. "
                "It reproduces the four enzyme bypasses of the CDG truth set (mannose for MPI, galactose for PGM1, fucose for GFUS, uridine for CAD), but that scope was declared after the labels were known.",
                f"G4 failed (top-10 recall {pct(t10['r'])} against {100 * t10['chance']:.1f}% by chance) and G2 failed (gain {sg(s['gain'])}).")
    if key == "accumulation":
        return (f"None of the {s['covered']} covered true treatments of block A was scored (mean percentile exactly {s['mpr']:.3f}). On CDG it names inhibitors of the sodium-glucose cotransporter for G6PC3 and SLC37A4, "
                "which are known positives of the truth set and not new findings.",
                "G4 failed (no true treatment scored) and G2 failed.")
    raise KeyError(key)


def omm_text(key: str, field: str) -> str:
    return OMM[key][field]


METHODS = []


def add_method(key, name, kind, rung, why, means, caveats, label, weight, verdict, tone, page, sealed=None, files=None):
    METHODS.append({"key": key, "name": name, "kind": kind, "rung": rung, "why": why, "means": means, "caveats": caveats, "label": label, "weight": weight, "verdict": verdict, "tone": tone, "page": page,
                    "sealed": sealed, "published": PUB.get(key, []), "files": files or []})


m_n1, w_n1, c_n1 = n1_texts(S["n1"])
add_method("n1", "Nutrient and cofactor ranker", "nutrients", 4, w_n1, m_n1, c_n1, "Best tested here, still a hypothesis for CDG", "Weigh most", S["n1"]["verdict"].capitalize(), "partial", None, S["n1"],
           ["benchmark/results/stack_v2_N1_nutr_primary_sealedB_summary.json", "benchmark/results/stack_v2_N1_nutr_primary_sealedB_pairs.csv", "benchmark/ablation_A/ablation_table.csv", "benchmark/results/litcheck_v3_summary.md"])
LABEL = {"d2": ("Mostly a menu", "Weigh next"), "matrix": ("Mostly a menu, unsigned", "Weigh next"), "d1": ("Mostly a menu, one cluster carries it", "Weigh next"), "targets": ("Rarely speaks, not validated", "Weigh next"),
         "flux": ("No signal on other disorders", "Weigh next, route-backed supplements only"), "accumulation": ("No signal on other disorders", "Weigh least")}
for key in ("d2", "matrix", "d1", "targets", "flux", "accumulation"):
    m, why = drug_means(key)
    assert rung_of(S[key]) == (2 if key in ("flux", "accumulation") else 3), f"the rung of {key} changed: {rung_of(S[key])}"
    add_method(key, OMM[key]["name"], OMM[key]["kind"], rung_of(S[key]), why, m, list(OMM[key]["limits"]), LABEL[key][0], LABEL[key][1], OMM[key]["verdict"], OMM[key]["tone"], key, S[key], list(OMM[key]["files"]))

# TxGNN: the numbers are those of the deck slides on the held-out test (slides txgnn-heldout, txgnn-verdict, txgnn-curated); the refit and its predictions are no longer in the package
add_method("txgnn", "TxGNN (refit on CDG data)", "drugs", 2,
           "Held-out indication AUROC 0.38 (95% CI 0.354 to 0.415) against 0.50 for chance and 0.88 for a popularity table, on 265 held-out diseases.",
           "Our refit of the TxGNN architecture ranked the held-out diseases' true drugs below chance (AUROC 0.384), a popularity table ranked them better for 245 of 265 diseases, and none of 12 curated CDG treatments was in its top 500 of 7,957 drugs. "
           "Its authors report the opposite on their own tests (see the published benchmarks below), and the two tests differ, so the result discards our refit as a CDG tool and says nothing against the authors' model.",
           ["The official pretrained weights could not be downloaded (both documented routes returned sign-in pages), so the architecture was refit on leakage-aware splits of the CDG data.",
            "Our test ranks all 7,957 drugs of each held-out disease (AUROC and average precision); the paper reports AUPRC against eight other methods, none of them a popularity table."],
           "Discarded", "Not used", "Discarded", "weak", None, None,
           ["not in this repository (the refit and its evaluation tables stay in the authors' archive of the earlier stages)"])
for key, label in (("l1000", "Class-level hypotheses only"), ("reversal", "Nominal ranks only"), ("orevid", "Authors' benchmark only")):
    o = OMM[key]
    if key == "orevid":
        n = o["nums"]
        means = (f"No sealed score. The author's own benchmark is favourable (zero-shot Recall@100 0.812 against 0.358 for a popularity baseline) but the same preprint measures the precision of the candidates that its website shows at 4.4% to 12.6% on unseen approvals, "
                 f"and concludes that most of the signal comes from the ranking and from what already works in related diseases. In our rebuild {n['top100']} of the {n['rankable']} rankable positives of the CDG truth set are in its top 100, and its own popularity feature beats the model on {n['pop_better']} of {n['pop_total']} rows.")
        why = f"Not scored on a sealed block. 33-row CDG truth set: {o['glance']['cdg33']}."
    elif key == "l1000":
        means = (f"No sealed score. On the 33-row CDG truth set (descriptive: {o['glance']['cdg33']}). Independent work found that querying one version of the Connectivity Map with signatures derived from the other prioritised the queried compound in 17% of tries, "
                 "so a single compound hit is nominal; the atlas lists class-level results, most of them cytotoxic classes.")
        why = f"Not scored on a sealed block. 33-row CDG truth set: {o['glance']['cdg33']}."
    else:
        means = (f"No sealed score and no compound passes the decoy test in either contrast (best decoy-corrected q {o['nums']['q_ngly1']} for NGLY1 and {o['nums']['q_pmm2']} for PMM2), so the lists are nominal ranks. "
                 f"On the 33-row CDG truth set (descriptive): {o['glance']['cdg33']}.")
        why = f"Not scored on a sealed block. 33-row CDG truth set: {o['glance']['cdg33']}."
    add_method(key, o["name"], o["kind"], 1, why, means, list(o["limits"]), label, "Weigh least", o["verdict"], o["tone"], key, None, list(o["files"]))
add_method("pmm2", "PMM2 chaperone docking", "compounds", 0, "No ranked list: the docking was paused before it was completed and evaluated.",
           "No docking score enters any result, so there is no hit to weigh.", ["AutoDock Vina 1.2.7 was run on active compounds and property-matched decoys, then paused; nothing was scored."], "Nothing to weigh", "No list", "No list", "unscored", None, None,
           ["methods/pmm2_chaperone/README.md"])
add_method("glm101", "GLM101 proteome re-analysis", "compounds", 0, "No ranked list: only the treated against untreated split could be rebuilt and no validated rescue signal was found.",
           "No ranked list comes out of it, so there is no hit to weigh.", ["Only the treated against untreated split of the public proteome could be reconstructed."], "Nothing to weigh", "No list", "No list", "unscored", None, None,
           ["methods/glm101_pass3/README.md"])
for m in METHODS:
    for t in [m["why"], m["means"], m["label"], m["weight"]] + m["caveats"]:
        assert EM_DASH not in t and not re.search(r"\bnan\b", t), f"{m['key']}: an em dash or nan in a text"
KEYS = [m["key"] for m in METHODS]

# ---------------------------------------------------------------------------------------------------------------------------------
# the weighing of the compounds of a gene
# ---------------------------------------------------------------------------------------------------------------------------------
GROUPS = {1: "Weigh most", 2: "Weigh next", 3: "Weigh least", 4: "Evidence against"}
EV_STRENGTH = {"established": 3, "reported": 2, "weak": 1, "symptomatic": 1, "": 0, "against": 0}
TRUTH_EV = {"A": "established", "B": "reported", "C": "weak", "S": "symptomatic", "N": "against", "K": "against"}
SHORT_EV = {"E5": "established", "E4": "reported", "E3": "weak"}
EV_TEXT = {"established": "established or guideline-level evidence in patients", "reported": "reported in patients", "weak": "weak evidence: a disease model, patient cells or one uncontrolled report", "symptomatic": "treats a symptom of the phenotype",
           "against": "evidence against it"}
TIER_NOTE = {"A": "route-backed", "B": "weaker mechanism", "C": "reaction participant", "D": "curated record only", "E": "generic list"}


def norm(s: str) -> str:
    s = str(s).lower().replace("\u03b1", "alpha").replace("\u03b2", "beta")
    s = re.sub(r"[^a-z0-9]+", " ", s).strip()
    s = re.sub(r"^(alpha |beta )?[dl] ", r"\1", s)       # the stereo prefix: D-galactose is galactose
    s = re.sub(r"^(alpha|beta) ", "", s)
    return s


GENES = [g["g"] for g in atlas["genes"]]
GENE_LEADS = {g["g"]: g["leads"] for g in atlas["genes"]}
NUT = {n["item"]: n for n in atlas["nutrients"]}
truth_rows = pd.read_csv(lay.shared / "truth_set.csv", dtype=str).fillna("")
PAIR_CAP = {r["pair"]: r["evidence_cap"] for r in csv.DictReader(open(lay.inputs / "sources" / "pair_notes.csv", newline="", encoding="utf-8")) if r.get("evidence_cap")}   # pairs whose evidence level does not apply to the item itself
TRUTH_BY_GENE: dict[str, list] = {}
for _, tr in truth_rows.iterrows():
    TRUTH_BY_GENE.setdefault(tr["gene"], []).append(tr)

# rows of the other methods by gene
RB: dict[str, dict[str, list]] = {k: {} for k in OMM}
IX = {k: {c[0]: i for i, c in enumerate(OMM[k]["cols"])} for k in OMM}
for k, m in OMM.items():
    for r in m["rows"]:
        RB[k].setdefault(r[IX[k]["gene"]], []).append(r)
MATRIX_MENU = {r[0] for r in OMM["matrix"]["blocks"][0]["rows"]}


class Entry(dict):
    pass


def new_entry(name: str) -> dict:
    return {"names": set(), "mech": False, "part": 0, "n": name, "lead": None, "t": None, "r": None, "sr": None, "ranker": False, "flux": False, "ev": "", "evt": "", "src": [], "menu": 0, "ul": 0, "note": 0}


def set_evidence(e: dict, ev: str, text: str) -> None:
    """Keep the strongest positive evidence; evidence against beats everything."""
    if not ev:
        return
    if ev == "against" or e["ev"] == "against":
        if e["ev"] != "against":
            e["ev"], e["evt"] = ev, text
        return
    if EV_STRENGTH[ev] > EV_STRENGTH[e["ev"]]:
        e["ev"], e["evt"] = ev, text


def build_gene(g: str) -> dict:
    ents: list[dict] = []
    index: dict[str, dict] = {}

    def entry_for(names: list[str], display: str, create: bool = True):
        keys = [norm(n) for n in names if n]
        for k in keys:
            if k in index:
                e = index[k]
                break
        else:
            if not create:
                return None
            e = new_entry(display)
            ents.append(e)
        for k in keys:
            index[k] = e
            e["names"].add(k)
        return e

    generic = []
    generic_leads = []
    for i in GENE_LEADS[g]:
        l = LEADS[i]
        if l["tier"] == "E":
            generic_leads.append(l)
            continue
        e = entry_for([l["item"]] + list(l.get("syn") or []), l["item"])
        lb = str(l.get("listed_by") or "")
        e["part"] = 1 if l.get("act") == "participant" else 0
        e.update({"lead": l["id"], "t": l["tier"], "r": l["rank"], "sr": l["srank"], "ranker": ("release_top" in lb or "specific_top" in lb), "flux": "bypass_model" in lb, "ul": 1 if (NUT.get(l["item"]) or {}).get("safety") else 0})
        if e["ranker"]:
            e["src"].append(["n1", f"tier {l['tier']} ({TIER_NOTE[l['tier']]}), overall #{l['rank']}" + (f", specific #{l['srank']}" if l["srank"] is not None else "")])
        if e["flux"]:
            e["src"].append(["flux", f"route in the model, tier {l['tier']} ({TIER_NOTE[l['tier']]})"])
        t, s = l.get("truth"), l.get("short")
        if t:
            set_evidence(e, TRUTH_EV[t["tier"]], f"Row {t['id']} of the 33-row truth set, tier {t['tier']}: {t['note']}")
        if s:
            ev = "against" if s.get("novelty") == "contradicted" else SHORT_EV.get(s.get("level"), "")
            if s["pair"] in PAIR_CAP:                                # the level of the pair is not the level of this item (see the note on the pair)
                ev = ""
            set_evidence(e, ev, f"Earlier prior-art check, pair {s['pair']}: {str(s['novelty']).replace('_', ' ')}, evidence level {s['level']}")
            if s.get("pnotes"):
                e["note"] = 1
    # rows of the 33-row truth set that are not leads (drugs and other compounds), or that give a lead more evidence
    for tr in TRUTH_BY_GENE.get(g, []):
        names = [x.strip() for x in re.split(r";", tr["intervention"]) if x.strip()] + [x.strip() for x in re.split(r"[;,]", tr["aliases"]) if x.strip()]
        for nm in [x.strip() for x in tr["intervention"].split(";") if x.strip()]:
            hit = entry_for([nm] + names, nm, create=False)
            if hit is None:
                hit = entry_for([nm], nm)
            set_evidence(hit, TRUTH_EV[tr["evidence_tier"]], f"Row {tr['truth_id']} of the 33-row truth set, tier {tr['evidence_tier']}: {tr['notes']}")
    for l in generic_leads:
        hit = entry_for([l["item"]] + list(l.get("syn") or []), l["item"], create=False)
        if hit is None:
            generic.append(l["item"])
        else:
            hit["src"].append(["n1", f"generic base-rate list, overall #{l['rank']}"])
    # the other methods: entries beyond a menu, and every entry of the methods that read the gene's own protein or reaction
    menu_names: list[str] = []
    for key in ("d2", "d1"):
        ix = IX[key]
        for r in RB[key].get(g, []):
            name = r[ix["item"]]
            if r[ix["menu"]]:
                menu_names.append(name)
                continue
            listed = r[ix["listed"]]
            if set(listed) & {"T", "A", "M"}:
                by = ", ".join({"T": "target matcher", "A": "accumulation module", "M": "MATRIX"}[c] for c in listed)
                e = entry_for([name], name)
                e["src"].append([key, f"#{r[ix['rank']]} beyond the menu, also named by the {by}"])
                if set(listed) & {"T", "A"}:                                # the target matcher and the accumulation module tie the entry to the gene's own protein or reaction; MATRIX and the popularity prior do not
                    e["mech"] = True
    for r in RB["targets"].get(g, []):
        ix = IX["targets"]
        e = entry_for([r[ix["item"]]], r[ix["item"]])
        weak_row = str(r[ix["tier"]]).startswith("T3") or r[ix["dir"]] == "no"
        e["src"].append(["targets", f"{r[ix['tier']]}, direction {r[ix['dir']]}, acts on {r[ix['target']] or 'the gene itself'}" + (" (a signed-regulator hypothesis or a wrong-direction action: weighed least)" if weak_row else "")])
        if not weak_row:
            e["mech"] = True
    for r in RB["matrix"].get(g, []):
        ix = IX["matrix"]
        if r[ix["rank"]] <= 5 and r[ix["item"]] not in MATRIX_MENU:
            e = entry_for([r[ix["item"]]], r[ix["item"]])
            e["src"].append(["matrix", f"#{r[ix['rank']]} for {r[ix['label']]}, beyond the menu"])
    for r in RB["accumulation"].get(g, []):
        ix = IX["accumulation"]
        e = entry_for([r[ix["item"]]], r[ix["item"]])
        e["src"].append(["accumulation", f"{r[ix['met']]} piles up; inhibits {r[ix['lever']]}"])
    for r in RB["flux"].get(g, []):
        ix = IX["flux"]
        e = entry_for([r[ix["item"]]], r[ix["item"]])
        if not any(s[0] == "flux" for s in e["src"]):
            e["src"].append(["flux", f"restores {r[ix['restored']]} of {r[ix['blocked']]} lost objectives" if r[ix["blocked"]] else "named by the flux model"])
            e["flux"] = e["flux"] or False
    # menu entries only mark an entry that exists already
    for nm in menu_names:
        e = entry_for([nm], nm, create=False)
        if e is not None and not any(s[0] in ("d1", "d2", "targets", "matrix") for s in e["src"]):   # an entry that a method lists beyond its own menu is not marked by the menu of the other stack
            e["menu"] = 1
    others = []
    for key in ("l1000", "orevid", "reversal"):
        names = []
        for r in RB[key].get(g, []):
            n = r[IX[key]["item"]]
            if n not in names:
                names.append(n)
        if names:
            others.append({"m": key, "n": names[:6], "more": max(0, len(names) - 6)})
    # classify and order
    for e in ents:
        if e["ev"] == "against":
            e["g"] = 4
        elif e["ev"] in ("established", "reported"):
            e["g"] = 1
        elif e["ranker"] and e["t"] in ("A", "B"):
            e["g"] = 1
        elif e["ev"] in ("weak", "symptomatic"):
            e["g"] = 2
        elif e["t"] in ("A", "B") and e["flux"]:
            e["g"] = 2
        elif e["mech"]:
            e["g"] = 2
        else:
            e["g"] = 3
    for e in ents:                                                   # a participant (made in cells, not given as such) is weighed below the supplements that reach it, unless patients show it
        if e["g"] == 1 and e["part"] and e["ev"] not in ("established", "reported"):
            e["g"] = 2
    rung = {m["key"]: m["rung"] for m in METHODS}

    def order(e):
        best = max([rung.get(s[0], 0) for s in e["src"]] or [0])
        return (e["g"], -EV_STRENGTH[e["ev"]], e["t"] or "Z", e["sr"] if e["sr"] is not None else 99, -best, e["r"] if e["r"] is not None else 9999, e["n"].lower())

    ents.sort(key=order)
    out = []
    for e in ents:
        out.append({"n": e["n"], "g": e["g"], "ev": e["ev"], "evt": e["evt"], "src": e["src"], "lead": e["lead"], "t": e["t"], "r": e["r"], "sr": e["sr"], "menu": e["menu"], "ul": e["ul"], "note": e["note"], "part": e["part"]})
    return {"e": out, "generic": generic, "menu": sorted(set(menu_names), key=str.lower), "others": others}


W = {g: build_gene(g) for g in GENES}
for g, w in W.items():
    seen = set()
    for e in w["e"]:
        k = norm(e["n"])
        assert k not in seen, f"{g}: {e['n']} is listed twice"
        seen.add(k)
        assert not (e["menu"] and e["g"] in (1, 2) and e["ev"] not in ("established", "reported", "weak", "symptomatic")), f"{g}: a menu entry {e['n']} sits in group {e['g']} without evidence"
EXAMPLES = ["MPI", "SLC35A2", "G6PC3"]
for g in EXAMPLES:
    assert W[g]["e"], f"the worked example {g} has no entries"
n_by_group = {n: sum(1 for w in W.values() if any(e["g"] == n for e in w["e"])) for n in GROUPS}

# ---------------------------------------------------------------------------------------------------------------------------------
# the two tables and the output
# ---------------------------------------------------------------------------------------------------------------------------------
def yn(x) -> str:
    return "yes" if x else "no"


M_COLS = ["method", "ranks", "rung", "rung_name", "weight", "verdict_of_the_sealed_test", "sealed_block", "covered_true_treatments", "genes", "disorder_clusters", "top10_recall", "top10_recall_ci_low", "top10_recall_ci_high", "popularity_table_top10_recall",
          "top25_recall", "genes_with_a_known_treatment_in_top10", "mean_rank_percentile", "mean_percentile_with_another_genes_list", "gene_specific_gain", "gain_without_one_cluster", "gain_without_two_clusters",
          "gate_enriched", "gate_gene_specific", "gate_beats_baselines", "gate_safety", "published_benchmarks", "what_a_top_hit_means"]
m_rows = []
for m in METHODS:
    s = m["sealed"]
    rn = next(r["name"] for r in RUNGS if r["n"] == m["rung"])
    base = [m["name"], m["kind"], str(m["rung"]), rn, m["weight"], m["verdict"]]
    if s:
        t10, t25 = s["topk"]["10"], s["topk"]["25"]
        vals = [s["block"], str(s["covered"]), str(s["genes"]), str(s["clusters"]), f"{t10['r']:.4f}", f"{t10['lo']:.4f}", f"{t10['hi']:.4f}", f"{t10['pop']:.4f}", f"{t25['r']:.4f}", f"{s['gene']['10']['s']:.4f}", f"{s['mpr']:.4f}", f"{s['null']:.4f}",
                f"{s['gain']:+.4f}", f"{s['jack']:+.4f}", f"{s['top2']:+.4f}", yn(s["gates"]["G4"]), yn(s["gates"]["G2"]), yn(s["gates"]["G3"]), yn(s["gates"]["G5"])]
    else:
        vals = [""] * 19
    pubs = "; ".join(f"{r['who_tested']}: {r['short']}" for r in published if r["method"] == m["key"])
    m_rows.append(base + vals + [pubs, m["means"]])
for r in m_rows:
    assert len(r) == len(M_COLS)
W_COLS = ["gene", "compound", "weight", "evidence", "evidence_note", "tier", "overall_rank", "specific_rank", "named_by", "menu_entry", "upper_intake_level"]


def weight_rows() -> list[list[str]]:
    rows = []
    for g in GENES:
        w = W[g]
        for e in w["e"]:
            rows.append([g, e["n"], GROUPS[e["g"]], e["ev"], e["evt"], e["t"] or "", "" if e["r"] is None else str(e["r"]), "" if e["sr"] is None else str(e["sr"]), "; ".join(f"{s[0]}: {s[1]}" for s in e["src"]),
                         "yes" if e["menu"] else "", "yes" if e["ul"] else ""])
        for n in w["generic"]:
            rows.append([g, n, GROUPS[3], "", "", "E", "", "", "n1: generic base-rate list", "", ""])
        for n in w["menu"]:
            rows.append([g, n, GROUPS[3], "", "", "", "", "", "menu drug of the drug stacks", "yes", ""])
        for o in w["others"]:
            for n in o["n"]:
                rows.append([g, n, GROUPS[3], "", "", "", "", "", f"{o['m']}: listed, method not scored on the sealed test", "", ""])
    return rows


WR = weight_rows()
with open(out_methods_csv, "w", newline="", encoding="utf-8") as f:
    w_ = csv.writer(f, lineterminator="\n")
    w_.writerow(M_COLS)
    w_.writerows(m_rows)
with open(out_weights_csv, "w", newline="", encoding="utf-8") as f:
    w_ = csv.writer(f, lineterminator="\n")
    w_.writerow(W_COLS)
    w_.writerows(WR)
out = {"meta": {"seed": SEED, "ks": list(KS), "genes": NG, "groups": {str(k): v for k, v in GROUPS.items()}, "examples": EXAMPLES, "genes_with_group": {str(k): v for k, v in n_by_group.items()},
                "ev_text": EV_TEXT, "weights_rows": len(WR)},
       "rungs": RUNGS, "methods": METHODS, "published": published, "ablation": ablation, "cdg_check": cdg_check, "weigh": W,
       "table": {"cols": M_COLS, "rows": m_rows}, "wcols": W_COLS}
txt = json.dumps(out, separators=(",", ":"), ensure_ascii=False)
assert EM_DASH not in txt
out_json.parent.mkdir(parents=True, exist_ok=True)
out_json.write_text(txt, encoding="utf-8")
print(json.dumps({"methods": len(METHODS), "published": len(published), "genes": NG, "weights_rows": len(WR), "genes_with_group": n_by_group, "json_kb": round(out_json.stat().st_size / 1e3)}))
