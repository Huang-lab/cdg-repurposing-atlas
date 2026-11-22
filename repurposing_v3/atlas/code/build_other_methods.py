"""Build the data of the "Other methods" tab and its CSV (atlas tool).

usage: python -I build_other_methods.py <root: package folder or build tree> <atlas.json> <out other_methods.json> <out csv>

Every method that was run on the 198 CDG genes and that is not the nutrient ranker gets its top results here, with the evidence of the sealed test or of the 33-row CDG truth set next to them:
the two drug stacks (D2 with MATRIX, D1 without), the target matcher, MATRIX, the accumulation module, the flux bypass model, L1000 signatures, the OREVID ablation and the expression reversal arms.
The numbers in the text are read from the scorer summaries and result tables; the wording describes frozen methods and cites their files.
TxGNN is not shown: it was discarded (worse than chance on its held-out test).
"""
from __future__ import annotations

import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from layout import Layout  # noqa: E402

root, atlas_p, out_json, out_csv = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])
lay = Layout(root)
atlas = json.loads(atlas_p.read_text(encoding="utf-8"))
CDG = [g["g"] for g in atlas["genes"]]
CDGSET = set(CDG)
RES = lay.bench / "results"
OMI = lay.om_inputs


def txt(x) -> str:
    s = "" if x is None else str(x)
    return "" if s.strip() in ("nan", "None", "NaN") else s


def f3(x, signed=False) -> str:
    return f"{x:+.3f}" if signed else f"{x:.3f}"


def f2(x) -> str:
    return f"{x:.2f}"


def pv(p) -> str:
    return f"{p:.2g}" if p >= 0.001 else f"{p:.1e}".replace("e-0", "e-")


def shown(name: str) -> str:
    """Drug names of the libraries are mostly upper case; a name without a digit is written in sentence case (codes and acronyms stay as they are)."""
    n = txt(name).strip()
    return n.capitalize() if len(n) >= 6 and n.isupper() and not any(c.isdigit() for c in n) else n


def jload(p: Path):
    return json.loads(p.read_text(encoding="utf-8"))


def sealed(name: str) -> dict:
    """The numbers of one scorer summary that the page quotes."""
    d = jload(RES / f"{name}_summary.json")
    sk, cov, bl, ct = d["skill"], d["coverage"], d["baselines"], d.get("contraindicated", {})
    tk = {int(k): v["recall"] for k, v in sk["topk"].items()}
    return {"covered": cov["positives_covered"], "total": cov["positives_total"], "genes": sk["n_genes"], "clusters": sk["n_clusters"], "mpr": sk["mpr"], "tk": tk,
            "gain": sk["gain_vs_gene_shuffle_null"], "jack": sk["gain_jackknife_min"], "top2": sk["gain_drop_top2_clusters"], "null": sk["gene_shuffle"]["null_mean"], "shuf_p": sk["gene_shuffle"]["p"],
            "pop_mpr": bl["popularity"]["baseline_mpr"], "pop_p": bl["popularity"]["p_better"], "adj_mpr": bl["adjacency"]["baseline_mpr"], "mrr": sk.get("mrr"),
            "pop_mrr": d.get("secondary", {}).get("popularity", {}).get("baseline_mrr"), "contra_n": ct.get("n_covered"), "contra_p": ct.get("mannwhitney_p"),
            "verdict": d["gate"]["verdict"], "gate": d["gate"]}


def sealed_facts(s: dict, block: str) -> list:
    return [[f"Sealed block {block}", f"{s['covered']} of {s['total']} positives covered, {s['genes']} genes, {s['clusters']} disorder clusters"],
            ["Mean rank percentile (chance 0.5)", f"{f3(s['mpr'])}; the popularity table gets {f3(s['pop_mpr'])}"],
            ["Recall in the top 10 / 25 / 100", f"{s['tk'][10]:.3f} / {s['tk'][25]:.3f} / {s['tk'][100]:.3f}"],
            ["Mean reciprocal rank (the popularity table in brackets)", f"{s['mrr']:.3f} ({s['pop_mrr']:.3f})"],
            ["Gene-specific gain over the gene-shuffle null (the gate asks for 0.02)", f"{f3(s['gain'], True)}; without one disorder cluster {f3(s['jack'], True)}; without the two most influential {f3(s['top2'], True)}"],
            ["Contraindicated pairs", f"{s['contra_n']} covered; Mann-Whitney p = {pv(s['contra_p'])} (a small p means they rank worse than the treatments)"],
            ["Verdict of the scorer", s["verdict"]]]


_SBT = pd.read_csv(OMI / "scoreboard.csv").set_index("method")
SB = {k: _SBT.loc[k] for k in ("target_pharmacology", "l1000_signatures", "transcriptome_reversal", "proteomic_reversal", "matrix_scores", "orevid_ablation", "orevid_panel", "metabolic_bypass", "cofactor_sweep")}


def truth33(key: str, label: str = "33-row CDG truth set (descriptive only)") -> list:
    r = SB[key]
    rank = txt(r["best_positive_rank"])
    s = f"{int(r['positives_in_scope'])} of {int(r['positives_total'])} positives in scope, {int(r['positives_recovered'])} recovered" + (f"; best rank {rank}" if rank else "")
    return [label, s]


def glance(test: str, s: dict | None, cdg33: str, mpr=None, top25=None, gain=None) -> dict:
    """One row of the comparison table: where the numbers come from and what they are."""
    jack = null = None
    if s is not None:
        mpr, top25, gain = s["mpr"], s["tk"][25], s["gain"]
        jack, null = s.get("jack"), s.get("null")
    return {"test": test, "mpr": mpr, "top25": top25, "gain": gain, "jack": jack, "null": null, "cdg33": cdg33}


# ---------------------------------------------------------------------------------------------------------------------------------
# library names, the other methods' score tables
# ---------------------------------------------------------------------------------------------------------------------------------
LD = pd.read_csv(lay.shared / "library_v2/L_drug.csv")
NAME = {i: shown(n) for i, n in zip(LD["intervention_id"], LD["name"])}
LIBUP = {i: str(n).upper() for i, n in zip(LD["intervention_id"], LD["name"])}


def idnum(i: str) -> int:
    m = re.search(r"(\d+)$", str(i))
    return int(m.group(1)) if m else 0


methods = []
csv_rows = []          # method, gene, rank, item, score, direction, stage, detail


def add_csv(method, gene, rank, item, score, direction, stage, detail):
    csv_rows.append([method, gene, rank, item, "" if score is None else score, direction, stage, detail])


# ---------------------------------------------------------------------------------------------------------------------------------
# provenance flags of stack entries: which method lists the pair
# ---------------------------------------------------------------------------------------------------------------------------------
tsc = pd.read_csv(lay.targets / "results/scores_long.csv.gz")
T_LISTED = {(g, i) for g, i in zip(tsc["gene"], tsc["intervention_id"]) if g in CDGSET}
asc = pd.read_csv(lay.accum / "results/scores_long.csv.gz")
A_LISTED = {(g, i) for g, i in zip(asc["gene"], asc["intervention_id"]) if g in CDGSET}
mh = pd.read_csv(lay.matrix / "results/hits.csv").fillna("")
M_TOP = {(g, str(n).upper()) for g, n in zip(mh["gene"], mh["intervention"])}


def stack_block(tag: str, dirname: str, with_matrix: bool):
    d = pd.read_csv(lay.bench / "stack_v2" / dirname / "scores_long.csv.gz")
    d = d[d["gene"].isin(CDGSET)].copy()
    d["comp"] = d.groupby("gene")["score"].rank(method="min", ascending=False).astype(int)
    d["n"] = d["intervention_id"].map(idnum)
    d = d.sort_values(["gene", "score", "n"], ascending=[True, False, True]).groupby("gene").head(10)
    cnt = Counter(d["intervention_id"])
    half = len(CDG) / 2
    menu_ids = {i for i, c in cnt.items() if c >= half}
    rows = []
    for g, comp, i, s in zip(d["gene"], d["comp"], d["intervention_id"], d["score"]):
        listed = ("T" if (g, i) in T_LISTED else "") + ("A" if (g, i) in A_LISTED else "") + ("M" if with_matrix and (g, LIBUP[i]) in M_TOP else "")
        rows.append([g, int(comp), NAME[i], round(float(s), 3), 1 if i in menu_ids else 0, listed])
    menu = [[NAME[i], c, f"{100 * c / len(CDG):.0f}%", 1 if i in menu_ids else 0] for i, c in sorted(cnt.items(), key=lambda kv: (-kv[1], NAME[kv[0]])) if c >= 5]
    beyond = sorted((r for r in rows if not r[4]), key=lambda r: (0 if set(r[5]) & {"T", "A"} else (1 if r[5] else 2), r[0], r[1]))
    return rows, menu, beyond, menu_ids


COLS_STACK = [["gene", "Gene", "gene"], ["rank", "Rank", "num"], ["item", "Drug", "text"], ["score", "Score", "num", 3], ["menu", "Menu", "flag"], ["listed", "Listed by", "listed"]]
COLS_MENU = [["item", "Drug", "text"], ["n", "Genes", "num"], ["share", "Share of 198", "num"], ["menu", "On the menu", "flag"]]
STACK_NOTE = ("Ties share a rank and lists are cut at 10 rows. 'Menu' marks drugs that are in the top 10 of at least half of the 198 genes. "
              "'Listed by' says which method names the pair on its own: T target matcher, A accumulation module, M MATRIX top 20 (matched by name).")

d2_rows, d2_menu, d2_beyond, d2_menu_ids = stack_block("d2", "D2_drug_with_matrix", True)
d1_rows, d1_menu, d1_beyond, d1_menu_ids = stack_block("d1", "D1_drug_without_matrix", False)
s_d2, s_d1 = sealed("stack_v2_D2_drug_with_matrix_sealedB"), sealed("stack_v2_D1_drug_without_matrix_sealedB")
CI_D2 = pd.read_csv(lay.bench / "stack_v2/D2_drug_with_matrix/coefficients.csv").set_index("feature")["coef_standardised"]["prior:contraindicated"]
CI_D1 = pd.read_csv(lay.bench / "stack_v2/D1_drug_without_matrix/coefficients.csv").set_index("feature")["coef_standardised"]["prior:contraindicated"]

methods.append({
    "key": "d2", "name": "Drug ranker with MATRIX", "short": "Stack D2", "kind": "drugs", "tone": "partial", "verdict": s_d2["verdict"].capitalize(),
    "what": ("A logistic stack of the target matcher, the accumulation module, MATRIX, two base-rate priors (popularity and contraindication) and a reaction-adjacency flag, trained on development data "
             "(the development truth plus the 33-row CDG truth set) and frozen (Amendment 2). The lists are the frozen model's scores for the 198 CDG genes."),
    "signal": (f"On sealed block B the covered true treatments of other disorders have a mean rank percentile of {f3(s_d2['mpr'])} (chance 0.5); "
               f"{s_d2['tk'][25] * 100:.0f}% of them ({round(s_d2['tk'][25] * s_d2['covered'])} of {s_d2['covered']}) are in the top 25 of 11,155 drugs."),
    "facts": sealed_facts(s_d2, "B") + [["Recall at rank 1 (chance 0.01%)", f"{s_d2['tk'][1] * 100:.1f}% of the covered pairs"]],
    "reading": (f"The stack ranks the covered true treatments of other disorders far above chance, but almost all of that comes from a fixed menu of drugs that tops every gene's list: ranking by the list of a random other gene gives a mean percentile of {f3(s_d2['null'])}, "
                f"against {f3(s_d2['mpr'])} for the right gene. For CDG genes the top 10 is therefore the same ten or so drugs for nearly every gene, and only a few entries beyond the menu are gene-specific."),
    "limits": ["MATRIX is a trained model, so sealed pairs may have been in its training data (possible train-test leakage).", "The 33-row CDG truth set was part of the stack's development data, so pairs from it are in-sample.",
               f"No direction of effect or dose is read, and the contraindication prior of the stack has almost no weight (standardised {CI_D2:+.3f}); the contraindicated pairs of block B still rank worse than the treatments."],
    "files": ["benchmark/stack_v2/D2_drug_with_matrix/scores_long.csv.gz", "benchmark/stack_v2/config_D2_drug_with_matrix.json", "benchmark/stack_v2/D2_drug_with_matrix/coefficients.csv",
              "benchmark/coordinator_tools/amendment2.md", "benchmark/results/stack_v2_D2_drug_with_matrix_sealedB_summary.md"],
    "cols": COLS_STACK, "rows": d2_rows, "row_note": STACK_NOTE, "top_per_gene": 10, "default_gene": next((r[0] for r in d2_beyond if set(r[5]) & {"T", "A"}), ""), "glance": glance("sealed B", s_d2, "in-sample (part of its development data)"),
    "blocks": [{"title": "The menu: drugs at the top of many CDG gene lists", "note": "Drugs that are in the top 10 of at least 5 genes. The menu is the drugs in the top 10 of at least half of the 198 genes.",
                "cols": COLS_MENU, "rows": d2_menu},
               {"title": "Entries beyond the menu", "note": "Top-10 entries of a gene that are not on the menu, those that a method lists on its own first. Entries with no 'Listed by' mark are the next most popular drugs.", "cols": COLS_STACK, "rows": d2_beyond, "fold": 12}]})

methods.append({
    "key": "d1", "name": "Drug ranker without MATRIX", "short": "Stack D1", "kind": "drugs", "tone": "partial", "verdict": s_d1["verdict"].capitalize(),
    "what": "The same stack as D2 without MATRIX: the target matcher, the accumulation module, the two base-rate priors and the reaction-adjacency flag. The lists are the frozen model's scores for the 198 CDG genes.",
    "signal": f"On sealed block B the mean rank percentile is {f3(s_d1['mpr'])} (chance 0.5); the gene-specific gain is {f3(s_d1['gain'], True)} but {f3(s_d1['jack'], True)} once one disorder cluster is left out.",
    "facts": sealed_facts(s_d1, "B"),
    "reading": (f"Without MATRIX the stack is weaker in raw terms but its gene-specific gain ({f3(s_d1['gain'], True)}) is larger than that of D2; it rests on a few disorders (one cluster carries it: {f3(s_d1['jack'], True)} without it). "
                f"For CDG genes the menu is nearly the same as in D2 ({len(d1_menu_ids & d2_menu_ids)} of {len(d1_menu_ids)} drugs) and the entries beyond it come from the target matcher and the accumulation module."),
    "limits": ["Possible train-test leakage through the drug-target knowledge bases; the 33-row CDG truth set was part of the development data.",
               f"No direction of effect or dose is read, and the contraindication prior of the stack has almost no weight (standardised {CI_D1:+.3f})."],
    "files": ["benchmark/stack_v2/D1_drug_without_matrix/scores_long.csv.gz", "benchmark/stack_v2/config_D1_drug_without_matrix.json", "benchmark/stack_v2/D1_drug_without_matrix/coefficients.csv",
              "benchmark/coordinator_tools/amendment2.md", "benchmark/results/stack_v2_D1_drug_without_matrix_sealedB_summary.md"],
    "cols": COLS_STACK, "rows": d1_rows, "row_note": STACK_NOTE, "top_per_gene": 10, "default_gene": next((r[0] for r in d1_beyond if set(r[5]) & {"T", "A"}), ""), "glance": glance("sealed B", s_d1, "in-sample (part of its development data)"),
    "blocks": [{"title": "The menu: drugs at the top of many CDG gene lists", "note": "Drugs that are in the top 10 of at least 5 genes. The menu is the drugs in the top 10 of at least half of the 198 genes.",
                "cols": COLS_MENU, "rows": d1_menu},
               {"title": "Entries beyond the menu", "note": "Top-10 entries of a gene that are not on the menu.", "cols": COLS_STACK, "rows": d1_beyond, "fold": 12}]})
for m in methods:
    for r in m["rows"]:
        add_csv(m["short"], r[0], r[1], r[2], r[3], "", "", "menu drug" if r[4] else ("listed by " + r[5] if r[5] else "popularity prior only"))

# ---------------------------------------------------------------------------------------------------------------------------------
# target matcher
# ---------------------------------------------------------------------------------------------------------------------------------
hd = pd.read_csv(lay.targets / "results/hits_detailed.csv").fillna("")
cov = pd.read_csv(OMI / "targets_gene_coverage.csv").fillna("")
TIERS = {"T1_direct_single_protein": "T1 protein", "T1c_direct_complex_or_family": "T1c complex or family", "T2_paralog_isozyme": "T2 paralog", "T3_signed_upstream_hypothesis": "T3 regulator"}
t_rows = []
for _, r in hd.sort_values(["gene", "rank_within_gene", "intervention"]).iterrows():
    note = txt(r["mechanism_text"]).replace("SIGNOR edge: ", "")
    ind = txt(r["indications"]).split("; ")[0]
    t_rows.append([r["gene"], int(r["rank_within_gene"]), shown(r["intervention"]), TIERS.get(r["tier"], r["tier"]), r["direction_compatible"], txt(r["target_gene"]), txt(r["action_class"]).replace("_", " "),
                   txt(r["max_clinical_stage"]).replace("_", " "), (note[:140] + ("..." if len(note) > 140 else ""))])
    add_csv("Target matcher", r["gene"], int(r["rank_within_gene"]), shown(r["intervention"]), r["score_value"], r["direction_compatible"], txt(r["max_clinical_stage"]), f"{TIERS.get(r['tier'], r['tier'])}; acts on {txt(r['target_gene'])} ({txt(r['action_class']).replace('_', ' ')}); {note}")
reason = Counter(re.sub(r"[;(].*", "", s).strip() for s in cov["reason_none"])
REASON_TXT = {"no_chemical_matter_found_in_any_source": "No chemical matter in any source", "bioactive_compounds_only": "Potent compounds exist, but no recorded drug action (direction unknown)",
              "annotation_or_screen_claims_only": "Only annotation or screen claims", "row_direction_unresolved_or_blocked": "The direction needed for the gene is unresolved",
              "only_direction_incompatible_agents": "Agents exist but act in the wrong direction"}
cov_rows = [[REASON_TXT.get(k, k), v] for k, v in sorted(reason.items(), key=lambda kv: -kv[1])]
assert sum(r[1] for r in cov_rows) == len(cov) == len(CDG), "the reasons must add up to the 198 CDG genes"
via_paralog = sorted(cov.loc[cov["any_compatible_agent_t1_or_t2"] == "yes", "gene"])
s_t = sealed("targets_sealedA_amended")
n_t_genes = len({r[0] for r in t_rows})
n_yes = sum(1 for r in t_rows if r[4] == "yes")
methods.append({
    "key": "targets", "name": "Target matcher", "short": "Target matcher", "kind": "drugs", "tone": "partial", "verdict": s_t["verdict"].capitalize(),
    "what": ("Lists the drugs and clinical candidates with a recorded action on the gene's protein (T1), on a complex, family or multi-target record that includes it (T1c), on a same-reaction paralog (T2) "
             "or on a signed upstream regulator (T3), and judges whether the recorded action goes the way the gene needs."),
    "signal": f"On sealed block A it has some enrichment (top-10 recall {s_t['tk'][10]:.3f}) but a mean percentile of {f3(s_t['mpr'])}; on CDG it names an agent for {n_t_genes} of 198 genes.",
    "facts": sealed_facts(s_t, "A") + [["Genes of the whole universe with an agent in the library", "284 of 3,395 (results/run_summary.json of the method)"], truth33("target_pharmacology"),
                                     ["CDG genes with any chemical matter", f"{int((cov['chemical_matter'] == 'yes').sum())} of 198; with a recorded drug mechanism: {int((cov['cm_layer_recorded_drug_mechanism'] == 'yes').sum())}"]],
    "reading": (f"The matcher is cautious and nearly silent: it names an agent for {n_t_genes} of 198 CDG genes, and none of the {len(t_rows)} rows is a direction-compatible agent on the deficient protein itself. "
                f"The {n_yes} direction-compatible rows act through a paralog (carglumic acid on CPS1 for CAD) or through a signed upstream regulator, which is hypothesis grade. On the sealed block its gain over the shuffle null disappears when two disorder clusters are left out, and it does not beat a popularity table (mean percentile {f3(s_t['mpr'])} against {f3(s_t['pop_mpr'])})."),
    "limits": ["It cannot name a nutrient, a metal or a bypass substrate: they have no recorded target action on the gene.", "Direction comes from the recorded action type and says nothing about restoring function, tissue exposure or the patient's allele.",
               "Open Targets, DGIdb and ChEMBL are not independent of each other.",
               "The signed-regulator rows (T3) rest on SIGNOR edges, each with the PMID that SIGNOR gives. A reading of the abstracts of the seven papers found that two do not support the kinase that the row names: "
               "PMID 10806197 is about protein kinase A and not protein kinase C (the GFPT1 rows), and PMID 15378030 is about PAK1 and not PKN1 (the PGM1 rows). Those rows were hypothesis grade already. "
               "The likely cause is in the source databases: OmniPath lists PRKCA as the kinase of GFPT1 serine 205 under the first PMID (PhosphoSite lists PRKACA for the same residue), and HGNC gives PAK1 as an alias symbol of PKN1, the second kinase that OmniPath lists for PGM1 under the second PMID."],
    "files": ["methods/targets_v2/results/hits_detailed.csv", "atlas/inputs/other_methods/targets_gene_coverage.csv", "benchmark/results/targets_sealedA_amended_summary.md"],
    "cols": [["gene", "Gene", "gene"], ["rank", "Rank", "num"], ["item", "Agent", "text"], ["tier", "Tier", "text"], ["dir", "Direction", "dir"], ["target", "Acts on", "text"], ["action", "Action", "text"], ["stage", "Stage", "text"], ["note", "Evidence", "text"]],
    "default_gene": next((r[0] for r in t_rows if r[4] == "yes"), ""), "rows": t_rows, "row_note": "Every row of the matcher's CDG output. Direction: yes = the recorded action goes the way the gene needs, no = the opposite way, unresolved = the action type does not say.", "top_per_gene": 50,
    "glance": glance("sealed A", s_t, "0 of 21 in scope"),
    "blocks": [{"title": "Why no gene has a fitting agent on its own protein",
                "note": f"First reason per CDG gene (198 genes). The one gene with a fitting agent, {', '.join(via_paralog)}, has it through a paralog (tier 2).",
                "cols": [["item", "Reason", "text"], ["n", "Genes", "num"]], "rows": cov_rows}]})

# ---------------------------------------------------------------------------------------------------------------------------------
# MATRIX
# ---------------------------------------------------------------------------------------------------------------------------------
m_rows, m_nodes = [], {}
for _, r in mh.sort_values(["gene", "mechanism_label", "rank_within_gene"]).iterrows():
    note = r["evidence_note"]
    pct = re.search(r"score_percentile=([\d.]+)%", note)
    node = re.search(r"best_disease=(MONDO:\d+) (.*?) \(gene-disease", note)
    key = f"{r['gene']}|{r['mechanism_label']}"
    if node:
        m_nodes[key] = f"{node.group(2)} ({node.group(1)})"
    m_rows.append([r["gene"], r["mechanism_label"], int(r["rank_within_gene"]), shown(r["intervention"]), round(float(r["score_value"]), 3), float(pct.group(1)) if pct else None, txt(r["max_clinical_stage"]).replace("_", " ")])
    add_csv("MATRIX", r["gene"], int(r["rank_within_gene"]), shown(r["intervention"]), round(float(r["score_value"]), 3), "unresolved", txt(r["max_clinical_stage"]).replace("_", " "),
            f"{r['mechanism_label']}; disease node used: {m_nodes.get(key, '')}; percentile in the disease list {pct.group(1) + '%' if pct else ''}")
mgenes = {r[0] for r in m_rows}
mcount = Counter()
for g in mgenes:
    for n in {r[3] for r in m_rows if r[0] == g}:
        mcount[n] += 1
m_menu = [[n, c, f"{100 * c / len(mgenes):.0f}%"] for n, c in sorted(mcount.items(), key=lambda kv: (-kv[1], kv[0])) if c >= 0.25 * len(mgenes)]
m_menu_names = {r[0] for r in m_menu}
_first, _seen = [], set()
for r in sorted((r for r in m_rows if r[2] == 1), key=lambda r: (-r[4], r[0], r[1])):
    if (r[0], r[3]) not in _seen:
        _seen.add((r[0], r[3]))
        _first.append(r)
m_top = _first[:20]
m_beyond = [r for r in m_rows if r[3] not in m_menu_names and r[2] <= 5]
_n3 = [r[0].lower() for r in m_menu[:3]]
menu_txt = ", ".join(_n3[:-1]) + " and " + _n3[-1]
_sh = sorted(int(r[2].rstrip("%")) for r in m_menu[:3])
ald = m_nodes.get("ALDOB|ALDOB-CDG", "")
node_txt = f" The disease that MATRIX scores is often not a CDG: ALDOB, for example, uses {ald.split(' (MONDO')[0].lower()}." if ald else ""
nodes_per_gene = Counter(k.split("|")[0] for k in m_nodes)
s_m = sealed("matrix_sealedA_amended")
smoke = (lay.matrix / "results/benchmark_cdg33_smoke_summary.json")
sm = jload(smoke) if smoke.exists() else None
methods.append({
    "key": "matrix", "name": "MATRIX", "short": "MATRIX", "kind": "drugs", "tone": "partial", "verdict": s_m["verdict"].capitalize(),
    "what": "Published drug-disease treatment scores (Every Cure MATRIX, a model on a biomedical knowledge graph). Each CDG gene takes the scores of the diseases that it causes; the table lists the 20 best-scored drugs.",
    "signal": f"On sealed block A the true treatment has a mean rank percentile of {f3(s_m['mpr'])} (chance 0.5), better than the popularity table's {f3(s_m['pop_mpr'])}, but the same drugs rank high for any gene.",
    "facts": sealed_facts(s_m, "A") + [["Shuffling the gene (another gene's list)", f"mean percentile {f3(s_m['null'])}, p = {pv(s_m['shuf_p'])}: no gene-specific information"],
                                     ["33-row CDG truth set, v3 rescoring", (f"{sm['coverage']['positives_covered']} of {sm['coverage']['positives_total']} positives covered, mean percentile {f3(sm['skill']['mpr'])}, none in the top 100; verdict {sm['gate']['verdict']}" if sm else "")],
                                     truth33("matrix_scores", "33-row CDG truth set, first program")],
    "reading": (f"MATRIX ranks the true treatment of other disorders very high, but it does so for any gene: a random other gene's list gives {f3(s_m['null'])} against {f3(s_m['mpr'])}. Its lists are fixed menus of drugs for a disease ({menu_txt} are in the top 20 of {_sh[0]}% to {_sh[-1]}% of the {len(mgenes)} genes with a MATRIX list), "
                f"contraindicated drugs rank as high as treatments, it has no direction of effect and it cannot score nutrients.{node_txt}"),
    "limits": ["Possible train-test leakage: MATRIX is trained on curated treatment pairs, and the public score table leaves out the pairs that it trained on (so known treatments can be missing).", "Unsigned: an inhibitor of a loss-of-function gene scores like an activator.",
               "Research use only (Every Cure)."],
    "files": ["methods/matrix_v2/results/hits.csv", "methods/matrix_v2/README.md", "methods/matrix_v2/LEAKAGE_NOTE.md", "benchmark/results/matrix_sealedA_amended_summary.md"],
    "cols": [["gene", "Gene", "gene"], ["label", "Disorder", "text"], ["rank", "Rank", "num"], ["item", "Drug", "text"], ["score", "Score", "num", 3], ["pct", "Percentile in the disease list (%)", "num", 2], ["stage", "Stage", "text"]],
    "rows": m_rows, "row_note": "Top 20 per gene and disorder label. The score is MATRIX's transformed treatment score (3.0 to 5.1); unsigned.", "top_per_gene": 20, "nodes": m_nodes,
    "glance": glance("sealed A", s_m, "15 of 21 in scope, 0 recovered"),
    "blocks": [{"title": "The menu: drugs in the top 20 of many CDG genes", "note": f"Drugs in the top 20 of at least a quarter of the {len(mgenes)} genes with a MATRIX list.", "cols": [["item", "Drug", "text"], ["n", "Genes", "num"], ["share", "Share", "num"]], "rows": m_menu},
               {"title": "Best first choice per gene", "note": "The rank-1 drug of the 20 genes with the highest scores.", "cols": [["gene", "Gene", "gene"], ["label", "Disorder", "text"], ["rank", "Rank", "num"], ["item", "Drug", "text"], ["score", "Score", "num", 3], ["pct", "Percentile (%)", "num", 2], ["stage", "Stage", "text"]], "rows": m_top},
               {"title": "Drugs beyond the menu in a gene's top 5", "note": "Entries that are not on the menu.", "cols": [["gene", "Gene", "gene"], ["label", "Disorder", "text"], ["rank", "Rank", "num"], ["item", "Drug", "text"], ["score", "Score", "num", 3], ["pct", "Percentile (%)", "num", 2], ["stage", "Stage", "text"]], "rows": m_beyond, "fold": 12}]})

# ---------------------------------------------------------------------------------------------------------------------------------
# accumulation
# ---------------------------------------------------------------------------------------------------------------------------------
ah = pd.read_csv(lay.accum / "results/hits.csv").fillna("")
a_rows = []
for _, r in ah.sort_values(["gene", "rank_within_gene", "intervention"]).iterrows():
    n = r["evidence_note"]
    met = re.search(r"; (.*?) is forced to pile up", n)
    lev = re.search(r"lever (.*?) \((\d+) reaction steps?", n)
    low = re.search(r"lowers the accumulation by ([\d.]+)%", n)
    mech = re.search(r"ChEMBL mechanism: (.*)$", n)
    a_rows.append([r["gene"], int(r["rank_within_gene"]), shown(r["intervention"]), met.group(1) if met else "", (lev.group(1).replace(";", ", ") if lev else ""), f"{low.group(1)}%" if low else "", (mech.group(1) if mech else "")])
    add_csv("Accumulation", r["gene"], int(r["rank_within_gene"]), shown(r["intervention"]), r["score_value"], r["direction_compatible"], txt(r["max_clinical_stage"]),
            f"{a_rows[-1][3]} piles up; inhibits {a_rows[-1][4]}; lowers the pile-up by {a_rows[-1][5]}; {a_rows[-1][6]}")
us = jload(lay.accum / "results/universe_summary.json")
dev_ac = jload(lay.accum / "results/benchmark_dev_declared_class_summary.json")
ac_s = sealed("accumulation_sealedA_amended")
methods.append({
    "key": "accumulation", "name": "Accumulation and levers", "short": "Accumulation", "kind": "drugs", "tone": "weak", "verdict": "Not validated",
    "what": "Finds which metabolite is forced to pile up when a gene is lost (flux balance on the extended Human-GEM) and which drug inhibits a protein that feeds the pile-up.",
    "signal": (f"Reproduces 3 of 25 covered development pairs (nitisinone for HGD; empagliflozin for G6PC3 and SLC37A4, the last two after a truth-motivated patch); "
               f"{us['cdg_genes_with_scored_pairs']} CDG genes carry a scored drug."),
    "facts": [["Development data, declared class", f"{dev_ac['coverage']['positives_covered']} of {dev_ac['coverage']['positives_total']} positives covered, mean percentile {f3(dev_ac['skill']['mpr'])}; the popularity table gets {f3(dev_ac['baselines']['popularity']['baseline_mpr'])}"],
              ["Gene-specific gain", f"{f3(dev_ac['skill']['gain_vs_gene_shuffle_null'], True)}, resting on three pairs; verdict {dev_ac['gate']['verdict']}"],
              ["Sealed block A (exploratory)", f"all covered positives are unscored (mean percentile exactly {f3(ac_s['mpr'])}, no recall), verdict {ac_s['verdict']}"],
              ["Genes screened / accumulating a metabolite / with a scored drug", f"{us['genes_screened']} / {us['genes_with_accumulation']} / {us['genes_with_beneficial_lever_and_drug_strict']}; of {us['cdg_genes_screened']} CDG genes: {us['cdg_genes_with_accumulation']} / {us['cdg_genes_with_scored_pairs']}"]],
    "reading": ("The module reaches very few genes. For CDG it names the sodium-glucose cotransporter (SGLT) inhibitors for G6PC3 and SLC37A4, where 1,5-anhydroglucitol-6-phosphate piles up; "
               "these are two rows of the 33-row CDG truth set (empagliflozin for G6PC3 and SLC37A4), so the recovery is a known positive and not a new finding, and the module attributes the uptake of 1,5-anhydroglucitol to the SGLT family after those rows were known."),
    "limits": ["A flux-balance hypothesis on a lumped model with declared forced inputs and no kinetics; paralogs are assumed expressed.", "The score is a tie between all inhibitors of the same transporter family."],
    "files": ["methods/accumulation_v2/results/hits.csv", "methods/accumulation_v2/results/levers.csv", "methods/accumulation_v2/README.md"],
    "cols": [["gene", "Gene", "gene"], ["rank", "Rank", "num"], ["item", "Drug", "text"], ["met", "Metabolite that piles up", "text"], ["lever", "Protein it inhibits", "text"], ["low", "Pile-up lowered by", "num"], ["mech", "ChEMBL mechanism", "text"]],
    "rows": a_rows, "row_note": "Every row of the module's CDG output (all drugs of one transporter family tie).", "top_per_gene": 50, "blocks": [],
    "nums": {"screened": us["genes_screened"], "accumulating": us["genes_with_accumulation"], "scored": us["genes_with_beneficial_lever_and_drug_strict"], "cdg_screened": us["cdg_genes_screened"],
             "cdg_accumulating": us["cdg_genes_with_accumulation"], "cdg_scored": us["cdg_genes_with_scored_pairs"]},
    "glance": glance("sealed A (exploratory)", ac_s, "2 reproduced (G6PC3 and SLC37A4 with empagliflozin)")})

# ---------------------------------------------------------------------------------------------------------------------------------
# flux bypass
# ---------------------------------------------------------------------------------------------------------------------------------
fh = pd.read_csv(lay.flux_hits).fillna("")
lead_by = {}
LEAD = {ld["id"]: ld for ld in atlas["leads"]}
for ld in atlas["leads"]:
    for nm in [ld["item"]] + list(ld.get("syn") or []):
        lead_by.setdefault((ld["g"], nm.lower()), ld["id"])
f_rows = []
for _, r in fh.sort_values(["gene", "rank_within_gene", "intervention"]).iterrows():
    n = r["evidence_note"]
    blocked = re.search(r"(\d+) blocked objective", n)
    fr = re.search(r"restored fraction per objective: (.*?);\s*(?:true bypass|end-product|$)", n + ";")
    restored = 0
    if fr:
        for part in fr.group(1).split(";"):
            if ":" in part:
                try:
                    restored += float(part.rsplit(":", 1)[1]) >= 0.5
                except ValueError:
                    pass
    up = re.search(r"uptake route (\w+)", n)
    kind = "true bypass" if "true bypass" in n else ("end product" if "end-product" in n else "")
    lid = lead_by.get((r["gene"], str(r["intervention"]).lower()))
    atlas_state = None if lid is None else (2 if LEAD[lid]["svg"] is not None else 1)       # 2: a pathway map in the atlas, 1: a lead without a map
    f_rows.append([r["gene"], int(r["rank_within_gene"]), shown(r["intervention"]), int(blocked.group(1)) if blocked else None, int(restored), kind, (up.group(1).replace("_", " ") if up else ""), atlas_state])
    add_csv("Flux bypass", r["gene"], int(r["rank_within_gene"]), shown(r["intervention"]), r["score_value"], r["direction_compatible"], txt(r["max_clinical_stage"]),
            f"{f_rows[-1][3]} objectives lost, {f_rows[-1][4]} restored; {kind}; uptake route {f_rows[-1][6]}")
s_f = sealed("metabolic_v2_sealedA_amended")
methods.append({
    "key": "flux", "name": "Flux bypass", "short": "Flux bypass", "kind": "nutrients", "tone": "weak", "verdict": s_f["verdict"].capitalize(),
    "what": "Knocks out each gene in the extended Human-GEM, finds which of 88 objectives (glycosylation precursors, glycan products, nucleotides, lipids, biomass) fall to at most 5 percent, and tests which single supplement restores them.",
    "signal": (f"Reproduces the four enzyme bypasses of the CDG truth set (mannose for MPI, galactose for PGM1, fucose for GFUS, uridine for CAD), but on the sealed test its gene-specific gain is small "
               f"({f3(s_f['gain'], True)}) and vanishes without two disorder clusters ({f3(s_f['top2'], True)})."),
    "facts": sealed_facts(s_f, "A") + [truth33("metabolic_bypass")],
    "reading": "The model reproduces enzyme bypasses that the annotation sweep of the nutrient ranker cannot see, and it is the source of the bypass leads of the atlas (a pathway map is drawn there where a route was found). On other disorders its gain over the shuffle null vanishes when two clusters are left out, so it is textbook logic encoded in a model, not a validated predictor.",
    "limits": ["No kinetics, transporter saturation, dose, tissue exposure or toxicity; the uptake is capped at 15 times the objective flux; the knockout is strict (isozymes do not buffer).", "In the first program the scope of the model was declared after the truth labels were known, so its recall of 4 of 5 rows shows coverage and not skill (README of the first program, kept in the archive).",
               "GFUS with fucose is reached through a gap-filled uptake step, not a known transporter."],
    "files": ["methods/metabolic_v2/results/hits.csv", "benchmark/results/metabolic_v2_sealedA_amended_summary.md", "README.md"],
    "cols": [["gene", "Gene", "gene"], ["rank", "Rank", "num"], ["item", "Supplement", "text"], ["blocked", "Objectives lost", "num"], ["restored", "Restored", "num"], ["kind", "Kind", "text"], ["uptake", "Uptake route", "text"], ["lead", "Atlas", "lead"]],
    "rows": f_rows, "row_note": ("Every row of the flux model's CDG output. 'Restored' counts objectives restored to at least half of wild type. "
                 "Uptake route, best first: known transporter (a transporter gene is listed), genefree route (Human-GEM moves the compound without a listed gene), "
                 "gapfilled (the model adds an uptake step; flagged and ranked lower on ties)."), "top_per_gene": 50, "blocks": [],
    "glance": glance("sealed A", s_f, f"{int(SB['metabolic_bypass']['positives_recovered'])} of {int(SB['metabolic_bypass']['positives_in_scope'])} in scope recovered")})

# ---------------------------------------------------------------------------------------------------------------------------------
# L1000
# ---------------------------------------------------------------------------------------------------------------------------------
lh = pd.read_csv(OMI / "l1000_hits_extended.csv.gz").fillna("")
ln = jload(OMI / "l1000_summary_numbers.json")
_cal = pd.read_csv(OMI / "l1000_calibration_hdaci.csv")
_cal = _cal[_cal["universe"] == "primary"].set_index("metric")
cal, cal_note = _cal["value"], _cal["note"]
TIER_ORDER = {"1_supported_clinical": 1, "2_supported_tool": 2, "2_nominal_clinical": 2, "3_nominal_tool": 3, "B3_decoy_supported_flagged": 4, "B4_class_supported_only": 5}
TIER_TXT = {"1_supported_clinical": "1 clinical, supported", "2_supported_tool": "2 tool, supported", "2_nominal_clinical": "2 clinical, nominal", "3_nominal_tool": "3 tool, nominal",
            "B3_decoy_supported_flagged": "B3 reversal, decoy-supported, flagged", "B4_class_supported_only": "B4 reversal, class-supported"}
lh["z"] = pd.to_numeric(lh["z"], errors="coerce")
sel = lh[lh["tier"].isin(TIER_ORDER)].copy()
sel["to"] = sel["tier"].map(TIER_ORDER)
sel = sel.sort_values(["gene", "to", "z", "intervention"], ascending=[True, True, False, True])
l_rows = []
for _, r in sel.iterrows():
    arm = "raises the transcript" if r["arm"] == "A_up" else "reverses the knockdown signature"
    l_rows.append([r["gene"], arm, shown(r["intervention"]), round(float(r["z"]), 2), TIER_TXT[r["tier"]], txt(r["max_clinical_stage"]).replace("_", " "), txt(r["moa"]), int(r["n_cell"])])
    add_csv("L1000", r["gene"], "", shown(r["intervention"]), round(float(r["z"]), 2), "yes" if r["arm"] == "A_up" else "unresolved", txt(r["max_clinical_stage"]), f"{arm}; tier {TIER_TXT[r['tier']]}; moa {txt(r['moa'])}; {int(r['n_cell'])} cell lines")
cl = pd.read_csv(OMI / "l1000_class_hits_armA.csv")
up_all = lh[lh["arm"] == "A_up"]
l_cls = []
for c, sub in cl.groupby("class"):
    sub = sub.sort_values(["mean_z", "cdg_gene"], ascending=[False, True])
    comp = up_all[up_all["classes"].astype(str).str.split("|").apply(lambda L: c in L)]
    cyto = bool(len(comp)) and float((comp["cytotoxic"].astype(str) == "True").mean()) >= 0.5
    l_cls.append([c, sub["cdg_gene"].nunique(), ", ".join(f"{g} ({z:.1f})" for g, z in zip(sub["cdg_gene"].head(5), sub["mean_z"].head(5))), "cytotoxic" if cyto else ""])
l_cls.sort(key=lambda x: (-x[1], x[0]))
_names = {(r[0], r[2]) for r in l_cls}
l_cls = [r for r in l_cls if not (":" in r[0] and (r[0].split(":")[0], r[2]) in _names)][:14]
noncyto = [r[0] for r in l_cls if not r[3] and not r[0].startswith("HDAC inhibitor:")][:3]
n_cov = ln["in_L1000_gene_space"]
hdac_cdg = re.search(r"(\d+) of (\d+); random 149-gene sets reach this count with p=([\d.]+)", str(cal_note["fraction_of_CDG_covered_genes_q_up<0.05"]))
methods.append({
    "key": "l1000", "name": "Cell-line signatures (L1000)", "short": "L1000", "kind": "compounds", "tone": "unscored", "verdict": "Not scored on the sealed test",
    "what": "Reads the LINCS L1000 consensus signatures of chemical compounds, CRISPR knockouts and shRNA knockdowns: which compounds raise the transcript of a deficient CDG gene (arm A) and which reverse the signature of the gene's knockdown (arm B).",
    "signal": (f"Gives class-level hypotheses: most of the classes that raise several CDG genes are cytotoxic; the non-cytotoxic ones include {', '.join(noncyto[:2])} and {noncyto[2]}. "
               f"{ln['A_up_tier1_2_pairs']} compound-gene pairs are class-supported or replicated drug-like candidates (supported tiers 1 and 2) on {len(ln['A_up_tier1_2_genes'])} genes."),
    "facts": [["Gene coverage", f"{n_cov} of {ln['n_genes']} CDG genes are in the L1000 gene space; {len(ln['not_in_space'])} cannot be assessed"],
              ["Hits", f"{ln['hits_rows']:,} rows: {ln['hits_by_arm']['A_up']} raise the transcript, {ln['hits_by_arm']['A_down']} lower it (wrong direction), {ln['hits_by_arm']['B_reversal']:,} reverse a knockdown signature; {ln['A_up_flagged_fraction'] * 100:.0f}% of the up-regulators carry a flag"],
              ["HDAC inhibitor class as a calibration", f"raises {hdac_cdg.group(1)} of {hdac_cdg.group(2)} covered CDG genes ({float(cal['fraction_of_CDG_covered_genes_q_up<0.05']) * 100:.0f}%) and {float(cal['fraction_of_all_genes_q_up<0.05']) * 100:.0f}% of all genes; random gene sets of the same size reach the CDG count with p = {hdac_cdg.group(3)}"],
              truth33("l1000_signatures")],
    "reading": "L1000 does not rank by gene-specific treatment evidence; it shows which compound classes move a gene's transcript in cancer cell lines. HDAC inhibitors raise about a third of the covered CDG genes, but they raise about a third of all genes too, so this is a property of the class and not of CDG. Raising a transcript helps only an allele that keeps some function.",
    "limits": ["Cancer and immortalised cell lines, transcript level only, not patient-derived.", "A single compound hit is nominal: there is no valid per-pair false discovery rate; class-level results use a false discovery rate.", "Many compounds are cytotoxic or inducers of the unfolded protein response; they are flagged, and the flagged ones of the raising arm are left out here."],
    "files": ["atlas/inputs/other_methods/l1000_hits_extended.csv.gz", "atlas/inputs/other_methods/l1000_class_hits_armA.csv", "atlas/inputs/other_methods/l1000_summary_numbers.json"],
    "cols": [["gene", "Gene", "gene"], ["arm", "What it does", "text"], ["item", "Compound", "text"], ["z", "z", "num", 2], ["tier", "Tier", "text"], ["stage", "Stage", "text"], ["moa", "Mechanism class", "text"], ["ncell", "Cell lines", "num"]],
    "rows": l_rows, "top_per_gene": 50,
    "row_note": (f"Only the supported tiers are listed: tiers 1 to 3 of the arm that raises a transcript, and B3 and B4 of the reversal arm ({len(l_rows)} of {ln['hits_rows']:,} rows). "
                 "Tier: clinical = annotated as approved or in phase 1 to 3 and not cytotoxic; tool = a screening or preclinical compound; supported = its class is enriched (false discovery rate below 0.05, mean z at least 2) or its effect replicated; "
                 "nominal = neither; B3 compounds are flagged but supported by the decoys. The other flagged rows, the wrong-direction rows and the nominal top-25 rows of the reversal arm are in the method's own table and are not listed."),
    "blocks": [{"title": "Compound classes that raise the transcript of several CDG genes", "note": "Arm A class results with a false discovery rate below 0.05 and a mean z of at least 2; the genes with the largest mean z (in brackets) are named. 'cytotoxic': at least half of the class's compounds in the table are flagged cytotoxic, so the transcript change may be a stress response.",
                "cols": [["item", "Class", "text"], ["n", "Genes", "num"], ["genes", "Examples (mean z)", "text"], ["flag", "Flag", "flag"]], "rows": l_cls}],
    "glance": glance("not scored", None, f"{int(SB['l1000_signatures']['positives_in_scope'])} in scope, {int(SB['l1000_signatures']['positives_recovered'])} recovered")})

# ---------------------------------------------------------------------------------------------------------------------------------
# OREVID
# ---------------------------------------------------------------------------------------------------------------------------------
oa = pd.read_csv(OMI / "orevid_ablation_hits.csv.gz").fillna("")
op = pd.read_csv(OMI / "orevid_panel_hits.csv").fillna("")
o_rows = []
for _, r in oa[oa["rank_within_gene"] <= 5].sort_values(["gene", "rank_within_gene"]).iterrows():
    o_rows.append([r["gene"], "rebuilt, ablated", int(r["rank_within_gene"]), shown(r["intervention"]), round(float(r["score_value"]), 2)])
    add_csv("OREVID", r["gene"], int(r["rank_within_gene"]), shown(r["intervention"]), round(float(r["score_value"]), 2), "unresolved", txt(r["max_clinical_stage"]), "rebuilt ablated variant (extra_no_ctd), not the production model")
for _, r in op.sort_values(["gene", "rank_within_gene"]).iterrows():
    o_rows.append([r["gene"], "shipped panel", int(r["rank_within_gene"]), shown(r["intervention"]), None])
    add_csv("OREVID", r["gene"], int(r["rank_within_gene"]), shown(r["intervention"]), "", "unresolved", txt(r["max_clinical_stage"]), "shipped evidence-filtered panel (display order)")
_osum = (OMI / "orevid_full_summary.md").read_text(encoding="utf-8")
_o1 = re.search(r"Rank-based recall of the (\d+) rankable positives is (\d+) of \d+ at K = [\d, and]+; best rank ([\d,]+) of ([\d,]+) \((.*?)\), the others ([\d,]+) to ([\d,]+)", _osum)
_o2 = re.search(r"ranks the truth drug better than the model on (\d+) of (\d+) rows", _osum)
assert _o1 and _o2, "orevid_full_summary.md changed: the numbers of the OREVID facts could not be read"
O_NUMS = {"rankable": int(_o1.group(1)), "top100": int(_o1.group(2)), "best_rank": _o1.group(3), "eligible": _o1.group(4), "best_what": _o1.group(5), "others": f"{_o1.group(6)} to {_o1.group(7)}", "pop_better": int(_o2.group(1)), "pop_total": int(_o2.group(2))}
o_top = oa.sort_values(["score_value", "gene"], ascending=[False, True]).head(20)
o_top_rows = [[r["gene"], "rebuilt, ablated", int(r["rank_within_gene"]), shown(r["intervention"]), round(float(r["score_value"]), 2)] for _, r in o_top.iterrows()]
methods.append({
    "key": "orevid", "name": "OREVID (ablated rebuild)", "short": "OREVID", "kind": "drugs", "tone": "unscored", "verdict": "Not scored on the sealed test",
    "what": "A knowledge-graph drug ranker (single-author preprint) rebuilt from public inputs without its QTL-direction and Orphanet-gene paths, plus the evidence-filtered panel that its website shows for 23 CDG genes.",
    "signal": f"None of the {O_NUMS['rankable']} rankable positives of the CDG truth set is in its top 100 (best rank {O_NUMS['best_rank']} of {O_NUMS['eligible']}).",
    "nums": O_NUMS,
    "facts": [["33-row CDG truth set, rebuilt variant", f"{O_NUMS['top100']} of the {O_NUMS['rankable']} rankable positives in the top 1, 3, 5, 10, 20, 50 or 100; best rank {O_NUMS['best_rank']} of {O_NUMS['eligible']} ({O_NUMS['best_what']}), the others {O_NUMS['others']}"],
              ["Its own popularity feature", f"ranks the truth drug better than the model on {O_NUMS['pop_better']} of {O_NUMS['pop_total']} rows"], truth33("orevid_ablation"),
              ["Rows listed here", f"the rebuild's table has {len(oa):,} rows for {oa['gene'].nunique()} genes; its top 5 per gene ({sum(1 for r in o_rows if r[1] == 'rebuilt, ablated')} rows) are listed, with the {len(op)} rows of the shipped panel for {op['gene'].nunique()} genes"]],
    "reading": (f"The rebuilt OREVID proposes generic seizure, steroid and chorea drugs for CDG nodes (the same top drugs recur across genes), and its own popularity feature ranks the truth drug better than the model on all {O_NUMS['pop_total']} rankable rows. "
                "It cannot propose mannose or govorestat (they are not in the candidate set)."),
    "limits": ["An ablated variant, not the production model; the panel rows are what the shipped panel displays and have no score.", "Direction is at most partial: the rebuild has no QTL-direction path, and the scoreboard of the first program marks OREVID as partly direction-aware.",
               "Same code and data release as the author, so a reproduction and not an independent validation."],
    "files": ["atlas/inputs/other_methods/orevid_ablation_hits.csv.gz", "atlas/inputs/other_methods/orevid_panel_hits.csv", "atlas/inputs/other_methods/orevid_full_summary.md"],
    "cols": [["gene", "Gene", "gene"], ["variant", "Source", "text"], ["rank", "Rank", "num"], ["item", "Drug", "text"], ["score", "Specificity score", "num", 2]],
    "rows": o_rows, "row_note": "The top 5 per gene of the rebuilt variant and every row of the shipped panel.", "top_per_gene": 5,
    "glance": glance("not scored", None, f"{int(SB['orevid_ablation']['positives_in_scope'])} in scope, {int(SB['orevid_ablation']['positives_recovered'])} recovered"),
    "blocks": [{"title": "The 20 highest-scored pairs of the rebuilt variant", "note": "", "cols": [["gene", "Gene", "gene"], ["variant", "Source", "text"], ["rank", "Rank", "num"], ["item", "Drug", "text"], ["score", "Specificity score", "num", 2]], "rows": o_top_rows}]})

# ---------------------------------------------------------------------------------------------------------------------------------
# expression reversal
# ---------------------------------------------------------------------------------------------------------------------------------
tr = pd.read_csv(OMI / "transcriptome_reversal_hits.csv").fillna("")
pr = pd.read_csv(OMI / "proteomic_reversal_hits.csv").fillna("")
r_rows = []
for df, label in ((tr, "NGLY1 transcriptome (GSE197454, 3 vs 3 donors)"), (pr, "PMM2 proteome (PXD044647, 3 vs 2 lines, exploratory tier)")):
    for _, r in df[df["rank_within_gene"] <= 10].sort_values(["gene", "rank_within_gene"]).iterrows():
        r_rows.append([r["gene"], label, int(r["rank_within_gene"]), shown(r["intervention"]), round(float(r["score_value"]), 2), txt(r["max_clinical_stage"]).replace("_", " ")])
        add_csv("Expression reversal", r["gene"], int(r["rank_within_gene"]), shown(r["intervention"]), round(float(r["score_value"]), 2), "unresolved", txt(r["max_clinical_stage"]), label)
q_t = re.search(r"best q ([\d.]+)", tr["caveats"].iloc[0])
q_p = re.search(r"best q ([\d.]+)", pr["caveats"].iloc[0])
methods.append({
    "key": "reversal", "name": "Expression reversal (transcriptome and proteome)", "short": "Expression reversal", "kind": "compounds", "tone": "unscored", "verdict": "Not scored on the sealed test",
    "what": ("Ranks L1000 compounds by how well their signature reverses the expression change of patient cells against controls: the NGLY1 transcriptome (the only transcriptome contrast that passed the frozen gate) "
             "and the PMM2 proteome (it passes only the exploratory tier)."),
    "signal": "No compound passes the decoy test in either contrast, so the lists are nominal ranks.",
    "facts": [["NGLY1 contrast", f"3 vs 3 donors; best decoy-corrected q {q_t.group(1) if q_t else ''} (no compound at q 0.10 or below); the signature is sex-confounded (20.5% of gate genes on chromosome X)"],
              ["PMM2 proteome contrast", f"3 vs 2 lines, only the exploratory tier passes, sex unverified; best q {q_p.group(1) if q_p else ''}"], truth33("transcriptome_reversal", "33-row CDG truth set, transcriptome arm"), truth33("proteomic_reversal", "33-row CDG truth set, proteomic arm")],
    "reading": "Included for completeness. The top compounds are mostly unannotated screening compounds, and reversing a cancer-cell-line signature is not rescue of glycosylation. Neither contrast gives a hit that survives the decoy test.",
    "limits": ["One contrast per gene; patient cells against controls with few units.", "L1000 signatures come mostly from cancer lines."],
    "files": ["atlas/inputs/other_methods/transcriptome_reversal_hits.csv", "atlas/inputs/other_methods/proteomic_reversal_hits.csv"],
    "cols": [["gene", "Gene", "gene"], ["contrast", "Contrast", "text"], ["rank", "Rank", "num"], ["item", "Compound", "text"], ["score", "Specificity z", "num", 2], ["stage", "Stage", "text"]],
    "rows": r_rows, "row_note": "The top 10 of each contrast (50 are in the method's table).", "top_per_gene": 20, "blocks": [], "nums": {"q_ngly1": q_t.group(1) if q_t else "", "q_pmm2": q_p.group(1) if q_p else ""},
    "glance": glance("not scored", None, f"{int(SB['transcriptome_reversal']['positives_in_scope']) + int(SB['proteomic_reversal']['positives_in_scope'])} in scope, {int(SB['transcriptome_reversal']['positives_recovered']) + int(SB['proteomic_reversal']['positives_recovered'])} recovered")})

# ---------------------------------------------------------------------------------------------------------------------------------
# overview
# ---------------------------------------------------------------------------------------------------------------------------------
# ---------------------------------------------------------------------------------------------------------------------------
# sources of every method: ids of atlas/inputs/sources/references.csv (build_references.py and the tests check that each id exists)
#   own      what this programme built or reran, as a sentence
#   origin   the paper, repository or dataset that defines the method or its data
#   data     the databases and datasets that the method reads
#   context  related evidence
# ---------------------------------------------------------------------------------------------------------------------------
PRIOR_LABELS = ["genereviews", "treatable_id_2021", "chembl"]
SOURCES = {
    "d2": {"own": "Built in this programme: a logistic stack of the target matcher, the accumulation module and MATRIX with two base-rate priors, frozen before sealed block B was opened. Its inputs are described on the pages of those three methods.",
           "origin": ["matrix_platform", "matrix_repo", "matrix_scores"], "data": PRIOR_LABELS + ["matrix_lists"], "context": ["medic_nar"]},
    "d1": {"own": "Built in this programme: the same stack without MATRIX, frozen before sealed block B was opened. Its inputs are described on the pages of the target matcher and the accumulation module.",
           "origin": [], "data": PRIOR_LABELS, "context": []},
    "targets": {"own": "Rerun in this programme: the first programme's direction-aware matcher with its rules unchanged, on the 3,395 genes of the sealed-test universe.",
                "origin": [], "data": ["chembl", "open_targets", "dgidb", "omnipath", "signor", "uniprot", "pubchem", "pharos"], "context": []},
    "matrix": {"own": "The published scores are used as they are, with no retraining and no tuning; the mapping from a CDG gene to its disease nodes and from a MATRIX drug to the library is this programme's.",
               "origin": ["matrix_platform", "matrix_repo", "matrix_scores"], "data": ["matrix_lists", "orphadata", "mondo", "monarch", "chebi"], "context": ["medic_nar", "matrix_lancet_haematol"]},
    "accumulation": {"own": "Built in this programme: a forced-accumulation analysis on the extended Human-GEM, with the inhibitor-like drug mechanisms of ChEMBL.",
                     "origin": ["human_gem", "cobrapy", "highs", "libsbml"], "data": ["chembl", "human_gem", "human_gem_repo"], "context": ["veiga_da_cunha_2019", "wortmann_2020"]},
    "flux": {"own": "Built in this programme on the extended Human-GEM (Human-GEM v2.1.1 with a patch of 1,407 rows written by rules and curated additions).",
             "origin": ["fba_orth2010", "human_gem", "human_gem_repo", "cobrapy", "highs", "libsbml"], "data": ["uniprot", "hgnc", "rhea", "ncbi_eutils"], "context": ["veiga_da_cunha_2019"]},
    "l1000": {"own": "Analysis in this programme's first phase of the published consensus signatures; not scored on the sealed test.",
              "origin": ["lincs_l1000", "sigcom_lincs"], "data": ["enrichr_2021", "drug_repurposing_hub", "clue_lincs"], "context": []},
    "orevid": {"own": "Rebuilt in this programme from public inputs as the ablated variant (feature set extra_no_ctd) of the author's v1.3.0 release, without the QTL direction path and without the Orphanet gene path; the production model has both and was not run, so the lists are not the author's. The data sources are those that the OREVID README lists.",
               "origin": ["orevid_preprint", "orevid_software", "orevid_site"], "data": ["primekg_paper", "open_targets", "string_db", "pubtator3", "ctd", "hgnc", "mondo", "hpo", "fda_orange_purple", "ema_medicines"], "context": []},
    "reversal": {"own": "Scoring in this programme's first phase of the L1000 consensus signatures against the expression change of patient cells; not scored on the sealed test.",
                 "origin": ["lincs_l1000", "sigcom_lincs"], "data": ["geo_gse197454", "pride_pxd044647", "geo", "pride", "drug_repurposing_hub", "clue_lincs", "chembl"], "context": ["omics_manole_2023", "omics_radenkovic_2024"]},
}
for m in methods:
    m["sources"] = SOURCES[m["key"]]


def top_names(rows, ii, n):
    out = []
    for r in rows:
        if r[ii] not in out:
            out.append(r[ii])
        if len(out) == n:
            break
    return out


def highlights(m: dict) -> list:
    """A few lines with the top results of a method, for its card on the overview (all of them are on the method's page)."""
    k, rows = m["key"], m["rows"]
    if k in ("d1", "d2"):
        menu = [r for r in m["blocks"][0]["rows"] if r[3] == 1]
        h = [f"The menu (top 10 of at least half of the genes): {', '.join(r[0].lower() for r in menu[:5])} and {len(menu) - 5} more."]
        named = {}
        for r in m["blocks"][1]["rows"]:
            if set(r[5]) & {"T", "A"}:
                named.setdefault(r[0], []).append(r[2].lower())
        if named:
            h.append("Beyond the menu, named by a method: " + "; ".join(f"{g}: {', '.join(v[:3])}" for g, v in list(named.items())[:3]) + ".")
        return h
    if k == "targets":
        fit, direct = {}, [r for r in rows if r[3].startswith("T1")]
        assert all(r[4] != "yes" for r in direct), "a direct agent with a fitting direction would change this sentence"
        for r in rows:
            if r[4] == "yes":
                fit.setdefault(r[0], []).append(r[2].lower())
        return ["Direction fits: " + "; ".join(f"{g}: {', '.join(v)}" for g, v in fit.items()) + ".", f"{len(direct)} agents act on the protein itself or on a complex or family that contains it, none in a fitting direction."]
    if k == "matrix":
        return ["Most frequent in the top 20: " + ", ".join(f"{r[0].lower()} ({r[2]} of the genes)" for r in m["blocks"][0]["rows"][:3]) + ".",
                "Highest first choices: " + "; ".join(f"{r[0]}: {r[3].lower()}" for r in m["blocks"][1]["rows"][:3]) + "."]
    if k == "accumulation":
        g = sorted({r[0] for r in rows})
        return [f"{' and '.join(g)}: {len([r for r in rows if r[0] == g[0]])} sodium-glucose cotransporter inhibitors each, for example {', '.join(x.lower() for x in top_names(rows, 2, 3))}."]
    if k == "flux":
        firsts = [(r[0], r[2]) for r in rows if r[1] == 1]
        return ["First supplement per gene: " + "; ".join(f"{g}: {n}" for g, n in firsts[:6]) + (f"; {len(firsts) - 6} more genes" if len(firsts) > 6 else "") + "."]
    if k == "l1000":
        t1 = sorted((r for r in rows if r[4].startswith("1 clinical")), key=lambda r: -r[3])[:4]
        return ["Best supported: " + "; ".join(f"{r[2]} for {r[0]}" for r in t1) + "."]
    if k == "orevid":
        return ["Highest scores of the rebuild: " + "; ".join(f"{r[3].lower()} for {r[0]} ({r[4]:.1f})" for r in m["blocks"][0]["rows"][:3]) + "."]
    if k == "reversal":
        ng = [r[3] for r in rows if r[0] == "NGLY1" and r[2] <= 2]
        pm = [r[3] for r in rows if r[0] == "PMM2" and r[2] <= 2]
        return [f"NGLY1: {', '.join(ng)}. PMM2: {', '.join(pm)}. Nominal ranks only."]
    raise KeyError(k)


for m in methods:
    m["highlights"] = highlights(m)
    m["n_rows"] = len(m["rows"])
    m["n_genes"] = len({r[0] for r in m["rows"]})
    for b in m["blocks"]:
        b["n"] = len(b["rows"])
meta = {"genes": len(CDG), "methods": len(methods), "rows": sum(m["n_rows"] for m in methods), "excluded": "TxGNN (discarded: held-out AUROC 0.384 against 0.5; see the TxGNN slides of the deck)",
        "no_list": "the PMM2 chaperone docking (docking incomplete) and the GLM101 proteome re-analysis (only the treated against untreated split is reconstructable; no validated rescue signal)", "menu_d2": len(d2_menu_ids), "menu_d1": len(d1_menu_ids)}
out = {"meta": meta, "methods": methods}
out_json.parent.mkdir(parents=True, exist_ok=True)
out_json.write_text(json.dumps(out, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
with open(out_csv, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["method", "gene", "rank", "item", "score", "direction", "stage", "detail"])
    w.writerows(csv_rows)
print(json.dumps({**meta, "per_method": {m["key"]: [m["n_rows"], m["n_genes"]] for m in methods}, "csv_rows": len(csv_rows), "json_mb": round(out_json.stat().st_size / 1e6, 2)}))
