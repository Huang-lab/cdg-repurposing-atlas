"""The version 5 engines: they reproduce version 4, they do not depend on the hash seed, and each documented fault has a regression test.

Each engine is run as a subprocess into a work folder (`--out`), under a pinned hash seed without `-I` (which ignores the seed).
Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

V5 = Path(__file__).resolve().parents[1]
REPO = V5.parent
V4 = REPO / "repurposing_v4"
ENGINES = {
    "metabolic_drug": ("metabolic_drug_v4", "metabolic_drug_v5"),
    "target_chaperone": ("target_chaperone_v4", "target_chaperone_v5"),
    "suppressor": ("suppressor_drug_v4", "suppressor_drug_v5"),
}
OUTPUT_FILES = ("scores_long.csv.gz", "layer_scores_long.csv.gz", "cdg198_hits.csv", "universe_genes.txt", "scope.json")


def script(engine: str) -> Path:
    folder = ENGINES[engine][1]
    return V5 / "methods" / folder / f"run_{folder}.py"


def run_engine(engine: str, out: Path, seed: str, work: Path) -> None:
    env = {**os.environ, "PYTHONHASHSEED": seed, "CDG_V5_WORK": str(work)}
    done = subprocess.run([sys.executable, "-s", str(script(engine)), "--out", str(out)], env=env, capture_output=True, text=True, cwd=REPO)
    assert done.returncode == 0, done.stderr[-800:]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.fixture(scope="session")
def engine_outputs(tmp_path_factory) -> dict[str, Path]:
    """Each engine run once, under hash seed 1, into a work folder shared by the regression tests of this file."""
    work = tmp_path_factory.mktemp("engines_work")
    outs = {}
    for engine in ENGINES:
        outs[engine] = work / f"{engine}_1"
        run_engine(engine, outs[engine], "1", work)
    outs["_work"] = work
    return outs


def pairs(folder: Path) -> dict[tuple[str, str], tuple[float, str]]:
    frame = pd.read_csv(folder / "scores_long.csv.gz", dtype={"gene": str, "intervention_id": str, "layer": str})
    return {(g, i): (s, ly) for g, i, s, ly in zip(frame["gene"], frame["intervention_id"], frame["score"], frame["layer"])}


def library_id(name: str) -> str:
    lib = pd.read_csv(V4 / "shared" / "library_v4" / "L_drug_approved_v4.csv", dtype=str).fillna("")
    sub = lib[lib["name"].str.upper() == name.upper()]
    assert len(sub) >= 1, name
    return sub.iloc[0]["therapeutic_id"]


def test_the_reproduction_record_is_tied_to_the_frozen_version_4_files():
    record = json.loads((V5 / "methods" / "REPRODUCTION_V5.json").read_text(encoding="utf-8"))
    for engine, (v4_folder, _) in ENGINES.items():
        frozen = record["engines"][engine]["v4_frozen"]
        assert frozen["scores_sha256"] == sha(V4 / "methods" / v4_folder / "scores_long.csv.gz"), engine
        assert frozen["hits_sha256"] == sha(V4 / "methods" / v4_folder / "cdg198_hits.csv"), engine
    metabolic = record["engines"]["metabolic_drug"]
    assert metabolic["v5_copy_with_sorted_iteration"]["scores_sha256"] == metabolic["v4_frozen"]["scores_sha256"]
    assert metabolic["v5_copy_before_sorting"]["scores_sha256"] != metabolic["v4_frozen"]["scores_sha256"]
    assert metabolic["v5_copy_before_sorting"]["pairs_whose_score_differs_from_frozen"] == 35
    for engine in ("target_chaperone", "suppressor"):
        assert record["engines"][engine]["v5_copy"] == record["engines"][engine]["v4_frozen"], engine


@pytest.mark.parametrize("engine", sorted(ENGINES))
def test_engine_output_does_not_depend_on_the_hash_seed(engine, engine_outputs):
    """Known defect 22 of version 4: a search that iterates sets gives other scores and other wording under another seed."""
    work = engine_outputs["_work"]
    other = work / f"{engine}_29"
    run_engine(engine, other, "29", work)
    for name in OUTPUT_FILES:
        assert (engine_outputs[engine] / name).read_bytes() == (other / name).read_bytes(), f"{engine}: {name} depends on the hash seed"


# ---- Fault 25: the activator test matched antagonists (engine_common_v5 and both engines that used it) ----

def test_an_antagonist_is_not_read_as_an_activator():
    sys.path.insert(0, str(V5 / "methods"))
    import engine_common_v5 as common
    for antagonist in ("ANTAGONIST", "ANTAGONIST;BINDING AGENT", "INVERSE AGONIST", "ANTAGONIST;INVERSE AGONIST", "", "BINDING AGENT"):
        assert not common.is_activator_assay(antagonist), antagonist
    for activator in ("AGONIST", "PARTIAL AGONIST", "AGONIST;BINDING AGENT", "ACTIVATOR", "OPENER", "POSITIVE ALLOSTERIC MODULATOR"):
        assert common.is_activator_assay(activator), activator
    assert common.is_inhibitor_assay("ANTAGONIST;BINDING AGENT") and common.is_inhibitor_assay("INHIBITOR") and not common.is_inhibitor_assay("AGONIST")
    assert common.action_tokens(" A ; B;;") == ["A", "B"]


def test_a_bioactivity_antagonist_is_no_longer_dropped_from_the_target_engine(engine_outputs):
    """Bazedoxifene is an antagonist in the bioactivity records of several kinases; version 4 read it as an activator and left it out of the signed cascade rule."""
    drug = library_id("BAZEDOXIFENE")
    frozen = pairs(V4 / "methods" / "target_chaperone_v4")
    now = pairs(engine_outputs["target_chaperone"])
    assert ("ABL1", drug) not in frozen and ("ABL1", drug) in now
    assert now[("ABL1", drug)][1] == "T3_signed_downstream_cascade"


# ---- Fault 14: ties between forms of one drug were broken in favour of forms that are in the version 3 library ----

def test_the_tie_break_between_forms_of_one_drug_is_by_identifier():
    sys.path.insert(0, str(V5 / "methods"))
    import engine_common_v5 as common
    group_of = {"T4:00003": "A", "T4:00001": "A", "T4:00002": "A", "T4:00009": "B"}
    scores = {("G", "T4:00003"): 0.5, ("G", "T4:00001"): 0.5, ("G", "T4:00002"): 0.5, ("G", "T4:00009"): 0.5, ("H", "T4:00001"): 0.4, ("H", "T4:00002"): 0.3}
    out = common.break_ties_by_identifier(scores, group_of)
    assert out[("G", "T4:00001")] == 0.5 and out[("G", "T4:00002")] == 0.49999 and out[("G", "T4:00003")] == 0.49998
    assert out[("G", "T4:00009")] == 0.5, "another drug is not touched"
    assert out[("H", "T4:00001")] == 0.4 and out[("H", "T4:00002")] == 0.3, "forms with different scores keep them"


@pytest.mark.parametrize("engine", sorted(ENGINES))
def test_forms_of_one_drug_differ_only_by_identifier_order_and_never_by_version_3_membership(engine, engine_outputs):
    sys.path.insert(0, str(V5 / "methods"))
    import engine_common_v5 as common
    library = pd.read_csv(V4 / "shared" / "library_v4" / "L_drug_approved_v4.csv", dtype=str).fillna("")
    group_of = common.stereo_group_of(library)
    frame = pd.read_csv(engine_outputs[engine] / "scores_long.csv.gz", dtype={"gene": str, "intervention_id": str, "layer": str})
    frame["group"] = frame["intervention_id"].map(group_of)
    checked = 0
    for (_gene, _group), sub in frame.groupby(["gene", "group"]):
        # forms that differ for another reason (for example a withdrawn flag that scales one salt) are not tied and are left alone
        if len(sub) < 2 or sub["layer"].nunique() != 1 or sub["score"].max() - sub["score"].min() > (len(sub) - 1) * common.SIBLING_STEP + 1e-9:
            continue
        ordered = sub.sort_values("intervention_id")["score"].tolist()
        for rank, score in enumerate(ordered):
            assert abs(score - (ordered[0] - rank * common.SIBLING_STEP)) < 1e-9, (engine, _gene, _group, ordered)
        checked += 1
    assert checked > 100, f"{engine}: the invariant was checked on {checked} groups only"
    source = script(engine).read_text(encoding="utf-8")
    assert "0.999" not in source and "0.998" not in source, "a factor that favours forms of the version 3 library is back"
    assert not any("has_v3" in line and ("score" in line or "sc " in line) for line in source.splitlines() if not line.lstrip().startswith("#"))


def test_an_engine_refuses_to_write_outside_the_package_or_its_work_folder(tmp_path):
    elsewhere = tmp_path / "not_the_work_folder"
    env = {**os.environ, "CDG_V5_WORK": str(tmp_path / "work")}
    done = subprocess.run([sys.executable, "-s", str(script("target_chaperone")), "--out", str(elsewhere)], env=env, capture_output=True, text=True, cwd=REPO)
    assert done.returncode != 0 and "PermissionError" in done.stderr and not elsewhere.exists()


# ---- Fault 27: the pathway-inhibitor rule read vesicle trafficking and protein modification as metabolism ----

def test_the_pathway_inhibitor_rule_uses_only_pathways_under_reactome_metabolism(engine_outputs):
    """Version 4 paired GOSR2, SEC23A and STX5 (COPII vesicle transport) with perampanel, an AMPA receptor blocker, through the rule for enzymes of a shared pathway."""
    sys.path.insert(0, str(V5 / "shared" / "pathway_v5"))
    import pathway_v5 as pw
    hits = pd.read_csv(engine_outputs["metabolic_drug"] / "cdg198_hits.csv", dtype=str).fillna("")
    frozen = pd.read_csv(V4 / "methods" / "metabolic_drug_v4" / "cdg198_hits.csv", dtype=str).fillna("")
    for gene in ("GOSR2", "SEC23A", "STX5"):
        assert {"PERAMPANEL"} <= set(frozen.loc[frozen["gene"] == gene, "drug_name"].str.upper()), f"{gene} had the lead in version 4"
        assert not ({"PERAMPANEL", "TOPIRAMATE"} & set(hits.loc[hits["gene"] == gene, "drug_name"].str.upper())), gene
    table = pd.read_csv(V4 / "shared" / "library_v4" / "reactome_uniprot_pathways.csv.gz", dtype=str).fillna("")
    ids_of_name: dict[str, set[str]] = {}
    for pid, name in zip(table["pathway_id"], table["pathway_name"]):
        ids_of_name.setdefault(name, set()).add(pid)
    inside = pw.metabolism_tree_pathways()
    rows = hits[hits["layer"] == "M1_reactome_pathway_inhibitor"]
    assert len(rows) >= 10, "the rule should still fire for genes of the Metabolism tree"
    for detail in rows["detail"]:
        name = detail.split("'")[1]
        assert ids_of_name[name] <= inside, f"{name} is not under Reactome Metabolism"
    # the rule for pathway metabolites keeps the wider set of version 4, so protein-modification pathways still give metabolite leads
    assert (hits["layer"] == "M3_reactome_pathway_metabolite").sum() > 0


# ---- Faults found in the audit of the CDG lists: by-products, and the products of genes whose enzyme degrades its substrate ----

def _frozen_hits() -> pd.DataFrame:
    return pd.read_csv(V4 / "methods" / "metabolic_drug_v4" / "cdg198_hits.csv", dtype=str).fillna("")


def test_a_leaving_group_or_waste_product_is_no_lead_for_any_gene(engine_outputs):
    """Version 4 listed acetate for 23 genes (the acetate of PIGL is the leaving group of a deacetylation), and hydrogen peroxide and urea through pathways."""
    sys.path.insert(0, str(V5 / "methods" / "curation_v5"))
    import rules_v5
    library = pd.read_csv(V4 / "shared" / "library_v4" / "L_drug_approved_v4.csv", dtype=str).fillna("")
    by_product = {tid for tid, cell in zip(library["therapeutic_id"], library["chebi_id"]) if rules_v5.is_by_product(cell)}
    assert (_frozen_hits()["drug_name"].str.lower() == "acetate").sum() == 23, "the fault is not the one that version 4 had"
    scores = pd.read_csv(engine_outputs["metabolic_drug"] / "scores_long.csv.gz", dtype={"gene": str, "intervention_id": str, "layer": str})
    supply = scores[scores["layer"].str.startswith(("M3_approved", "M3_reactome")) & (scores["score"] > 0) & scores["intervention_id"].isin(by_product)]
    assert supply.empty, supply.head()
    hits = pd.read_csv(engine_outputs["metabolic_drug"] / "cdg198_hits.csv", dtype=str).fillna("")
    assert not hits["drug_name"].str.lower().isin(["acetate", "h2o2", "urea"]).any()
    for gene in ("PIGL", "NDST1"):
        assert "acetate" not in set(hits.loc[hits["gene"] == gene, "drug_name"].str.lower()), gene
    # a drug that only has the word in its name is not a by-product: the ester of abiraterone is still scored
    assert (scores["intervention_id"] == library_id("ABIRATERONE ACETATE")).any()


def test_the_products_of_a_degradative_gene_are_no_supply_lead(engine_outputs):
    """The enzyme of G6PC3, MAN2B2 and the other genes of the curated list degrades or trims its substrate: its defect stores the substrate and does not lack the products."""
    sys.path.insert(0, str(V5 / "methods" / "curation_v5"))
    import rules_v5
    degradative = set(rules_v5.DEGRADATIVE_GENES)
    frozen = _frozen_hits()
    assert frozen[(frozen["gene"] == "G6PC3") & frozen["drug_name"].str.lower().str.contains("glucose")].shape[0] >= 1
    assert frozen[(frozen["gene"] == "MAN2B2") & (frozen["drug_name"].str.lower() == "mannose")].shape[0] >= 1
    scores = pd.read_csv(engine_outputs["metabolic_drug"] / "scores_long.csv.gz", dtype={"gene": str, "intervention_id": str, "layer": str})
    sub = scores[scores["gene"].isin(degradative) & (scores["score"] > 0)]
    assert not sub["layer"].str.startswith("M3_reactome").any()
    hits = pd.read_csv(engine_outputs["metabolic_drug"] / "cdg198_hits.csv", dtype=str).fillna("")
    mine = hits[hits["gene"].isin(degradative)]
    assert not mine["detail"].str.contains("matching product of").any()
    assert mine[(mine["gene"] == "G6PC3") & mine["drug_name"].str.lower().str.contains("glucose")].empty
    assert mine[(mine["gene"] == "MAN2B2") & (mine["drug_name"].str.lower() == "mannose")].empty
    # the other rules are not switched off for these genes: the lists of substrate reduction stay
    assert mine["layer"].str.startswith(("M1_", "M2_")).any()


# ---- Fault 26: mechanisms were copied to rows that carry another drug's identifier ----

def test_the_rows_that_borrow_another_drugs_identifier_are_found_by_a_signal_in_the_library():
    sys.path.insert(0, str(V5 / "methods"))
    import engine_common_v5 as common
    library = pd.read_csv(V4 / "shared" / "library_v4" / "L_drug_approved_v4.csv", dtype=str).fillna("")
    skeleton, borrowed = common.skeleton_only_ids(library), common.borrowed_identifier_ids(library)
    assert len(skeleton) == 96, "the 96 rows that version 4 counts as approved only through the skeleton match"
    assert borrowed <= skeleton and len(borrowed) == 33
    for name in ("cytidine", "dopa", "(r)-ketorolac", "tetrahydrobiopterin"):
        assert library_id(name) in borrowed, name
    assert library.loc[library["name"].str.contains("D</small>-dopa"), "therapeutic_id"].iloc[0] in borrowed
    for own_record in ("LUCERASTAT", "ARBACLOFEN", "DUVOGLUSTAT"):
        assert library_id(own_record) in skeleton and library_id(own_record) not in borrowed, f"{own_record} has a ChEMBL record of its own and keeps it"
    frame = pd.DataFrame({"therapeutic_id": [library_id("cytidine"), library_id("cytarabine"), library_id("LUCERASTAT")], "gene": ["A", "B", "C"]})
    assert common.without_borrowed_records(frame, library)["gene"].tolist() == ["B", "C"]


def test_cytidine_no_longer_inherits_the_mechanisms_of_cytarabine(engine_outputs):
    """The audit found cytidine as a lead for TREX1 through the DNA polymerase inhibition that was recorded for cytarabine."""
    cytidine = library_id("cytidine")
    assert ("TREX1", cytidine) in pairs(V4 / "methods" / "metabolic_drug_v4"), "version 4 had the lead"
    assert not any(item == cytidine for (_, item) in pairs(engine_outputs["target_chaperone"])), "cytidine has no mechanism or bioactivity record of its own"
    assert ("TREX1", cytidine) not in pairs(engine_outputs["metabolic_drug"])
    # a substance with a record of its own is not affected: lucerastat, a glucosylceramide synthase inhibitor, is still a lead for GLA
    assert ("GLA", library_id("LUCERASTAT")) in pairs(engine_outputs["metabolic_drug"])


# ---- Fault found in the audit: the paralog rule made carglumic acid a lead for CAD ----

def test_an_activator_of_a_paralog_is_no_lead_for_a_loss_of_function_gene(engine_outputs):
    """CAD and CPS1 share an EC number, but carglumic acid mimics the activator of CPS1 only, so it is no activator of CAD."""
    carglumic = library_id("CARGLUMIC ACID")
    assert pairs(V4 / "methods" / "target_chaperone_v4")[("CAD", carglumic)][1] == "T2_complex_or_paralog_LoF", "version 4 had the lead"
    now = pairs(engine_outputs["target_chaperone"])
    assert ("CAD", carglumic) not in now
    assert any(layer == "T2_complex_or_paralog_LoF" for _, layer in now.values()), "a complex partner keeps the rule"
    source = script("target_chaperone").read_text(encoding="utf-8")
    assert "if is_cpx:" in source and "an activator or stabiliser of a paralog is no lead" in source.lower()


# ---- The hand-written CDG gap-fills leave the engine and become proposals to the evidence layer ----

def test_the_hand_written_gap_fills_are_not_in_the_engine_and_are_proposals_with_checked_sources(engine_outputs):
    import csv
    source = script("metabolic_drug").read_text(encoding="utf-8")
    assert "CDG_ONLY" not in source and "gapfill" not in source, "a hand-written gap-fill is back in the engine"
    scores = pd.read_csv(engine_outputs["metabolic_drug"] / "scores_long.csv.gz", dtype=str)
    assert not scores["layer"].str.contains("gapfill").any()
    frozen = _frozen_hits()
    gap = frozen[frozen["layer"].str.contains("gapfill")]
    assert len(gap) == 9, "version 4 wrote nine such rows"
    now = pd.read_csv(engine_outputs["metabolic_drug"] / "cdg198_hits.csv", dtype=str).fillna("")
    assert len(now) <= len(frozen) - 9, "the nine gap-fill rows are gone (the other documented changes remove more)"
    for gene, drug in zip(gap["gene"], gap["drug_name"]):
        assert not ((now["gene"] == gene) & (now["drug_name"] == drug) & now["layer"].str.contains("cdg_")).any()
    with open(V5 / "evidence" / "proposals_v5.csv", encoding="utf-8", newline="") as handle:
        proposals = list(csv.DictReader(handle))
    assert len(proposals) == 13
    proposed = {(r["gene"], r["item"].lower()) for r in proposals}
    for gene, drug in zip(gap["gene"], gap["drug_name"]):
        assert (gene, drug.lower()) in proposed, (gene, drug)
    checked = {r["id"] for r in csv.DictReader(open(V4 / "methods" / "curation_v4" / "checked_sources_v4.csv", encoding="utf-8", newline=""))}
    retired = {"23887874", "32040548", "22460903", "28530672", "29066510"}
    for row in proposals:
        for pmid in filter(None, row["checked_sources"].split(";")):
            assert pmid in checked and pmid not in retired, (row["gene"], pmid)
        assert "—" not in "".join(row.values())


# ---- Every rule that fires for a pair is written, not only the winning one ----

@pytest.mark.parametrize("engine", sorted(ENGINES))
def test_the_layer_file_holds_every_rule_that_fires_and_agrees_with_the_scores_file(engine, engine_outputs):
    """The ranker scores a lead by the record of the best rule that fires for it, so the file must hold all of them and the winning rule of the scores file among them."""
    scores = pd.read_csv(engine_outputs[engine] / "scores_long.csv.gz", dtype={"gene": str, "intervention_id": str, "layer": str})
    layers = pd.read_csv(engine_outputs[engine] / "layer_scores_long.csv.gz", dtype={"gene": str, "intervention_id": str, "layer": str})
    assert list(layers.columns) == ["gene", "intervention_id", "layer", "score"]
    assert not layers.duplicated(["gene", "intervention_id", "layer"]).any(), "one row per pair and rule"
    assert (layers["score"].abs() >= 1e-6).all()
    # the winning rule of every pair is in the layer file with the same score
    merged = scores.merge(layers, on=["gene", "intervention_id", "layer"], how="left", suffixes=("", "_layer"))
    assert merged["score_layer"].notna().all(), f"{engine}: a winning rule is missing from the layer file"
    assert ((merged["score"] - merged["score_layer"]).abs() < 1e-9).all(), f"{engine}: a winning score differs from the score of its rule"
    # a pair that more than one rule reaches is the reason for the file (the rules of the suppressor engine hardly overlap: two pairs)
    per_pair = layers.groupby(["gene", "intervention_id"])["layer"].nunique()
    assert len(per_pair) == len(scores) and (per_pair >= 2).sum() >= {"suppressor": 1}.get(engine, 100), engine
    assert set(layers["layer"]) >= set(scores["layer"])

