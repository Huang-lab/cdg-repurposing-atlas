#!/usr/bin/env python3
"""Builds the committed tables of the safety layer from the sources in the work folder (rules: `SAFETY_RULES_V5.md`; contract of `grade_v5.py`).

    repurposing_v5/.venv/bin/python -I repurposing_v5/shared/safety_v5/build_safety_v5.py             # fetch what is missing (politely), then build
    repurposing_v5/.venv/bin/python -I repurposing_v5/shared/safety_v5/build_safety_v5.py --offline   # build from the work folder only, with no network

Inputs: the label export, the DILIrank workbook and the HPO files (all in the work folder, see `fetch_v5.py`), the two libraries of version 4, the form table and the gene universe of
version 3, the intake file `safety_flags.csv` of version 3, the curated notes `rules_v5.py`, the fixed tables of this folder, and the exclusion policy of
`repurposing_v4/atlas_v4/build_atlas_v4.py` (imported, not copied; version 4 is only read and no bytecode is written into it).
Outputs, next to this file: `drug_safety_v5.csv.gz`, `label_quotes_v5.csv.gz`, `dili_v5.csv.gz`, `organ_flags_v5.csv`, `organ_terms_v5.csv.gz`, `nutrient_items_v5.csv.gz`,
`nutrient_limits_v5.csv`, `nutrient_hazards_v5.csv`, `sources_v5.json` and `build_report_v5.json`.
The same sources give the same bytes: nothing carries a time stamp except the retrieval times that the sources themselves recorded.
"""
from __future__ import annotations

import argparse
import collections
import importlib.util
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import drugs_v5  # noqa: E402
import fetch_v5  # noqa: E402
import grade_v5  # noqa: E402
import io_v5  # noqa: E402
import labels_v5  # noqa: E402
import nutrients_v5  # noqa: E402
import organs_v5  # noqa: E402
import paths_v5  # noqa: E402

TABLES = ("drug_safety_v5.csv.gz", "label_quotes_v5.csv.gz", "dili_v5.csv.gz", "organ_flags_v5.csv", "organ_terms_v5.csv.gz", "nutrient_items_v5.csv.gz",
          "nutrient_limits_v5.csv", "nutrient_hazards_v5.csv")
DRUG_COLUMNS = ["therapeutic_id", "name", "group_key", "excluded_reasons", "chembl_boxed", "atc_group", "classes", "epc", "label_state", "label_level", "label_set_id",
                "label_version", "label_effective_time", "label_product_type", "label_generic_name", "label_n_single", "label_n_boxed", "label_flags", "boxed_other_label",
                "dili_class", "dili_ltkb_id", "dili_severity", "dili_level", "dili_n"]
QUOTE_COLUMNS = ["group_key", "flag_id", "section", "set_id", "quote"]


def default_inputs() -> dict:
    """The inputs that are files of the repository, loaded as text."""
    v3 = paths_v5.V3
    sys.path.insert(0, str(paths_v5.V5 / "methods" / "curation_v5"))
    previous = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        import rules_v5
    finally:
        sys.dont_write_bytecode = previous
        sys.path.remove(str(paths_v5.V5 / "methods" / "curation_v5"))
    return {
        "drug_library": pd.read_csv(paths_v5.LIBRARY_V4 / "L_drug_approved_v4.csv", dtype=str, keep_default_na=False),
        "nutrient_library": pd.read_csv(paths_v5.LIBRARY_V4 / "L_nutr_clean_v4.csv", dtype=str, keep_default_na=False),
        "forms": pd.read_csv(v3 / "shared" / "cdg_gene_rescue_map.csv", usecols=["gene", "mechanism_label", "inheritance"], dtype=str, keep_default_na=False),
        "universe": pd.read_csv(v3 / "shared" / "cdg_gene_universe_v2.csv", usecols=["gene", "entrez_id", "aliases", "previous_symbols"], dtype=str, keep_default_na=False),
        "flags_csv": v3 / "methods" / "cofactors_v2" / "results" / "stage1" / "safety_flags.csv",
        "vocab": v3 / "methods" / "cofactors_v2" / "code" / "vocab.py",
        "vocab_v2": v3 / "methods" / "cofactors_v2" / "code" / "vocab_v2.py",
        "rules": rules_v5,
        "policy": load_v4_policy,
    }


def load_v4_policy():
    """The exclusion policy of the version 4 CDG drug table: (function build_atlas_drug_groups, regex of the nutrient filter, policy name).

    Imported from `build_atlas_v4.py` without writing bytecode into version 4.  When the import fails, the stereo-safe grouping of `drug_safety_v4.py` is used and only withdrawn
    and cytotoxic drugs are excluded (the other flags are false), and the name of the policy says so."""
    before = list(sys.path)
    previous = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        spec = importlib.util.spec_from_file_location("build_atlas_v4_policy", paths_v5.V4 / "atlas_v4" / "build_atlas_v4.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module.build_atlas_drug_groups, module.TRACK_B_NON_NUTRIENT_RX, "build_atlas_v4.build_atlas_drug_groups"
    except Exception:      # any failure of the frozen script: fall back, and say so in the name of the policy
        ds = labels_v5.ds_module()

        def fallback(frame):
            meta, _ = ds.build_stereo_safe_drug_groups(frame)
            for entry in meta.values():
                entry.update({"skeleton_only": False, "not_human": False, "topical_non_sys": False})
            return meta, {}

        return fallback, re.compile(r"$^"), "drug_safety_v4.build_stereo_safe_drug_groups (fallback)"
    finally:
        sys.path[:] = before
        sys.dont_write_bytecode = previous


def clean_name(name: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", name)).strip()


def _yes(flag: bool) -> str:
    return "yes" if flag else "no"


def build_drug_tables(inp: dict, sources: dict, meta: dict, say) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    drug = inp["drug_library"]
    rules = inp["rules"]
    lexicon = labels_v5.load_lexicon()
    class_rules = drugs_v5.load_class_table()
    ds = labels_v5.ds_module()
    group_names: dict[str, list[str]] = collections.defaultdict(list)
    group_atc: dict[str, set[str]] = collections.defaultdict(set)
    for tid, name, atc in zip(drug["therapeutic_id"], drug["name"], drug["atc_codes"], strict=True):
        group = meta[tid]["group_key"]
        group_names[group].append(clean_name(name))
        group_atc[group].update(c for c in atc.split(";") if c)
    index = labels_v5.LabelIndex(group_names, lexicon)
    root = fetch_v5.cache_root()
    for part in sources["label_parts"]:
        before = index.counts.records
        for record in labels_v5.iter_label_records(root / part.name):
            index.add(record)
        say(f"  {part.name}: {index.counts.records - before:,} records")
    dili_sheet = drugs_v5.parse_dilirank(root / sources["dili_workbook"].name)
    dili, dili_matched = drugs_v5.match_dilirank(group_names, dili_sheet)
    by_product = {tid: rules.is_by_product(chebi) for tid, chebi in zip(drug["therapeutic_id"], drug["chebi_id"], strict=True)}

    group_info: dict[str, dict] = {}
    quotes: list[dict] = []
    levels = collections.Counter()
    for group in sorted(group_names):
        found = index.result(group)
        info: dict = {"label_state": "none", "label_level": "", "label_set_id": "", "label_version": "", "label_effective_time": "", "label_product_type": "",
                      "label_generic_name": "", "label_n_single": 0, "label_n_boxed": 0, "label_flags": "", "boxed_other_label": "no", "epc": set()}
        if found:
            level, slot = found
            levels[level] += 1
            chosen = slot.chosen
            ident = chosen.identity
            info.update({
                "label_state": "found", "label_level": level, "label_set_id": ident.set_id, "label_version": str(ident.version), "label_effective_time": ident.effective_time,
                "label_product_type": "prescription" if ident.is_prescription else ("OTC" if any("OTC" in p.upper() for p in ident.product_types) else "other"),
                "label_generic_name": ident.generic_names[0] if ident.generic_names else "", "label_n_single": slot.n_labels, "label_n_boxed": slot.n_boxed,
                "label_flags": ";".join(sorted(chosen.flags)), "epc": set(slot.epc),
            })
            for flag_id, flag in sorted(chosen.flags.items()):
                quotes.append({"group_key": group, "flag_id": flag_id, "section": flag.section, "set_id": ident.set_id, "quote": flag.quote})
            if slot.n_boxed and "BOXED_WARNING_LABEL" not in chosen.flags and slot.boxed is not None:
                info["boxed_other_label"] = "yes"
                quotes.append({"group_key": group, "flag_id": "BOXED_WARNING_OTHER_LABEL", "section": "boxed_warning", "set_id": slot.boxed[1], "quote": slot.boxed[2]})
        names_norm = [ds.norm_drug_name(n) for n in group_names[group]]
        info["classes"] = drugs_v5.assign_classes(class_rules, group_atc[group], info["epc"], names_norm)
        info["atc_group"] = sorted(group_atc[group])
        d = dili.get(group)
        info.update({"dili_class": d["concern"] if d else "", "dili_ltkb_id": d["ltkb_id"] if d else "", "dili_severity": d["severity_class"] if d else "",
                     "dili_level": d["level"] if d else "", "dili_n": d["n"] if d else ""})
        group_info[group] = info

    rows = []
    for tid, name in zip(drug["therapeutic_id"], drug["name"], strict=True):
        entry = meta[tid]
        info = group_info[entry["group_key"]]
        rows.append({
            "therapeutic_id": tid, "name": clean_name(name), "group_key": entry["group_key"], "excluded_reasons": ";".join(drugs_v5.exclusion_reasons(entry, by_product[tid])),
            "chembl_boxed": _yes(entry["black_box"]), "atc_group": ";".join(info["atc_group"]), "classes": ";".join(info["classes"]), "epc": ";".join(sorted(info["epc"])),
            **{k: info[k] for k in ("label_state", "label_level", "label_set_id", "label_version", "label_effective_time", "label_product_type", "label_generic_name",
                                    "label_n_single", "label_n_boxed", "label_flags", "boxed_other_label", "dili_class", "dili_ltkb_id", "dili_severity", "dili_level", "dili_n")},
        })
    drug_table = pd.DataFrame(rows, columns=DRUG_COLUMNS).sort_values("therapeutic_id", kind="stable").reset_index(drop=True)
    quote_table = pd.DataFrame(quotes, columns=QUOTE_COLUMNS).sort_values(["group_key", "flag_id"], kind="stable").reset_index(drop=True)
    stats = {"counts": index.counts, "levels": dict(levels), "groups": len(group_names), "dili_rows": len(dili_sheet), "dili_groups": len(dili), "dili_matched": len(dili_matched)}
    return drug_table, quote_table, dili_sheet, stats


def build_organ_tables(inp: dict, sources: dict) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    root = fetch_v5.cache_root()
    onto = organs_v5.parse_obo((root / sources["hpo"]["hp.obo"].name).read_text(encoding="utf-8"))
    annotations = organs_v5.read_annotations(root / sources["hpo"]["genes_to_phenotype.txt"].name)
    results = organs_v5.organ_table(inp["forms"], inp["universe"], annotations, onto)
    return organs_v5.flags_frame(results), organs_v5.terms_frame(results), {"release": onto.release, "annotation_rows": len(annotations)}


def build_nutrient_tables(inp: dict, drug_ids: set[str], v4_rx) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    limits = nutrients_v5.limits_frame(inp["flags_csv"])
    families = nutrients_v5.load_families(inp["vocab"])
    element_ions, atom_only = nutrients_v5.load_elements(inp["vocab_v2"])
    metal_element = nutrients_v5.make_metal_element(element_ions, atom_only)
    items = nutrients_v5.classify_items(inp["nutrient_library"], drug_ids, families, limits, inp["rules"], metal_element, v4_rx)
    return items, limits, nutrients_v5.hazards_frame(inp["rules"])


def describe_sources(sources: dict) -> dict:
    """The sources as they go into `sources_v5.json`: address, final address without any token, time of retrieval, size and sha256."""
    def one(record) -> dict:
        return {"url": record.url, "final_url": record.final_url, "fetched_at_utc": record.fetched_at_utc, "bytes": record.bytes, "sha256": record.sha256,
                "last_modified": record.last_modified, "release_tag": fetch_v5.release_tag(record)}
    return {
        "label_index": one(sources["label_index"]),
        "label_export": {"meta": sources["label_meta"], "files": {p.name.rsplit("/", 1)[-1]: one(p) for p in sources["label_parts"]}},
        "dilirank_page": one(sources["dili_page"]),
        "dilirank_workbook": {**one(sources["dili_workbook"]), "sheet": drugs_v5.DILI_SHEET},
        "hpo": {name.rsplit("/", 1)[-1]: one(record) for name, record in sorted(sources["hpo"].items())},
    }


def grade_counts(tables: grade_v5.Tables, drug_ids: list[str], nutrient_ids: list[str]) -> dict:
    """The grades of every library row in three contexts of a gene (no organ involved, every organ involved, no annotation), as predicted rows, and as evidence rows in the neutral context."""
    flags_all = frozenset(grade_v5.GENE_FLAGS)
    contexts = {"neutral": ("*neutral*", grade_v5.OrganRecord(True, frozenset())), "all_organs": ("*all*", grade_v5.OrganRecord(True, flags_all)),
                "no_annotation": ("*unknown*", grade_v5.OrganRecord(False, frozenset()))}
    extra = {(gene, gene): record for gene, record in contexts.values()}
    t = tables.with_organs(extra)
    out: dict = {}
    for context, (gene, _) in contexts.items():
        for track, ids in (("drug", drug_ids), ("nutrient", nutrient_ids)):
            predicted = collections.Counter()
            removed = 0
            for tid in ids:
                g = grade_v5.grade(tid, gene, gene, 3, "predicted", track=track, tables=t)
                predicted[g.grade] += 1
                removed += 0 if g.main_list else 1
            out[f"{track}_{context}_predicted"] = {**dict(sorted(predicted.items())), "not_in_main_list": removed}
    for track, ids in (("drug", drug_ids), ("nutrient", nutrient_ids)):
        evidence = collections.Counter(grade_v5.grade(tid, "*neutral*", "*neutral*", 1, "evidence", track=track, tables=t).grade for tid in ids)
        out[f"{track}_neutral_evidence"] = dict(sorted(evidence.items()))
    return out


def build(out_dir: str | Path = HERE, *, cache_root: str | Path | None = None, offline: bool = False, inputs: dict | None = None, say=print) -> dict:
    """Build every committed table into `out_dir` and return the report."""
    out = Path(out_dir)
    fetch_v5.configure(root=cache_root, offline=offline)
    inp = inputs or default_inputs()
    say("sources")
    sources = fetch_v5.fetch_all()
    drug = inp["drug_library"]
    policy, v4_rx, policy_name = inp["policy"]()
    meta, _ = policy(drug)
    say(f"drugs: {len(drug):,} library rows, policy {policy_name}")
    drug_table, quote_table, dili_sheet, drug_stats = build_drug_tables(inp, sources, meta, say)
    say("organs")
    flags, terms, organ_stats = build_organ_tables(inp, sources)
    say("nutrients")
    items, limits, hazards = build_nutrient_tables(inp, set(drug["therapeutic_id"]), v4_rx)

    out.mkdir(parents=True, exist_ok=True)
    io_v5.write_csv(out / "drug_safety_v5.csv.gz", drug_table)
    io_v5.write_csv(out / "label_quotes_v5.csv.gz", quote_table)
    io_v5.write_csv(out / "dili_v5.csv.gz", dili_sheet)
    io_v5.write_csv(out / "organ_flags_v5.csv", flags)
    io_v5.write_csv(out / "organ_terms_v5.csv.gz", terms)
    io_v5.write_csv(out / "nutrient_items_v5.csv.gz", items)
    io_v5.write_csv(out / "nutrient_limits_v5.csv", limits)
    io_v5.write_csv(out / "nutrient_hazards_v5.csv", hazards)

    grade_v5._load.cache_clear()
    tables = grade_v5.load_tables(out)
    counts = drug_stats["counts"]
    eligible = drug_table["excluded_reasons"] == ""
    found = drug_table["label_state"] == "found"
    report = {
        "policy": policy_name,
        "library": {"drug_rows": len(drug), "drug_groups": drug_stats["groups"], "rows_not_excluded": int(eligible.sum()), "rows_excluded": int((~eligible).sum()),
                    "nutrient_rows": len(items)},
        "labels": {
            "export_date": sources["label_meta"].get("export_date", ""), "records": counts.records, "records_with_a_substance": counts.with_substance,
            "single_substance_labels": counts.single_substance, "single_substance_share_of_records_with_a_substance": round(counts.single_substance / max(counts.with_substance, 1), 4),
            "single_substance_labels_whose_names_agree": counts.single_names_agree, "single_substance_labels_rejected_by_the_names_check": counts.rejected_generic_mismatch,
            "labels_matched_to_the_library": counts.matched, "groups_with_a_label": int(sum(drug_stats["levels"].values())), "groups_by_match_level": drug_stats["levels"],
            "rows_with_a_label": int(found.sum()), "rows_without_a_label": int((~found).sum()), "rows_not_excluded_with_a_label": int((found & eligible).sum()),
            "rows_not_excluded_without_a_label": int((~found & eligible).sum()),
            "share_of_rows_with_a_label_that_are_single_substance": 1.0,
            "rows_with_a_boxed_warning_in_the_label": int(drug_table["label_flags"].str.contains("BOXED_WARNING_LABEL").sum()),
            "rows_with_a_chembl_boxed_warning": int((drug_table["chembl_boxed"] == "yes").sum()),
            "rows_with_a_boxed_warning_in_another_label_only": int((drug_table["boxed_other_label"] == "yes").sum()),
        },
        "dilirank": {"compounds": drug_stats["dili_rows"], "compounds_matched_to_a_drug_group": drug_stats["dili_matched"], "groups_matched": drug_stats["dili_groups"], "rows_with_a_class": int((drug_table["dili_class"] != "").sum()),
                     "rows_not_excluded_with_a_class": int(((drug_table["dili_class"] != "") & eligible).sum()),
                     "classes_of_rows": dict(sorted(collections.Counter(drug_table.loc[drug_table["dili_class"] != "", "dili_class"]).items()))},
        "organs": {**organ_stats, "forms": len(flags), "forms_found": int((flags["found"] == "yes").sum()), "genes": int(flags["gene"].nunique()),
                   "genes_found": int(flags.loc[flags["found"] == "yes", "gene"].nunique()), "forms_with_any_organ_flag": int((flags[list(organs_v5.FLAGS)].sum(axis=1) > 0).sum()),
                   "genes_with_any_organ_flag": int(flags.loc[flags[list(organs_v5.FLAGS)].sum(axis=1) > 0, "gene"].nunique()),
                   "forms_per_flag": {flag: int(flags[flag].sum()) for flag in organs_v5.FLAGS}, "terms_rows": len(terms)},
        "nutrients": {"items": len(items), "with_family": int((items["family"] != "").sum()), "intake_states": dict(sorted(collections.Counter(items["intake_state"]).items())),
                      "metals": int((items["is_metal"] == "yes").sum()), "with_hazard_note": int((items["hazard_keys"] != "").sum()),
                      "hazard_keys_without_a_library_row": sorted(k for k in nutrients_v5.HAZARD_TIES if not items["hazard_keys"].str.split(";").map(lambda ks, k=k: k in ks).any()),
                      "limit_rows": len(limits)},
        "grades": grade_counts(tables, list(drug_table["therapeutic_id"]), list(items["therapeutic_id"])),
    }
    io_v5.write_json(out / "build_report_v5.json", report)
    sources_doc = {"sources": describe_sources(sources), "tables": {name: io_v5.sha256_file(out / name) for name in TABLES}, "build_report": "build_report_v5.json"}
    io_v5.write_json(out / "sources_v5.json", sources_doc)
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description="Build the committed tables of the safety layer.")
    parser.add_argument("--offline", action="store_true", help="use only the work folder: no network")
    parser.add_argument("--out", default=str(HERE), help="folder for the tables (default: this folder)")
    args = parser.parse_args()
    report = build(args.out, offline=args.offline)
    import json
    print(json.dumps(report["labels"], indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
