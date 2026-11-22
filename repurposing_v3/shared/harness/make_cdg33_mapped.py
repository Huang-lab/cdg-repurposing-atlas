#!/usr/bin/env python
"""Map the 33-row CDG truth set (shared/truth_set.csv) to the frozen v2 library ids (coordinator tool).

Usage: python -I make_cdg33_mapped.py <shared_dir> <out.csv>

The mapping is explicit and checked against the library names, so that nobody has to trust a fuzzy match.
Row T07 is a combination (manganese plus galactose) and becomes two rows.
Row T11 asks for sodium phenylbutyrate, which is not in L_drug (a library gap, not changed after the freeze);
the closest member, the prodrug glycerol phenylbutyrate, stands in and the note says so.
"""
import csv
import re
import sys
from pathlib import Path

MAP = {  # truth_id -> [(intervention_id, expected name fragment, suffix of truth_id or '')]
    "T01": [("N:1227", "mannose", "")],
    "T02": [("N:1012", "galactose", "")],
    "T03": [("N:1012", "galactose", "")],
    "T04": [("N:1590", "fucose", "")],
    "T05": [("N:1590", "fucose", "")],
    "T06": [("N:1217", "manganese", "")],
    "T07": [("N:1217", "manganese", "_Mn"), ("N:1012", "galactose", "_Gal")],
    "T08": [("N:1552", "uridine", "")],
    "T09": [("D:3602", "empagliflozin", "")],
    "T10": [("D:3602", "empagliflozin", "")],
    "T11": [("D:4714", "glycerol phenylbutyrate", "")],
    "T12": [("D:6526", "miglustat", "")],
    "T13": [("N:1427", "ribitol", "")],
    "T14": [("D:871", "atorvastatin", "")],
    "T15": [("D:8401", "prochlorperazine", "")],
    "T16": [("D:5864", "lithium", "")],
    "T17": [("D:10531", "trimipramine", "")],
    "T18": [("D:5045", "ibuprofen", "")],
    "T19": [("D:8589", "quetiapine", "")],
    "T20": [("D:5010", "cyclodextrin", "")],
    "T21": [("D:4741", "govorestat", "")],
    "T22": [("D:8550", "pyridostigmine", "")], "T23": [("D:8550", "pyridostigmine", "")],
    "T24": [("D:8550", "pyridostigmine", "")], "T25": [("D:8550", "pyridostigmine", "")],
    "T26": [("D:8550", "pyridostigmine", "")],
    "T27": [("D:326", "albuterol", "")], "T28": [("D:326", "albuterol", "")],
    "T29": [("D:3693", "epalrestat", "")],
    "T30": [("D:168", "acetazolamide", "")],
    "T31": [("D:7644", "palovarotene", "")], "T32": [("D:7644", "palovarotene", "")],
    "T33": [("N:1227", "mannose", "")],
}
LABEL = {"positive_strict": "positive_strict", "positive_weak": "positive_weak", "symptomatic": "symptomatic",
         "negative": "no_benefit", "negative_knowledge": "no_benefit"}


def mech(m: str) -> str:
    m = m.lower()
    if m.startswith("bypass") or m.startswith("substrate_augmentation"):
        return "product_replacement_or_bypass"
    if m.startswith("cofactor"):
        return "cofactor_or_vitamin_responsive"
    if m.startswith(("metabolite_lowering", "substrate_reduction", "substrate_balance", "aldose_reductase")):
        return "substrate_reduction_or_blocking"
    return "other"


def clean(x: str) -> str:
    return re.sub(r"</?[a-z]+>", "", x).lower()


def main():
    shared, out = Path(sys.argv[1]), Path(sys.argv[2])
    lib = {}
    for f in ("L_nutr.csv", "L_drug.csv"):
        for r in csv.DictReader((shared / "library_v2" / f).open(newline="", encoding="utf-8")):
            lib[r["intervention_id"]] = clean(r["name"])
    rows = list(csv.DictReader((shared / "truth_set.csv").open(newline="", encoding="utf-8")))
    cols = ["truth_id", "gene", "disorder", "disorder_ids", "intervention", "intervention_id", "library", "intervention_class",
            "mechanism_class", "label", "evidence_level", "direction_of_disease_mechanism", "source", "quote", "notes"]
    n = 0
    with out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for r in rows:
            for iid, frag, suffix in MAP[r["truth_id"]]:
                assert iid in lib, f"{iid} not in the frozen library"
                assert frag in lib[iid], f"{r['truth_id']}: {iid} is {lib[iid]!r}, expected {frag!r}"
                note = r["notes"]
                if r["truth_id"] == "T11":
                    note += "; sodium phenylbutyrate is not in L_drug, glycerol phenylbutyrate (prodrug) stands in"
                if r["truth_id"] == "T07":
                    note += "; combination row split into manganese and galactose"
                w.writerow({"truth_id": r["truth_id"] + suffix, "gene": r["gene"], "disorder": "CDG", "disorder_ids": "",
                            "intervention": r["intervention"], "intervention_id": iid,
                            "library": "L_nutr" if iid.startswith("N:") else "L_drug",
                            "intervention_class": r["intervention_class"], "mechanism_class": mech(r["mechanism_class"]),
                            "label": LABEL[r["label"]], "evidence_level": r["evidence_tier"],
                            "direction_of_disease_mechanism": "LoF", "source": "shared/truth_set.csv " + r["source_table_id"],
                            "quote": "", "notes": note})
                n += 1
    print(f"wrote {n} rows to {out}")


if __name__ == "__main__":
    main()
