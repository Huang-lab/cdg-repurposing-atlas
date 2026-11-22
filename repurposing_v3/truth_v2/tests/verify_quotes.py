"""Verify the truth table: quotes, schema, vocabularies, library ids, CDG exclusion and duplicates.

Usage: python3 -I tests/verify_quotes.py <repurposing root> [truth csv]
Every row's quote (each " [...] " fragment) must occur, after whitespace normalisation, in the cached source document
named for its source in work/source_index.csv.  Also checks rejected_candidates.csv and cdg_overlap.csv quotes.
Exit code 0 only if every check passes.
"""
import csv
import os
import sys

ROOT = sys.argv[1]
T = os.path.join(ROOT, "truth_v2")
sys.path.insert(0, os.path.join(T, "scripts"))
import textnorm  # noqa: E402

TRUTH = sys.argv[2] if len(sys.argv) > 2 else os.path.join(T, "private_out", "truth_v2_all.csv")
FIELDS = ["truth_id", "gene", "disorder", "disorder_ids", "intervention", "intervention_id", "library",
          "intervention_class", "mechanism_class", "label", "evidence_level", "direction_of_disease_mechanism",
          "source", "quote", "notes"]
LABELS = {"positive_strict", "positive_weak", "contraindicated", "symptomatic", "no_benefit"}
MECH = {"product_replacement_or_bypass", "cofactor_or_vitamin_responsive", "substrate_reduction_or_blocking",
        "detox_or_scavenger", "chaperone_or_stabilizer", "transport_or_uptake_support", "other"}
src_idx = {r["source"]: os.path.join(T, r["cache_file"]) for r in csv.DictReader(open(os.path.join(T, "work", "source_index.csv")))}
lib = os.path.join(ROOT, "shared", "library_v2")
ids = {"L_nutr": {r["intervention_id"] for r in csv.DictReader(open(os.path.join(lib, "L_nutr.csv")))},
       "L_drug": {r["intervention_id"] for r in csv.DictReader(open(os.path.join(lib, "L_drug.csv")))}}
cdg = {r["hgnc_symbol"] for r in csv.DictReader(open(os.path.join(lib, "gene_universe.csv"))) if r["in_cdg198"] == "yes"}

errors = []


def err(msg):
    errors.append(msg)


def check_quote(tag, source, quote):
    path = src_idx.get(source)
    if not path or not os.path.exists(path):
        err(f"{tag}: no cached document for source {source!r}")
        return
    if not quote.strip():
        err(f"{tag}: empty quote")
        return
    for frag, ok in textnorm.quote_ok(path, quote):
        if not ok:
            err(f"{tag}: quote fragment not found: {frag[:120]!r}")


rows = list(csv.DictReader(open(TRUTH, newline="", encoding="utf-8")))
if not rows or list(rows[0].keys()) != FIELDS:
    err("schema: columns differ from SPEC section 3")
seen_ids, seen_pairs = set(), set()
for r in rows:
    t = r["truth_id"]
    if t in seen_ids:
        err(f"{t}: duplicate truth_id")
    seen_ids.add(t)
    for k in ["gene", "disorder", "intervention", "library", "label", "evidence_level", "source", "quote"]:
        if not r[k].strip():
            err(f"{t}: empty {k}")
    if r["label"] not in LABELS:
        err(f"{t}: bad label {r['label']}")
    if r["label"].startswith("positive") and r["mechanism_class"] not in MECH:
        err(f"{t}: bad mechanism_class {r['mechanism_class']!r}")
    if not r["label"].startswith("positive") and r["mechanism_class"] not in MECH | {""}:
        err(f"{t}: bad mechanism_class {r['mechanism_class']!r}")
    if r["library"] in ids:
        if r["intervention_id"] not in ids[r["library"]]:
            err(f"{t}: intervention_id {r['intervention_id']} not in {r['library']}")
    elif r["library"] == "out_of_library":
        if r["intervention_id"]:
            err(f"{t}: out_of_library row has an intervention_id")
    else:
        err(f"{t}: bad library {r['library']}")
    if r["gene"] in cdg:
        err(f"{t}: CDG gene {r['gene']} must not be in the truth table")
    if chr(0x2014) in "".join(r.values()):
        err(f"{t}: em dash present")
    kind = "pos" if r["label"].startswith("positive") else r["label"]
    pair = (r["gene"], r["intervention_id"] or r["intervention"].lower(), kind)
    if pair in seen_pairs:
        err(f"{t}: duplicate pair {pair}")
    seen_pairs.add(pair)
    check_quote(t, r["source"], r["quote"])

for name in ["rejected_candidates.csv", "cdg_overlap.csv"]:
    p = os.path.join(T, "private_out", name)
    if os.path.exists(p):
        for i, r in enumerate(csv.DictReader(open(p, encoding="utf-8")), 1):
            check_quote(f"{name}:{i}", r["source"], r["quote"])

print(f"rows checked: {len(rows)}")
for e in errors:
    print("FAIL", e)
print("ALL PASS" if not errors else f"FAILED {len(errors)}")
sys.exit(1 if errors else 0)
