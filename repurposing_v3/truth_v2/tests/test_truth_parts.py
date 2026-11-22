"""Known-answer checks of the Stage B parsers, mappings and assembly.

Usage: python3 -I tests/test_truth_parts.py <repurposing root>
"""
import csv
import os
import sys

ROOT = sys.argv[1]
T = os.path.join(ROOT, "truth_v2")
sys.path.insert(0, os.path.join(T, "scripts"))
import textnorm  # noqa: E402

fails = []


def check(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg)
    if not cond:
        fails.append(msg)


# textnorm: whitespace, entities and table cells
check(textnorm.render("<td>a &amp; b</td><td> c\n d </td>") .strip() == "a & b | c d |", "render joins cells and unescapes")
check(textnorm.norm("x – y") == "x - y", "norm maps nbsp and en dash")
# parsed Treatable-ID tables
t3 = list(csv.DictReader(open(os.path.join(T, "work", "tid2021_table3.csv"))))
check(len(t3) == 193, "Table 3 has 193 therapy rows")
r45 = [r for r in t3 if r["row"] == "45"][0]
check(r45["disorder"] == "Biotinidase deficiency" and r45["treatment"] == "Biotin" and r45["level"] == "2c",
      "Table 3 row 45 is biotin for biotinidase deficiency, level 2c")
check(any(r["row"] == "44" for r in t3), "row 44 without a reference cell is kept")
# mapping known answers
m = {r["name"]: r for r in csv.DictReader(open(os.path.join(T, "work", "map_all.csv")))}
check(m["biotin"]["library"] == "L_nutr", "biotin maps to L_nutr")
check(m["miglustat"]["library"] == "L_drug", "miglustat maps to L_drug")
check(m["sodium phenylbutyrate"]["library"] == "out_of_library", "sodium phenylbutyrate is out of library")
# assembled truth
rows = list(csv.DictReader(open(os.path.join(T, "private_out", "truth_v2_all.csv"))))
cdg = {r["hgnc_symbol"] for r in csv.DictReader(open(os.path.join(ROOT, "shared", "library_v2", "gene_universe.csv")))
       if r["in_cdg198"] == "yes"}
check(not any(r["gene"] in cdg for r in rows), "no CDG gene in the truth table")
check(any(r["gene"] == "BTD" and r["intervention"].lower() == "biotin" and r["label"] == "positive_strict" for r in rows),
      "BTD-biotin is positive_strict")
check(any(r["gene"] == "PAH" and r["intervention"].lower() == "phenylalanine" and r["label"] == "contraindicated" for r in rows),
      "PAH-phenylalanine is contraindicated")
check(not any(r["gene"] == "ARG1" and r["intervention"].lower() == "arginine" and r["label"].startswith("positive") for r in rows),
      "ARG1-arginine is not a positive")
pos = [r for r in rows if r["label"].startswith("positive")]
check(len(pos) >= 250 and len({r["gene"] for r in pos}) >= 100, "at least 250 positives over 100 genes")
check(sum(r["label"] == "contraindicated" for r in rows) >= 40, "at least 40 contraindicated pairs")
print("ALL PASS" if not fails else f"FAILED {len(fails)}")
sys.exit(1 if fails else 0)
