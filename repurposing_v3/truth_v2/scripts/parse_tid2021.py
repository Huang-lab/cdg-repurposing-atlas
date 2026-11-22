"""Parse Tables 2 and 3 of PMC8042729 (cached JATS XML) into flat csv files.

Usage: python3 -I parse_tid2021.py <truth_v2 dir>
Writes work/tid2021_table2.csv (disorder, genes cell) and work/tid2021_table3.csv (row id, disorder, strategy,
treatment, level, effect, refs, row_text) where row_text is the cells joined by " | " exactly as verify_quotes renders.
"""
import csv
import html
import os
import re
import sys

T = sys.argv[1]
x = open(os.path.join(T, "cache", "pmc", "PMC8042729.xml"), encoding="utf-8").read()


def cells(row):
    out = []
    for c in re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", row, re.S):
        out.append(re.sub(r"\s+", " ", html.unescape(re.sub("<[^>]+>", " ", c))).strip())
    return out


def table(tid):
    m = re.search(r'<table-wrap[^>]*id="%s".*?</table-wrap>' % tid, x, re.S).group(0)
    return [cells(r) for r in re.findall(r"<tr.*?</tr>", m, re.S)]


t2 = table("Tab2")
with open(os.path.join(T, "work", "tid2021_table2.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["group", "disorder", "genes", "row_text"])
    for r in t2[1:]:
        w.writerow([r[0], r[1], r[2], " | ".join(r)])
t3 = table("Tab3")
with open(os.path.join(T, "work", "tid2021_table3.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["row", "disorder", "strategy", "treatment", "level", "effect", "refs", "row_text"])
    cur = None
    for i, r in enumerate(t3[1:], 1):
        if len(r) == 6:
            cur = r[0]
            d = r
        elif len(r) == 5:
            d = [cur] + r
        elif len(r) == 4:  # continuation row without a reference cell (row 44)
            d = [cur] + r + [""]
        else:
            print("odd row", i, r)
            continue
        w.writerow([i] + d + [" | ".join(r)])
print(len(t2) - 1, len(t3) - 1)
