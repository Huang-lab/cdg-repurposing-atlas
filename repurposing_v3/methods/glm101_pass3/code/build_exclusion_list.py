# Build the fixed exclusion list for the circularity guard (Amendment B): the human gene symbols annotated to
# GO:0006695 (cholesterol biosynthetic process) or GO:0045540 (regulation of cholesterol biosynthetic process),
# descendants included (QuickGO, cached in downloads/quickgo), plus every named gene of notes/documented_values.csv.
import csv, re, sys
G = sys.argv[1]
acc = re.compile(r"^([A-Z][0-9][A-Z0-9]{3}[0-9]|A0A[A-Z0-9]{7})$")
out = {}
for go in ["GO_0006695", "GO_0045540"]:
    for r in csv.DictReader(open(f"{G}/downloads/quickgo/{go}.tsv"), delimiter="\t"):
        s = r["SYMBOL"].strip()
        if s and not acc.match(s):
            out.setdefault(s, set()).add(go.replace("_", ":"))
for r in csv.DictReader(open(f"{G}/notes/documented_values.csv")):
    out.setdefault(r["gene"], set()).add("named_in_paper")
with open(f"{G}/notes/exclusion_list.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["gene", "source", "retrieved"])
    for g in sorted(out):
        w.writerow([g, ";".join(sorted(out[g])), "QuickGO 2026-11-19T21:54:23Z" if any(s.startswith("GO") for s in out[g]) else "notes/documented_values.csv"])
go_only = sorted(g for g, s in out.items() if any(x.startswith("GO") for x in s))
print(len(out), "genes;", len(go_only), "from GO:", " ".join(go_only))
