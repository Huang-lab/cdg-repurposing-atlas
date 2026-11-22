# Assemble every documented GLM101 treated-versus-untreated protein statement of Budhraja et al. 2024 (PMID 38733638)
# into one table, then split the named genes into a selection set and a hold-out set with a fixed seed.
# Written and run in Stage 1, before any PXD050018 abundance value was read.
import csv, math, random, sys
G = sys.argv[1]
SEED = 20261119
rows = []
def add(disease, gene, kind, value, source, quote, unc):
    rows.append(dict(disease=disease, gene=gene, kind=kind, value=value, source=source, quote=quote, uncertainty_log2=unc))

# Text, exact fold changes (PMC11166087 Results 3.1, 3.3, 3.5)
add("PMM2", "HMGCR", "exact", round(math.log2(3.6), 3), "text 3.1", "increased by 3.6-fold in PMM2-CDG fibroblasts upon GLM101 treatment", 0.05)
add("ALG2", "HMGCR", "exact", round(math.log2(3.4), 3), "text 3.3", "which was increased 3.4-fold upon treatment", 0.05)
add("ALG11", "HMGCR", "exact", round(math.log2(4.2), 3), "text 3.5", "HMGCR was increased (4.2-fold) in treated ALG11-CDG fibroblasts", 0.05)
# Text, "more than 2-fold" increases (lower bound log2FC >= 1)
for g in ["BACE1", "SEMA7A", "APCDD1L", "AKR7A3", "FDFT1", "LDLR"]:
    add("PMM2", g, "up_gt2fold", 1.0, "text 3.1", "Other proteins which were increased upon treatment by more than 2-fold included ...", 0.0)
for g in ["FADS2", "FDFT1", "SQLE", "LDLR"]:
    add("ALG2", g, "up_gt2fold", 1.0, "text 3.3", "Other abundant proteins with >2-fold increase was ...", 0.0)
    add("ALG11", g, "up_gt2fold", 1.0, "text 3.5", "The other top regulated proteins with >2-fold change included ...", 0.0)
# Text, top decreased (direction only)
for g in ["SSR2", "SEMA3D", "C1S", "DNAJB9"]:
    add("PMM2", g, "down", -1, "text 3.1", "the top significantly downregulated proteins included ...", None)
for g in ["C1S", "SERPINB2"]:
    add("ALG2", g, "down", -1, "text 3.3", "The top downregulated proteins included ...", None)
for g in ["ALDH1A3", "SERPINB2"]:
    add("ALG11", g, "down", -1, "text 3.5", "The top downregulated proteins were ...", None)
# Discussion: consistent increase in all CDG samples; unchanged glycosylation biomarkers
for d in ["PMM2", "ALG2", "ALG11"]:
    for g in ["HMGCR", "BACE1", "LDLR"]:
        add(d, g, "up", 1, "discussion", "consistent upregulation of certain proteins across all CDG samples ... HMGCR, BACE1, and LDLR", None)
    for g in ["LAMP2", "ICAM1"]:
        add(d, g, "unchanged", 0, "discussion", "abundance levels of ... LAMP2 and ICAM1, remained largely unchanged following treatment", None)
# Volcano plots, digitised (dot centroid snapped by code/volcano_snap.py; HMGCR reproduces the text values within 0.01)
for fig, dis in [("fig2A", "PMM2"), ("figS1A", "ALG2"), ("figS4A", "ALG11")]:
    for line in open(f"{G}/notes/{fig}_values.tsv"):
        g, px, py, fc, nlp, n = line.rstrip("\n").split("\t")
        if fc == "NA": continue
        add(dis, g, "volcano", float(fc), f"{fig} digitised", f"-log10 p = {nlp}", 0.05)
# Heatmaps, digitised (per sample, row-scaled by the authors)
heat = {}
for r in csv.DictReader(open(f"{G}/notes/heatmap_values.csv")):
    heat.setdefault((r["disease"], r["protein"]), {})[r["column"]] = float(r["value_0min_1max"])
for (dis, g), v in heat.items():
    t = [x for k, x in v.items() if k.endswith("_T")]; u = [x for k, x in v.items() if k.endswith("_U")]
    diff = sum(t) / len(t) - sum(u) / len(u)
    add(dis, g, "heatmap", round(diff, 3), {"PMM2": "Fig2B", "ALG2": "FigS1B", "ALG11": "FigS4B"}[dis] + " digitised",
        "row-scaled per-sample heatmap; value = mean treated minus mean untreated on the 0-1 colour scale", None)

# Gene-level split. The orientation core is always in the selection set.
CORE = ["HMGCR", "LDLR", "FDFT1", "SQLE"]
genes = sorted({r["gene"] for r in rows})
numeric = sorted({r["gene"] for r in rows if r["kind"] in ("exact", "volcano")} - set(CORE))
other = sorted(set(genes) - set(numeric) - set(CORE))
rng = random.Random(SEED)
hold = set()
for stratum in (numeric, other):
    s = stratum[:]; rng.shuffle(s)
    k = math.ceil(0.4 * len(s))
    hold |= set(s[:k])
split = {g: ("holdout" if g in hold else "selection") for g in genes}
with open(f"{G}/notes/documented_values.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()) + ["set"])
    w.writeheader()
    for r in rows:
        w.writerow({**r, "set": split[r["gene"]]})
with open(f"{G}/notes/holdout_split.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["gene", "set", "is_core", "has_numeric_value"])
    for g in genes:
        w.writerow([g, split[g], g in CORE, g in numeric or g in CORE])
n_hold = sum(v == "holdout" for v in split.values())
print("documented rows", len(rows), "genes", len(genes), "holdout genes", n_hold, f"({n_hold/len(genes):.2f})",
      "numeric non-core genes", len(numeric), "holdout among them", len(hold & set(numeric)))
