"""Isozyme-compensation candidates: genes whose strict knockout shows a defect that disappears when the
isozymes listed in the Human-GEM GPR are kept (GPR-aware knockout).  Up-regulating or stabilising the isozyme
is a transcriptional / chaperone-type hypothesis; no agent is implied.  Writes results/isozyme_compensation.csv."""
import csv, os, pickle, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import protocol as P, hgem_core as C

system = C.get_system()
covd = pickle.load(open(C.BUILD / "coverage.pkl", "rb"))
cov = covd["res"]
gann = C.gene_annotations()
rows = []
for g in covd["genes"]:
    if not g["cols"] or g["gene"] not in cov:
        continue
    r = cov[g["gene"]]
    ko, gk = r["states"][0.0], r["gprko"]
    lost_ko = [o for o, e in ko.items() if e["lost"]]
    lost_gk = [o for o, e in gk.items() if e["lost"]]
    rescued = [o for o in lost_ko if o not in lost_gk]
    buffered = [c for c in g["cols"] if c not in set(g["cols_gprko"])]
    if not lost_ko or not buffered or not rescued:
        continue
    gprs, iso = [], set()
    for c in buffered:
        gp = system["rxn_info"][c]["gpr"]
        gprs.append(f"{system['rxn_ids'][c]}: {C.sym_gpr(gp, gann)}")
        for e in system["rxn_genes"][c]:
            if e != g["ensembl_model"]:
                iso.add(gann[e]["geneSymbols"] or e)
    rows.append([g["gene"], len(lost_ko), len(lost_gk), ";".join(rescued), ";".join(sorted(iso)), " || ".join(gprs)[:600]])
with open(C.RESULTS / "isozyme_compensation.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["gene", "n_lost_KO", "n_lost_KO_gpr_aware", "objectives_restored_by_isozymes", "isozyme_or_partner_genes", "buffered_reactions_and_GPR"])
    w.writerows(rows)
print(len(rows), "genes with isozyme-buffered defects")
