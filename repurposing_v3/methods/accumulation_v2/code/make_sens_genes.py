"""Gene list of the sensitivity runs: the universe genes that occur in the dev truth, plus the genes with an accumulating metabolite in
the primary run.  Output: build/sens_genes.txt"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import assemble as A  # noqa: E402
import run_screen as RS  # noqa: E402

dev = set(RS.dev_genes())
uni = [x.strip() for x in open(ROOT / "data" / "stage2_genes_symbols.txt") if x.strip()]
recs = A.load_final("primary")
acc = {g for g, r in recs.items() if r["accumulating"]}
genes = sorted(g for g in uni if g in dev or g in acc)
(ROOT / "build" / "sens_genes.txt").write_text("\n".join(genes) + "\n")
print(len(genes), "genes for the sensitivity runs: dev", len([g for g in genes if g in dev]), "accumulating", len([g for g in genes if g in acc]))
