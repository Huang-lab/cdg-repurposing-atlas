"""Data manifest: source, retrieval date, size and SHA-256 of every input (written to data/manifest.tsv)."""
import hashlib
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SHARED = ROOT.parent / "shared"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


rows = []
retr = "2026-11-20"
for p in sorted((ROOT / "data" / "chembl_mech").glob("mechanism_*.json")):
    rows.append((p, "https://www.ebi.ac.uk/chembl/api/data/mechanism.json?limit=1000&offset=" + p.stem.split("_")[1].lstrip("0").rjust(1, "0"), retr))
for p in sorted((ROOT / "data" / "chembl_mech").glob("targets_*.json")):
    rows.append((p, "https://www.ebi.ac.uk/chembl/api/data/target.json?target_chembl_id__in=<40 ids> (page " + p.stem.split("_")[1] + ")", retr))
for rel, src, date in [
    ("data/chembl_37/chembl_uniprot_mapping.txt", "ChEMBL release 37 chembl_uniprot_mapping.txt (copied from ../metabolic/data/chembl_37)", "2026-11-19"),
    ("data/chembl_37/checksums.txt", "ChEMBL release 37 checksums (copied from ../metabolic/data/chembl_37)", "2026-11-19"),
    ("data/humangem_v2.1.1/genes.tsv", "Human-GEM v2.1.1 genes.tsv (copied from ../metabolic_v2/data)", "2026-11-19"),
    ("data/humangem_v2.1.1/metabolites.tsv", "Human-GEM v2.1.1 metabolites.tsv (copied)", "2026-11-19"),
    ("data/humangem_v2.1.1/reactions.tsv", "Human-GEM v2.1.1 reactions.tsv (copied)", "2026-11-19"),
    ("data/model/Human-GEM_cdgx.xml", "frozen extended model, ../metabolic_v2/build (EXTENSION_FROZEN.json)", "2026-11-20"),
    ("data/model/patch.tsv", "frozen extension patch, ../metabolic_v2/extension", "2026-11-20"),
    ("data/model/EXTENSION_FROZEN.json", "extension freeze record, ../metabolic_v2/extension", "2026-11-20"),
    ("build/cdgx_primary.pkl", "pickled cobra model of the frozen extension, ../metabolic_v2/build", "2026-11-20"),
    ("data/stage2_genes_symbols.txt", "universe, ../metabolic_v2/build/stage2_genes_symbols.txt", "2026-11-19"),
    ("data/stage2_genes_ensembl.txt", "universe (Ensembl), ../metabolic_v2/build", "2026-11-19"),
]:
    rows.append((ROOT / rel, src, date))
for rel in ["library_v2/L_drug.csv", "library_v2/gene_universe.csv", "library_v2/equivalence.csv", "library_v2/baseline_adjacency.csv.gz",
            "library_v2/truth_cdg33_mapped.csv", "library_v2/LIBRARY_FROZEN.json", "truth_v2_dev.csv", "harness/score.py"]:
    rows.append((SHARED / rel, "shared/" + rel + " (read in place, not copied)", "2026-11-19"))
with open(ROOT / "data" / "manifest.tsv", "w", encoding="utf-8") as f:
    f.write("path\tsource\tretrieved\tbytes\tsha256\n")
    for p, src, d in rows:
        if p.exists():
            f.write(f"{p.relative_to(ROOT.parent) if SHARED in p.parents else p.relative_to(ROOT)}\t{src}\t{d}\t{p.stat().st_size}\t{sha(p)}\n")
print("manifest rows", len(rows))
