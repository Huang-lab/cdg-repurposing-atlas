"""Data manifest: path, size, SHA-256 and source of every downloaded or copied input (data/manifest.tsv)."""
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCES = {
    "humangem_v2.1.1": ("copied from metabolic/data/humangem_v2.1.1 (first program; GitHub SysBioChalmers/Human-GEM tag v2.1.1)", "2026-11-19"),
    "uniprot_human_reviewed": ("https://rest.uniprot.org/uniprotkb/stream?query=organism_id:9606+AND+reviewed:true (release 2026_04)", "2026-11-19"),
    "uniprot_cdg_from_cofactors": ("copied from cofactors/data/uniprot (first program; rest.uniprot.org release 2026_04)", "2026-11-19"),
    "hgnc": ("https://rest.genenames.org/fetch/symbol/<symbol>", "2026-11-19"),
    "pubmed": ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/ (esearch, efetch abstracts)", "2026-11-19"),
}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


rows = []
for p in sorted((ROOT / "data").rglob("*")):
    if p.is_file() and p.name != "manifest.tsv":
        top = p.relative_to(ROOT / "data").parts[0]
        src, date = SOURCES.get(top, ("", ""))
        rows.append((str(p.relative_to(ROOT)), p.stat().st_size, sha(p), src, date))
with open(ROOT / "data" / "manifest.tsv", "w") as f:
    f.write("path\tbytes\tsha256\tsource\tretrieved\n")
    for r in rows:
        f.write("\t".join(map(str, r)) + "\n")
print(len(rows), "files")
