"""Download the public inputs of the MATRIX arm into data/<source>/ and write data/MANIFEST.tsv (url, retrieval time, bytes, sha256).

Only fixed public file URLs are requested (no query, no project information); the generic User-Agent is used; one request per file;
files that already exist on disk are kept (a rerun needs no network). Every download is untrusted data: it is parsed later with python -I.
The MATRIX score tables themselves are read from the first program's copy (../kg_controls/data, read only) and are not downloaded again.
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import pathlib
import sys
import time

import requests

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
UA = {"User-Agent": "generic-client"}

FILES = [
    # (folder, file name, url, reason)
    ("orphadata", "en_product6.xml", "https://www.orphadata.com/data/xml/en_product6.xml",
     "Orphanet gene-disease associations (Orphadata product 6)"),
    ("mondo", "mondo.sssom.tsv", "https://raw.githubusercontent.com/monarch-initiative/mondo/master/src/ontology/mappings/mondo.sssom.tsv",
     "MONDO cross-references (SSSOM): Orphanet and OMIM codes to MONDO identifiers"),
    ("chebi", "database_accession.tsv.gz", "https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/database_accession.tsv.gz",
     "ChEBI cross-references (ChEMBL, PubChem, DrugBank accessions)"),
    ("chebi", "compounds.tsv.gz", "https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/compounds.tsv.gz",
     "ChEBI compound names and parent links"),
    ("monarch", "gene_disease.9606.tsv.gz", "https://data.monarchinitiative.org/monarch-kg/latest/tsv/gene_associations/gene_disease.9606.tsv.gz",
     "Monarch KG bulk file: causal human gene-disease associations (MONDO disease identifiers)"),
    ("monarch", "metadata.yaml", "https://data.monarchinitiative.org/monarch-kg/latest/metadata.yaml",
     "Monarch KG release metadata (version, sources)"),
    ("chebi", "structures.tsv.gz", "https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/structures.tsv.gz",
     "ChEBI InChIKeys, to map MATRIX drugs (ChEBI identifiers) to library InChIKeys"),
]


def sha256(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    manifest = DATA / "MANIFEST.tsv"
    old = {}
    if manifest.exists():
        for r in csv.DictReader(open(manifest, newline="", encoding="utf-8"), delimiter="\t"):
            old[(r["folder"], r["file"])] = r
    rows = []
    for folder, name, url, reason in FILES:
        d = DATA / folder
        d.mkdir(parents=True, exist_ok=True)
        p = d / name
        if p.exists() and (folder, name) in old:
            rows.append(old[(folder, name)])
            continue
        t0 = time.time()
        with requests.get(url, headers=UA, stream=True, timeout=300) as r:
            r.raise_for_status()
            tmp = p.with_suffix(p.suffix + ".part")
            with open(tmp, "wb") as fh:
                for chunk in r.iter_content(1 << 20):
                    fh.write(chunk)
            tmp.replace(p)
            lm = r.headers.get("Last-Modified", "")
        rows.append({"folder": folder, "file": name, "url": url,
                     "retrieved_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                     "last_modified_header": lm, "bytes": p.stat().st_size, "sha256": sha256(p), "reason": reason})
        print(f"fetched {folder}/{name} {p.stat().st_size} bytes in {time.time() - t0:.0f}s", flush=True)
        write_manifest(manifest, rows)
        time.sleep(1.0)
    write_manifest(manifest, rows)


def write_manifest(manifest, rows):
    with open(manifest, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["folder", "file", "url", "retrieved_utc", "last_modified_header", "bytes", "sha256", "reason"],
                           delimiter="\t")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
