"""Download and cache the public sources of the v2 cofactor sweep.

Usage (project venv, isolated mode):
    .venv/bin/python -I code/fetch_v2.py universe     # interim or frozen gene universe -> build/universe.csv
    .venv/bin/python -I code/fetch_v2.py uniprot      # UniProt JSON for every accession of the universe (cached per batch)
    .venv/bin/python -I code/fetch_v2.py humsavar     # UniProt humsavar.txt (disease variants)
    .venv/bin/python -I code/fetch_v2.py clinvar      # NCBI ClinVar variant_summary.txt.gz
    .venv/bin/python -I code/fetch_v2.py alphafold    # AlphaFold DB models for the accessions in build/structure_targets.txt

Only public identifiers (UniProt accessions, file names) are sent, with the generic User-Agent.
Every request is logged to logs/downloads.jsonl.
A rerun reuses the caches and needs no network unless a cache entry is missing.
"""

from __future__ import annotations

import csv
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from common import (  # noqa: E402
    BUILD,
    DATA,
    ROOT,
    SHARED,
    download_file,
    http_get,
    log_download,
    new_session,
    sha256_bytes,
    utc_now,
)

HUMANGEM_GENES = ROOT.parent / "metabolic" / "data" / "humangem_v2.1.1" / "genes.tsv"
CDG_UNIVERSE = SHARED / "cdg_gene_universe_v2.csv"
FROZEN_UNIVERSE = SHARED / "library_v2" / "gene_universe.csv"

UNIPROT_FIELDS = ",".join(
    [
        "accession",
        "id",
        "reviewed",
        "gene_primary",
        "gene_names",
        "protein_name",
        "organism_id",
        "ec",
        "cc_cofactor",
        "cc_activity_regulation",
        "cc_catalytic_activity",
        "cc_function",
        "cc_subcellular_location",
        "cc_disease",
        "ft_binding",
        "ft_act_site",
        "ft_site",
        "ft_variant",
        "keyword",
        "xref_geneid",
        "xref_pdb",
        "xref_alphafolddb",
        "length",
        "sequence",
        "cc_pathway",
    ]
)
UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/accessions"
BATCH = 50


def build_universe() -> None:
    """Write build/universe.csv (gene, accession, entrez, source).

    The frozen universe of the coordinator is used when it exists.
    Before that, the interim universe is the union of the Human-GEM 2.1.1 genes and the CDG genes.
    """
    rows: dict[str, dict] = {}
    if FROZEN_UNIVERSE.exists():
        with open(FROZEN_UNIVERSE, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                acc = (r.get("uniprot_acc") or r.get("uniprot_accession") or r.get("uniprot_ids") or "").split("|")[0]
                acc = acc.split(";")[0].strip()
                gene = r.get("hgnc_symbol") or r["gene"]
                rows[gene] = {
                    "gene": gene,
                    "accession": acc,
                    "entrez": r.get("entrez_id", ""),
                    "source": "library_v2/gene_universe.csv;direction=" + r.get("default_direction", ""),
                }
        src = "frozen"
    else:
        with open(HUMANGEM_GENES, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                sym = r["geneSymbols"].strip()
                if not sym:
                    continue
                rows[sym] = {
                    "gene": sym,
                    "accession": r["geneUniProtID"].split(";")[0].strip(),
                    "entrez": r["geneEntrezID"].split(";")[0].strip(),
                    "source": "Human-GEM 2.1.1",
                }
        with open(CDG_UNIVERSE, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                acc = r["uniprot_ids"].split("|")[0].split(";")[0].strip()
                if r["gene"] in rows:
                    rows[r["gene"]]["source"] += ";CDG"
                    if not rows[r["gene"]]["accession"]:
                        rows[r["gene"]]["accession"] = acc
                else:
                    rows[r["gene"]] = {"gene": r["gene"], "accession": acc, "entrez": r["entrez_id"], "source": "CDG"}
        src = "interim"
    BUILD.mkdir(parents=True, exist_ok=True)
    out = sorted(rows.values(), key=lambda x: x["gene"])
    with open(BUILD / "universe.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["gene", "accession", "entrez", "source"], lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print(f"{src} universe: {len(out)} genes, {sum(1 for r in out if r['accession'])} with an accession")


def read_universe() -> list[dict]:
    with open(BUILD / "universe.csv", newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def fetch_uniprot() -> None:
    out_dir = DATA / "uniprot"
    out_dir.mkdir(parents=True, exist_ok=True)
    cache_path = out_dir / "entries.json"
    cache = json.loads(cache_path.read_text(encoding="utf-8")) if cache_path.exists() else {"entries": {}, "asked": {}}
    accs = sorted({r["accession"] for r in read_universe() if r["accession"]})
    todo = [a for a in accs if a not in cache["asked"]]
    print(f"{len(accs)} accessions, {len(todo)} not yet cached")
    session = new_session()
    meta_path = out_dir / "fetch_meta.jsonl"
    for i in range(0, len(todo), BATCH):
        batch = todo[i : i + BATCH]
        params = {"accessions": ",".join(batch), "format": "json", "fields": UNIPROT_FIELDS}
        resp = http_get(session, UNIPROT_URL, params=params)
        if resp.status_code != 200:
            raise RuntimeError(f"UniProt HTTP {resp.status_code}: {resp.text[:300]}")
        body = resp.content
        rec = {
            "url": UNIPROT_URL,
            "n_accessions": len(batch),
            "first": batch[0],
            "status": resp.status_code,
            "bytes": len(body),
            "sha256": sha256_bytes(body),
            "uniprot_release": resp.headers.get("X-UniProt-Release"),
            "uniprot_release_date": resp.headers.get("X-UniProt-Release-Date"),
            "fetched_utc": utc_now(),
        }
        log_download(rec)
        with open(meta_path, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec, sort_keys=True) + "\n")
        got = {e["primaryAccession"]: e for e in json.loads(body)["results"]}
        for a in batch:
            if a in got:
                cache["entries"][a] = got[a]
                cache["asked"][a] = a
            else:
                # secondary accession or obsolete: try the single-entry endpoint, which follows merges
                r2 = http_get(session, f"https://rest.uniprot.org/uniprotkb/{a}.json", params={"fields": UNIPROT_FIELDS})
                if r2.status_code == 200 and r2.json().get("primaryAccession"):
                    e = r2.json()
                    cache["entries"][a] = e
                    cache["asked"][a] = e["primaryAccession"]
                else:
                    cache["asked"][a] = None
                time.sleep(0.5)
        cache_path.write_text(json.dumps(cache, sort_keys=True), encoding="utf-8")
        print(f"batch {i // BATCH}: {len(cache['entries'])} entries cached")
        time.sleep(0.6)
    missing = sorted(a for a, v in cache["asked"].items() if v is None)
    print("unresolved accessions:", missing)


HUMSAVAR_URL = "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/variants/humsavar.txt"
CLINVAR_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"


def fetch_humsavar() -> None:
    dest = DATA / "humsavar" / "humsavar.txt"
    if dest.exists():
        print("cached", dest)
        return
    print(download_file(new_session(), HUMSAVAR_URL, dest))


def fetch_clinvar() -> None:
    dest = DATA / "clinvar" / "variant_summary.txt.gz"
    if dest.exists():
        print("cached", dest)
        return
    print(download_file(new_session(), CLINVAR_URL, dest, timeout=1800))


AF_API = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"


def fetch_alphafold() -> None:
    """AlphaFold DB model (PDB format) for each accession in build/structure_targets.txt."""
    targets = [x.strip() for x in (BUILD / "structure_targets.txt").read_text().split() if x.strip()]
    out = DATA / "alphafold"
    out.mkdir(parents=True, exist_ok=True)
    session = new_session()
    n_new = 0
    for acc in targets:
        meta = out / f"{acc}.api.json"
        if not meta.exists():
            resp = http_get(session, AF_API.format(acc=acc))
            log_download({"url": AF_API.format(acc=acc), "status": resp.status_code, "fetched_utc": utc_now()})
            meta.write_text(resp.text if resp.status_code == 200 else json.dumps({"status": resp.status_code}))
            time.sleep(0.5)
        info = json.loads(meta.read_text())
        if not isinstance(info, list) or not info:
            continue
        # canonical full-length model: the entry whose uniprotAccession equals acc and has a pdbUrl
        cand = [x for x in info if x.get("uniprotAccession") == acc and x.get("pdbUrl")]
        if not cand:
            continue
        url = cand[0]["pdbUrl"]
        dest = out / f"{acc}.pdb"
        if dest.exists():
            continue
        download_file(session, url, dest)
        n_new += 1
        time.sleep(0.5)
    print(f"{len(targets)} targets, {n_new} new models")


def main() -> None:
    cmds = {
        "universe": build_universe,
        "uniprot": fetch_uniprot,
        "humsavar": fetch_humsavar,
        "clinvar": fetch_clinvar,
        "alphafold": fetch_alphafold,
    }
    if len(sys.argv) < 2 or sys.argv[1] not in cmds:
        print(__doc__)
        sys.exit(2)
    cmds[sys.argv[1]]()


if __name__ == "__main__":
    main()
