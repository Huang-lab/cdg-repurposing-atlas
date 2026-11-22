"""Download the public sources used by the cofactor sweep.

Usage (run with the project venv, isolated mode):
    .venv/bin/python -I code/fetch_sources.py uniprot
    .venv/bin/python -I code/fetch_sources.py chebi
    .venv/bin/python -I code/fetch_sources.py ctd
    .venv/bin/python -I code/fetch_sources.py ctd_terms

Only UniProt accessions and public file names are sent.
Each source goes to its own directory under data/.
"""

from __future__ import annotations

import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from common import (  # noqa: E402
    DATA,
    ROOT,
    download_file,
    http_get,
    log_download,
    new_session,
    read_gene_map,
    sha256_bytes,
    utc_now,
)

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
        "ft_binding",
        "keyword",
        "xref_geneid",
        "xref_pdb",
        "length",
        "cc_pathway",
        "cc_subunit",
        "cc_similarity",
        "cc_pharmaceutical",
        "cc_toxic_dose",
    ]
)
UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/accessions"
BATCH = 40


def fetch_uniprot() -> None:
    out_dir = DATA / "uniprot"
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = read_gene_map()
    accessions = sorted({r["uniprot_accession"].strip() for r in rows})
    print(f"{len(accessions)} distinct accessions in the gene map")
    session = new_session()
    entries: dict[str, dict] = {}
    meta: dict = {"batches": [], "requested": accessions}
    for i in range(0, len(accessions), BATCH):
        batch = accessions[i : i + BATCH]
        params = {"accessions": ",".join(batch), "format": "json", "fields": UNIPROT_FIELDS}
        resp = http_get(session, UNIPROT_URL, params=params)
        if resp.status_code != 200:
            raise RuntimeError(f"UniProt HTTP {resp.status_code}: {resp.text[:300]}")
        body = resp.content
        raw_path = out_dir / f"batch_{i // BATCH:02d}.json"
        raw_path.write_bytes(body)
        rec = {
            "url": UNIPROT_URL,
            "n_accessions": len(batch),
            "status": resp.status_code,
            "bytes": len(body),
            "sha256": sha256_bytes(body),
            "uniprot_release": resp.headers.get("X-UniProt-Release"),
            "uniprot_release_date": resp.headers.get("X-UniProt-Release-Date"),
            "api_deployment_date": resp.headers.get("X-API-Deployment-Date"),
            "fetched_utc": utc_now(),
            "dest": str(raw_path.relative_to(ROOT)),
        }
        log_download(rec)
        meta["batches"].append(rec)
        for e in json.loads(body)["results"]:
            entries[e["primaryAccession"]] = e
        print(f"batch {i // BATCH}: {len(batch)} requested, {len(entries)} entries so far")
    missing = [a for a in accessions if a not in entries]
    meta["missing_primary"] = missing
    # A requested accession can be a secondary accession of a merged entry.
    # Retry missing ones one by one through the single-entry endpoint, which follows redirects.
    resolved = {}
    for acc in missing:
        resp = http_get(
            session,
            f"https://rest.uniprot.org/uniprotkb/{acc}.json",
            params={"fields": UNIPROT_FIELDS},
        )
        if resp.status_code == 200:
            e = resp.json()
            entries[e["primaryAccession"]] = e
            resolved[acc] = e["primaryAccession"]
            (out_dir / f"single_{acc}.json").write_bytes(resp.content)
        else:
            resolved[acc] = None
    meta["secondary_resolution"] = resolved
    releases = {b["uniprot_release"] for b in meta["batches"]}
    meta["uniprot_release"] = sorted(r for r in releases if r)
    (out_dir / "uniprot_entries.json").write_text(
        json.dumps({"fields": UNIPROT_FIELDS, "entries": entries}, sort_keys=True), encoding="utf-8"
    )
    (out_dir / "fetch_meta.json").write_text(json.dumps(meta, indent=1, sort_keys=True), encoding="utf-8")
    print("UniProt releases seen:", meta["uniprot_release"], "missing primary:", missing, "resolved:", resolved)


CHEBI_URL = "https://ftp.ebi.ac.uk/pub/databases/chebi/ontology/chebi_lite.obo.gz"


def fetch_chebi() -> None:
    session = new_session()
    rec = download_file(session, CHEBI_URL, DATA / "chebi" / "chebi_lite.obo.gz")
    print(rec)


CTD_FILES = {
    "ctd_ixns": "https://ctdbase.org/reports/CTD_chem_gene_ixns.tsv.gz",
    "ctd_chemicals": "https://ctdbase.org/reports/CTD_chemicals.tsv.gz",
}


def fetch_ctd() -> None:
    session = new_session()
    for _, url in CTD_FILES.items():
        rec = download_file(session, url, DATA / "ctd" / url.rsplit("/", 1)[1])
        print(rec)


def record_ctd_terms() -> None:
    """Copy the license and terms header of the CTD bulk files (the live legal page needs a human check)."""
    import gzip

    out = DATA / "ctd_terms"
    out.mkdir(parents=True, exist_ok=True)
    for name in ("CTD_chem_gene_ixns.tsv.gz", "CTD_chemicals.tsv.gz"):
        lines = []
        with gzip.open(DATA / "ctd" / name, "rt", encoding="utf-8") as fh:
            for line in fh:
                if not line.startswith("#"):
                    break
                lines.append(line.rstrip("\n"))
        (out / f"{name}.header.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("CTD terms headers written to", out)


def main() -> None:
    if len(sys.argv) < 2 or sys.argv[1] not in {"uniprot", "chebi", "ctd", "ctd_terms"}:
        print(__doc__)
        sys.exit(2)
    {"uniprot": fetch_uniprot, "chebi": fetch_chebi, "ctd": fetch_ctd, "ctd_terms": record_ctd_terms}[sys.argv[1]]()


if __name__ == "__main__":
    main()
