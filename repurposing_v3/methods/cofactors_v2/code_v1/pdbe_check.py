"""Stage 6 (optional cross-check): PDBe ligand records for cofactor and metal candidates.

For every gene with a UniProt-derived metal or cofactor candidate, up to MAX_ENTRIES of its best
PDB structures (PDBe best_structures order) are checked for a bound ligand of the matching chemical
component in a chain that maps to the gene's accession.
This is an annotation column only: it never changes a tier, a rank or a direction.

Usage:
    .venv/bin/python -I code/pdbe_check.py fetch    # downloads and caches PDBe responses
    .venv/bin/python -I code/pdbe_check.py merge    # writes results/pdbe_ligand_check.csv and fills the table column
Only UniProt accessions and PDB ids are sent, with the generic User-Agent.
"""

from __future__ import annotations

import csv
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from common import (  # noqa: E402
    DATA,
    RESULTS,
    ROOT,
    http_get,
    log_download,
    new_session,
    sha256_bytes,
    utc_now,
    write_csv,
)

MAX_ENTRIES = 8
PDBE = "https://www.ebi.ac.uk/pdbe/api"
FAMILY_COMP = {
    "manganese": {"MN"},
    "zinc": {"ZN"},
    "copper": {"CU", "CU1"},
    "iron": {"FE", "FE2"},
    "cobalt": {"CO"},
    "nickel": {"NI"},
    "vitamin_B3": {"NAD", "NAP", "NDP", "NAI", "NAJ"},
    "vitamin_B2": {"FAD", "FMN"},
    "vitamin_B5": {"COA"},
    "vitamin_B6": {"PLP"},
    "vitamin_B1": {"TPP"},
    "vitamin_B7": {"BTN"},
    "heme_iron": {"HEM", "HEC", "HEA"},
}
UNIPROT_KINDS = {"cofactor_comment", "binding_ligand", "cosubstrate_cofactor"}
CACHE = DATA / "pdbe"


def read_table():
    with open(RESULTS / "gene_cofactor_table.csv", newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def targets(table):
    """accession -> set of families to check."""
    out: dict[str, set[str]] = {}
    for r in table:
        if r["family"] in FAMILY_COMP and UNIPROT_KINDS & set(r["evidence_kinds"].split(";")):
            out.setdefault(r["uniprot_accession"], set()).add(r["family"])
    return out


def cached_get(session, kind: str, key: str, url: str):
    path = CACHE / kind / f"{key}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8")), False
    path.parent.mkdir(parents=True, exist_ok=True)
    resp = http_get(session, url, timeout=60)
    body = resp.content
    log_download(
        {
            "url": url,
            "status": resp.status_code,
            "bytes": len(body),
            "sha256": sha256_bytes(body),
            "fetched_utc": utc_now(),
            "dest": str(path.relative_to(ROOT)),
        }
    )
    if resp.status_code == 200:
        path.write_bytes(body)
        time.sleep(0.12)
        return json.loads(body), True
    path.write_text(json.dumps({"_status": resp.status_code}), encoding="utf-8")
    time.sleep(0.12)
    return {"_status": resp.status_code}, True


def entries_for(session, acc: str) -> list[tuple[str, set[str]]]:
    """Up to MAX_ENTRIES (pdb id, chains mapped to acc) in PDBe best_structures order."""
    d, _ = cached_get(session, "best_structures", acc, f"{PDBE}/mappings/best_structures/{acc}")
    rows = d.get(acc, []) if isinstance(d, dict) else []
    order: list[str] = []
    chains: dict[str, set[str]] = {}
    for r in rows:
        pid = r["pdb_id"]
        if pid not in chains:
            order.append(pid)
            chains[pid] = set()
        chains[pid].add(r["chain_id"])
    return [(p, chains[p]) for p in order[:MAX_ENTRIES]]


def fetch() -> None:
    session = new_session()
    table = read_table()
    tg = targets(table)
    print(f"{len(tg)} accessions to cross-check")
    n_calls = 0
    for acc in sorted(tg):
        for pid, _ in entries_for(session, acc):
            _, fresh = cached_get(session, "ligand_monomers", pid, f"{PDBE}/pdb/entry/ligand_monomers/{pid}")
            n_calls += fresh
    print("new ligand calls", n_calls)


def merge() -> None:
    session = new_session()
    table = read_table()
    tg = targets(table)
    rows = []
    support: dict[tuple[str, str], str] = {}
    for acc in sorted(tg):
        ents = entries_for(session, acc)
        lig_by_entry = {}
        for pid, chains in ents:
            d, _ = cached_get(session, "ligand_monomers", pid, f"{PDBE}/pdb/entry/ligand_monomers/{pid}")
            comps = set()
            for lig in d.get(pid, []) if isinstance(d, dict) else []:
                if lig.get("chain_id") in chains:
                    comps.add(lig.get("chem_comp_id"))
            lig_by_entry[pid] = comps
        gene = next(r["gene"] for r in table if r["uniprot_accession"] == acc)
        for fam in sorted(tg[acc]):
            comp_ids = FAMILY_COMP[fam]
            with_lig = [p for p, c in lig_by_entry.items() if c & comp_ids]
            if not ents:
                msg = "no PDB structure in PDBe best_structures"
            else:
                msg = f"{'/'.join(sorted(comp_ids))} bound in {len(with_lig)} of {len(ents)} checked entries" + (
                    f" ({', '.join(with_lig[:3])})" if with_lig else ""
                )
            support[(acc, fam)] = msg
            rows.append(
                {
                    "gene": gene,
                    "uniprot_accession": acc,
                    "family": fam,
                    "chem_comp_ids": "/".join(sorted(comp_ids)),
                    "n_entries_checked": len(ents),
                    "n_entries_with_ligand_in_mapped_chain": len(with_lig),
                    "entries_with_ligand": ";".join(with_lig),
                    "entries_checked": ";".join(p for p, _ in ents),
                    "summary": msg,
                }
            )
    write_csv(RESULTS / "pdbe_ligand_check.csv", rows, list(rows[0].keys()))
    # fill the table column (annotation only)
    with open(RESULTS / "gene_cofactor_table.csv", newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh)
        cols = rd.fieldnames
        trows = list(rd)
    for r in trows:
        r["pdb_ligand_support"] = support.get((r["uniprot_accession"], r["family"]), r["pdb_ligand_support"])
    write_csv(RESULTS / "gene_cofactor_table.csv", trows, cols)
    n_sup = sum(1 for r in rows if r["n_entries_with_ligand_in_mapped_chain"] > 0)
    print(f"{len(rows)} gene-family pairs checked; {n_sup} with the ligand seen in a PDB chain of the protein")


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in ("fetch", "merge"):
        print(__doc__)
        sys.exit(2)
    {"fetch": fetch, "merge": merge}[sys.argv[1]]()
