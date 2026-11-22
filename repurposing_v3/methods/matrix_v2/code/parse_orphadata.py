"""Parse Orphadata product 6 (gene-disease associations) into a flat table.

Input : data/orphadata/en_product6.xml (untrusted download, parsed with the standard library only, python -I)
Output: work/orphadata_gene_disease.tsv  one row per (disorder, gene, association type)
Run   : python -I code/parse_orphadata.py
"""
from __future__ import annotations

import csv
import pathlib
import xml.etree.ElementTree as ET
from collections import Counter

ROOT = pathlib.Path(__file__).resolve().parent.parent
SRC = ROOT / "data" / "orphadata" / "en_product6.xml"
OUT = ROOT / "work" / "orphadata_gene_disease.tsv"


def text(el, path):
    x = el.find(path)
    return (x.text or "").strip() if x is not None and x.text else ""


def main() -> None:
    rows = []
    n_dis = 0
    for _ev, el in ET.iterparse(SRC, events=("end",)):
        if el.tag != "Disorder":
            continue
        n_dis += 1
        orpha = text(el, "OrphaCode")
        name = text(el, "Name")
        dtype = text(el, "DisorderType/Name")
        group = text(el, "DisorderGroup/Name")
        for a in el.findall("DisorderGeneAssociationList/DisorderGeneAssociation"):
            g = a.find("Gene")
            if g is None:
                continue
            refs = {}
            for ref in g.findall("ExternalReferenceList/ExternalReference"):
                refs.setdefault(text(ref, "Source"), []).append(text(ref, "Reference"))
            rows.append({
                "orpha_code": orpha, "disorder_name": name, "disorder_type": dtype, "disorder_group": group,
                "gene_symbol": text(g, "Symbol"), "gene_name": text(g, "Name"), "gene_type": text(g, "GeneType/Name"),
                "hgnc_id": (refs.get("HGNC") or [""])[0], "ensembl_id": (refs.get("Ensembl") or [""])[0],
                "assoc_type": text(a, "DisorderGeneAssociationType/Name"),
                "assoc_status": text(a, "DisorderGeneAssociationStatus/Name"),
                "validation": text(a, "SourceOfValidation"),
            })
        el.clear()
    OUT.parent.mkdir(exist_ok=True)
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"disorders parsed: {n_dis}; association rows: {len(rows)}; distinct genes: {len({r['gene_symbol'] for r in rows})}; "
          f"distinct disorders with a gene: {len({r['orpha_code'] for r in rows})}")
    for k, v in Counter(r["assoc_type"] for r in rows).most_common():
        print(f"  {v:6d}  {k}")
    print("status:", dict(Counter(r["assoc_status"] for r in rows)))
    print("disorder types:", dict(Counter(r["disorder_type"] for r in rows)))


if __name__ == "__main__":
    main()
