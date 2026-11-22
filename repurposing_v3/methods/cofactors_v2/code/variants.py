"""Disease-associated missense variants per UniProt accession.

Sources:
- UniProt humsavar.txt (release in the file header): variants with category LP/P.
- NCBI ClinVar variant_summary.txt.gz: single nucleotide variants whose ClinicalSignificance is
  Pathogenic, Likely pathogenic or Pathogenic/Likely pathogenic (no conflicting call), with a
  protein change written as (p.Xxx123Yyy) in the Name column.
  A ClinVar protein change is kept only if the reference residue equals the UniProt canonical
  residue at that position (RefSeq transcript and UniProt canonical isoform can differ).
Nonsense, frameshift and synonymous changes are dropped; only missense remains.
"""

from __future__ import annotations

import gzip
import re
from collections import defaultdict
from pathlib import Path

AA3 = {
    "Ala": "A",
    "Arg": "R",
    "Asn": "N",
    "Asp": "D",
    "Cys": "C",
    "Gln": "Q",
    "Glu": "E",
    "Gly": "G",
    "His": "H",
    "Ile": "I",
    "Leu": "L",
    "Lys": "K",
    "Met": "M",
    "Phe": "F",
    "Pro": "P",
    "Ser": "S",
    "Thr": "T",
    "Trp": "W",
    "Tyr": "Y",
    "Val": "V",
    "Sec": "U",
}
_P = re.compile(r"p\.(?P<ref>[A-Z][a-z]{2})(?P<pos>\d+)(?P<alt>[A-Z][a-z]{2})$")
_P_IN_NAME = re.compile(r"\(p\.(?P<ref>[A-Z][a-z]{2})(?P<pos>\d+)(?P<alt>[A-Z][a-z]{2})\)")
CLINVAR_OK = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}


def parse_missense(change: str) -> tuple[str, int, str] | None:
    """'p.Arg141His' -> ('R', 141, 'H'); None for non-missense or unknown residues."""
    m = _P.match(change.strip())
    if not m:
        return None
    ref, alt = AA3.get(m.group("ref")), AA3.get(m.group("alt"))
    if ref is None or alt is None or ref == alt:
        return None
    return ref, int(m.group("pos")), alt


def read_humsavar(path: Path) -> tuple[dict[str, list[dict]], str]:
    """LP/P missense per accession, and the release string of the file."""
    out: dict[str, list[dict]] = defaultdict(list)
    release = ""
    started = False
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("Release:"):
                release = line.split(":", 1)[1].strip()
            if line.startswith("_________"):
                started = True
                continue
            if not started or not line.strip() or line.startswith("-----"):
                continue
            parts = line.split()
            if len(parts) < 6:
                continue
            gene, acc, ftid, change, cat = parts[:5]
            if cat != "LP/P":
                continue
            mm = parse_missense(change)
            if mm is None:
                continue
            disease = " ".join(parts[6:]) if len(parts) > 6 else ""
            out[acc].append(
                {"source": "humsavar", "id": ftid, "ref": mm[0], "pos": mm[1], "alt": mm[2], "disease": disease}
            )
    return out, release


def read_clinvar(path: Path, symbol_to_acc: dict[str, str], sequences: dict[str, str]) -> tuple[dict, dict]:
    """Pathogenic missense from ClinVar mapped to UniProt positions with a residue check."""
    out: dict[str, list[dict]] = defaultdict(list)
    counters: dict[str, int] = defaultdict(int)
    seen: set[tuple] = set()
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().lstrip("#").rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(header)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[ix["Type"]] != "single nucleotide variant":
                continue
            sig = p[ix["ClinicalSignificance"]]
            if sig not in CLINVAR_OK:
                continue
            sym = p[ix["GeneSymbol"]]
            acc = symbol_to_acc.get(sym)
            if acc is None:
                continue
            m = _P_IN_NAME.search(p[ix["Name"]])
            if not m:
                continue
            ref, alt = AA3.get(m.group("ref")), AA3.get(m.group("alt"))
            if ref is None or alt is None or ref == alt:
                continue
            pos = int(m.group("pos"))
            key = (acc, ref, pos, alt)
            if key in seen:
                continue
            seen.add(key)
            counters["missense_plp_candidates"] += 1
            seq = sequences.get(acc, "")
            if pos > len(seq) or seq[pos - 1] != ref:
                counters["residue_mismatch_dropped"] += 1
                continue
            counters["kept"] += 1
            out[acc].append(
                {
                    "source": "clinvar",
                    "id": "VCV-allele:" + p[ix["AlleleID"]],
                    "ref": ref,
                    "pos": pos,
                    "alt": alt,
                    "disease": p[ix["PhenotypeList"]][:200],
                }
            )
    return out, dict(counters)


def merge_variants(*sources: dict[str, list[dict]]) -> dict[str, list[dict]]:
    """Union by (accession, position, alt); a variant seen in both sources is kept once with both tags."""
    merged: dict[str, dict[tuple, dict]] = defaultdict(dict)
    for src in sources:
        for acc, vs in src.items():
            for v in vs:
                k = (v["pos"], v["alt"])
                if k in merged[acc]:
                    merged[acc][k]["source"] = ";".join(sorted(set(merged[acc][k]["source"].split(";")) | {v["source"]}))
                else:
                    merged[acc][k] = dict(v)
    return {acc: sorted(d.values(), key=lambda v: (v["pos"], v["alt"])) for acc, d in merged.items()}
