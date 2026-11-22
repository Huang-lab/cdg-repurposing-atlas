"""Query builders implementing PROTOCOL.md section 6 exactly."""
from __future__ import annotations

import json

from common import RESULTS

SYN = json.loads((RESULTS / "synonyms.json").read_text())
_P2 = RESULTS / "synonyms_pass2.json"
if _P2.exists():  # pass-2 addendum: must add new keys only, never redefine a frozen pass-1 entry
    _s2 = json.loads(_P2.read_text())
    for _k in ("genes", "interventions", "class_terms"):
        _clash = set(SYN[_k]) & set(_s2[_k])
        if _clash:
            raise SystemExit(f"synonyms_pass2.json redefines frozen {_k}: {sorted(_clash)}")
        SYN[_k].update(_s2[_k])


def q(term: str) -> str:
    return '"' + term.replace('"', "") + '"'


def or_join(terms: list[str]) -> str:
    return " OR ".join(q(t) for t in terms)


def gene_G(gene: str) -> list[str]:
    e = SYN["genes"][gene]
    return [t["term"] for t in e["gene_terms"]] + [t["term"] for t in e["disease_terms"]]


def gene_Dz(gene: str) -> list[str]:
    """Disease terms plus the gene symbol (never an ambiguous bare symbol) and '<GENE>-CDG'."""
    e = SYN["genes"][gene]
    terms = [t["term"] for t in e["disease_terms"]]
    if gene not in e["ambiguous_not_used_alone"]:
        terms.append(gene)
    terms.append(f"{gene}-CDG")
    seen, out = set(), []
    for t in terms:
        if t.lower() not in seen:
            seen.add(t.lower())
            out.append(t)
    return out


def pair_I(pair_id: str) -> list[str]:
    return SYN["interventions"][pair_id]["terms"]


def class_I(class_key: str) -> list[str]:
    return SYN["class_terms"][class_key]


def family_F() -> list[str]:
    return SYN["cdg_family_terms"]


# ---- Europe PMC -------------------------------------------------------------------------------
def epmc_q1(pair_id: str, gene: str) -> str:
    return f"TITLE_ABS:({or_join(gene_G(gene))}) AND TITLE_ABS:({or_join(pair_I(pair_id))})"


def epmc_q2(pair_id: str, gene: str) -> str:
    return f"({or_join(gene_G(gene))}) AND ({or_join(pair_I(pair_id))})"


def epmc_q3(class_key: str) -> str:
    return f"TITLE_ABS:({or_join(class_I(class_key))}) AND TITLE_ABS:({or_join(family_F())})"


# ---- ClinicalTrials.gov ----------------------------------------------------------------------
def ct_t1(pair_id: str, gene: str) -> dict:
    return {"query.cond": or_join(gene_Dz(gene)), "query.intr": or_join(pair_I(pair_id))}


def ct_t2(pair_id: str, gene: str) -> dict:
    return {"query.term": f"({or_join(gene_G(gene))}) AND ({or_join(pair_I(pair_id))})"}


def ct_t3(gene: str) -> dict:
    return {"query.cond": or_join(gene_Dz(gene))}


def ct_t4(class_key: str) -> dict:
    return {"query.cond": or_join(family_F()), "query.intr": or_join(class_I(class_key))}
