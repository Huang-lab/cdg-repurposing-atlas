"""The one query builder used for every pair (adapted from the earlier program's qbuild.py).

Europe PMC
  Q1: TITLE_ABS:(<gene terms>) AND TITLE_ABS:(<intervention terms>)   relevance sort, 15 records
  Q2: (<gene terms>) AND (<intervention terms>)   unfielded, only when Q1 returned fewer than 15
ClinicalTrials.gov API v2
  T1: query.cond = <condition terms>, query.intr = <intervention terms>, 20 studies

Terms are OR-joined and each term is a quoted phrase.  The term lists come from the synonym tables
(synonyms.py); this module never looks at the pair beyond its gene symbol and intervention id.
"""
from __future__ import annotations

EPMC_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
CT_URL = "https://clinicaltrials.gov/api/v2/studies"
EPMC_PAGE = 15
CT_PAGE = 20
CT_FIELDS = ("NCTId,BriefTitle,OfficialTitle,OverallStatus,WhyStopped,StartDate,Condition,"
             "InterventionType,InterventionName,HasResults,Phase,StudyType,BriefSummary")


def q(term: str) -> str:
    """One quoted phrase.  Double quotes and backslashes inside a term would break the phrase and
    are removed."""
    return '"' + term.replace('"', "").replace("\\", "").strip() + '"'


def or_join(terms: list[str]) -> str:
    return " OR ".join(q(t) for t in terms)


def epmc_q1(gene_terms: list[str], intervention_terms: list[str]) -> str:
    return f"TITLE_ABS:({or_join(gene_terms)}) AND TITLE_ABS:({or_join(intervention_terms)})"


def epmc_q2(gene_terms: list[str], intervention_terms: list[str]) -> str:
    return f"({or_join(gene_terms)}) AND ({or_join(intervention_terms)})"


def epmc_params(query: str) -> dict:
    """Request parameters; relevance is the default sort of the service (the sort parameter is left
    empty on purpose, as in the earlier program)."""
    return {"query": query, "format": "json", "pageSize": EPMC_PAGE, "resultType": "core"}


def ct_t1_params(condition_terms: list[str], intervention_terms: list[str]) -> dict:
    return {"query.cond": or_join(condition_terms), "query.intr": or_join(intervention_terms),
            "pageSize": CT_PAGE, "countTotal": "true", "format": "json", "fields": CT_FIELDS}


def build_pair_queries(gene: str, intervention_id: str, gene_syn: dict, iv_syn: dict) -> dict:
    """All query texts and parameters of one pair, from the synonym tables."""
    g = gene_syn[gene]
    i = iv_syn[intervention_id]
    gene_terms = list(g["terms"])
    iv_terms = list(i["terms"])
    cond_terms = list(g["condition_terms"])
    return {
        "gene_terms": gene_terms,
        "intervention_terms": iv_terms,
        "condition_terms": cond_terms,
        "epmc_q1": epmc_q1(gene_terms, iv_terms),
        "epmc_q2": epmc_q2(gene_terms, iv_terms),
        "ct_t1": ct_t1_params(cond_terms, iv_terms),
    }
