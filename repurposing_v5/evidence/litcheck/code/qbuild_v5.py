"""The one query builder used for every gene and disease form of the harvest (adapted from `repurposing_v3/litcheck/code/qbuild.py`).

PubMed (E-utilities)
  main query    (<gene terms> OR <disease terms>) AND (treatment words), every term a quoted phrase tagged [tiab], sorted by relevance, first 150 hits
  fetch         efetch of those 150 records (XML), in chunks of 50
  selection     the first 40 by relevance, plus every record of the types Clinical Trial, Randomized Controlled Trial, Case Reports and Review
                among the 150 (in relevance order), at most 100 records in all
ClinicalTrials.gov (API v2)
  one request   query.cond = <disease terms> (plus the gene symbol when it is unambiguous), every study type, first page of 50, with the total count
Ambiguity probe of a bare symbol
  "<token>"[tiab], relevance order, first 50 records, fetched and read for a protein name or a disease term of the gene
Specificity count of a disease term
  "<term>"[tiab], the hit count only

Only gene symbols, protein and gene names, disease names and the generic treatment words below ever enter a query.
This module sees a table of terms and nothing else.
"""
from __future__ import annotations

ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
CT_URL = "https://clinicaltrials.gov/api/v2/studies"

# The generic treatment words of protocol section 8.1; no substance name is allowed here (a test checks it).
TREATMENT_WORDS = ("treatment[tiab]", "therapy[tiab]", "therapeutic[tiab]", "supplementation[tiab]", "rescue*[tiab]", "repurpos*[tiab]",
                   "diet*[tiab]", '"drug therapy"[sh]', '"diet therapy"[sh]')
TREATMENT_BLOCK = "(" + " OR ".join(TREATMENT_WORDS) + ")"

PUBMED_TOP = 40            # records kept by relevance rank
PUBMED_SCAN = 150          # hits fetched, from which the typed records are picked
PUBMED_CAP = 100           # most records kept per gene and form
PUBMED_FETCH_CHUNK = 50    # ids per efetch request
PROBE_RECORDS = 50         # records read to decide whether a symbol is ambiguous
CT_PAGE = 50
CT_FIELDS = ("NCTId,BriefTitle,OfficialTitle,OverallStatus,WhyStopped,HasResults,StartDate,CompletionDate,Condition,InterventionType,"
             "InterventionName,Phase,StudyType,BriefSummary,ReferencePMID")

# Publication types that are always kept when they are among the first PUBMED_SCAN hits (protocol section 8.1):
# the four named types, and the narrower types of Clinical Trial that PubMed lists under that name.
TYPED_PUBLICATION_TYPES = frozenset({
    "Clinical Trial", "Randomized Controlled Trial", "Case Reports", "Review",
    "Clinical Trial, Phase I", "Clinical Trial, Phase II", "Clinical Trial, Phase III", "Clinical Trial, Phase IV",
    "Controlled Clinical Trial", "Pragmatic Clinical Trial", "Adaptive Clinical Trial", "Equivalence Trial",
})


def clean_phrase(term: str) -> str:
    """A term as it goes into a quoted phrase: quotes, backslashes and square brackets cannot break the phrase and are removed."""
    for bad in ('"', "\\", "[", "]"):
        term = term.replace(bad, " ")
    return " ".join(term.split())


def dedupe(terms: list[str]) -> list[str]:
    """The terms without blanks and without repeats (compared in lower case), in the order given."""
    seen: set[str] = set()
    out: list[str] = []
    for term in terms:
        cleaned = clean_phrase(term)
        if cleaned and cleaned.lower() not in seen:
            seen.add(cleaned.lower())
            out.append(cleaned)
    return out


def tiab(term: str) -> str:
    return f'"{clean_phrase(term)}"[tiab]'


def or_join(terms: list[str]) -> str:
    """ClinicalTrials.gov style: every term a quoted phrase."""
    return " OR ".join(f'"{t}"' for t in dedupe(terms))


def pubmed_query(gene_terms: list[str], disease_terms: list[str]) -> str:
    """The main PubMed query of a gene and form."""
    terms = dedupe(list(gene_terms) + list(disease_terms))
    if not terms:
        raise ValueError("a query needs at least one gene or disease term")
    return "(" + " OR ".join(tiab(t) for t in terms) + ") AND " + TREATMENT_BLOCK


def pubmed_search_params(query: str) -> dict:
    return {"db": "pubmed", "term": query, "retmax": PUBMED_SCAN, "sort": "relevance", "retmode": "json"}


def pubmed_fetch_params(ids: list[str]) -> dict:
    return {"db": "pubmed", "id": ",".join(ids), "retmode": "xml"}


def probe_query(token: str) -> str:
    """The query that tells how a bare symbol is used in PubMed: the symbol alone in title or abstract."""
    return tiab(token)


def probe_search_params(token: str) -> dict:
    return {"db": "pubmed", "term": probe_query(token), "retmax": PROBE_RECORDS, "sort": "relevance", "retmode": "json"}


def count_search_params(term: str) -> dict:
    """The hit count of a phrase in title or abstract (no record is returned)."""
    return {"db": "pubmed", "term": tiab(term), "retmax": 0, "retmode": "json"}


def ct_params(condition_terms: list[str]) -> dict:
    return {"query.cond": or_join(condition_terms), "pageSize": CT_PAGE, "countTotal": "true", "format": "json", "fields": CT_FIELDS}


def chunks(ids: list[str], size: int = PUBMED_FETCH_CHUNK) -> list[list[str]]:
    return [ids[i:i + size] for i in range(0, len(ids), size)]


def select_pubmed(candidates: list[dict]) -> list[dict]:
    """Pick the records kept for a gene and form from the candidates in relevance order (rank 1 first).

    Each candidate carries its rank in the relevance list (the position in the list when it has none).
    The first PUBMED_TOP are kept; then, in relevance order, the others whose publication types include one of TYPED_PUBLICATION_TYPES;
    at most PUBMED_CAP in all.  Each kept record says why: 'top' (rank within the first PUBMED_TOP only), 'type' (typed record beyond the
    first PUBMED_TOP only) or 'top+type' (both).
    """
    kept: list[dict] = []
    for position, rec in enumerate(candidates, 1):
        rank = int(rec.get("rank") or position)        # the rank in the relevance list of the service, which a missing record does not shift
        typed = bool(TYPED_PUBLICATION_TYPES & set(rec.get("pub_types") or []))
        top = rank <= PUBMED_TOP
        if not (top or typed) or len(kept) >= PUBMED_CAP:
            continue
        kept.append({**rec, "rank": rank, "selected_by": "top+type" if (top and typed) else "top" if top else "type"})
    return kept


def build_unit_queries(gene_terms: list[str], disease_terms: list[str], condition_terms: list[str]) -> dict:
    """Every query and request parameter of one gene and form, from its term table."""
    query = pubmed_query(gene_terms, disease_terms)
    return {"pubmed_query": query, "pubmed_params": pubmed_search_params(query), "ct_condition_terms": dedupe(condition_terms),
            "ct_params": ct_params(condition_terms)}
