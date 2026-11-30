"""Term hygiene and the measured ambiguity rule of the harvest (adapted from `repurposing_v3/litcheck/code/synonyms.py`).

What was kept from the earlier module: the cleaning of a term (HTML tags and double quotes removed), the rule that names shorter than a minimum are dropped,
the caps on the number of terms, and the rule that an ambiguous bare symbol is never searched alone but as "<symbol> gene" and "<symbol> deficiency".
What changed: the fixed list of ambiguous symbols is gone.
A symbol is ambiguous by measurement: the first 50 PubMed records of the symbol in title or abstract are read, and the symbol is called ambiguous when
fewer than 30 percent of them also contain a protein name or a disease term of that gene.
What was dropped: the UniProt and ChEBI tables (other hosts, and compound names have no place in this step).
"""
from __future__ import annotations

from dataclasses import dataclass

from common_v5 import contains_term, strip_html, text_norm

AMBIGUITY_SHARE_PERCENT = 30   # a symbol is ambiguous when fewer than this share of its records show the gene's context
MIN_ALIAS_LEN = 3              # an alias or previous symbol shorter than this is dropped without a measurement
MAX_GENE_TERMS = 12
MAX_DISEASE_TERMS = 12
MAX_DISEASE_TERM_HITS = 2000   # a disease name found in more PubMed records than this is too general to search alone


def clean_term(text: str | None) -> str:
    """HTML tags removed, blanks collapsed, double quotes removed (they would break a phrase)."""
    return strip_html(text).replace('"', "").strip()


def symbol_phrases(symbol: str) -> tuple[str, str]:
    """What stands for an ambiguous bare symbol in a query: the gene phrase (a gene term) and the deficiency phrase (a disease term)."""
    return f"{symbol} gene", f"{symbol} deficiency"


@dataclass(frozen=True)
class AmbiguityCall:
    """The measurement for one bare token (symbol, alias or previous symbol) of one gene."""
    token: str
    status: str                 # measured, no_records, not_measured
    n_records: int = 0          # records read (at most 50)
    n_context: int = 0          # of those, records that also name a protein or a disease term of the gene
    total_hits: int | None = None
    ambiguous: bool = False

    @property
    def share(self) -> float | None:
        return None if not self.n_records else self.n_context / self.n_records


def ambiguity_call(token: str, records: list[dict], context_terms: list[str], total_hits: int | None = None) -> AmbiguityCall:
    """Decide from the records of `"<token>"[tiab]` (first 50 by relevance) whether the token is ambiguous.

    A record shows the gene's context when its title or abstract contains one of the context terms (protein names, disease terms) as whole words.
    The token is ambiguous when fewer than 30 percent of the records do (integer arithmetic, so 15 of 50 is exactly 30 percent and is not ambiguous).
    With no record there is nothing to measure: the call is 'no_records' and the token is not called ambiguous.
    """
    n = len(records)
    if n == 0:
        return AmbiguityCall(token=token, status="no_records", total_hits=total_hits)
    hits = 0
    for rec in records:
        norm = text_norm(f"{rec.get('title', '')} {rec.get('abstract', '')}")
        if any(contains_term(norm, term) for term in context_terms):
            hits += 1
    return AmbiguityCall(token=token, status="measured", n_records=n, n_context=hits, total_hits=total_hits,
                         ambiguous=hits * 100 < AMBIGUITY_SHARE_PERCENT * n)
