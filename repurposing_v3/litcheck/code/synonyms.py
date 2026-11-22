"""Synonym tables for genes (UniProt) and interventions (ChEBI through EBI OLS4).

Public sources only.  Every response goes through the request cache (httpcache.get).

Gene terms (used for the Europe PMC queries)
  1. the HGNC symbol (the symbol column of the input);
  2. the UniProt reviewed human entry whose primary gene name is that symbol (query by exact gene
     symbol, organism 9606): recommended full name, recommended short names, alternative full names,
     alternative short names, gene synonyms.
  Rules, identical for every gene:
  - Names shorter than 4 characters are dropped (the HGNC symbol is never dropped, see below).
  - A bare symbol is a single token of at most 8 characters (the HGNC symbol, a UniProt gene
    synonym, or a single-token short name).  A bare symbol is "ambiguous" when it has fewer than
    4 characters or is on AMBIGUOUS_BARE (symbols that are also common abbreviations or words in
    biomedical text).  An ambiguous symbol is never used alone: it is replaced by the two phrases
    "<symbol> gene" and "<symbol> deficiency" (the protein names stay in the term list and play
    the role of the protein name that the symbol is combined with).
  - At most MAX_GENE_TERMS terms are kept; the order of preference is: symbol, recommended full name,
    gene synonyms, recommended short names, alternative full names, alternative short names.
  - Names inside the UniProt 'contains' and 'includes' blocks (chain names) are not used.

Disorder words (used for the ClinicalTrials.gov condition field only)
  The disease names of the UniProt 'involvement in disease' comments of the same entry.

Intervention terms
  1. the library name with HTML tags removed (inputs/L_nutr_names.csv);
  2. the equivalence group name when the intervention id belongs to a group in inputs/equivalence.csv;
  3. the ChEBI label and synonyms of the entry (OLS4), at most MAX_CHEBI_NAMES of them.
  Rules, identical for every intervention:
  - Names shorter than 4 characters are dropped unless they are the only name; a name used because it
    is the only name is never used alone: it becomes "<name> supplementation" and "<name> treatment".
  - ChEBI synonyms must contain a word of at least 4 letters, must not be brand-mixture components
    ("... component of ...") or NSC numbers.
  - Ranking of the ChEBI names: the ChEBI label first; then plain names (letters, blanks, hyphens and
    apostrophes only) before names with digits, brackets or other characters; within a class the
    name listed by more sources first, then the shorter name, then alphabetical order.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import httpcache  # noqa: E402
from common import SYN_DIR, load_equivalence, load_names, load_pairs, strip_html  # noqa: E402

UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/search"
OLS_URL = "https://www.ebi.ac.uk/ols4/api/ontologies/chebi/terms"
UNIPROT_FIELDS = "accession,gene_names,protein_name,cc_disease"

MIN_LEN = 4
MAX_GENE_TERMS = 12
MAX_CHEBI_NAMES = 8
MAX_DISORDERS = 4
BARE_SYMBOL_MAX_LEN = 8

# Symbols that are also common abbreviations or words in biomedical text.  The first six are the
# examples named in the brief and in the earlier protocol; the others were found by reading the
# 95 input symbols and their UniProt synonyms once, before any query was run.
AMBIGUOUS_BARE = frozenset({
    "CAD", "MPI", "ALG", "CAML", "ANG2", "FFR",
    "GALT",   # also gut-associated lymphoid tissue
    "DSE",    # also dobutamine stress echocardiography
    "LDLC",   # also LDL cholesterol
    "UGT1",   # also the UDP-glucuronosyltransferase 1 family locus
    "GPI1",   # also yeast and generic GPI anchor gene names
    "HMT1",   # also histone/arginine methyltransferase names
    "CAB2",   # also coronary artery bypass abbreviations and plant protein names
    "MT-1",   # also metallothionein-1
})

_PLAIN_RE = re.compile(r"[A-Za-z][A-Za-z '\-]*")
_LETTER_RUN_RE = re.compile(r"[A-Za-z]{4,}")
_NSC_RE = re.compile(r"^NSC[- ]?\d", re.IGNORECASE)
# a trailing ionic charge such as "(4-)", "(1−)" or "(2+)" (ChEBI names the anion or cation species)
_CHARGE_RE = re.compile(r"\(\d*[+\-\u2212\u2013]\)$")


def strip_charge(term: str) -> str:
    """Remove a trailing ionic charge annotation, e.g. 'coenzyme A(4-)' -> 'coenzyme A'.
    Returns the term unchanged when it has none."""
    out = _CHARGE_RE.sub("", term).strip()
    return out if out else term


def clean_term(text: str | None) -> str:
    """HTML tags removed, blanks collapsed, double quotes removed (they would break the phrase)."""
    return strip_html(text).replace('"', "").strip()


# ---------------------------------------------------------------------------------------------
# genes
# ---------------------------------------------------------------------------------------------
def is_bare_symbol(term: str) -> bool:
    return (" " not in term) and len(term) <= BARE_SYMBOL_MAX_LEN


def is_ambiguous(term: str) -> bool:
    return len(term) < MIN_LEN or term.upper() in AMBIGUOUS_BARE


def symbol_terms(symbol: str) -> list[str]:
    """Terms that stand for a bare symbol in a query: the symbol itself when it is specific,
    otherwise the two context phrases."""
    if is_ambiguous(symbol):
        return [f"{symbol} gene", f"{symbol} deficiency"]
    return [symbol]


def parse_uniprot(obj: dict, symbol: str) -> dict:
    """Pick the reviewed human entry whose primary gene name equals the symbol and list its names.

    Returns a dict with match in {primary_gene_name, gene_synonym, none}.  Pure function of the
    response body (testable on a saved response).
    """
    results = obj.get("results", []) or []
    entry, match = None, "none"
    for e in results:
        genes = e.get("genes") or []
        if genes and (genes[0].get("geneName") or {}).get("value") == symbol:
            entry, match = e, "primary_gene_name"
            break
    if entry is None:
        for e in results:
            for g in e.get("genes") or []:
                if symbol in [s.get("value") for s in g.get("synonyms", []) or []]:
                    entry, match = e, "gene_synonym"
                    break
            if entry is not None:
                break
    out = {"match": match, "n_entries": len(results), "accession": "", "recommended": "",
           "recommended_short": [], "alternative": [], "alternative_short": [],
           "gene_synonyms": [], "disorders": []}
    if entry is None:
        return out
    out["accession"] = entry.get("primaryAccession", "")
    pdesc = entry.get("proteinDescription", {}) or {}
    rec = pdesc.get("recommendedName", {}) or {}
    out["recommended"] = clean_term((rec.get("fullName") or {}).get("value"))
    out["recommended_short"] = [clean_term(s.get("value")) for s in rec.get("shortNames", []) or []]
    for alt in pdesc.get("alternativeNames", []) or []:
        full = clean_term((alt.get("fullName") or {}).get("value"))
        if full:
            out["alternative"].append(full)
        out["alternative_short"] += [clean_term(s.get("value")) for s in alt.get("shortNames", []) or []]
    genes = entry.get("genes") or []
    if genes:
        out["gene_synonyms"] = [clean_term(s.get("value")) for s in genes[0].get("synonyms", []) or []]
    for c in entry.get("comments", []) or []:
        if c.get("commentType") == "DISEASE" and c.get("disease"):
            name = clean_term(c["disease"].get("diseaseId"))
            if name:
                out["disorders"].append(name)
    return out


def build_gene_entry(symbol: str, parsed: dict) -> dict:
    """Final gene terms and condition terms from the parsed UniProt entry."""
    cands: list[tuple[str, str]] = []  # (term, source label)
    cands.append((symbol, "hgnc_symbol"))
    cands.append((parsed["recommended"], "uniprot_recommended"))
    cands += [(t, "uniprot_gene_synonym") for t in parsed["gene_synonyms"]]
    cands += [(t, "uniprot_recommended_short") for t in parsed["recommended_short"]]
    cands += [(t, "uniprot_alternative") for t in parsed["alternative"]]
    cands += [(t, "uniprot_alternative_short") for t in parsed["alternative_short"]]

    terms: list[str] = []
    seen: set[str] = set()
    dropped: list[dict] = []

    def add(term: str, why: str = "") -> bool:
        k = term.lower()
        if k in seen:
            return False
        seen.add(k)
        terms.append(term)
        return True

    for term, src in cands:
        if not term:
            continue
        if src == "hgnc_symbol":
            for t in symbol_terms(term):
                add(t)
            continue
        if len(term) < MIN_LEN:
            dropped.append({"term": term, "source": src, "reason": "shorter than 4 characters"})
            continue
        if is_bare_symbol(term) and is_ambiguous(term):
            for t in symbol_terms(term):
                add(t)
            continue
        if term.lower() in seen:
            dropped.append({"term": term, "source": src, "reason": "duplicate"})
            continue
        add(term)
    if len(terms) > MAX_GENE_TERMS:
        for t in terms[MAX_GENE_TERMS:]:
            dropped.append({"term": t, "source": "", "reason": f"over the cap of {MAX_GENE_TERMS} terms"})
        terms = terms[:MAX_GENE_TERMS]

    cond_terms = list(symbol_terms(symbol))
    for d in parsed["disorders"][:MAX_DISORDERS]:
        if d.lower() not in {c.lower() for c in cond_terms}:
            cond_terms.append(d)
    return {
        "symbol": symbol,
        "symbol_ambiguous": is_ambiguous(symbol),
        "uniprot_accession": parsed["accession"],
        "uniprot_match": parsed["match"],
        "uniprot_n_entries": parsed["n_entries"],
        "protein_names": {"recommended": parsed["recommended"],
                          "recommended_short": parsed["recommended_short"],
                          "alternative": parsed["alternative"],
                          "alternative_short": parsed["alternative_short"]},
        "gene_synonyms": parsed["gene_synonyms"],
        "disorders": parsed["disorders"],
        "terms": terms,
        "condition_terms": cond_terms,
        "dropped": dropped,
    }


def fetch_uniprot(symbol: str) -> dict:
    params = {"query": f"(gene_exact:{symbol}) AND (organism_id:9606) AND (reviewed:true)",
              "fields": UNIPROT_FIELDS, "format": "json", "size": 5}
    r = httpcache.get(UNIPROT_URL, params, phase="synonyms", label=f"uniprot:{symbol}")
    if r.status != 200:
        raise RuntimeError(f"UniProt HTTP {r.status} for {symbol}")
    return r.json()


# ---------------------------------------------------------------------------------------------
# interventions
# ---------------------------------------------------------------------------------------------
def parse_ols(obj: dict, chebi_id: str) -> dict:
    """ChEBI label and synonyms from an OLS4 terms response (pure function)."""
    terms = (obj.get("_embedded") or {}).get("terms", []) or []
    same = [t for t in terms if t.get("obo_id") == chebi_id]
    live = [t for t in same if not t.get("is_obsolete")]
    sel = (live or same or [None])[0]
    if sel is None:
        return {"found": False, "label": "", "synonyms": []}
    return {"found": True, "label": clean_term(sel.get("label")),
            "synonyms": [clean_term(s) for s in sel.get("synonyms") or [] if clean_term(s)]}


def fetch_chebi(chebi_id: str) -> dict:
    r = httpcache.get(OLS_URL, {"obo_id": chebi_id}, phase="synonyms", label=f"ols:{chebi_id}")
    if r.status != 200:
        raise RuntimeError(f"OLS4 HTTP {r.status} for {chebi_id}")
    return r.json()


def synonym_drop_reason(term: str) -> str | None:
    if len(term) < MIN_LEN:
        return "shorter than 4 characters"
    if not _LETTER_RUN_RE.search(term):
        return "no word of at least 4 letters"
    if "component of" in term.lower():
        return "brand mixture component"
    if _NSC_RE.match(term):
        return "NSC number"
    return None


def _pick_display(variants: list[str]) -> str:
    lower = [v for v in variants if v == v.lower()]
    if lower:
        return lower[0]
    best = max(set(variants), key=lambda v: (variants.count(v), -variants.index(v)))
    return best


def rank_chebi_names(label: str, synonyms: list[str]) -> list[dict]:
    """Unique ChEBI names (case-insensitive) with source counts, ranked as documented.

    A name that ends with an ionic charge annotation also contributes the name without it (it
    inherits the source count and the label flag of the original), because the literature rarely
    spells the charge.
    """
    variants: dict[str, list[str]] = {}
    order: list[str] = []
    label_clean = clean_term(label)
    label_keys = {label_clean.lower(), strip_charge(label_clean).lower()}
    for s in [label] + list(synonyms):
        s = clean_term(s)
        if not s:
            continue
        for form in (s, strip_charge(s)):
            k = form.lower()
            if k not in variants:
                variants[k] = []
                order.append(k)
            variants[k].append(form)
    rows = []
    for k in order:
        disp = _pick_display(variants[k])
        rows.append({"term": disp, "count": len(variants[k]), "is_label": k in label_keys,
                     "plain": bool(_PLAIN_RE.fullmatch(disp))})
    rows.sort(key=lambda r: (not r["is_label"], not r["plain"], -r["count"], len(r["term"]),
                             r["term"].lower()))
    return rows


def build_intervention_entry(intervention_id: str, library_name_raw: str, chebi_id: str,
                             group_name: str, ols: dict) -> dict:
    lib = clean_term(library_name_raw)
    names_used: list[dict] = []
    dropped: list[dict] = []
    seen: set[str] = set()

    def take(term: str, source: str) -> None:
        if term.lower() not in seen:
            seen.add(term.lower())
            names_used.append({"term": term, "source": source})

    primary: list[tuple[str, str]] = [(lib, "library_name")]
    if strip_charge(lib) != lib:
        primary.append((strip_charge(lib), "library_name_without_charge"))
    if group_name:
        primary.append((clean_term(group_name), "equivalence_group"))
    short_primary: list[tuple[str, str]] = []
    for term, src in primary:
        if len(term) < MIN_LEN:
            short_primary.append((term, src))
        else:
            take(term, src)

    ranked = rank_chebi_names(ols.get("label", ""), ols.get("synonyms", []))
    kept = 0
    short_chebi: list[tuple[str, str]] = []
    for row in ranked:
        t = row["term"]
        if t.lower() in seen:
            continue
        why = synonym_drop_reason(t)
        if why:
            dropped.append({"term": t, "source": "chebi", "reason": why})
            if len(t) < MIN_LEN:
                short_chebi.append((t, "chebi"))
            continue
        if kept >= MAX_CHEBI_NAMES:
            dropped.append({"term": t, "source": "chebi", "reason": f"over the cap of {MAX_CHEBI_NAMES} ChEBI names"})
            continue
        take(t, "chebi_label" if row["is_label"] else "chebi_synonym")
        kept += 1
    for term, src in short_primary:
        dropped.append({"term": term, "source": src, "reason": "shorter than 4 characters"})

    terms = [n["term"] for n in names_used]
    only_name_fallback = False
    if not terms:
        # every name is shorter than 4 characters: use the library name (else the first short name)
        # but never alone, always with a context word
        only_name_fallback = True
        base = (short_primary + short_chebi + [(lib, "library_name")])[0][0] or lib
        terms = [f"{base} supplementation", f"{base} treatment"]
        names_used = [{"term": t, "source": "only_name_with_context"} for t in terms]
    return {
        "intervention_id": intervention_id,
        "library_name": lib,
        "chebi_id": chebi_id,
        "chebi_label": ols.get("label", ""),
        "chebi_found": bool(ols.get("found")),
        "equivalence_group": group_name or "",
        "terms": terms,
        "term_sources": names_used,
        "only_name_fallback": only_name_fallback,
        "dropped": dropped,
    }


# ---------------------------------------------------------------------------------------------
# build all
# ---------------------------------------------------------------------------------------------
def build_all(max_workers: int = 3) -> tuple[dict, dict, list[str]]:
    from concurrent.futures import ThreadPoolExecutor

    pairs = load_pairs()
    names = load_names()
    eq = load_equivalence()
    genes = sorted({p["gene"] for p in pairs})
    ivs = sorted({p["intervention_id"] for p in pairs}, key=lambda x: int(x.split(":")[1]))
    notes: list[str] = []

    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        up = dict(zip(genes, ex.map(fetch_uniprot, genes), strict=True))
        chebis = {i: names[i]["chebi_id"] for i in ivs}
        ols_raw = dict(zip(ivs, ex.map(lambda i: fetch_chebi(chebis[i]), ivs), strict=True))

    gene_out = {}
    for g in genes:
        parsed = parse_uniprot(up[g], g)
        if parsed["match"] != "primary_gene_name":
            notes.append(f"gene {g}: UniProt match is '{parsed['match']}' ({parsed['n_entries']} entries)")
        gene_out[g] = build_gene_entry(g, parsed)

    iv_out = {}
    for i in ivs:
        parsed = parse_ols(ols_raw[i], chebis[i])
        if not parsed["found"]:
            notes.append(f"intervention {i}: ChEBI entry {chebis[i]} not found in OLS4")
        group = eq[i]["group_name"] if i in eq else ""
        iv_out[i] = build_intervention_entry(i, names[i]["name"], chebis[i], group, parsed)
        if iv_out[i]["only_name_fallback"]:
            notes.append(f"intervention {i}: only short names available, context phrases used")
    # the library name in the pairs file must equal the cleaned name of the names file
    for p in pairs:
        cleaned = clean_term(names[p["intervention_id"]]["name"])
        if cleaned != p["intervention_name"]:
            notes.append(f"pair {p['pair_id']}: pairs-file name {p['intervention_name']!r} differs from "
                         f"cleaned library name {cleaned!r}")
    return gene_out, iv_out, notes


def write_all() -> list[str]:
    gene_out, iv_out, notes = build_all()
    SYN_DIR.mkdir(parents=True, exist_ok=True)
    (SYN_DIR / "genes.json").write_text(
        json.dumps(gene_out, indent=1, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")
    (SYN_DIR / "interventions.json").write_text(
        json.dumps(iv_out, indent=1, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")
    return notes


def load_gene_synonyms() -> dict:
    return json.loads((SYN_DIR / "genes.json").read_text(encoding="utf-8"))


def load_intervention_synonyms() -> dict:
    return json.loads((SYN_DIR / "interventions.json").read_text(encoding="utf-8"))


if __name__ == "__main__":
    for n in write_all():
        print("NOTE:", n)
    print("wrote", SYN_DIR / "genes.json", "and", SYN_DIR / "interventions.json")
