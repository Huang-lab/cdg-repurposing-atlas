"""Batched, cache-backed transport for the Open Targets target and drug lookups and for OmniPath (universe run).

Why: the universe has 3,395 genes instead of 198.
One request per gene would need more than 3,000 requests, so the same query fields are sent for 10 genes per request.
The fields, the filters and the downstream logic are the frozen ones (fetch._OT_CORE, fetch.OT_Q_DRUG).
Records of the 198 CDG genes are first looked up in the cache of the first program (single-gene requests), so the CDG genes
carry exactly the data that the first program used; tests/test_batched_equals_single.py checks that a batched answer
equals the cached single-gene answer for those genes.
"""
from __future__ import annotations

import concurrent.futures as cf
import csv
import io

import u_boot  # noqa: F401  (rate limit, paths)
import common
import exploratory as X
import fetch
from common import OT_URL, cache_path, chunks, graphql, log

OT_Q_BATCH_GENE = "query($ids:[String!]!){ targets(ensemblIds:$ids){ " + fetch._OT_CORE + """
    homologues { speciesId speciesName homologyType targetGeneId targetGeneSymbol queryPercentageIdentity targetPercentageIdentity isHighConfidence }
} }"""
OT_Q_BATCH_PARALOG = "query($ids:[String!]!){ targets(ensemblIds:$ids){ " + fetch._OT_CORE + " } }"
OT_Q_BATCH_DRUG = """query($ids:[String!]!){ drugs(chemblIds:$ids){ id name drugType maximumClinicalStage
  mechanismsOfAction { rows { mechanismOfAction actionType targets { id approvedSymbol } } }
  indications { count rows { maxClinicalStage disease { id name } } } } }"""

# in-memory records; a record of the with-homologues query is a superset of the core-field record
_WITH_HOM: dict[str, dict | None] = {}
_CORE: dict[str, dict | None] = {}
_DRUGS: dict[str, dict | None] = {}


def _single_gene_from_cache(eid: str, with_homologues: bool):
    """Return (found, record) from the first program's single-gene cache entry, if present."""
    q = fetch.OT_Q_GENE if with_homologues else fetch.OT_Q_PARALOG
    key = common._key("POST", OT_URL, None, {"query": q, "variables": {"id": eid}})
    p = cache_path("ot", key)
    if p.exists():
        import json
        return True, json.loads(p.read_text())["data"]["data"]["target"]
    return False, None


def fetch_ot_many_batched(ensembl_ids, with_homologues: bool, workers: int = 2, batch: int = 10) -> dict[str, dict | None]:
    ids = sorted(set(ensembl_ids))
    out: dict[str, dict | None] = {}
    need: list[str] = []
    for e in ids:
        if e in _WITH_HOM:
            out[e] = _WITH_HOM[e]
            continue
        if not with_homologues and e in _CORE:
            out[e] = _CORE[e]
            continue
        found, rec = _single_gene_from_cache(e, with_homologues)
        if found:
            (_WITH_HOM if with_homologues else _CORE)[e] = rec
            out[e] = rec
        else:
            need.append(e)
    q = OT_Q_BATCH_GENE if with_homologues else OT_Q_BATCH_PARALOG

    def one(b):
        d = graphql("ot", OT_URL, q, {"ids": b})
        recs = (d.get("data") or {}).get("targets") or []
        return {r["id"]: r for r in recs if r}

    if need:
        log(f"Open Targets: {len(need)} targets in {len(list(chunks(need, batch)))} batched requests (with_homologues={with_homologues})")
    with cf.ThreadPoolExecutor(workers) as ex:
        for b, got in zip(list(chunks(need, batch)), ex.map(one, list(chunks(need, batch)))):
            for e in b:
                rec = got.get(e)
                (_WITH_HOM if with_homologues else _CORE)[e] = rec
                out[e] = rec
    return out


def prefetch_ot_drugs(chembl_ids, workers: int = 2, batch: int = 25) -> None:
    ids = sorted({i for i in chembl_ids if i and i not in _DRUGS})
    if not ids:
        return

    def one(b):
        d = graphql("ot", OT_URL, OT_Q_BATCH_DRUG, {"ids": b})
        return {r["id"]: r for r in ((d.get("data") or {}).get("drugs") or []) if r}

    log(f"Open Targets: {len(ids)} drug records in {len(list(chunks(ids, batch)))} batched requests")
    with cf.ThreadPoolExecutor(workers) as ex:
        for b, got in zip(list(chunks(ids, batch)), ex.map(one, list(chunks(ids, batch)))):
            for i in b:
                _DRUGS[i] = got.get(i)


_REAL_OT_DRUG = fetch.ot_drug


def ot_drug_prefetched(chembl_id: str):
    if chembl_id in _DRUGS:
        return _DRUGS[chembl_id]
    return _REAL_OT_DRUG(chembl_id)


def fetch_omnipath_chunked(symbols, chunk: int = 150):
    """The frozen call with all target symbols in one URL does not scale to 3,395 symbols; same parameters, chunks of 150 targets."""
    syms = sorted(set(symbols))
    rows = []
    for b in chunks(syms, chunk):
        text = common.cached_request(
            "omnipath", "GET", X.OMNIPATH_URL,
            params={"targets": ",".join(b), "genesymbols": 1, "datasets": "omnipath,pathwayextra,kinaseextra,collectri",
                    "types": "post_translational,transcriptional", "fields": "sources,references,type,datasets", "format": "tsv"},
            expect="text",
        )
        rows += list(csv.DictReader(io.StringIO(text), delimiter="\t"))
    return rows


def install() -> None:
    fetch.fetch_ot_many = fetch_ot_many_batched
    fetch.ot_drug = ot_drug_prefetched
    X.fetch_omnipath = fetch_omnipath_chunked


install()
