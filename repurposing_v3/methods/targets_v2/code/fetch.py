"""Source fetchers (ChEMBL REST, Open Targets GraphQL, DGIdb 5 GraphQL, UniProt REST).

All functions are cache-backed (see common.cached_request) and send only public identifiers.
"""
from __future__ import annotations

import collections
import concurrent.futures as cf
import csv
import re
import io
import json

import protocol as P
from common import (
    CHEMBL_URL, DGIDB_URL, OT_URL, UNIPROT_URL, CacheMiss, cache_meta, cached_request, chembl_list, chunks, graphql, log,
)

MISSING: dict[str, list] = {}  # what could not be retrieved (cache-only mode), keyed by resource, for the README

# ---------------------------------------------------------------------------------------------
# UniProt
# ---------------------------------------------------------------------------------------------
UNIPROT_FIELDS = "accession,id,gene_primary,protein_name,ec,protein_families,xref_chembl,reviewed,go_f,cc_subcellular_location"


def fetch_uniprot(accessions) -> dict[str, dict]:
    """Return {accession: record} (EC numbers, family, ChEMBL cross-reference, GO MF names)."""
    accs = sorted(set(accessions))
    out: dict[str, dict] = {}

    def one(batch):
        q = " OR ".join(f"(accession:{a})" for a in batch)
        text = cached_request(
            "uniprot", "GET", f"{UNIPROT_URL}/search",
            params={"query": q, "fields": UNIPROT_FIELDS, "format": "tsv", "size": 500}, expect="text",
        )
        return list(csv.DictReader(io.StringIO(text), delimiter="\t"))

    with cf.ThreadPoolExecutor(4) as ex:
        for recs in ex.map(one, list(chunks(accs, 60))):
            for r in recs:
                out[r["Entry"]] = {
                    "accession": r["Entry"],
                    "entry_name": r["Entry Name"],
                    "gene": r["Gene Names (primary)"],
                    "protein_name": r["Protein names"],
                    "ec": [x.strip() for x in r["EC number"].split(";") if x.strip()],
                    "family": r["Protein families"],
                    "chembl_xref": [x for x in r["ChEMBL"].split(";") if x],
                    "reviewed": r["Reviewed"],
                    "go_mf": r["Gene Ontology (molecular function)"],
                    "location": r.get("Subcellular location [CC]", ""),
                }
    return out


def uniprot_release() -> dict:
    # Any cached UniProt response carries the release in its headers.
    import glob
    from common import CACHE

    for p in sorted(glob.glob(str(CACHE / "uniprot" / "*" / "*.json")))[:1]:
        meta = json.load(open(p))["meta"]
        h = {k.lower(): v for k, v in meta.get("resp_headers", {}).items()}
        return {"release": h.get("x-uniprot-release"), "release_date": h.get("x-uniprot-release-date"),
                "fetched_utc": meta["fetched_utc"]}
    return {}


# ---------------------------------------------------------------------------------------------
# Open Targets Platform GraphQL (schema checked by introspection on 2026-11-19, release 26.09)
# ---------------------------------------------------------------------------------------------
_OT_CORE = """
    id approvedSymbol approvedName
    proteinIds { id source }
    tractability { label modality value }
    chemicalProbes { id drugId isHighQuality mechanismOfAction origin probesDrugsScore scoreInCells scoreInOrganisms }
    drugAndClinicalCandidates {
      count
      rows {
        maxClinicalStage
        drug {
          id name drugType maximumClinicalStage
          mechanismsOfAction { rows { mechanismOfAction actionType targetName targets { id approvedSymbol } } }
          indications { count rows { maxClinicalStage disease { id name } } }
        }
        diseases { diseaseFromSource disease { id name } }
      }
    }
"""
OT_Q_GENE = "query($id:String!){ target(ensemblId:$id){ " + _OT_CORE + """
    homologues { speciesId speciesName homologyType targetGeneId targetGeneSymbol queryPercentageIdentity targetPercentageIdentity isHighConfidence }
} }"""
OT_Q_PARALOG = "query($id:String!){ target(ensemblId:$id){ " + _OT_CORE + " } }"
OT_Q_META = "{ meta { name apiVersion { x y z } dataVersion { year month iteration } } }"


def fetch_ot_target(ensembl_id: str, with_homologues: bool):
    d = graphql("ot", OT_URL, OT_Q_GENE if with_homologues else OT_Q_PARALOG, {"id": ensembl_id})
    return d["data"]["target"]


def fetch_ot_many(ensembl_ids, with_homologues: bool, workers: int = 4) -> dict[str, dict | None]:
    ids = sorted(set(ensembl_ids))
    out = {}
    with cf.ThreadPoolExecutor(workers) as ex:
        for eid, rec in zip(ids, ex.map(lambda e: fetch_ot_target(e, with_homologues), ids)):
            out[eid] = rec
    return out


def fetch_ot_meta():
    return graphql("ot", OT_URL, OT_Q_META)["data"]["meta"]


# ---------------------------------------------------------------------------------------------
# DGIdb 5 GraphQL
# ---------------------------------------------------------------------------------------------
DG_Q = """query($names:[String!]){ genes(names:$names, first:200){ totalCount pageInfo{hasNextPage endCursor}
  nodes{ name conceptId longName interactions{
    drug{ name conceptId approved }
    interactionScore evidenceScore
    interactionTypes{ type directionality }
    sources{ sourceDbName sourceDbVersion }
    publications{ pmid } } } } }"""
DG_Q_META = "{ serviceInfo { version dataVersion } sources { nodes { sourceDbName sourceDbVersion fullName interactionClaimsCount } } }"


def fetch_dgidb(symbols, batch: int = 20) -> dict[str, dict]:
    syms = sorted(set(symbols))
    out: dict[str, dict] = {}

    def one(b):
        d = graphql("dgidb", DGIDB_URL, DG_Q, {"names": b})
        g = d["data"]["genes"]
        if g["pageInfo"]["hasNextPage"]:
            raise RuntimeError("DGIdb page overflow; reduce batch size")
        return g["nodes"]

    with cf.ThreadPoolExecutor(3) as ex:
        for nodes in ex.map(one, list(chunks(syms, batch))):
            for n in nodes:
                out[n["name"]] = n
    return out


def fetch_dgidb_meta():
    return graphql("dgidb", DGIDB_URL, DG_Q_META)["data"]


# ---------------------------------------------------------------------------------------------
# ChEMBL REST
# ---------------------------------------------------------------------------------------------
def chembl_status():
    return cached_request("chembl", "GET", f"{CHEMBL_URL}/status.json", params={})


def chembl_targets_by_accession(accessions, batch: int = 25) -> dict[str, list[dict]]:
    """{accession: [target records (all types) containing it]}; empty list when ChEMBL has no target."""
    accs = sorted(set(accessions))
    res: dict[str, list[dict]] = {a: [] for a in accs}

    def one(b):
        recs, _total, trunc = chembl_list(
            "target", {"target_components__accession__in": ",".join(b), "organism": "Homo sapiens"}, "targets"
        )
        if trunc:
            raise RuntimeError("target list truncated")
        return recs

    with cf.ThreadPoolExecutor(4) as ex:
        for recs in ex.map(one, list(chunks(accs, batch))):
            for t in recs:
                comps = [c["accession"] for c in t["target_components"]]
                slim = {
                    "target_chembl_id": t["target_chembl_id"], "target_type": t["target_type"],
                    "pref_name": t["pref_name"], "organism": t["organism"], "accessions": comps,
                }
                for c in comps:
                    if c in res:
                        res[c].append(slim)
    return res


def chembl_mechanisms(target_ids, batch: int = 5) -> list[dict]:
    ids = sorted(set(target_ids))
    out: list[dict] = []

    def one(b):
        try:
            recs, _t, trunc = chembl_list("mechanism", {"target_chembl_id__in": ",".join(b)}, "mechanisms")
        except CacheMiss:
            MISSING.setdefault("chembl_mechanism_batches", []).append(b)
            return []
        if trunc:
            raise RuntimeError("mechanism list truncated")
        return recs

    with cf.ThreadPoolExecutor(2) as ex:
        for recs in ex.map(one, list(chunks(ids, batch))):
            out.extend(recs)
    return out


MOL_ONLY = "molecule_chembl_id,pref_name,max_phase,molecule_type,first_approval,withdrawn_flag,natural_product,therapeutic_flag,usan_stem,oral,parenteral,topical,molecule_hierarchy"


def chembl_molecules(mol_ids, batch: int = 15) -> dict[str, dict]:
    ids = sorted(set(mol_ids))
    out: dict[str, dict] = {}

    def one(b):
        try:
            recs, _t, trunc = chembl_list("molecule", {"molecule_chembl_id__in": ",".join(b), "only": MOL_ONLY}, "molecules")
        except CacheMiss:
            MISSING.setdefault("chembl_molecule_batches", []).append(b)
            return []
        if trunc:
            raise RuntimeError("molecule list truncated")
        return recs

    with cf.ThreadPoolExecutor(2) as ex:
        for recs in ex.map(one, list(chunks(ids, batch))):
            for m in recs:
                out[m["molecule_chembl_id"]] = m
    return out


ACT_ONLY = "activity_id,molecule_chembl_id,standard_type,standard_relation,standard_value,standard_units,pchembl_value,assay_chembl_id,assay_type,activity_comment"


def chembl_activities(target_chembl_id: str):
    """Potent (pChEMBL >= 5, i.e. <= 10 uM) activity records for a target. Returns (records, total_count, truncated)."""
    return chembl_list(
        "activity",
        {"target_chembl_id": target_chembl_id, "pchembl_value__gte": P.PCHEMBL_MIN, "only": ACT_ONLY},
        "activities", page_limit=1000, max_pages=P.ACTIVITY_MAX_PAGES,
    )


def _act_safe(tid):
    try:
        return chembl_activities(tid)
    except CacheMiss:
        MISSING.setdefault("chembl_activity_targets", []).append(tid)
        return None


def chembl_activities_many(target_ids, workers: int = 2) -> dict[str, tuple | None]:
    ids = sorted(set(target_ids))
    out = {}
    with cf.ThreadPoolExecutor(workers) as ex:
        for tid, res in zip(ids, ex.map(_act_safe, ids)):
            out[tid] = res
    return out


# ---------------------------------------------------------------------------------------------
# Drug-centric lookups (Open Targets): name -> ChEMBL ID -> recorded mechanisms/targets
# ---------------------------------------------------------------------------------------------
OT_Q_MAP = 'query($t:[String!]!){ mapIds(queryTerms:$t, entityNames:["drug"]){ mappings { term hits { id name entity } } } }'
OT_Q_DRUG = """query($id:String!){ drug(chemblId:$id){ id name drugType maximumClinicalStage
  mechanismsOfAction { rows { mechanismOfAction actionType targets { id approvedSymbol } } }
  indications { count rows { maxClinicalStage disease { id name } } } } }"""


def ot_map_drug_names(names) -> dict[str, list[dict]]:
    """{query term: [hits]} using Open Targets mapIds (public compound names only)."""
    names = sorted(set(names))
    out = {}
    for b in chunks(names, 25):
        d = graphql("ot", OT_URL, OT_Q_MAP, {"t": b})
        for m in d["data"]["mapIds"]["mappings"]:
            out[m["term"]] = m["hits"] or []
    return out


def ot_drug(chembl_id: str):
    return graphql("ot", OT_URL, OT_Q_DRUG, {"id": chembl_id})["data"]["drug"]


def ot_drugs_many(chembl_ids, workers: int = 4) -> dict[str, dict | None]:
    ids = sorted(set(chembl_ids))
    out = {}
    with cf.ThreadPoolExecutor(workers) as ex:
        for i, rec in zip(ids, ex.map(ot_drug, ids)):
            out[i] = rec
    return out


# ---------------------------------------------------------------------------------------------
# Secondary potency / development-level evidence (used because the ChEMBL REST service was unavailable;
# kept as an independent cross-check when it is available)
# ---------------------------------------------------------------------------------------------
PUBCHEM_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/protein/accession"
PHAROS_URL = "https://pharos-api.ncats.io/graphql"
PHAROS_Q = "query($u:String){ target(q:{uniprot:$u}){ name sym tdl fam ligandCounts{ name value } } }"
_POTENCY_NAMES = {"IC50", "KI", "KD", "EC50", "AC50", "POTENCY", "XC50", "ED50"}


_GENERIC_TOKENS = {"protein", "subunit", "family", "member", "isoform", "mitochondrial", "kidney", "human", "alpha", "beta", "gamma",
                   "delta", "complex", "chain", "domain", "factor", "associated", "related", "homolog", "putative", "probable", "binding",
                   "dependent", "specific", "containing", "transferase", "synthase", "receptor", "transporter", "glycosyltransferase",
                   "phosphatase", "kinase", "solute", "carrier", "golgi", "lysosomal", "membrane", "cytoplasmic", "nuclear", "ligand"}
_ACT_CUE = re.compile(r"activat|potentiat|agonis|stimulat|enhanc|stabili[sz]|chaperon|correct|rescue|restor|induct|upregulat|increas", re.I)
_INH_CUE = re.compile(r"inhibit|antagon|block|blockade|suppress|inactivat|decreas|reduc|downregulat|degrad", re.I)
_PROFILING = re.compile(r"kinobead|pull[- ]?down|proteom|chemoproteom|thermal shift|cetsa", re.I)


def _name_tokens(protein_name: str) -> set[str]:
    first = re.split(r"\(|\[", protein_name or "")[0]
    toks = {t.lower() for t in re.split(r"[^A-Za-z0-9]+", first) if len(t) >= 6}
    return {t for t in toks if t not in _GENERIC_TOKENS}


def _qc_pass(assay_name: str, gene: str, tokens: set[str]) -> bool:
    """Target-directed assay: not a chemoproteomics/profiling readout AND the assay name mentions the gene or a distinctive protein-name word."""
    a = assay_name or ""
    if _PROFILING.search(a):
        return False
    low = a.lower()
    if re.search(r"(?<![A-Za-z0-9])" + re.escape(gene.lower()) + r"(?![A-Za-z0-9])", low):
        return True
    return any(t in low for t in tokens)


def pubchem_potent(accession: str, gene: str = "", protein_name: str = "") -> dict:
    """PubChem concise bioactivity for a protein accession, reduced to potent (<= 10 uM, exact or '<') records.
    n_potent_cids follows the frozen definition; n_potent_cids_qc additionally drops chemoproteomics/profiling readouts and assays
    whose name does not mention the target (a sensitivity analysis, never used for the primary numbers)."""
    d = cached_request("pubchem", "GET", f"{PUBCHEM_URL}/{accession}/concise/JSON", params={}, ok_404=True, timeout=120)
    empty = {"status": "no_pubchem_bioassay_data", "n_rows": 0, "n_potent_rows": 0, "n_potent_cids": 0, "types": "", "n_ec50_like_cids": 0,
             "n_potent_cids_qc": 0, "qc_dropped": "", "top_assay": "", "assay_cue": {"activator_like": 0, "inhibitor_like": 0, "unlabelled": 0}}
    if d.get("__http_404__"):
        return empty
    cols = d["Table"]["Columns"]["Column"]
    ix = {c: i for i, c in enumerate(cols)}
    toks = _name_tokens(protein_name)
    potent, cids, qc_cids, types, act_cids = 0, set(), set(), collections.Counter(), set()
    dropped, assays = collections.Counter(), collections.Counter()
    cue = {"activator_like": set(), "inhibitor_like": set(), "unlabelled": set()}
    rows = d["Table"]["Row"]
    for r in rows:
        cell = r["Cell"]
        name = (cell[ix["Activity Name"]] or "").upper()
        q = cell[ix["Activity Qualifier"]] or "="
        val = cell[ix["Activity Value [uM]"]]
        out = cell[ix["Activity Outcome"]]
        if name not in _POTENCY_NAMES or q in (">", ">=") or out == "Inactive" or val in ("", None):
            continue
        try:
            v = float(val)
        except ValueError:
            continue
        if v <= 10.0:
            potent += 1
            cid = cell[ix["CID"]]
            cids.add(cid)
            types[name] += 1
            if name in ("EC50", "AC50"):
                act_cids.add(cid)
            an = cell[ix["Assay Name"]] or ""
            key = ("activator_like" if (_ACT_CUE.search(an) and not _INH_CUE.search(an)) else
                   "inhibitor_like" if _INH_CUE.search(an) else "unlabelled")
            cue[key].add(cid)
            if _qc_pass(an, gene, toks):
                qc_cids.add(cid)
                assays[an[:90]] += 1
            else:
                dropped["profiling" if _PROFILING.search(an) else "assay_name_does_not_mention_target"] += 1
    return {"status": "ok", "n_rows": len(rows), "n_potent_rows": potent, "n_potent_cids": len(cids),
            "types": ";".join(f"{k}:{v}" for k, v in types.most_common(5)), "n_ec50_like_cids": len(act_cids),
            "n_potent_cids_qc": len(qc_cids), "qc_dropped": ";".join(f"{k}:{v}" for k, v in dropped.items()),
            "assay_cue": {k: len(v) for k, v in cue.items()},
            "top_assay": assays.most_common(1)[0][0] if assays else ""}


def pubchem_many(genes: dict, workers: int = 2) -> dict[str, dict | None]:
    """genes: {gene: {'uniprot':..., 'protein_name':...}}"""
    out = {}

    def one(g):
        try:
            return pubchem_potent(g["uniprot"], g["gene"], g.get("protein_name", ""))
        except CacheMiss:
            MISSING.setdefault("pubchem_accessions", []).append(g["uniprot"])
            return None

    items = sorted(genes.values(), key=lambda g: g["uniprot"])
    with cf.ThreadPoolExecutor(workers) as ex:
        for g, r in zip(items, ex.map(one, items)):
            out[g["uniprot"]] = r
    return out


def pharos_target(accession: str):
    d = graphql("pharos", PHAROS_URL, PHAROS_Q, {"u": accession})
    return d["data"]["target"]


def pharos_many(accessions, workers: int = 4) -> dict[str, dict | None]:
    accs = sorted(set(accessions))
    out = {}

    def one(a):
        try:
            return pharos_target(a)
        except CacheMiss:
            MISSING.setdefault("pharos_accessions", []).append(a)
            return None

    with cf.ThreadPoolExecutor(workers) as ex:
        for a, r in zip(accs, ex.map(one, accs)):
            out[a] = r
    return out
