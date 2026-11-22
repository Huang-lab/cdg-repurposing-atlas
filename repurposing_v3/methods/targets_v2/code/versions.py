"""Record the version and retrieval date of every data source used."""
from __future__ import annotations

import glob
import json

import fetch
from common import CACHE, RESULTS, cache_meta, cached_request, log, utc_today


def _first_meta(source: str):
    for p in sorted(glob.glob(str(CACHE / source / "*" / "*.json")))[:1]:
        return json.load(open(p))["meta"]
    return {}


def collect(dg_sources_used: set[str] | None = None) -> dict:
    v = {"run_date_utc": utc_today()}
    # Open Targets
    try:
        m = fetch.fetch_ot_meta()
        v["open_targets"] = {"api": m["apiVersion"], "data_version": m["dataVersion"], "endpoint": "https://api.platform.opentargets.org/api/v4/graphql",
                             "retrieved_utc": (_first_meta("ot") or {}).get("fetched_utc")}
    except Exception as exc:  # pragma: no cover
        v["open_targets"] = {"error": str(exc)[:200]}
    # DGIdb
    try:
        d = fetch.fetch_dgidb_meta()
        srcs = {s["sourceDbName"]: s["sourceDbVersion"] for s in d["sources"]["nodes"]}
        keep = {k: srcs[k] for k in sorted(srcs) if (not dg_sources_used or k in dg_sources_used)}
        v["dgidb"] = {"service": d["serviceInfo"], "endpoint": "https://dgidb.org/api/graphql", "source_versions_used": keep,
                      "retrieved_utc": (_first_meta("dgidb") or {}).get("fetched_utc")}
    except Exception as exc:  # pragma: no cover
        v["dgidb"] = {"error": str(exc)[:200]}
    # ChEMBL
    ch = {"endpoint": "https://www.ebi.ac.uk/chembl/api/data"}
    try:
        st = fetch.chembl_status()
        ch.update({"release": st.get("chembl_db_version"), "release_date": st.get("chembl_release_date")})
    except Exception:
        ch.update({"release": "ChEMBL_37 (from the one successful status call on 2026-11-19; release date 2026-05-01)",
                   "note": "status endpoint not cached"})
    n_cached = len(glob.glob(str(CACHE / "chembl" / "*" / "*.json")))
    ch["cached_responses"] = n_cached
    v["chembl_rest"] = ch
    v["uniprot"] = {"endpoint": "https://rest.uniprot.org/uniprotkb/search", **fetch.uniprot_release()}
    v["pubchem"] = {"endpoint": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/protein/accession/{acc}/concise/JSON", "retrieved_utc": (_first_meta("pubchem") or {}).get("fetched_utc")}
    v["pharos"] = {"endpoint": "https://pharos-api.ncats.io/graphql", "retrieved_utc": (_first_meta("pharos") or {}).get("fetched_utc")}
    v["omnipath"] = {"endpoint": "https://omnipathdb.org/interactions", "server": "omnipath-server 0.1.5 (as reported on 2026-11-19)",
                     "retrieved_utc": (_first_meta("omnipath") or {}).get("fetched_utc"), "signor_via": "OmniPath (SIGNOR is one integrated resource)"}
    (RESULTS / "source_versions.json").write_text(json.dumps(v, indent=1))
    return v
