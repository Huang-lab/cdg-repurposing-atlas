"""ClinicalTrials.gov API v2 searches T1-T4 (PROTOCOL.md section 6). Raw JSON goes to data/ctgov*/."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import qbuild  # noqa: E402
from common import DATA, RESULTS, load_candidates, pass_no, pass_suffix  # noqa: E402
from httpcache import QueryLog, get  # noqa: E402

CT = "https://clinicaltrials.gov/api/v2/studies"
log = QueryLog()
MAX_STUDIES = 300


def run(qid: str, phase: str, pair_id: str, scope: str, params: dict) -> list[dict]:
    studies: list[dict] = []
    total = None
    token = None
    first_resp = None
    while True:
        p = {**params, "pageSize": 100, "countTotal": "true", "format": "json"}
        if token:
            p["pageToken"] = token
        r = get(CT, p)
        if first_resp is None:
            first_resp = r
        if r.status != 200:
            log.add(query_id=qid, phase=phase, pair_id=pair_id, source="ctgov", scope=scope,
                    query_text=json.dumps(params), endpoint=CT, http_status=r.status, hit_count="",
                    n_returned=len(studies), from_cache=r.from_cache, cache_key=r.key, fetched_at_utc=r.fetched_at)
            raise RuntimeError(f"{qid}: HTTP {r.status} {r.text[:300]}")
        d = r.json()
        total = d.get("totalCount", total)
        studies.extend(d.get("studies", []))
        token = d.get("nextPageToken")
        if not token or len(studies) >= MAX_STUDIES:
            break
    out = DATA / "ctgov"
    out.mkdir(parents=True, exist_ok=True)
    (out / f"{qid}.json").write_text(json.dumps({
        "_meta": {"query_id": qid, "params": params, "totalCount": total, "n_fetched": len(studies),
                  "first_page_cache_key": first_resp.key, "fetched_at_utc": first_resp.fetched_at,
                  "http_status": first_resp.status},
        "studies": studies}, indent=1))
    sdir = DATA / "ctgov_studies"
    sdir.mkdir(parents=True, exist_ok=True)
    for s in studies:
        nct = s["protocolSection"]["identificationModule"]["nctId"]
        (sdir / f"{nct}.json").write_text(json.dumps({"_meta": {"retrieved_by": qid,
                                                               "fetched_at_utc": first_resp.fetched_at,
                                                               "cache_key": first_resp.key}, "study": s}, indent=1))
    log.add(query_id=qid, phase=phase, pair_id=pair_id, source="ctgov", scope=scope,
            query_text=json.dumps(params), endpoint=CT, http_status=first_resp.status, hit_count=total,
            n_returned=len(studies), from_cache=first_resp.from_cache, cache_key=first_resp.key,
            fetched_at_utc=first_resp.fetched_at)
    return studies


def summarize(s: dict) -> dict:
    ps = s["protocolSection"]
    idm, st, des = ps["identificationModule"], ps.get("statusModule", {}), ps.get("designModule", {})
    cond = ps.get("conditionsModule", {}).get("conditions", [])
    ivs = ps.get("armsInterventionsModule", {}).get("interventions", [])
    return {"nct_id": idm["nctId"], "status": st.get("overallStatus", ""),
            "phases": "/".join(des.get("phases", [])), "study_type": des.get("studyType", ""),
            "title": idm.get("briefTitle", ""), "conditions": "; ".join(cond),
            "interventions": "; ".join(f"{i.get('type','')}:{i.get('name','')}" for i in ivs),
            "has_results": s.get("hasResults", False),
            "lead_sponsor": ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("name", "")}


def main() -> None:
    cands = load_candidates()
    genes = sorted({c["gene"] for c in cands})
    classes = sorted({qbuild.SYN["interventions"][c["pair_id"]]["class_key"] for c in cands})
    if pass_no() > 1:  # T3 (per gene) and T4 (per class) already ran in pass 1 for these keys; their tables are reused
        c1 = load_candidates(1)
        genes = [g for g in genes if g not in {c["gene"] for c in c1}]
        classes = [k for k in classes if k not in {qbuild.SYN["interventions"][c["pair_id"]]["class_key"] for c in c1}]
    tagmap: dict[str, dict] = {}

    def add(studies: list[dict], tag: str) -> None:
        for s in studies:
            row = tagmap.setdefault(s["protocolSection"]["identificationModule"]["nctId"],
                                    {**summarize(s), "tags": []})
            row["tags"].append(tag)

    for c in cands:
        pid, g = c["pair_id"], c["gene"]
        add(run(f"CT-{pid}-T1", "pair", pid, "pair", qbuild.ct_t1(pid, g)), f"{pid}:T1")
        add(run(f"CT-{pid}-T2", "pair", pid, "pair", qbuild.ct_t2(pid, g)), f"{pid}:T2")
    for g in genes:
        add(run(f"CT-{g}-T3", "gene", "", "gene", qbuild.ct_t3(g)), f"{g}:T3")
    for k in classes:
        add(run(f"CT-class-{k}-T4", "class", "", "class", qbuild.ct_t4(k)), f"class-{k}:T4")
    with (RESULTS / f"trial_candidates_raw{pass_suffix()}.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        cols = ["nct_id", "status", "phases", "study_type", "has_results", "lead_sponsor", "title", "conditions",
                "interventions", "retrieved_by"]
        w.writerow(cols)
        for nct, r in sorted(tagmap.items()):
            w.writerow([nct, r["status"], r["phases"], r["study_type"], r["has_results"], r["lead_sponsor"],
                        r["title"], r["conditions"], r["interventions"], ";".join(r["tags"])])
    print("distinct studies retrieved:", len(tagmap))


if __name__ == "__main__":
    main()
