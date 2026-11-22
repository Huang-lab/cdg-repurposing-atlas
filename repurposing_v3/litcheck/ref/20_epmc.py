"""Europe PMC searches Q1 (pair), Q2 (fill-up) and Q3 (class). Raw JSON goes to data/europepmc*/."""
from __future__ import annotations

import csv
import html
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import qbuild  # noqa: E402
from common import DATA, RESULTS, load_candidates, pass_no, pass_suffix  # noqa: E402
from httpcache import QueryLog, get  # noqa: E402

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
log = QueryLog()
PAGE = 15


def search(qid: str, phase: str, pair_id: str, scope: str, query: str) -> tuple[list[dict], int]:
    params = {"query": query, "format": "json", "pageSize": PAGE, "resultType": "core"}
    r = get(EPMC, params)
    if r.status != 200:
        log.add(query_id=qid, phase=phase, pair_id=pair_id, source="europepmc", scope=scope, query_text=query,
                endpoint=EPMC, http_status=r.status, hit_count="", n_returned=0, from_cache=r.from_cache,
                cache_key=r.key, fetched_at_utc=r.fetched_at)
        raise RuntimeError(f"{qid}: HTTP {r.status} {r.text[:300]}")
    d = r.json()
    recs = d["resultList"]["result"]
    hits = d.get("hitCount", 0)
    out = DATA / "europepmc"
    out.mkdir(parents=True, exist_ok=True)
    (out / f"{qid}.json").write_text(json.dumps({
        "_meta": {"query_id": qid, "query": query, "hitCount": hits, "cache_key": r.key,
                  "fetched_at_utc": r.fetched_at, "http_status": r.status, "version": d.get("version")},
        "records": recs}, indent=1))
    rdir = DATA / "europepmc_records"
    rdir.mkdir(parents=True, exist_ok=True)
    for x in recs:
        (rdir / f"{x['source']}_{x['id']}.json").write_text(json.dumps({"_meta": {"retrieved_by": qid, "cache_key": r.key,
                                                                                   "fetched_at_utc": r.fetched_at},
                                                                         "record": x}, indent=1))
    log.add(query_id=qid, phase=phase, pair_id=pair_id, source="europepmc", scope=scope, query_text=query,
            endpoint=EPMC, http_status=r.status, hit_count=hits, n_returned=len(recs), from_cache=r.from_cache,
            cache_key=r.key, fetched_at_utc=r.fetched_at)
    return recs, hits


def plain(s: str | None) -> str:
    return html.unescape(re.sub(r"<[^>]+>", " ", s or "")).strip()


def flags(rec: dict, gene_terms: list[str], int_terms: list[str]) -> tuple[bool, bool]:
    blob = (plain(rec.get("title")) + " " + plain(rec.get("abstractText"))).lower()
    return (any(t.lower() in blob for t in gene_terms), any(t.lower() in blob for t in int_terms))


def do_pair(c: dict) -> list[list]:
    pid, g = c["pair_id"], c["gene"]
    gt, it = qbuild.gene_G(g), qbuild.pair_I(pid)
    rows: list[list] = []
    recs, hits1 = search(f"EP-{pid}-Q1", "pair", pid, "pair", qbuild.epmc_q1(pid, g))
    seen = {(x["source"], x["id"]) for x in recs}
    chosen = [(x, f"EP-{pid}-Q1") for x in recs]
    if len(recs) < PAGE:
        recs2, hits2 = search(f"EP-{pid}-Q2", "pair", pid, "pair", qbuild.epmc_q2(pid, g))
        for x in recs2:
            if (x["source"], x["id"]) not in seen and len(chosen) < PAGE:
                seen.add((x["source"], x["id"]))
                chosen.append((x, f"EP-{pid}-Q2"))
    for rank, (x, qid) in enumerate(chosen, 1):
        fg, fi = flags(x, gt, it)
        rows.append(["pair", pid, qid, rank, x["source"], x["id"], x.get("pmid", ""), x.get("pubYear", ""),
                     plain(x.get("title")), (x.get("journalInfo", {}).get("journal", {}) or {}).get("title", ""),
                     ";".join((x.get("pubTypeList", {}) or {}).get("pubType", [])), bool(x.get("abstractText")),
                     fg, fi])
    return rows


def do_class(k: str) -> list[list]:
    recs, hits = search(f"EP-class-{k}-Q3", "class", "", "class", qbuild.epmc_q3(k))
    rows = []
    for rank, x in enumerate(recs, 1):
        rows.append(["class", k, f"EP-class-{k}-Q3", rank, x["source"], x["id"], x.get("pmid", ""),
                     x.get("pubYear", ""), plain(x.get("title")),
                     (x.get("journalInfo", {}).get("journal", {}) or {}).get("title", ""),
                     ";".join((x.get("pubTypeList", {}) or {}).get("pubType", [])), bool(x.get("abstractText")),
                     "", flags(x, [], qbuild.class_I(k))[1]])
    return rows


def main() -> None:
    from concurrent.futures import ThreadPoolExecutor
    cands = load_candidates()
    classes = sorted({qbuild.SYN["interventions"][c["pair_id"]]["class_key"] for c in cands})
    if pass_no() > 1:  # class-level Q3 already ran in pass 1 for these keys; their records are reused
        c1 = load_candidates(1)
        classes = [k for k in classes if k not in {qbuild.SYN["interventions"][c["pair_id"]]["class_key"] for c in c1}]
    with ThreadPoolExecutor(max_workers=10) as ex:
        pair_rows = list(ex.map(do_pair, cands))
        class_rows = list(ex.map(do_class, classes))
    rows = [r for rs in pair_rows for r in rs] + [r for rs in class_rows for r in rs]
    with (RESULTS / f"screened_records{pass_suffix()}.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["scope", "pair_or_class", "query_id", "rank", "source", "ext_id", "pmid", "year", "title",
                    "journal", "pub_types", "has_abstract", "gene_or_disease_term_in_title_abs",
                    "intervention_term_in_title_abs"])
        w.writerows(rows)
    print("screened rows:", len(rows), "pair rows:", sum(1 for r in rows if r[0] == "pair"))


if __name__ == "__main__":
    main()
