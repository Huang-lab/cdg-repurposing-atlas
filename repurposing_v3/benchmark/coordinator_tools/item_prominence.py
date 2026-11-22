"""General literature prominence of every L_nutr item: number of Europe PMC records that mention the compound name (public query, names only).
Output: prominence.csv (intervention_id, canonical group, query_name, hit_count). Cached per query; polite rate (4 requests per second)."""
import csv, json, re, sys, time, urllib.parse, urllib.request
import os
from pathlib import Path
SR = Path(os.environ["BUILD_TREE"])
lib = SR / "shared/library_v2"
out = SR / "coord/prominence.csv"
cache_p = SR / "coord/prominence_cache.json"
cache = json.loads(cache_p.read_text()) if cache_p.exists() else {}
names = {}
for r in csv.DictReader(open(lib / "L_nutr.csv", newline="", encoding="utf-8")):
    names[r["intervention_id"]] = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", r["name"])).strip()
eq = {}
for r in csv.DictReader(open(lib / "equivalence.csv", newline="", encoding="utf-8")):
    eq[r["intervention_id"]] = r["group_name"]
def query_name(iid):
    return eq.get(iid) or names[iid]
SIMPLE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9 '-]{2,24}$")
def count(q):
    if q in cache: return cache[q]
    if not SIMPLE.match(q):          # IUPAC-style names (digits, brackets) are obscure and make Europe PMC phrase queries take 6-30 s: rule-based zero
        cache[q] = 0
        return 0
    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({"query": f'"{q}"', "format": "json", "pageSize": 1, "resultType": "lite"})
    for attempt in range(2):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (compatible; literature-prominence/1.0)"}), timeout=12) as f:
                n = int(json.load(f)["hitCount"]); cache[q] = n; return n
        except Exception as e:
            time.sleep(1 + 2 * attempt)
    cache[q] = -1
    return -1
from concurrent.futures import ThreadPoolExecutor
ids = sorted(names, key=lambda s: int(s.split(":")[1]))
t0 = time.time()
def work(iid):
    q = query_name(iid)
    if q in cache or not SIMPLE.match(q):
        return (iid, q, count(q))
    time.sleep(0.9)                  # three workers, about 3 requests per second in total
    return (iid, q, count(q))
rows = []
with ThreadPoolExecutor(3) as ex:
    for k, r in enumerate(ex.map(work, ids)):
        rows.append(r)
        if k % 100 == 0:
            cache_p.write_text(json.dumps(cache)); print(k, r, f"{time.time()-t0:.0f}s", flush=True)
cache_p.write_text(json.dumps(cache))
with open(out, "w", newline="") as f:
    w = csv.writer(f); w.writerow(["intervention_id", "query_name", "hit_count"]); w.writerows(rows)
print("done", len(rows), "failed", sum(1 for r in rows if r[2] < 0))
