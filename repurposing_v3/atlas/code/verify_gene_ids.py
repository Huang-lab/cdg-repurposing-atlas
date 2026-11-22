"""Check the identifiers on the gene pages of the atlas against HGNC and the Mondo ontology (atlas tool; needs a network).

usage: python -I verify_gene_ids.py <atlas.json> <out gene_id_check.csv>
Each gene page links to its HGNC, NCBI Gene, Ensembl and UniProt records and, for some genes, to Mondo records; the identifiers come from the gene universe.
For every gene the HGNC record of its HGNC id must give the same symbol (or a registered alias or previous symbol, which is reported), the same NCBI Gene id, the same Ensembl gene id and the same UniProt accession.
Every Mondo id is looked up in the OLS4 service of EMBL-EBI and must be a current term.
Requests carry only public identifiers and the client string generic-client, at most two per second.
An identifier that does not have its expected form (HGNC:digits, MONDO: and seven digits) is not sent; the others are percent-encoded.
curl is used only when Python cannot verify a server's certificate chain, and it is started with -q so that no configuration file adds options to a request.
The result is a table with one row per gene and a status column (ok, alias, previous or mismatch); build and tests accept ok, alias and previous.
"""
import csv
import json
import re
import ssl
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

atlas, out = Path(sys.argv[1]), Path(sys.argv[2])
genes = json.loads(atlas.read_text(encoding="utf-8"))["genes"]
UA = "generic-client"
HGNC_ID = r"HGNC:\d+"
MONDO_ID = r"MONDO:\d{7}"
_last = [0.0]


def quoted(pattern: str, value: str) -> str:
    """An identifier of the atlas data for a URL: it must have the expected form, and it is percent-encoded."""
    if not re.fullmatch(pattern, value):
        raise SystemExit(f"unexpected identifier {value!r}: it is not sent")
    return urllib.parse.quote(value, safe="")


def get_json(url: str, accept: str = "application/json"):
    """GET a JSON document politely; fall back to curl when the Python trust store cannot verify a server's certificate chain."""
    wait = 0.5 - (time.time() - _last[0])
    if wait > 0:
        time.sleep(wait)
    _last[0] = time.time()
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": accept})
    try:
        with urllib.request.urlopen(req, timeout=30, context=ssl.create_default_context()) as r:
            return json.loads(r.read().decode("utf-8"))
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return None
        raise
    except (ssl.SSLError, urllib.error.URLError) as e:
        reason = getattr(e, "reason", e)
        if not isinstance(reason, ssl.SSLCertVerificationError):
            raise
        res = subprocess.run(["curl", "-q", "-sS", "-m", "30", "-A", UA, "-H", f"Accept: {accept}", url], capture_output=True, text=True)
        return json.loads(res.stdout) if res.returncode == 0 and res.stdout.strip().startswith(("{", "[")) else None


rows = []
now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
for g in genes:
    i = g["ids"]
    d = get_json(f"https://rest.genenames.org/fetch/hgnc_id/{quoted(HGNC_ID, i['hgnc'])}")
    docs = ((d or {}).get("response") or {}).get("docs") or []
    r = {"gene": g["g"], "hgnc_id": i["hgnc"], "hgnc_symbol": "", "status": "mismatch", "entrez_ok": "no", "ensembl_ok": "no", "uniprot_ok": "no", "mondo": ";".join(g["mondo"]), "mondo_bad": "", "checked_utc": now}
    if docs:
        h = docs[0]
        r["hgnc_symbol"] = h.get("symbol", "")
        if h.get("symbol") == g["g"]:
            r["status"] = "ok"
        elif g["g"] in h.get("alias_symbol", []):
            r["status"] = "alias"
        elif g["g"] in h.get("prev_symbol", []):
            r["status"] = "previous"
        r["entrez_ok"] = "yes" if str(h.get("entrez_id", "")) == i["entrez"] else "no"
        r["ensembl_ok"] = "yes" if h.get("ensembl_gene_id") == i["ensembl"] else "no"
        r["uniprot_ok"] = "yes" if i["uniprot"] in h.get("uniprot_ids", []) else "no"
    bad = []
    for m in g["mondo"]:
        t = get_json(f"https://www.ebi.ac.uk/ols4/api/ontologies/mondo/terms?obo_id={quoted(MONDO_ID, m)}")
        terms = ((t or {}).get("_embedded") or {}).get("terms") or []
        if not terms or terms[0].get("is_obsolete"):
            bad.append(m)
    r["mondo_bad"] = ";".join(bad)
    rows.append(r)
cols = ["gene", "hgnc_id", "hgnc_symbol", "status", "entrez_ok", "ensembl_ok", "uniprot_ok", "mondo", "mondo_bad", "checked_utc"]
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, cols, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
print(json.dumps({"genes": len(rows), "status": dict(Counter(r["status"] for r in rows)), "entrez_bad": sum(r["entrez_ok"] == "no" for r in rows), "ensembl_bad": sum(r["ensembl_ok"] == "no" for r in rows),
                  "uniprot_bad": sum(r["uniprot_ok"] == "no" for r in rows), "mondo_bad": sum(1 for r in rows if r["mondo_bad"])}))
