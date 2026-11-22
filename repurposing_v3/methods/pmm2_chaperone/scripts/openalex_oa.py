#!/usr/bin/env python3
"""List the open-access locations that OpenAlex knows for DOIs (no key, no contact address sent).
Usage: python3 -I scripts/openalex_oa.py DOI [DOI ...]
"""
import json
import os
import subprocess
import sys
import urllib.parse

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    for doi in sys.argv[1:]:
        url = "https://api.openalex.org/works/https://doi.org/" + doi
        rel = "openalex/" + doi.replace("/", "_") + ".json"
        try:
            subprocess.run([sys.executable, "-I", os.path.join(ROOT, "scripts", "fetch.py"), url, rel],
                           check=True, stdout=subprocess.DEVNULL)
        except subprocess.CalledProcessError:
            print(doi, "-> not found in OpenAlex")
            continue
        with open(os.path.join(ROOT, "data", "raw", rel)) as fh:
            d = json.load(fh)
        print("=" * 90)
        print(doi, "|", d.get("title"), "|", d.get("publication_year"))
        print("  open_access:", d.get("open_access"))
        for loc in d.get("locations", []):
            src = (loc.get("source") or {}).get("display_name")
            print("   loc:", loc.get("is_oa"), loc.get("version"), loc.get("license"), "|", src, "|", loc.get("pdf_url"), "|", loc.get("landing_page_url"))


if __name__ == "__main__":
    main()
