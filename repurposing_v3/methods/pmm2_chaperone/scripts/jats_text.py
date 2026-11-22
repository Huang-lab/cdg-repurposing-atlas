#!/usr/bin/env python3
"""Fetch the Europe PMC full-text JATS XML of an open-access PMCID and write a plain-text view.

Usage: python3 -I scripts/jats_text.py PMCID [PMCID ...]
Output: data/derived/text/<PMCID>.txt (title, section headings, paragraphs, tables as rows, figure captions)
"""
import os
import subprocess
import sys
import xml.etree.ElementTree as ET

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def itertext(el):
    return " ".join("".join(el.itertext()).split())


def render(node, out, depth=0):
    for child in node:
        tag = child.tag.split("}")[-1]
        if tag == "title":
            out.append("\n" + "#" * min(depth + 1, 4) + " " + itertext(child))
        elif tag == "p":
            out.append(itertext(child))
        elif tag == "sec":
            render(child, out, depth + 1)
        elif tag in ("table-wrap",):
            label = child.find("label")
            cap = child.find("caption")
            out.append("\n[TABLE] " + (itertext(label) if label is not None else "") + " " + (itertext(cap) if cap is not None else ""))
            for tr in child.iter("tr"):
                cells = [itertext(c) for c in tr if c.tag.split("}")[-1] in ("td", "th")]
                out.append(" | ".join(cells))
            for fn in child.iter("table-wrap-foot"):
                out.append("[TABLE NOTE] " + itertext(fn))
        elif tag == "fig":
            label = child.find("label")
            cap = child.find("caption")
            graphic = child.find("graphic")
            href = graphic.attrib.get("{http://www.w3.org/1999/xlink}href") if graphic is not None else ""
            out.append("\n[FIGURE] " + (itertext(label) if label is not None else "") + " " + (itertext(cap) if cap is not None else "") + f" (graphic: {href})")
        elif tag in ("list",):
            for li in child.iter("list-item"):
                out.append(" - " + itertext(li))
        elif tag == "supplementary-material":
            out.append("[SUPPLEMENT] " + itertext(child))
        else:
            render(child, out, depth)


def main():
    for pmc in sys.argv[1:]:
        url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML"
        rel = f"europepmc_fulltext/{pmc}.xml"
        subprocess.run([sys.executable, "-I", os.path.join(ROOT, "scripts", "fetch.py"), url, rel], check=True, stdout=subprocess.DEVNULL)
        tree = ET.parse(os.path.join(ROOT, "data", "raw", rel))
        root = tree.getroot()
        out = []
        title = root.find(".//article-title")
        out.append("TITLE: " + (itertext(title) if title is not None else ""))
        abstract = root.find(".//abstract")
        if abstract is not None:
            out.append("ABSTRACT: " + itertext(abstract))
        body = root.find("body")
        if body is not None:
            render(body, out)
        back = root.find("back")
        if back is not None:
            for sm in back.iter("supplementary-material"):
                out.append("[SUPPLEMENT] " + itertext(sm))
        dest = os.path.join(ROOT, "data", "derived", "text", f"{pmc}.txt")
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        with open(dest, "w") as fh:
            fh.write("\n".join(out))
        print(pmc, "->", dest, len("\n".join(out)), "chars")


if __name__ == "__main__":
    main()
