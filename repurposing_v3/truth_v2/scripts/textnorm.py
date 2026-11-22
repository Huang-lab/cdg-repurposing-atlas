"""Shared text normalisation for quotes and cached source documents.

A cached document (JATS/NXML/HTML) is rendered to plain text as follows:
table cells end with " | ", table rows and block elements end with a newline, every other tag becomes a space,
HTML entities are unescaped, Unicode is NFKC-normalised, and all whitespace runs collapse to one space.
A quote is normalised the same way (without the tag step) and must be a substring of the rendered document.
A quote may hold several fragments separated by " [...] "; each fragment must occur.

Usage as a tool: python3 -I textnorm.py <cached file> "<quote>"   (prints FOUND or MISSING per fragment)
"""
import html
import re
import sys
import unicodedata

SEP = " [...] "


def norm(s):
    s = unicodedata.normalize("NFKC", s)
    s = s.replace("‐", "-").replace("‑", "-").replace("‒", "-").replace("–", "-")
    s = s.replace("−", "-").replace("’", "'").replace("‘", "'").replace("“", '"').replace("”", '"')
    s = re.sub(r"\s+", " ", s).strip()
    s = re.sub(r"\s*\|\s*", " | ", s)
    return s


def render(raw):
    raw = re.sub(r"(?s)<!--.*?-->", " ", raw)
    raw = re.sub(r"(?is)<(script|style)[^>]*>.*?</\1>", " ", raw)
    raw = re.sub(r"(?i)</t[hd]\s*>", " | ", raw)
    raw = re.sub(r"(?i)<(br|/p|/tr|/title|/li|/sec|/caption)\b[^>]*>", " \n ", raw)
    raw = re.sub(r"<[^>]+>", " ", raw)
    return norm(html.unescape(raw))


_cache = {}


def doc_text(path):
    if path not in _cache:
        _cache[path] = render(open(path, encoding="utf-8", errors="replace").read())
    return _cache[path]


def quote_ok(path, quote):
    text = doc_text(path)
    frags = [norm(f) for f in quote.split(SEP)]
    return [(f, f in text) for f in frags if f]


if __name__ == "__main__":
    for f, ok in quote_ok(sys.argv[1], sys.argv[2]):
        print("FOUND" if ok else "MISSING", "|", f[:200])
