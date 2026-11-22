#!/usr/bin/env python3
"""Strip a cached HTML page (the Google Patents page of EP3275863A1) to plain text.

Usage: python3 -I scripts/html_text.py INPUT_HTML OUTPUT_TXT
"""
import html
import re
import sys

t = open(sys.argv[1], errors="replace").read()
t = re.sub(r"<script.*?</script>", " ", t, flags=re.S)
t = re.sub(r"<style.*?</style>", " ", t, flags=re.S)
t = re.sub(r"</(p|div|li|tr|h\d|section)>", "\n", t)
txt = html.unescape(re.sub(r"<[^>]+>", " ", t))
txt = re.sub(r"[ \t]+", " ", txt)
txt = re.sub(r"\n\s*\n+", "\n", txt)
open(sys.argv[2], "w").write(txt)
print("wrote", sys.argv[2], len(txt), "characters")
