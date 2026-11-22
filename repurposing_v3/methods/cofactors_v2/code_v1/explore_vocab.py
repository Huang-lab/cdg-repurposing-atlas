"""Pre-freeze vocabulary survey of the downloaded UniProt entries.

This prints only aggregate vocabularies and counts (ECO codes, cofactor
names, binding ligand names, activity-regulation sentence shapes).
It deliberately prints nothing per gene, so that the protocol is written
from the shape of the data and not from any particular gene.

Usage:  .venv/bin/python -I code/explore_vocab.py
"""

from __future__ import annotations

import collections
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import DATA  # noqa: E402


def main() -> None:
    d = json.loads((DATA / "uniprot" / "uniprot_entries.json").read_text(encoding="utf-8"))
    entries = d["entries"]
    print("entries", len(entries))
    types = collections.Counter()
    eco_cof = collections.Counter()
    eco_ar = collections.Counter()
    eco_bind = collections.Counter()
    eco_cat = collections.Counter()
    cof_names = collections.Counter()
    cof_comment_sizes = collections.Counter()
    n_with_cof = 0
    n_with_ar = 0
    n_with_bind_ligand = 0
    lig_names = collections.Counter()
    lig_labels = collections.Counter()
    ar_first_words = collections.Counter()
    ar_sentences = []
    for e in entries.values():
        has_cof = has_ar = False
        for c in e.get("comments", []):
            types[c["commentType"]] += 1
            if c["commentType"] == "COFACTOR":
                has_cof = True
                cs = c.get("cofactors", [])
                cof_comment_sizes[len(cs)] += 1
                for cf in cs:
                    cof_names[cf["name"]] += 1
                    for ev in cf.get("evidences", []):
                        eco_cof[ev["evidenceCode"]] += 1
            elif c["commentType"] == "ACTIVITY REGULATION":
                has_ar = True
                for t in c.get("texts", []):
                    for ev in t.get("evidences", []):
                        eco_ar[ev["evidenceCode"]] += 1
                    ar_sentences.append(t["value"])
                    ar_first_words[" ".join(t["value"].split()[:2])] += 1
            elif c["commentType"] == "CATALYTIC ACTIVITY":
                for ev in c.get("reaction", {}).get("evidences", []):
                    eco_cat[ev["evidenceCode"]] += 1
        n_with_cof += has_cof
        n_with_ar += has_ar
        has_lig = False
        for f in e.get("features", []):
            if f["type"] == "Binding site":
                lig = f.get("ligand")
                if lig:
                    has_lig = True
                    lig_names[(lig.get("name"), lig.get("id"))] += 1
                    lig_labels[lig.get("label")] += 1
                for ev in f.get("evidences", []):
                    eco_bind[ev["evidenceCode"]] += 1
        n_with_bind_ligand += has_lig
    print("comment types", dict(types))
    print(
        "entries with COFACTOR comment",
        n_with_cof,
        "ACTIVITY REGULATION",
        n_with_ar,
        "binding ligand",
        n_with_bind_ligand,
    )
    print("cofactors per COFACTOR comment", dict(cof_comment_sizes))
    print("ECO in COFACTOR", dict(eco_cof))
    print("ECO in ACTIVITY REGULATION", dict(eco_ar))
    print("ECO in binding sites", dict(eco_bind))
    print("ECO in reactions", dict(eco_cat))
    print("COFACTOR names", cof_names.most_common(60))
    print("binding ligand labels", lig_labels.most_common(20))
    print("binding ligands (top 70)", lig_names.most_common(70))
    print("n activity-regulation sentences", len(ar_sentences))
    print("first two words", ar_first_words.most_common(40))
    trig = collections.Counter()
    for s in ar_sentences:
        for m in re.finditer(
            r"\b(activated|stimulated|enhanced|potentiated|increased|inhibited|repressed|inactivated|blocked|regulated|dependent|requires?)\b",
            s,
            re.I,
        ):
            trig[m.group(1).lower()] += 1
    print("trigger words", trig.most_common())


if __name__ == "__main__":
    main()
