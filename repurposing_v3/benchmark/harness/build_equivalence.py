#!/usr/bin/env python
"""Label-free equivalence groups for L_nutr (coordinator tool).

Different library ids can be the same intervention: anomers and open-chain forms of one sugar, and the salts and hydrates of one trace metal.
A method that scores one form should be credited for all of them, and a truth row may point at any of them.
This script groups such items by chemistry only (ChEBI is_a closure for named monosaccharide parents, element name for trace metals).
It reads no treatment label.

Usage: python -I build_equivalence.py <library_dir> <chebi_lite.obo.gz> <out.csv>
"""
import csv
import gzip
import re
import sys
from collections import defaultdict
from pathlib import Path

SUGAR_PARENT_NAMES = [
    "D-glucose", "D-galactose", "D-mannose", "L-fucose", "D-fructose", "D-ribose", "D-xylose", "L-arabinose",
    "L-rhamnose", "D-glucosamine", "D-galactosamine", "D-mannosamine", "N-acetyl-D-glucosamine",
    "N-acetyl-D-galactosamine", "N-acetyl-D-mannosamine", "N-acetylneuraminic acid", "D-glucuronic acid",
    "D-galacturonic acid", "2-deoxy-D-ribose", "D-arabinose", "L-sorbose", "D-tagatose",
]
# normalised names (lower case, anomer and D/L prefixes removed) that count as a form of the parent sugar itself
SUGAR_FORMS = {
    "D-glucose": {"glucose", "glucopyranose", "glucofuranose"},
    "D-galactose": {"galactose", "galactopyranose", "galactofuranose"},
    "D-mannose": {"mannose", "mannopyranose", "mannofuranose"},
    "L-fucose": {"fucose", "fucopyranose", "fucofuranose", "6-deoxy-l-galactose"},
    "D-fructose": {"fructose", "fructopyranose", "fructofuranose"},
    "D-ribose": {"ribose", "ribopyranose", "ribofuranose"},
    "D-xylose": {"xylose", "xylopyranose", "xylofuranose"},
    "L-arabinose": {"arabinose", "arabinopyranose", "arabinofuranose"},
    "L-rhamnose": {"rhamnose", "rhamnopyranose", "rhamnofuranose"},
    "D-glucosamine": {"glucosamine", "glucopyranosamine"},
    "D-galactosamine": {"galactosamine", "galactopyranosamine"},
    "D-mannosamine": {"mannosamine", "mannopyranosamine"},
    "N-acetyl-D-glucosamine": {"n-acetylglucosamine", "n-acetyl-d-glucosamine", "n-acetylglucopyranosamine"},
    "N-acetyl-D-galactosamine": {"n-acetylgalactosamine", "n-acetyl-d-galactosamine"},
    "N-acetyl-D-mannosamine": {"n-acetylmannosamine", "n-acetyl-d-mannosamine"},
    "N-acetylneuraminic acid": {"n-acetylneuraminic acid", "n-acetylneuraminate", "n-acetyl-neuraminic acid", "sialic acid"},
    "D-glucuronic acid": {"glucuronic acid", "glucuronate", "glucopyranuronic acid"},
    "D-galacturonic acid": {"galacturonic acid", "galacturonate", "galactopyranuronic acid"},
    "2-deoxy-D-ribose": {"2-deoxyribose", "2-deoxy-d-ribose", "2-deoxyribopyranose", "2-deoxyribofuranose"},
    "D-arabinose": {"arabinose", "arabinopyranose", "arabinofuranose"},
    "L-sorbose": {"sorbose", "sorbopyranose", "sorbofuranose"},
    "D-tagatose": {"tagatose", "tagatopyranose", "tagatofuranose"},
}
METALS = ["manganese", "zinc", "copper", "iron", "cobalt", "selenium", "molybdenum", "chromium"]
METAL_EXCLUDE = re.compile(r"porphyrin|heme|haem|phthalocyanine|complex|cyanide|oxo|protein|ferrichrome|ferritin|sulfide cluster", re.I)


def clean(name: str) -> str:
    return re.sub(r"</?[a-z]+>", "", name).strip()


def norm(name: str) -> str:
    n = clean(name).lower()
    n = re.sub(r"^(?:alpha|beta|\u03b1|\u03b2)-", "", n)
    n = re.sub(r"^(?:aldehydo|keto)-", "", n)
    n = re.sub(r"^[dl]-", "", n)
    return n


def parse_obo(path: Path):
    terms = {}
    cur = None
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line == "[Term]":
                cur = None
            elif line.startswith("id: CHEBI:") and cur is None:
                cur = line[4:]
                terms[cur] = {"name": "", "is_a": set()}
            elif cur is not None:
                if line.startswith("name: "):
                    terms[cur]["name"] = line[6:]
                elif line.startswith("is_a: CHEBI:"):
                    terms[cur]["is_a"].add(line[6:].split(" ")[0])
    return terms


def main():
    libdir, obo, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    terms = parse_obo(obo)
    by_name = defaultdict(list)
    for cid, t in terms.items():
        by_name[t["name"]].append(cid)
    closure_cache = {}

    def closure(cid):
        if cid in closure_cache:
            return closure_cache[cid]
        seen = {cid}
        stack = [cid]
        while stack:
            x = stack.pop()
            for p in terms.get(x, {}).get("is_a", ()):
                if p not in seen:
                    seen.add(p)
                    stack.append(p)
        closure_cache[cid] = seen
        return seen

    parents = {}
    for nm in SUGAR_PARENT_NAMES:
        ids = by_name.get(nm, [])
        if len(ids) != 1:
            print(f"warning: parent {nm} matches {len(ids)} ChEBI entities: {ids}", file=sys.stderr)
        if ids:
            parents[ids[0]] = nm
    depth_of_parent = {pid: len(closure(pid)) for pid in parents}  # deeper = more specific

    rows = list(csv.DictReader((libdir / "L_nutr.csv").open(newline="", encoding="utf-8")))
    groups = defaultdict(list)
    dropped = []
    for r in rows:
        cid = r["chebi_id"]
        nm = clean(r["name"])
        key = None
        # sugars: most specific named parent in the is_a closure
        if cid in terms:
            cands = [pid for pid in parents if pid in closure(cid)]
            if cands:
                pid = max(cands, key=lambda p: depth_of_parent[p])
                forms = SUGAR_FORMS[parents[pid]]
                names = {norm(nm), norm(terms[cid]["name"])}
                if names & forms:
                    key = ("sugar", parents[pid])
                else:
                    dropped.append((r["intervention_id"], nm, parents[pid]))
        # trace metals: element name at the start of the (library or ChEBI) name
        if key is None:
            chebi_name = clean(terms.get(cid, {}).get("name", ""))
            for el in METALS:
                for cand in (nm, chebi_name):
                    if re.match(rf"^{el}(\(|\s|$)", cand, re.I) and not METAL_EXCLUDE.search(cand):
                        key = ("metal", el)
                        break
                if key:
                    break
        if key:
            groups[key].append(r)
    with out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["intervention_id", "group_id", "group_name", "rule", "member_name", "chebi_id"])
        for (kind, nm), members in sorted(groups.items()):
            if len(members) < 2:
                continue
            gid = f"EQ:{kind}:{nm.replace(' ', '_')}"
            for r in sorted(members, key=lambda x: int(x["intervention_id"].split(":")[1])):
                w.writerow([r["intervention_id"], gid, nm, kind, clean(r["name"]), r["chebi_id"]])
    for d in dropped:
        print("not a form of the parent, left alone:", d, file=sys.stderr)
    n_groups = sum(1 for m in groups.values() if len(m) >= 2)
    n_items = sum(len(m) for m in groups.values() if len(m) >= 2)
    print(f"{n_groups} groups with at least 2 members, {n_items} library items; singletons ignored")


if __name__ == "__main__":
    main()
