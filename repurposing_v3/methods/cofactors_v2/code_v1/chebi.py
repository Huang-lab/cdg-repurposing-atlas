"""Minimal ChEBI OBO reader (chebi_lite.obo.gz): names, parents and roles.

Only what the sweep needs is parsed: id, name, alt ids, is_a parents and
has-role relationships (RO:0000087).
"""

from __future__ import annotations

import gzip
import re
from pathlib import Path

HAS_ROLE = "RO:0000087"
# Relationships that link forms of the same chemical entity: conjugate base (RO:0018033),
# conjugate acid (RO:0018034), tautomer (RO:0018036) and enantiomer (RO:0018039).
EQUIVALENCE_RELATIONS = ("RO:0018033", "RO:0018034", "RO:0018036", "RO:0018039")

# ChEBI role classes used to describe chemicals (informational; the class of a
# chemical in the sweep comes from vocab/chemical_classes.tsv, ChEBI roles are a
# cross-check and a fallback for chemicals that file does not list).
ROLE_COFACTOR = "CHEBI:23357"
ROLE_COENZYME = "CHEBI:23354"
ROLE_VITAMIN = "CHEBI:33229"
ROLE_NUTRIENT = "CHEBI:33284"
ROLE_MICRONUTRIENT = "CHEBI:27027"
ROLE_TRACE_ELEMENT = "CHEBI:27027"  # micronutrient (trace elements are listed under it)
ROLE_METAL_CATION = "CHEBI:25213"


class Chebi:
    def __init__(self, path: Path):
        self.name: dict[str, str] = {}
        self.parents: dict[str, list[str]] = {}
        self.roles: dict[str, list[str]] = {}
        self.alt: dict[str, str] = {}
        self.links: dict[str, set[str]] = {}
        self._by_name: dict[str, list[str]] = {}
        self._load(path)

    def _load(self, path: Path) -> None:
        cur = None
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            for line in fh:
                line = line.rstrip("\n")
                if line == "[Term]":
                    cur = None
                    continue
                if line.startswith("[") and line.endswith("]"):
                    cur = None
                    continue
                if line.startswith("id: CHEBI:"):
                    cur = line[4:].strip()
                    self.parents[cur] = []
                    self.roles[cur] = []
                    continue
                if cur is None:
                    continue
                if line.startswith("name: "):
                    self.name[cur] = line[6:]
                    self._by_name.setdefault(line[6:].lower(), []).append(cur)
                elif line.startswith("alt_id: "):
                    self.alt[line[8:].strip()] = cur
                elif line.startswith("is_a: "):
                    m = re.match(r"is_a: (CHEBI:\d+)", line)
                    if m:
                        self.parents[cur].append(m.group(1))
                elif line.startswith("relationship: " + HAS_ROLE):
                    m = re.match(r"relationship: RO:0000087 (CHEBI:\d+)", line)
                    if m:
                        self.roles[cur].append(m.group(1))
                elif line.startswith("relationship: RO:00180"):
                    m = re.match(r"relationship: (RO:\d+) (CHEBI:\d+)", line)
                    if m and m.group(1) in EQUIVALENCE_RELATIONS:
                        self.links.setdefault(cur, set()).add(m.group(2))
                        self.links.setdefault(m.group(2), set()).add(cur)

    def canonical(self, chebi_id: str) -> str:
        """Follow an alternative id to its primary id."""
        return self.alt.get(chebi_id, chebi_id)

    def closure(self, chebi_id: str, max_depth: int = 3) -> set[str]:
        """The id, its alternative ids and the ids reachable through conjugate acid or base,
        tautomer and enantiomer links (breadth first, at most max_depth steps)."""
        start = self.canonical(chebi_id)
        seen = {start}
        frontier = {start}
        for _ in range(max_depth):
            nxt: set[str] = set()
            for x in frontier:
                for y in self.links.get(x, ()):
                    if y not in seen:
                        seen.add(y)
                        nxt.add(y)
            frontier = nxt
            if not frontier:
                break
        return seen

    def by_name(self, name: str) -> list[str]:
        return list(self._by_name.get(name.lower(), []))

    def ancestors(self, chebi_id: str) -> set[str]:
        seen: set[str] = set()
        stack = [self.canonical(chebi_id)]
        while stack:
            x = stack.pop()
            for p in self.parents.get(x, []):
                if p not in seen:
                    seen.add(p)
                    stack.append(p)
        return seen

    def role_set(self, chebi_id: str) -> set[str]:
        """Roles of a chemical, including roles inherited through its is_a ancestors,
        each expanded with the role's own is_a ancestors."""
        cid = self.canonical(chebi_id)
        out: set[str] = set()
        for node in {cid} | self.ancestors(cid):
            for r in self.roles.get(node, []):
                out.add(r)
                out |= self.ancestors(r)
        return out
