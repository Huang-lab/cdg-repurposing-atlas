"""Generic identifier mapping from method agents to the frozen library L_drug (no treatment label is read).

An agent of the frozen matcher carries a ChEMBL parent-molecule id (ChEMBL REST, Open Targets, or a ChEMBL concept id of DGIdb),
or only a name (other DGIdb concept ids).
Routes, in this order:
  chembl_id     : the agent's ChEMBL id equals the `chembl_id` of a library item;
  chembl_parent : the parent molecule of the agent's ChEMBL id (ChEMBL molecule hierarchy: a salt or hydrate form points at its parent)
                  equals the `chembl_id` of a library item;
  name_key      : the salt-insensitive upper-case name key of the frozen matcher (match.norm_name) equals the key of a library item.
Every library item that shares the name key of a matched item receives the agent as well (salts, esters, hydrates and enantiomers of
one active moiety, which the scorer does not group for L_drug), so a truth row that points at any form is scored in the same way.
Agents that match nothing are outside the library (biologics, tool compounds below clinical stage, preclinical agents) and are recorded.
"""
from __future__ import annotations

import csv
import re
from collections import defaultdict

import u_boot  # noqa: F401
import match as M  # frozen: norm_name


def key_of(name: str) -> str:
    return M.norm_name(name)


class LibraryIndex:
    def __init__(self, library_csv, id_col="intervention_id", name_col="name", chembl_col="chembl_id"):
        self.rows = list(csv.DictReader(open(library_csv, newline="", encoding="utf-8")))
        self.name = {r[id_col]: r[name_col] for r in self.rows}
        self.by_chembl: dict[str, list[str]] = defaultdict(list)
        self.by_key: dict[str, list[str]] = defaultdict(list)
        for r in self.rows:
            if r.get(chembl_col):
                self.by_chembl[r[chembl_col]].append(r[id_col])
            k = key_of(r[name_col])
            if k:
                self.by_key[k].append(r[id_col])

    def map_agent(self, agent_id: str, agent_name: str, parent_of: dict | None = None):
        """Return (list of library ids, route). An empty list means outside the library."""
        ids: list[str] = []
        route = ""
        if agent_id and re.match(r"^CHEMBL\d+$", agent_id) and agent_id in self.by_chembl:
            ids = list(self.by_chembl[agent_id])
            route = "chembl_id"
        elif agent_id and parent_of and parent_of.get(agent_id) in self.by_chembl:
            ids = list(self.by_chembl[parent_of[agent_id]])
            route = "chembl_parent"
        k = key_of(agent_name)
        if not ids and k and k in self.by_key:
            ids = list(self.by_key[k])
            route = "name_key"
        if ids:
            # same active moiety under another library entry (salt, ester, hydrate, enantiomer)
            extra = set()
            for i in ids:
                extra.update(self.by_key.get(key_of(self.name[i]), []))
            ids = sorted(set(ids) | extra, key=lambda s: int(s.split(":")[1]))
        return ids, route
