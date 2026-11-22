"""Resolve a ChEBI id to a sweep chemical (family, class, ubiquitous flag).

Precedence (rule 3): nutrient or cofactor family, ubiquitous chemical, non-nutrient metal,
generic metal descriptor, unclassified.
Matching of an id uses its closure (alternative ids, conjugate acid or base, tautomer, enantiomer);
families flagged desc=True also match ids that have a family member as an is_a ancestor.
"""

from __future__ import annotations

import vocab as V
from chebi import (
    ROLE_COENZYME,
    ROLE_COFACTOR,
    ROLE_METAL_CATION,
    ROLE_MICRONUTRIENT,
    ROLE_NUTRIENT,
    ROLE_VITAMIN,
    Chebi,
)


class ChemResolver:
    def __init__(self, chebi: Chebi, families: list[dict] | None = None):
        self.chebi = chebi
        families = families if families is not None else V.FAMILIES
        self.fam_by_key = {f["key"]: f for f in families}
        self.id_to_family: dict[str, str] = {}
        self.desc_members: dict[str, set[str]] = {}
        for f in families:
            members: set[str] = set()
            for m in f["members"]:
                cl = chebi.closure(m)
                for x in cl:
                    prev = self.id_to_family.get(x)
                    if prev is not None and prev != f["key"]:
                        raise ValueError(f"ChEBI id {x} claimed by families {prev} and {f['key']}")
                    self.id_to_family[x] = f["key"]
                members |= cl
            if f.get("desc"):
                self.desc_members[f["key"]] = members
        self.ubiquitous: dict[str, str] = {}
        for k in list(V.UBIQUITOUS_IONS) + list(V.UBIQUITOUS_OTHER):
            for x in chebi.closure(k):
                self.ubiquitous[x] = k
        self.non_nutrient_metal = {x for k in V.NON_NUTRIENT_METALS for x in chebi.closure(k)}
        self.generic_metal = {x for k in V.GENERIC_METALS for x in chebi.closure(k)}
        self.ion_ids = {x for k in V.UBIQUITOUS_IONS for x in chebi.closure(k)}

    def roles(self, chebi_id: str) -> list[str]:
        """Informational ChEBI role flags of the chemical."""
        rs = self.chebi.role_set(chebi_id)
        out = []
        if ROLE_COFACTOR in rs or ROLE_COENZYME in rs:
            out.append("cofactor")
        if ROLE_VITAMIN in rs:
            out.append("vitamin")
        if ROLE_NUTRIENT in rs or ROLE_MICRONUTRIENT in rs:
            out.append("nutrient")
        if ROLE_METAL_CATION in rs or ROLE_METAL_CATION in self.chebi.ancestors(chebi_id):
            out.append("metal_cation")
        return out

    def family_of(self, chebi_id: str) -> str | None:
        cid = self.chebi.canonical(chebi_id)
        fam = self.id_to_family.get(cid)
        if fam:
            return fam
        if self.desc_members:
            anc = self.chebi.ancestors(cid)
            hits = [k for k, mem in self.desc_members.items() if mem & anc]
            if len(hits) == 1:
                return hits[0]
        return None

    def resolve(self, chebi_id: str) -> dict:
        cid = self.chebi.canonical(chebi_id)
        name = self.chebi.name.get(cid, "")
        fam = self.family_of(cid)
        if fam:
            f = self.fam_by_key[fam]
            return {
                "chebi": cid,
                "name": name,
                "family": fam,
                "label": f["label"],
                "klass": f["klass"],
                "subclass": f.get("subclass", ""),
                "ubiquitous": False,
                "ion": False,
                "group": f["group"],
            }
        if cid in self.ubiquitous:
            ion = cid in self.ion_ids
            return {
                "chebi": cid,
                "name": name,
                "family": None,
                "label": name,
                "klass": V.CLASS_UBIQUITOUS,
                "subclass": "ion" if ion else "small_metabolite_or_nucleotide",
                "ubiquitous": True,
                "ion": ion,
                "group": "ubiquitous",
            }
        if cid in self.non_nutrient_metal:
            return {
                "chebi": cid,
                "name": name,
                "family": None,
                "label": name,
                "klass": V.CLASS_OTHER,
                "subclass": V.SUB_NON_NUTRIENT_METAL,
                "ubiquitous": False,
                "ion": False,
                "group": "non_nutrient_metal",
            }
        if cid in self.generic_metal:
            return {
                "chebi": cid,
                "name": name,
                "family": None,
                "label": name,
                "klass": V.CLASS_OTHER,
                "subclass": V.SUB_GENERIC_METAL,
                "ubiquitous": False,
                "ion": False,
                "group": "generic_metal",
            }
        return {
            "chebi": cid,
            "name": name,
            "family": None,
            "label": name,
            "klass": V.CLASS_OTHER,
            "subclass": V.SUB_UNCLASSIFIED,
            "ubiquitous": False,
            "ion": False,
            "group": "unclassified",
        }
