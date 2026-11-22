"""Protocol rules of the cofactor and activator sweep as pure functions.

Every function here implements a numbered rule of PROTOCOL.md.
This file and vocab.py are pinned by sha256 in PROTOCOL.md.
Nothing in this module reads the truth set.
"""

from __future__ import annotations

import re
from collections.abc import Iterable

import vocab as V

# ---------------------------------------------------------------------------
# Rule 2.1  Evidence strength
# ---------------------------------------------------------------------------


def eco_strength(codes: Iterable[str]) -> str:
    """'experimental' if any evidence code is an experimental ECO code, else 'non_experimental'."""
    return "experimental" if set(codes) & V.ECO_EXPERIMENTAL else "non_experimental"


def eco_label(codes: Iterable[str]) -> str:
    """Finest label of a set of ECO codes: experimental > similarity > curator > imported > other."""
    s = set(codes)
    if not s:
        return "none"
    if s & V.ECO_EXPERIMENTAL:
        return "experimental"
    if s & V.ECO_SIMILARITY:
        return "similarity"
    if s & V.ECO_CURATOR:
        return "curator"
    if s & V.ECO_IMPORTED:
        return "imported"
    return "other"


# ---------------------------------------------------------------------------
# Rule 5  Evidence kinds, tiers, signs
# ---------------------------------------------------------------------------
KIND_COFACTOR = "cofactor_comment"
KIND_TRANSPORTED = "transported_substance"
KIND_ACTIVATOR = "activity_activator"
KIND_INHIBITOR = "activity_inhibitor"
KIND_REGULATOR = "activity_regulator_unsigned"
KIND_BINDING = "binding_ligand"
KIND_COSUBSTRATE = "cosubstrate_cofactor"
KIND_PRECURSOR = "precursor_of_transported"
KIND_CTD_UP = "ctd_increase"
KIND_CTD_DOWN = "ctd_decrease"

ALL_KINDS = (
    KIND_COFACTOR,
    KIND_TRANSPORTED,
    KIND_ACTIVATOR,
    KIND_INHIBITOR,
    KIND_REGULATOR,
    KIND_BINDING,
    KIND_COSUBSTRATE,
    KIND_PRECURSOR,
    KIND_CTD_UP,
    KIND_CTD_DOWN,
)

# Sign of the effect of supplying or enhancing the chemical on the activity of the protein.
# Transported-substance and precursor records take their sign from the transport orientation.
KIND_SIGN = {
    KIND_COFACTOR: +1,
    KIND_ACTIVATOR: +1,
    KIND_BINDING: +1,
    KIND_COSUBSTRATE: +1,
    KIND_CTD_UP: +1,
    KIND_INHIBITOR: -1,
    KIND_CTD_DOWN: -1,
    KIND_REGULATOR: 0,
}


def evidence_tier(kind: str, strength: str) -> int:
    """Tier 1 (best) to 6, rule 5.1."""
    if kind in (KIND_COFACTOR, KIND_TRANSPORTED):
        return 1 if strength == "experimental" else 2
    if kind in (KIND_ACTIVATOR, KIND_INHIBITOR, KIND_REGULATOR):
        return 3
    if kind in (KIND_BINDING, KIND_COSUBSTRATE):
        return 4
    if kind == KIND_PRECURSOR:
        return 5
    if kind in (KIND_CTD_UP, KIND_CTD_DOWN):
        return 6
    raise ValueError(f"unknown evidence kind {kind!r}")


def combine_signs(records: list[dict]) -> int:
    """Sign of a candidate: the sign of its best-tier records; conflicting best-tier signs give 0.

    Each record is a dict with keys 'tier' and 'sign'.
    """
    if not records:
        return 0
    best = min(r["tier"] for r in records)
    signs = {r["sign"] for r in records if r["tier"] == best}
    return signs.pop() if len(signs) == 1 else 0


# ---------------------------------------------------------------------------
# Rule 4  Direction
# ---------------------------------------------------------------------------


def row_direction_class(text: str) -> tuple[str, list[str]]:
    """Class of a row from desired_therapeutic_direction: restore, reduce or unresolved, plus qualifiers."""
    cls = V.DIRECTION_DEFAULT
    for pat, name in V.DIRECTION_RULES:
        if re.search(pat, text.strip()):
            cls = name
            break
    quals = [name for pat, name in V.DIRECTION_QUALIFIERS if re.search(pat, text, flags=re.I)]
    return cls, quals


def direction_compatible(substance_sign: int, row_class: str) -> str:
    """'yes' if supplying the chemical moves activity the way the row needs, 'no' if opposite, else 'unresolved'."""
    r = {"restore": 1, "reduce": -1}.get(row_class, 0)
    if r == 0 or substance_sign == 0:
        return "unresolved"
    return "yes" if substance_sign * r > 0 else "no"


# ---------------------------------------------------------------------------
# Rule 4.3  Transport reactions (UniProt/Rhea notation: (in) is the cytosolic side)
# ---------------------------------------------------------------------------
_TERM = re.compile(r"^(?:(?:\d+|n)\s+)?(?P<name>.+?)\((?P<side>in|out)\)$")


def parse_transport(reaction_name: str) -> dict[str, str]:
    """Orientation per substance name of a transport reaction.

    Returns {substance_name: 'toward_cytosol' | 'away_from_cytosol' | 'ambiguous'}.
    A reaction without (in) or (out) markers is not a transport reaction and returns {}.
    """
    if " = " not in reaction_name or not re.search(r"\((?:in|out)\)", reaction_name):
        return {}
    lhs, rhs = reaction_name.split(" = ", 1)

    def sides(side_text: str) -> dict[str, set[str]]:
        out: dict[str, set[str]] = {}
        for term in side_text.split(" + "):
            m = _TERM.match(term.strip())
            if m:
                out.setdefault(m.group("name").strip(), set()).add(m.group("side"))
        return out

    left, right = sides(lhs), sides(rhs)
    result: dict[str, str] = {}
    for name in set(left) | set(right):
        lm, rm = left.get(name, set()), right.get(name, set())
        if lm == {"out"} and rm == {"in"}:
            result[name] = "toward_cytosol"
        elif lm == {"in"} and rm == {"out"}:
            result[name] = "away_from_cytosol"
        else:
            result[name] = "ambiguous"
    return result


def merge_orientations(values: Iterable[str]) -> str:
    """One orientation per substance across all reactions of a gene; disagreement gives 'ambiguous'."""
    vs = set(values)
    return vs.pop() if len(vs) == 1 else "ambiguous"


def membrane_class(compartment: str) -> str:
    """'plasma' if the protein is listed at the plasma membrane, 'organelle' if only at organelle
    membranes or lumens, else 'unknown'. Input is the compartment string of the gene map."""
    c = compartment.lower()
    if re.search(r"(?:^|[|,]\s*)(?:apical |basolateral |basal |lateral )?cell membrane", c):
        return "plasma"
    if re.search(r"golgi|endoplasmic reticulum|lysosom|endosom|mitochondri|peroxisom|vesicle|nuclear", c):
        return "organelle"
    return "unknown"


def transport_sign(orientation: str, membrane: str) -> int:
    """Effect of supplying the transported substance on the row's goal.

    +1: loss of the transporter depletes the substance in the compartment the protein serves.
    -1: loss of the transporter makes the substance accumulate (supplying it is wrong).
     0: ambiguous.
    """
    if membrane == "plasma":
        return {"toward_cytosol": +1, "away_from_cytosol": -1}.get(orientation, 0)
    if membrane == "organelle":
        return +1 if orientation == "away_from_cytosol" else 0
    return 0


# ---------------------------------------------------------------------------
# Rule 2.2  Activity-regulation parser (deterministic, vocabulary-bounded)
# ---------------------------------------------------------------------------
_PUBMED = re.compile(r"\s*\((?:PubMed:[\d, PubMed:]+|By similarity|Probable|Potential)\)", re.I)
_ACT_BY = re.compile(
    r"\b(?:slightly |strongly |also |further |weakly |highly )*"
    r"(?:activated|stimulated|enhanced|potentiated)\b(?: to a lesser extent)?\s+(?:by|in the presence of)\s+(?P<chem>[^.;]+)",
    re.I,
)
_INH_BY = re.compile(
    r"\b(?:slightly |strongly |also |further |weakly |highly )*"
    r"(?:inhibited|repressed|inactivated|blocked)\b(?: to a lesser extent)?\s+by\s+(?P<chem>[^.;]+)",
    re.I,
)
_PRODUCT_INH = re.compile(r"\bproduct inhibition by\s+(?P<chem>[^.;]+)", re.I)
_IS_KIND = re.compile(
    r"(?P<chem>[^.;]+?)\s+(?:is|are|acts as|act as)\s+(?:an?\s+)?(?:allosteric\s+|feedback\s+)?"
    r"(?P<kind>activators?|inhibitors?)\b",
    re.I,
)
_ENHANCES = re.compile(r"^(?P<chem>[A-Z0-9][^.;]*?)\s+(?:enhances|activates|stimulates)\b")
_ALLOSTERIC_BY = re.compile(r"allosteric regulation by\s+(?P<chem>[^.;]+)", re.I)
_SPLIT = re.compile(
    r",\s+|\s+and\s+less efficiently by\s+|\s+less efficiently by\s+|\s+and\s+also\s+|\s+and\s+|\s+or\s+|"
    r"\s+whereas\s+|\s+including\s+|\s+such as\s+",
    re.I,
)
_LEAD = re.compile(r"^(?:both|and|including|such as|especially|particularly|the|a|an)\s+", re.I)
# A captured list stops at the next polarity trigger, at "but not", and at an apposition.
_CUT = re.compile(
    r"\s+(?:and\s+)?(?:inhibited|activated|stimulated|enhanced|repressed|inactivated|blocked)\b|\s+but not\b|"
    r",\s+(?:an?|the)\s+|\s+(?:which|that|acting|where|when|leading|by blocking|by triggering)\b",
    re.I,
)
_PAREN = re.compile(r"\s*\([^()]*\)")


def split_sentences(text: str) -> list[str]:
    text = _PUBMED.sub("", text)
    parts = re.split(r"(?<=[.;])\s+(?=[A-Z0-9])", text)
    return [p.strip().rstrip(".") for p in parts if p.strip()]


def _clean_phrase(p: str) -> str:
    p = _LEAD.sub("", p.strip())
    # keep ion charges such as Mg(2+) and Ca(+); drop other parenthetical remarks
    ions = re.findall(r"\b[A-Z][a-z]?\(\d?\+\)", p)
    if ions and len(ions) == 1 and p.strip() == ions[0]:
        return ions[0]
    p = _PAREN.sub("", p) if not re.fullmatch(r"[A-Z][a-z]?\(\d?\+\)", p) else p
    return p.strip(" ,")


def _is_chemical_phrase(p: str) -> bool:
    pl = p.lower()
    if not pl or len(pl) > 80:
        return False
    return re.search(V.NON_CHEMICAL_PATTERN, pl) is None


def parse_activity_regulation(text: str) -> list[dict]:
    """Extract (polarity, phrase, sentence) triples.

    polarity is 'activator', 'inhibitor' or 'regulator' (sign not stated).
    Only phrases that look like chemical names are returned; resolution to an entity is a separate step.
    """
    out: list[dict] = []
    for sent in split_sentences(text):
        for segment in re.split(r"\s+while\s+", sent):
            found: list[tuple[str, str]] = []
            for m in _ACT_BY.finditer(segment):
                found.append(("activator", m.group("chem")))
            for m in _INH_BY.finditer(segment):
                found.append(("inhibitor", m.group("chem")))
            for m in _PRODUCT_INH.finditer(segment):
                found.append(("inhibitor", m.group("chem")))
            for m in _IS_KIND.finditer(segment):
                pol = "activator" if m.group("kind").lower().startswith("activator") else "inhibitor"
                found.append((pol, m.group("chem")))
            m = _ENHANCES.search(segment)
            if m and len(m.group("chem")) <= 60 and not re.search(r"\b(?:inhibits|is|are)\b", m.group("chem")):
                found.append(("activator", m.group("chem")))
            m = _ALLOSTERIC_BY.search(segment)
            if m:
                found.append(("regulator", m.group("chem")))
            for pol, raw in found:
                raw = _CUT.split(raw)[0]
                for piece in _SPLIT.split(raw):
                    phrase = _clean_phrase(piece)
                    if _is_chemical_phrase(phrase):
                        out.append({"polarity": pol, "phrase": phrase, "sentence": sent})
    # de-duplicate keeping order
    seen = set()
    uniq = []
    for r in out:
        key = (r["polarity"], r["phrase"].lower())
        if key not in seen:
            seen.add(key)
            uniq.append(r)
    return uniq


def resolve_phrase(phrase: str) -> dict:
    """Map a chemical phrase to a kind and key.

    Returns dict(kind, key, chebi) with kind in:
      'ion' (key = ChEBI id), 'alias' (class from REGULATOR_ALIASES), 'unresolved'.
    """
    p = phrase.strip()
    if p in V.ION_SYMBOLS:
        return {"kind": "ion", "key": V.ION_SYMBOLS[p], "chebi": V.ION_SYMBOLS[p]}
    pl = p.lower()
    if pl in V.REGULATOR_ALIASES:
        cls, chebi = V.REGULATOR_ALIASES[pl]
        return {"kind": "alias", "key": pl, "chebi": chebi, "alias_class": cls}
    # nutrient family synonyms (exact)
    for fam in V.FAMILIES:
        if pl in fam.get("synonyms", []):
            return {"kind": "family", "key": fam["key"], "chebi": fam["rep"]}
    return {"kind": "unresolved", "key": pl, "chebi": None}


# ---------------------------------------------------------------------------
# Rule 2.6  CTD
# ---------------------------------------------------------------------------
CTD_RELEVANT = {
    "increases^expression": (+1, "expression"),
    "decreases^expression": (-1, "expression"),
    "increases^activity": (+1, "activity"),
    "decreases^activity": (-1, "activity"),
}


def ctd_record(interaction: str, actions: str, organism_id: str) -> dict | None:
    """Classify one CTD row. Only direct, human, single-action rows of the four relevant types count.

    Returns dict(sign, object) or None.
    """
    if organism_id != "9606":
        return None
    if "[" in interaction or "|" in actions:
        return None
    rel = CTD_RELEVANT.get(actions.strip())
    if rel is None:
        return None
    return {"sign": rel[0], "object": rel[1]}


class CtdFamilyIndex:
    """Maps CTD chemical records to nutrient family keys by exact name, MeSH parent or name pattern."""

    def __init__(self, families: list[dict] | None = None):
        fams = families if families is not None else V.FAMILIES
        self.by_name: dict[str, str] = {}
        self.parent_to_family: dict[str, str] = {}
        self.regex: list[tuple[re.Pattern, str]] = []
        for f in fams:
            for n in f.get("ctd_names", []):
                self.by_name[n.lower()] = f["key"]
            for pid in f.get("ctd_parent_mesh", []):
                self.parent_to_family[pid] = f["key"]
            if f.get("ctd_regex"):
                self.regex.append((re.compile(f["ctd_regex"], re.I), f["key"]))

    def family(self, chemical_name: str, parent_ids: Iterable[str]) -> str | None:
        n = chemical_name.lower()
        if n in self.by_name:
            return self.by_name[n]
        for pid in parent_ids:
            if pid in self.parent_to_family:
                return self.parent_to_family[pid]
        for rx, key in self.regex:
            if rx.search(n):
                return key
        return None


# ---------------------------------------------------------------------------
# Rule 5.2  Ranking within a row
# ---------------------------------------------------------------------------
DIRECTION_RANK = {"yes": 0, "unresolved": 1, "no": 2}


def chebi_number(chebi_id: str | None) -> int:
    if chebi_id and chebi_id.startswith("CHEBI:"):
        return int(chebi_id.split(":")[1])
    return 10**12


def rank_key(
    direction: str, tier: int, n_experimental: int, n_kinds: int, exclusive: bool, chebi_id: str | None, family_key: str
) -> tuple:
    """Deterministic ordering key (ascending is better).

    1 direction (yes, unresolved, no), 2 tier, 3 more experimental records, 4 more distinct evidence kinds,
    5 exclusive cofactor before a cofactor listed among alternatives, 6 lower ChEBI number,
    7 family key as the last, purely technical, tie-break.
    """
    return (
        DIRECTION_RANK[direction],
        tier,
        -n_experimental,
        -n_kinds,
        0 if exclusive else 1,
        chebi_number(chebi_id),
        family_key,
    )


def score_value(direction: str, tier: int, n_experimental: int) -> float:
    """Monotone summary of the first three key components (not used for ordering)."""
    return round(10 * (2 - DIRECTION_RANK[direction]) + (7 - tier) + 0.01 * min(n_experimental, 9), 2)


# ---------------------------------------------------------------------------
# Rule 2.5  Nucleotide sugars to nutrient precursors (transporter rows only)
# ---------------------------------------------------------------------------


def precursor_family(chebi_id: str, closure: set[str]) -> str | None:
    """Family key of the direct salvage precursor of a nucleotide sugar, or None."""
    for cid in {chebi_id} | closure:
        if cid in V.PRECURSORS:
            return V.PRECURSORS[cid]
    return None


# ---------------------------------------------------------------------------
# Rule 7  Benchmark matching and scope helpers
# ---------------------------------------------------------------------------


def intervention_family(text: str) -> str | None:
    """Nutrient family of a free-text intervention name, by exact synonym or whole-word synonym match."""
    t = re.sub(r"[()]", " ", text.lower())
    t = re.sub(r"\s+", " ", t).strip()
    best: tuple[int, str] | None = None
    for fam in V.FAMILIES:
        for s in fam.get("synonyms", []):
            if t == s or re.search(rf"(?<![a-z0-9]){re.escape(s)}(?![a-z0-9])", t):
                score = len(s)
                if best is None or score > best[0]:
                    best = (score, fam["key"])
    return best[1] if best else None
