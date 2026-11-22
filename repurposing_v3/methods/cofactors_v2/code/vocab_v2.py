"""Vocabulary added in v2 on top of the first-program vocabulary (vocab.py, unchanged).

Everything here was written from a survey of the universe-wide UniProt data (aggregate counts
of ligand names, cofactor comments, pathway comments and keywords; `logs/vocab_survey.txt`),
not from any truth row.
Rules motivated by a truth row are listed in MOTIVATED_BY_TRUTH.csv (none in Stage 1).
"""

from __future__ import annotations

import copy
import re

import vocab as V

# ---------------------------------------------------------------------------
# V2-1  New families (cofactor-like endogenous carriers that the first program had no family for).
# ---------------------------------------------------------------------------
NEW_FAMILIES: list[dict] = [
    dict(
        key="tetrahydrobiopterin",
        label="tetrahydrobiopterin (BH4; sapropterin)",
        group="other_cofactor",
        klass=V.CLASS_OTHER,
        subclass=V.SUB_OTHER_COFACTOR,
        rep="CHEBI:15372",
        members=["CHEBI:15372", "CHEBI:59560"],
        ctd_names=["sapropterin"],
        synonyms=["tetrahydrobiopterin", "sapropterin", "bh4"],
        supplement="not assessed",
        approved_form="not assessed",
        safety="not assessed",
    ),
    dict(
        key="carnitine",
        label="L-carnitine",
        group="other_cofactor",
        klass=V.CLASS_OTHER,
        subclass=V.SUB_OTHER_COFACTOR,
        rep="CHEBI:16347",
        members=["CHEBI:16347"],
        ctd_names=["Carnitine"],
        synonyms=["carnitine", "l-carnitine", "levocarnitine"],
        supplement="not assessed",
        approved_form="not assessed",
        safety="not assessed",
    ),
    dict(
        key="glutathione",
        label="glutathione (and its precursor N-acetylcysteine)",
        group="other_cofactor",
        klass=V.CLASS_OTHER,
        subclass=V.SUB_OTHER_COFACTOR,
        rep="CHEBI:16856",
        members=["CHEBI:16856"],
        ctd_names=["Glutathione"],
        synonyms=["glutathione"],
        supplement="not assessed",
        approved_form="not assessed",
        safety="not assessed",
    ),
]

# ---------------------------------------------------------------------------
# V2-2  Cofactor forms that the first-program families missed.
# Explicit ids (from the survey) plus name patterns applied only to ChEBI ids that occur in the
# UniProt data of the universe (so the expansion is finite and logged).
# A cofactor form maps to one family (the resolver forbids two).
# ---------------------------------------------------------------------------
EXTRA_MEMBERS: dict[str, list[str]] = {
    "iron": ["CHEBI:24875", "CHEBI:49883", "CHEBI:190135", "CHEBI:21137"],  # Fe cation, [4Fe-4S], [2Fe-2S], [3Fe-4S]
    "copper": ["CHEBI:23378"],  # Cu cation
    "heme_iron": ["CHEBI:60344", "CHEBI:61717", "CHEBI:24480"],  # heme b, heme c, heme a
    "vitamin_B12": ["CHEBI:18408", "CHEBI:28115"],  # adenosyl- and methylcobalamin
    "molybdopterin": ["CHEBI:71302"],  # Mo-molybdopterin
}
NAME_PATTERNS: list[tuple[str, str]] = [
    (r"^(?:di|tri|tetra)-mu\d?-sulfido-(?:mu\d-sulfido-)?(?:di|tri|tetra)iron$", "iron"),  # ChEBI names of Fe-S clusters
    (r"tetrahydrofol|^folate|methylenetetrahydrofolate|formyltetrahydrofolate|dihydrofolate", "vitamin_B9"),
    (r"cob\((?:i|ii|iii)\)alamin|cobalamin", "vitamin_B12"),
    (r"^heme [a-z]$|^heme$|^protoheme", "heme_iron"),
    (r"molybdopterin", "molybdopterin"),
    (r"tetrahydrobiopterin", "tetrahydrobiopterin"),
]
# Second family a cofactor form also links to (precursor or element), used by the pathway layer.
SECONDARY_LINKS: dict[str, list[str]] = {
    "heme_iron": ["iron"],
    "molybdopterin": ["molybdenum"],
    "vitamin_B12": ["cobalt"],
}


def families_v2(chebi, seen_ids: set[str]) -> tuple[list[dict], list[dict]]:
    """First-program families plus the v2 additions; returns (families, expansion log rows)."""
    fams = copy.deepcopy(V.FAMILIES) + copy.deepcopy(NEW_FAMILIES)
    by_key = {f["key"]: f for f in fams}
    claimed: dict[str, str] = {}
    for f in fams:
        for m in f["members"]:
            for x in chebi.closure(m):
                claimed[x] = f["key"]
    log = []

    def add(key: str, cid: str, why: str) -> None:
        cid = chebi.canonical(cid)
        if cid in claimed:
            return
        cl = chebi.closure(cid)
        if any(x in claimed for x in cl):
            return
        by_key[key]["members"].append(cid)
        for x in cl:
            claimed[x] = key
        log.append({"family": key, "chebi": cid, "name": chebi.name.get(cid, ""), "rule": why})

    for key, ids in EXTRA_MEMBERS.items():
        for cid in ids:
            add(key, cid, "explicit")
    pats = [(re.compile(p, re.I), k) for p, k in NAME_PATTERNS]
    for cid in sorted(seen_ids):
        nm = chebi.name.get(chebi.canonical(cid), "")
        for rx, key in pats:
            if rx.search(nm):
                add(key, cid, f"name pattern {rx.pattern}")
                break
    return fams, log


# ---------------------------------------------------------------------------
# V2-3  Cofactor-pathway layer: UniProt PATHWAY comments and keywords that name the
# biosynthesis, salvage, activation, transport or recycling of a cofactor.
# Pattern -> family keys (the cofactor's family, which includes the precursor vitamin).
# ---------------------------------------------------------------------------
PATHWAY_PATTERNS: list[tuple[str, list[str]]] = [
    (r"NAD\(\+\) biosynthesis|NAD\(P\)|nicotinate|nicotinamide", ["vitamin_B3"]),
    (r"FAD biosynthesis|FMN biosynthesis|riboflavin", ["vitamin_B2"]),
    (r"thiamine", ["vitamin_B1"]),
    (r"coenzyme A biosynthesis|pantothen", ["vitamin_B5"]),
    (r"pyridoxal 5'-phosphate|pyridoxine", ["vitamin_B6"]),
    (r"biotin", ["vitamin_B7"]),
    (r"tetrahydrofol|folate", ["vitamin_B9"]),
    (r"cobalamin", ["vitamin_B12"]),
    (r"ubiquinone biosynthesis", ["coenzyme_Q10"]),
    (r"lipoylation|lipoate|lipoyl", ["lipoic_acid"]),
    (r"protoheme biosynthesis|heme biosynthesis", ["heme_iron"]),
    (r"molybdopterin biosynthesis|molybdenum cofactor", ["molybdopterin", "molybdenum"]),
    (r"tetrahydrobiopterin biosynthesis|7,8-dihydroneopterin triphosphate biosynthesis", ["tetrahydrobiopterin"]),
    (r"iron-sulfur cluster biosynthesis", ["iron"]),
    (r"carnitine biosynthesis", ["carnitine"]),
    (r"glutathione biosynthesis", ["glutathione"]),
    (r"retinol metabolism", ["vitamin_A"]),
    (r"vitamin D biosynthesis", ["vitamin_D"]),
]
# Only these pathway-comment prefixes are read, so that a pathway that merely uses a cofactor is not counted.
PATHWAY_PREFIXES = ("Cofactor biosynthesis", "Cofactor metabolism", "One-carbon metabolism", "Hormone biosynthesis",
                    "Amine and polyamine biosynthesis", "Sulfur metabolism", "Protein modification", "Porphyrin-containing compound metabolism")
# Cofactor degradation is excluded on purpose (supplying the cofactor does not rescue its own catabolism).
PATHWAY_EXCLUDE = (r"degradation",)

KEYWORD_PATHWAY: dict[str, list[str]] = {
    "Coenzyme A biosynthesis": ["vitamin_B5"],
    "Molybdenum cofactor biosynthesis": ["molybdopterin", "molybdenum"],
    "Heme biosynthesis": ["heme_iron"],
    "Copper transport": ["copper"],
    "Zinc transport": ["zinc"],
    "Iron transport": ["iron"],
    "Cobalt transport": ["cobalt"],
    "Iron storage": ["iron"],
}
# Keywords that say the protein uses a cofactor (cofactor dependence, weaker than a COFACTOR comment).
KEYWORD_COFACTOR: dict[str, list[str]] = {
    "Manganese": ["manganese"],
    "Zinc": ["zinc"],
    "Iron": ["iron"],
    "Copper": ["copper"],
    "Cobalt": ["cobalt"],
    "Nickel": ["nickel"],
    "Molybdenum": ["molybdenum"],
    "Selenium": ["selenium"],
    "Selenocysteine": ["selenium"],
    "Heme": ["heme_iron"],
    "Iron-sulfur": ["iron"],
    "4Fe-4S": ["iron"],
    "2Fe-2S": ["iron"],
    "FAD": ["vitamin_B2"],
    "FMN": ["vitamin_B2"],
    "Flavoprotein": ["vitamin_B2"],
    "Pyridoxal phosphate": ["vitamin_B6"],
    "Thiamine pyrophosphate": ["vitamin_B1"],
    "Biotin": ["vitamin_B7"],
    "Cobalamin": ["vitamin_B12"],
    "Lipoyl": ["lipoic_acid"],
    "Folate-binding": ["vitamin_B9"],
    "Vitamin C": ["vitamin_C"],
}

# ---------------------------------------------------------------------------
# V2-4  Chemicals never proposed as product-side or substrate-side candidates
# (ubiquitous currency metabolites and generic classes).
# The first-program ubiquitous list is used, plus these.
# ---------------------------------------------------------------------------
PRODUCT_EXCLUDED_IDS = {
    "CHEBI:57540",  # NAD(+)
    "CHEBI:57945",  # NADH
    "CHEBI:58349",  # NADP(+)
    "CHEBI:57783",  # NADPH
    "CHEBI:57287",  # CoA
    "CHEBI:57288",  # acetyl-CoA
    "CHEBI:16810",  # 2-oxoglutarate
    "CHEBI:29985",  # L-glutamate (amino-group currency in transaminases)
    "CHEBI:59789",  # S-adenosyl-L-methionine
    "CHEBI:57856",  # S-adenosyl-L-homocysteine
    "CHEBI:58339",  # PAPS
    "CHEBI:58343",  # PAP
    "CHEBI:16240",  # hydrogen peroxide
    "CHEBI:28938",  # ammonium
    "CHEBI:29033",  # Fe(2+)
    "CHEBI:29034",  # Fe(3+)
    "CHEBI:57692",  # FAD
    "CHEBI:58307",  # FADH2
    "CHEBI:15379",  # O2
}
# Class terms that are not a single chemical ('a protein', 'an acyl-CoA', ...): name pattern.
GENERIC_NAME = re.compile(r"^(?:an?|the)\s|\bresidue\b|-protein\]|\[protein\]|\bDNA\b|\bRNA\b|\(n\)|\(n\+1\)|polymer", re.I)

# Abbreviations used inside UniProt and Rhea participant names (for the carrier-release test).
NAME_ABBREVIATIONS = {"coenzyme a": "coa"}

# Nucleoside triphosphates (Rhea anion forms and neutral forms) for the activation rule.
NTP_IDS = {"CHEBI:30616", "CHEBI:15422", "CHEBI:37565", "CHEBI:15996", "CHEBI:37563", "CHEBI:17677", "CHEBI:46398", "CHEBI:15713"}

# Function-text rule: a sentence of the UniProt FUNCTION comment that names an action on a cofactor.
FUNCTION_ACTION = re.compile(
    r"\b(?:uptake|transport\w*|deliver\w*|absorption|internali[sz]\w*|endocytosis|receptor for|processing|trafficking|"
    r"chaperone|insertion|recycl\w*|salvage|activation of|binds? and (?:transports?|delivers?))\b",
    re.I,
)
FUNCTION_COFACTOR: list[tuple[str, list[str]]] = [
    (r"cobalamin|vitamin B12|\bB12\b", ["vitamin_B12"]),
    (r"\bfolate|folic acid|tetrahydrofolate", ["vitamin_B9"]),
    (r"riboflavin|\bFAD\b|\bFMN\b", ["vitamin_B2"]),
    (r"thiamine|thiamin\b", ["vitamin_B1"]),
    (r"\bbiotin", ["vitamin_B7"]),
    (r"pantothen", ["vitamin_B5"]),
    (r"pyridox", ["vitamin_B6"]),
    (r"ascorbate|vitamin C\b", ["vitamin_C"]),
    (r"\bcopper\b", ["copper"]),
    (r"\bzinc\b", ["zinc"]),
    (r"\bmanganese\b", ["manganese"]),
    (r"\biron\b|\bheme\b", ["iron"]),
    (r"molybd", ["molybdenum"]),
    (r"carnitine", ["carnitine"]),
    (r"tetrahydrobiopterin", ["tetrahydrobiopterin"]),
]

# Cofactors that are attached covalently to proteins, with the pattern that the product name must show.
ATTACHABLE = {
    "vitamin_B7": r"biotin",
    "lipoic_acid": r"lipoyl|octanoyl",
    "heme_iron": r"heme|cytochrome c",
    "vitamin_B5": r"pantetheine",
}

# ---------------------------------------------------------------------------
# V2-5  Library items that are an element (atom) or a salt of a metal map to the ion forms that UniProt
# uses. Rule: the item name starts with the element name followed by " atom", "(" (oxidation state) or a
# space (salt), except sodium and potassium, which map only as atoms (elsewhere they are counter-ions).
# Found through the CDG-33 smoke test (SLC39A8 manganese); logged in MOTIVATED_BY_TRUTH.csv.
# ---------------------------------------------------------------------------
ELEMENT_IONS: dict[str, list[str]] = {
    "iron": ["CHEBI:29033", "CHEBI:29034", "CHEBI:24875"],
    "manganese": ["CHEBI:29035"],
    "zinc": ["CHEBI:29105"],
    "copper": ["CHEBI:29036", "CHEBI:49552", "CHEBI:23378"],
    "cobalt": ["CHEBI:48828"],
    "nickel": ["CHEBI:49786"],
    "molybdenum": ["CHEBI:36264"],
    "selenium": ["CHEBI:18212"],
    "magnesium": ["CHEBI:18420"],
    "calcium": ["CHEBI:29108"],
    "lithium": ["CHEBI:49713"],
    "chromium": [],
    "sodium": ["CHEBI:29101"],
    "potassium": ["CHEBI:29103"],
}
ATOM_ONLY = {"sodium", "potassium"}


def element_of(name: str) -> str | None:
    n = re.sub(r"<[^>]+>", "", name).strip().lower()
    for el in ELEMENT_IONS:
        if n == el + " atom":
            return el
        if el in ATOM_ONLY:
            continue
        if n.startswith(el + "(") or n.startswith(el + " "):
            return el
    return None
