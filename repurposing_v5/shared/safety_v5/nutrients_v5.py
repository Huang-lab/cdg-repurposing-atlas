#!/usr/bin/env python3
"""The nutrient side of the safety layer (rules: `SAFETY_RULES_V5.md`, section 9).

1. `limits_frame` reads `repurposing_v3/methods/cofactors_v2/results/stage1/safety_flags.csv` for every age band.
   That file keeps one adult value per family and the full row of the European intake table as a quote, without the header of the table.
   The quote is read again here: the numbers after the unit are the limits of the age bands, in the layout of the table (ten values: two infant bands, ages 1 to 3, 4 to 6, 7 to 10,
   11 to 14 and 15 to 17, adults, pregnancy and lactation; eight values: the same without the infant bands; six values: ages 1 to 3 to adults, with a "no data" mark for pregnancy and lactation).
   The layout is inferred from the number of values; the adult value that it gives must equal the `adult_value` column, or the build stops.
   The row of vitamin B3 holds two compounds (nicotinamide and nicotinic acid), and the version 3 file marks the family as having no limit because the text of the next row
   ("No adequate data", pantothenic acid) ends the quote; the limits of the two compounds are kept and the difference is recorded in the note.
2. `classify_items` ties every row of the nutrient library to an intake family, to the curated hazard notes of `rules_v5.HAZARD`, to the metals (those of the version 3 element vocabulary,
   and the other metals and metalloids of `EXTRA_METALS`), and to the
   sets that make an item a toxic or waste species, an element without a nutrient role, a by-product, a species that is no supplement, or an item that is not absorbed.
3. `hazards_frame` copies the curated notes word for word, as the sentences of their flags.

The curated dictionaries are read from `repurposing_v5/methods/curation_v5/rules_v5.py` (a test compares every sentence with it).
No sentence is written here.
"""
from __future__ import annotations

import ast
import re
from collections.abc import Callable
from pathlib import Path

import pandas as pd

BAND_LAYOUTS: dict[int, tuple[str, ...]] = {
    10: ("infant_first", "infant_second", "age_1_3", "age_4_6", "age_7_10", "age_11_14", "age_15_17", "adult", "pregnancy", "lactation"),
    8: ("age_1_3", "age_4_6", "age_7_10", "age_11_14", "age_15_17", "adult", "pregnancy", "lactation"),
    6: ("age_1_3", "age_4_6", "age_7_10", "age_11_14", "age_15_17", "adult"),
}
BAND_ORDER = ("infant_first", "infant_second", "age_1_3", "age_4_6", "age_7_10", "age_11_14", "age_15_17", "adult", "pregnancy", "lactation")
LIMIT_COLUMNS = ["family", "compound", "band", "value", "unit", "flag", "layout", "note"]
COMPOUND_SEGMENTS: dict[str, tuple[tuple[str, str], ...]] = {"vitamin_B3": (("nicotinamide", "Nicotinamide"), ("nicotinic_acid", "Nicotinic acid"))}
_UNIT_RX = re.compile(r"(?P<unit>(?:mg|µg|μg|ug)(?:\s*(?:RE|VDE\(?[a-z]?\)?))?)\s*/\s*d", re.IGNORECASE)
_NUMBER_RX = re.compile(r"(?<![\w.(/])(\d+(?:\.\d+)?)(?:\([a-z]\))?(?![\w.)])")
_DEFINED_FLAGS = ("dose_limited_ul", "dose_limited_safe_level")


def _segments(family: str, quote: str) -> list[tuple[str, str]]:
    """(compound, text) pieces of a quote: the whole quote for most families, one piece per compound for vitamin B3."""
    pairs = COMPOUND_SEGMENTS.get(family)
    if not pairs:
        return [(family, quote)]
    starts = [(compound, quote.find(label)) for compound, label in pairs]
    if any(position < 0 for _, position in starts):
        raise ValueError(f"{family}: the compounds {[c for c, _ in pairs]} were not found in the quote")
    ends = [position for _, position in starts[1:]] + [len(quote)]
    return [(compound, quote[position:end]) for (compound, position), end in zip(starts, ends, strict=True)]


def parse_limit_quote(family: str, flag: str, adult_value: str, quote: str) -> list[dict]:
    """The limit rows of one line of `safety_flags.csv`: one row per compound and age band, or one row for a family with no limit or no source."""
    if flag not in _DEFINED_FLAGS and not (family in COMPOUND_SEGMENTS and _NUMBER_RX.search(quote)):
        return [{"family": family, "compound": family, "band": "", "value": "", "unit": "", "flag": flag, "layout": "", "note": "no limit value in the source row"}]
    rows = []
    for compound, text in _segments(family, quote):
        unit_match = _UNIT_RX.search(text)
        if not unit_match:
            raise ValueError(f"{family}: no unit in {text[:80]!r}")
        numbers = _NUMBER_RX.findall(text[unit_match.end():])
        layout = BAND_LAYOUTS.get(len(numbers))
        if layout is None:
            raise ValueError(f"{family}/{compound}: {len(numbers)} values do not fit a layout of the table: {numbers}")
        by_band = dict(zip(layout, numbers, strict=True))
        if adult_value not in ("", None) and float(by_band["adult"]) != float(adult_value):
            raise ValueError(f"{family}: the adult value {by_band['adult']} of the layout differs from the {adult_value} of the file")
        unit = re.sub(r"\s+", " ", unit_match.group("unit")).replace("μg", "µg")
        note = f"layout of {len(numbers)} values, inferred from the number of values"
        row_flag = flag if flag in _DEFINED_FLAGS else "dose_limited_ul"
        if row_flag != flag:
            note += f"; the version 3 file marks the family as {flag} although its quote carries this limit"
        for band in layout:
            rows.append({"family": family, "compound": compound, "band": band, "value": by_band[band], "unit": unit, "flag": row_flag, "layout": str(len(numbers)), "note": note})
    return rows


def limits_frame(flags_csv: str | Path) -> pd.DataFrame:
    """The table `nutrient_limits_v5.csv`: every age band of every family with a limit, and one row for each family without."""
    frame = pd.read_csv(flags_csv, dtype=str, keep_default_na=False)
    rows = []
    for row in frame.itertuples(index=False):
        rows.extend(parse_limit_quote(row.family, row.flag, row.adult_value, row.quote))
    out = pd.DataFrame(rows, columns=LIMIT_COLUMNS)
    out["_band"] = out["band"].map(lambda b: BAND_ORDER.index(b) if b in BAND_ORDER else -1)
    return out.sort_values(["family", "compound", "_band"], kind="stable").drop(columns="_band").reset_index(drop=True)


# ---------------------------------------------------------------------------------------------
# families and elements of the version 3 vocabularies (read as text, never run)
# ---------------------------------------------------------------------------------------------
def load_families(vocab_path: str | Path) -> dict[str, dict]:
    """key -> {members (ChEBI identifiers), synonyms} of `FAMILIES` in the version 3 vocabulary `vocab.py`, read from its source."""
    tree = ast.parse(Path(vocab_path).read_text(encoding="utf-8"))
    out: dict[str, dict] = {}
    for node in tree.body:
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name) and node.target.id == "FAMILIES":
            for call in node.value.elts:
                fields = {}
                for keyword in call.keywords:
                    try:
                        fields[keyword.arg] = ast.literal_eval(keyword.value)
                    except ValueError:
                        fields[keyword.arg] = None
                out[fields["key"]] = {"members": set(fields.get("members") or []), "synonyms": {s.lower() for s in fields.get("synonyms") or []}}
    return out


def load_elements(vocab_v2_path: str | Path) -> tuple[dict[str, list[str]], frozenset[str]]:
    """`ELEMENT_IONS` and `ATOM_ONLY` of `vocab_v2.py`, read from its source (as `methods/cofactors_v5/map_cofactors_v5.py` does; a test compares the two)."""
    found: dict[str, object] = {}
    for node in ast.parse(Path(vocab_v2_path).read_text(encoding="utf-8")).body:
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name) and node.target.id == "ELEMENT_IONS":
            found["ELEMENT_IONS"] = ast.literal_eval(node.value)
        elif isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name) and node.targets[0].id == "ATOM_ONLY":
            found["ATOM_ONLY"] = ast.literal_eval(node.value)
    return dict(found["ELEMENT_IONS"]), frozenset(found["ATOM_ONLY"])


def make_metal_element(element_ions: dict[str, list[str]], atom_only: frozenset[str]) -> Callable[[str, str], str | None]:
    """The function `metal_element(name, chebi_id)` of the cofactor mapper of version 5: by name (`<element> atom`, `<element>(`, `<element> `), then by ion identifier."""
    def element_of(name: str) -> str | None:
        n = re.sub(r"<[^>]+>", "", name).strip().lower()
        for el in element_ions:
            if n == el + " atom":
                return el
            if el in atom_only:
                continue
            if n.startswith(el + "(") or n.startswith(el + " "):
                return el
        return None

    def metal_element(name: str, chebi_id: str) -> str | None:
        by_name = element_of(name)
        if by_name:
            return by_name
        for element, ion_ids in element_ions.items():
            if chebi_id and chebi_id in ion_ids:
                return element
        return None

    return metal_element


# ---------------------------------------------------------------------------------------------
# the library rows
# ---------------------------------------------------------------------------------------------
# Metals and metalloids that the version 3 element vocabulary does not hold but that the nutrient library lists (as an atom or an ion): they are metals for this layer too.
EXTRA_METALS = frozenset((
    "lithium beryllium aluminium aluminum scandium titanium vanadium gallium germanium arsenic rubidium strontium yttrium zirconium niobium ruthenium rhodium palladium silver cadmium indium tin "
    "antimony tellurium caesium cesium barium lanthanum cerium praseodymium neodymium samarium europium gadolinium terbium dysprosium holmium erbium thulium ytterbium lutetium hafnium tantalum "
    "tungsten rhenium osmium iridium platinum gold mercury thallium lead bismuth thorium uranium").split())


def extra_metal(name: str) -> str | None:
    """The element of a name that is `<metal> atom`, `<metal>(n+)` or starts with `<metal> ` and is not covered by the version 3 vocabulary, or None."""
    n = re.sub(r"<[^>]+>", "", name).strip().lower()
    for element in sorted(EXTRA_METALS):
        if n == element + " atom" or n.startswith((element + "(", element + " ")):
            return element
    return None


def _norm(name: str) -> str:
    """Lower case, no markup, hyphens as blanks, no punctuation (the normalisation of `drug_safety_v4.norm_drug_name`)."""
    text = re.sub(r"<[^>]+>", "", name or "").lower().replace("-", " ")
    return re.sub(r"\s+", " ", re.sub(r"[^a-z0-9\s]", " ", text)).strip()


# How each key of `rules_v5.HAZARD` is tied to library rows: by element, by intake family (optionally by a name pattern), or by name.
# Every key is tied, and a test requires that every key reaches at least one library row.
_B9_FORMYL = re.compile(r"formyl thf|formyl tetrahydrofolate|folinic|leucovorin")
HAZARD_TIES: dict[str, tuple] = {
    "zinc": ("element", "zinc"), "manganese": ("element", "manganese"), "cobalt": ("element", "cobalt"), "copper": ("element", "copper"),
    "selenium": ("element", "selenium"), "nickel": ("element", "nickel"), "calcium": ("element", "calcium"), "iron": ("element", "iron"),
    "iodine": ("name", re.compile(r"\b(?:iodine|iodide|iodate)\b")),
    "vitamin D3 (cholecalciferol)": ("family", "vitamin_D", None),
    "vitamin E (alpha-tocopherol)": ("family", "vitamin_E", None),
    "pyridoxine (vitamin B6)": ("family", "vitamin_B6", None),
    "folate": ("family_not", "vitamin_B9", _B9_FORMYL),
    "5-formyl-THF": ("name", _B9_FORMYL),
    "nicotinate": ("name", re.compile(r"\b(?:nicotinate|nicotinic acid|niacin)\b")),
    "L-dopa": ("name", re.compile(r"^(?:l dopa|levodopa)\b")),
    "galactitol": ("name", re.compile(r"\b(?:galactitol|dulcitol)\b")),
    "oxalate": ("name", re.compile(r"\b(?:oxalate|oxalic acid)\b")),
    "sulfite": ("name", re.compile(r"\b(?:sulfite|sulphite)\b")),
}


def _tied(key: str, name_norm: str, element: str | None, family: str) -> bool:
    tie = HAZARD_TIES[key]
    kind = tie[0]
    if kind == "element":
        return element == tie[1]
    if kind == "name":
        return bool(tie[1].search(name_norm))
    if kind == "family":
        return family == tie[1]
    if kind == "family_not":
        return family == tie[1] and not tie[2].search(name_norm)
    raise ValueError(kind)


def _family_of(name: str, chebi: str, element: str | None, families: dict[str, dict]) -> tuple[str, str]:
    """(family key, basis) of a library row: by element, by ChEBI member, then by exact name; ("", "") when the row has none of the families of the version 3 vocabulary."""
    if element and element in families:
        return element, "element"
    for key, info in families.items():
        if chebi and chebi in info["members"]:
            return key, "chebi"
    norm = _norm(name)
    stripped = re.sub(r"\b(?:hydrochloride|sodium|potassium|calcium|sulfate|phosphate|acetate|disodium|dihydrochloride|monohydrate|dihydrate|anhydrous)\b", " ", norm)
    stripped = " ".join(stripped.split())
    for key, info in families.items():
        if norm in info["synonyms"] or (stripped and stripped in info["synonyms"]):
            return key, "name"
    return "", ""


def classify_items(library: pd.DataFrame, drug_ids: set[str], families: dict[str, dict], limits: pd.DataFrame, rules, metal_element: Callable[[str, str], str | None],
                   v4_non_nutrient_rx: re.Pattern) -> pd.DataFrame:
    """One row per row of the nutrient library (columns therapeutic_id, name, chebi_id, black_box_warning): the ties and sets of this layer, as text."""
    efsa_state: dict[str, str] = {}
    for family, sub in limits.groupby("family"):
        flags = set(sub["flag"])
        efsa_state[family] = "limit" if flags & set(_DEFINED_FLAGS) else ("no_limit" if "no_ul_defined" in flags else "none")
    unknown = set(HAZARD_TIES) ^ set(rules.HAZARD)
    if unknown:
        raise ValueError(f"the hazard keys of rules_v5.py and the ties of this module differ: {sorted(unknown)}")
    not_absorbed = {_norm(k): k for k in rules.NOT_ABSORBED}
    rows = []
    for tid, raw_name, chebi, boxed in zip(library["therapeutic_id"], library["name"], library["chebi_id"], library["black_box_warning"], strict=True):
        name = re.sub(r"<[^>]+>", "", raw_name).strip()
        norm = _norm(name)
        element = metal_element(name, chebi) or extra_metal(name)
        family, basis = _family_of(name, chebi, element, families)
        state = efsa_state.get(family, "none")
        keys = [k for k in sorted(HAZARD_TIES) if _tied(k, norm, element, family)]
        toxic = any(k in rules.TOXIC_OR_WASTE for k in keys)
        rows.append({
            "therapeutic_id": tid, "name": name, "element": element or "", "is_metal": "yes" if element else "no", "family": family, "family_basis": basis,
            "intake_state": state, "hazard_keys": ";".join(keys), "not_absorbed_key": not_absorbed.get(norm, ""),
            "toxic_or_waste": "yes" if toxic else "no", "not_a_nutrient": "yes" if element in rules.NOT_A_NUTRIENT else "no",
            "by_product": "yes" if rules.is_by_product(chebi) else "no",
            "not_a_supplement": "yes" if (rules.NOT_A_SUPPLEMENT.search(name) or v4_non_nutrient_rx.match(name)) else "no",
            "chembl_boxed": "yes" if boxed == "True" else "no", "in_drug_library": "yes" if tid in drug_ids else "no",
        })
    return pd.DataFrame(rows).sort_values("therapeutic_id", kind="stable").reset_index(drop=True)


def hazards_frame(rules) -> pd.DataFrame:
    """The curated notes word for word: `NUTRIENT_HAZARD:<key>` for each key of `HAZARD` and `NOT_ABSORBED:<key>` for each key of `NOT_ABSORBED`."""
    rows = [{"flag_id": f"NUTRIENT_HAZARD:{k}", "key": k, "kind": "reason", "sentence": v} for k, v in rules.HAZARD.items()]
    rows += [{"flag_id": f"NOT_ABSORBED:{k}", "key": k, "kind": "reason", "sentence": v} for k, v in rules.NOT_ABSORBED.items()]
    return pd.DataFrame(rows, columns=["flag_id", "key", "kind", "sentence"]).sort_values("flag_id", kind="stable").reset_index(drop=True)
