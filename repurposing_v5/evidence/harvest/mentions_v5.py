"""Names of drugs and nutrients found in the retrieved records (protocol Amendment 2 of section 14).

The queries of the harvest hold only the names of the gene, its protein and its disease forms, with generic treatment words.
After the records are retrieved, the names and salt forms of the version 4 libraries (`L_drug_approved_v4` and `L_nutr_clean_v4`) are matched in them.
The match is a plain text match of whole words.
It decides nothing about what is retrieved, it grades nothing, and a name that is found is a mention and not evidence.
A library name is matched as written and without its salt form ("fexofenadine hydrochloride" is also found as "fexofenadine"),
without a leading L-, D- or DL-, and without a charge written in brackets ("iron(2+) sulfate" is also found as "iron").
A name of fewer than 4 letters is not matched, because it cannot be told from a word of the text (for example the library names of nitric oxide and of phosphate).
"""
from __future__ import annotations

import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

CODE_DIR = Path(__file__).resolve().parents[1] / "litcheck" / "code"
if str(CODE_DIR) not in sys.path:
    sys.path.insert(0, str(CODE_DIR))

import paths_v5  # noqa: E402
from common_v5 import text_norm  # noqa: E402

LIBRARY_FILES = {"drug": "L_drug_approved_v4.csv", "nutrient": "L_nutr_clean_v4.csv"}
MIN_LETTERS = 4
LEADING_STEREO = frozenset({"l", "d", "dl"})
# Words that name a salt, a counter-ion or a hydrate and that follow the name of the active part.
SALT_WORDS = frozenset({
    "hydrochloride", "dihydrochloride", "trihydrochloride", "hydrobromide", "hydroiodide", "hydrofluoride", "sulfate", "sulphate", "bisulfate", "disulfate",
    "phosphate", "diphosphate", "monophosphate", "sodium", "disodium", "trisodium", "potassium", "dipotassium", "calcium", "magnesium", "lithium", "zinc",
    "acetate", "diacetate", "citrate", "tartrate", "bitartrate", "maleate", "mesylate", "besylate", "tosylate", "fumarate", "succinate", "lactate",
    "gluconate", "nitrate", "bromide", "chloride", "dichloride", "trichloride", "iodide", "oxalate", "benzoate", "palmitate", "stearate", "pamoate",
    "napsylate", "edisylate", "esylate", "isethionate", "hydrate", "monohydrate", "dihydrate", "trihydrate", "tetrahydrate", "pentahydrate",
    "hexahydrate", "heptahydrate", "hemihydrate", "sesquihydrate", "anhydrous", "hydroxide", "carbonate", "bicarbonate", "oxide", "propionate", "valerate",
    "decanoate", "enanthate", "cypionate", "hemifumarate", "hemitartrate", "hemisulfate",
})
_CHARGE_RE = re.compile(r"\(\s*\d*\s*[+\-−–]\s*\)")


def load_library_names(folder: Path | None = None) -> list[tuple[str, str, str]]:
    """(therapeutic id, library, name) for every row of the two version 4 libraries; only those two columns are read."""
    base = folder or paths_v5.LIBRARY_V4
    entries: list[tuple[str, str, str]] = []
    for library, filename in LIBRARY_FILES.items():
        frame = pd.read_csv(base / filename, usecols=["therapeutic_id", "name"], dtype=str, keep_default_na=False)
        entries += [(r.therapeutic_id, library, r.name) for r in frame.itertuples() if r.name.strip()]
    return entries


def name_variants(name: str) -> list[tuple[str, ...]]:
    """The word sequences under which a library name is looked for: as written, without its salt words, without a leading L-, D- or DL-."""
    tokens = text_norm(_CHARGE_RE.sub("", name)).split()
    forms = [tokens]
    stripped = list(tokens)
    while len(stripped) > 1 and stripped[-1] in SALT_WORDS:
        stripped = stripped[:-1]
    if stripped != tokens:
        forms.append(stripped)
    out: list[tuple[str, ...]] = []
    for form in forms:
        if len(form) > 1 and form[0] in LEADING_STEREO:
            form = form[1:]
        letters = sum(c.isalpha() for c in "".join(form))
        if form and letters >= MIN_LETTERS and tuple(form) not in out:
            out.append(tuple(form))
    return out


class NameIndex:
    """Word-sequence index of the library names, searched by the first word."""

    def __init__(self, entries: list[tuple[str, str, str]]):
        self.items: dict[tuple[str, ...], set[tuple[str, str]]] = defaultdict(set)
        for therapeutic_id, library, name in entries:
            for variant in name_variants(name):
                self.items[variant].add((therapeutic_id, library))
        self.by_first: dict[str, list[tuple[str, ...]]] = defaultdict(list)
        for variant in self.items:
            self.by_first[variant[0]].append(variant)
        for variants in self.by_first.values():
            variants.sort(key=lambda v: (-len(v), v))

    def find(self, text: str) -> dict[tuple[str, ...], int]:
        """Every library name found in the text as whole words, with the number of times (a name inside a longer name that is also found is still counted)."""
        tokens = text_norm(text).split()
        found: dict[tuple[str, ...], int] = defaultdict(int)
        for i, token in enumerate(tokens):
            for variant in self.by_first.get(token, ()):
                if tuple(tokens[i:i + len(variant)]) == variant:
                    found[variant] += 1
        return dict(found)

    def libraries_of(self, variant: tuple[str, ...]) -> str:
        libs = sorted({lib for _, lib in self.items[variant]})
        return "+".join(libs)

    def ids_of(self, variant: tuple[str, ...]) -> str:
        return ";".join(sorted({tid for tid, _ in self.items[variant]}))


def record_fields(record: dict) -> tuple[str, str]:
    """(title text, other text) of a stored record: for a trial the title, the official title, the summary and the intervention names."""
    if record.get("source") == "clinicaltrials":
        interventions = " . ".join(i["name"] for i in record.get("interventions") or [])
        return record.get("title", ""), f"{record.get('official_title', '')} . {record.get('abstract', '')} . {interventions}"
    return record.get("title", ""), record.get("abstract", "")


def mentions_of(index: NameIndex, record: dict) -> list[dict]:
    """The library names found in one record, one row per name (word sequence), with where it was found."""
    title, rest = record_fields(record)
    in_title = index.find(title)
    in_rest = index.find(rest)
    in_interventions: dict[tuple[str, ...], int] = {}
    if record.get("source") == "clinicaltrials":
        in_interventions = index.find(" . ".join(i["name"] for i in record.get("interventions") or []))
    rows = []
    for variant in sorted(set(in_title) | set(in_rest), key=lambda v: (" ".join(v))):
        rows.append({
            "source": record["source"], "record_id": record["id"], "matched_form": " ".join(variant), "libraries": index.libraries_of(variant),
            "therapeutic_ids": index.ids_of(variant), "n_mentions": in_title.get(variant, 0) + in_rest.get(variant, 0),
            "in_title": variant in in_title, "in_interventions": variant in in_interventions,
        })
    return rows
