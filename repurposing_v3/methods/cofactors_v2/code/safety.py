"""Safety flags (layer d): adult Tolerable Upper Intake Levels from the EFSA overview, quoted verbatim.

Source: EFSA, "Overview on Tolerable Upper Intake Levels as derived by the Scientific Committee on Food
(SCF) and the EFSA NDA Panel", version 11 (August 2025),
https://www.efsa.europa.eu/sites/default/files/assets/UL_Summary_tables.pdf (data/efsa_ul/ul.pdf).
The flag is informational and never used for ranking.
A family with a defined UL is flagged `dose_limited`; a family for which EFSA reports no adequate data
or no adverse effects is flagged `no_ul_defined`; a family absent from the overview is `not_in_source`.
"""

from __future__ import annotations

import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from common import BUILD, DATA, RESULTS, write_csv  # noqa: E402

# family key -> (row label in the EFSA tables, table)
EFSA_ROWS = {
    "copper": ("Copper(d)", "minerals"),
    "molybdenum": ("Molybdenum", "minerals"),
    "selenium": ("Selenium", "minerals"),
    "zinc": ("Zinc", "minerals"),
    "nickel": ("Nickel", "minerals"),
    "iron": ("Iron mg/d", "safe levels"),
    "manganese": ("Manganese mg/d", "safe levels"),
    "vitamin_B7": ("Biotin", "vitamins"),
    "vitamin_B9": ("Folate(d)", "vitamins"),
    "vitamin_B3": ("Nicotinamide mg/d", "vitamins"),
    "vitamin_B5": ("Pantothenic acid", "vitamins"),
    "vitamin_A": ("Vitamin A(e)", "vitamins"),
    "vitamin_B1": ("Vitamin B1", "vitamins"),
    "vitamin_B12": ("Vitamin B12", "vitamins"),
    "vitamin_B2": ("Vitamin B2", "vitamins"),
    "vitamin_B6": ("Vitamin B6", "vitamins"),
    "vitamin_C": ("Vitamin C", "vitamins"),
    "vitamin_E": ("Vitamin E(f)", "vitamins"),
    "vitamin_K": ("Vitamin K", "vitamins"),
    "vitamin_D": ("Vitamin D", "vitamins"),
}
NOT_IN_SOURCE = ["cobalt", "heme_iron", "coenzyme_Q10", "lipoic_acid", "sam", "molybdopterin", "tetrahydrobiopterin",
                 "carnitine", "glutathione", "sulfate"]
SOURCE = "EFSA UL overview v11 (Aug 2025), UL_Summary_tables.pdf"


def extract_text() -> str:
    from pypdf import PdfReader

    path = BUILD / "efsa_ul.txt"
    if not path.exists():
        r = PdfReader(str(DATA / "efsa_ul" / "ul.pdf"))
        path.write_text("\n".join(p.extract_text() for p in r.pages), encoding="utf-8")
    return path.read_text(encoding="utf-8")


def flag_rows(text: str) -> list[dict]:
    lines = [ln.strip() for ln in text.splitlines()]
    rows = []
    for fam, (label, table) in sorted(EFSA_ROWS.items()):
        idx = next((i for i, ln in enumerate(lines) if ln.startswith(label)), None)
        hit = None
        if idx is not None:
            # a row can wrap over several lines of the PDF text (vitamins A and D): join until the reference
            hit = lines[idx]
            j = idx + 1
            while not re.search(r"\((?:EFSA|SCF)|No adequate|No defined", hit) and j < len(lines) and j <= idx + 4:
                hit += " " + lines[j]
                j += 1
        if hit is None:
            rows.append({"family": fam, "flag": "not_found_in_source", "adult_value": "", "quote": "", "source": SOURCE})
            continue
        if re.search(r"No adequate data|No defined adverse effects", hit):
            flag, adult = "no_ul_defined", ""
        else:
            nums = re.findall(r"(?<![\w(])(\d+(?:\.\d+)?)(?![\w)])", hit[len(label):])
            # columns end with Adults, Pregnancy, Lactation; the adult value is the third from last
            # (nicotinamide lists no pregnancy or lactation value, so its adult value is the last number)
            # copper lists ND once for pregnancy and lactation, so its adult value is also the last number
            adult = nums[-1] if fam in ("vitamin_B3", "copper") else (nums[-3] if len(nums) >= 3 else "")
            flag = "dose_limited_ul" if table != "safe levels" else "dose_limited_safe_level"
        rows.append({"family": fam, "flag": flag, "adult_value": adult, "quote": hit[:200], "source": SOURCE + f", table: {table}"})
    for fam in NOT_IN_SOURCE:
        rows.append({"family": fam, "flag": "not_in_source", "adult_value": "", "quote": "", "source": SOURCE})
    return rows


if __name__ == "__main__":
    out = flag_rows(extract_text())
    write_csv(RESULTS / "stage1" / "safety_flags.csv", out, ["family", "flag", "adult_value", "quote", "source"])
    for r in out:
        print(r["family"], r["flag"], r["adult_value"], "|", r["quote"][:90])
