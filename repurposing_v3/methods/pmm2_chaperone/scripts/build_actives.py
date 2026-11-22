#!/usr/bin/env python3
"""Build benchmark/actives.csv and benchmark/known_inactives.csv for PMM2.

Every record carries its provenance: PMID and DOI, the place in the source (table, figure, section), a
short verbatim quote, and how the SMILES was derived.
The script asserts that each quote occurs in the cached open text of its source, so a citation cannot be
written from memory.
Run from the task directory: .venv/bin/python -I scripts/build_actives.py
"""
import csv
import json
import os
import re
import sys
import unicodedata

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import chemlib as C  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw")
TXT = os.path.join(ROOT, "data", "derived", "text")


def norm(text):
    text = unicodedata.normalize("NFKC", text)
    text = re.sub("[‐‑‒–−]", "-", text)
    text = text.replace(" ", " ")
    text = re.sub(r"\s+", " ", text).strip().lower()
    return text


def quote_in_source(quote, source_file):
    with open(os.path.join(TXT, source_file), errors="replace") as fh:
        body = norm(fh.read())
    q = norm(quote)
    if q in body:
        return True
    # line-break hyphenation in PDF text ("bind- ing")
    return q in body.replace("- ", "")


def ccd_smiles(code):
    d = json.load(open(os.path.join(RAW, "rcsb_ccd", f"{code}.json")))
    return d["rcsb_chem_comp_descriptor"]["SMILES_stereo"]


def pubchem_smiles(query_name):
    slug = re.sub(r"[^A-Za-z0-9]+", "_", query_name).strip("_")
    d = json.load(open(os.path.join(RAW, "pubchem", f"{slug}.json")))
    p = d["PropertyTable"]["Properties"][0]
    return p["SMILES"], p["CID"]


def strip_phosphates(smiles):
    return smiles.replace("OP(=O)(O)O", "O")


# ----------------------------------------------------------------------------------------------
# Derived sugar phosphates (phosphorylate the PDB dictionary sugars, keep the stereo tags)
# ----------------------------------------------------------------------------------------------
BGC = ccd_smiles("BGC")
MAN = ccd_smiles("MAN")
# beta-D-glucose 1,6-bisphosphate: phosphorylate O1 and O6 of beta-D-glucopyranose
BGC_16P2 = BGC.replace("(O1)O", "(O1)OP(=O)(O)O")
BGC_16P2 = BGC_16P2[:-1] + "OP(=O)(O)O"
# beta-D-glucose 1-phosphate (used as a known inactive)
BGC_1P = BGC.replace("(O1)O", "(O1)OP(=O)(O)O")
# alpha-D-mannose 1,6-bisphosphate
MAN_16P2 = MAN.replace("(O1)O", "(O1)OP(=O)(O)O")
MAN_16P2 = MAN_16P2[:-1] + "OP(=O)(O)O"
for derived, parent in ((BGC_16P2, BGC), (BGC_1P, BGC), (MAN_16P2, MAN)):
    assert C.canonical_smiles(C.standardize(strip_phosphates(derived))) == C.canonical_smiles(C.standardize(parent)), derived

# ----------------------------------------------------------------------------------------------
# Records
# ----------------------------------------------------------------------------------------------
SEG = dict(source_pmid="35789514", source_doi="10.1002/humu.24431", text_file="segovia2022.txt",
           open_text_url="https://digital.csic.es/bitstream/10261/278526/1/2022%20Human%20Mutation%2043-1430.pdf")
MON = dict(source_pmid="31454904", source_doi="10.3390/ijms20174164", text_file="PMC6747070.txt",
           open_text_url="https://europepmc.org/article/PMC/PMC6747070")
AND = dict(source_pmid="24498599", source_doi="10.1002/mgg3.3", text_file="PMC3893156.txt",
           open_text_url="https://europepmc.org/article/PMC/PMC3893156")
BRI = dict(source_pmid="34859900", source_doi="10.1002/jimd.12461", text_file="briso2022.txt",
           open_text_url="https://digital.csic.es/bitstream/10261/266178/1/P%c3%a9rezB_InsightonMolecularPathogenesis.pdf")
IYE = dict(source_pmid="31636082", source_doi="10.1242/dmm.040584", text_file="PMC6899038.txt",
           open_text_url="https://europepmc.org/article/PMC/PMC6899038")
VIL = dict(source_pmid="32222543", source_doi="10.1016/j.bbadis.2020.165777", text_file="vilas2020.txt",
           open_text_url="https://digital.csic.es/bitstream/10261/342492/1/1-s2.0-S0925443920301228-main.pdf")
PAT = dict(source_pmid="", source_doi="patent EP3275863A1", text_file="EP3275863A1.txt",
           open_text_url="https://patents.google.com/patent/EP3275863A1/en")

RECORDS = [
    # ---------------------------------------------------------------- direct binders, structure certain
    dict(active_id="PMM2_A01", name="compound VIII (1-(3-chlorophenyl)-3,3-bis(pyridin-2-yl)urea)",
         role="pmm2_primary", tier="A1_direct_binder_structure_certain", binding_evidence="yes",
         smiles="O=C(Nc1cccc(Cl)c1)N(c1ccccn1)c1ccccn1", derivation="derived by hand from the IUPAC name printed in the paper; formula checked with RDKit (C17H13ClN4O)",
         confidence="high (name given in text; no drawn structure was needed)", expected_formula="C17H13ClN4O",
         assay="differential scanning fluorimetry (SYPRO Orange) on purified recombinant PMM2 variants, 80-200 uM; isothermal titration calorimetry",
         variants="wild type, E93A, Y102C, Y106F, F119L (human) and F115L (mouse), D65Y, R162W, T237M, R123Q, V44A, C241S and others",
         effect="F119L Tm 39.57 -> 50.68 C at 200 uM (+11.1 C); E93A, Y102C and F119L about +10 C at 200 uM; HTS wild type +1.1 C at about 200 uM (patent); mutants +1.5 to +6.5 C at 40-80 uM (patent); ITC KD about 9 uM (Briso-Montiano 2022); no inhibition of PMM2 activity up to 2.5 mM (patent)",
         location="Segovia-Falquina 2022: Introduction p.1431, Methods 2.5, Results 3.5, Figure 4b and Figure S4",
         quote="1-(3-chlorophenyl)-3,3-bis(pyridin-2-yl)-urea (named “compound VIII”)",
         notes="Also described in Yuste-Checa 2017 (PMID 27774737; full text not open, abstract only): 10,000-compound DSF screen, eight stabilisers, four functioning as potential chaperones, compound VIII selected. Crystal complex could not be obtained (Briso-Montiano 2022); binding site unknown (del Cano-Ochoa 2025 preprint).",
         **SEG),
    dict(active_id="PMM2_A02", name="alpha-D-glucose 1,6-bisphosphate (natural activator)",
         role="pmm2_primary", tier="A1_direct_binder_structure_certain", binding_evidence="yes",
         smiles=ccd_smiles("G16"), derivation="PDB chemical component dictionary entry G16 (RCSB core/chemcomp, SMILES_stereo), standardised",
         confidence="high", expected_formula="C6H14O12P2",
         assay="thermal shift assay (SYPRO Orange) on purified PMM2, 0.5 mM; ITC; crystal complexes 7O1B, 7O4G, 7O58",
         variants="wild type, F119L, V129M",
         effect="wild type Tm 54.8 -> 63.4 C (+9 C); F119L 46.1 -> 54.2 C (+8 C); V129M 47.3 -> 58.1 C (+10 C); ITC KD about 1 uM, one molecule per subunit",
         location="Monticelli 2019: Results 2.4 and Figure 6 and 7B; Briso-Montiano 2022: Results 3.1 and Figure 1D",
         quote="about 9 °C in the presence of αG16P (from 54.8 ± 0.3 to 63.4 ± 0.4 °C)",
         notes="Substrate-derived activator; included because the brief asks for published stabilisers and activators. It is an endogenous metabolite and not a drug.",
         **MON),
    dict(active_id="PMM2_A03", name="beta-D-glucose 1,6-bisphosphate",
         role="pmm2_primary", tier="A1_direct_binder_structure_certain", binding_evidence="yes",
         smiles=BGC_16P2, derivation="derived from PDB dictionary beta-D-glucopyranose (BGC) by phosphorylation at O1 and O6; sugar stereo checked against BGC by removing the phosphates",
         confidence="high", expected_formula="C6H14O12P2",
         assay="thermal shift assay on purified PMM2, 0.5 mM; mild non-covalent inhibitor, not an activator",
         variants="wild type, F119L, V129M",
         effect="wild type Tm 54.8 -> 58.5 C (+4 C); F119L 46.1 -> 50.3 C (+4 C); V129M 47.3 -> 53.9 C (+7 C)",
         location="Monticelli 2019: Results 2.4, Figures 6A and 7B",
         quote="the increase of the melting temperature was about 4 °C in the presence of βG16P (from 54.8 ± 0.3 to 58.5 ± 0.5 °C)",
         notes="The brief calls it an activator; the paper shows it is NOT an activator (it inhibits PMM2) and acts as a classical chaperone. Logged in DEVIATIONS.md.",
         **MON),
    # ---------------------------------------------------------------- direct stabilisers, qualitative
    dict(active_id="PMM2_A04", name="alpha-D-mannose 1,6-bisphosphate (natural activator)",
         role="pmm2_primary", tier="A2_direct_stabiliser_qualitative", binding_evidence="yes",
         smiles=MAN_16P2, derivation="derived from PDB dictionary alpha-D-mannopyranose (MAN) by phosphorylation at O1 and O6; sugar stereo checked against MAN",
         confidence="high", expected_formula="C6H14O12P2",
         assay="thermal shift assay and circular dichroism on purified wild type and F119L PMM2",
         variants="wild type, F119L",
         effect="strong stabilisation; Glc-1,6-P2 slightly more effective (numbers are in supplementary Table S1, not retrieved)",
         location="Andreotti 2013 (Mol Genet Genomic Med): Results, ligand binding stabilises PMM2; Figure 7C and D; Table S1",
         quote="Glc-1,6-P2 is slightly more effective than Man-1,6-P2",
         notes="Numbers not recovered from open text.", **AND),
    dict(active_id="PMM2_A05", name="alpha-D-glucose 1-phosphate",
         role="pmm2_primary", tier="A2_direct_stabiliser_qualitative", binding_evidence="yes",
         smiles=ccd_smiles("G1P"), derivation="PDB chemical component dictionary entry G1P, standardised", confidence="high", expected_formula="C6H13O9P",
         assay="thermal shift assay on purified PMM2 (0.5 mM, with Mg2+; potentiated by vanadate)", variants="wild type, F119L",
         effect="small but statistically significant increase of the midpoint temperature over Mg2+ alone; numbers in Table S1",
         location="Andreotti 2013: Results; Figure 5C and D; Monticelli 2019 Figure 6B",
         quote="Glc-1-P and Glc-6-P produce a small, but statistically significant increase of the midpoint temperature",
         notes="Substrate.", **AND),
    dict(active_id="PMM2_A06", name="alpha-D-glucose 6-phosphate",
         role="pmm2_primary", tier="A2_direct_stabiliser_qualitative", binding_evidence="yes",
         smiles=ccd_smiles("G6P"), derivation="PDB chemical component dictionary entry G6P, standardised", confidence="high", expected_formula="C6H13O9P",
         assay="thermal shift assay and circular dichroism on purified PMM2 (0.5 mM, with Mg2+; potentiated by vanadate)", variants="wild type, F119L",
         effect="small but statistically significant increase of the midpoint temperature over Mg2+ alone; slowed inactivation of F119L at 44 C with vanadate",
         location="Andreotti 2013: Results; Figures 7 and 8B; Table S1",
         quote="Glc-1-P and Glc-6-P produce a small, but statistically significant increase of the midpoint temperature",
         notes="Substrate.", **AND),
    dict(active_id="PMM2_A07", name="alpha-D-mannose 1-phosphate",
         role="pmm2_primary", tier="A2_direct_stabiliser_qualitative", binding_evidence="yes",
         smiles=ccd_smiles("M1P"), derivation="PDB chemical component dictionary entry M1P, standardised", confidence="high", expected_formula="C6H13O9P",
         assay="thermal shift assay on purified wild type PMM2", variants="wild type",
         effect="slightly less effective than the glucose monophosphates (numbers in Table S1)",
         location="Andreotti 2013: Results, comparison of glucose and mannose derivatives",
         quote="Mannose monophosphates are slightly less effective than glucose mono-phosphates, but also their effect is potentiated by vanadate",
         notes="Substrate. The text says mannose monophosphates without naming the position; M1P and M6P are both listed.", **AND),
    dict(active_id="PMM2_A08", name="alpha-D-mannose 6-phosphate",
         role="pmm2_primary", tier="A2_direct_stabiliser_qualitative", binding_evidence="yes",
         smiles=ccd_smiles("M6P"), derivation="PDB chemical component dictionary entry M6P, standardised", confidence="high", expected_formula="C6H13O9P",
         assay="thermal shift assay on purified wild type PMM2", variants="wild type",
         effect="slightly less effective than the glucose monophosphates (numbers in Table S1)",
         location="Andreotti 2013: Results, comparison of glucose and mannose derivatives",
         quote="Mannose monophosphates are slightly less effective than glucose mono-phosphates, but also their effect is potentiated by vanadate",
         notes="Substrate.", **AND),
    # ---------------------------------------------------------------- putative, structure uncertain
    dict(active_id="PMM2_A09", name="1,3-bis(3-chlorophenyl)urea (impurity of the screening sample of compound VIII)",
         role="pmm2_secondary", tier="A3_putative_structure_uncertain", binding_evidence="uncertain",
         smiles="O=C(Nc1cccc(Cl)c1)Nc1cccc(Cl)c1", derivation="derived by hand from the name in the patent; formula checked with RDKit (C13H10Cl2N2O)",
         confidence="low (impurity; no separate measurement)", expected_formula="C13H10Cl2N2O",
         assay="the screening hit sample contained it as an impurity; the patent claims it as a compound of formula (I)",
         variants="n/a", effect="no separate effect size; the HTS sample gave +1.1 C on wild type PMM2",
         location="Patent EP3275863A1 (application, withdrawn): Example 1 and claims",
         quote="Compound A was found to be 3-(3-Chloro-phenyl)-1,1-di-pyridin-2-yl-urea with 1,3-Bis-(3-chloro-phenyl)-urea as an impurity",
         notes="Used only in a sensitivity analysis. The active species of the original hit may be the impurity.", **PAT),
]

# ---------------------------------------------------------------- indirect modulators (not binders)
INDIRECT = [
    ("PMM2_B01", "celastrol", "celastrol", "proteostasis regulator, Hsp90/p23 route; cell-based PMM activity in patient fibroblasts overexpressing own variants",
     "D65Y, F119L, R162W, T237M", "activity 1.2-2.8x baseline at 0.25-0.6 uM for 48 h", "Vilas 2020: Results 2.1 and Figure 1A", VIL,
     "A significant increase in PMM2 activity (1.2-2.8 times baseline) was observed for all four cell lines after incubation with celastrol at 0.25, 0.4 or 0.6"),
    ("PMM2_B02", "MG-132", "MG-132", "proteasome inhibitor; cell-based", "D65Y, F119L, R162W, T237M",
     "no activity increase at 0.1 uM; small increase of protein concentration for D65Y, R162W and T237M", "Vilas 2020: Results 2.1 and Figure 1", VIL,
     "MG132 treatment did not increase the enzymatic activity of any of these PMM2 mutants"),
    ("PMM2_B03", "epalrestat", "epalrestat", "aldose reductase inhibitor; PMM activity in worm F119L and patient fibroblasts",
     "worm pmm-2 F119L; R141H/F119L, R141H/E139K, R141H/N216I, R141H/F183S fibroblasts",
     "+30% worm (15 uM, 24 h); +30% R141H/F119L (10 uM); 4.06x R141H/E139K; 3.15x R141H/F183S; 1.39x R141H/N216I; protein abundance not increased",
     "Iyer 2019: Results, Figures 5 and 6, Table 1", IYE,
     "In R141H/F119L PMM2-CDG fibroblasts, 10 µM epalrestat also caused a 30% increase in PMM2 enzymatic activity over baseline"),
    ("PMM2_B04", "alpha-cyano-4-hydroxycinnamic acid", "alpha-cyano-4-hydroxycinnamic acid", "aldose reductase inhibitor; cell-based and worm activity assay",
     "R141H/F119L fibroblasts; worm F119L", "+40% human at 10 uM (P=0.0436); +50% worm at 15 uM (not significant)", "Iyer 2019: Results, Figure 5", IYE,
     "10 µM CHCA increased human PMM2 enzymatic activity by 40%"),
    ("PMM2_B05", "fisetin", "fisetin", "plant flavonoid, aldose reductase inhibitor and NRF2 activator; activity in R141H/F119L fibroblasts",
     "R141H/F119L fibroblasts", "activated human PMM2 activity (effect size shown only in Figure 4; not extracted)", "Iyer 2019: Results, Figure 4", IYE,
     "The worm repurposing candidates pyrogallin, purpurogallin-4-carboxylic acid and fisetin activated human PMM2 enzymatic activity"),
    ("PMM2_B06", "pyrogallin", "pyrogallin", "tropolone polyphenol; activity in R141H/F119L fibroblasts",
     "R141H/F119L fibroblasts", "activated human PMM2 activity (Figure 4; not extracted); inhibited yeast growth", "Iyer 2019: Results, Figure 4", IYE,
     "The worm repurposing candidates pyrogallin, purpurogallin-4-carboxylic acid and fisetin activated human PMM2 enzymatic activity"),
    ("PMM2_B07", "purpurogallin-4-carboxylic acid", "purpurogallin-4-carboxylic acid", "tropolone polyphenol; activity in R141H/F119L fibroblasts",
     "R141H/F119L fibroblasts", "activated human PMM2 activity (Figure 4; not extracted); inhibited yeast growth", "Iyer 2019: Results, Figure 4", IYE,
     "The worm repurposing candidates pyrogallin, purpurogallin-4-carboxylic acid and fisetin activated human PMM2 enzymatic activity"),
    ("PMM2_B08", "suramin", "suramin", "yeast PMM2 model growth suppressor (Lao 2019); mechanism unknown", "yeast F126L, V238M models",
     "suppressed growth defect; not shown to act on purified PMM2", "Monticelli 2019: Introduction", MON,
     "Three compounds, α-cyano-4-hydroxycinnamic acid, suramin hexasodium, and 2′,2′-bisepigallocatechin digallate, suppressed growth deficiencies of the defective yeast strain"),
    ("PMM2_B09", "theasinensin A (2',2'-bisepigallocatechin digallate)", "theasinensin A", "yeast PMM2 model growth suppressor (Lao 2019); mechanism unknown",
     "yeast F126L, V238M models", "suppressed growth defect; not shown to act on purified PMM2", "Monticelli 2019: Introduction", MON,
     "Three compounds, α-cyano-4-hydroxycinnamic acid, suramin hexasodium, and 2′,2′-bisepigallocatechin digallate, suppressed growth deficiencies of the defective yeast strain"),
]
INDIRECT_NEG = [
    ("PMM2_C01", "tolrestat", "tolrestat"), ("PMM2_C02", "imirestat", "imirestat"), ("PMM2_C03", "ponalrestat", "ponalrestat"), ("PMM2_C04", "alrestatin", "alrestatin"),
    ("PMM2_C05", "ranirestat", "ranirestat"), ("PMM2_C06", "zopolrestat", "zopolrestat"), ("PMM2_C07", "sorbinil", "sorbinil"), ("PMM2_C08", "fidarestat", "fidarestat"),
]

FIELDS = ["active_id", "name", "role", "tier", "binding_evidence", "smiles_input", "smiles_standardized", "inchikey", "smiles_derivation", "smiles_confidence",
          "assay", "variants_tested", "effect_size", "source_pmid", "source_doi", "source_location", "quote", "quote_verified_in_open_text", "open_text_url", "notes"]


def make_row(rec):
    mol = C.standardize(rec["smiles"])
    assert mol is not None, rec["active_id"]
    if rec.get("expected_formula"):
        from rdkit.Chem import rdMolDescriptors

        f = rdMolDescriptors.CalcMolFormula(mol)
        assert f == rec["expected_formula"], (rec["active_id"], f, rec["expected_formula"])
    ok = quote_in_source(rec["quote"], rec["text_file"])
    assert ok, f"quote not found for {rec['active_id']}: {rec['quote']}"
    return {
        "active_id": rec["active_id"], "name": rec["name"], "role": rec["role"], "tier": rec["tier"], "binding_evidence": rec["binding_evidence"],
        "smiles_input": rec["smiles"], "smiles_standardized": C.canonical_smiles(mol), "inchikey": C.inchikey(mol),
        "smiles_derivation": rec["derivation"], "smiles_confidence": rec["confidence"], "assay": rec["assay"], "variants_tested": rec["variants"],
        "effect_size": rec["effect"], "source_pmid": rec["source_pmid"], "source_doi": rec["source_doi"], "source_location": rec["location"],
        "quote": rec["quote"], "quote_verified_in_open_text": "yes", "open_text_url": rec["open_text_url"], "notes": rec.get("notes", ""),
    }


def main():
    rows = [make_row(r) for r in RECORDS]
    for aid, name, slug, assay, variants, effect, loc, src, quote in INDIRECT:
        smi, cid = pubchem_smiles(slug)
        rows.append(make_row(dict(
            active_id=aid, name=name, role="pmm2_indirect", tier="B_indirect_not_a_binder", binding_evidence="no (mechanism is not binding to PMM2 or not shown)",
            smiles=smi, derivation=f"PubChem compound record CID {cid} (PUG REST property SMILES), standardised", confidence="high", assay=assay, variants=variants,
            effect=effect, location=loc, quote=quote, notes="Indirect or cell-based modulator; excluded from the binding benchmark by protocol.", **src)))
    for aid, name, slug in INDIRECT_NEG:
        smi, cid = pubchem_smiles(slug)
        rows.append(make_row(dict(
            active_id=aid, name=name, role="pmm2_indirect_negative", tier="C_tested_not_reproducibly_active", binding_evidence="no",
            smiles=smi, derivation=f"PubChem compound record CID {cid} (PUG REST property SMILES), standardised", confidence="high",
            assay="aldose reductase inhibitor tested for PMM2 enzymatic activity in worms and R141H/F119L fibroblasts",
            variants="R141H/F119L fibroblasts, worm F119L",
            effect="tolrestat, imirestat, ponalrestat and alrestatin increased activity in only one of three replicates; the others gave no reproducible increase",
            location="Iyer 2019: Results (validating aldose reductase inhibitors)",
            quote="Tolrestat, imirestat, ponalrestat and alrestatin increased PMM2 enzymatic activity in only one of three replicates",
            notes="Listed as inconclusive or negative; not used as actives or as decoys.", **IYE)))
    out = os.path.join(ROOT, "benchmark", "actives.csv")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    print("wrote", out, len(rows), "rows;", sum(r["role"] == "pmm2_primary" for r in rows), "primary")

    # known inactives (experimentally tested, no stabilisation)
    inactives = [
        ("PMM2_N01", "D-mannose", ccd_smiles("MAN"), "Andreotti 2013", "mannose or glucose, even in the presence of vanadate, do not stabilize the enzyme", AND),
        ("PMM2_N02", "D-glucose", ccd_smiles("GLC"), "Andreotti 2013", "mannose or glucose, even in the presence of vanadate, do not stabilize the enzyme", AND),
        ("PMM2_N03", "1-deoxymannojirimycin", pubchem_smiles("1-deoxymannojirimycin")[0],
         "Andreotti 2013", "this derivative which does not carry a negative substituent, is ineffective", AND),
        ("PMM2_N04", "beta-D-glucose 1-phosphate", BGC_1P, "Monticelli 2019", "βG1P does not stabilize PMM2 either in the absence or in the presence of vanadate", MON),
    ]
    with open(os.path.join(ROOT, "benchmark", "known_inactives.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["inactive_id", "name", "smiles_standardized", "inchikey", "source_pmid", "source_doi", "quote", "quote_verified_in_open_text", "notes"])
        for iid, name, smi, src, quote, meta in inactives:
            if smi is None:
                continue
            assert quote_in_source(quote, meta["text_file"]), quote
            mol = C.standardize(smi)
            w.writerow([iid, name, C.canonical_smiles(mol), C.inchikey(mol), meta["source_pmid"], meta["source_doi"], quote, "yes",
                        "tested by thermal shift assay on purified PMM2; no stabilisation reported"])
    print("wrote known_inactives.csv")


if __name__ == "__main__":
    main()
