#!/usr/bin/env python3
"""Build benchmark/external_actives.csv and benchmark/external_excluded.csv.

External set: ligands with a deposited crystal structure (RCSB) in complex with the human enzyme that are documented as
pharmacological chaperones of that enzyme in published, open-text-verifiable statements.
SMILES come from the PDB chemical component dictionary through the RCSB GraphQL API (cached in data/derived/rcsb_ligands_*.tsv).
Each quote is asserted to occur in the cached abstract or open full text of its source.
Run from the task directory: .venv/bin/python -I scripts/build_external.py
"""
import csv
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chemlib as C  # noqa: E402
from build_actives import quote_in_source  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TARGETS = {
    "GBA1": ("P04062", "acid beta-glucosidase (glucocerebrosidase), Gaucher disease"),
    "GLA": ("P06280", "alpha-galactosidase A, Fabry disease"),
    "GAA": ("P10253", "acid alpha-glucosidase, Pompe disease"),
    "HEXA": ("P06865", "beta-hexosaminidase A alpha subunit, Tay-Sachs disease"),
    "PAH": ("P00439", "phenylalanine hydroxylase, phenylketonuria"),
}

# source blocks: (pmid, doi, text_file, open_text_url)
S = {
    "17187079": ("17187079", "10.1038/nchembio850", "abs_17187079.txt", "https://europepmc.org/abstract/MED/17187079"),
    "17666401": ("17666401", "10.1074/jbc.M705005200", "abs_17666401.txt", "https://europepmc.org/abstract/MED/17666401"),
    "21483943": ("21483943", "10.1039/c1ob05200d", "abs_21483943.txt", "https://europepmc.org/abstract/MED/21483943"),
    "22047104": ("22047104", "10.1021/bi201619z", "abs_22047104.txt", "https://europepmc.org/abstract/MED/22047104"),
    "22195554": ("22195554", "10.1016/j.chembiol.2011.10.012", "abs_22195554.txt", "https://europepmc.org/abstract/MED/22195554"),
    "24783948": ("24783948", "10.1021/cb500143h", "abs_24783948.txt", "https://europepmc.org/abstract/MED/24783948"),
    "38559739": ("38559739", "10.1021/jacsau.3c00684", "PMC10976572.txt", "https://europepmc.org/article/PMC/PMC10976572"),
    "34885805": ("34885805", "10.3390/molecules26237223", "PMC8659197.txt", "https://europepmc.org/article/PMC/PMC8659197"),
    "40951993": ("40951993", "10.1021/acs.jmedchem.5c01349", "abs_40951993.txt", "https://europepmc.org/abstract/MED/40951993"),
    "16698036": ("16698036", "10.1016/j.jmb.2006.04.004", "abs_16698036.txt", "https://europepmc.org/abstract/MED/16698036"),
    "22246293": ("22246293", "10.1093/hmg/dds001", "abs_22246293.txt", "https://europepmc.org/abstract/MED/22246293"),
    "22549968": ("22549968", "10.1002/cbic.201200188", "abs_22549968.txt", "https://europepmc.org/abstract/MED/22549968"),
    "41990466": ("41990466", "10.1016/j.biopha.2026.119371", "abs_41990466.txt", "https://europepmc.org/abstract/MED/41990466"),
}

Q_IFG = "isofagomine (IFG, 1) binds to the GCase active site, and both increases GCase activity in cell lysates and restores lysosomal trafficking in cells containing N370S mutant GCase"
Q_NBDNJ = "NB-DNJ also acts as a chemical chaperone for GlcCerase"
Q_NNDNJ = "In N370S Gaucher fibroblasts, an increase in β-GCase was induced by the four compounds"
Q_NOI = "two potent inhibitors of the enzyme with promising pharmacological chaperone activity for several Gaucher disease-associated mutations"
Q_AZE = "only the core azepane, which is a mid-micromolar competitive inhibitor, elicits a modest increase in enzyme activity for the neuronopathic G202R and the non-neuronopathic N370S mutant GCase in an intact cell assay"
Q_DGJ = "the pharmacological chaperones 1-deoxygalactonojirimycin (DGJ) and galactose stabilize the human α-GAL glycoprotein"
Q_DGJART = "Selected candidates enhanced α-Gal A activity and ameliorate globotriaosylceramide (Gb3) accumulation and autophagy impairments in FD cell cultures"
Q_FABRY5 = "Dibasic iminosugars 5 and 20 that possess the BSBs with D231 and E203 showed a remarkable 12.1- and 12.7-fold enhancement at 100 μM"
Q_FABRY_ALL = "The capacity of iminosugars 4, 5, 20, 21, 22, and 24 to improve α-Gal A activity was assessed in FD lymphocytes with N215S missense pathogenic variant"
Q_DNJ = "DNJ | 1.0 a | 1.3–7.5 at 20 µM | L552P PD"
Q_4C = "The significant increase of GAA activity in the presence of 4c in various tissues"
Q_NGT = "NGT, a mechanism-based inhibitor, has been shown to act as a chemical chaperone that, to some extent, prevents misfolding of a Hex A mutant associated with adult onset Tay Sachs disease"
Q_BH4 = "The natural cofactor of PAH, tetrahydrobiopterin (BH(4)), can act as a pharmacological chaperone (PC) that rescues enzyme function"
Q_COMPIV = "the molecular mechanism of a potential pharmacological chaperone to treat phenylketonuria"
Q_BELI = "belinostat, a clinically approved histone deacetylase inhibitor, emerged as the most effective compound for several clinically severe variants"

# (ext_id, target, pdb_entry, comp_id, name, evidence_class, assay, effect, src, location, quote, notes)
EXT = [
    ("EXT_GBA1_01", "GBA1", "2NSX", "IFM", "isofagomine (afegostat)", "E2a", "cell lysate activity; lysosomal trafficking in N370S cells", "increases GCase activity in cell lysates; restores trafficking of N370S GCase", "17187079", "Abstract; crystal complex 2NSX (also 3GXF)", Q_IFG, "Active-site-directed chaperone."),
    ("EXT_GBA1_02", "GBA1", "2V3D", "NBV", "N-butyl-deoxynojirimycin (miglustat)", "E2a", "chaperone statement in crystallography paper", "acts as a chemical chaperone at a concentration lower than that needed for substrate-synthesis inhibition", "17666401", "Abstract; crystal complex 2V3D", Q_NBDNJ, "Approved drug (substrate reduction), documented chaperone."),
    ("EXT_GBA1_03", "GBA1", "2V3E", "NND", "N-nonyl-deoxynojirimycin", "E2a", "increase of beta-GCase activity in N370S Gaucher fibroblasts (cited in a Pompe review)", "increase of GCase activity in N370S fibroblasts", "34885805", "Review text on Asano 2006; crystal complex 2V3E (PMID 17666401)", Q_NNDNJ, "The review names NO-DNJ, NN-DNJ, CO-DNJ and CN-DNJ; a second-hand statement."),
    ("EXT_GBA1_04", "GBA1", "2XWD", "LGS", "NOI-NJ (5N,6O-(N'-octyliminomethylidene)nojirimycin)", "E2a", "chaperone statement in crystallography paper", "promising pharmacological chaperone activity for several Gaucher mutations", "21483943", "Abstract; crystal complex 2XWD", Q_NOI, "The crystal shows the beta anomer."),
    ("EXT_GBA1_05", "GBA1", "2XWE", "AMF", "6S-NOI-NJ (5N,6S-(N'-octyliminomethylidene)-6-thionojirimycin)", "E2a", "chaperone statement in crystallography paper", "promising pharmacological chaperone activity for several Gaucher mutations", "21483943", "Abstract; crystal complex 2XWE", Q_NOI, ""),
    ("EXT_GBA1_06", "GBA1", "3RIL", "3RK", "3,4,5,6-tetrahydroxyazepane core", "E2a", "intact cell assay on G202R and N370S GCase", "modest increase of enzyme activity", "22047104", "Abstract; crystal complex 3RIL", Q_AZE, "The N-hydroxyethyl analogue (3RI, 3RIK) only stabilised thermally and is listed as excluded."),
    ("EXT_GLA_01", "GLA", "3S5Y", "DGJ", "1-deoxygalactonojirimycin (migalastat)", "E2a", "kinetics, fluorescence, CD and proteolysis assays; approved chaperone", "stabilises human alpha-Gal A; approved pharmacological chaperone for Fabry disease", "22195554", "Abstract; crystal complexes 3S5Y and 3TV8", Q_DGJ, "Approved drug."),
    ("EXT_GLA_02", "GLA", "4NXS", "2OZ", "1-deoxygalactonojirimycin 4-fluorophenylthiourea (DGJ-pFPhT)", "E2a", "cell cultures of Fabry disease", "selected family members enhanced alpha-Gal A activity and reduced Gb3", "24783948", "Abstract; cocrystal 4NXS", Q_DGJART, "Family-level statement; compound-specific cell data were not verified from open text."),
    ("EXT_GLA_03", "GLA", "8K7E", "VLN", "compound 5 (2-aminomethyl-5-hydroxymethylpyrrolidine-3,4-diol)", "E2a", "alpha-Gal A activity in N215S Fabry lymphocytes, 100 uM", "12.1-fold enhancement", "38559739", "Results, protecting effects in FD cells; Figure 5a; crystal complexes 8K7D and 8K7E", Q_FABRY5, ""),
    ("EXT_GLA_04", "GLA", "8K7I", "VN0", "compound 20 (exo-N-methyl analogue of 5)", "E2a", "alpha-Gal A activity in N215S Fabry lymphocytes, 100 uM", "12.7-fold enhancement", "38559739", "Results, protecting effects in FD cells; Figure 5a; crystal complex 8K7I", Q_FABRY5, "Mapping of PDB ligand to compound number inferred from the names (exo-N-methyl)."),
    ("EXT_GLA_05", "GLA", "8K7F", "VMF", "compound 4 (2,5-bis(hydroxymethyl)pyrrolidine-3,4-diol)", "E2a", "alpha-Gal A activity in N215S Fabry lymphocytes, 100 uM", "2.7- to 6.2-fold enhancement (monobasic compounds)", "38559739", "Results, protecting effects in FD cells; Figure 5a; crystal complexes 8K7F and 8K7G", Q_FABRY_ALL, "Mapping of PDB ligand to compound number inferred from the names."),
    ("EXT_GLA_06", "GLA", "8K7J", "VNB", "compound 21 (exo-N,N-dimethyl analogue of 5)", "E2a", "alpha-Gal A activity in N215S Fabry lymphocytes, 100 uM", "2.7- to 6.2-fold enhancement", "38559739", "Results, protecting effects in FD cells; Figure 5a; crystal complex 8K7J", Q_FABRY_ALL, "Mapping of PDB ligand to compound number inferred from the names."),
    ("EXT_GLA_07", "GLA", "8K7L", "VO0", "compound 24 (endo-N-methyl analogue of 5)", "E2a", "alpha-Gal A activity in N215S Fabry lymphocytes, 100 uM", "2.7- to 6.2-fold enhancement", "38559739", "Results, protecting effects in FD cells; Figure 5a; crystal complex 8K7L", Q_FABRY_ALL, "Mapping of PDB ligand to compound number inferred from the names."),
    ("EXT_GLA_08", "GLA", "3S5Z", "GLA", "D-galactose", "E2b", "kinetics, fluorescence, CD and proteolysis assays (in vitro)", "stabilises human alpha-Gal A in vitro", "22195554", "Abstract; crystal complex 3S5Z", Q_DGJ, "Natural product; in vitro stabilisation only."),
    ("EXT_GAA_01", "GAA", "5NN5", "NOJ", "1-deoxynojirimycin", "E2a", "GAA activity in Pompe patient fibroblasts", "1.3- to 7.5-fold at 20 uM (L552P fibroblasts)", "34885805", "Review Table 1 (primary source cited there: Andria 2007); crystal complex 5NN5 (PMID 29061980)", Q_DNJ, "Second-hand table; primary papers not read."),
    ("EXT_GAA_02", "GAA", "9GSV", "A1IO6", "5-C-phenethyl-1-deoxynojirimycin (4c)", "E2a", "GAA activity in Pompe patient cells and GAA-KO mice", "significant increase of GAA activity in cells and tissues", "40951993", "Abstract; crystal complex 9GSV", Q_4C, "Only 4c is named in the abstract for the activity data; the other 5-C-alkyl complexes are excluded."),
    ("EXT_HEXA_01", "HEXA", "2GK1", "NGT", "NAG-thiazoline (NGT)", "E2a", "Hex A mutant in adult-onset Tay-Sachs cells (as stated in the structure paper)", "acts as a chemical chaperone and increases residual Hex A activity", "16698036", "Abstract; crystal complex 2GK1", Q_NGT, ""),
    ("EXT_PAH_01", "PAH", "1J8U", "H4B", "tetrahydrobiopterin (sapropterin)", "E2a", "approved pharmacological chaperone and cofactor", "rescues enzyme function", "22246293", "Abstract; crystal complex 1J8U (many others)", Q_BH4, "Natural cofactor and approved drug."),
    ("EXT_PAH_02", "PAH", "9T1O", "5OG", "belinostat", "E2a", "PAH activity in HEK293T cells expressing eight PKU variants", "most effective compound for several severe variants", "41990466", "Abstract; crystal complex 9T1O", Q_BELI, "Approved drug (HDAC inhibitor); a repurposing precedent."),
    ("EXT_PAH_03", "PAH", "4ANP", "3QI", "PAH chaperone compound IV (thienopyrimidinone)", "E2b", "described as a potential pharmacological chaperone (abstract)", "binding mode in the PAH crystal; cell data not verified from open text", "22549968", "Abstract; crystal complex 4ANP", Q_COMPIV, "Identified by thermal-shift screening in earlier work (not read)."),
]

EXCLUDED = [
    ("GBA1", "2NT0/3RIK", "3RI", "N-hydroxyethyl-tetrahydroxyazepane", "thermal stabilisation only; no cell activity increase (PMID 22047104)"),
    ("GBA1", "2WCG", "MT5", "6N-NOI-NJ", "no explicit chaperone statement in the retrievable abstract"),
    ("GBA1", "6Q1N", "P9V", "IMX8", "PDB title says pharmacological chaperone but no publication was found"),
    ("GBA1", "6Q1P", "P8Y", "norIMX8", "PDB title says pharmacological chaperone but no publication was found"),
    ("GBA1", "6MOZ", "JXA", "aromatic pyrrolidine iminosugar", "inhibitor; the chaperone statement of PMID 30825709 is for 'some of these compounds' without naming this one"),
    ("GBA1", "6T13", "M7H", "pyrrolo[2,3-b]pyrazine activator", "non-inhibitory activator that binds at a dimer interface, not an orthosteric chaperone; no cell rescue of a mutant shown in the abstract"),
    ("GBA1", "5LVX", "79B/7E4", "quinazoline JZ-5029", "covalent, allosteric"),
    ("GBA1", "8P3E/8P41", "WSI/WYC", "allosteric activators", "activators, not documented chaperones"),
    ("GBA1", "9F9Z-9FDI", "A1IB*", "fragment inhibitors", "fragments; no chaperone data"),
    ("GBA1", "6YTP-6Z3I,7NWV,8AWK-8AX3,6Q6K-6Q6N", "cyclophellitol-type and carbasugar probes", "covalent activity-based probes", "covalent; not chaperones"),
    ("GLA", "3GXT", "NOJ (labelled 1-deoxygalactonojirimycin in the title)", "DGJ", "same compound as EXT_GLA_01 (the PDB code NOJ is used for it in 3GXT); not duplicated"),
    ("GLA", "8K7H/8K7K", "VMO/VNQ", "pyrrolidine analogues 8 and 23", "no cell chaperone data in the open text"),
    ("GLA", "6IBK-6IBT,3HG4", "covalent probes", "cyclophellitol-type and covalent intermediates", "covalent; not chaperones"),
    ("GAA", "5NN4", "SC2", "N-acetylcysteine", "allosteric chaperone binding outside the active site"),
    ("GAA", "5NN6", "MIG", "miglitol (N-hydroxyethyl-DNJ)", "reported as an inhibitor; no chaperone data in the open review"),
    ("GAA", "9GSW,9GTC,9GTD,9GTL,9GTN,9GTT,9GTW", "5-C-alkyl-DNJ series", "5-C-alkyl iminosugars", "abstract names cell activity data only for 4c"),
    ("GAA", "8CB1", "U4X", "N-PNT-DNM", "inhibitor starting point only"),
    ("GAA", "8CB6,7P2Z,7P32", "probes and cyclosulfamidates", "covalent", "covalent; not chaperones"),
    ("PAH", "9Z5Z", "A1C05", "compound 3S", "no publication found"),
    ("PAH", "1DMW,1LRM,1TG2", "HBI/H2B", "7,8-dihydrobiopterin", "oxidised cofactor, inhibitor; not documented as chaperone in the retrieved text"),
    ("PAH", "3PAH,4PAH,5PAH,6PAH", "catecholamines", "inhibitors", "inhibitors"),
]

FIELDS = ["ext_id", "target", "uniprot", "enzyme_and_disease", "name", "pdb_entry", "pdb_ligand_code", "pdb_resolution", "evidence_class", "role", "smiles_input",
          "smiles_standardized", "inchikey", "smiles_derivation", "assay", "effect_size", "source_pmid", "source_doi", "source_location", "quote",
          "quote_verified_in_open_text", "open_text_url", "notes"]


def main():
    rows = []
    for ext_id, target, entry, comp, name, ev, assay, effect, src, loc, quote, notes in EXT:
        acc, enz = TARGETS[target]
        tsv = pd.read_csv(os.path.join(ROOT, "data", "derived", f"rcsb_ligands_{acc}.tsv"), sep="\t", dtype=str)
        hit = tsv[(tsv.entry == entry) & (tsv.comp_id == comp)]
        assert len(hit) >= 1, (ext_id, entry, comp)
        smi = hit.iloc[0]["smiles"]
        res = hit.iloc[0]["resolution"]
        pmid, doi, text_file, url = S[src]
        assert quote_in_source(quote, text_file), (ext_id, quote)
        mol = C.standardize(smi)
        assert mol is not None, ext_id
        rows.append({
            "ext_id": ext_id, "target": target, "uniprot": acc, "enzyme_and_disease": enz, "name": name, "pdb_entry": entry, "pdb_ligand_code": comp,
            "pdb_resolution": res, "evidence_class": ev, "role": "external_primary" if ev == "E2a" else "external_secondary",
            "smiles_input": smi, "smiles_standardized": C.canonical_smiles(mol), "inchikey": C.inchikey(mol),
            "smiles_derivation": f"PDB chemical component dictionary ligand {comp} of entry {entry} (RCSB GraphQL SMILES_stereo), standardised",
            "assay": assay, "effect_size": effect, "source_pmid": pmid, "source_doi": doi, "source_location": loc, "quote": quote,
            "quote_verified_in_open_text": "yes", "open_text_url": url, "notes": notes})
    out = os.path.join(ROOT, "benchmark", "external_actives.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    print("wrote", out, len(rows), "rows;", sum(r["role"] == "external_primary" for r in rows), "primary")
    with open(os.path.join(ROOT, "benchmark", "external_excluded.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["target", "pdb_entries", "ligand_codes", "compound", "reason_excluded"])
        w.writerows(EXCLUDED)
    print("wrote external_excluded.csv", len(EXCLUDED))


if __name__ == "__main__":
    main()
