#!/usr/bin/env python3
"""Curated facts about genes and items that the engines and the tables of version 5 share, in one module.

Part 1 copies, statement by statement and unchanged, the curated dictionaries of `repurposing_v3/atlas/code/leads.py` (lines 310 to 372 of that file):
hazard notes, items that are not absorbed, genes whose enzyme degrades its substrate, notes on a gene and an item, elements without a nutrient role,
phosphate esters, pools that a gene depletes itself, model species that are not supplements, toxic end products and notes on uptake steps.
A test compares the source text of every statement with the source text in version 3, so the copies cannot drift.
Version 3 is frozen, so it is copied and not imported (its module reads tables when imported).

Part 2 holds what version 5 adds: the species that are leaving groups or waste and so never a lead (the audit of 30 Nov 2026), the donor-route genes, and the hormones,
which are never offered as a supplement (the decision of 30 Nov 2026).

This module is the one place of the engines and the table builder where gene symbols and item names may be written.
"""
from __future__ import annotations

import re

# ---- Part 1: copied from repurposing_v3/atlas/code/leads.py ----

# General, well established hazards of items that the ranker lists; they are shown on every lead of the item and imply no dose.
HAZARD = {
    "zinc": "Excess zinc causes copper deficiency (anaemia, neutropenia).",
    "manganese": "Excess manganese is neurotoxic and is retained when bile flow is impaired.",
    "cobalt": "Inorganic cobalt is toxic (heart, thyroid and nerve effects) and has no nutrient role outside vitamin B12.",
    "copper": "Excess copper is hepatotoxic.",
    "selenium": "Excess selenium causes selenosis (hair and nail loss, nerve effects).",
    "nickel": "Nickel is a contact allergen, some nickel compounds are carcinogenic, and it has no established nutrient role in humans.",
    "calcium": "Excess calcium causes hypercalcaemia and kidney stones.",
    "vitamin D3 (cholecalciferol)": "Excess vitamin D causes hypercalcaemia.",
    "vitamin E (alpha-tocopherol)": "High-dose vitamin E raises the risk of bleeding.",
    "pyridoxine (vitamin B6)": "Chronic high doses of pyridoxine cause sensory neuropathy.",
    "folate": "High-dose folic acid can mask vitamin B12 deficiency.",
    "5-formyl-THF": "High-dose folate can mask vitamin B12 deficiency.",
    "nicotinate": "High doses of nicotinic acid cause flushing and liver toxicity.",
    "L-dopa": "L-dopa is a drug rather than a nutrient: nausea, dyskinesia and low blood pressure limit the dose.",
    "iron": "Iron overload damages the liver and the heart; iron is given against a documented deficiency.",
    "iodine": "Excess iodide disturbs thyroid function (hypothyroidism and hyperthyroidism).",
    "galactitol": "Galactitol is the toxic polyol of galactosemia (it causes cataract) and a dead end in human metabolism.",
    "oxalate": "Oxalate is a toxic end product (kidney stones, systemic oxalosis); it competes with sulfate at SLC26A2 and is not a nutrient that the cell lacks.",
    "sulfite": "Sulfite is toxic (sulfite oxidase deficiency, sulfite sensitivity).",
}

# Items that humans do not take up intact, so that the model reaches them only through a gap-filled uptake step.
NOT_ABSORBED = {
    "lactose-6-phosphate": "A bacterial intermediate, not a human metabolite; it is not absorbed.",
    "galactosylglycerol": "Not an absorbable nutrient.",
    "galactitol": "Not a nutrient; it is the toxic dead-end polyol of galactose.",
    "chitobiose": "Not absorbed intact; the canonical chitobiase is lysosomal.",
    "lactose": "Hydrolysed in the gut: its glucose and galactose halves, not lactose, reach cells.",
}

# Genes whose enzyme degrades, trims or dephosphorylates its substrate: the defect stores the substrate and does not lack the products,
# so a product of the reaction is listed by reaction adjacency and is not a rescue (a lyase of sialic acid, glycan-trimming glycosidases, hydrolases).
DEGRADATIVE_GENES = {
    "NPL": "a lyase that cleaves sialic acid", "MAN2B2": "a lysosomal mannosidase that degrades free glycans", "MAN2C1": "a cytosolic mannosidase that degrades free glycans",
    "MAN1B1": "an N-glycan trimming mannosidase", "MAN2A2": "an N-glycan trimming mannosidase", "EDEM3": "a mannosidase of glycoprotein quality control",
    "MOGS": "an N-glycan trimming glucosidase", "GANAB": "an N-glycan trimming glucosidase", "PRKCSH": "the subunit of an N-glycan trimming glucosidase", "GALM": "a mutarotase whose product is the other anomer of its substrate", "PGAP1": "an inositol deacylase of GPI anchor remodelling",
    "NGLY1": "an N-glycanase that removes glycans from proteins", "TREX1": "an exonuclease that degrades DNA", "GLS": "a glutaminase, which degrades glutamine",
    "ALDOB": "an aldolase that cleaves fructose phosphates", "G6PC3": "a phosphatase that dephosphorylates glucose-6-phosphate", "BPNT2": "a phosphatase that dephosphorylates its substrate",
}

# Facts about a gene and an item that the evidence records cannot show (the disease ion of a metal transporter).
GENE_ITEM_NOTES = {   # (gene, item or element): (note, tier cap or None)
    ("SLC39A8", "zinc"): ("SLC39A8-CDG is a manganese-deficiency disorder: manganese, not zinc, is the disease ion.", None),
    ("SLC35A2", "N-acetylglucosamine"): ("Sources conflict on whether SLC35A2 carries UDP-GlcNAc; SLC35A3 is the main UDP-GlcNAc carrier.", "B"),
    ("SLC35D1", "galactose"): ("UDP-galactose is at most a weak substrate of SLC35D1; its main substrates are UDP-glucuronate and UDP-N-acetylgalactosamine.", "B"),
    ("GALE", "UDP-galactose"): ("GALE interconverts UDP-glucose and UDP-galactose: UDP-galactose is a product in one direction and the substrate that builds up in the other, and galactose and lactose are restricted in GALE deficiency for that reason.", "C"),
    ("B4GALT1", "lactose"): ("Lactose is made by B4GALT1 only together with alpha-lactalbumin in the lactating mammary gland; it is not a product that B4GALT1-CDG lacks.", "C"),
}

# Elements without a nutrient role in humans (cobalt only inside vitamin B12): never above tier C.
NOT_A_NUTRIENT = {"cobalt", "nickel"}

# Phosphate esters (sugar phosphates, bisphosphates, phosphoenolpyruvate) are not taken up as such.
PHOSPHATE_ESTER = re.compile(r"phosphate|bisphosphate|^PEP$|-P$", re.I)

# Genes that make a pool themselves: a route that consumes that pool as a co-substrate is no bypass (UGP2 needs the UTP that CAD makes).
# The pattern names the species that such a route may consume only if it makes them.
DEPLETED_BY_GENE = {"CAD": re.compile(r"^(UTP|CTP|UDP|CDP|UMP|CMP)$|^(UDP|CDP|CMP)-")}

# Metabolites, conjugates and model species that are neither given nor taken up as nutrients.
NOT_A_SUPPLEMENT = re.compile(r"^ADP-(glucose|mannose|ribose)|biosynthesis, precursor|glucuronoside|glucuronide|sulfo(tauro|glyco)lithocholate|^S-Sulfo|-CoA$", re.I)

# Toxic end products and dead-end metabolites: listed by the ranker through reaction adjacency or transport, never a supplement.
TOXIC_OR_WASTE = {"oxalate", "sulfite", "galactitol"}

# Uptake steps that are the model's annotation rather than established human physiology.
UPTAKE_NOTES = {
    "UNC93A": "UNC93A is an orphan transporter with a reported N-acetylglucosamine transport activity; uptake of N-acetylglucosamine by human cells is not well established.",
    "SLC17A5": "SLC17A5 (sialin) exports sialic acid from lysosomes; free sialic acid enters cells mainly by endocytosis.",
}

# ---- Part 2: added in version 5 ----

# Leaving groups and waste products. Many reactions release them, so a gene whose reaction releases one does not lack it, and no deficiency is treated by giving it.
# Version 4 listed acetate for 23 genes (the leaving group of every deacetylation, for example the acetate of PIGL) and hydrogen peroxide and urea through
# the pathways that mention them. The species are given by ChEBI identifier so that every library row of the species is covered.
BY_PRODUCT_CHEBI = {
    "CHEBI:30089": "acetate, the leaving group of deacetylations",
    "CHEBI:15366": "acetic acid, the same species",
    "CHEBI:16240": "hydrogen peroxide, a by-product of oxidases",
    "CHEBI:16199": "urea, the waste product of the urea cycle",
}


def chebi_ids(cell: str) -> set[str]:
    """The ChEBI identifiers of a library cell (';' separated, with or without the prefix)."""
    ids = set()
    for part in (cell or "").split(";"):
        part = part.strip()
        if part:
            ids.add(part if part.startswith("CHEBI:") else "CHEBI:" + part)
    return ids


def is_by_product(chebi_cell: str) -> bool:
    """True when a library row is a species that is a leaving group or waste (by ChEBI identifier)."""
    return bool(chebi_ids(chebi_cell) & set(BY_PRODUCT_CHEBI))


# Genes of the donor pathway that the stored table of reaction participants cannot show (it holds no row for them), by the sugar family of the donor:
# a regulator that has no reaction of its own. A precursor is no donor-loading lead for such a gene (protocol section 4.7).
DONOR_REGULATOR_GENES = {
    "GMPPA": ("mannose", "a catalytically inactive paralog that inhibits GMPPB, the enzyme that makes GDP-mannose"),
}

# Genes that lie on the route of a sugar family without a free sugar or sugar phosphate among their participants: the epimerase of nucleotide sugars of the
# Leloir route, where loading galactose piles up UDP-galactose and where galactose and lactose are restricted (PMID 21290786, known defect 43 of version 4).
# The epimerase of the de novo route to GDP-fucose looks the same in the table, and fucose stays open for it because the salvage route bypasses it.
DONOR_ROUTE_SUPPLEMENT = {
    "GALE": ("galactose", "the epimerase of the Leloir route: it turns UDP-galactose into UDP-glucose, and galactose and lactose are restricted in its deficiency"),
}

# Hormones are not supplements (decision of 30 Nov 2026). A predicted lead that is a hormone, by the ATC class of its library row (G03 sex hormones and modulators of the genital
# system, H01 pituitary and hypothalamic hormones, H02 corticosteroids for systemic use, H03 thyroid therapy) or by the name of a steroid hormone, is excluded from group 3 in both
# tracks, because its effects reach far beyond the gene. An evidence row of a hormone is never touched: the exclusion applies to predicted leads only.
HORMONE_ATC_PREFIXES = ("G03", "H01", "H02", "H03")
HORMONE_NAME_PATTERN = re.compile(r"androst|testosterone|estr(?:one|iol|ol|adiol)|progest|pregn|cortis|cortico|dehydroepiandro", re.I)
HORMONE_REASON = "hormone: not a supplement, and its effects reach far beyond the gene"


def atc_codes(cell: str) -> list[str]:
    """The ATC codes of a library cell (';' separated)."""
    return [part.strip() for part in (cell or "").split(";") if part.strip()]


def is_hormone(names, codes) -> bool:
    """True when an ATC code of a library row starts with a hormone class, or a name of the row matches the pattern of the steroid hormones."""
    return any(code.startswith(HORMONE_ATC_PREFIXES) for code in codes) or any(HORMONE_NAME_PATTERN.search(name or "") for name in names)
