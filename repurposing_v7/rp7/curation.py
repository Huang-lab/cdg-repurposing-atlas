#!/usr/bin/env python3
"""Biochemical facts a person established by reading, which no table in `inputs/` records.

Each one is a statement about biology, with the gene or the compound it is about and the reason it is here.
They are gathered in one module so that the whole of what was decided by hand can be read in one sitting, counted, and argued with.
Every one of them is used by `rp7.rules`, which is the only place a fact is allowed to change what is nominated.

Where a fact was written after seeing a known treatment, that is recorded too, because a rule written to produce a known answer cannot also be evidence that the method found it.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

# A leaving group or a waste product is never the thing a blocked enzyme is short of.
# Written after an audit found acetate proposed as a lead for 23 genes.
BY_PRODUCTS = {
    "CHEBI:30089": "acetate, the leaving group of a deacetylation",
    "CHEBI:15366": "acetic acid, the same thing",
    "CHEBI:16240": "hydrogen peroxide, what an oxidase throws off",
    "CHEBI:16199": "urea, the waste of the urea cycle",
    "CHEBI:29888": "inorganic pyrophosphate, the leaving group of a nucleotide transfer",
    "CHEBI:18361": "diphosphate, the same thing",
}

# An enzyme that breaks its substrate down leaves the patient with too much substrate, not too little product.
# Giving the product is therefore not a supply lead. Written in version 3 after reading output for these genes.
DEGRADES_ITS_SUBSTRATE = {
    "NPL": "a lyase that cleaves sialic acid",
    "MAN2B2": "a lysosomal mannosidase that breaks down free glycans",
    "MAN2C1": "a cytosolic mannosidase that breaks down free glycans",
    "MAN1B1": "a mannosidase that trims N-glycans",
    "MAN2A2": "a mannosidase that trims N-glycans",
    "EDEM3": "a mannosidase of glycoprotein quality control",
    "MOGS": "a glucosidase that trims N-glycans",
    "GANAB": "a glucosidase that trims N-glycans",
    "PRKCSH": "part of a glucosidase that trims N-glycans",
    "GALM": "a mutarotase whose product is the other form of its own substrate",
    "PGAP1": "a deacylase of GPI anchor remodelling",
    "NGLY1": "an enzyme that takes glycans off proteins",
    "TREX1": "an exonuclease that breaks down DNA",
    "GLS": "a glutaminase, which breaks glutamine down",
    "ALDOB": "an aldolase that cleaves fructose phosphates",
    "G6PC3": "a phosphatase that takes the phosphate off glucose-6-phosphate",
    "BPNT2": "a phosphatase that takes the phosphate off its substrate",
}

# Making a GPI anchor needs myo-inositol, and lithium lowers it.
GPI_ANCHOR_GENES = frozenset({
    "PIGA", "PIGB", "PIGC", "PIGF", "PIGG", "PIGH", "PIGK", "PIGL", "PIGM",
    "PIGN", "PIGO", "PIGP", "PIGQ", "PIGS", "PIGT", "PIGU", "PIGV", "PIGW",
    "PIGY", "GPAA1", "PGAP2", "PGAP3",
})
LOWERS_INOSITOL = re.compile(r"\blithium\b|\bIMPA[12]?\b", re.I)

# Blocking glucosylceramide synthase does nothing for a transferase that works on protein glycans.
PROTEIN_GLYCAN_GENES = frozenset({"B3GLCT", "B4GALT7", "POMGNT1", "ST3GAL3", "B4GALT1"})
BLOCKS_GLUCOSYLCERAMIDE = re.compile(r"\b(eliglustat|miglustat|lucerastat|UGCG)\b", re.I)


@dataclass(frozen=True)
class SelfSabotage:
    gene: str
    matches: re.Pattern
    because: str


# Pairs where giving the compound would deepen the very block the patient has.
# Each was written after reading what the compound does, and each names the step it would make worse.
SELF_SABOTAGE: tuple[SelfSabotage, ...] = (
    SelfSabotage(
        "SRD5A3",
        re.compile(r"dihydrotestosterone|testosterone|androstene|androstan|progesterone|pregnenolone|pregnan|"
                   r"dehydroepiandrosterone|androgen|steroid|estradiol|cortisol|\bazelaic acid\b", re.I),
        "SRD5A3-CDG is the loss of the step that turns polyprenol into dolichol; a ligand of steroid 5-alpha-reductase does not restore it.",
    ),
    SelfSabotage(
        "CAD",
        re.compile(r"leflunomide|teriflunomide|brequinar|vidofludimus|\bDHODH\b", re.I),
        "CAD makes the dihydroorotate that DHODH uses next; blocking DHODH lowers pyrimidine making even further.",
    ),
    SelfSabotage(
        "CAD",
        re.compile(r"\bcarglumic acid\b", re.I),
        "Carglumic acid switches on the urea-cycle enzyme CPS1 only; it does not switch on the matching part of CAD.",
    ),
    SelfSabotage(
        "DHDDS",
        re.compile(r"alendron|ibandron|minodron|pamidron|risedron|zoledron|neridron|incadron|olpadron|\bFDPS\b", re.I),
        "A nitrogen-containing bisphosphonate blocks FDPS, which empties the farnesyl pool that DHDDS and NUS1 need.",
    ),
    SelfSabotage(
        "NUS1",
        re.compile(r"alendron|ibandron|minodron|pamidron|risedron|zoledron|neridron|incadron|olpadron|\bFDPS\b", re.I),
        "A nitrogen-containing bisphosphonate blocks FDPS, which empties the farnesyl pool that DHDDS and NUS1 need.",
    ),
    SelfSabotage(
        "B4GALT1",
        re.compile(r"\blactose\b", re.I),
        "B4GALT1 makes lactose only in the lactating breast and with a second protein; lactose is not the product missing in B4GALT1-CDG.",
    ),
    SelfSabotage(
        "B4GALT1",
        re.compile(r"\bn-acetyl(?:-\s*d-)?glucosamine\b", re.I),
        "N-acetylglucosamine is what B4GALT1 adds sugar to, not the sugar donor it is short of.",
    ),
    SelfSabotage(
        "SLC26A2",
        re.compile(r"\biodide\b|\boxalate\b", re.I),
        "Oxalate and iodide compete with sulfate at SLC26A2 and do not raise sulfate inside the cell.",
    ),
    SelfSabotage(
        "TMEM165",
        re.compile(r"^calcium\b|\bcalcium gluconate\b|\bcalcium citrate\b|\bcalcium chloride\b|\bcalcium carbonate\b", re.I),
        "What is published on TMEM165 shows glycosylation restored by manganese and by D-galactose, and not by calcium.",
    ),
)

# A metal held tightly in the fold of a protein is not one a supplement can exchange.
STRUCTURAL_METAL: dict[tuple[str, str], str] = {
    ("FKRP", "zinc"): "the zinc of FKRP is held in a zinc finger that holds the protein's shape, not swapped in and out as a cofactor",
    ("NGLY1", "zinc"): "the zinc of NGLY1 is held in a zinc ribbon that holds the protein's shape, not swapped in and out as a cofactor",
    ("CAD", "zinc"): "the zinc of CAD is bound tightly in the active site, and uridine already bypasses the block",
    ("PIGN", "zinc"): "the metal sits in an active site inside the endoplasmic reticulum, which swallowed zinc has not been shown to reach",
    ("PIGO", "zinc"): "the metal sits in an active site inside the endoplasmic reticulum, which swallowed zinc has not been shown to reach",
    ("PIGG", "zinc"): "the metal sits in an active site inside the endoplasmic reticulum, which swallowed zinc has not been shown to reach",
}

# What too much of a nutrient does. Shown beside the lead; it never removes one.
NUTRIENT_HAZARDS: dict[str, str] = {
    "zinc": "too much zinc causes copper deficiency, with anaemia and low white cells",
    "manganese": "too much manganese harms the brain, and it builds up when the liver or the flow of bile is impaired",
    "copper": "too much copper harms the liver",
    "selenium": "too much selenium causes hair and nail loss and nerve injury",
    "iron": "iron overload harms the liver and the heart, so iron is given only for a documented deficiency",
    "calcium": "too much calcium raises blood calcium and causes kidney stones",
    "iodine": "too much iodide upsets the thyroid",
    "iodide": "too much iodide upsets the thyroid",
    "vitamin d3": "too much vitamin D raises blood calcium",
    "cholecalciferol": "too much vitamin D raises blood calcium",
    "alpha-tocopherol": "high-dose vitamin E raises the risk of bleeding",
    "pyridoxine": "high-dose vitamin B6 taken for a long time injures sensory nerves",
    "pyridoxal": "high-dose vitamin B6 taken for a long time injures sensory nerves",
    "folic acid": "high-dose folate can mask a vitamin B12 deficiency",
    "folinic acid": "high-dose folate can mask a vitamin B12 deficiency",
    "nicotinic acid": "high-dose nicotinic acid causes flushing and harms the liver",
    "nicotinate": "high-dose nicotinic acid causes flushing and harms the liver",
}

# Things that are in the nutrient catalogue but that nobody takes as a supplement.
NOT_A_SUPPLEMENT = re.compile(
    r"^(h2o|water|pi|ppi|diphosphate|pyrophosphate|nh3|ammonia|urea|hydrogen peroxide|acetate|acetic acid|"
    r"nickel(\s+atom|\(\d+\+\))?|cobalt(\s+atom|\(\d+\+\))?|oxalate|sulfite|galactitol|lactose-6-phosphate|"
    r"galactosylglycerol|chitobiose|"
    r"nad\+|nadh|nadp\+|nadph|amp|adp|atp|gmp|gdp|gtp|cmp|cdp|ctp|ump|udp|utp|coa|coenzyme\s+a|"
    r"prpp|dhap|glucose-1-phosphate|glucose-1,6-bisphosphate|fructose-1,6-bisphosphate)$",
    re.I,
)

# A record of what was tried for a CDG gene sometimes names a class of medicines or an element rather than one product.
# These are the terms used in those records that no single catalogue entry answers to, with what each one covers, so that a safeguard written about a class reaches every member of it.
CLASS_TERMS: dict[str, re.Pattern] = {
    "bisphosphonates": re.compile(r"\b(alendron|ibandron|minodron|pamidron|risedron|zoledron|neridron|incadron|olpadron|clodron|etidron|tiludron)\w*", re.I),
    "magnesium": re.compile(r"\bmagnesium\b", re.I),
}

# Chemotherapy that kills dividing cells. Not a hypothesis for a child with a multisystem disease.
CYTOTOXIC_NAMES = re.compile(
    r"\b(cyclophosphamide|ifosfamide|chlorambucil|melphalan|bendamustine|busulfan|thiotepa|"
    r"carmustine|lomustine|streptozotocin|streptozocin|dacarbazine|temozolomide|procarbazine|"
    r"estramustine|cisplatin|carboplatin|oxaliplatin|methotrexate|pemetrexed|raltitrexed|"
    r"pralatrexate|mercaptopurine|thioguanine|tioguanine|fludarabine|cladribine|clofarabine|nelarabine|"
    r"pentostatin|cytarabine|gemcitabine|fluorouracil|capecitabine|tegafur|ftorafur|"
    r"floxuridine|decitabine|azacitidine|hydroxyurea|hydroxycarbamide|vincristine|vinblastine|"
    r"vinorelbine|vindesine|vinflunine|paclitaxel|docetaxel|cabazitaxel|eribulin|ixabepilone|"
    r"etoposide|teniposide|topotecan|irinotecan|doxorubicin|epirubicin|daunorubicin|idarubicin|"
    r"mitoxantrone|valrubicin|pixantrone|dactinomycin|bleomycin|mitomycin|trabectedin|"
    r"lurbinectedin|vorinostat|panobinostat|romidepsin|belinostat|bortezomib|carfilzomib|"
    r"ixazomib|arsenic|homoharringtonine|omacetaxine|podofilox|colchicine|hycanthone|"
    r"mechlorethamine|chlormethine|altretamine|pipobroman|uracil mustard|carmofur|amsacrine|"
    r"mitotane|azaribine|aclarubicin|pirarubicin|actinomycin[\w-]*|forodesine|gimeracil|tipiracil|cedazuridine)\b",
    re.I,
)
CYTOTOXIC_ATC = ("L01A", "L01B", "L01C", "L01D")

# Medicines for animals, pesticides and laboratory reagents.
NOT_A_HUMAN_MEDICINE = re.compile(
    r"\b(selamectin|lasalocid|enrofloxacin|marbofloxacin|deracoxib|ractopamine|altrenogest|toltrazuril|clorsulon|dimetridazole|"
    r"sulfaquinoxaline|sulfanitran|tilmicosin|furaltadone|ronidazole|apramycin|atipamezole|fenbendazole|oxibendazole|morantel|abamectin|"
    r"chlorpyrifos|dichlorvos|carbendazim|neca|cerulenin|trolox)\b",
    re.I,
)

# Things put on the skin, which do not reach a glycosylation pathway anywhere else.
TOPICAL_ONLY = re.compile(r"\b(hexachlorophene|permethrin|phenothrin|benzyl benzoate|triclosan|parachlorophenol|phenol|haloprogin)\b", re.I)
TOPICAL_ATC = ("D01A", "D08A")

# Medicines that act on growth, puberty or the stress response. Ordinary medicines, but a caution in a child.
HORMONE_ATC = ("G03", "H01", "H02", "H03")
HORMONE_NAMES = re.compile(
    r"androst|testosterone|estr(?:one|iol|ol|adiol)|progest|pregn|cortis|cortico|dehydroepiandro|"
    r"\b(levothyroxine|liothyronine|somatropin|vasopressin|desmopressin|oxytocin|gonadotropin)\b",
    re.I,
)

# Medicines that act on one target in a cancer, and medicines that damp the immune system.
# Neither is chemotherapy, and either can be a reasonable hypothesis, so each is shown with a caution rather than removed.
TARGETED_CANCER_ATC = ("L01E", "L01X")
IMMUNOSUPPRESSANT_ATC = ("L04A",)
IMMUNOSUPPRESSANT_NAMES = re.compile(r"\b(cyclosporin[\w-]*|ciclosporin|tacrolimus)\b", re.I)


def has_atc(codes: tuple[str, ...], prefixes: tuple[str, ...]) -> bool:
    return any(code.startswith(prefixes) for code in codes)


def self_sabotage(gene: str, name: str) -> str:
    """Why giving this compound to someone with this gene broken would make the block worse, or nothing when it would not."""
    for entry in SELF_SABOTAGE:
        if entry.gene == gene and entry.matches.search(name):
            return entry.because
    return ""


def nutrient_hazard(name: str) -> str:
    plain = name.strip().lower()
    for term, note in NUTRIENT_HAZARDS.items():
        if plain == term or plain.startswith(term + " ") or term in plain.split():
            return note
    return ""
