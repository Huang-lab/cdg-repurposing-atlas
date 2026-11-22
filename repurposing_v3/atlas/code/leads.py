"""Lead records for the atlas (coordinator tool).

For every row of the CDG nutrient hit table this builds a record with
  - the practical class of the item (supplement, precursor route needed, reaction participant, bulk species),
  - the roles the item plays for the gene (cofactor, product, transported substance, substrate, bypass, curated record only),
  - a route from a supplement to the place where it acts, found on the extended Human-GEM (modelgraph.py) or, for metals, from the model's
    transport reactions,
  - a map spec for render_svg.py and a plain-language explanation.
Nothing here changes a score or a rank; it explains the rows of cdg_nutrient_hits_v3.csv.
"""
from __future__ import annotations

import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import modelgraph as G  # noqa: E402

# ----------------------------------------------------------------------------------------------------------------------------
# Item classes
# ----------------------------------------------------------------------------------------------------------------------------
METALS = {  # library name -> (element, model ion species)
    "manganese atom": ("manganese", "Mn2+"), "zinc atom": ("zinc", "zinc"), "copper atom": ("copper", "Cu2+"), "magnesium(2+)": ("magnesium", "Mg2+"),
    "Fe2+": ("iron", "Fe2+"), "calcium atom": ("calcium", "Ca2+"), "cobalt atom": ("cobalt", None), "nickel atom": ("nickel", None),
    "selenium atom": ("selenium", None), "iodide": ("iodine", "iodide"),
}
BULK_IONS = {"Na+", "chloride", "K+", "potassium atom", "sodium atom", "potassium", "sodium"}
NUC_PARTICIPANT = re.compile(r"^(d?[ACGUTI])(MP|DP|TP)$")
ADENINE_NUC = re.compile(r"^d?A(MP|DP|TP)$")        # AMP, ADP and ATP are the cell's energy currency, not nutrients
NUC_SUGAR_PREFIX = re.compile(r"^(UDP|GDP|CDP|CMP|ADP|TDP|dTDP)-")
COFACTOR_FORMS = {"NAD+", "NADH", "NADP+", "NADPH", "CoA", "FAD", "FMN", "SAM", "SAH", "PAPS", "PAP", "PRPP", "acetyl-CoA"}
CURRENCY_NAMES = {"Pi", "PPi", "phosphate", "diphosphate", "H+", "H2O", "O2", "CO2", "HCO3-", "sulfite", "ammonia", "NH3"}


METAL_WORDS = {"manganese": ("manganese", "Mn2+"), "zinc": ("zinc", "zinc"), "copper": ("copper", "Cu2+"), "magnesium": ("magnesium", "Mg2+"), "calcium": ("calcium", "Ca2+"),
               "ferrous": ("iron", "Fe2+"), "iron": ("iron", "Fe2+"), "cobalt": ("cobalt", None), "nickel": ("nickel", None), "selenium": ("selenium", None), "sodium selenite": ("selenium", None)}


def metal_of(name: str):
    """(element, ion species) for an element atom, ion or metal salt of the library, else None."""
    if name in METALS:
        return METALS[name]
    first = name.lower().split("(")[0].split(" ")[0].strip()
    if first in METAL_WORDS and not name.lower().startswith(("iron oxide", "iron dextran")):
        return METAL_WORDS[first]
    return None


def item_class(name: str, families: str) -> dict:
    fam = families or ""
    if name in BULK_IONS:
        return {"category": "bulk species", "actionability": "bulk", "actionability_note": "bulk electrolyte: not a rescue"}
    if metal_of(name):
        return {"category": "metal", "actionability": "supplement", "actionability_note": "mineral or trace element (as the element or a salt)"}
    if NUC_SUGAR_PREFIX.match(name):
        return {"category": "nucleotide sugar", "actionability": "participant", "actionability_note": "nucleotide sugar: made inside cells, not given as such; reached through its sugar precursors"}
    if ADENINE_NUC.match(name):
        return {"category": "bulk species", "actionability": "bulk", "actionability_note": "energy currency (adenine nucleotide): not a rescue"}
    if NUC_PARTICIPANT.match(name):
        return {"category": "nucleotide", "actionability": "participant", "actionability_note": "nucleotide: a reaction participant, reached through a nucleoside or a base"}
    if name in COFACTOR_FORMS:
        return {"category": "cofactor form", "actionability": "participant", "actionability_note": "activated cofactor: made inside cells from a vitamin precursor"}
    if name in CURRENCY_NAMES or name in {"ATP"}:
        return {"category": "bulk species", "actionability": "bulk", "actionability_note": "energy or bulk species: not a rescue"}
    if "class:monosaccharide" in fam or name in {"lactose", "chitobiose"}:
        return {"category": "sugar", "actionability": "supplement", "actionability_note": "dietary sugar"}
    if "class:nucleoside" in fam or "class:nucleobase" in fam:
        return {"category": "nucleoside or base", "actionability": "supplement", "actionability_note": "nucleoside or nucleobase"}
    if "role:vitamin" in fam or "role:provitamin" in fam:
        return {"category": "vitamin", "actionability": "supplement", "actionability_note": "vitamin or provitamin"}
    if "class:amino_acid" in fam:
        return {"category": "amino acid", "actionability": "supplement", "actionability_note": "amino acid"}
    if "role:nutrient" in fam or "role:nutraceutical" in fam or "role:cofactor" in fam:
        return {"category": "other nutrient", "actionability": "supplement", "actionability_note": "nutrient, cofactor or nutraceutical"}
    return {"category": "other", "actionability": "supplement", "actionability_note": "library item"}


# ----------------------------------------------------------------------------------------------------------------------------
# Evidence notes
# ----------------------------------------------------------------------------------------------------------------------------
LIGAND_SPECIES = [  # regex on the ligand text of a UniProt cofactor or binding record -> model species name
    (r"^NADPH", "NADPH"), (r"^NADP\+|^NADP\(", "NADP+"), (r"^NADH", "NADH"), (r"^NAD\(\+\)|^NAD\(1-\)|^NAD\+", "NAD+"), (r"^FAD", "FAD"), (r"^FMN", "FMN"),
    (r"pyridoxal 5'?-phosphate|pyridoxal phosphate", "pyridoxal-phosphate"), (r"thiamine diphosphate|thiamin diphosphate", "thiamin-PP"), (r"^CoA|coenzyme A", "CoA"),
    (r"^Mn\(2\+\)|manganese", "Mn2+"), (r"^Zn\(2\+\)|zinc", "zinc"), (r"^Mg\(2\+\)|magnesium", "Mg2+"), (r"^Ca\(2\+\)|calcium", "Ca2+"), (r"^Cu\(|copper", "Cu2+"),
    (r"^Fe\(2\+\)|iron", "Fe2+"), (r"S-adenosyl-L-methionine|^SAM", "SAM"), (r"5-phosphoribose 1-diphosphate|^PRPP", "PRPP"), (r"tetrahydrofolate|\(6S\)-5,6,7,8-tetrahydrofolate", "THF"),
]
TIER_KIND = {"cofactor_comment": "UniProt cofactor", "binding_ligand": "binding ligand in a structure or annotation", "transported_substance": "transported substance",
             "activity_regulation": "activity regulator", "salvage_precursor": "salvage precursor of a transported nucleotide sugar", "ctd_activity": "CTD activity record",
             "ctd_increase": "CTD expression record", "ctd_decrease": "CTD expression record", "ctd_expression": "CTD expression record"}


def parse_notes(notes: str) -> list[dict]:
    atoms = []
    for part in [p.strip() for p in str(notes or "").split(" | ") if p.strip()]:
        m = re.match(r"tier (\d) (\w+) \((.*?); (experimental|non_experimental)\)", part)
        if m:
            atoms.append({"kind": "tier", "tier": int(m.group(1)), "source": m.group(2), "ligand": m.group(3), "strength": m.group(4)})
        elif part.startswith("Km:"):
            mm = re.search(r"Km: (\d+)/(\d+) disease missense (?:3-D )?within (\d+) A of the (.*?) site \(p=([\d.e\-]+)\)", part)
            atoms.append({"kind": "km", "text": part, "near": int(mm.group(1)) if mm else None, "total": int(mm.group(2)) if mm else None,
                          "ligand": mm.group(4) if mm else "", "p": float(mm.group(5)) if mm else None})
        elif part.startswith("pathway:"):
            atoms.append({"kind": "pathway", "text": part[8:].strip()})
        elif part.startswith("transported:"):
            atoms.append({"kind": "transported", "text": part[12:].strip()})
        elif part.startswith("keyword"):
            atoms.append({"kind": "keyword", "text": part})
        elif part.startswith("product:") or "product" in part[:12]:
            atoms.append({"kind": "product", "text": part})
        else:
            atoms.append({"kind": "other", "text": part})
    return atoms


NS_SPECIES = [(r"^UDP-N-acetyl-?(alpha-D-)?glucosamine", "UDP-N-acetylglucosamine"), (r"^UDP-N-acetyl-?(alpha-D-)?galactosamine", "UDP-N-acetylgalactosamine"),
              (r"^UDP-(alpha-D-)?galactose", "UDP-galactose"), (r"^UDP-(alpha-D-)?glucuronate|^UDP-alpha-D-glucuronate", "UDP-glucuronate"), (r"^UDP-(alpha-D-)?glucose", "UDP-glucose"),
              (r"^GDP-(beta-L-)?fucose", "GDP-L-fucose"), (r"^GDP-(alpha-D-)?mannose", "GDP-mannose"), (r"^CMP-N-acetyl-?(beta-)?neuraminate", "CMP-N-acetylneuraminate"),
              (r"^CDP-(L-)?ribitol", "CDP-L-ribitol"), (r"^UDP-(alpha-D-)?xylose", "UDP-xylose")]


def nucleotide_sugar_species(ligand: str) -> str | None:
    for rx, sp in NS_SPECIES:
        if re.search(rx, ligand or "", re.I):
            return sp
    return None


def ligand_species(text: str) -> str | None:
    for rx, sp in LIGAND_SPECIES:
        if re.search(rx, text or "", re.I):
            return sp
    return None


# ----------------------------------------------------------------------------------------------------------------------------
# Resources
# ----------------------------------------------------------------------------------------------------------------------------
class Resources:
    def __init__(self, root: Path, model_path: Path | None = None):
        from layout import Layout
        lay = Layout(root)
        self.lay = lay
        sr = lay.root
        self.sr = sr
        self.hits = pd.read_csv(lay.hits).fillna("")
        self.lib = pd.read_csv(lay.shared / "library_v2/L_nutr.csv")
        eq = pd.read_csv(lay.shared / "library_v2/equivalence.csv")
        self.canon = dict(zip(eq["intervention_id"], eq["group_id"]))
        self.members = defaultdict(list)
        for i in self.lib["intervention_id"]:
            self.members[self.canon.get(i, i)].append(i)
        self.lib_by_id = self.lib.set_index("intervention_id")
        lm = pd.read_csv(lay.library_map).fillna("")
        self.exch = {}
        for _, r in lm.iterrows():
            if r["exchange_species"]:
                self.exch[r["intervention_id"]] = r["exchange_species"]
        comp = pd.read_csv(lay.cof / "results/score_components.csv.gz")
        comp["cid"] = comp["intervention_id"].map(lambda i: self.canon.get(i, i))
        self.notes = {}
        for (g, c), sub in comp.groupby(["gene", "cid"]):
            self.notes[(g, c)] = str(sub.sort_values("score", ascending=False).iloc[0]["notes"])
        self.rescue = pd.read_csv(lay.shared / "cdg_gene_rescue_map.csv").drop_duplicates("gene").set_index("gene")
        self.partic = pd.read_csv(lay.cof / "results/stage1/reaction_participants.csv.gz")
        self.km = pd.read_csv(lay.cof / "results/stage1/km_binding.csv")
        self.safety = pd.read_csv(lay.cof / "results/stage1/safety_flags.csv")
        self.model = G.Model(model_path or lay.model, lay.gene_ids)
        self.byname = defaultdict(list)
        for sid, s in self.model.species.items():
            self.byname[s["name"]].append(sid)
        self.gene_rx = defaultdict(list)
        for rid, r in self.model.reactions.items():
            for g in r["genes"]:
                self.gene_rx[g].append(rid)
        cdg = set(self.hits["gene"])
        self.cdg_genes = cdg
        # full evidence notes of the flux-model hits: restored objectives and the uptake route
        self.flux = {}
        if lay.flux_hits.exists():
            for _, r in pd.read_csv(lay.flux_hits).iterrows():
                note = str(r["evidence_note"])
                m = re.search(r"restored fraction per objective: (.*?);\s*(?:true bypass|end-product|$)", note + ";")
                restored = []
                if m:
                    for part in m.group(1).split(";"):
                        if ":" in part:
                            oid, v = part.rsplit(":", 1)
                            try:
                                if float(v) >= 0.5:
                                    restored.append(oid.strip())
                            except ValueError:
                                pass
                up = re.search(r"uptake route (\w+)", note)
                ids = str(r["intervention_id"]).split(";")           # an equivalence group (galactose, fucose) carries all member ids joined by ";"
                cid = next((self.canon.get(i, i) for i in ids if i in self.lib_by_id.index), ids[0])
                self.flux[(r["gene"], cid)] = {"restored": restored, "uptake": up.group(1) if up else "", "true_bypass": "true bypass" in note,
                                                                                              "n_blocked": int(re.search(r"(\d+) blocked", note).group(1)) if re.search(r"(\d+) blocked", note) else None}
        # objectives lost under a strict knockout in the metabolic screen (88 general objectives; blocked = at most 5 percent of wild type)
        self.blocked = {}
        self.objective_species = {}
        obj_csv, ratio_csv = lay.inputs / "objectives.csv", lay.inputs / "objective_gene_ratio.csv"
        if obj_csv.exists() and ratio_csv.exists():
            for _, r in pd.read_csv(obj_csv).iterrows():
                if r["species_id"] in self.model.species:
                    self.objective_species[r["objective"]] = r["species_id"]
            ens2sym = {k[2:] if k.startswith("G_") else k: v for k, v in self.model.gene_symbol.items()}
            for _, r in pd.read_csv(ratio_csv).iterrows():
                s_ = ens2sym.get(r["ensembl"])
                if s_ and float(r["ratio_of_wild_type"]) <= 0.05:
                    self.blocked.setdefault(s_, []).append(r["objective"])

    # ---- items -------------------------------------------------------------------------------------------------------------
    def item_name(self, canon_id: str) -> str:
        """Representative name of an equivalence group: the shortest name among its members (galactose, not aldehydo-D-galactose)."""
        names = []
        for mem in self.members.get(canon_id, [canon_id]):
            if mem in self.lib_by_id.index:
                n = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", str(self.lib_by_id.loc[mem, "name"]))).strip()
                names.append((len(n), int(mem.split(":")[1]), n))
        return sorted(names)[0][2] if names else canon_id

    def item_names_all(self, canon_id: str) -> list[str]:
        out = []
        for mem in self.members.get(canon_id, [canon_id]):
            if mem in self.lib_by_id.index:
                n = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", str(self.lib_by_id.loc[mem, "name"]))).strip()
                if n not in out:
                    out.append(n)
        return out

    def item_species(self, canon_id: str):
        """(exchange species id, species name) of an item through any member of its equivalence group, or (None, None)."""
        for mem in self.members.get(canon_id, [canon_id]):
            if mem in self.exch:
                sid = self.exch[mem]
                if sid in self.model.species:
                    return sid, self.model.sname(sid)
        return None, None

    def families_of(self, canon_id: str) -> str:
        fs = []
        for mem in self.members.get(canon_id, [canon_id]):
            if mem in self.lib_by_id.index:
                fs.append(str(self.lib_by_id.loc[mem, "families"]))
        return ";".join(f for f in fs if f and f != "nan")

    # ---- gene reaction context ---------------------------------------------------------------------------------------------
    def gene_context(self, gene: str) -> dict:
        M = self.model
        rxs = []
        for rid in self.gene_rx.get(gene, []):
            r = M.reactions[rid]
            if M.is_exchange(rid):
                continue
            subs = [(s, M.sname(s)) for s, _ in r["subs"] if s in M.species]
            prods = [(s, M.sname(s)) for s, _ in r["prods"] if s in M.species]
            transport = bool({n for _, n in subs} & {n for _, n in prods})
            keep = lambda lst: [(s, n) for s, n in lst if n not in G.CURRENCY and not G.is_nucleotide(n) or NUC_SUGAR_PREFIX.match(n)]  # noqa: E731
            rxs.append({"id": rid, "name": r["name"], "subs": keep(subs), "prods": keep(prods), "transport": transport, "genes": r["genes"], "reversible": r["lb"] < 0 < r["ub"],
                        "all_subs": [n for _, n in subs], "all_prods": [n for _, n in prods]})
        return {"reactions": rxs, "in_model": bool(rxs), "blocked": sorted(set(self.blocked.get(gene, [])))}


DISPLAY = {"manganese atom": "manganese", "zinc atom": "zinc", "copper atom": "copper", "cobalt atom": "cobalt", "nickel atom": "nickel", "selenium atom": "selenium",
           "calcium atom": "calcium", "potassium atom": "potassium", "magnesium(2+)": "magnesium", "Fe2+": "iron (Fe2+)", "alpha-tocopherol": "vitamin E (alpha-tocopherol)",
           "vitamin D3": "vitamin D3 (cholecalciferol)", "thiamin": "thiamine (vitamin B1)", "riboflavin": "riboflavin (vitamin B2)", "pyridoxine": "pyridoxine (vitamin B6)"}


def display_name(name: str) -> str:
    return DISPLAY.get(name, name)


def pathway_short(cat: str) -> str:
    c = str(cat).split("|")[0].strip()
    c = re.sub(r"^[0-9.]+\s*", "", c)
    c = re.sub(r"^Disorders of ", "", c)
    c = c.split(" including ")[0]
    c = re.sub("glycosaminoglycan", "GAG", c, flags=re.I)
    c = re.sub("glycosylphosphatidylinositol", "GPI anchor", c, flags=re.I)
    return c[:1].upper() + c[1:] if c else "glycosylation"


def short(name: str, n: int = 34) -> str:
    name = re.sub(r"\s+", " ", name)
    return name if len(name) <= n else name[: n - 1].rstrip() + "…"


def tidy_species(name: str) -> str:
    """Readable species name for a map node."""
    rep = {"alpha-D-": "", "beta-D-": "", "D-": "", "L-": "", "N-acetylglucosamine": "GlcNAc", "N-acetylmannosamine": "ManNAc", "N-acetylneuraminate": "Neu5Ac",
           "N-acetylgalactosamine": "GalNAc", "CMP-N-acetylneuraminate": "CMP-Neu5Ac", "UDP-N-acetylglucosamine": "UDP-GlcNAc", "UDP-N-acetylgalactosamine": "UDP-GalNAc",
           "UDP-N-acetyl-D-glucosamine": "UDP-GlcNAc", "UDP-N-acetyl-D-galactosamine": "UDP-GalNAc", "UDP-glucuronate": "UDP-GlcA", "glucuronate": "GlcA",
           "-phosphate": "-P", "-phosphoglucosamine": "-GlcN", "pyridoxal-phosphate": "PLP (active vitamin B6)", "thiamin-PP": "thiamine diphosphate"}
    out = name
    for k, v in rep.items():
        if k in ("-phosphate", "alpha-D-", "beta-D-", "D-", "L-"):
            continue
        out = out.replace(k, v)
    out = re.sub(r"^(alpha|beta)-D-", "", out)
    out = out.replace("-phosphate", "-P").replace("phosphate", "P")
    if len(out) > 16:      # give the label wrapper a break point inside long compound names
        out = re.sub(r"(?<=[a-z])(ceramide|sphingosine|glycan|protein|glycerol)\b", r"-\1", out)
    return out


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
