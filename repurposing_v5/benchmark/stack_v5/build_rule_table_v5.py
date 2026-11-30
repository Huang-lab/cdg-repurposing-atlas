#!/usr/bin/env python3
"""Write `rules_v5.json`, the rule table of version 5 (protocol section 4.3), which is frozen before block D exists.

A rule is an engine layer group (the prefix of the layer names that the engines write), or a kind or component of the cofactor evidence of version 3 split by
metal and organic items.
Each rule has a track (drug or nutrient), a source, how a row is matched to it, a family (supply, reduce, direct, indirect or negative) and a sign.
The family only matters for a rule that is untested, which takes the record of its family, and for the sign: a negative rule puts an item below every unlisted item.
The families were chosen from what each rule claims, before any record was looked at:
- supply: the rule says the item replaces or feeds what the gene lacks (products, cofactors, transported donors, pathway metabolites, flux rescue);
- reduce: the rule says the item lowers a substrate or a competing branch (inhibitors upstream, branch shunts, toxic accumulation levers);
- direct: the rule says the item acts on the gene's own protein (matched stabilisers and chaperones, Km evidence, activators);
- indirect: the rule says the item acts through a partner, a paralog, a cascade or a weak association;
- negative: the rule says the item is harmful or works against the gene.

usage (repository root): repurposing_v5/.venv/bin/python -I repurposing_v5/benchmark/stack_v5/build_rule_table_v5.py
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from io_v5 import write_json  # noqa: E402

# (rule id, source folder under repurposing_v5/methods, layer prefix, family, sign, what it claims)
DRUG_RULES = (
    ("M1_humangem", "metabolic_drug_v5", "M1_humangem", "reduce", 1, "an approved inhibitor of an enzyme upstream of the gene's substrate in the Human-GEM network lowers what piles up"),
    ("M1_reactome", "metabolic_drug_v5", "M1_reactome", "reduce", 1, "an approved inhibitor of an enzyme that shares a small Reactome Metabolism pathway with the gene"),
    ("M2_humangem", "metabolic_drug_v5", "M2_humangem", "reduce", 1, "an approved inhibitor of an enzyme of a competing branch that consumes a shared precursor"),
    ("M3_approved", "metabolic_drug_v5", "M3_approved", "supply", 1, "an approved drug that is the product, cofactor or transported species of the gene's reaction, or a vitamin that the enzyme needs"),
    ("M3_reactome", "metabolic_drug_v5", "M3_reactome", "supply", 1, "an approved small molecule that takes part in a small Reactome pathway of the gene"),
    ("M3_contra", "metabolic_drug_v5", "M3_contra", "negative", -1, "an upstream substrate of a blocked reaction, which accumulates"),
    ("T1a", "target_chaperone_v5", "T1a", "direct", 1, "an approved drug whose mechanism matches the direction of the gene's disease (stabiliser, activator or inhibitor of the gene's own protein)"),
    ("T1c", "target_chaperone_v5", "T1c", "direct", 1, "a reversible binder of the gene's protein from bioactivity records, a chaperone hypothesis"),
    ("T1_mixed", "target_chaperone_v5", "T1_mixed", "direct", 1, "a direct modulator for a gene with mixed or allele-specific mechanism"),
    ("T1_unresolved", "target_chaperone_v5", "T1_unresolved", "direct", 1, "a modulator of a gene whose direction of disease is not resolved"),
    ("T2", "target_chaperone_v5", "T2", "indirect", 1, "a drug that acts on a complex partner of the gene (a paralog gives no activator)"),
    ("T3", "target_chaperone_v5", "T3", "indirect", 1, "a drug that acts on a signed downstream cascade of the gene"),
    ("T1b", "target_chaperone_v5", "T1b", "negative", -1, "a drug that works against the gene's own protein or its obligate partner in a loss-of-function disease"),
    ("S0", "suppressor_drug_v5", "S0", "indirect", 1, "an approved inhibitor of a signed suppressor of the gene"),
    ("S1", "suppressor_drug_v5", "S1", "indirect", 1, "an approved drug that acts on an experimental interaction partner or complex member of the gene"),
    ("S3", "suppressor_drug_v5", "S3", "indirect", 1, "an approved drug that acts on a partner two interaction steps away"),
    ("FA_lever", "flux_v5/flux_accumulation", "FA_lever", "reduce", 1, "an approved inhibitor of a reaction upstream of a metabolite that piles up when the gene is lost (mapped from version 3)"),
)
NUTRIENT_FLUX_RULES = (
    ("FB_full", "flux_v5/flux_bypass", "FB_full", "supply", 1, "a nutrient that restores the whole objective that the gene knockout blocks in the flux model (mapped from version 3)"),
    ("FB_partial", "flux_v5/flux_bypass", "FB_partial", "supply", 1, "a nutrient that restores part of the objective that the gene knockout blocks in the flux model (mapped from version 3)"),
)
# kinds of the evidence tables of version 3: (name, family, sign, claim); the kind is read from the notes of a row of the cofactor table
COFACTOR_KINDS = (
    ("cofactor_comment", "supply", 1, "UniProt names the item as a cofactor of the gene's protein"),
    ("cosubstrate_cofactor", "supply", 1, "the item is a cosubstrate or cofactor of the gene's reaction"),
    ("binding_ligand", "supply", 1, "the item is a binding ligand of the gene's protein"),
    ("transported_substance", "supply", 1, "the item is a substance that the gene's transporter carries"),
    ("precursor_of_transported", "supply", 1, "the item is the precursor of a substance that the gene's transporter carries"),
    ("activity_activator", "direct", 1, "the item activates the gene's enzyme"),
    ("ctd_increase", "indirect", 1, "the Comparative Toxicogenomics Database records that the item raises the gene's expression"),
    ("ctd_decrease", "negative", -1, "the Comparative Toxicogenomics Database records that the item lowers the gene's expression"),
    ("activity_inhibitor", "negative", -1, "the item inhibits the gene's enzyme"),
)
# components of the version 3 cofactor score: (name, family, claim)
COFACTOR_COMPONENTS = (
    ("km", "direct", "disease missense changes lie near the binding site of the item (Km-rescue evidence)"),
    ("pathway", "indirect", "the item is a cofactor of the gene's pathway"),
    ("keyword", "indirect", "UniProt names the item in a keyword of the gene's protein"),
    ("product", "supply", "the item is a product of the gene's reaction"),
    ("substrate", "indirect", "the item is a substrate of the gene's reaction"),
    ("pathway_product", "supply", "the item is a product of a reaction downstream in the gene's pathway"),
    ("transported", "supply", "the item is transported by the gene's protein"),
    ("pathway_substrate", "indirect", "the item is a substrate of a reaction in the gene's pathway"),
)
# strength of the negative evidence of a kind (the lowest score that the version 3 weights give it), used to order negative items
NEGATIVE_STRENGTH = {"ctd_decrease": {"6": 1.0, "7": 0.5}, "activity_inhibitor": {"3": 2.5}}


def build() -> dict:
    rules = []
    for rid, folder, prefix, family, sign, claim in DRUG_RULES:
        rules.append({"id": rid, "track": "drug", "source": folder, "match": {"layer_prefix": prefix}, "family": family, "sign": sign, "claim": claim})
    for rid, folder, prefix, family, sign, claim in NUTRIENT_FLUX_RULES:
        rules.append({"id": rid, "track": "nutrient", "source": folder, "match": {"layer_prefix": prefix}, "family": family, "sign": sign, "claim": claim})
    for metal, tag in ((True, "metal"), (False, "organic")):
        for name, family, sign, claim in COFACTOR_KINDS:
            rules.append({"id": f"CFK_{name}_{tag}", "track": "nutrient", "source": "cofactors_v5", "match": {"kind": name, "is_metal": metal}, "family": family, "sign": sign,
                          "claim": f"{claim} ({'a metal or trace element' if metal else 'an organic item'})"})
        for name, family, claim in COFACTOR_COMPONENTS:
            rules.append({"id": f"CFC_{name}_{tag}", "track": "nutrient", "source": "cofactors_v5", "match": {"component": name, "is_metal": metal}, "family": family, "sign": 1,
                          "claim": f"{claim} ({'a metal or trace element' if metal else 'an organic item'})"})
    ids = [r["id"] for r in rules]
    assert len(ids) == len(set(ids)), "duplicate rule id"
    return {
        "version": 5, "families": ["supply", "reduce", "direct", "indirect", "negative"],
        "shrinkage_pseudo_count": 10, "tested_min_pairs": 20, "tested_min_clusters": 8, "order_weight": 1e-4,
        "negative_strength": NEGATIVE_STRENGTH, "rules": rules,
    }


def main() -> None:
    table = build()
    write_json(HERE / "rules_v5.json", table)
    by_track = {t: sum(1 for r in table["rules"] if r["track"] == t) for t in ("drug", "nutrient")}
    print(by_track, "rules written to", (HERE / "rules_v5.json").name)


if __name__ == "__main__":
    main()
