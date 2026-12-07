#!/usr/bin/env python3
"""The one place a candidate can be removed, lowered or marked, and the record of what each rule did.

In version 6 a candidate reached a gene's list by surviving a chain of filters scattered through five engines, a grouping module, a curation module and the table builder.
A filter that removed a pair left nothing behind, so a filter written to remove a wrong pair also removed defensible ones, and nobody could see it happen.
Measured on the metabolic method alone, 231 rows for CDG genes disappeared between version 4 and version 6, of which roughly 100 were genuinely harmful or artefacts and the rest were not.

Every rule now lives here, says which of three things it does, and writes down what it did:

- **removes**: giving this would do harm, or the reasoning behind it is a known artefact, or nobody can obtain the thing. The candidate leaves the lists and goes on the record of what was removed and why.
- **lowers**: there is a reason to think less of this lead. It stays, one grade down, with the reason beside it.
- **marks**: something a reader should know. Nothing changes but what is shown.

A rule that was written after seeing a known treatment says so, because a rule written to produce an answer cannot also be evidence that the method found it.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import lru_cache

from . import curation, library, paths

REMOVES, LOWERS, MARKS = "removes", "lowers", "marks"
BOTH_TRACKS = "both"


@dataclass(frozen=True)
class Rule:
    id: str
    does: str                      # removes, lowers or marks
    track: str                     # drug, nutrient or both
    name: str                      # what it is, in a few words
    because: str                   # why it exists, in plain words
    from_a_known_answer: bool = False     # written after seeing a treatment that is already known to work


@dataclass(frozen=True)
class Decision:
    rule: Rule
    says: str                      # what fired, for this candidate, in plain words


RULES: tuple[Rule, ...] = (
    # removes: harm
    Rule("harm.chemotherapy", REMOVES, library.DRUG, "chemotherapy that kills dividing cells",
         "An alkylating agent, an antimetabolite, an anthracycline, a vinca alkaloid or a taxane is not a hypothesis for a child with a disease of every organ."),
    Rule("harm.makes_the_block_worse", REMOVES, BOTH_TRACKS, "would deepen the very block the patient has",
         "Some compounds act on the step just before or just after the broken one, so giving them would make the shortage worse rather than better.", True),
    Rule("harm.lowers_inositol_for_a_gpi_gene", REMOVES, BOTH_TRACKS, "lowers the inositol a GPI anchor needs",
         "Building a GPI anchor needs myo-inositol, and lithium lowers it.", True),
    Rule("harm.blocks_a_pathway_the_gene_is_not_in", REMOVES, library.DRUG, "blocks glucosylceramide synthesis for a protein glycosylation gene",
         "Blocking the making of glucosylceramide does nothing for an enzyme that puts sugars on proteins.", True),
    Rule("harm.already_tried_or_to_be_avoided", REMOVES, BOTH_TRACKS, "recorded as tried without benefit, harmful, or to be avoided",
         "Someone has already given this to someone with this gene broken, or has given a documented reason not to. Proposing it again would waste a bench and could do harm."),
    # removes: a known artefact of the reasoning
    Rule("artefact.leaving_group", REMOVES, BOTH_TRACKS, "a leaving group or a waste product",
         "What an enzyme throws off is never what a blocked enzyme is short of. An audit found acetate proposed for 23 genes this way.", True),
    Rule("artefact.product_of_a_degrading_enzyme", REMOVES, BOTH_TRACKS, "the product of an enzyme that breaks its substrate down",
         "When the broken enzyme breaks something down, the patient has too much substrate, not too little product.", True),
    Rule("artefact.borrowed_record", REMOVES, library.DRUG, "a record that belongs to a different drug",
         "A catalogue entry known only by its skeleton sometimes carries another approved drug's identifier. None of that drug's records are its own: cytidine is not cytarabine.", True),
    # removes: nobody can obtain it
    Rule("unobtainable.withdrawn", REMOVES, library.DRUG, "withdrawn from the market",
         "A product that is no longer sold cannot be obtained, so it cannot be taken to a bench or to a patient, whatever its mechanism suggests."),
    Rule("unobtainable.not_a_human_medicine", REMOVES, library.DRUG, "a medicine for animals, a pesticide or a laboratory reagent",
         "It is in the catalogue because it is a chemical, not because anyone can be given it."),
    Rule("unobtainable.not_a_supplement", REMOVES, library.NUTRIENT, "not something anyone takes as a supplement",
         "Water, ATP and the like are in the catalogue of metabolites but are not supplements."),
    # lowers
    Rule("caution.targeted_cancer_medicine", LOWERS, library.DRUG, "a targeted cancer medicine or one that damps the immune system",
         "Not chemotherapy, and sometimes a reasonable hypothesis, but a serious medicine with serious effects. Version 6 removed this whole class, which also removed the only suppressor lead it had."),
    Rule("caution.hormone", LOWERS, library.DRUG, "acts on growth, puberty or the stress response",
         "A thyroid hormone or a corticosteroid is an ordinary medicine, but giving one to a growing child is a decision, not a detail. Version 6 removed all 112 such entries."),
    Rule("caution.for_the_skin_only", LOWERS, library.DRUG, "no route recorded other than onto the skin",
         "Something put on the skin does not reach a pathway anywhere else."),
    Rule("caution.identity_from_a_structure_catalogue", LOWERS, library.DRUG, "identity comes from a structure catalogue, not an approval record",
         "The entry matches an approved drug by its skeleton and has no approval record of its own. Version 6 removed these, which took out mannose for MPI and galactose for GALE among 27 others; several of them belong on the nutrient track instead."),
    Rule("caution.builds_rather_than_breaks_down", LOWERS, library.DRUG, "lowering a supply to a gene that builds rather than breaks down",
         "Lowering what flows into a blocked step helps when the patient is accumulating something. When the broken enzyme is building something, lowering its supply makes the shortage worse. "
         "Measured on the answer keys: 9 of 297 such leads were right for a gene that breaks something down, and 0 of 109 for a gene that builds.", True),
    Rule("caution.metal_held_in_the_fold", LOWERS, library.NUTRIENT, "a metal held in the fold of the protein",
         "A metal bound tightly in the shape of a protein is not one a supplement can exchange.", True),
    # marks
    Rule("note.nutrient_hazard", MARKS, library.NUTRIENT, "too much of it does harm",
         "Several nutrients are harmful in excess, and a reader looking at a lead should see that beside it."),
    Rule("note.also_a_nutrient", MARKS, library.DRUG, "this is also on the nutrient list",
         "Something that can be eaten belongs on the nutrient track, so a reader is pointed there rather than offered the same thing twice."),
)

BY_ID = {rule.id: rule for rule in RULES}


def _avoid_rows() -> list[dict]:
    with open(paths.CDG_EVIDENCE / "tried_or_avoid.csv", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


@lru_cache(maxsize=1)
def _avoid_pairs() -> dict[tuple[str, str], tuple[str, str]]:
    """Gene and item pairs recorded as tried without benefit, harmful, or to be avoided, by item key.

    A record names what somebody actually gave, which is not always one catalogue entry.
    It may name the entry; or the thing under another name, which the base name catches, so a record about magnesium reaches magnesium acetate;
    or a whole class, such as the bisphosphonates, which `curation.CLASS_TERMS` spells out. All three are matched, because a safeguard that
    reaches only the exact entry somebody happened to write down is not a safeguard.
    """
    keys = dict(library.key_of_entry(library.DRUG))
    keys.update(library.key_of_entry(library.NUTRIENT))
    by_base: dict[str, set[str]] = {}
    all_items: dict[str, library.Item] = {}
    for track in (library.DRUG, library.NUTRIENT):
        for key, item in library.items(track).items():
            all_items[key] = item
            by_base.setdefault(library.base_name(item.name), set()).add(key)

    out: dict[tuple[str, str], tuple[str, str]] = {}
    for row in _avoid_rows():
        gene, told, reason = row["gene"], row["intervention"], row["reason_type"]
        matched: set[str] = set()
        key = keys.get(row["library_id"])
        if key:
            matched.add(key)
        matched |= by_base.get(library.base_name(told), set())
        pattern = curation.CLASS_TERMS.get(told.strip().lower())
        if pattern is not None:
            matched |= {k for k, item in all_items.items() if pattern.search(item.name)}
        for key in matched:
            out[(gene, key)] = (reason, told)
    return out


def avoid_without_an_item() -> list[dict]:
    """Records of what was tried that no catalogue entry answers to: a gene therapy, an antibody, a diet, a route.

    No method can propose one of these, so no rule needs to remove it, but a reader looking at the gene should still see it.
    """
    pairs = _avoid_pairs()
    return [row for row in _avoid_rows() if not any(gene == row["gene"] and told == row["intervention"] for (gene, _key), (_reason, told) in pairs.items())]


def judge(gene: str, item: library.Item, *, because: str = "", builds_rather_than_breaks_down: bool = False, lowers_a_supply: bool = False,
          supplies_a_product: bool = False, metal_element: str = "", chebi_ids: frozenset[str] = frozenset()) -> list[Decision]:
    """Every rule that has something to say about offering this item for this gene.

    The caller passes what only it knows about the reasoning behind the candidate: the sentence the method would show for it, whether the lead works by lowering a supply,
    whether it works by giving a product, and which metabolite it is. A rule about leaving groups, about building rather than breaking down, or about deepening the block
    can then be applied to the right kind of lead, and to what the lead actually claims rather than only to the name of the thing.

    The sentence matters: a drug that blocks the enzyme just before the broken one rarely says so in its name. Dutasteride does not contain the word "steroid".
    """
    found: list[Decision] = []
    name = item.name
    claim = f"{name} {because}".strip()

    def fire(rule_id: str, says: str) -> None:
        found.append(Decision(BY_ID[rule_id], says))

    if item.track == library.DRUG:
        if curation.has_atc(item.atc_codes, curation.CYTOTOXIC_ATC) or curation.CYTOTOXIC_NAMES.search(name):
            fire("harm.chemotherapy", f"{name} is chemotherapy that kills dividing cells")
        if item.withdrawn:
            fire("unobtainable.withdrawn", f"{name} has been withdrawn from the market")
        if curation.NOT_A_HUMAN_MEDICINE.search(name):
            fire("unobtainable.not_a_human_medicine", f"{name} is not a human medicine")
        if item.borrows_an_identifier:
            fire("artefact.borrowed_record", f"{name} carries another approved drug's catalogue identifier, so none of that drug's records are its own")
        if curation.has_atc(item.atc_codes, curation.TARGETED_CANCER_ATC + curation.IMMUNOSUPPRESSANT_ATC) or curation.IMMUNOSUPPRESSANT_NAMES.search(name):
            fire("caution.targeted_cancer_medicine", f"{name} is a targeted cancer medicine or one that damps the immune system")
        if curation.has_atc(item.atc_codes, curation.HORMONE_ATC) or curation.HORMONE_NAMES.search(name):
            fire("caution.hormone", f"{name} acts on growth, puberty or the stress response")
        if curation.TOPICAL_ONLY.search(name) or (not item.oral and curation.has_atc(item.atc_codes, curation.TOPICAL_ATC)):
            fire("caution.for_the_skin_only", f"{name} has no recorded route other than onto the skin")
        if item.identity_from_structure_only:
            fire("caution.identity_from_a_structure_catalogue", f"{name} is matched to an approved drug by its skeleton and has no approval record of its own")
        if item.key in library.same_item_across_tracks():
            fire("note.also_a_nutrient", f"{name} is also on the list of things that can be eaten")

    if item.track == library.NUTRIENT:
        if curation.NOT_A_SUPPLEMENT.match(name.strip()):
            fire("unobtainable.not_a_supplement", f"{name} is a metabolite that nobody takes as a supplement")
        hazard = curation.nutrient_hazard(name)
        if hazard:
            fire("note.nutrient_hazard", hazard)
        if metal_element and (gene, metal_element) in curation.STRUCTURAL_METAL:
            fire("caution.metal_held_in_the_fold", curation.STRUCTURAL_METAL[(gene, metal_element)])

    sabotage = curation.self_sabotage(gene, claim)
    if sabotage:
        fire("harm.makes_the_block_worse", sabotage)
    if gene in curation.GPI_ANCHOR_GENES and curation.LOWERS_INOSITOL.search(claim):
        fire("harm.lowers_inositol_for_a_gpi_gene", f"{gene} builds a GPI anchor, which needs myo-inositol, and {name} lowers it")
    if gene in curation.PROTEIN_GLYCAN_GENES and curation.BLOCKS_GLUCOSYLCERAMIDE.search(claim):
        fire("harm.blocks_a_pathway_the_gene_is_not_in", f"{gene} puts sugars on proteins, and {name} blocks the making of glucosylceramide instead")
    avoided = _avoid_pairs().get((gene, item.key))
    if avoided:
        fire("harm.already_tried_or_to_be_avoided", f"{avoided[1]} for {gene} is recorded under: {avoided[0]}")

    if supplies_a_product:
        shared = chebi_ids & frozenset(curation.BY_PRODUCTS)
        if shared:
            fire("artefact.leaving_group", "; ".join(sorted(curation.BY_PRODUCTS[c] for c in shared)))
        if gene in curation.DEGRADES_ITS_SUBSTRATE:
            fire("artefact.product_of_a_degrading_enzyme", f"{gene} is {curation.DEGRADES_ITS_SUBSTRATE[gene]}, so the patient has too much substrate rather than too little product")
    if lowers_a_supply and builds_rather_than_breaks_down:
        fire("caution.builds_rather_than_breaks_down", f"{gene} builds rather than breaks down, so lowering what flows into it makes the shortage worse")

    return found


def removed_by(decisions: list[Decision]) -> list[Decision]:
    return [d for d in decisions if d.rule.does == REMOVES]


def lowered_by(decisions: list[Decision]) -> list[Decision]:
    return [d for d in decisions if d.rule.does == LOWERS]


def marked_by(decisions: list[Decision]) -> list[Decision]:
    return [d for d in decisions if d.rule.does == MARKS]


def register_rows() -> list[dict]:
    """The register as a table, which is what `RULES.md` and the public rule table are generated from."""
    return [
        {
            "rule": rule.id,
            "does": rule.does,
            "track": rule.track,
            "name": rule.name,
            "because": rule.because,
            "written_after_seeing_a_known_treatment": "yes" if rule.from_a_known_answer else "no",
        }
        for rule in RULES
    ]
