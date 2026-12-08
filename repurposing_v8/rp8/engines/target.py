#!/usr/bin/env python3
"""Match an approved drug to the protein that is broken, in the direction the disease needs.

A drug is recorded, drug by drug, as acting on a protein: it switches it on, props it up, blocks it, or switches it off. A disease is recorded, gene by gene, as a loss of that protein's
function or a gain of it. Putting the two side by side is the oldest reasoning in repurposing, and the one with the best record in earlier versions of this work: in version 6 it had the highest
share of known treatments among its leads of any method (14.3%), and it also reached the fewest genes, because most proteins have no approved drug acting on them at all.

**Direction is judged, and a drug that works the wrong way is not a lead.** A drug that blocks a protein whose function is already lost is not a treatment, so a loss of function is matched with a drug
that raises or stabilises the protein, and a gain of function with a drug that lowers it. Where the record of a gene says the direction depends on the variant, a drug that acts either way is offered,
as the last grade, because it fits some patients and not others. Where the direction is not recorded the method says nothing.

**An action is read as the whole of what ChEMBL wrote.** `INVERSE AGONIST` is never read as `AGONIST`, because the action is one recorded token and is compared as one. Records of an entry that only
borrows another approved drug's identifier are not its own and are left out, which is the fault version 5 had with stereoisomers that carried a neighbour's mechanism. Both are in `pharmacology.py`.

**Why an activator does not travel to a relative.** A drug that raises a protein usually does so at a site that is particular to it, so the activator of one subunit or one paralog says nothing about another:
version 5 gave carglumic acid, which raises CPS1 through the site that binds N-acetylglutamate, to CAD, which shares a domain with CPS1 and has no such site. So for a loss of function the drug may act on a
partner in the same complex but not on a paralog, and for a gain of function, where a blocker of a close relative often blocks the gene's own protein too, both a partner and a paralog count.

**Signed neighbours.** A gene that the curated pathway records switch another protein on or off changes that protein when it is lost or overactive, and a drug on that protein can undo the change.
The change in the neighbour is the sign of the edge, flipped for a loss and kept for a gain, and the drug that is wanted is the one that does the opposite. Only edges curated at a standard of two or more
sources are used, and a neighbour that more than thirty proteins act on, or a driver that acts on more than thirty, is a hub, which says nothing about any one of them.

| Grade | The drug |
| --- | --- |
| `M1` | acts on the gene's own protein in the direction the disease needs, where the direction is recorded |
| `M2` | acts, in the direction the disease needs, on a protein that is a partner in the same complex, or for a gain of function a close relative |
| `M3` | acts on a protein that the gene's protein is recorded to switch on or off, or for a gain of function on one that drives the gene, in the direction that undoes the change |
| `M4` | acts on the gene's own protein, in either direction, where the record says the direction depends on the variant |
"""
from __future__ import annotations

from functools import lru_cache

from .. import library, pharmacology as pharm, relations, resources
from ..candidates import Candidate

METHOD = "target"
# This method says something about genes of every disease, not only about the 198, so it can be put to the benchmark.
CAN_BE_TESTED = True
INPUT_RESOURCES = (resources.CHEMBL, resources.OMNIPATH, resources.COMPLEX_PORTAL, resources.HGNC, resources.UNIPROT, resources.HUMAN_GEM)
LEARNED_ON = "nothing: no parameter was fitted; the direction of each gene was read from UniProt and the action of each drug from ChEMBL"

GRADES = ("M1", "M2", "M3", "M4")
MEANING = {
    "M1": "acts on the gene's own protein in the direction the disease needs",
    "M2": "acts, in the direction the disease needs, on a partner in the same complex, or for a gain of function on a close relative",
    "M3": "acts on a protein that the gene's protein switches on or off, or for a gain of function drives, in the direction that undoes the change",
    "M4": "acts on the gene's own protein, either way, where the direction depends on the variant",
}
CANNOT = ("this cannot help when the protein is missing altogether, it depends on the recorded direction of the disease being right for the patient's variant, "
          "and a drug that acts on a protein in a cell type or at a dose that is not the one the disease needs does nothing")

# The closest two relatives get: the backup grades of `relations.py` that say the other protein can do the same job, in whole or in part.
CLOSE_RELATIVE_GRADES = ("P1", "P2")


def _wanted(direction: str) -> str:
    """What the disease needs of a drug on the gene's own protein: more of it for a loss of function, less of it for a gain."""
    return "raises" if direction == "LoF" else "lowers"


def for_gene(gene: str) -> list[Candidate]:
    direction = pharm.directions().get(gene)
    if direction not in pharm.DIRECTIONS:
        return []
    records = pharm.records()
    found: dict[str, Candidate] = {}

    def offer(candidate: Candidate) -> None:
        held = found.get(candidate.item)
        if held is None or (GRADES.index(candidate.grade), -candidate.strength) < (GRADES.index(held.grade), -held.strength):
            found[candidate.item] = candidate

    wanted_here = _wanted(direction)
    for record in records.get(gene, ()):
        if direction == "mixed":
            offer(Candidate(
                gene=gene, track=library.DRUG, item=record.item, method=METHOD, grade="M4",
                because=f"{pharm.name(record.item)} is recorded as acting on {gene} itself ({record.note}), and the record of {gene} says its direction depends on the variant, so this fits some patients and not others",
                strength=pharm.drug_strength(record),
            ))
        elif getattr(record, wanted_here):
            why = "the disease is a loss of the protein's function and the drug raises or props it up" if direction == "LoF" else "the disease is a gain of the protein's function and the drug lowers it"
            offer(Candidate(
                gene=gene, track=library.DRUG, item=record.item, method=METHOD, grade="M1",
                because=f"{pharm.name(record.item)} is recorded as acting on {gene} itself ({record.note}); {why}",
                strength=pharm.drug_strength(record),
            ))
    if direction == "mixed":
        return list(found.values())
    # A drug recorded as acting on the gene's own protein the wrong way round would make the disease worse, so it is not offered through a partner or a neighbour either.
    worse = {r.item for r in records.get(gene, ()) if not getattr(r, wanted_here)}

    # A partner in the same complex, and for a gain of function a close relative.
    partners = {p: "is in the same complex as" for p in relations.complex_partners_of(gene)}
    if direction == "GoF":
        for backup in relations.backups_for(gene):
            if backup.grade in CLOSE_RELATIVE_GRADES:
                partners.setdefault(backup.backup, "is a close relative of")
    for partner, how in sorted(partners.items()):
        for record in records.get(partner, ()):
            if getattr(record, wanted_here) and record.item not in worse:
                offer(Candidate(
                    gene=gene, track=library.DRUG, item=record.item, method=METHOD, grade="M2",
                    because=f"{pharm.name(record.item)} is recorded as acting on {partner} ({record.note}), which {how} {gene}, and the drug acts the way the disease needs",
                    strength=pharm.drug_strength(record), via=partner,
                ))

    # A protein the gene's protein switches on or off, and for a gain of function a protein that drives it.
    acts_on, acted_on_by = pharm.signed_edges()
    for neighbour, sign, effort in acts_on.get(gene, ()):
        if len(acted_on_by.get(neighbour, ())) > pharm.MAX_DEGREE:
            continue
        change = sign * (1 if direction == "GoF" else -1)            # how the neighbour moves when this gene is lost or overactive
        for record in records.get(neighbour, ()):
            if (record.lowers if change > 0 else record.raises) and record.item not in worse:
                moves = "up" if change > 0 else "down"
                offer(Candidate(
                    gene=gene, track=library.DRUG, item=record.item, method=METHOD, grade="M3",
                    because=(f"{gene} {'switches on' if sign > 0 else 'switches off'} {neighbour} in the curated pathway, so {neighbour} moves {moves} when {gene} is {'lost' if direction == 'LoF' else 'overactive'}, "
                             f"and {pharm.name(record.item)} is recorded as {pharm.acting(record)} {neighbour} ({record.note})"),
                    strength=pharm.drug_strength(record, min(1.0, effort / 5.0)), via=neighbour,
                ))
    if direction == "GoF":
        for driver, sign, effort in acted_on_by.get(gene, ()):
            if len(acts_on.get(driver, ())) > pharm.MAX_DEGREE:
                continue
            for record in records.get(driver, ()):
                if (record.lowers if sign > 0 else record.raises) and record.item not in worse:
                    offer(Candidate(
                        gene=gene, track=library.DRUG, item=record.item, method=METHOD, grade="M3",
                        because=(f"{driver} {'switches on' if sign > 0 else 'switches off'} {gene} in the curated pathway, so {pharm.name(record.item)}, "
                                 f"which is recorded as {pharm.acting(record)} {driver} ({record.note}), turns {gene} down"),
                        strength=pharm.drug_strength(record, min(1.0, effort / 5.0)), via=driver,
                    ))
    return list(found.values())


def for_all(genes: list[str]) -> list[Candidate]:
    return [candidate for gene in genes for candidate in for_gene(gene)]


def _could_have_a_lead() -> list[str]:
    """The genes worth asking: a direction is recorded, and the gene or a neighbour it can reason through has a drug recorded on it at all, whatever the drug does."""
    with_a_drug = frozenset(pharm.records())
    acts_on, acted_on_by = pharm.signed_edges()
    out = []
    for gene, direction in sorted(pharm.directions().items()):
        if direction not in pharm.DIRECTIONS:
            continue
        if gene in with_a_drug or (direction != "mixed" and (
            relations.complex_partners_of(gene) & with_a_drug
            or any(n in with_a_drug for n, _s, _e in acts_on.get(gene, ()))
            or (direction == "GoF" and (any(d in with_a_drug for d, _s, _e in acted_on_by.get(gene, ())) or any(b.backup in with_a_drug for b in relations.backups_for(gene))))
        )):
            out.append(gene)
    return out


@lru_cache(maxsize=1)
def reachable_genes() -> frozenset[str]:
    """Genes this method has a lead for: a direction is recorded, and the gene or a neighbour it can reason through has a drug acting on it the way the disease needs.

    A gene whose only drugs push it the wrong way is not reached, because the method has nothing to offer for it; the register's safeguard about drugs that would make a disease worse is where those are said.
    """
    return frozenset(gene for gene in _could_have_a_lead() if for_gene(gene))
