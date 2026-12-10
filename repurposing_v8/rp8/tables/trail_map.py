#!/usr/bin/env python3
"""The map behind a lead of a method that reads the metabolic model: the chemistry it walks through, drawn as boxes and arrows.

Five methods and a part of three more reason by walking through Human-GEM, the model of every chemical reaction that human cells are known to run: a drug that blocks an enzyme which feeds the gene's own,
a nutrient that raises the sugar a transferase uses, a compound that looks like what an enzyme makes, a stand-in enzyme that runs the same reaction. The steps of a trail say each of these in words and cite the reaction
of the model by its identifier. A reader who wants to see the chemistry, and not read about it, needs the same walk drawn: which compounds, which enzymes, which way the arrows go.

**A map is a lane.** It is one row of boxes with an arrow between every two, read from one end to the other. A box is a compound, an enzyme, a reaction, or the protein of the gene itself (an enzyme, or a transporter), which is the one box every
map has. An arrow is a reaction of the model, with the genes that can run it written on it, or it is a link that the method states and that no reaction records (a drug blocks an enzyme, a nutrient raises a donor,
a compound looks like another). The lead's own item, the drug or the nutrient, is not a box of the lane: it joins one end of it, on the side the walk reaches it from, by an arrow of its own. So that a map is the
same for every drug that blocks the same enzyme, the item is not part of it, and the page draws the item from the lead.

**A map is held to the trail.** It is made by the builder of the method from the same walk as the steps, and `check` holds it to them: every reaction on an arrow is a record of Human-GEM that a step of the reason
cites, there is at least one such arrow, and the protein of the gene is a box and is named as the lead's gene. A map that shows a reaction no step cites, or a gene that is not the lead's, is a fault of the build and
`CannotTrace` is raised, as for a trail.

**What a map leaves out.** The compounds that nearly every reaction uses (water, protons, ATP and the other cofactors, `engines.upstream.CURRENCY`) are not drawn, because a reader looking for the walk would find it among them nowhere;
a reaction is drawn with the other compounds it takes and makes, up to two on each side, or by the name the model gives it where the compounds would say nothing or are too long for a box (see `what_it_does`),
and a reaction that more than three genes can run is drawn with three of its genes and how many more there are. The parts of the cell that the model keeps apart (the cytosol, the Golgi apparatus) are not drawn.
The map says nothing the steps do not: it is the same records, laid out.

**The table.** A map is published once, whatever number of leads share it (`metabolic_maps`), and each reason that has one names it (`lead_trails.map`). A map has no number of its own: its name is a short digest of
what it draws, so two leads that draw the same map name the same one and a map that changes is a different map.
"""
from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass, field

from .. import humangem
from ..engines.upstream import CURRENCY

# What a box is.
COMPOUND, ENZYME, THE_GENES_PROTEIN, REACTION = "compound", "enzyme", "protein of this gene", "reaction"
BOXES = (COMPOUND, ENZYME, THE_GENES_PROTEIN, REACTION)
# What an arrow is: a reaction of the model, the reaction that the model cannot run without the gene (drawn stopped), a drug that blocks an enzyme, or a link the method states that no reaction records.
REACTION_ARROW, STOPPED, BLOCKS, LINK = "reaction", "stopped reaction", "blocks", "link"
ARROWS = (REACTION_ARROW, STOPPED, BLOCKS, LINK)
LEFT, RIGHT = "left", "right"

# The central metabolites in `CURRENCY` (an amino acid, a sugar, an acid of the cycle) say something about a reaction where nothing else is left to say, which the cofactors do not.
CENTRAL = frozenset({"glutamate", "glutamine", "AKG", "pyruvate", "lactate", "glucose", "HCO3-", "acetyl-CoA"})

# The most genes written on an arrow, and the most compounds on a side of a reaction box.
MOST_GENES, MOST_COMPOUNDS = 3, 2
# The most letters of what a reaction takes and makes that a box holds before the reaction is drawn by its name.
MOST_LETTERS = 70
# The model labels a few genes (95 of its 2,978) by an Ensembl number that no symbol of the gene table answers to, and a number is not a name that a reader reads: it is counted and not written.
NO_SYMBOL = re.compile(r"ENSG\d+")

# What a reader is told about a map, in the words of the page.
HEADING = "The chemistry, drawn from Human-GEM"
ABOUT = (
    "Each box is something that the model of the cell's chemistry holds: a compound, an enzyme, or a reaction. "
    "Each arrow is a reaction that the model records, with the genes that can run it written on it (where it says all of, the genes are parts of one complex and every one is needed), or, drawn dashed, a link that the method states and that no reaction records. "
    "The protein of this gene is in orange."
)
STOPPED_WORDS = "A crossed arrow is a reaction that the model cannot run without this gene."
RECORDS_HEADING = "The records behind the chemistry"
LABEL = "A map of the chemistry that the steps under it write out in words"
THE_ITEM = {"drug": "the drug", "nutrient": "the nutrient"}

PIECES = ("item", "box", "arrow")
COLUMNS = ("map", "order", "piece", "kind", "text", "note", "points", "record")


def plain(name: str) -> str:
    """A name from the model as a reader reads it: the model writes a space as an underscore in a few names (a protein with a lipid anchor, say), and a reader reads a space."""
    return name.replace("_", " ").strip()


@dataclass(frozen=True)
class Box:
    kind: str
    text: str
    note: str = ""              # what the box is, in a few words, under its name

    def __post_init__(self) -> None:
        if self.kind not in BOXES:
            raise ValueError(f"{self.kind!r} is not a kind of box")
        if not self.text.strip():
            raise ValueError("a box has no name")


@dataclass(frozen=True)
class Arrow:
    kind: str
    text: str = ""              # the genes that can run the reaction, or the words of a link
    points: str = RIGHT         # `right`: from the box on the left to the box on the right
    record: str = ""            # the identifier of the reaction in Human-GEM, as the step that cites it writes it

    def __post_init__(self) -> None:
        if self.kind not in ARROWS:
            raise ValueError(f"{self.kind!r} is not a kind of arrow")
        if self.points not in (LEFT, RIGHT):
            raise ValueError(f"an arrow points left or right, not {self.points!r}")
        if (self.kind in (REACTION_ARROW, STOPPED)) != bool(self.record):
            raise ValueError("an arrow is a reaction exactly where it names the reaction")
        if self.kind == LINK and not self.text:
            raise ValueError("a link says what it is")


@dataclass(frozen=True)
class Map:
    """One lane of boxes and arrows, and how the lead's own item joins it."""

    side: str                       # which end of the lane the item joins: `left` is the first box, `right` the last
    joins: Arrow                    # how it joins that box: a link or a blocking, and in what words. The arrow goes from the item into the lane
    boxes: tuple[Box, ...]
    arrows: tuple[Arrow, ...] = field(default=())

    def __post_init__(self) -> None:
        if self.side not in (LEFT, RIGHT):
            raise ValueError(f"the item joins the left or the right end, not {self.side!r}")
        if len(self.boxes) < 2 or len(self.arrows) != len(self.boxes) - 1:
            raise ValueError("a lane has two boxes or more, and an arrow between every two")
        if self.joins.kind in (REACTION_ARROW, STOPPED):
            raise ValueError("the item joins by a link or by blocking, never by a reaction")

    @property
    def pieces(self) -> list[tuple[str, str, str, str, str, str]]:
        """What is drawn, in order, as (piece, kind, text, note, points, record): the item's arrow, which points from the item into the lane, and then the boxes and the arrows between them from the left."""
        out = [("item", self.joins.kind, self.joins.text, "", RIGHT if self.side == LEFT else LEFT, "")]
        for index, box in enumerate(self.boxes):
            out.append(("box", box.kind, box.text, box.note, "", ""))
            if index < len(self.arrows):
                arrow = self.arrows[index]
                out.append(("arrow", arrow.kind, arrow.text, "", arrow.points, arrow.record))
        return out

    @property
    def name(self) -> str:
        """A short digest of what the map draws, so that two leads that draw the same map name the same one."""
        return hashlib.sha1(json.dumps(self.pieces, ensure_ascii=True).encode("ascii")).hexdigest()[:10]

    def rows(self) -> list[dict]:
        return [dict(zip(COLUMNS, (self.name, order, *piece))) for order, piece in enumerate(self.pieces)]

    @classmethod
    def from_rows(cls, rows: list[dict]) -> "Map":
        """The map that a table's rows draw, in their order. The item's row says which way its arrow goes, which says which end it joins."""
        ordered = sorted(rows, key=lambda row: int(row["order"]))
        first, rest = ordered[0], ordered[1:]
        joins = Arrow(first["kind"], first["text"])
        boxes = tuple(Box(row["kind"], row["text"], row["note"]) for row in rest if row["piece"] == "box")
        arrows = tuple(Arrow(row["kind"], row["text"], row["points"], row["record"]) for row in rest if row["piece"] == "arrow")
        return cls(LEFT if first["points"] == RIGHT else RIGHT, joins, boxes, arrows)


def genes_on(rid: str, apart: tuple[str, ...] | frozenset[str] = ()) -> str:
    """The genes that the model lists against a reaction, other than those the box beside the arrow already names: the first few by symbol, and how many more there are, counting those that have no symbol."""
    reaction = humangem.read().reactions[rid]
    genes = set(reaction.genes) - set(apart)
    shown = sorted(gene for gene in genes if not NO_SYMBOL.fullmatch(gene))[:MOST_GENES]
    more = len(genes) - len(shown)
    # A reaction that the model runs in one way only, by several genes, needs every one of them at once (the parts of one complex), which a list of names does not say: the others would be read as alternatives.
    together = "all of " if len(reaction.ways) == 1 and not reaction.too_many_ways and len(genes) > 1 else ""
    if not shown:
        return f"{more} genes" if more > 1 else ("a gene" if more else "")
    return together + ", ".join(shown) + (f" and {more} more" if more else "")


def compounds_of(rid: str, side: str, apart: tuple[str, ...] | frozenset[str] = ()) -> str:
    """The compounds a reaction takes (`substrates`) or makes (`products`), the cofactors left out where any other compound is there, and the names in `apart` too: the first few, and how many more there are. Nothing where none is left."""
    model = humangem.read()
    names = sorted({plain(model.metabolite_name[species]) for species in getattr(model.reactions[rid], side) if species in model.metabolite_name} - set(apart))
    # The cofactors are left out. Where a reaction takes or makes nothing else, the central metabolites among them are drawn, and where there are none, the cofactors, and not nothing.
    kept = [name for name in names if name not in CURRENCY] or [name for name in names if name not in CURRENCY - CENTRAL] or names
    shown, more = kept[:MOST_COMPOUNDS], len(kept) - MOST_COMPOUNDS
    return " + ".join(shown) + (f" + {more} more" if more > 0 else "")


def reaction_named(record: str) -> str:
    """The reaction of the model that a step cites by its identifier, which the model writes with an `R_` in front."""
    rid = f"R_{record}"
    if rid not in humangem.read().reactions:
        raise ValueError(f"the model has no reaction {record}")
    return rid


def run_by_either(gene: str, other: str, record: str, joins: Arrow, about_the_other: str) -> Map:
    """The lane of two genes that can each run one reaction on its own: the other gene, the reaction in the middle, the lead's gene. The drug joins the other gene, from the left.

    The reaction is drawn as a box, and written by `what_it_does`.
    """
    rid = reaction_named(record)
    return Map(
        LEFT, joins,
        (Box(ENZYME, other, about_the_other), Box(REACTION, what_it_does(rid, record), "a reaction of the model"), Box(THE_GENES_PROTEIN, gene, "this gene's enzyme")),
        (Arrow(REACTION_ARROW, "can run", RIGHT, record), Arrow(REACTION_ARROW, "can run", LEFT, record)),
    )


def what_it_does(rid: str, record: str) -> str:
    """What a reaction box says: what the reaction takes and what it makes, the cofactors left out, or the name that the model gives it where that says more.

    The compounds are drawn while they are few and short enough to read in a box. A reaction that takes and makes the same compound only moves it from one part of the cell to another (the model keeps the parts apart,
    the map does not), and the compounds would read as nothing, so it is drawn by its name, which says what moves and between which parts. A reaction whose compounds are longer than `MOST_LETTERS` (the sugar chains
    of a glycosylation have names of a line) is drawn by its name too, where the model gives it one. A name that is only the model's own code for the reaction is no name, and the compounds are drawn instead.
    """
    takes, makes = compounds_of(rid, "substrates"), compounds_of(rid, "products")
    name = plain(humangem.read().reactions[rid].name)
    name = name if name and name != record else ""
    chemistry = f"{takes} \u2192 {makes}" if takes and makes and takes != makes else ""
    if chemistry and (len(chemistry) <= MOST_LETTERS or not name):
        return chemistry
    return name or "a reaction of the model"


def check(gene: str, cited: set[str], picture: Map) -> list[str]:
    """What is wrong with a map, held against the gene and the records of the steps of its reason. An empty list is a map that shows only what the steps cite.

    `cited` is the identifiers of the records of Human-GEM that the steps of the reason cite.
    """
    problems: list[str] = []
    named = [record for arrow in picture.arrows for record in [arrow.record] if record]
    if not named:
        problems.append("no arrow is a reaction")
    problems += [f"the reaction {record} is on an arrow and no step of the reason cites it" for record in sorted(set(named) - cited)]
    own = [box for box in picture.boxes if box.kind == THE_GENES_PROTEIN]
    if [box.text for box in own] != [gene]:
        problems.append(f"the protein of the gene is {[box.text for box in own]} and the lead's gene is {gene}")
    return problems
