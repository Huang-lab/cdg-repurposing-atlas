#!/usr/bin/env python3
"""Distil the Every Cure knowledge graph into the links that the trail of a MATRIX lead shows, and write them into `repurposing_v8/trail/`.

MATRIX is a model that was trained on the Every Cure knowledge graph and scores every drug against every disease. Its score is not a reason: nothing in it says why a drug and a disease go together.
The graph it was trained on is public (the dataset cards of the scores and of the graph name the same release, "Every Cure KG v0.15.0 + ARPA 5.5 proteomics edges"), and a reader who sees a drug that MATRIX puts first
for a disease can ask how the two are connected in that graph. This script answers by reading the graph and keeping, for each drug and disease that the method proposes, the short links that join them.
**A link is a possible connection and not the model's reasoning**: the model scores from what it learned of the whole graph, and which links it used is not published. What this script can say, and says in a summary beside the
table, is how often a link of each kind exists for the pairs MATRIX puts first, and how often for the other pairs of the same drugs and diseases, so that a link that every pair has is not read as an explanation.

**What is a link.** Seven shapes, each a path of one edge or two (`SHAPES`), from a drug of the list to a disease that a gene causes, or to the gene itself:
the drug is recorded as treating the disease; as contraindicated in it; as treating a broader or narrower disease; as treating a feature that the disease is recorded with; as acting on a protein that is associated
with the disease; as acting on the gene; and as acting on a protein that binds or regulates the gene. A contraindication is read as the drug being contraindicated in the disease however the graph writes it (PrimeKG writes it both ways round).
**Text mining is not used**: an edge whose primary source is a text-mining resource (`NOT_CURATED`) or whose agent is a
text-mining agent says what a sentence of a paper may mean and is left out, and so is every record of an adverse event, which is a drug that causes a feature and is no reason to give it for one.
**A node that has very many edges says nothing in particular** (a common feature, a broad disease, a protein that thousands of records mention), so a path through a node of more than `MOST_EDGES_OF_A_NODE` edges is left out,
and of the paths that remain, the ones through the nodes with the fewest edges come first.

**What is kept.** For each pair of a drug and a target and each shape, the best `KEPT_PER_SHAPE` links in the order the source gives them (`order_of`: the kind of source first, then how few edges the middle node has),
with how many links of that shape the pair has in all. The pairs are those MATRIX proposes (`proposed_pairs`: the drug is among the first ten of the disease, or among the first thirty with the disease among the first twentieth of the
drug's, which is what `rp8/engines/matrix.py` proposes) for the diseases that the 198 CDG genes cause, and the genes themselves.

**What is counted beside them.** For each shape, how many of the proposed pairs have a link, and how many of the other pairs of the same drugs and the same diseases (or genes) do, so that what a link of that shape is worth is read from
the two (`matrix_graph_summary.json`). The graph is dense: most pairs have some link, and a shape whose share is the same for the other pairs says nothing about these.

usage, from the repository root:
    python3 -I scripts/fetch_v8_trail.py --work FOLDER     fetch the pinned files of the graph into FOLDER/graph (2.8 GB, outside the repository), derive, and write `repurposing_v8/trail/`
    python3 -I scripts/fetch_v8_trail.py --check           write nothing; say whether the files of `trail/` are the ones its manifest records, and the manifest the pins that this script holds
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
PACKAGE = REPO / "repurposing_v8"
TRAIL = PACKAGE / "trail"
PINS = Path(__file__).with_name("v8_trail_pins.json")
LINKS, SUMMARY, MANIFEST = "matrix_graph_links.csv.gz", "matrix_graph_summary.json", "TRAIL_MANIFEST.json"

# The pairs that MATRIX proposes, by the thresholds of `rp8/engines/matrix.py` (a test holds the two together).
FIRST_TEN, FIRST_THIRTY, FIRST_TWENTIETH = 10, 30, 0.05
# A node with more edges than this in the whole graph says nothing in particular, and a path through it is not a link.
MOST_EDGES_OF_A_NODE = 5000
# The most links kept for a drug and a target in one shape.
KEPT_PER_SHAPE = 3
NOT_CURATED = frozenset({"infores:semmeddb", "infores:text-mining-provider-targeted", "infores:diseases", "infores:faers", "infores:sider"})
TEXT_MINING_AGENT = "text_mining_agent"
B = "biolink:"
DISEASE, FEATURE, PROTEIN, GENE = f"{B}Disease", f"{B}PhenotypicFeature", f"{B}Protein", f"{B}Gene"
TREATS = frozenset({f"{B}treats", f"{B}treats_or_applied_or_studied_to_treat", f"{B}applied_to_treat", f"{B}preventative_for_condition"})
CONTRAINDICATED = frozenset({f"{B}contraindicated_in"})
ACTS_ON = frozenset({f"{B}affects", f"{B}regulates", f"{B}interacts_with", f"{B}directly_physically_interacts_with", f"{B}physically_interacts_with"})
ASSOCIATED_WITH = frozenset({f"{B}gene_associated_with_condition", f"{B}genetically_associated_with", f"{B}associated_with", f"{B}causes"})
KIND_OF = frozenset({f"{B}superclass_of", f"{B}subclass_of"})
HAS_FEATURE = frozenset({f"{B}has_phenotype", f"{B}manifestation_of"})
BINDS_OR_REGULATES = frozenset({f"{B}interacts_with", f"{B}directly_physically_interacts_with", f"{B}physically_interacts_with", f"{B}regulates", f"{B}genetically_interacts_with"})

# The shapes: the target (a disease the gene causes, or the gene), the predicates of the first edge (from the drug), those of the second edge (to the target; none for a link of one edge), and what the node between may be.
SHAPES = {
    "treats": {"target": "disease", "first": TREATS, "second": None, "between": None},
    "contraindicated": {"target": "disease", "first": CONTRAINDICATED, "second": None, "between": None},
    "related_disease": {"target": "disease", "first": TREATS, "second": KIND_OF, "between": {DISEASE}},
    "feature": {"target": "disease", "first": TREATS, "second": HAS_FEATURE, "between": {FEATURE, DISEASE}},
    "protein_disease": {"target": "disease", "first": ACTS_ON, "second": ASSOCIATED_WITH, "between": {PROTEIN, GENE}},
    "acts_on_gene": {"target": "gene", "first": ACTS_ON, "second": None, "between": None},
    "protein_gene": {"target": "gene", "first": ACTS_ON, "second": BINDS_OR_REGULATES, "between": {PROTEIN, GENE}},
}
# How far a source can be relied on, which orders two links of one shape: 0 is a database whose curators read each record from the literature or a label, 1 one that joins other databases or mixes
# curation with calculation, 2 a record that a measurement or a calculation made. A source that is not named is 2.
TIER = {
    "drugcentral": 0, "drugbank": 0, "chembl": 0, "bindingdb": 0, "dgidb": 0, "drugmechdb": 0, "ctd": 0, "omim": 0, "orphanet": 0, "ordo": 0, "hpo-annotations": 0, "hpo": 0, "mondo": 0,
    "disease-ontology": 0, "signor": 0, "uniprot": 0, "reactome": 0,
    "primekg": 1, "hetionet": 1, "disgenet": 1, "hmdb": 1, "intact": 1, "efo": 1, "ncit": 1, "ubergraph": 1, "pr": 1, "pharos": 1, "monarchinitiative": 1, "tiga": 1, "eram": 1,
}
COLUMNS = ("drug", "target", "drug_node", "target_node", "shape", "place", "how_many", "via", "via_name", "via_kind", "via_edges", "first_predicate", "first_forward", "first_source", "first_agent", "first_papers",
           "second_predicate", "second_forward", "second_source", "second_agent", "second_papers")
ABOUT_THE_TABLE = ("the short links in the Every Cure knowledge graph between a drug that MATRIX puts first for a disease that a CDG gene causes and that disease or the gene; "
                   "a link is a possible connection and not the reasoning of the model")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def gzip_deterministic(text: str) -> bytes:
    """The same bytes every time: no file name and no time in the header."""
    out = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0, compresslevel=9) as handle:
        handle.write(text.encode("utf-8"))
    return out.getvalue()


def read_pins() -> dict:
    return json.loads(PINS.read_text(encoding="utf-8"))


def order_of(source: str) -> int:
    return TIER.get(source.removeprefix("infores:"), 2)


# ---------------------------------------------------------------------------------------------------------------------------- fetching

def fetch(work: Path) -> Path:
    """Every pinned file of the graph, in `work/graph`: kept where it is already whole and right, fetched where it is not, and a file that is not exactly the pinned one stops the run."""
    import requests

    folder = work / "graph"
    folder.mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    for pin in read_pins()["files"]:
        target = folder / pin["name"]
        if target.is_file() and (target.stat().st_size, sha256_file(target)) == (pin["bytes"], pin["sha256"]):
            continue
        part = target.with_name(target.name + ".part")
        part.unlink(missing_ok=True)
        for attempt in range(6):
            try:
                with session.get(pin["url"], stream=True, timeout=600) as response:
                    response.raise_for_status()
                    with open(part, "wb") as out:
                        for chunk in response.iter_content(1 << 20):
                            out.write(chunk)
                break
            except OSError:
                part.unlink(missing_ok=True)
                if attempt == 5:
                    raise
        part.replace(target)
        if (target.stat().st_size, sha256_file(target)) != (pin["bytes"], pin["sha256"]):
            target.unlink()
            raise SystemExit(f"{pin['name']} is not the file that is pinned (size {pin['bytes']}, hash {pin['sha256']}); it was removed")
    return folder


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


# ---------------------------------------------------------------------------------------------------------------------------- what is asked

def proposed_pairs() -> dict:
    """The drugs that MATRIX proposes for the diseases the CDG genes cause, from the tables the package holds: the pairs of a drug and a disease, and of a drug and a gene."""
    import pandas as pd

    inputs = PACKAGE / "inputs"
    universe = pd.read_csv(inputs / "library" / "gene_universe.csv", dtype=str, keep_default_na=False)
    genes = sorted(universe.loc[universe["in_cdg198"] == "yes", "hgnc_symbol"])
    ids = pd.read_csv(inputs / "library" / "gene_universe_ensembl.csv", dtype=str, keep_default_na=False)
    hgnc = dict(zip(ids["hgnc_symbol"], ids["hgnc_id"]))
    gene_disease = pd.read_csv(inputs / "networks" / "matrix_gene_disease.csv.gz", dtype=str, keep_default_na=False)
    gene_disease = gene_disease[gene_disease["gene"].isin(genes)]
    scores = pd.read_csv(inputs / "networks" / "matrix_scores.csv.gz", dtype={"disease_id": str, "drug_id": str, "row_rank": int, "column_rank": int, "column_of": int, "score": float})
    entries = pd.read_csv(inputs / "networks" / "matrix_drug_entries.csv.gz", dtype=str, keep_default_na=False)
    scores = scores[scores["disease_id"].isin(set(gene_disease["disease_id"])) & scores["drug_id"].isin(set(entries["drug_id"]))]
    share = scores["column_rank"] / scores["column_of"]
    kept = scores[(scores["row_rank"] <= FIRST_TEN) | ((scores["row_rank"] <= FIRST_THIRTY) & (share <= FIRST_TWENTIETH))]
    disease_pairs = sorted(set(zip(kept["drug_id"], kept["disease_id"])))
    by_disease = {}
    for row in gene_disease.itertuples(index=False):
        by_disease.setdefault(row.disease_id, set()).add(row.gene)
    gene_pairs = sorted({(drug, gene) for drug, disease in disease_pairs for gene in by_disease[disease]})
    return {"genes": genes, "hgnc": {gene: hgnc[gene] for gene in genes}, "disease_pairs": disease_pairs, "gene_pairs": gene_pairs}


def resolve_nodes(folder: Path, asked: dict) -> dict:
    """The node of the graph that each drug, disease and gene stands for: a drug by the identifier its list gives it (or one the node lists as its own), a disease by its identifier, a gene by its HGNC identifier."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    drug_list = pq.read_table(folder / "drug_list.parquet", columns=["id", "translator_id"]).to_pandas()
    ec_to_wanted = {ec: kg for ec, kg in zip(drug_list["id"], drug_list["translator_id"]) if kg}
    want_drugs = {ec_to_wanted[drug] for drug, _ in asked["disease_pairs"] if drug in ec_to_wanted}
    want_diseases = {disease for _, disease in asked["disease_pairs"]}
    by_hgnc = {hgnc: gene for gene, hgnc in asked["hgnc"].items()}
    drug_nodes: dict[str, str] = {}
    disease_nodes: set[str] = set()
    gene_nodes: dict[str, str] = {}
    chemical = pa.array([f"{B}{name}" for name in ("Drug", "SmallMolecule", "ChemicalEntity", "MolecularMixture", "ChemicalMixture")])
    for shard in sorted(folder.glob("kg-nodes_*.parquet")):
        table = pq.read_table(shard, columns=["id", "category", "equivalent_identifiers"])
        keep = pc.or_(pc.is_in(table["id"], value_set=pa.array(sorted(want_drugs | want_diseases))),
                      pc.or_(pc.starts_with(table["id"], "NCBIGene:"), pc.is_in(table["category"], value_set=chemical)))
        selected = table.filter(keep)
        for node, equivalents in zip(selected["id"].to_pylist(), selected["equivalent_identifiers"].to_pylist()):
            if node in want_diseases:
                disease_nodes.add(node)
            if node in want_drugs:
                drug_nodes.setdefault(node, node)
            for equivalent in equivalents or ():
                if equivalent in want_drugs and node != equivalent:
                    drug_nodes.setdefault(equivalent, node)         # the drug is known by the identifier of the list, and the node lists it among its own
                if node.startswith("NCBIGene:") and equivalent in by_hgnc:
                    gene_nodes.setdefault(by_hgnc[equivalent], node)
    ec_to_node = {ec: drug_nodes[kg] for ec, kg in ec_to_wanted.items() if kg in drug_nodes}
    return {"drug": ec_to_node, "disease": sorted(disease_nodes), "gene": dict(sorted(gene_nodes.items()))}


# ---------------------------------------------------------------------------------------------------------------------------- the graph

def curated_edges_at(folder: Path, core: set[str]):
    """Every edge of the graph that has one end among `core`, with no text mining in it, and how many edges there are in all."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    value_set = pa.array(sorted(core))
    columns = ["subject", "predicate", "object", "agent_type", "primary_knowledge_source", "publications", "num_references"]
    refused = pa.array(sorted(NOT_CURATED))
    kept, total = [], 0
    for shard in sorted(folder.glob("kg-edges_*.parquet")):
        for batch in pq.ParquetFile(shard).iter_batches(batch_size=500_000, columns=columns):
            table = pa.Table.from_batches([batch])
            total += table.num_rows
            at_core = pc.or_(pc.is_in(table["subject"], value_set=value_set), pc.is_in(table["object"], value_set=value_set))
            curated = pc.and_(pc.invert(pc.is_in(table["primary_knowledge_source"], value_set=refused)), pc.not_equal(table["agent_type"], TEXT_MINING_AGENT))
            found = table.filter(pc.and_(at_core, curated))
            if found.num_rows:
                kept.append(found)
    return pa.concat_tables(kept).to_pandas(), total


def edges_of_the_nodes_between(folder: Path, between: set[str]) -> dict[str, int]:
    """How many edges each of these nodes has in the whole graph, text mining included: how general the node is."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    value_set = pa.array(sorted(between))
    counts: dict[str, int] = {}
    for shard in sorted(folder.glob("kg-edges_*.parquet")):
        for batch in pq.ParquetFile(shard).iter_batches(batch_size=1_000_000, columns=["subject", "object"]):
            table = pa.Table.from_batches([batch])
            for column in ("subject", "object"):
                found = table[column].filter(pc.is_in(table[column], value_set=value_set))
                if len(found):
                    for item in pc.value_counts(found).to_pylist():
                        counts[item["values"]] = counts.get(item["values"], 0) + item["counts"]
    return counts


def names_and_kinds(folder: Path, wanted: set[str]) -> dict[str, tuple[str, str]]:
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    value_set = pa.array(sorted(wanted))
    out: dict[str, tuple[str, str]] = {}
    for shard in sorted(folder.glob("kg-nodes_*.parquet")):
        table = pq.read_table(shard, columns=["id", "name", "category"])
        found = table.filter(pc.is_in(table["id"], value_set=value_set))
        out.update({node: (name or "", category or "") for node, name, category in zip(found["id"].to_pylist(), found["name"].to_pylist(), found["category"].to_pylist())})
    return out


def papers_of(publications) -> str:
    """The first two papers an edge cites, as the graph writes them."""
    found = [paper for paper in (publications if publications is not None else ()) if paper.startswith("PMID:")]
    return ";".join(sorted(found)[:2])


def both_ways(edges):
    """Each edge twice, once from each end: `a` is the node the path starts from, `b` the other, and `forward` is whether the edge is written from `a` to `b`."""
    import pandas as pd

    keep = ["predicate", "agent_type", "primary_knowledge_source", "publications", "num_references"]
    forward = edges.rename(columns={"subject": "a", "object": "b"})[["a", "b", *keep]].assign(forward=True)
    backward = edges.rename(columns={"object": "a", "subject": "b"})[["a", "b", *keep]].assign(forward=False)
    return pd.concat([forward, backward], ignore_index=True)


def paths_of_a_shape(shape: dict, name: str, targets: set[str], at_drugs, at_targets):
    """Every path of one shape from a drug to a target, as rows: the drug, the target, the node between (none for one edge), and the two edges."""
    first = at_drugs[at_drugs["predicate"].isin(shape["first"])]
    if name != "contraindicated":
        first = first[first["forward"]]                       # the drug is what the edge is written from: it treats, acts on
    if shape["second"] is None:
        direct = first[first["b"].isin(targets)]
        return direct.rename(columns={"a": "drug", "b": "target"}).assign(via="", second_predicate="", second_forward=False, second_source="", second_agent="", second_papers="").rename(
            columns={"predicate": "first_predicate", "forward": "first_forward", "primary_knowledge_source": "first_source", "agent_type": "first_agent", "publications": "first_papers"})
    second = at_targets[at_targets["predicate"].isin(shape["second"]) & at_targets["a"].isin(targets)]
    joined = first.merge(second, on="b", suffixes=("_first", "_second"))
    return joined.rename(columns={
        "a_first": "drug", "a_second": "target", "b": "via", "predicate_first": "first_predicate", "forward_first": "first_forward", "primary_knowledge_source_first": "first_source",
        "agent_type_first": "first_agent", "publications_first": "first_papers", "predicate_second": "second_predicate", "forward_second": "second_forward",
        "primary_knowledge_source_second": "second_source", "agent_type_second": "second_agent", "publications_second": "second_papers"})


def derive(folder: Path) -> tuple[list[list], dict]:
    import pandas as pd

    asked = proposed_pairs()
    nodes = resolve_nodes(folder, asked)
    drug_node, gene_node, diseases = nodes["drug"], nodes["gene"], set(nodes["disease"])
    ec_of_node: dict[str, list[str]] = {}
    for ec, node in drug_node.items():
        ec_of_node.setdefault(node, []).append(ec)
    # A statement that no link was found is true only of what was searched, so a drug, a disease or a gene that the graph has no node for stops the run and is never read as having no link.
    wanted = {"drugs": {d for d, _ in asked["disease_pairs"]} - set(drug_node), "diseases": {x for _, x in asked["disease_pairs"]} - diseases, "genes": set(asked["genes"]) - set(gene_node)}
    if any(wanted.values()):
        raise SystemExit("the graph has no node for " + "; ".join(f"{len(found)} of the {kind}: {sorted(found)[:5]}" for kind, found in wanted.items() if found))
    drugs = set(drug_node.values())
    gene_nodes = set(gene_node.values())
    edges, edges_in_all = curated_edges_at(folder, drugs | diseases | gene_nodes)
    undirected = both_ways(edges)
    at_drugs = undirected[undirected["a"].isin(drugs)]
    at_targets = undirected[undirected["a"].isin(diseases | gene_nodes)]
    by_name = {node: gene for gene, node in gene_node.items()}

    # What a path may pass through is known only once the paths are: the nodes between the two ends, and how many edges each has.
    all_between: set[str] = set(at_drugs["b"]) & set(at_targets["b"])
    degree = edges_of_the_nodes_between(folder, all_between)
    labels = names_and_kinds(folder, all_between)
    found, summary_shapes = [], {}
    lead_pairs = {"disease": {(drug_node[d], disease) for d, disease in asked["disease_pairs"] if d in drug_node}, "gene": {(drug_node[d], gene_node[g]) for d, g in asked["gene_pairs"] if d in drug_node and g in gene_node}}
    for name, shape in SHAPES.items():
        kind = shape["target"]
        targets = diseases if kind == "disease" else gene_nodes
        paths = paths_of_a_shape(shape, name, targets, at_drugs, at_targets)
        if shape["between"] is not None:
            paths = paths[paths["via"].map(lambda node: labels.get(node, ("", ""))[1] in shape["between"]) & (paths["via"].map(lambda node: degree.get(node, 0)) <= MOST_EDGES_OF_A_NODE)]
        paths = paths.assign(via_edges=paths["via"].map(lambda node: degree.get(node, 0)))
        paths = paths.assign(order=[order_of(first) + (order_of(second) if second else 0) for first, second in zip(paths["first_source"], paths["second_source"])])
        by = ["drug", "target", "order", "via_edges", "via", "first_source", "second_source", "first_predicate", "second_predicate", "first_forward", "second_forward"]
        paths = paths.sort_values(by, ascending=[True] * 9 + [False, False], kind="stable")      # an edge that is written both ways is shown as written from the drug
        have = set(zip(paths["drug"], paths["target"]))
        control_drugs, control_targets = {d for d, _ in lead_pairs[kind]}, {t for _, t in lead_pairs[kind]}
        control = {(d, t) for d in control_drugs for t in control_targets} - lead_pairs[kind]
        summary_shapes[name] = {"target": kind, "proposed_pairs": len(lead_pairs[kind]), "proposed_with_a_link": len(lead_pairs[kind] & have), "other_pairs": len(control), "other_with_a_link": len(control & have)}
        # one row for each way of getting to the target through one node (or by one source), the best edges first, and as many of them as the shape keeps
        key = ["drug", "target", "via"] if shape["second"] is not None else ["drug", "target", "first_source"]
        distinct = paths.drop_duplicates(key, keep="first")
        distinct = distinct[pd.MultiIndex.from_frame(distinct[["drug", "target"]]).isin(sorted(lead_pairs[kind]))]
        how_many = distinct.groupby(["drug", "target"]).size()
        distinct = distinct.assign(place=distinct.groupby(["drug", "target"]).cumcount() + 1)
        distinct = distinct[distinct["place"] <= KEPT_PER_SHAPE]
        for row in distinct.itertuples(index=False):
            for ec in ec_of_node[row.drug]:
                target_name = by_name[row.target] if kind == "gene" else row.target
                label, category = labels.get(row.via, ("", "")) if row.via else ("", "")
                found.append([ec, target_name, row.drug, row.target, name, int(row.place), int(how_many[(row.drug, row.target)]), row.via, label, category.removeprefix(B), int(row.via_edges) if row.via else "",
                              row.first_predicate.removeprefix(B), int(bool(row.first_forward)), row.first_source.removeprefix("infores:"), row.first_agent, papers_of(row.first_papers),
                              row.second_predicate.removeprefix(B), int(bool(row.second_forward)) if row.second_predicate else "", row.second_source.removeprefix("infores:"),
                              row.second_agent, papers_of(row.second_papers) if row.second_predicate else ""])
    drug_at, target_at, shape_at, place_at = (COLUMNS.index(name) for name in ("drug", "target", "shape", "place"))
    found.sort(key=lambda r: (r[drug_at], str(r[target_at]), list(SHAPES).index(r[shape_at]), r[place_at]))
    summary = {
        "about": ABOUT_THE_TABLE,
        "parameters": parameters(),
        "asked": {"genes": len(asked["genes"]), "genes_with_a_node": len(gene_node), "diseases_with_a_node": len(diseases), "drugs": len(drug_node), "drugs_with_a_node": len(drugs),
                  "proposed_pairs_of_a_drug_and_a_disease": len(asked["disease_pairs"]), "proposed_pairs_of_a_drug_and_a_gene": len(asked["gene_pairs"]),
                  "of_a_drug_and_a_disease_with_a_node": len(lead_pairs["disease"]), "of_a_drug_and_a_gene_with_a_node": len(lead_pairs["gene"])},
        "graph": {"edges": edges_in_all, "curated_edges_at_a_drug_a_disease_or_a_gene": len(edges)},
        "shapes": summary_shapes,
        "links_written": len(found),
    }
    return found, summary


# ---------------------------------------------------------------------------------------------------------------------------- writing and checking

def parameters() -> dict:
    """What the derivation was asked, as the summary records it: the one place that says so, for the summary that is written and for the check that reads it back."""
    return {"first_ten": FIRST_TEN, "first_thirty": FIRST_THIRTY, "first_twentieth": FIRST_TWENTIETH, "most_edges_of_a_node": MOST_EDGES_OF_A_NODE, "kept_per_shape": KEPT_PER_SHAPE,
            "not_curated": sorted(NOT_CURATED), "text_mining_agent": TEXT_MINING_AGENT}


def table_text(rows: list[list]) -> str:
    out = io.StringIO(newline="")
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(COLUMNS)
    writer.writerows(rows)
    return out.getvalue()


def write(rows: list[list], summary: dict) -> None:
    pins = read_pins()
    TRAIL.mkdir(exist_ok=True)
    made = {LINKS: gzip_deterministic(table_text(rows)), SUMMARY: (json.dumps(summary, indent=1, sort_keys=True) + "\n").encode("utf-8")}
    origin = {"release": pins["release"], "licence": pins["licence"], "retrieved": pins["retrieved"], "datasets": pins["datasets"], "pins_sha256": sha256_bytes(PINS.read_bytes())}
    roles = {LINKS: ABOUT_THE_TABLE, SUMMARY: "how many of the pairs that MATRIX puts first have a link of each kind, and how many of the other pairs of the same drugs and diseases do, with the parameters"}
    files = []
    for name, data in made.items():
        (TRAIL / name).write_bytes(data)
        files.append({"path": name, "bytes": len(data), "sha256": sha256_bytes(data), "role": roles[name], "made_by": "scripts/fetch_v8_trail.py", "origin": origin})
    (TRAIL / MANIFEST).write_text(json.dumps({"about": "The files of this folder are read-only data, made once from the Every Cure knowledge graph by `scripts/fetch_v8_trail.py`; they are not inputs of the methods and not outputs of the run.",
                                              "files": files}, indent=1) + "\n", encoding="utf-8")


def check() -> int:
    """Say whether the two files of `trail/` are the ones this script makes, and write nothing.

    The files that are checked are the two that the script makes, and not whatever the manifest lists, so a manifest that leaves one out or lists none cannot pass.
    Each must be recorded, must be the recorded size and hash, and must have been made from the pins that are held now; and the summary must say it was asked what the script asks now.
    """
    problems = []
    if not (TRAIL / MANIFEST).is_file():
        problems.append(f"missing: trail/{MANIFEST}")
    else:
        manifest = json.loads((TRAIL / MANIFEST).read_text(encoding="utf-8"))
        pins = read_pins()
        origin = {"release": pins["release"], "licence": pins["licence"], "retrieved": pins["retrieved"], "datasets": pins["datasets"], "pins_sha256": sha256_bytes(PINS.read_bytes())}
        recorded = {entry["path"]: entry for entry in manifest.get("files", [])}
        if sorted(recorded) != sorted((LINKS, SUMMARY)):
            problems.append(f"trail/{MANIFEST} records {sorted(recorded)} and must record exactly {sorted((LINKS, SUMMARY))}")
        for name in (LINKS, SUMMARY):
            file, entry = TRAIL / name, recorded.get(name)
            if not file.is_file():
                problems.append(f"missing: trail/{name}")
            elif entry is None:
                problems.append(f"not recorded in trail/{MANIFEST}: trail/{name}")
            elif (file.stat().st_size, sha256_file(file)) != (entry["bytes"], entry["sha256"]):
                problems.append(f"not the file that was made: trail/{name}")
            if entry is not None and entry["origin"] != origin:
                problems.append(f"trail/{name} was made from other pins than scripts/{PINS.name} holds: run python3 -I scripts/fetch_v8_trail.py --work FOLDER")
        if (TRAIL / SUMMARY).is_file() and json.loads((TRAIL / SUMMARY).read_text(encoding="utf-8")).get("parameters") != parameters():
            problems.append(f"trail/{SUMMARY} was made with other parameters than this script holds now: run python3 -I scripts/fetch_v8_trail.py --work FOLDER")
    for line in problems:
        print(line)
    print("the files of trail/ are the ones recorded" if not problems else "run: python3 -I scripts/fetch_v8_trail.py --work FOLDER")
    return 1 if problems else 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", type=Path, help="the folder the large files of the graph are kept in, outside the repository")
    ap.add_argument("--check", action="store_true", help="write nothing; say whether the files are the ones recorded")
    args = ap.parse_args(argv)
    if args.check:
        return check()
    if args.work is None:
        ap.error("deriving needs --work, a folder outside the repository for the large files")
    rows, summary = derive(fetch(args.work))
    write(rows, summary)
    print(json.dumps(summary["shapes"], indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
