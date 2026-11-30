#!/usr/bin/env python3
"""The ranker of version 5: a lead is scored by the past record of the best rule that points at it (protocol sections 4.3 to 4.6).

There is no fitted weight.
- A rule is an engine layer group or a kind or component of the cofactor evidence, listed in `rules_v5.json`.
- The record of a rule is `p_r = (h_r + 10 q_f) / (n_r + 10)`: `n_r` scored pairs on the genes of the training labels, `h_r` of them a true treatment, and `q_f` the pooled
  rate of the rule's family. A rule with fewer than 20 pairs in 8 clusters is untested and takes `q_f`.
- To score a pair of a training gene, the counts leave out the cluster of that gene; for any other gene all training clusters count.
- The score of K1 is the best record among the positive rules that fire, plus 1e-4 times the item's order inside that rule for the gene (1 for the engine's
  strongest, falling to 0). An item that a negative rule reaches is ordered below every unlisted item, by the strength of the rule. Unlisted items score 0.
- The second model, P2, adds a popularity tie-break for unlisted items only: 1e-9 times the log of one plus the number of training clusters in which the item is a
  positive, leaving out the cluster of the gene. Popularity never lifts an item above one that a rule lists.
The training labels are the development and block B files; this module never opens block C or block D.
"""
from __future__ import annotations

import gzip
import json
import math
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
import sys  # noqa: E402

sys.path.insert(0, str(REPO / "repurposing_v5" / "methods" / "curation_v5"))
from rules_v5 import DEGRADATIVE_GENES, is_by_product  # noqa: E402
V4 = REPO / "repurposing_v4"
V5 = REPO / "repurposing_v5"
LIBRARY = {"drug": V4 / "shared" / "library_v4" / "L_drug_approved_v4.csv", "nutrient": V4 / "shared" / "library_v4" / "L_nutr_clean_v4.csv"}
LIBRARY_NAME = {"drug": "L_drug_approved_v4", "nutrient": "L_nutr_clean_v4"}
TRAINING_TRUTH = (V4 / "benchmark" / "truth_v4" / "truth_v4_dev.csv", V4 / "benchmark" / "truth_v4" / "truth_v4_v3B_regression.csv")
RULE_TABLE = HERE / "rules_v5.json"
COFACTOR_COMPONENTS = V5 / "methods" / "cofactors_v5" / "components_long.csv.gz"
UNIVERSE_FILE = V5 / "methods" / "metabolic_drug_v5" / "universe_genes.txt"
COMPONENT_COLUMNS = ("km", "pathway", "keyword", "product", "substrate", "pathway_product", "transported", "pathway_substrate")
KIND_PATTERN = re.compile(r"tier (-?\d+) (\w+)")


class RuleTable:
    """The frozen table of rules, with the constants of the record."""

    def __init__(self, path: Path = RULE_TABLE):
        data = json.loads(path.read_text(encoding="utf-8"))
        self.rules: dict[str, dict] = {r["id"]: r for r in data["rules"]}
        self.pseudo = float(data["shrinkage_pseudo_count"])
        self.min_pairs = int(data["tested_min_pairs"])
        self.min_clusters = int(data["tested_min_clusters"])
        self.order_weight = float(data["order_weight"])
        self.negative_strength = data["negative_strength"]

    def track_rules(self, track: str) -> list[dict]:
        return [r for r in self.rules.values() if r["track"] == track]

    def positive_rules(self, track: str) -> list[str]:
        return [r["id"] for r in self.track_rules(track) if r["sign"] > 0]

    def family(self, rule: str) -> str:
        return self.rules[rule]["family"]


# ---------------------------------------------------------------- the pairs that the rules point at

def _engine_rows(table: RuleTable, track: str) -> pd.DataFrame:
    """Rows (gene, item, rule, score) from the layer files of the engines of a track; the score of a negative rule is its strength (a positive number)."""
    frames = []
    for source in sorted({r["source"] for r in table.track_rules(track) if "layer_prefix" in r["match"]}):
        folder = V5 / "methods" / source
        path = folder / "layer_scores_long.csv.gz"
        path = path if path.exists() else folder / "scores_long.csv.gz"
        frame = pd.read_csv(path, dtype={"gene": str, "intervention_id": str, "layer": str})
        rules = [r for r in table.track_rules(track) if r["source"] == source]
        rule_of = np.full(len(frame), "", dtype=object)
        for r in rules:
            rule_of[frame["layer"].str.startswith(r["match"]["layer_prefix"]).to_numpy()] = r["id"]
        frame["rule"] = rule_of
        unmatched = sorted(set(frame.loc[frame["rule"] == "", "layer"]))
        assert not unmatched, f"layers of {source} that no rule of the table matches: {unmatched}"
        frame = frame[frame["rule"] != ""]
        sign = frame["rule"].map(lambda x: table.rules[x]["sign"])
        frame = frame[(sign * frame["score"]) > 0].copy()
        frame["score"] = frame["score"].abs()
        frames.append(frame.rename(columns={"intervention_id": "item"})[["gene", "item", "rule", "score"]])
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=["gene", "item", "rule", "score"])


def _cofactor_rows(table: RuleTable) -> pd.DataFrame:
    """Rows (gene, item, rule, score) of the nutrient track from the cofactor table: the kind named in the notes of a row, and every component with points.
    The order inside a cofactor rule is the total score of the row; a negative kind is ordered by the strength of its evidence."""
    c = pd.read_csv(COFACTOR_COMPONENTS, dtype=str).fillna("")
    total = pd.to_numeric(c["score"])
    tag = np.where(c["is_metal"] == "True", "metal", "organic")
    out = []
    found = c["notes"].str.extract(KIND_PATTERN)
    kinds = {r["match"]["kind"]: r for r in table.rules.values() if "kind" in r["match"] and not r["match"]["is_metal"]}
    for kind, rule in kinds.items():
        mask = (found[1] == kind).to_numpy()
        if not mask.any():
            continue
        sub = pd.DataFrame({"gene": c.loc[mask, "gene"], "item": c.loc[mask, "intervention_id"], "tag": tag[mask], "tier_digit": found.loc[mask, 0]})
        if rule["sign"] > 0:
            sub["score"] = total[mask].to_numpy()
        else:
            strengths = table.negative_strength[kind]
            sub["score"] = sub["tier_digit"].map(lambda d, s=strengths: float(s.get(d, min(s.values()))))
        sub["rule"] = [f"CFK_{kind}_{t}" for t in sub["tag"]]
        out.append(sub[["gene", "item", "rule", "score"]])
    for component in COMPONENT_COLUMNS:
        value = pd.to_numeric(c[component].replace("", pd.NA), errors="coerce").fillna(0)
        mask = (value > 0).to_numpy()
        if not mask.any():
            continue
        sub = pd.DataFrame({"gene": c.loc[mask, "gene"], "item": c.loc[mask, "intervention_id"], "score": total[mask].to_numpy()})
        sub["rule"] = [f"CFC_{component}_{t}" for t in tag[mask]]
        out.append(sub[["gene", "item", "rule", "score"]])
    return pd.concat(out, ignore_index=True)


def load_rule_pairs(track: str, table: RuleTable | None = None) -> pd.DataFrame:
    """One row per gene, library item and rule that fires, with the rule's own score (the strongest if several rows reach the same item)."""
    table = table or RuleTable()
    frame = _engine_rows(table, track)
    if track == "nutrient":
        frame = pd.concat([frame, _cofactor_rows(table)], ignore_index=True)
    unknown = set(frame["rule"]) - set(table.rules)
    assert not unknown, f"rules that the table does not list: {sorted(unknown)}"
    return apply_exclusions(frame, track, table).groupby(["gene", "item", "rule"], as_index=False)["score"].max()


def apply_exclusions(frame: pd.DataFrame, track: str, table: RuleTable) -> pd.DataFrame:
    """The two facts of the audit of the CDG lists, applied to both tracks so that what block D tests is what the lists show (the drug engines already apply them):
    a leaving group or waste product is never a supply lead, and a gene whose enzyme degrades its substrate has no supply lead (known faults of version 4, see
    `methods/ENGINE_CHANGES_V5.md`). The cofactor and flux inputs of the nutrient track are mapped from version 3 and carry neither fix."""
    library = pd.read_csv(LIBRARY[track], dtype=str).fillna("")
    by_product = {tid for tid, cell in zip(library["therapeutic_id"], library["chebi_id"]) if is_by_product(cell)}
    supply = frame["rule"].map(lambda r: table.family(r) == "supply")
    drop = (supply & frame["item"].isin(by_product)) | (supply & frame["gene"].isin(DEGRADATIVE_GENES))
    return frame[~drop]


def sources_of(table: RuleTable, track: str) -> list[str]:
    """The sources (engine folders, or the cofactor table) whose rules a track uses, in a fixed order."""
    return sorted({r["source"] for r in table.track_rules(track)})


# ---------------------------------------------------------------- the labels and the counts

class TrackLibrary:
    """The library of a track: the parent of every item (a ChEMBL parent, or the library identifier where there is none) and the forms of every parent."""

    def __init__(self, track: str):
        self.track = track
        frame = pd.read_csv(LIBRARY[track], dtype=str).fillna("")
        self.parent = {tid: (cid or tid) for tid, cid in zip(frame["therapeutic_id"], frame["chembl_id"])}
        self.forms: dict[str, list[str]] = defaultdict(list)
        for tid, parent in self.parent.items():
            self.forms[parent].append(tid)


class TrainingLabels:
    """The labels of the development and block B files that belong to a track: the genes, their clusters, and the true treatments and contraindications."""

    def __init__(self, track: str, library: TrackLibrary | None = None, paths: tuple[Path, ...] = TRAINING_TRUTH, allow_sealed: bool = False):
        """`allow_sealed` exists for the release builder only, which counts the blocks after they were scored; a ranker never passes it."""
        for path in paths:
            assert allow_sealed or "sealed" not in str(path).lower(), "block C and block D are not training labels"
        library = library or TrackLibrary(track)
        rows = pd.concat([pd.read_csv(p, dtype=str).fillna("") for p in paths], ignore_index=True)
        rows = rows[rows["therapeutic_id"].isin(library.parent)]
        self.cluster_of: dict[str, str] = dict(zip(rows["gene"], rows["cluster_id"]))
        self.genes = set(self.cluster_of)
        self.kind: dict[tuple[str, str], str] = {}
        for gene, tid, label in zip(rows["gene"], rows["therapeutic_id"], rows["label"]):
            key = (gene, library.parent[tid])
            kind = "positive" if label.startswith("positive") else label
            if self.kind.get(key) != "positive":
                self.kind[key] = kind
        positives: dict[str, set[str]] = defaultdict(set)
        for (gene, parent), kind in self.kind.items():
            if kind == "positive":
                positives[parent].add(self.cluster_of[gene])
        self.positive_clusters = dict(positives)


def parent_pairs(pairs: pd.DataFrame, library: TrackLibrary) -> pd.DataFrame:
    """Rows (gene, parent, rule, score) with the forms of one parent collapsed to the strongest."""
    frame = pairs.assign(parent=pairs["item"].map(lambda x: library.parent.get(x, x)))
    return frame.groupby(["gene", "parent", "rule"], as_index=False)["score"].max()


class RuleCounts:
    """Per rule and cluster: the scored pairs and the true treatments, on the genes of the training labels."""

    def __init__(self, pairs: pd.DataFrame, labels: TrainingLabels):
        on_training = pairs[pairs["gene"].isin(labels.genes)]
        self.n: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
        self.h: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
        self.contra: dict[str, int] = defaultdict(int)
        for gene, parent, rule in zip(on_training["gene"], on_training["parent"], on_training["rule"]):
            cluster = labels.cluster_of[gene]
            self.n[rule][cluster] += 1
            kind = labels.kind.get((gene, parent))
            if kind == "positive":
                self.h[rule][cluster] += 1
            elif kind == "contraindicated":
                self.contra[rule] += 1

    def totals(self, rule: str, exclude_cluster: str | None = None) -> tuple[int, int, int]:
        """(pairs, hits, clusters with a pair) of a rule, leaving out one cluster."""
        n = sum(v for c, v in self.n[rule].items() if c != exclude_cluster)
        h = sum(v for c, v in self.h[rule].items() if c != exclude_cluster)
        k = sum(1 for c, v in self.n[rule].items() if c != exclude_cluster and v > 0)
        return n, h, k


def records(counts: RuleCounts, table: RuleTable, track: str, exclude_cluster: str | None = None) -> dict[str, dict]:
    """The record of every positive rule of a track: `p`, whether it is tested, and the counts it rests on."""
    rules = table.positive_rules(track)
    family_n: dict[str, int] = defaultdict(int)
    family_h: dict[str, int] = defaultdict(int)
    stats = {}
    for rule in rules:
        n, h, k = counts.totals(rule, exclude_cluster)
        stats[rule] = (n, h, k)
        family_n[table.family(rule)] += n
        family_h[table.family(rule)] += h
    out = {}
    for rule in rules:
        n, h, k = stats[rule]
        fam = table.family(rule)
        q = family_h[fam] / family_n[fam] if family_n[fam] else 0.0
        tested = n >= table.min_pairs and k >= table.min_clusters
        p = (h + table.pseudo * q) / (n + table.pseudo) if tested else q
        out[rule] = {"p": p, "tested": tested, "n": n, "h": h, "clusters": k, "family_rate": q}
    return out


# ---------------------------------------------------------------- the score of K1 and P2

def wilson(h: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """The 95 percent Wilson interval of a proportion."""
    if n == 0:
        return (0.0, 1.0)
    p = h / n
    denominator = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / denominator
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denominator
    return (max(0.0, centre - half), min(1.0, centre + half))


class Ranker:
    """K1 and P2 for one track, from the rule pairs and the training labels."""

    def __init__(self, track: str, table: RuleTable | None = None, exclude_sources: tuple[str, ...] = ()):
        """`exclude_sources` leaves out every rule of the named sources (an engine folder, for the registered leave-one-engine-out models)."""
        self.track = track
        self.table = table or RuleTable()
        self.library = TrackLibrary(track)
        self.labels = TrainingLabels(track, self.library)
        pairs = load_rule_pairs(track, self.table)
        if exclude_sources:
            unknown = set(exclude_sources) - set(sources_of(self.table, track))
            assert not unknown, f"sources that the track does not have: {sorted(unknown)}"
            pairs = pairs[~pairs["rule"].map(lambda r: self.table.rules[r]["source"] in exclude_sources)]
        self.pairs = parent_pairs(pairs, self.library)
        self.counts = RuleCounts(self.pairs, self.labels)
        self._records: dict[str | None, dict[str, dict]] = {}
        by_gene = {gene: sub for gene, sub in self.pairs.groupby("gene")}
        self._by_gene = by_gene

    def records_for(self, gene: str) -> dict[str, dict]:
        """The records for a gene: the cluster of a training gene is left out."""
        cluster = self.labels.cluster_of.get(gene)
        if cluster not in self._records:
            self._records[cluster] = records(self.counts, self.table, self.track, cluster)
        return self._records[cluster]

    def rank_gene(self, gene: str) -> dict[str, float]:
        """The K1 score of every parent that a rule reaches for a gene (negative below every unlisted item, positive above)."""
        sub = self._by_gene.get(gene)
        if sub is None or sub.empty:
            return {}
        rec = self.records_for(gene)
        scores: dict[str, float] = {}
        negative: dict[str, float] = {}
        for rule, group in sub.groupby("rule"):
            if self.table.rules[rule]["sign"] < 0:
                for parent, strength in zip(group["parent"], group["score"]):
                    negative[parent] = max(negative.get(parent, 0.0), float(strength))
                continue
            n = len(group)
            rank = group["score"].rank(ascending=False, method="min").to_numpy()
            order = np.ones(n) if n == 1 else 1.0 - (rank - 1.0) / (n - 1.0)
            for parent, o in zip(group["parent"], order):
                value = rec[rule]["p"] + self.table.order_weight * float(o)
                if value > scores.get(parent, 0.0):
                    scores[parent] = value
        for parent, strength in negative.items():
            scores[parent] = -(1.0 + strength)
        return scores

    def popularity(self, gene: str) -> dict[str, float]:
        """1e-9 times the log of one plus the number of training clusters in which an item is a positive, leaving out the cluster of the gene."""
        own = self.labels.cluster_of.get(gene)
        out = {}
        for parent, clusters in self.labels.positive_clusters.items():
            k = len(clusters - {own})
            if k > 0:
                out[parent] = 1e-9 * math.log1p(k)
        return out

    def scores_for(self, genes, popularity: bool = False) -> pd.DataFrame:
        """Rows (gene, intervention_id, score) of every form of every listed parent, for the scorer."""
        rows = []
        for gene in sorted(genes):
            scores = self.rank_gene(gene)
            if popularity:
                for parent, value in self.popularity(gene).items():
                    scores.setdefault(parent, value)
            for parent, value in scores.items():
                for tid in self.library.forms.get(parent, [parent]):
                    rows.append((gene, tid, round(value, 12)))
        return pd.DataFrame(rows, columns=["gene", "intervention_id", "score"])

    def track_record(self) -> pd.DataFrame:
        """The table shown to readers: for every positive rule, the pairs and true treatments on the training labels, with the 95 percent interval and the record."""
        rec = records(self.counts, self.table, self.track)
        rows = []
        for rule in self.table.positive_rules(self.track):
            n, h, k = self.counts.totals(rule)
            low, high = wilson(h, n)
            r = rec[rule]
            rows.append({"rule": rule, "family": self.table.family(rule), "pairs": n, "true_treatments": h, "clusters": k, "hit_rate": round(h / n, 4) if n else "",
                         "interval_low": round(low, 4), "interval_high": round(high, 4), "tested": r["tested"], "record": round(r["p"], 4)})
        return pd.DataFrame(rows)


BAR = 0.05   # a predicted lead is shown in the main list only if its rule is tested and its record is at least this (protocol section 4.6)


def above_the_bar(record: dict) -> bool:
    """True when a rule is tested and its record is at least 1 in 20; an untested rule never passes, whatever its family says."""
    return bool(record["tested"]) and record["p"] >= BAR


def write_scope(out_dir: Path, track: str) -> Path:
    """The scope file that the frozen scorer reads: the library of the track, the gene universe of the engines, unlisted items at 0."""
    scope = {"genes_file": "universe_genes.txt", "libraries": [LIBRARY_NAME[track]], "unlisted_score": 0.0,
             "mechanism_classes": ["other", "chaperone_or_stabilizer", "substrate_reduction_or_blocking", "product_replacement_or_bypass", "cofactor_or_vitamin_responsive"],
             "notes": "Ranker K1 of version 5: the best past record of the rules that point at the item; no fitted weight."}
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "universe_genes.txt").write_bytes(UNIVERSE_FILE.read_bytes())
    path = out_dir / "scope.json"
    path.write_text(json.dumps(scope, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


def read_gzip_lines(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return handle.read().splitlines()
