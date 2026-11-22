"""Route finder on the extended Human-GEM (atlas tool).

Reads the SBML of the extended model (plain or gzip), builds a directed metabolite graph over reactions and finds the cheapest
routes between two metabolites.  Currency metabolites (ATP, NADH, H2O, CoA ...) never connect two steps; hubs are penalised.
A route is a hypothesis about biochemistry in a model, not a measurement; every step carries its Human-GEM reaction id and genes.
"""
from __future__ import annotations

import gzip
import heapq
import math
import re as _re
from collections import defaultdict
from pathlib import Path

import libsbml

# Metabolites that never carry a route (names without compartment).  They are cofactors, leaving groups or bulk species.
CURRENCY = {
    "H+", "H2O", "CoA", "ATP", "NADP+", "NADPH", "ADP", "Pi", "O2", "NAD+", "NADH", "Na+", "PPi", "AMP", "HCO3-", "FAD", "FADH2", "CO2", "H2O2",
    "NH3", "SAM", "SAH", "PAP", "chloride", "K+", "Ca2+", "Mg2+", "Fe2+", "Fe3+", "Zn2+", "Cu2+", "Mn2+", "L-carnitine", "cholesterol", "GSH", "GSSG",
    "UDP", "GDP", "CDP", "CMP", "IDP", "dTDP", "TDP", "UMP-leaving", "acyl-carrier protein", "thioredoxin", "reduced thioredoxin", "ubiquinol", "ubiquinone",
    "ferricytochrome c", "ferrocytochrome c", "FMN", "FMNH2",
}
# Metabolites that may carry a route only when nothing else is available (cost added).
SOFT = {
    "glutamate": 3.0, "glutamine": 3.0, "AKG": 3.0, "pyruvate": 2.0, "acetyl-CoA": 2.5, "acetate": 1.5, "aspartate": 3.0, "alanine": 2.5, "glycine": 2.5, "serine": 2.5,
    "UTP": 0.5, "CTP": 0.5, "GTP": 0.5, "UMP": 0.3, "GMP": 0.3, "lactate": 2.0, "citrate": 2.0, "oxaloacetate": 2.0, "malate": 2.0, "fumarate": 2.0, "succinate": 2.0,
    "sulfate": 0.5, "PAPS": 0.0, "glycerol-3-phosphate": 1.5, "sn-glycerol-3-phosphate": 1.5, "formate": 2.0, "methionine": 1.5, "cysteine": 1.5,
}
EXCHANGE_COMP = "e"

# Reactions never used on a supply route: promiscuous side activities and reverse directions of cleavage enzymes (filled from QA, see atlas_v3/qa).
# Each entry is (gene set, species name that identifies the reaction, why).
# Conversions that exist in the model only as the written direction of a reaction whose physiological direction is the opposite.
EXCLUDED_CONVERSIONS = {("5,6-Dihydrouracil", "uracil"), ("galactitol", "galactose"), ("lactose-6-phosphate", "lactose"),
                        ("ribose-5-phosphate", "ribose"),   # ribokinase backwards: ribose-5-phosphate is not dephosphorylated to ribose
                        ("ribose", "ribitol")}              # the model assigns this reduction to aldehyde dehydrogenases (ALDH1A3, ALDH3A1 and others), which oxidise aldehydes
# Symbols that Human-GEM lists next to the real catalyst because of overlapping gene models (cementum protein 1 beside AMDHD2, APOBEC4 beside CDA).
GENE_ARTEFACTS = {"CEMP1": "AMDHD2", "APOBEC4": "CDA"}
EXCLUDED_GENE_PREFIXES = ("UGT", "SULT")   # conjugation reactions (glucuronidation, sulfation) are not reversible in cells, so they never carry a supply route
ROUTE_EXCLUSIONS = [
    ({"UGP2"}, "alpha-D-galactose-1-phosphate", "promiscuous side activity of UGP2; the physiological step is GALT"),
    ({"NPL"}, "N-acetylneuraminate", "N-acetylneuraminate pyruvate-lyase cleaves sialic acid; it does not make it"),
    ({"PKLR", "PKM"}, "PEP", "pyruvate kinase accepts nucleoside diphosphates in vitro, but NME kinases are the physiological catalysts"),
    ({"UPRT"}, "uracil", "human uracil phosphoribosyltransferase activity is unproven; uracil is salvaged by uridine phosphorylase and uridine kinase"),
    ({"HPRT1"}, "xanthine", "HPRT1 acts on hypoxanthine and guanine; xanthine is at most a minor substrate"),
]

_NUC_RE = _re.compile(r"^(d?[ACGUT]|dU|I|X|dI)(MP|DP|TP)$")
# Pyrimidine and guanine nucleotides may carry a route only for nucleoside or nucleotide nutrients; inosine and deoxy forms never do.
NUC_ALLOWED = {"UMP", "UDP", "UTP", "CMP", "CDP", "CTP", "GMP", "GDP", "GTP"}
# Macromolecule and redox pools (tRNA, RNA, DNA, thioredoxin): a reaction that uses them as co-substrate must not link its other species.
_POOL_RE = _re.compile(r"tRNA|thioredoxin|^RNA$|^DNA$")


def is_nucleotide(name: str) -> bool:
    return bool(_NUC_RE.match(name))


def nuc_base(name: str):
    """Base letter of a nucleotide name (UDP -> U, dCTP -> C), or None."""
    m = _NUC_RE.match(name)
    return m.group(1).lstrip("d") if m else None


# Species the cell supplies without limit when a route is checked for stoichiometric consistency (names without compartment).
# The NAD family is reached as NAD+ only: letting NADH, NADP+ and NADPH connect steps would pair co-substrates of every dehydrogenase.
COFACTOR_FAMILY = {"FAD": {"FAD", "FMN"}, "FMN": {"FAD", "FMN"}, "NAD+": {"NAD+"}, "CoA": {"CoA"}, "pyridoxal-phosphate": set(), "thiamin-PP": set(), "THF": {"THF", "dihydrofolate"}}
COFACTOR_ROUTE_TARGET = {"NADH": "NAD+", "NADP+": "NAD+", "NADPH": "NAD+"}   # reached from NAD+ by NADK and by cellular redox reactions
# Carbon hubs and amino acids never carry a supply route as intermediates (they may be its source or target).
FORBIDDEN_INTERMEDIATES = {"glutamate", "glutamine", "AKG", "pyruvate", "acetyl-CoA", "aspartate", "alanine", "glycine", "serine", "lactate", "citrate", "oxaloacetate", "malate",
                           "fumarate", "succinate", "formate", "methionine", "cysteine", "glycerol-3-phosphate", "sn-glycerol-3-phosphate", "acetate", "PEP", "malonyl-CoA"}
FREE_FOR_CHECK = {"glutamine", "glutamate", "AKG", "pyruvate", "acetyl-CoA", "PEP", "aspartate", "glycine", "serine", "malonyl-CoA", "formate", "cysteine", "glucose-6-phosphate", "glucose-1-phosphate", "fructose-6-phosphate", "UDP-glucose", "PRPP", "ribose-5-phosphate", "ribose-1-phosphate"}


def _strip(s: str, prefix: str) -> str:
    return s[len(prefix):] if s.startswith(prefix) else s


class Model:
    def __init__(self, path: Path, gene_ids_tsv: Path | None = None):
        path = Path(path)
        sym_of: dict[str, str] = {}
        if gene_ids_tsv is not None and Path(gene_ids_tsv).exists():
            for ln in Path(gene_ids_tsv).read_text(encoding="utf-8").splitlines()[1:]:
                f = ln.split("\t")
                if len(f) >= 2 and f[1].startswith("ENSG"):
                    sym_of["G_" + f[1]] = f[0]
        text = (gzip.open(path, "rt", encoding="utf-8").read() if path.suffix == ".gz" else path.read_text(encoding="utf-8"))
        doc = libsbml.readSBMLFromString(text)
        m = doc.getModel()
        fbc = m.getPlugin("fbc")
        label = {}
        for i in range(fbc.getNumGeneProducts()):
            g = fbc.getGeneProduct(i)
            nm = g.getName() or g.getLabel() or _strip(g.getId(), "G_")
            label[g.getId()] = sym_of.get(g.getId(), nm) if nm == g.getId() else nm
        params = {p.getId(): p.getValue() for p in m.getListOfParameters()}
        self.gene_symbol: dict[str, str] = dict(label)
        self.species: dict[str, dict] = {}
        for i in range(m.getNumSpecies()):
            s = m.getSpecies(i)
            self.species[_strip(s.getId(), "M_")] = {"name": s.getName(), "comp": s.getCompartment()}
        self.reactions: dict[str, dict] = {}
        for i in range(m.getNumReactions()):
            r = m.getReaction(i)
            rp = r.getPlugin("fbc")
            lb = params.get(rp.getLowerFluxBound(), -1000.0)
            ub = params.get(rp.getUpperFluxBound(), 1000.0)
            gpr = ""
            genes: list[str] = []
            if rp.isSetGeneProductAssociation():
                gpr = rp.getGeneProductAssociation().getAssociation().toInfix()
                for gid in sorted(set(_tok for _tok in gpr.replace("(", " ").replace(")", " ").split() if _tok.startswith("G_"))):
                    genes.append(label.get(gid, _strip(gid, "G_")))
                for art, comp in GENE_ARTEFACTS.items():
                    if art in genes and comp in genes:
                        genes.remove(art)
                for gid, sym in label.items():
                    gpr = gpr.replace(gid, sym)
            subs = [(_strip(x.getSpecies(), "M_"), x.getStoichiometry()) for x in r.getListOfReactants()]
            prods = [(_strip(x.getSpecies(), "M_"), x.getStoichiometry()) for x in r.getListOfProducts()]
            self.reactions[_strip(r.getId(), "R_")] = {"name": r.getName(), "subs": subs, "prods": prods, "lb": lb, "ub": ub, "gpr": gpr, "genes": sorted(set(genes))}
        self.name_deg: dict[str, int] = defaultdict(int)
        for rid, r in self.reactions.items():
            names = {self.species[s]["name"] for s, _ in r["subs"] + r["prods"] if s in self.species}
            for n in names:
                self.name_deg[n] += 1

    def sname(self, sid: str) -> str:
        return self.species[sid]["name"]

    def is_exchange(self, rid: str) -> bool:
        r = self.reactions[rid]
        allsp = r["subs"] + r["prods"]
        return len(allsp) == 1 and self.species[allsp[0][0]]["comp"] == EXCHANGE_COMP


class Graph:
    """Directed graph over species ids. Edge = (to, reaction id, direction (+1 forward, -1 reverse), cost)."""

    def __init__(self, model: Model, banned_genes: set[str] | None = None, hub_alpha: float = 1.0, hub_floor: int = 5, extra_currency: set[str] | None = None,
                 allow_names: set[str] | None = None):
        self.m = model
        self.hub_alpha, self.hub_floor = hub_alpha, hub_floor
        nuc_names = {n for n in model.name_deg if is_nucleotide(n)}
        pool_names = {n for n in model.name_deg if _POOL_RE.search(n)}
        self.currency = (CURRENCY | nuc_names | pool_names | (extra_currency or set())) - (allow_names or set())
        self.banned_genes = banned_genes or set()
        self.adj: dict[str, list[tuple[str, str, int]]] = defaultdict(list)
        self.edge_pen: dict[str, float] = {}      # tie-break between parallel reactions of one step: the plainest reaction, then the one with the most catalysing genes
        self.phosphotransfer: set[str] = set()    # reversible reactions that only move a phosphate between nucleotides (NDP kinase, adenylate kinase): no direction is the unusual one
        self.skipped_banned = 0
        for rid, r in model.reactions.items():
            if model.is_exchange(rid) or rid.startswith("DM_"):
                continue
            if self.banned_genes and self.banned_genes & set(r["genes"]):
                self.skipped_banned += 1      # strict knockout, as in the flux model: every reaction whose rule names the gene is removed, isozymes included
                continue
            if not r["genes"] and not rid.startswith("MCX_") and not any(model.sname(a) == model.sname(b) for a, _ in r["subs"] for b, _ in r["prods"] if a in model.species and b in model.species):
                continue                      # gene-less reactions that are not transport, diffusion or a curated patch row (MCX_) are gap-fills; they never carry a route
            if r["genes"] and all(g.startswith(EXCLUDED_GENE_PREFIXES) for g in r["genes"]):
                continue
            if any(set(r["genes"]) == gs and any(model.sname(sid) == nm for sid, _ in r["subs"] + r["prods"]) for gs, nm, _ in ROUTE_EXCLUSIONS):
                continue
            parts = {model.sname(s) for s, _ in r["subs"] + r["prods"] if s in model.species} - self.currency
            self.edge_pen[rid] = 1e-4 * max(0, len(parts) - 2) + 1e-5 * (10 - min(len(r["genes"]), 9))
            if all(is_nucleotide(model.sname(s)) or model.sname(s) in ("H+", "H2O", "Pi") for s, _ in r["subs"] + r["prods"] if s in model.species):
                self.phosphotransfer.add(rid)
            for direction, frm, to in ((1, r["subs"], r["prods"]), (-1, r["prods"], r["subs"])):
                if direction == 1 and r["ub"] <= 0:
                    continue
                if direction == -1 and r["lb"] >= 0:
                    continue
                f = [s for s, _ in frm if s in model.species and model.sname(s) not in self.currency]
                t = [s for s, _ in to if s in model.species and model.sname(s) not in self.currency]
                is_transport = bool({model.sname(a) for a in f} & {model.sname(b) for b in t})   # same species on both sides: transport or antiport
                # a phosphate donor (UTP, GTP) leaves as its diphosphate: that product is a leaving group, not a conversion product of the other substrate
                donors = {model.sname(s) for s, _ in frm if s in model.species and is_nucleotide(model.sname(s))}
                leaving = {d[:-2] + "DP" for d in donors if d.endswith("TP")} | {d[:-2] + "MP" for d in donors if d.endswith("DP")}
                # a reaction that only moves a phosphate between nucleotides (UDP + CDP to UMP + CTP) keeps every base: a step is real only between nucleotides of the same base
                bases_in = sorted(nuc_base(model.sname(s)) for s, _ in frm if s in model.species and is_nucleotide(model.sname(s)))
                bases_out = sorted(nuc_base(model.sname(s)) for s, _ in to if s in model.species and is_nucleotide(model.sname(s)))
                phosphate_exchange = len(bases_in) >= 2 and bases_in == bases_out
                for a in f:
                    for b in t:
                        if a == b:
                            continue
                        na, nb = model.sname(a), model.sname(b)
                        if is_transport and na != nb:
                            continue          # antiport partners are not on a route (UMP is not made from UDP-glucose by SLC35A2)
                        if (na, nb) in EXCLUDED_CONVERSIONS:
                            continue
                        if nb in leaving and nuc_base(na) != nuc_base(nb):
                            continue          # for example deoxycytidine to UDP through the UTP-dependent kinase DCK
                        if phosphate_exchange and is_nucleotide(na) and is_nucleotide(nb) and nuc_base(na) != nuc_base(nb):
                            continue          # for example UDP to CTP through the exchange of a phosphate between UDP and CDP
                        self.adj[a].append((b, rid, direction))

    def node_cost(self, sid: str) -> float:
        n = self.m.sname(sid)
        deg = self.m.name_deg.get(n, 1)
        c = 1.0
        if deg > self.hub_floor:
            c += self.hub_alpha * math.log10(deg / self.hub_floor)
        c += SOFT.get(n, 0.0)
        return c

    REVERSE_PENALTY = 0.75

    def routes(self, sources: list[str], targets: set[str], k: int = 1, max_steps: int = 8, ban_reactions: set[str] | None = None):
        """Cheapest routes from any source species to any target species; up to k routes that share no reaction (successive bans)."""
        out = []
        banned = set(ban_reactions or ())
        for _ in range(k):
            best = self._dijkstra(sources, targets, banned, max_steps)
            if best is None:
                break
            out.append(best)
            banned |= {rid for _, rid, _ in best["steps"]}
        return out

    def _dijkstra(self, sources, targets, banned, max_steps):
        end_names = {self.m.sname(x) for x in list(sources) + list(targets)}
        pq = []
        dist = {}
        prev = {}
        for s in sources:
            dist[(s, 0)] = 0.0
            heapq.heappush(pq, (0.0, s, 0))
        while pq:
            d, u, n = heapq.heappop(pq)
            if dist.get((u, n), 1e18) < d - 1e-12:
                continue
            if u in targets and n > 0:
                path = []
                cur = (u, n)
                while cur in prev:
                    pu, rid, direction = prev[cur]
                    path.append((pu[0], rid, direction, cur[0]))
                    cur = pu
                path.reverse()
                return {"cost": d, "species": [path[0][0]] + [p[3] for p in path], "steps": [(p[0], p[1], p[2]) for p in path]}
            if n >= max_steps:
                continue
            for v, rid, direction in self.adj.get(u, ()):
                if rid in banned:
                    continue
                if v not in targets and self.m.sname(v) in FORBIDDEN_INTERMEDIATES and self.m.sname(v) not in end_names:
                    continue
                c = 1.0 if v in targets else self.node_cost(v)
                if direction == -1 and self.m.reactions[rid]["lb"] < 0 and self.m.reactions[rid]["ub"] > 0 and rid not in self.phosphotransfer:
                    c += self.REVERSE_PENALTY       # a reversible step used backwards is less likely to be the physiological one
                c += self.edge_pen.get(rid, 0.0)
                nd = d + c
                key = (v, n + 1)
                if nd < dist.get(key, 1e18) - 1e-12:
                    dist[key] = nd
                    prev[key] = ((u, n), rid, direction)
                    heapq.heappush(pq, (nd, v, n + 1))
        return None


def describe_route(model: Model, route: dict) -> list[dict]:
    """Readable steps: from-name, to-name, reaction id, genes, gpr, direction."""
    sp = route["species"]
    out = []
    for i, (frm, rid, direction) in enumerate(route["steps"]):
        r = model.reactions[rid]
        to = sp[i + 1]
        out.append({"from": model.sname(frm), "from_comp": model.species[frm]["comp"], "to": model.sname(to), "to_comp": model.species[to]["comp"],
                    "reaction": rid, "reaction_name": r["name"], "direction": direction, "genes": r["genes"], "gpr": r["gpr"]})
    return out


# ---------------------------------------------------------------------------------------------------------------------------
# Stoichiometric check of a route and verified search
# ---------------------------------------------------------------------------------------------------------------------------
def verify_route(model: Model, route: dict, free_names: set[str] | None = None, depleted=None) -> dict:
    """Check that the route's reactions, run alone, make the target from the source in steady state.

    Every species of the route's reactions must have non-negative net production unless it is free (currency, a nucleotide, or one of a few
    co-substrates the cell supplies, FREE_FOR_CHECK); the source is consumed at exactly one unit and the target is maximised.  A pair of species that
    are co-substrate and co-product of one reaction (glucose-1-phosphate and galactose-1-phosphate in GALT, nicotinamide and NAD+ in PARP1) fails,
    because the reaction pair that "links" them cancels or needs a species the route does not make.
    `depleted` is a compiled regular expression for the species that the deficient gene itself supplies (the pyrimidine nucleotides and their sugars for CAD): they are
    never free, so a route may consume one only if it makes it.
    Returns {"ok": bool, "yield": target made per unit source consumed}.
    """
    import numpy as np
    from scipy.optimize import linprog

    free = set(CURRENCY) | FREE_FOR_CHECK | (free_names or set())
    steps = route["steps"]
    chain = set(route["species"])
    src, tgt = route["species"][0], route["species"][-1]
    rids = []
    for _, rid, d in steps:
        if (rid, d) not in rids:
            rids.append((rid, d))
    species = []
    for rid, d in rids:
        r = model.reactions[rid]
        for s, _ in r["subs"] + r["prods"]:
            if s not in species:
                species.append(s)
    idx = {s: i for i, s in enumerate(species)}
    A = np.zeros((len(species), len(rids)))
    for j, (rid, d) in enumerate(rids):
        r = model.reactions[rid]
        for s, c in r["subs"]:
            A[idx[s], j] -= d * c
        for s, c in r["prods"]:
            A[idx[s], j] += d * c
    a_ub, b_ub = [], []
    for s, i in idx.items():
        nm = model.sname(s)
        if s == src or s == tgt:
            continue
        exempt = (nm in free or is_nucleotide(nm)) and not (depleted is not None and depleted.match(nm))
        if exempt and s not in chain:
            continue                                            # free species are exempt only when they are not on the route itself
        a_ub.append(-A[i])                                      # net production >= 0
        b_ub.append(0.0)
    a_eq = [A[idx[src]]]                                        # source consumed at exactly one unit
    b_eq = [-1.0]
    c = -A[idx[tgt]]
    res = linprog(c, A_ub=np.array(a_ub) if a_ub else None, b_ub=np.array(b_ub) if b_ub else None, A_eq=np.array(a_eq), b_eq=np.array(b_eq),
                  bounds=[(0, 1000)] * len(rids), method="highs")
    if res.status != 0:
        return {"ok": False, "yield": 0.0}
    y = float(-res.fun)
    return {"ok": y > 1e-6, "yield": min(y, 1000.0)}


def find_route(model: Model, graph: Graph, sources: list[str], targets: set[str], k: int = 1, max_steps: int = 8, max_search: int = 80, depleted=None):
    """Cheapest stoichiometrically verified routes (up to k, distinct reaction sets), by successive banning of failing steps."""
    from collections import deque

    out, seen_sets = [], set()
    queue = deque([frozenset()])
    tried = set()
    n = 0
    while queue and len(out) < k and n < max_search:
        ban = queue.popleft()
        if ban in tried:
            continue
        tried.add(ban)
        n += 1
        r = graph._dijkstra(sources, targets, set(ban), max_steps)
        if r is None:
            continue
        key = frozenset(rid for _, rid, _ in r["steps"])
        v = verify_route(model, r, depleted=depleted)
        if v["ok"]:
            if key not in seen_sets:
                seen_sets.add(key)
                r["yield"] = v["yield"]
                r["searches"] = n
                out.append(r)
                # look for an alternative that avoids this route's first reactions
                for _, rid, _ in r["steps"]:
                    queue.append(ban | {rid})
        else:
            for _, rid, _ in r["steps"]:
                queue.append(ban | {rid})
    return out


_GRAPH_CACHE: dict = {}


def cached_graph(model: Model, banned_genes: frozenset = frozenset(), allow_names: frozenset = frozenset()) -> Graph:
    key = (id(model), banned_genes, allow_names)
    if key not in _GRAPH_CACHE:
        _GRAPH_CACHE[key] = Graph(model, banned_genes=set(banned_genes), allow_names=set(allow_names))
    return _GRAPH_CACHE[key]
