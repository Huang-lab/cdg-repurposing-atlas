"""Roles, routes and map specs for every row of the CDG nutrient hit table (coordinator tool, part 2 of leads.py)."""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import modelgraph as G  # noqa: E402
import render_svg as RS  # noqa: E402
from leads import (DEGRADATIVE_GENES, DEPLETED_BY_GENE, GENE_ITEM_NOTES, HAZARD, NOT_A_NUTRIENT, NOT_A_SUPPLEMENT, PHOSPHATE_ESTER, NOT_ABSORBED, TOXIC_OR_WASTE, UPTAKE_NOTES, Resources, display_name, item_class, ligand_species, metal_of, nucleotide_sugar_species, parse_notes, pathway_short, tidy_species)  # noqa: E402

SUPPLY_CATEGORIES = {"sugar", "nucleoside or base", "vitamin"}
EXTRA_SUPPLY_NAMES = {"choline", "ethanolamine", "sulfate", "ribitol", "inositol", "glycerol"}
COMPARTMENT_WORD = {"c": "cytosol", "e": "extracellular", "g": "Golgi", "r": "ER", "m": "mitochondrion", "n": "nucleus", "l": "lysosome", "x": "peroxisome"}
GENE_RE = re.compile(r"^[A-Z0-9][A-Za-z0-9\-]+$")


class Builder:
    def __init__(self, res: Resources):
        self.res = res
        self.M = res.model
        self.route_cache = {}
        self.depleted = None          # set per lead: species that the deficient gene supplies (see DEPLETED_BY_GENE)
        self.supply = self._supply_candidates()

    # ---- supply candidates -------------------------------------------------------------------------------------------------
    SUGAR_LIKE = re.compile(r"(mannosamine|neuramin|glucosamine|galactosamine|fucose|xylose|ribitol|mannose|galactose|glucose|lactose|fructose|glucuron)", re.I)

    def _supply_candidates(self):
        out = {}
        for canon_id in {self.res.canon.get(i, i) for i in self.res.lib["intervention_id"]}:
            sid, nm = self.res.item_species(canon_id)
            if not sid:
                continue
            raw = self.res.item_name(canon_id)
            if re.search(r"phosph|-P$|^UDP|^GDP|^CDP|^CMP|^ADP", raw):
                continue                       # sugar phosphates and nucleotide sugars are intermediates, not supplements
            cls = item_class(raw, self.res.families_of(canon_id))
            cat = cls["category"]
            if self.SUGAR_LIKE.search(raw) and cat in ("other", "other nutrient", "sugar"):
                cat = "sugar"
            if cat in SUPPLY_CATEGORIES or raw in EXTRA_SUPPLY_NAMES or cat == "sugar":
                out[canon_id] = (display_name(raw), sid, nm, cat)
        return out

    # ---- routes ------------------------------------------------------------------------------------------------------------
    def allow_for(self, target_name: str, source_name: str) -> frozenset:
        allow = set()
        pat = re.compile(r"(uridine|cytidine|guanosine|adenosine|uracil|cytosine|orotate|UMP|UDP|UTP|CMP|CDP|CTP|GMP|GDP|GTP)", re.I)
        if pat.search(target_name) or pat.search(source_name):
            allow |= set(G.NUC_ALLOWED)
        allow |= G.COFACTOR_FAMILY.get(target_name, set())
        if target_name in G.CURRENCY:
            allow.add(target_name)
        return frozenset(allow)

    def route(self, source_sid: str, target_name: str, ban_genes=frozenset(), comps=("c",), source_name: str = ""):
        key = (source_sid, target_name, ban_genes, comps, self.depleted.pattern if self.depleted else None)
        if key in self.route_cache:
            return self.route_cache[key]
        tg = {s for s in self.res.byname.get(target_name, []) if self.M.species[s]["comp"] in comps}
        out = None
        if tg:
            g = G.cached_graph(self.M, frozenset(ban_genes), self.allow_for(target_name, source_name))
            rs = G.find_route(self.M, g, [source_sid], tg, k=1, max_steps=8, max_search=40, depleted=self.depleted)
            out = rs[0] if rs else None
        self.route_cache[key] = out
        return out

    def route_to_ids(self, source_sid: str, target_ids: frozenset, ban_genes=frozenset(), source_name: str = "", target_name: str = ""):
        key = (source_sid, tuple(sorted(target_ids)), ban_genes, self.depleted.pattern if self.depleted else None)
        if key in self.route_cache:
            return self.route_cache[key]
        g = G.cached_graph(self.M, frozenset(ban_genes), self.allow_for(target_name, source_name))
        rs = G.find_route(self.M, g, [source_sid], set(target_ids), k=1, max_steps=8, max_search=40, depleted=self.depleted)
        self.route_cache[key] = rs[0] if rs else None
        return self.route_cache[key]

    def steps_of(self, route: dict) -> list[dict]:
        """Readable steps with transport pairs of one species collapsed; compartment changes kept as small notes."""
        desc = G.describe_route(self.M, route)
        out = []
        for d in desc:
            same = d["from"] == d["to"]
            genes = d["genes"]
            if same and not genes:
                continue                                    # diffusion between compartments
            gap = (not genes) and not same
            out.append({"from": d["from"], "to": d["to"], "from_comp": d["from_comp"], "to_comp": d["to_comp"], "genes": genes, "transport": same, "reaction": d["reaction"], "gap": gap})
        return out

    def chain_nodes(self, route, source_label: str, source_type="supp", source_sub="supplement", end_is_target=True):
        """Nodes and edge labels for a feeder chain. The target (last species) is not part of the chain; it is the attach node."""
        steps = self.steps_of(route)
        if len(steps) > 5:      # keep the first two and last two steps; the middle is summarised
            mid = steps[2:-2]
            gs = sorted({g for st in mid for g in st["genes"]})
            steps = steps[:2] + [{"from": mid[0]["from"], "to": f"+{len(mid)} steps", "from_comp": "c", "to_comp": "c", "genes": gs[:3], "transport": False, "reaction": "collapsed"}] + steps[-2:]
        nodes = [{"label": tidy_species(source_label) if len(source_label) > 17 else source_label, "type": source_type, "sub": source_sub, "tip": source_label}]
        labels = []
        gene_label = lambda st: "/".join(g + "?" if g in UPTAKE_NOTES else g for g in st["genes"]) if st["genes"] else ("enzyme unknown" if st.get("gap") else "")  # noqa: E731  a question mark marks an uptake step that is the model's annotation
        for k, st in enumerate(steps):
            last = k == len(steps) - 1
            if last and end_is_target:
                final_label = gene_label(st)
                break
            if st["transport"]:
                # an uptake or compartment transport step: the node is the same species in the new compartment
                nodes.append({"label": tidy_species(st["to"]), "type": "met", "sub": COMPARTMENT_WORD.get(st["to_comp"], st["to_comp"])})
            else:
                nodes.append({"label": tidy_species(st["to"]), "type": "met"})
            labels.append(gene_label(st))
        else:
            final_label = ""
        if not steps:
            final_label = ""
        return nodes, labels, final_label

    # ---- metal chain -------------------------------------------------------------------------------------------------------
    def ion_chain(self, ion: str | None, comp: str):
        """Transport steps for a metal from the extracellular space to compartment `comp` (list of (from comp, to comp, genes))."""
        if not ion:
            return None
        edges = defaultdict_list()
        for rid, r in self.M.reactions.items():
            sp = [(s, self.M.species[s]["comp"]) for s, _ in r["subs"] + r["prods"] if s in self.M.species and self.M.sname(s) == ion]
            subs_c = {self.M.species[s]["comp"] for s, _ in r["subs"] if s in self.M.species and self.M.sname(s) == ion}
            prods_c = {self.M.species[s]["comp"] for s, _ in r["prods"] if s in self.M.species and self.M.sname(s) == ion}
            if not sp or not r["genes"]:
                continue
            for a in subs_c:
                for b in prods_c:
                    if a != b:
                        genes_ = [x for x in r["genes"] if not (ion == "Mg2+" and x in ("SLC41A1", "SLC41A2"))]       # exporters, not importers
                        if not genes_:
                            continue
                        if r["ub"] > 0:
                            edges[a].append((b, genes_, rid))
                        if r["lb"] < 0:
                            edges[b].append((a, genes_, rid))
        # BFS from e to comp
        from collections import deque
        q = deque([("e", [])])
        seen = {"e"}
        while q:
            c, path = q.popleft()
            if c == comp:
                return path
            for nxt, genes, rid in edges.get(c, []):
                if nxt not in seen:
                    seen.add(nxt)
                    q.append((nxt, path + [(c, nxt, genes)]))
        return None


def defaultdict_list():
    from collections import defaultdict
    return defaultdict(list)


COMP_OF_TEXT = [("Golgi", "g"), ("Endoplasmic", "r"), ("Cytoplasm", "c"), ("Cytosol", "c"), ("Mitochond", "m"), ("Lysosom", "l"), ("Nucle", "n"), ("Peroxisom", "x")]


def gene_comp_fn(res: Resources, gene: str) -> str:
    try:
        t = str(res.rescue.loc[gene, "compartment"])
    except KeyError:
        return "c"
    for key, c in COMP_OF_TEXT:
        if key.lower() in t.lower():
            return c
    return "c"


def route_string(first: str, steps: list[dict]) -> str:
    """Route as text: 'A →[GENE] B →[GENE] C' means GENE converts A into B."""
    out = first
    for st in steps:
        g = "/".join(st["genes"][:3]) + (f"+{len(st['genes']) - 3}" if len(st["genes"]) > 3 else "") if st["genes"] else ("enzyme unknown" if st.get("gap") else "transport")
        out += f" →[{g}] {tidy_species(st['to'])}"
    return out


def clean_participant(name: str) -> str:
    n = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", str(name))).strip()
    n = re.sub(r"^(a|an) ", "", n)
    if len(n) > 30 or "{" in n or "->" in n:
        if "ceramide" in n.lower():
            return "glycosphingolipid"
        if "protein" in n.lower() or "N(4)" in n or "Asn" in n:
            return "glycoprotein acceptor"
        return "glycan acceptor"
    return n


# ----------------------------------------------------------------------------------------------------------------------------
# Lead record
# ----------------------------------------------------------------------------------------------------------------------------
EV_FLAGS = [("UniProt cofactor", "uniprot_cofactor"), ("Km-shifting variant", "km_variant"), ("reaction product", "product"), ("pathway end product", "pathway_end_product"),
            ("transported substrate", "transported"), ("pathway member", "pathway_member"), ("CTD or annotation tier", "tier"), ("bypass model", "bypass"),
            ("reaction adjacency", "adjacency")]
ROLE_PRIORITY = ["transported", "precursor_transported", "bypass", "product", "cofactor", "substrate", "participant", "pathway_member", "ctd_only", "generic"]


def safety_text(res: Resources, element: str | None) -> str | None:
    if not element:
        return None
    s = res.safety[res.safety["family"].astype(str).str.lower() == element.lower()]
    if s.empty:
        return None
    r = s.iloc[0]
    unit = re.search(r"(mg|µg|ug|g)\s*/\s*d", str(r["quote"]))
    unit = unit.group(0).replace(" ", "") if unit else "per day"
    flag = {"dose_limited_ul": "tolerable upper intake level", "dose_limited_safe_level": "safe level of intake", "no_ul_defined": "no upper level defined", "not_in_source": "not in the EFSA overview"}.get(r["flag"], r["flag"])
    if r["flag"] == "not_in_source":
        return "The EFSA overview has no entry for this element."
    if pd_isna(r["adult_value"]):
        return f"EFSA overview: {flag}."
    return f"EFSA adult {flag}: {float(r['adult_value']):g} {unit}; the limits for children are lower."


NAD_FAMILY = {"NAD+", "NADH", "NADP+", "NADPH"}


def amplification_evidence(gene: str) -> str:
    """What is known about substrate amplification for the carrier: it is shown for some variants of two carriers only."""
    if gene in ("SLC35C1", "SLC35A2"):
        return "shown for some SLC35C1 variants, variable for SLC35A2"
    return f"reported for some SLC35C1 variants and variably for SLC35A2, not shown for {gene}"


def lower_cap(current, new):
    """The lower of two tier caps (A above B above C above D); a cap never raises a tier."""
    return new if current is None or "ABCD".index(new) > "ABCD".index(current) else current


def pd_isna(x):
    return x != x or x is None or x == ""


ALIASES = {"pi": "phosphate", "ppi": "diphosphate", "magnesium(2+)": "magnesium(2+)", "mg(2+)": "magnesium(2+)", "atp": "atp", "adp": "adp", "udp": "udp", "gdp": "gdp",
           "n-acetylneuraminate": "aceneuramate", "pep": "phosphonatoenolpyruvate", "phosphoenolpyruvate": "phosphonatoenolpyruvate"}   # ChEBI and UniProt names that differ from the library names


def _norm_name(n: str) -> str:
    """Name without charge, stereo prefixes and punctuation, so that UDP-alpha-D-galactose(2-) matches UDP-galactose."""
    n = str(n).lower()
    n = re.sub(r"\(\d?[+-]\)$", "", n)
    n = re.sub(r"\b(alpha|beta)-[dl]-", "", n)
    n = re.sub(r"\b[dl]-", "", n)
    n = re.sub(r"\b(aldehydo|keto)-", "", n)
    n = n.replace("zwitterion", "")
    return re.sub(r"[^a-z0-9]+", "", n)


def uniprot_side(res: Resources, gene: str, raw_name: str, spname: str | None, extra_names: list[str] | None = None) -> str | None:
    """Side (substrate or product) of an item among the UniProt/Rhea participants of the gene's reactions, matched by normalised name."""
    pr = res.partic[res.partic["gene"] == gene]
    if pr.empty:
        return None
    keys = {_norm_name(x) for x in [raw_name, spname or "", ALIASES.get(raw_name.lower(), "")] + list(extra_names or []) if x}
    keys.discard("")
    for _, r in pr.iterrows():
        nm = _norm_name(r["chebi_name"])
        if nm in keys:
            return str(r["side"]) if str(r["side"]) in ("substrate", "product") else "substrate"
    return None


def evidence_flags(ev: str) -> list[str]:
    return [k for text, k in EV_FLAGS if text in (ev or "")]


def lane_from_reaction(rx: dict, gene: str, sub_note: str):
    S = [tidy_species(n) for _, n in rx["subs"]][:2]
    P = [tidy_species(n) for _, n in rx["prods"]][:2]
    return S, P


def build_lead(B: Builder, row) -> dict:
    res, M = B.res, B.M
    gene = row["gene"]
    B.depleted = DEPLETED_BY_GENE.get(gene)
    canon = res.canon.get(row["intervention_id"], row["intervention_id"])
    raw_name = res.item_name(canon)
    name = display_name(raw_name)
    fam = res.families_of(canon)
    cls = item_class(raw_name, fam)
    sid, spname = res.item_species(canon)
    notes = res.notes.get((gene, canon), "")
    atoms = parse_notes(notes)
    ctx = res.gene_context(gene)
    ev = str(row["evidence"])
    flags = evidence_flags(ev)
    flags_present = set(flags)
    metal = metal_of(raw_name)
    element = metal[0] if metal else None
    ion = metal[1] if metal else None
    if spname is None and ion:
        spname = ion          # a metal without an exchange mapping in the library (zinc atom) is matched to the model's ion species
    gcomp = gene_comp_fn(res, gene)
    nonrx = [r for r in ctx["reactions"] if not r["transport"]]
    trans = [r for r in ctx["reactions"] if r["transport"]]
    S_names = {n for r in nonrx for _, n in r["subs"]}
    P_names = {n for r in nonrx for _, n in r["prods"]}
    all_subs = {n for r in nonrx for n in r["all_subs"]}
    all_prods = {n for r in nonrx for n in r["all_prods"]}
    roles: list[str] = []
    detail: dict = {}
    r_names = lambda r: set(r["all_subs"]) | set(r["all_prods"])  # noqa: E731
    if spname and any(spname in r_names(r) for r in trans):
        roles.append("transported")
        detail["transport_reaction"] = next(r for r in trans if spname in r_names(r))
    elif "transported" in flags_present or any(a["kind"] == "tier" and a["source"] == "transported_substance" for a in atoms):
        roles.append("transported")
    if "bypass" in flags_present:
        roles.append("bypass")
    up_side = uniprot_side(res, gene, raw_name, spname, res.item_names_all(canon))
    model_prod = bool(spname and spname in P_names)
    model_only_claim = bool(spname and up_side is None and "adjacency" in flags_present
                            and not flags_present & {"product", "pathway_end_product", "uniprot_cofactor"} and spname not in (G.FORBIDDEN_INTERMEDIATES | G.CURRENCY)
                            and (spname in S_names or spname in P_names or spname in all_subs or spname in all_prods))   # hubs are absent from the UniProt participant table, so their absence says nothing
    model_sub = bool(spname and spname in S_names)
    if up_side == "product" and model_sub and not model_prod:
        model_sub, model_prod = False, True          # the model writes this reversible step in the direction opposite to UniProt (dihydroorotate in CAD)
    elif up_side == "substrate" and model_prod and not model_sub:
        model_sub, model_prod = True, False
    if model_prod or "product" in flags_present or "pathway_end_product" in flags_present:
        roles.append("product")
    tier_atoms = [a for a in atoms if a["kind"] == "tier"]
    COF_SOURCES = ("cofactor_comment", "binding_ligand", "activity_regulation", "activity_activator", "activity_regulator_unsigned", "cosubstrate_cofactor")
    cof_atoms = [a for a in tier_atoms if a["source"] in COF_SOURCES]
    prec_atoms = [a for a in tier_atoms if a["source"] == "precursor_of_transported"]
    if prec_atoms:
        roles.append("precursor_transported")
        detail["precursor_atoms"] = prec_atoms
    if cof_atoms or "uniprot_cofactor" in flags_present:
        roles.append("cofactor")
        detail["cofactor_atoms"] = cof_atoms
    # a substrate claim needs an irreversible model reaction: many Human-GEM steps are written in the direction opposite to the physiological one
    irrev_sub = bool(spname) and any(spname in {n for _, n in r["subs"]} and not r["reversible"] for r in nonrx)
    if model_sub and (irrev_sub or up_side == "substrate"):
        roles.append("substrate")
    elif model_sub:
        roles.append("participant")
        detail["participant_side"] = "substrate"
        detail["participant_source"] = "reversible step in the model"
    elif spname and (spname in all_subs or spname in all_prods) and "adjacency" in flags_present:
        roles.append("participant")
        detail["participant_side"] = "substrate" if spname in all_subs else "product"
    elif "adjacency" in flags_present and up_side:
        roles.append("participant")
        detail["participant_side"] = up_side
        detail["participant_source"] = "UniProt reaction"
    elif "adjacency" in flags_present:
        roles.append("participant")
        detail["participant_side"] = "unspecified"
    if "pathway_member" in flags_present:
        roles.append("pathway_member")
    only_ctd = tier_atoms and all(a["source"].startswith("ctd") for a in tier_atoms) and not any(r in roles for r in ("transported", "bypass", "product", "cofactor", "substrate", "participant", "pathway_member"))
    if only_ctd:
        roles.append("ctd_only")
    if not roles:
        roles.append("generic" if str(row["evidence_class"]).startswith(("generic", "weak")) else "adjacent_unresolved")
    primary = next((r for r in ROLE_PRIORITY if r in roles), roles[0])
    if primary == "product" and "cofactor" in roles and any(a["source"] == "activity_activator" for a in cof_atoms):
        primary = "cofactor"          # an enzyme activator that the enzyme also makes (glucose-1,6-bisphosphate for PGM1) is read as an activator
    degradative = DEGRADATIVE_GENES.get(gene) if (primary == "product" and cls["actionability"] != "bulk") else None
    if degradative:
        primary = "participant"            # the defect of a degradative enzyme stores the substrate; its product is not what is lacking
        roles = [r for r in roles if r != "product"] + ["participant"]
        detail["participant_side"] = "product"
    untraced = bool(primary == "participant" and set(roles) <= {"participant", "pathway_member"} and detail.get("participant_side") == "unspecified"
                    and detail.get("participant_source") is None and spname and spname not in G.FORBIDDEN_INTERMEDIATES)
    untraced_scope = ("the extended Human-GEM (the UniProt table used here leaves out currency species)" if spname in G.CURRENCY else "UniProt or the extended Human-GEM, as read here")
    ion_participant = False
    if cls["category"] == "metal" and primary in ("substrate", "participant", "adjacent_unresolved"):
        primary = "cofactor"
        ion_participant = True
    lead = {"gene": gene, "item": name, "item_raw": raw_name, "ion_participant": ion_participant, "item_synonyms": res.item_names_all(canon)[:8], "canon": canon, "category": cls["category"], "actionability": cls["actionability"], "actionability_note": cls["actionability_note"],
            "roles": roles, "primary_role": primary, "evidence_class": row["evidence_class"], "release_rank": int(row["release_rank"]),
            "specific_rank": (int(row["specific_rank"]) if row["specific_rank"] != "" else None), "model_species": spname, "in_model": ctx["in_model"],
            "notes": atoms, "element": element}
    scene = None
    explain: list[str] = []
    caveats: list[str] = []
    supply_alts: list[dict] = []
    g_label = gene

    # ---- main lane context -------------------------------------------------------------------------------------------------
    def main_lane(rx_pref=None):
        """Substrate, gene and product nodes of the gene's principal reaction (model or UniProt)."""
        rxs = nonrx
        if rx_pref:
            pref = [r for r in rxs if any(n == rx_pref for _, n in r["subs"] + r["prods"])]
            rxs = pref or rxs
        rxs = [r for r in rxs if r["subs"] and r["prods"]] or rxs
        if rxs:
            r = rxs[0]
            subs_, prods_ = r["subs"], r["prods"]
            # follow the UniProt physiological direction when it disagrees with the orientation written in the model (reversible reactions)
            if spname and up_side == "product" and any(n == spname for _, n in subs_) and not any(n == spname for _, n in prods_):
                subs_, prods_ = prods_, subs_
            elif spname and up_side == "substrate" and any(n == spname for _, n in prods_) and not any(n == spname for _, n in subs_):
                subs_, prods_ = prods_, subs_
            r = dict(r, subs=subs_, prods=prods_)
            S = [tidy_species(clean_participant(n)) for _, n in subs_][:2]
            P = [tidy_species(clean_participant(n)) for _, n in prods_][:2]
            return S, P, r
        # UniProt reaction participants
        pr = res.partic[res.partic["gene"] == gene]
        if len(pr):
            rr = pr.iloc[0]["reaction"]
            if isinstance(rr, str) and " = " in rr:
                left, right = rr.split(" = ", 1)
                keep = lambda side: [clean_participant(x) for x in side.split(" + ") if x.strip() not in ("H(+)", "H2O", "phosphate", "diphosphate", "O2", "CO2")][:2]  # noqa: E731
                return keep(left), keep(right), None
        return [], [], None

    def gene_node(sub=None):
        return {"label": g_label, "type": "gene", "sub": sub or ("enzyme, deficient" if nonrx else ("transporter, deficient" if trans else "deficient"))}

    blocked = ctx["blocked"]

    def obj_name(o):
        return re.sub(r"\[[a-z]\]$", "", o)
    uniq_blocked = []
    for o in sorted(blocked, key=lambda o: (0 if o.startswith(("GDP", "UDP", "CMP", "Dol", "LLO", "CTP", "UTP", "PAPS")) else 1, o)):
        if obj_name(o) not in uniq_blocked:
            uniq_blocked.append(obj_name(o))
    outcome_label = ("loses " + ", ".join(uniq_blocked[:3]) + (f" +{len(uniq_blocked) - 3}" if len(uniq_blocked) > 3 else "")) if uniq_blocked else None
    lead["blocked_objectives"] = uniq_blocked

    def outcome_node(default_label):
        if outcome_label:
            return {"label": outcome_label, "type": "out", "sub": "in the flux model"}
        return {"label": default_label, "type": "out", "sub": "downstream pathway"}

    def lane_enzyme(attach_species: str | None = None, mark_product: str | None = None, rx_pref=None, sub_note=None):
        S, P, rx = main_lane(rx_pref)
        path = []
        edges = []
        s_label = " + ".join(S) if S else "substrates"
        path.append({"label": s_label, "type": "met"})
        path.append(gene_node(sub_note))
        p_label = " + ".join(P) if P else "product"
        pnode = {"label": p_label, "type": "met"}
        path.append(pnode)
        path.append(outcome_node(pathway_short(res.rescue.loc[gene, "pathway_category"]) if gene in res.rescue.index else "glycosylation"))
        edges = [{"style": "solid"}, {"style": "blocked"}, {"style": "solid"}]
        return path, edges, rx, S, P

    # ---- scenes ----------------------------------------------------------------------------------------------------------
    atoms_km = [a for a in atoms if a["kind"] == "km"]
    km_sentence = None
    shared_pool = False       # NAD(P), CoA, FAD or FMN: a pool shared by hundreds of enzymes
    if atoms_km:
        a = atoms_km[0]
        if a["near"] is None:
            km_sentence = a["text"]
        elif a["p"] is not None and a["p"] < 0.05 and a["total"] >= 5:
            km_sentence = (f"{a['near']} of {a['total']} disease missense variants {'lies' if a['near'] == 1 else 'lie'} within 6 angstrom of the {a['ligand']} site (p = {a['p']:.2g}): disease variants cluster at the site, "
                           "which does not show that the cofactor rescues them.")
        elif a["total"] is not None and a["total"] < 5:
            km_sentence = f"{a['near']} of {a['total']} disease missense variants {'lies' if a['near'] == 1 else 'lie'} within 6 angstrom of the {a['ligand']} site (p = {a['p']:.2g}): fewer than 5 variants are known, too few to say whether they cluster at the site."
        else:
            km_sentence = f"{a['near']} of {a['total']} disease missense variants {'lies' if a['near'] == 1 else 'lie'} within 6 angstrom of the {a['ligand']} site (p = {a['p']:.2g}): no enrichment that supports cofactor responsiveness."

    transport_special = None
    precursor_cap = None
    if primary == "transported":
        comps0 = set()
        for r2 in trans:
            if spname and spname in r_names(r2):
                comps0 |= {M.species[s]["comp"] for s, _ in M.reactions[r2["id"]]["subs"] + M.reactions[r2["id"]]["prods"] if s in M.species and M.sname(s) == spname}
        if gene.startswith("SLC35") and spname and re.match(r"^[ACGU]MP$", spname) and "g" in comps0:
            transport_special = "counter"          # the antiport partner of a nucleotide sugar: it leaves the lumen as the sugar enters
        elif cls["actionability"] == "bulk":
            transport_special = "bulk"
        elif not comps0:
            transport_special = "no_reaction"
    if primary == "precursor_transported":
        atom = detail["precursor_atoms"][0]
        if atom["strength"] != "experimental":
            precursor_cap = "B"            # a salvage precursor of a nucleotide sugar that the carrier moves only on non-experimental evidence
        pick = nucleotide_sugar_species(atom["ligand"])
        if pick and pick not in res.byname:
            pick = None
        comps = set()
        for r2 in trans:
            if pick and pick in {n for _, n in r2["subs"]}:
                comps |= {M.species[s]["comp"] for s, _ in M.reactions[r2["id"]]["subs"] + M.reactions[r2["id"]]["prods"] if s in M.species and M.sname(s) == pick}
        if not comps:
            comps = {gcomp if gcomp != "c" else "g"}
        dst_comp = "g" if "g" in comps else (sorted(comps - {"c"})[0] if comps - {"c"} else "g")
        label_t = tidy_species(pick) if pick else tidy_species(atom["ligand"])
        cons = []
        if pick:
            cg = set()
            for rid, r in M.reactions.items():
                if M.is_exchange(rid) or not r["genes"]:
                    continue
                if any(s in M.species and M.sname(s) == pick and M.species[s]["comp"] == dst_comp for s, _ in r["subs"]) and not ({M.sname(s) for s, _ in r["subs"]} & {M.sname(s) for s, _ in r["prods"]}):
                    cg.update(r["genes"])
            cg.discard(gene)
            cons = sorted(cg, key=lambda x: (x not in res.cdg_genes, x))
        path = [{"label": label_t, "type": "target", "sub": "cytosol, made from the precursor"}, gene_node("transporter, deficient"),
                {"label": label_t, "type": "met", "sub": COMPARTMENT_WORD.get(dst_comp, dst_comp) + " lumen"},
                {"label": ("used by " + ", ".join(cons[:3]) + (f" +{len(cons) - 3}" if len(cons) > 3 else "")) if cons else "downstream glycosylation", "type": "out"}]
        feeders = []
        r_ = B.route(sid, pick, source_name=name) if (sid and pick) else None
        if r_:
            nodes, labels, final_label = B.chain_nodes(r_, name)
            feeders.append({"side": "below", "attach": 0, "chain": nodes, "edge_labels": labels, "final_label": final_label})
            steps = B.steps_of(r_)
            lead["route_text"] = route_string(name, steps)
            lead["route_genes"] = sorted({g_ for s in steps for g_ in s["genes"]})
            explain.append(f"{name} is a salvage precursor of {label_t}, the nucleotide sugar that {gene} moves into the {COMPARTMENT_WORD.get(dst_comp, dst_comp)}: {lead['route_text']}.")
        else:
            feeders.append({"side": "below", "attach": 0, "chain": [{"label": name, "type": "supp", "sub": "supplement"}], "edge_labels": [], "final_label": ""})
            explain.append(f"UniProt records {name} as a salvage precursor of {label_t}, which {gene} transports; no route was computed in the model.")
        explain.append(f"This is substrate amplification: it can help only a carrier with residual activity and a Km above the cytosolic concentration of its substrate ({amplification_evidence(gene)}); it cannot help a null allele.")
        scene = {"kind": "precursor_transport", "pathway": path, "edges": [{"style": "solid"}, {"style": "blocked"}, {"style": "solid"}], "feeders": feeders}
    elif primary == "transported" and transport_special:
        label_t = tidy_species(spname) if spname else name
        if transport_special == "bulk":
            lead["primary_role"] = "participant"
        if transport_special == "counter":
            lum = COMPARTMENT_WORD.get("g", "Golgi") + " lumen"
            path = [{"label": label_t, "type": "met", "sub": lum}, gene_node("antiporter, deficient"), {"label": label_t, "type": "met", "sub": "cytosol"}, {"label": "partner of the nucleotide sugar", "type": "out"}]
            scene = {"kind": "transport", "pathway": path, "edges": [{"style": "solid"}, {"style": "blocked"}, {"style": "solid"}], "feeders": []}
            explain.append(f"{gene} is an antiporter: it carries a nucleotide sugar into the {lum} and sends {label_t} back to the cytosol, so {label_t} is the counter-substrate and not what the lumen lacks.")
            explain.append(f"A higher cytosolic {label_t} would compete with the nucleotide sugar for the carrier instead of helping it.")
            caveats.append(f"{label_t} is exchanged for the nucleotide sugar: raising it can compete with the import that the defect already limits.")
        else:
            first = {"label": name, "type": "supp", "sub": "bulk species" if transport_special == "bulk" else "supplement"}
            scene = {"kind": "annotation", "pathway": [first, gene_node(), outcome_node("downstream use")],
                     "edges": [{"style": "dash", "label": "transport record"}, {"style": "blocked"}], "feeders": []}
            if transport_special == "bulk":
                explain.append(f"{name} is listed as a transported or hydrolysed substance of {gene}; it is a bulk energy species, so the listing comes from the annotation and is not a lead.")
            else:
                subj = element if (element and cls["category"] == "metal") else name        # a salt supplies the ion that UniProt lists
                is_salt = bool(element and re.match(rf"{element}(\([IV]+\))? (?!atom)[a-z]", name.lower()))
                salt = f" ({name} is a salt that supplies it)" if is_salt else ""
                explain.append(f"UniProt lists {subj} as a transported substance of {gene}{salt}; the extended Human-GEM has no transport reaction for it, so the direction and the compartments are not drawn and the lead rests on the annotation alone.")
    elif primary == "transported":
        sp = spname
        label_t = tidy_species(sp) if sp else name
        # which compartments does the gene move the species between?
        comps = set()
        for r2 in trans:
            if sp and sp in r_names(r2):
                comps |= {M.species[s]["comp"] for s, _ in M.reactions[r2["id"]]["subs"] + M.reactions[r2["id"]]["prods"] if s in M.species and M.sname(s) == sp}
        if "e" in comps and "c" in comps:
            src_comp, dst_comp = "e", "c"           # plasma membrane uptake
        else:
            src_comp = "c"
            others = comps - {"c", "e"}
            dst_comp = "g" if "g" in others else (gcomp if gcomp in others else (sorted(others)[0] if others else (gcomp if gcomp != "c" else "g")))
        cons_genes = set()
        if sp:
            for rid, r in M.reactions.items():
                if M.is_exchange(rid) or not r["genes"]:
                    continue
                if any(s in M.species and M.sname(s) == sp and M.species[s]["comp"] == dst_comp for s, _ in r["subs"]) and not (
                        {M.sname(s) for s, _ in r["subs"]} & {M.sname(s) for s, _ in r["prods"]}):
                    cons_genes.update(r["genes"])
        cons_genes.discard(gene)
        cons = sorted(cons_genes, key=lambda x: (x not in res.cdg_genes, x))
        dst_word = {"c": "cytosol", "e": "extracellular space"}.get(dst_comp, COMPARTMENT_WORD.get(dst_comp, dst_comp) + " lumen")
        path = [{"label": label_t, "type": "met", "sub": COMPARTMENT_WORD.get(src_comp, src_comp)}, gene_node("transporter, deficient"),
                {"label": label_t, "type": "target", "sub": dst_word},
                {"label": ("used by " + ", ".join(cons[:3]) + (f" +{len(cons) - 3}" if len(cons) > 3 else "")) if cons else "downstream use", "type": "out"}]
        edges = [{"style": "solid"}, {"style": "blocked"}, {"style": "solid"}]
        feeders = []
        if cls["actionability"] == "supplement" and src_comp == "c" and ion:
            chain = B.ion_chain(ion, "c")
            feeders.append({"side": "below", "attach": 0, "chain": [{"label": name, "type": "supp", "sub": "supplement"}], "edge_labels": [], "final_label": "/".join(chain[0][2]) if chain else ""})
        elif cls["actionability"] == "supplement" and src_comp == "e":
            path[0] = {"label": name, "type": "supp", "sub": "supplement, outside the cell"}
        elif cls["actionability"] == "supplement":
            feeders.append({"side": "below", "attach": 0, "chain": [{"label": name, "type": "supp", "sub": "supplement"}], "edge_labels": [], "final_label": ""})
        elif cls["actionability"] == "participant":
            alts = supply_routes(B, spname, name, avoid=gene, category=cls["category"])
            supply_alts = alts
            if alts:
                feeders.append(feeder_from_alt(B, alts[0], attach=0))
        scene = {"kind": "transport", "pathway": path, "edges": edges, "feeders": feeders}
        if src_comp == "e":
            explain.append(f"{gene} imports {label_t} from the extracellular space into the cytosol" + (f", where {', '.join(cons[:4])} use or release it" if cons else "") + ".")
            if raw_name in TOXIC_OR_WASTE:
                explain.append(f"{name} is a toxic end product and not something the cell lacks, so a higher outside concentration would not help.")
            else:
                explain.append("Loss of the importer lowers cellular supply; a higher outside concentration can partly compensate if the transporter has residual activity or another importer takes over.")
        else:
            explain.append(f"{gene} moves {label_t} from the cytosol into the {dst_word}" + (f", where {', '.join(cons[:4])} use it" if cons else "") + ".")
            explain.append(f"Loss of the transporter starves the lumen of this species. Raising the cytosolic supply (substrate amplification) can help only a carrier with residual activity and a Km above the cytosolic concentration of its substrate ({amplification_evidence(gene)}); it cannot help a null allele.")
    elif primary in ("bypass", "product", "substrate", "participant"):
        rx_pref = spname if spname and (spname in P_names or spname in S_names) else None
        path, edges, rx, S, P = lane_enzyme(rx_pref=rx_pref)
        feeders = []
        target_names = [n for _, n in (rx["prods"] if rx else []) if n not in G.FORBIDDEN_INTERMEDIATES] if primary in ("bypass", "product") else [n for _, n in (rx["subs"] if rx else [])]
        route_found = None
        direct = spname is not None and (spname in target_names or bool(degradative))     # a product of a degradative enzyme gets no supply route
        target_idx = 2 if primary in ("bypass", "product") else 0
        if primary in ("participant",):
            side = detail.get("participant_side", "substrate")
            target_idx = 0 if side == "substrate" else 2
            target_names = [spname] if spname else []
        if direct:
            path[target_idx]["type"] = "supp" if cls["actionability"] == "supplement" else "target"
            path[target_idx]["sub"] = "supplement" if cls["actionability"] == "supplement" else (("product" if target_idx == 2 else "substrate") + " of " + gene)
            if model_only_claim:
                explain.append(f"The extended Human-GEM lists {name} as {'a product' if target_idx == 2 else 'a substrate'} of a reaction of {gene} ({(rx or {}).get('name', 'reaction')}); UniProt does not, so this is a model annotation.")
            else:
                explain.append(f"{name} is itself {'a product' if target_idx == 2 else 'a substrate'} of {gene} ({(rx or {}).get('name', 'reaction')}).")
        elif sid and cls["actionability"] == "supplement" and (target_names or primary == "bypass"):
            fx = res.flux.get((gene, canon))
            restored_names = []
            ids = frozenset()
            if primary == "bypass" and fx:
                ids = frozenset(res.objective_species[o] for o in fx["restored"] if o in res.objective_species and not o.startswith(("biomass", "RXN")))
                restored_names = sorted({re.sub(r"\[[a-z]\]$", "", o) for o in fx["restored"] if o in res.objective_species and not o.startswith(("biomass", "RXN"))})
            if primary == "bypass" and ids:
                # the flux model claims that the objectives it lost are restored, so the route is searched to those species first (the product of a reversible step is ambiguous)
                r_ = B.route_to_ids(sid, ids, ban_genes=frozenset({gene}), source_name=name)
                if r_:
                    route_found = (r_, "restored objectives")
                    reached = tidy_species(M.sname(r_["species"][-1]))
                    target_idx = 3          # the route joins the downstream node, which names the restored species; the product of the deficient step stays as written
                    path[3] = {"label": reached, "type": "target", "sub": f"restores {len(restored_names)} lost objectives"}
                    lead["restored_objectives"] = restored_names
            if route_found is None:
                for tn in target_names:
                    r_ = B.route(sid, tn, ban_genes=frozenset({gene}) if primary in ("bypass", "product") else frozenset(), source_name=name)
                    if r_ and (route_found is None or r_["cost"] < route_found[0]["cost"]):
                        route_found = (r_, tn)
            if fx:
                lead["uptake_route"] = fx["uptake"]
                if fx["uptake"] in ("gapfilled_unknown",):
                    caveats.append("The model reaches this nutrient through a gap-filled uptake step (no known transporter).")
            if route_found:
                r_, tn = route_found
                nodes, labels, final_label = B.chain_nodes(r_, name)
                if tn != "restored objectives":
                    path[target_idx]["type"] = "target"
                    path[target_idx]["sub"] = "missing product" if target_idx == 2 else "accumulating substrate"
                feeders.append({"side": "below", "attach": target_idx, "chain": nodes, "edge_labels": labels, "final_label": final_label})
                steps = B.steps_of(r_)
                route_text = route_string(name, steps)
                lead["route_text"] = route_text
                lead["route_cost"] = round(r_["cost"], 2)
                lead["route_genes"] = sorted({g_ for s in steps for g_ in s["genes"]})
                if primary in ("bypass", "product") and tn == "restored objectives":
                    rs_ = lead.get("restored_objectives", [])
                    explain.append(f"{name} reaches {tidy_species(M.sname(r_['species'][-1]))} without passing {gene}: {route_text}.")
                    obj_txt = ", ".join(rs_[:6]) + (" and others" if len(rs_) > 6 else "")
                    reached_ = tidy_species(M.sname(r_["species"][-1]))
                    if len(rs_) == 1:
                        explain.append(f"In the flux model this restores 1 objective that is lost when {gene} is removed ({obj_txt}).")
                    else:
                        explain.append(f"In the flux model, which allows every route, this restores {len(rs_)} objectives that are lost when {gene} is removed ({obj_txt}); the route above reaches {reached_}, the nearest of them, and the others are reached by branches that the map does not draw.")
                elif primary in ("bypass", "product"):
                    explain.append(f"{name} reaches {tidy_species(tn)}, the product {gene} normally makes, without passing {gene}: {route_text}.")
                    explain.append("The route is a path in the extended Human-GEM, checked for stoichiometric consistency; it shows that the chemistry exists, not that enough flux or uptake occurs in a patient cell.")
                else:
                    explain.append(f"{name} feeds the substrate pool of {gene}: {route_text}.")
            else:
                feeders = []
                if primary in ("bypass", "product"):
                    explain.append(f"No route from {name} to the product of {gene} that avoids {gene} was found in the model; the lead rests on the {'flux model' if primary == 'bypass' else 'annotation'} alone.")
        elif cls["actionability"] == "bulk":
            path[target_idx]["type"] = "target"
            path[target_idx]["sub"] = "bulk species, not a rescue"
        elif cls["actionability"] == "participant" and target_names:
            alts = supply_routes(B, spname, name, avoid=gene if primary in ("bypass", "product") else None, category=cls['category'])
            supply_alts = alts
            path[target_idx]["type"] = "target"
            path[target_idx]["label"] = tidy_species(spname) if spname else path[target_idx]["label"]
            path[target_idx]["sub"] = "participant, not a supplement"
            if alts:
                feeders.append(feeder_from_alt(B, alts[0], attach=target_idx))
                explain.append(f"{name} cannot be given as such. Precursors that reach it in the model: " + "; ".join(f"{a['supplement']} ({a['route_text']})" for a in alts[:3]) + ".")
            else:
                explain.append(f"{name} cannot be given as such, and no supplement in the library reaches it in the model within five steps.")
        scene = {"kind": primary, "pathway": path, "edges": edges, "feeders": feeders}
        if primary == "substrate" and not model_only_claim:
            caveats.append(f"{name} is a substrate of {gene}: adding it does not bypass the block and can raise the substrate pool.")
        if primary == "participant":
            if untraced:
                caveats.append(f"Listed through the ranker's reaction-adjacency feature, but no reaction of the gene in {untraced_scope} contains this species, so the link cannot be traced; it is not a rescue.")
            else:
                caveats.append("A participant of the gene's reaction (substrate, product or leaving group). It is listed because the ranker uses reaction adjacency; it is not a rescue, and raising a substrate or a product can worsen the block instead of relieving it.")
    elif primary == "cofactor":
        path, edges, rx, S, P = lane_enzyme()
        lig_atom = cof_atoms[0] if cof_atoms else None
        lig_name = ligand_species(lig_atom["ligand"]) if lig_atom else (ion or None)
        ligand_text = lig_atom["ligand"] if lig_atom else name
        feeders = []
        if ion and cls["category"] == "metal":
            chain = B.ion_chain(ion, gcomp if gcomp in ("g", "r") else "c")
            nodes = [{"label": name, "type": "supp", "sub": "supplement"}]
            labels = []
            if chain:
                for k, (a, b, genes) in enumerate(chain):
                    labels.append("/".join(genes))
                    last = k == len(chain) - 1
                    nodes.append({"label": f"{tidy_species(ion)} ({COMPARTMENT_WORD.get(b, b)})", "type": "cof" if last else "met", "sub": "UniProt cofactor" if last else None})
                feeders.append({"side": "above", "attach": 1, "chain": nodes, "edge_labels": labels, "final_label": "binds"})
            else:
                nodes.append({"label": f"{tidy_species(ion)} bound", "type": "cof", "sub": "UniProt cofactor"})
                feeders.append({"side": "above", "attach": 1, "chain": nodes, "edge_labels": [""], "final_label": "binds"})
        elif lig_name and lig_name != spname and (sid is not None or cls["category"] == "vitamin"):
            rt = G.COFACTOR_ROUTE_TARGET.get(lig_name, lig_name)
            direct = rt == spname          # the item is already the species that cells convert into the ligand (NAD+ for NADP+): there is no route to search
            pool_only = (not direct) and spname in NAD_FAMILY and lig_name in NAD_FAMILY      # NADH, NADPH and NAD+ are one pool that cells interconvert
            r_ = B.route(sid, rt, source_name=name) if (sid is not None and not direct and not pool_only) else None
            if not r_ and pool_only:
                feeders.append({"side": "above", "attach": 1, "chain": [{"label": name, "type": "supp", "sub": "participant"}, {"label": tidy_species(lig_name), "type": "cof", "sub": "active form; UniProt cofactor"}],
                                "edge_labels": ["same pool"], "edge_styles": ["dash"], "final_label": "binds"})
            elif not r_ and direct:
                feeders.append({"side": "above", "attach": 1, "chain": [{"label": name, "type": "supp", "sub": "participant"}, {"label": tidy_species(lig_name), "type": "cof", "sub": "active form; UniProt cofactor"}],
                                "edge_labels": ["NADK / redox"], "final_label": "binds"})
                explain.append(f"{name} is the direct precursor of {tidy_species(lig_name)} inside cells (NAD kinase and redox reactions); cells make it from vitamin precursors rather than take it up as such.")
            elif not r_:
                feeders.append({"side": "above", "attach": 1, "chain": [{"label": name, "type": "supp", "sub": "supplement"}, {"label": tidy_species(lig_name), "type": "cof", "sub": "active form; UniProt cofactor"}],
                                "edge_labels": ["same vitamin family"], "edge_styles": ["dash"], "final_label": "binds"})
                explain.append(f"No route from {name} to {tidy_species(lig_name)} was found in the model within eight steps; the link to this cofactor is by vitamin family only.")
            if r_:
                nodes, labels, final_label = B.chain_nodes(r_, name)
                if rt != lig_name:
                    nodes.append({"label": tidy_species(rt), "type": "met", "sub": "cytosol"})
                    labels = labels + [final_label]
                    final_label = "NADK / redox"
                nodes.append({"label": tidy_species(lig_name), "type": "cof", "sub": "active form; UniProt cofactor"})
                labels = labels + [final_label]
                feeders.append({"side": "above", "attach": 1, "chain": nodes, "edge_labels": labels, "final_label": "binds"})
                steps = B.steps_of(r_)
                route_text = route_string(name, steps)
                lead["route_text"] = route_text
                lead["route_genes"] = sorted({g_ for s in steps for g_ in s["genes"]})
        elif cls["actionability"] == "participant" and (spname or lig_name):
            tsp = lig_name or spname
            alts = supply_routes(B, G.COFACTOR_ROUTE_TARGET.get(tsp, tsp), name, category=cls["category"])
            supply_alts = alts
            if alts:
                nodes, labels, final_label = B.chain_nodes(alts[0]["route"], alts[0]["supplement"])
                nodes.append({"label": tidy_species(tsp), "type": "cof", "sub": "active form; UniProt cofactor"})
                feeders.append({"side": "above", "attach": 1, "chain": nodes, "edge_labels": labels + [final_label], "final_label": "binds"})
                lead["route_text"] = alts[0]["route_text"]
                lead["route_genes"] = alts[0]["genes"]
                explain.append(f"{name} is made inside cells from a precursor: " + "; ".join(f"{a['supplement']} ({a['route_text']})" for a in alts[:2]) + ".")
                rt_end = G.COFACTOR_ROUTE_TARGET.get(tsp, tsp)
                if rt_end != tsp:
                    explain.append(f"The routes end at {tidy_species(rt_end)}; cells make {tidy_species(tsp)} from it by NAD kinase and redox reactions.")
            else:
                feeders.append({"side": "above", "attach": 1, "chain": [{"label": tidy_species(tsp), "type": "cof", "sub": "participant, not a supplement"}], "edge_labels": [], "final_label": "binds"})
                explain.append(f"{name} cannot be given as such, and no vitamin precursor of the library reaches it in the model within eight steps.")
        scene = {"kind": "cofactor", "pathway": path, "edges": edges, "feeders": feeders}
        ev_txt = {"cofactor_comment": "lists it as a cofactor", "binding_ligand": "has it as a binding ligand", "activity_regulation": "lists it as an activity regulator",
                  "cosubstrate_cofactor": "lists it as a cofactor or co-substrate (binding ligand)", "activity_activator": "lists it as an activator of the enzyme",
                  "activity_regulator_unsigned": "lists it as a regulator without giving the direction"}.get(lig_atom["source"], "lists it") if lig_atom else "lists it as a cofactor"
        strength = ("experimental" if lig_atom and lig_atom["strength"] == "experimental" else "non-experimental") if lig_atom else ""
        if ion_participant and not lig_atom:
            if spname in (all_subs | all_prods) or up_side is not None:
                explain.append(f"{name} appears in a reaction of an enzyme encoded by {gene} (reaction adjacency). As an ion it acts as a catalytic or structural cofactor; it is not a substrate pool that a supplement refills.")
            else:
                explain.append(f"{name} is flagged by the ranker's reaction-adjacency feature for {gene}, but no reaction of the gene in UniProt or the extended Human-GEM, as read here, contains it. As an ion it could act as a catalytic or structural cofactor; it is not a substrate pool that a supplement refills.")
        else:
            subj = tidy_species(lig_name) if (lig_name and not ion and (spname is None or lig_name != spname) and lig_name in ("NAD+", "NADH", "NADP+", "NADPH", "CoA", "FAD", "FMN")) else "it"
            explain.append(f"UniProt {ev_txt.replace('lists it', 'lists ' + subj).replace('has it', 'has ' + subj)} for {gene} ({ligand_text}{', ' + strength + ' evidence' if strength else ''}).")
        if lig_atom and lig_atom["source"] == "binding_ligand" and cls["category"] == "metal":
            explain.append("A bound metal is often structural (a zinc finger, for example), and a supplement cannot load a structural site.")
            caveats.append("Bound ligand, not a catalytic cofactor record: the metal may be structural.")
        item_nad = spname if spname in NAD_FAMILY else (raw_name if raw_name in NAD_FAMILY else None)       # NADPH has no exchange species in the library
        if lig_name and (spname is None or lig_name != spname) and lig_name != item_nad and lig_name in ("NAD+", "NADH", "NADP+", "NADPH", "CoA", "FAD", "FMN"):
            pool_member = bool(item_nad and lig_name in NAD_FAMILY and G.COFACTOR_ROUTE_TARGET.get(lig_name, lig_name) != item_nad)
            if pool_member:
                lead["family_only"] = True       # NADH, NADPH and NAD+ are one pool that cells interconvert
            explain.append(f"The annotated ligand is {tidy_species(lig_name)}; {name} is listed because it belongs to the same vitamin family, which is how the ranker links them"
                           + (f". {name} and {tidy_species(lig_name)} are one pyridine nucleotide pool that cells interconvert, so the link rests on the vitamin family." if pool_member else "."))
        if lead.get("route_text") and cls["actionability"] != "participant":
            rt_ = G.COFACTOR_ROUTE_TARGET.get(lig_name or "", lig_name)
            if lig_name and rt_ != lig_name:
                explain.append(f"{name} is converted to {tidy_species(rt_)}: {lead['route_text']}. Cells then make {tidy_species(lig_name)} from {tidy_species(rt_)} (NAD kinase and redox reactions).")
            else:
                explain.append(f"{name} is converted to the active cofactor: {lead['route_text']}.")
        if km_sentence:
            explain.append(km_sentence)
        if lig_atom and lig_atom["source"] == "activity_regulator_unsigned":
            explain.append("The annotation does not say whether the regulator raises or lowers activity; regulators of this kind are often feedback inhibitors, which would make supplementation counterproductive. Check the UniProt entry before any test.")
            caveats.append("Direction of regulation not given: possible feedback inhibitor.")
        else:
            if lig_atom and lig_atom["source"] == "activity_activator":
                explain.append("An activator listed for an enzyme is not necessarily limiting in the cell; supplementation helps only if the enzyme is starved of it or has a variant with weakened binding.")
            else:
                explain.append("A cofactor listed for an enzyme is not necessarily limiting in the cell; supplementation helps only if the enzyme is cofactor-starved or has a variant with weakened binding.")
            if lig_name in ("NAD+", "NADH", "NADP+", "NADPH", "CoA", "FAD", "FMN"):
                caveats.append("Cofactor pools are shared with many enzymes and are rarely limiting for a single one.")
                shared_pool = True
    elif primary == "pathway_member":
        path, edges, rx, S, P = lane_enzyme()
        scene = {"kind": "annotation", "pathway": [{"label": name, "type": "supp", "sub": "supplement"}, gene_node(), outcome_node("downstream glycosylation")],
                 "edges": [{"style": "dash", "label": "pathway record"}, {"style": "blocked"}], "feeders": []}
        explain.append(f"UniProt places {name} in a pathway of which {gene} is a member; there is no reaction-level link to the gene's own step.")
    elif primary == "ctd_only":
        scene = {"kind": "annotation", "pathway": [{"label": name, "type": "supp", "sub": "supplement"}, gene_node(), outcome_node("downstream glycosylation")],
                 "edges": [{"style": "dash", "label": "CTD record"}, {"style": "blocked"}], "feeders": []}
        src = tier_atoms[0]["source"] if tier_atoms else "ctd"
        explain.append(f"The only evidence is a curated record of the Comparative Toxicogenomics Database ({TIER_TXT.get(src, src)}): {name} is reported to change {gene} activity or expression in some experiment.")
        explain.append("Such records come mostly from toxicology studies, say nothing about the direction a patient would need, and carry no mechanism; treat the lead as the weakest class.")
        caveats.append("Weakest evidence class: toxicology-derived record without a mechanism.")
    else:
        explain.append("This item ranks high because it is a base-rate treatment of other metabolic disorders (popularity prior), not because of any evidence for this gene.")
        scene = None
    if not explain:
        if "participant" in roles:
            side = detail.get("participant_side", "unspecified")
            sd = {"substrate": "a substrate", "product": "a product"}.get(side, "a substrate, product or cofactor")
            src = "UniProt/Rhea" if detail.get("participant_source") == "UniProt reaction" else "Human-GEM or UniProt"
            if untraced:
                explain.append(f"{name} is listed through the ranker's reaction-adjacency feature for {gene}; no reaction of the gene in {untraced_scope} contains it. That is the reaction-adjacency baseline, not a rescue claim.")
            else:
                explain.append(f"{name} is listed because it is {sd} of a reaction of an enzyme encoded by {gene} ({src}); that is the reaction-adjacency baseline, not a rescue claim.")
        elif "product" in roles:
            explain.append(f"UniProt lists {name} as a product of a reaction catalysed by {gene}; the gene is not in the extended Human-GEM, so no route from a supplement was computed.")
        elif "cofactor" in roles:
            explain.append(f"UniProt lists {name} as a cofactor or ligand of {gene}.")
        elif "transported" in roles:
            explain.append(f"UniProt lists {name} as a transported substance of {gene}; no transport reaction is in the extended Human-GEM, so no map was drawn.")
        elif primary in ("substrate",):
            explain.append(f"{name} is a substrate of {gene}.")
        elif primary == "adjacent_unresolved":
            explain.append("Listed because it is adjacent to a reaction of this gene (reaction-adjacency baseline); the annotation does not say how.")
    # base-rate flag
    pop = int(row.get("popularity_clusters", 0) or 0)
    lead["popularity"] = pop
    if pop >= 8 and primary not in ("generic",):
        caveats.append(f"A base-rate item ({pop} other disorder clusters use it as a treatment): its rank may owe as much to the prior as to the mechanism.")
    if "enzyme unknown" in (lead.get("route_text") or ""):
        caveats.append("One step of the route has no known human enzyme: the model fills it with a gap-fill of low confidence.")
    if "UPRT" in (lead.get("route_genes") or []) or re.search(r"(?<![A-Za-z0-9])UPRT(?![A-Za-z0-9])", " ".join(explain)):
        caveats.append("A route shown here uses UPRT; human uracil phosphoribosyltransferase activity could not be shown in the earlier validation package.")
    # participants that the gene's own reaction consumes
    if spname and (model_sub and irrev_sub) and cls["actionability"] in ("participant", "supplement") and primary != "substrate" \
            and cls["category"] not in ("cofactor form", "nucleotide", "metal", "bulk species"):
        caveats.append(f"{name} is also a substrate of {gene}: raising it can worsen the block instead of relieving it.")
    nov = str(row.get("shortlist_novelty", ""))
    if nov == "contradicted":
        caveats.append("The earlier prior-art check found this pair contradicted: it is restricted or harmful in patients.")
    # general hazards, absorbability, contradiction by association, uptake annotation, model-only participants
    hz = HAZARD.get(raw_name) or HAZARD.get(element or "") or HAZARD.get(name)
    if hz:
        caveats.append(hz)
    gn = GENE_ITEM_NOTES.get((gene, element or raw_name))
    cap = None
    if gn:
        caveats.append(gn[0])
        if gn[1]:
            cap = lower_cap(cap, gn[1])
    if primary == "bypass" and not lead.get("route_text") and not supply_alts:
        caveats.append("Only the flux model lists this item (the flux method did not pass the sealed test), and no route reaches the product in the model graph.")
        cap = lower_cap(cap, "C")
    if precursor_cap:
        cap = lower_cap(cap, precursor_cap)
    if transport_special == "counter":
        cap = lower_cap(cap, "C")
    if transport_special == "no_reaction":
        cap = lower_cap(cap, "B")          # a transport record without a transport reaction in the model rests on the annotation alone
    if degradative:
        caveats.append(f"{gene} is {degradative}: a defect of such an enzyme mainly stores the substrate, so a deficit of this product is not established and the item is listed through reaction adjacency.")
        cap = lower_cap(cap, "C")
    if raw_name in NOT_ABSORBED:
        caveats.append(NOT_ABSORBED[raw_name])
        cap = lower_cap(cap, "B")
    elif PHOSPHATE_ESTER.search(raw_name) and cls["category"] not in ("nucleotide", "nucleotide sugar", "cofactor form", "bulk species", "metal"):
        caveats.append("A phosphate ester: cells do not take it up as such.")
        cap = lower_cap(cap, "B")
    if raw_name in TOXIC_OR_WASTE:
        cap = lower_cap(cap, "C")
    if NOT_A_SUPPLEMENT.search(raw_name):
        caveats.append("Not a nutrient: a metabolite, conjugate or model species that is neither given nor taken up as such.")
        cap = lower_cap(cap, "C")
    if element in NOT_A_NUTRIENT:
        cap = lower_cap(cap, "C")          # cobalt and nickel have no nutrient role in humans (cobalt only inside vitamin B12)
    contra_names = {}
    for _, hr in res.hits[(res.hits["gene"] == gene) & (res.hits["shortlist_novelty"] == "contradicted")].iterrows():
        cc = res.canon.get(hr["intervention_id"], hr["intervention_id"])
        sp_ = res.item_species(cc)[1]
        if sp_:
            contra_names[sp_] = res.item_name(cc)
    route_species_names = [M.sname(sx) for sx in (route_found[0]["species"] if (primary in ("bypass", "product", "substrate", "participant") and route_found) else [])] if "route_found" in dir() else []
    via = [contra_names[n_] for n_ in route_species_names[1:] if n_ in contra_names and contra_names[n_] != name]
    if via:
        caveats.append(f"{via[0].capitalize()} is restricted or harmful in {gene} deficiency (earlier prior-art check); this item reaches the target through it.")
        cap = lower_cap(cap, "B")
        lead["contradicted"] = True
    if str(row.get("shortlist_novelty", "")) == "contradicted":
        lead["contradicted"] = True
    if lead.get("contradicted"):
        who = name if str(row.get("shortlist_novelty", "")) == "contradicted" else (via[0] if via else name)
        explain.insert(0, f"Caution: the earlier prior-art check found {who.lower()} restricted or harmful in {gene} deficiency; what follows is what the model computes, not a recommendation.")
    shown = set(lead.get("route_genes", []))
    for bracket in re.findall(r"→\[([^\]]+)\]", " ".join(explain)):
        shown |= {re.sub(r"\+\d+$", "", g_) for g_ in bracket.split("/")}
    for g_ in sorted(shown):
        if g_ in UPTAKE_NOTES and UPTAKE_NOTES[g_] not in caveats:
            caveats.append(UPTAKE_NOTES[g_])
    if model_only_claim:
        caveats.append("Only the extended Human-GEM, not UniProt, lists this species for the gene's reaction." if len(res.partic[res.partic["gene"] == gene]) > 0
                       else "Only the extended Human-GEM lists this species for the gene's reaction; the UniProt reaction table has no entry for the gene.")
    if lead.get("family_only"):
        cap = lower_cap(cap, "C")          # a member of the pyridine nucleotide pool that is not the annotated ligand is linked by vitamin family only
    if shared_pool and not (atoms_km and atoms_km[0].get("p") is not None and atoms_km[0]["p"] < 0.05 and (atoms_km[0].get("total") or 0) >= 5):
        cap = lower_cap(cap, "B")      # a shared-pool cofactor without variant enrichment at its site is a weak lead for one enzyme
    lead["cap"] = cap
    # actionability and safety
    if cls["actionability"] == "participant":
        caveats.append(cls["actionability_note"].capitalize() + ".")
    if cls["actionability"] == "bulk":
        caveats.append("Bulk or energy species: not a rescue.")
    st = safety_text(res, element)
    if st:
        caveats.append(st)
    rt_species = [x.strip() for x in re.split(r"→\[[^\]]*\]", lead.get("route_text") or "")][1:-1]
    sup_names = {nm_: disp for (disp, _, nm_, _) in B.supply.values()}
    for sp_ in rt_species:
        for model_name, disp in sup_names.items():
            if tidy_species(model_name) == sp_ and disp.lower() != name.lower() and cls["actionability"] == "supplement" and disp.lower() not in {v.lower() for v in contra_names.values()}:
                caveats.append(f"{name} reaches the target only after conversion to {disp}; {disp} is the more direct supplement for the same route.")
                break
        else:
            continue
        break
    fam_of = lambda x: re.sub(r"\d+$", "", x)  # noqa: E731
    paralogs = sorted({g2 for g2 in lead.get("route_genes", []) if g2 != gene and fam_of(g2) == fam_of(gene) and fam_of(g2)})
    if paralogs:
        caveats.append(f"The route uses {', '.join(paralogs)}, a paralog of {gene}: whether it substitutes in the affected tissue decides the benefit.")
    if any(st.get("gap") for st in (B.steps_of(route_found[0]) if (primary in ("bypass", "product", "substrate", "participant") and 'route_found' in dir() and route_found) else [])):
        caveats.append("One step of the route has no known human enzyme in the model (a gap-filled step); treat the route as a hypothesis.")
    lead["explain"] = [x[:1].upper() + x[1:] for x in explain]
    lead["caveats"] = [x[:1].upper() + x[1:] for x in caveats]
    lead["scene"] = scene
    lead["supply_alternatives"] = supply_alts
    lead["svg"] = RS.render(scene, f"{gene} and {name}") if scene else None
    B.depleted = None
    return lead


TIER_TXT = {"ctd_increase": "expression increased", "ctd_decrease": "expression decreased", "ctd_activity": "activity changed", "ctd_expression": "expression changed"}


PYRIMIDINE_SOURCE = re.compile(r"(uridine|uracil|cytidine|cytosine|orotate|orotic|thymidine|thymine)", re.I)
PURINE_SOURCE = re.compile(r"(adenosine|adenine|guanosine|guanine|inosine|hypoxanthine|xanthosine|xanthine)", re.I)
SUPPLY_FOR = {"nucleotide": {"nucleoside or base"}, "nucleotide sugar": {"sugar"}, "cofactor form": set(), "bulk species": set()}
# activated cofactors are reached only from their own vitamin precursors (names as in the library)
COFACTOR_PRECURSORS = {"NAD+": ["nicotinate", "nicotinamide", "N-ribosylnicotinamide"], "NADH": ["nicotinate", "nicotinamide", "N-ribosylnicotinamide"],
                       "NADP+": ["nicotinate", "nicotinamide", "N-ribosylnicotinamide"], "NADPH": ["nicotinate", "nicotinamide", "N-ribosylnicotinamide"],
                       "CoA": ["pantothenate", "pantetheine"], "FAD": ["riboflavin"], "FMN": ["riboflavin"], "pyridoxal-phosphate": ["pyridoxine", "pyridoxal", "pyridoxamine"],
                       "thiamin-PP": ["thiamin"], "THF": ["folate"], "SAM": ["methionine"], "PAPS": ["sulfate"], "PRPP": ["ribose"]}


def supply_routes(B: Builder, target_name: str | None, target_label: str, avoid: str | None = None, top: int = 3, category: str = "nucleotide sugar") -> list[dict]:
    """Supplements of the library that reach a participant species in the model (cheapest verified routes, one per supplement).

    Which supplements are tried depends on the kind of participant: nucleosides and bases for a nucleotide, sugars for a nucleotide sugar and
    vitamins for an activated cofactor.  Without this restriction a kinase that uses UTP as phosphate donor would link any sugar phosphate to UDP.
    """
    if not target_name:
        return []
    allowed = SUPPLY_FOR.get(category, {"sugar", "nucleoside or base", "vitamin"})
    precursors = COFACTOR_PRECURSORS.get(target_name, []) if category == "cofactor form" else None
    family = None
    if category == "nucleotide" and G.is_nucleotide(target_name):
        family = PYRIMIDINE_SOURCE if G.nuc_base(target_name) in ("U", "C", "T") else PURINE_SOURCE   # no route turns a pyrimidine into a purine or back
    out = []
    for cid, (nm, ssid, _, cat) in B.supply.items():
        if precursors is not None:
            if not any(nm.lower().startswith(p.lower()) for p in precursors):
                continue
        elif cat not in allowed:
            continue
        if family is not None and not family.search(nm):
            continue
        r_ = B.route(ssid, target_name, ban_genes=frozenset({avoid}) if avoid else frozenset(), source_name=nm)
        if r_ and r_["cost"] < 15:
            steps = B.steps_of(r_)
            out.append({"supplement": nm, "cost": round(r_["cost"], 2), "route": r_, "n_steps": len(steps),
                        "route_text": route_string(nm, steps),
                        "genes": sorted({g_ for s in steps for g_ in s["genes"]})})
    out.sort(key=lambda a: (a["cost"], a["supplement"]))
    seen, keep = set(), []
    for a in out:
        k = a["supplement"].lower().replace("d-", "").replace("l-", "")
        if k in seen:
            continue
        seen.add(k)
        keep.append(a)
    return keep[:top]


def feeder_from_alt(B: Builder, alt: dict, attach: int) -> dict:
    nodes, labels, final_label = B.chain_nodes(alt["route"], alt["supplement"])
    return {"side": "below", "attach": attach, "chain": nodes, "edge_labels": labels, "final_label": final_label}
