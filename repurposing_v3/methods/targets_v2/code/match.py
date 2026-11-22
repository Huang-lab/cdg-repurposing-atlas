"""Steps 2-4: collect agents per tier from the sources, reconcile them, apply the direction logic,
and build hits.csv / hits_detailed.csv / gene_coverage.csv / row_coverage.csv.

Runs in cache-only mode (never blocks on the network). Missing ChEMBL pieces are reported, never
silently treated as 'no data'.
"""
from __future__ import annotations

import collections
import csv
import re

import acquire
import fetch
import paralogs as par
import protocol as P
import vocab
from common import RESULTS, log, set_cache_only, set_offline
from inputs import gene_table, load_rows

# ---------------------------------------------------------------------------------------------
# Action normalisation
# ---------------------------------------------------------------------------------------------


def norm_action(source_kind: str, action: str | None, types: list[dict] | None = None, text: str | None = None):
    """Return (canonical_class, effect, raw_label).

    source_kind: 'chembl' (also Open Targets) or 'dgidb'. For DGIdb, `types` is [{'type','directionality'}].
    """
    if source_kind == "dgidb":
        types = types or []
        best = None
        raws = []
        for t in types:
            ty = (t.get("type") or "").strip().lower()
            dr = t.get("directionality")
            raws.append(f"{ty}/{dr}")
            cls, eff = P.DGIDB_TYPE_MAP.get(ty, ("other", 0))
            if dr == "ACTIVATING":
                eff = +1 if eff == 0 else eff
            elif dr == "INHIBITORY":
                eff = -1 if eff == 0 else eff
            cand = (cls, eff, raws[-1])
            if best is None or (best[1] == 0 and eff != 0):
                best = cand
        if best is None:
            return ("untyped", 0, "")
        return (best[0], best[1], ";".join(raws))
    raw = (action or "").strip().upper()
    if raw in P.ACTION_MAP:
        cls, eff = P.ACTION_MAP[raw]
    elif raw == "":
        cls, eff = "untyped", 0
    else:
        cls, eff = "other", 0
    if eff == 0 and text:  # text fallback only for non-informative labels
        for rx, (c2, e2) in P.TEXT_FALLBACK:
            if re.search(rx, text, re.I):
                return (c2, e2, (raw or "NONE") + "+text")
    return (cls, eff, raw or "NONE")


_SALT = re.compile(
    r"\b(HYDROCHLORIDE|HYDROBROMIDE|SODIUM|DISODIUM|POTASSIUM|CALCIUM|ACETATE|TARTRATE|SULFATE|SULPHATE|MESYLATE|MALEATE|"
    r"PHOSPHATE|CITRATE|BROMIDE|CHLORIDE|FUMARATE|SUCCINATE|LIPOSOMAL|TRIHYDRATE|MONOHYDRATE|DIHYDRATE|HYDRATE|FREE ACID|ACID)\b"
)


def norm_name(name: str) -> str:
    n = (name or "").upper()
    n = re.sub(r"\(.*?\)", " ", n)
    n = _SALT.sub(" ", n)
    n = re.sub(r"[^A-Z0-9]+", " ", n).strip()
    return n


_COMP = [("mitochond", "mitochondrion"), ("endoplasmic reticulum", "ER"), ("golgi", "Golgi"), ("lysosom", "lysosome"),
         ("nucle", "nucleus"), ("peroxisom", "peroxisome"), ("secreted", "secreted"), ("cytoplasm", "cytoplasm"), ("cytosol", "cytoplasm"),
         ("cell membrane", "plasma_membrane"), ("endosom", "endosome"), ("vacuol", "vacuole")]


def compartments(text: str) -> set[str]:
    t = (text or "").lower()
    return {lab for key, lab in _COMP if key in t}


def primary_compartment(text: str) -> str:
    """First-listed UniProt subcellular location, coarsened (UniProt lists the principal location first)."""
    t = (text or "").lower().replace("subcellular location:", "")
    best, pos = "", 10**9
    for key, lab in _COMP:
        i = t.find(key)
        if 0 <= i < pos:
            best, pos = lab, i
    return best


def compat_for(row_class: str, cls: str, eff: int, gene: str, target_symbol: str, conflict: bool, tier: str = ""):
    """Return (direction_compatible, note). For T3 the effect is the NET effect on the deficient protein (edge sign x agent action)."""
    if row_class == P.UNRESOLVED:
        return "unresolved", "row direction unresolved/blocked: no judgement possible"
    if conflict:
        return "unresolved", "sources disagree on the sign of the action"
    d = P.COMPAT[row_class][eff]
    if row_class == P.RESTORE and cls == "substrate" and P.SUBSTRATE_NEEDS_EVIDENCE:
        return "unresolved", "substrate of the target: raises flux only if substrate-limited; not an activator"
    if row_class == P.RESTORE and eff < 0:
        rat = P.SUBSTRATE_REDIRECT_RATIONALES.get((gene, target_symbol))
        if rat:
            return "unresolved", f"documented substrate-redirect rationale: {rat}"
        if tier == P.TIER_SIGNED:
            return "no", "net effect on the deficient protein is negative (regulator edge sign x agent action)"
        return "no", "inhibits a protein whose function is deficient; no documented substrate-redirect rationale"
    if row_class == P.REDUCE and eff > 0:
        return "no", "increases activity but the row needs reduction (GNE sialuria: do NOT activate)"
    if eff == 0:
        return "unresolved", "action type not signed (modulator/binder/other/none)"
    return d, ""


# ---------------------------------------------------------------------------------------------
# Context loading (cache-only)
# ---------------------------------------------------------------------------------------------


class Ctx:
    pass


def load_context() -> Ctx:
    set_cache_only({"chembl"})  # ChEMBL is read strictly from the cache; other (fast) sources may fetch once and cache
    c = Ctx()
    c.rows = load_rows()
    c.genes = gene_table(c.rows)
    c.mapping = {m["row_id"]: m for m in vocab.build_mapping()}
    c.genes, c.uni, c.ot, c.dg = acquire.stage_fast()
    c.par_rows, c.ot_par, c.uni_par, c.dg_par = acquire.stage_paralogs(c.genes, c.uni, c.ot)
    c.par_sel = [r for r in c.par_rows if r["selected"]]
    c.par_loc = {(r["gene"], r["paralog"]): (c.uni[c.genes[r["gene"]]["uniprot"]].get("location", ""), c.uni_par.get(r["paralog_uniprot"], {}).get("location", ""))
                 for r in c.par_sel}
    # ChEMBL (may be partially missing)
    c.t1_targets = {g["gene"]: list(c.uni[g["uniprot"]]["chembl_xref"]) for g in c.genes.values()}
    c.t2_targets = {a: list(c.uni_par[a]["chembl_xref"]) for a in {r["paralog_uniprot"] for r in c.par_sel} if a in c.uni_par}
    tier1_tids = sorted({t for v in c.t1_targets.values() for t in v})
    tier2_tids = sorted({t for v in c.t2_targets.values() for t in v} - set(tier1_tids))
    c.all_tids = tier1_tids + tier2_tids
    fetch.MISSING.clear()
    c.chembl_mechs = fetch.chembl_mechanisms(c.all_tids)
    mol_ids = sorted({m["molecule_chembl_id"] for m in c.chembl_mechs} | {m["parent_molecule_chembl_id"] for m in c.chembl_mechs if m.get("parent_molecule_chembl_id")})
    c.chembl_mols = fetch.chembl_molecules(mol_ids) if mol_ids else {}
    c.chembl_acts = fetch.chembl_activities_many(tier1_tids)
    accs = [g["uniprot"] for g in c.genes.values()]
    c.pubchem = fetch.pubchem_many({g["gene"]: {"gene": g["gene"], "uniprot": g["uniprot"], "protein_name": c.uni[g["uniprot"]]["protein_name"]} for g in c.genes.values()})
    c.pharos = fetch.pharos_many(accs)
    c.missing = {k: list(v) for k, v in fetch.MISSING.items()}
    c.tier1_tids = tier1_tids
    return c


# ---------------------------------------------------------------------------------------------
# Claims: one record per (source record). Then reconciled per (gene, tier, target gene, agent)
# ---------------------------------------------------------------------------------------------


def _claim(**kw):
    base = dict(gene="", tier="", target_gene="", target_ensembl="", agent_id="", agent_name="", source="", lineage="",
                action_class="untyped", effect=0, action_raw="", mech_text="", stage="unknown", indications=[], refs=[],
                multi_target=False, extra="", concept_id="")
    base.update(kw)
    return base


def build_claims(c: Ctx) -> list[dict]:
    claims: list[dict] = []
    ens2sym = {g["ensembl"]: g["gene"] for g in c.genes.values()}

    # ---- Open Targets: T1/T1c for panel genes, T2 for paralogs --------------------------------
    def ot_claims(gene, tier_single, tier_multi, target_ens, target_sym, rec):
        out = []
        for r in (rec or {}).get("drugAndClinicalCandidates", {}).get("rows", []) or []:
            d = r["drug"]
            moas = [m for m in (d.get("mechanismsOfAction") or {}).get("rows", []) if any(t["id"] == target_ens for t in m["targets"])]
            inds = [f"{x['disease']['name']}({x['maxClinicalStage']})" for x in (d.get("indications") or {}).get("rows", []) if x.get("disease")]
            stage = P.max_stage(P.stage_from_ot(d.get("maximumClinicalStage")), P.stage_from_ot(r.get("maxClinicalStage")))
            if not moas:
                out.append(_claim(gene=gene, tier=tier_single, target_gene=target_sym, target_ensembl=target_ens, agent_id=d["id"],
                                  agent_name=d["name"], source="OpenTargets", lineage="ChEMBL", stage=stage, indications=inds,
                                  extra="OT lists the pair without a mechanism row for this target"))
            for m in moas:
                cls, eff, raw = norm_action("chembl", m["actionType"], text=m["mechanismOfAction"])
                multi = len(m["targets"]) > 1
                out.append(_claim(gene=gene, tier=tier_multi if multi else tier_single, target_gene=target_sym, target_ensembl=target_ens,
                                  agent_id=d["id"], agent_name=d["name"], source="OpenTargets", lineage="ChEMBL", action_class=cls,
                                  effect=eff, action_raw=raw, mech_text=m["mechanismOfAction"], stage=stage, indications=inds,
                                  multi_target=multi, extra=("multi-target mechanism row: " + ",".join(t["approvedSymbol"] for t in m["targets"])) if multi else ""))
        return out

    for g in c.genes.values():
        claims += ot_claims(g["gene"], P.TIER_DIRECT, P.TIER_COMPLEX, g["ensembl"], g["gene"], c.ot.get(g["ensembl"]))
    for r in c.par_sel:
        claims += ot_claims(r["gene"], P.TIER_PARALOG, P.TIER_PARALOG, r["paralog_ensembl"], r["paralog"], c.ot_par.get(r["paralog_ensembl"]))

    # ---- DGIdb --------------------------------------------------------------------------------
    def dg_claims(gene, tier, target_sym, target_ens, node):
        out = []
        for i in (node or {}).get("interactions", []) or []:
            dr = i["drug"]
            cid = dr["conceptId"] or ""
            agent_id = cid.split(":", 1)[1] if cid.lower().startswith("chembl:") else ""
            cls, eff, raw = norm_action("dgidb", None, types=i["interactionTypes"])
            lin = sorted({s["sourceDbName"] for s in i["sources"]})
            out.append(_claim(gene=gene, tier=tier, target_gene=target_sym, target_ensembl=target_ens, agent_id=agent_id,
                              agent_name=dr["name"], concept_id=cid, source="DGIdb", lineage="|".join(lin), action_class=cls, effect=eff,
                              action_raw=raw, stage="approved" if dr.get("approved") else "unknown",
                              refs=[str(p["pmid"]) for p in i["publications"]],
                              extra=f"concept={cid}; interaction_score={round(i['interactionScore'], 3)}; dgidb_sources={'|'.join(lin)}"))
        return out

    for g in c.genes.values():
        claims += dg_claims(g["gene"], P.TIER_DIRECT, g["gene"], g["ensembl"], c.dg.get(g["gene"]))
    for r in c.par_sel:
        claims += dg_claims(r["gene"], P.TIER_PARALOG, r["paralog"], r["paralog_ensembl"], c.dg_par.get(r["paralog"]))

    # ---- ChEMBL REST mechanisms ---------------------------------------------------------------
    tid2gene = collections.defaultdict(list)
    for gene, tids in c.t1_targets.items():
        for t in tids:
            tid2gene[t].append((gene, P.TIER_DIRECT, gene, c.genes[gene]["ensembl"]))
    par_by_acc = collections.defaultdict(list)
    for r in c.par_sel:
        par_by_acc[r["paralog_uniprot"]].append(r)
    for acc, tids in c.t2_targets.items():
        for t in tids:
            for r in par_by_acc.get(acc, []):
                tid2gene[t].append((r["gene"], P.TIER_PARALOG, r["paralog"], r["paralog_ensembl"]))
    for m in c.chembl_mechs:
        mol = c.chembl_mols.get(m.get("parent_molecule_chembl_id") or m["molecule_chembl_id"]) or c.chembl_mols.get(m["molecule_chembl_id"]) or {}
        parent = m.get("parent_molecule_chembl_id") or m["molecule_chembl_id"]
        name = mol.get("pref_name") or parent
        cls, eff, raw = norm_action("chembl", m.get("action_type"), text=m.get("mechanism_of_action"))
        stage = P.max_stage(P.stage_from_chembl_phase(m.get("max_phase")), P.stage_from_chembl_phase(mol.get("max_phase")))
        refs = [x["ref_id"] for x in m.get("mechanism_refs") or [] if x.get("ref_type") == "PubMed"]
        for gene, tier, tsym, tens in tid2gene.get(m["target_chembl_id"], []):
            claims.append(_claim(gene=gene, tier=tier, target_gene=tsym, target_ensembl=tens, agent_id=parent, agent_name=name,
                                 source="ChEMBL_REST", lineage="ChEMBL", action_class=cls, effect=eff, action_raw=raw,
                                 mech_text=m.get("mechanism_of_action") or "", stage=stage, refs=refs,
                                 extra=f"target={m['target_chembl_id']}; molecule_type={mol.get('molecule_type')}; first_approval={mol.get('first_approval')}"))
    return claims


# ---------------------------------------------------------------------------------------------
# Reconciliation
# ---------------------------------------------------------------------------------------------


def reconcile(claims: list[dict]) -> list[dict]:
    """Group claims into agent records per (gene, tier, target_gene, agent). Agent identity: ChEMBL ID, else normalised name."""
    # name -> ChEMBL id index per (gene, target_gene), so DGIdb claims with non-ChEMBL concept IDs merge by name
    name2id: dict[tuple, str] = {}
    for cl in claims:
        if cl["agent_id"]:
            name2id[(cl["gene"], cl["target_gene"], norm_name(cl["agent_name"]))] = cl["agent_id"]
    groups: dict[tuple, list[dict]] = collections.defaultdict(list)
    for cl in claims:
        key_id = cl["agent_id"] or name2id.get((cl["gene"], cl["target_gene"], norm_name(cl["agent_name"]))) or "name:" + norm_name(cl["agent_name"])
        groups[(cl["gene"], cl["target_gene"], key_id)].append(cl)
    recs = []
    for (gene, tgene, key), cl in groups.items():
        # tier: the most specific tier among the claims for this agent (T1 > T1c > T2)
        order = [P.TIER_DIRECT, P.TIER_COMPLEX, P.TIER_PARALOG, P.TIER_SIGNED]
        tier = min((x["tier"] for x in cl), key=order.index)
        if tier in (P.TIER_DIRECT, P.TIER_COMPLEX) and any(x["multi_target"] for x in cl):
            tier = P.TIER_COMPLEX  # most conservative: a multi-target mechanism row is not specific to this protein
        signed = {x["effect"] for x in cl if x["effect"] != 0}
        conflict = len(signed) > 1
        eff = 0 if (conflict or not signed) else next(iter(signed))
        pick = [x for x in cl if x["effect"] == eff and x["effect"] != 0] or cl
        pick.sort(key=lambda x: (x["source"] != "ChEMBL_REST", x["source"] != "OpenTargets"))
        top = pick[0]
        stages = [x["stage"] for x in cl]
        names = collections.Counter(x["agent_name"] for x in cl if x["agent_name"])
        # prefer an uppercase ChEMBL/OT name
        name = next((x["agent_name"] for x in cl if x["source"] in ("ChEMBL_REST", "OpenTargets") and x["agent_name"]), names.most_common(1)[0][0])
        lineages = sorted({l for x in cl for l in x["lineage"].split("|") if l})
        recs.append(dict(
            gene=gene, tier=tier, target_gene=tgene, target_ensembl=cl[0]["target_ensembl"], agent_key=key,
            agent_id=key if key.startswith("CHEMBL") else "", agent_name=name,
            concept_id=next((x["concept_id"] for x in cl if x.get("concept_id")), ""),
            sources=sorted({x["source"] for x in cl}), lineages=lineages, n_lineages=len(lineages),
            action_class=top["action_class"], effect=eff, conflict=conflict,
            action_raw=";".join(sorted({x["action_raw"] for x in cl if x["action_raw"]})),
            mech_text=next((x["mech_text"] for x in pick if x["mech_text"]), ""),
            stage=P.max_stage(*stages), stage_by_source={x["source"]: x["stage"] for x in cl},
            indications=sorted({i for x in cl for i in x["indications"]}, key=lambda s: s)[:6],
            refs=sorted({r for x in cl for r in x["refs"]})[:8],
            multi_target=any(x["multi_target"] for x in cl), extra=" | ".join(sorted({x["extra"] for x in cl if x["extra"]}))[:400],
            claims=cl, typed=any(x["action_class"] != "untyped" for x in cl),
            has_moa=any(x["source"] in ("ChEMBL_REST", "OpenTargets") and x["action_class"] != "untyped" for x in cl),
        ))
    return recs


# ---------------------------------------------------------------------------------------------
# Hits
# ---------------------------------------------------------------------------------------------
HIT_COLS = ["method", "gene", "mechanism_label", "intervention", "intervention_id", "intervention_class", "max_clinical_stage",
            "mechanism_class", "direction_compatible", "score_name", "score_value", "rank_within_gene", "evidence_note", "caveats", "source"]
DETAIL_EXTRA = ["tier", "target_gene", "action_class", "action_raw", "mechanism_text", "direction_class", "direction_qualifier",
                "n_independent_lineages", "lineages", "sources_list", "stage_by_source", "indications", "pubmed", "row_id", "direction_note", "typed_mechanism"]


def intervention_class(rec) -> str:
    n = norm_name(rec["agent_name"])
    if n in {norm_name(x) for x in P.NUTRIENT_NAMES} or rec["action_class"] == "substrate":
        return "nutrient"
    if n in {norm_name(x) for x in P.COFACTOR_NAMES} or rec["action_class"] == "cofactor":
        return "cofactor"
    if rec["stage"] == "approved":
        return "approved_drug"
    if rec["stage"] in ("phase1", "phase2", "phase3"):
        return "clinical_candidate"
    return "preclinical"


def mechanism_class(rec, ec_target: bool) -> str:
    c = rec["action_class"]
    if c in ("activator", "positive_allosteric_modulator", "stabiliser", "chaperone", "opener", "agonist"):
        return "activator_or_chaperone"
    if c == "cofactor":
        return "cofactor_replacement"
    if c == "substrate":
        return "bypass_supplementation"
    if c in ("inhibitor", "antagonist", "negative_modulator", "degrader") and ec_target:
        return "enzyme_inhibition_substrate_redirect"
    return "other"


def score(tier: str, compat: str, n_lineages: int) -> float:
    base = P.TIER_BASE_SCORE[tier] * P.DIRECTION_WEIGHT[compat]
    return round(base + (P.SOURCE_BONUS * max(0, n_lineages - 1) if base > 0 else 0.0), 3)


def build_hits(c: Ctx, recs: list[dict]):
    rows_by_gene = collections.defaultdict(list)
    for r in c.rows:
        rows_by_gene[r["gene"]].append(r)
    hits, detail, untyped = [], [], []
    for rec in recs:
        gene = rec["gene"]
        ec_target = True
        for r in rows_by_gene[gene]:
            mp = c.mapping[r["row_id"]]
            d, note = compat_for(mp["direction_class"], rec["action_class"], rec["effect"], gene, rec["target_gene"], rec["conflict"], rec["tier"])
            caveats = []
            if rec["tier"] == P.TIER_PARALOG:
                caveats.append(f"acts on paralog {rec['target_gene']}, not on {gene}: compensation by the paralog is a hypothesis "
                               f"(co-expression in the affected tissue not checked)")
                pl = c.par_loc.get((gene, rec["target_gene"]))
                if pl:
                    cg, cp = primary_compartment(pl[0]), primary_compartment(pl[1])
                    if cg and cp and cg != cp:
                        caveats.append(f"PRIMARY COMPARTMENT DIFFERS (first-listed UniProt location): {gene} {cg} vs paralog {rec['target_gene']} {cp}")
            if rec["tier"] == P.TIER_COMPLEX or rec["multi_target"]:
                caveats.append("multi-target mechanism row (complex/family/selectivity group): not specific to this protein")
            if rec["tier"] == P.TIER_SIGNED:
                caveats.append("HYPOTHESIS GRADE, LOW EVIDENCE: the agent acts on an upstream regulator, not on the deficient protein; "
                               "effect on its expression/activity in the affected tissue is untested and the regulator is pleiotropic")
            if rec["conflict"]:
                caveats.append("sources disagree on action sign")
            if rec["lineages"] == ["DrugRepurposingHub"] or rec["lineages"] == ["Drug Repurposing Hub"]:
                caveats.append("only source is the Drug Repurposing Hub annotation (same lineage as the earlier screen)")
            if rec["n_lineages"] <= 1:
                caveats.append("single source lineage")
            if "complete-null" in r.get("residual_function_caveat", "") and rec["effect"] > 0 and rec["tier"] in (P.TIER_DIRECT, P.TIER_COMPLEX):
                caveats.append("stabilisation/substrate routes not assumed effective for complete-null alleles")
            if note:
                caveats.append(note)
            sc = score(rec["tier"], d, rec["n_lineages"])
            row = {
                "method": "direction_aware_target", "gene": gene, "mechanism_label": r["mechanism_label"],
                "intervention": rec["agent_name"], "intervention_id": rec["agent_id"] or rec.get("concept_id") or rec["agent_key"],
                "intervention_class": intervention_class(rec), "max_clinical_stage": rec["stage"],
                "mechanism_class": ("transcriptional_upregulation" if (rec["tier"] == P.TIER_SIGNED and "transcriptional" in rec["extra"] and rec["effect"] > 0) else
                                    ("other" if rec["tier"] == P.TIER_SIGNED else mechanism_class(rec, ec_target))), "direction_compatible": d,
                "score_name": "tier_direction_score", "score_value": sc, "rank_within_gene": 0,
                "evidence_note": (f"{rec['tier']}: {rec['action_class']} ({rec['action_raw']}) on {rec['target_gene']}; {rec['mech_text']}".strip("; ") +
                                  (f"; known indications (Open Targets): {', '.join(rec['indications'][:3])}" if rec["indications"] and rec["tier"] != P.TIER_SIGNED else "")),
                "caveats": "; ".join(caveats), "source": "+".join(rec["sources"]) + " [" + "|".join(rec["lineages"]) + "]",
                "tier": rec["tier"], "target_gene": rec["target_gene"], "action_class": rec["action_class"], "action_raw": rec["action_raw"],
                "mechanism_text": rec["mech_text"], "direction_class": mp["direction_class"], "direction_qualifier": mp["direction_qualifier"],
                "n_independent_lineages": rec["n_lineages"], "lineages": "|".join(rec["lineages"]), "sources_list": "|".join(rec["sources"]),
                "stage_by_source": ";".join(f"{k}={v}" for k, v in rec["stage_by_source"].items()),
                "indications": "; ".join(rec["indications"]), "pubmed": "|".join(rec["refs"]), "row_id": r["row_id"],
                "direction_note": note, "typed_mechanism": rec["typed"],
            }
            ver = rec.get("verification") or {}
            if ver.get("verdict") == "unverifiable":
                row["caveats"] += "; DGIdb-only claim, could not be verified against a drug-level mechanism in Open Targets"
            if ver.get("verdict") == "contradicted":
                # quarantined: the drug's own recorded targets do not include this protein (symbol collision / other species)
                row["mechanism_class"] = "other"
                row["direction_compatible"] = "unresolved"
                row["score_value"] = 0.0
                row["evidence_note"] = f"QUARANTINED DGIdb claim ({rec['action_class']} on {rec['target_gene']}); {ver['detail']}"
                untyped.append(row)
            # recorded mechanism => hits.csv; no recorded action => untyped side table
            elif rec["typed"] and rec["action_class"] != "untyped":
                hits.append(row)
            else:
                row["mechanism_class"] = "other"
                row["direction_compatible"] = "unresolved"
                row["evidence_note"] = f"{rec['tier']}: interaction claim without a recorded action type on {rec['target_gene']} (bioactivity or annotation only); {rec['extra']}".strip()
                untyped.append(row)
    # rank within (gene, mechanism_label)
    def rank(lst):
        grp = collections.defaultdict(list)
        for h in lst:
            grp[(h["gene"], h["mechanism_label"])].append(h)
        for k, v in grp.items():
            v.sort(key=lambda h: (-h["score_value"], -P.STAGE_ORDER.index(h["max_clinical_stage"]), h["intervention"]))
            for i, h in enumerate(v, 1):
                h["rank_within_gene"] = i
    rank(hits)
    rank(untyped)
    return hits, untyped


def write_hits(hits, untyped):
    cols = HIT_COLS
    for fname, data, columns in (("hits.csv", hits, HIT_COLS), ("hits_detailed.csv", hits, HIT_COLS + DETAIL_EXTRA),
                                 ("hits_untyped_claims.csv", untyped, HIT_COLS + DETAIL_EXTRA)):
        with open(RESULTS / fname, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=columns, extrasaction="ignore")
            w.writeheader()
            w.writerows(sorted(data, key=lambda h: (h["gene"], h["mechanism_label"], h["rank_within_gene"])))
