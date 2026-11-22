"""Fast self-tests for the vocabulary, action normalisation and direction logic. Run at the start of every pipeline run.

The real data contain no tier-1 direction-compatible agent, so the 'yes' paths are exercised here with synthetic positive controls.
"""
from __future__ import annotations

import match as M
import paralogs as PAR
import protocol as P
import vocab


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def run():
    # --- vocabulary -------------------------------------------------------------------------------
    m = {x["row_id"]: x for x in vocab.build_mapping()}
    check(len(m) == 209, "209 rows")
    cnt = {}
    for x in m.values():
        cnt[x["direction_class"]] = cnt.get(x["direction_class"], 0) + 1
    check(cnt == {P.RESTORE: 197, P.REDUCE: 1, P.UNRESOLVED: 11}, f"class counts {cnt}")
    check(m["GNE|GNE-CDG(ad)"]["direction_class"] == P.REDUCE, "GNE ad is REDUCE")
    check(m["GNE|GNE-CDG(ar)"]["direction_class"] == P.RESTORE, "GNE ar is RESTORE")
    check(m["GLS|GLS (panel-only phenotype)"]["direction_class"] == P.UNRESOLVED, "GLS blocked")
    check(m["DHDDS|DHDDS-CDG(ar)"]["direction_class"] == P.RESTORE, "DHDDS ar restore")
    check(m["SLC37A4|SLC37A4-CDG(ad)"]["direction_class"] == P.UNRESOLVED, "SLC37A4 ad localization row unresolved")

    # --- action normalisation ---------------------------------------------------------------------
    na = M.norm_action
    check(na("chembl", "INHIBITOR")[:2] == ("inhibitor", -1), "inhibitor")
    check(na("chembl", "ACTIVATOR")[:2] == ("activator", +1), "activator")
    check(na("chembl", "POSITIVE ALLOSTERIC MODULATOR")[:2] == ("positive_allosteric_modulator", +1), "PAM")
    check(na("chembl", "STABILISER")[:2] == ("stabiliser", +1), "stabiliser")
    check(na("chembl", "ANTAGONIST")[:2] == ("antagonist", -1), "antagonist")
    check(na("chembl", "SUBSTRATE")[:2] == ("substrate", +1), "substrate")
    check(na("chembl", "MODULATOR")[1] == 0, "modulator unsigned")
    check(na("chembl", "MODULATOR", text="Foo positive allosteric modulator")[1] == +1, "text fallback on non-informative label")
    check(na("chembl", "INHIBITOR", text="activator")[1] == -1, "text fallback never overrides an informative label")
    check(na("chembl", "SOMETHING NEW")[:2] == ("other", 0), "unknown label")
    check(na("dgidb", None, types=[{"type": "inhibitor", "directionality": "INHIBITORY"}])[1] == -1, "dgidb inhibitor")
    check(na("dgidb", None, types=[{"type": "other", "directionality": "ACTIVATING"}])[1] == +1, "dgidb directionality sign")
    check(na("dgidb", None, types=[])[0] == "untyped", "dgidb untyped")

    # --- direction logic (row class x action) -----------------------------------------------------
    cf = M.compat_for
    R, D, U = P.RESTORE, P.REDUCE, P.UNRESOLVED
    check(cf(R, "activator", +1, "G", "G", False)[0] == "yes", "restore + activator = yes")
    check(cf(R, "chaperone", +1, "G", "G", False)[0] == "yes", "restore + chaperone = yes")
    check(cf(R, "cofactor", +1, "G", "G", False)[0] == "yes", "restore + cofactor = yes")
    check(cf(R, "inhibitor", -1, "G", "G", False)[0] == "no", "restore + inhibitor = no")
    check(cf(R, "antagonist", -1, "G", "G", False)[0] == "no", "restore + antagonist = no")
    check(cf(R, "modulator_unspecified", 0, "G", "G", False)[0] == "unresolved", "restore + unsigned = unresolved")
    check(cf(R, "substrate", +1, "G", "G", False)[0] == "unresolved", "restore + substrate = unresolved")
    check(cf(R, "activator", +1, "G", "G", True)[0] == "unresolved", "source conflict = unresolved")
    check(cf(D, "inhibitor", -1, "G", "G", False)[0] == "yes", "reduce + inhibitor = yes")
    check(cf(D, "activator", +1, "G", "G", False)[0] == "no", "reduce + activator = no (GNE sialuria: do not activate)")
    check(cf(U, "activator", +1, "G", "G", False)[0] == "unresolved", "unresolved row stays unresolved (+)")
    check(cf(U, "inhibitor", -1, "G", "G", False)[0] == "unresolved", "unresolved row stays unresolved (-)")
    # documented substrate-redirect rationale downgrades 'no' to 'unresolved' (synthetic entry, not used in production)
    P.SUBSTRATE_REDIRECT_RATIONALES[("GX", "TX")] = "test rationale"
    try:
        check(cf(R, "inhibitor", -1, "GX", "TX", False)[0] == "unresolved", "rationale downgrades an inhibitor to unresolved")
    finally:
        P.SUBSTRATE_REDIRECT_RATIONALES.pop(("GX", "TX"))
    check(cf(R, "inhibitor_of_regulator", -1, "G", "REG", False, P.TIER_SIGNED)[1].startswith("net effect"), "T3 note is tier-aware")

    # --- scoring and ordering ---------------------------------------------------------------------
    check(M.score(P.TIER_DIRECT, "yes", 1) > M.score(P.TIER_PARALOG, "yes", 1) > M.score(P.TIER_SIGNED, "yes", 1), "tier order")
    check(M.score(P.TIER_DIRECT, "no", 3) == 0.0, "no scores zero")
    check(M.score(P.TIER_DIRECT, "yes", 1) > M.score(P.TIER_DIRECT, "unresolved", 1), "yes beats unresolved")

    # --- stages and paralog helpers ---------------------------------------------------------------
    check(P.stage_from_chembl_phase("4.0") == "approved" and P.stage_from_chembl_phase(0.5) == "phase1" and P.stage_from_chembl_phase(None) == "unknown", "chembl stage")
    check(P.stage_from_ot("APPROVAL") == "approved" and P.stage_from_ot("PHASE_1_2") == "phase2" and P.stage_from_ot("PHASE_2_3") == "phase3", "ot stage")
    check(PAR._full_ec(["2.4.1.-", "3.5.2.3", "6.3.4.16"]) == {"3.5.2.3", "6.3.4.16"}, "full EC only")
    check(M.norm_name("ABIRATERONE ACETATE") == M.norm_name("abiraterone"), "salt-insensitive name match")
    check(M.primary_compartment("SUBCELLULAR LOCATION: Cytoplasm. Nucleus.") == "cytoplasm", "primary compartment")
    return "all tests passed"


if __name__ == "__main__":
    print(run())
