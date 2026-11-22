"""Automated checks of the parts that matter most: the gene-protein-rule logic, the drug-target parser, the wild-type reference
(zero refusal, unchanged growth) and the known-answer cases HGD (nitisinone) and SLC37A4 / G6PC3 (1,5-anhydroglucitol 6-phosphate).

Run from the module directory:  .venv/bin/python -I -m unittest discover -s tests -v
"""
import csv
import pickle
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))

import gpr  # noqa: E402


class TestGpr(unittest.TestCase):
    def test_single_gene(self):
        t = gpr.parse("ENSG1")
        self.assertEqual(gpr.cut_sets(t), {frozenset(["ENSG1"])})
        self.assertFalse(gpr.active(t, {"ENSG1"}))

    def test_isozymes_need_all_genes(self):
        t = gpr.parse("ENSG1 or ENSG2")
        self.assertEqual(gpr.cut_sets(t), {frozenset(["ENSG1", "ENSG2"])})
        self.assertTrue(gpr.active(t, {"ENSG1"}))
        self.assertFalse(gpr.active(t, {"ENSG1", "ENSG2"}))

    def test_complex_any_subunit(self):
        t = gpr.parse("ENSG1 and ENSG2")
        self.assertEqual(gpr.cut_sets(t), {frozenset(["ENSG1"]), frozenset(["ENSG2"])})

    def test_mixed(self):
        t = gpr.parse("(ENSG1 and ENSG2) or ENSG3")
        self.assertEqual(gpr.cut_sets(t), {frozenset(["ENSG1", "ENSG3"]), frozenset(["ENSG2", "ENSG3"])})
        self.assertTrue(gpr.active(t, {"ENSG1"}))
        self.assertFalse(gpr.active(t, {"ENSG1", "ENSG3"}))


class TestDrugTargets(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(ROOT / "build" / "drug_targets.csv", newline="", encoding="utf-8") as f:
            cls.rows = list(csv.DictReader(f))

    def targets(self, drug):
        return {r["symbol"] for r in self.rows if r["drug"].upper() == drug.upper() and r["symbol"]}

    def test_known_mechanisms(self):
        self.assertIn("HPD", self.targets("nitisinone"))
        self.assertIn("XDH", self.targets("allopurinol"))
        self.assertIn("XDH", self.targets("febuxostat"))
        self.assertIn("UGCG", self.targets("miglustat"))
        self.assertIn("UGCG", self.targets("eliglustat"))
        self.assertIn("SLC5A2", self.targets("empagliflozin"))

    def test_only_inhibitor_like_actions(self):
        bad = {r["action_type"] for r in self.rows} - {"INHIBITOR", "BLOCKER", "NEGATIVE ALLOSTERIC MODULATOR", "NEGATIVE MODULATOR",
                                                       "ALLOSTERIC ANTAGONIST", "DEGRADER", "DISRUPTING AGENT",
                                                       "GENE EDITING NEGATIVE MODULATOR"}
        self.assertEqual(bad, set())


class TestModelAnswers(unittest.TestCase):
    """Wild-type reference and known answers on the frozen extended model (loads the LP, about one minute)."""

    @classmethod
    def setUpClass(cls):
        import acc_screen as SC
        import acc_ref as R
        cls.R = R
        ref = pickle.load(open(ROOT / "build" / "wt_reference.pkl", "rb"))
        cls.ref = ref
        cls.ctx = SC.Context(ref["closed_orphans"], ref["B_wt"], ref["v_wt"])

    def test_wild_type_growth_unchanged(self):
        # first-program maximum growth of the extended model with the defined medium (explore run: 0.1296311884782202)
        self.assertAlmostEqual(self.ref["B_wt"], 0.1296311884782202, places=6)
        self.assertLess(self.ref["slack_star"], 1e-9)

    def test_wild_type_has_no_forced_accumulation(self):
        ctx, s = self.ctx, self.ctx.s
        for name in ("homogentisate", "glucosylceramide pool", "1,5-anhydro-D-glucitol 6-phosphate"):
            for i, nm in enumerate(s["met_name"]):
                if nm == name and s["met_comp"][i] in ("c", "r"):
                    self.assertAlmostEqual(ctx.wt_baseline(i), 0.0, places=7)

    def test_orphan_policy_is_small(self):
        self.assertLess(len(self.ref["used_orphans"]), 60)
        self.assertGreater(len(self.ref["closed_orphans"]), 900)

    def test_hgd_accumulates_homogentisate_and_nitisinone_target_is_the_lever(self):
        rec = self.ctx.screen_gene("HGD")
        names = {a["name"] for a in rec["accumulating"]}
        self.assertIn("homogentisate", names)
        acc = [a for a in rec["accumulating"] if a["name"] == "homogentisate"][0]
        hpd = [lv for lv in acc["levers"] if lv["symbols"] == ["HPD"]]
        self.assertTrue(hpd)
        self.assertAlmostEqual(hpd[0]["benefit100"], 1.0, places=3)
        self.assertAlmostEqual(hpd[0]["benefit50"], 0.5, places=2)

    def test_slc37a4_accumulates_15ag6p_and_sglt_family_lever(self):
        rec = self.ctx.screen_gene("SLC37A4")
        acc = [a for a in rec["accumulating"] if a["name"].startswith("1,5-anhydro-D-glucitol 6-phosphate")]
        self.assertTrue(acc)
        self.assertAlmostEqual(acc[0]["A_state"], 0.005, places=6)
        fam = [lv for lv in acc[0]["levers"] if "SLC5A2" in lv["symbols"]]
        self.assertTrue(fam)
        self.assertAlmostEqual(fam[0]["benefit100"], 1.0, places=3)


    def test_result_does_not_depend_on_processing_order(self):
        a = self.ctx.screen_gene("HGD")
        self.ctx.screen_gene("FH")                       # a gene with many levers, solved in between
        b = self.ctx.screen_gene("HGD")
        key = lambda rec: sorted((x["name"], round(x["A_state"], 9), sorted((tuple(lv["symbols"]), lv["steps"], round(lv.get("benefit100") or 0, 9),
                                                                              round(lv.get("benefit50") or 0, 9)) for lv in x["levers"]))
                                 for x in rec["accumulating"])
        self.assertEqual(key(a), key(b))

    def test_residual_state_keeps_growth_of_an_essential_gene(self):
        import acc_screen as SC
        ctx = SC.Context(self.ref["closed_orphans"], self.ref["B_wt"], self.ref["v_wt"], state="res10")
        rec = ctx.screen_gene("ECHS1")
        self.assertGreater(rec["B_state"], 0.0)


class TestAssemble(unittest.TestCase):
    def test_score_orders_tolerated_beneficial_levers_first(self):
        import assemble as A
        rec = {"HGD": dict(accumulating=[dict(name="homogentisate", comp="c", A_state=0.05, levers=[
            dict(genes=["ENSG00000158104"], symbols=["HPD"], steps=1, rxns=["MAR06772"], benefit100=1.0, benefit50=0.5),
        ])])}
        tol = {"ENSG00000158104": dict(ret100=1.0, ret50=1.0, n_rxn=2)}
        pairs = A.build_pairs(rec, tol, rule="strict")
        drugs = {d for (_, d) in pairs}
        self.assertIn("D:7132", drugs)                   # nitisinone
        top = max(pairs.values(), key=lambda r: r["score"])
        self.assertEqual(top["tolerated"], 1)
        tol_bad = {"ENSG00000158104": dict(ret100=0.2, ret50=0.5, n_rxn=2)}
        pairs_bad = A.build_pairs(rec, tol_bad, rule="strict")
        self.assertLess(pairs_bad[("HGD", "D:7132")]["score"], pairs[("HGD", "D:7132")]["score"] - 100)


if __name__ == "__main__":
    unittest.main()
