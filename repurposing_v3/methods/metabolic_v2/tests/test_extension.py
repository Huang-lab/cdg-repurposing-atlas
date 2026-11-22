"""Automated checks of the cdgx extension: parsers, patch schema, gene mapping and known-answer cases.

Run: .venv/bin/python -I -m unittest discover -s tests -v   (from metabolic_v2/; needs build/cdgx_*.pkl)
"""
from __future__ import annotations

import csv
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
sys.path.insert(0, str(ROOT / "extension"))

import apply_patch as AP        # noqa: E402
import cdgx_core as X           # noqa: E402
import protocol_v2 as P2        # noqa: E402

GENE_IDS = {r["symbol"]: r["ensembl_gene_id"] for r in csv.DictReader(open(ROOT / "extension" / "gene_ids.tsv"), delimiter="\t")}
HGEM_SYM = {r["geneSymbols"]: r["genes"] for r in csv.DictReader(open(ROOT / "data" / "humangem_v2.1.1" / "genes.tsv"), delimiter="\t")}


def ens(sym):
    return GENE_IDS.get(sym) or HGEM_SYM[sym]


class TestParsers(unittest.TestCase):
    def test_equation(self):
        st, rev = AP.parse_equation("MAM01371c + 2 MAM02039c => MAM01285c")
        self.assertEqual(st, {"MAM01371c": -1.0, "MAM02039c": -2.0, "MAM01285c": 1.0})
        self.assertFalse(rev)
        st, rev = AP.parse_equation("=> MCX_aDGr")
        self.assertEqual(st, {"MCX_aDGr": 1.0})
        st, rev = AP.parse_equation("MCX_mn2e <=>")
        self.assertTrue(rev)

    def test_formula_roundtrip(self):
        self.assertEqual(AP.fformat(AP.fparse("C6H11O5X")), "C6H11O5X")
        self.assertEqual(AP.fformat(AP.fparse("HO7P2")), "HO7P2")

    def test_patch_schema(self):
        rows = list(csv.DictReader(open(ROOT / "extension" / "patch.tsv"), delimiter="\t"))
        need = {"id", "group", "type", "equation", "gpr", "evidence", "confidence", "rule", "route_class"}
        self.assertTrue(need <= set(rows[0]))
        ids = [r["id"] for r in rows]
        self.assertEqual(len(ids), len(set(ids)), "duplicate patch ids")
        for r in rows:
            self.assertIn(r["confidence"], ("A", "B", "C"), r["id"])
            self.assertIn(r["group"], tuple("abcde"), r["id"])
            if r["route_class"] == "gapfilled_unknown":
                self.assertEqual(r["confidence"], "C", r["id"])

    def test_gene_ids_resolved(self):
        self.assertTrue(all(v.startswith("ENSG") for v in GENE_IDS.values()), "unresolved gene symbol in gene_ids.tsv")


class _Base(unittest.TestCase):
    """Strict knockouts in the defined medium (protocol_v2.MEDIUM)."""
    TAG = "primary"

    @classmethod
    def setUpClass(cls):
        model = X.load_model(cls.TAG)
        objs, _ = P2.objective_list(model)
        cls.s = X.build_system(model, objectives=objs)
        cls.lp = X.LPModel(S=cls.s["S"], lb=cls.s["lb"], ub=cls.s["ub"])
        ok, cls.B = cls.lp.maximize(cls.s["biomass_col"])

    def J(self, oid, ko=(), supplement=None, cap=1.0, floor=True):
        s, lp = self.s, self.lp
        lp.reset_all()
        for g in ko:
            for c in s["gene_rxn_strict"].get(ens(g), []):
                lp.set_bounds(c, 0.0, 0.0)
        if supplement:
            lp.set_bounds(s["exchange_col"][supplement], -cap, 1000.0)
        lp.set_bounds(s["biomass_col"], P2.BIOMASS_FRACTION * self.B if floor else 0.0, 1000.0)
        ok, v = lp.maximize(s["obj_col"][oid])
        if not ok and floor:
            return self.J(oid, ko, supplement, cap, floor=False)
        lp.reset_all()
        return v if ok else 0.0



class KnownAnswers(_Base):
    TAG = "primary"

    def test_mpi_mannose(self):
        wt = self.J("GDP-Man[c]")
        self.assertLess(self.J("GDP-Man[c]", ["MPI"]), 0.05 * wt)
        self.assertGreater(self.J("GDP-Man[c]", ["MPI"], "MAM02453e"), 0.8 * wt)

    def test_pgm1_galactose(self):
        ko = self.J("UDP-Gal[c]", ["PGM1"])
        self.assertGreater(self.J("UDP-Gal[c]", ["PGM1"], "MAM01910e"), ko + 1e-6)

    def test_gfus_fucose_needs_gapfilled_route(self):
        wt = self.J("GDP-Fuc[c]")
        self.assertLess(self.J("GDP-Fuc[c]", ["GFUS"]), 0.05 * wt)
        self.assertGreater(self.J("GDP-Fuc[c]", ["GFUS"], "MAM01159e"), 0.8 * wt)

    def test_pmm2_not_rescued_by_mannose(self):
        wt = self.J("GDP-Man[c]")
        self.assertLess(self.J("GDP-Man[c]", ["PMM2"], "MAM02453e"), 0.05 * wt)

    def test_matriglycan_pathway_genes(self):
        for g in ("POMT1", "POMGNT2", "B3GALNT2", "POMK", "CRPPA", "FKTN", "FKRP", "RXYLT1", "B4GAT1"):
            self.assertLess(self.J("matriglycan-aDG[g]", [g]), 1e-6, g)

    def test_dolichol_genes(self):
        for g in ("DHRSX", "SRD5A3", "NUS1", "DHDDS"):
            self.assertLess(self.J("dolichol[c]", [g], floor=False), 1e-6, g)

    def test_15ag6p_clearance(self):
        self.assertGreater(self.J("1,5-AG6P-clearance"), 1e-6)
        for g in ("G6PC3", "SLC37A4"):
            self.assertLess(self.J("1,5-AG6P-clearance", [g]), 1e-6, g)

    def test_o_fucose_and_o_glucose(self):
        self.assertLess(self.J("Notch-GlcNAc-Fuc[g]", ["POFUT1"]), 1e-6)
        self.assertLess(self.J("EGF-Xyl-Xyl-Glc[r]", ["POGLUT1"]), 1e-6)
        self.assertLess(self.J("TSR-Glc-Fuc[r]", ["B3GLCT"]), 1e-6)


class NoGapfill(KnownAnswers):
    TAG = "primary_nogap"

    def test_gfus_fucose_needs_gapfilled_route(self):
        wt = self.J("GDP-Fuc[c]")
        self.assertLess(self.J("GDP-Fuc[c]", ["GFUS"], "MAM01159e"), 0.05 * wt)

    def test_matriglycan_pathway_genes(self):
        # without the gap-filled ribitol kinase there is no ribitol 5-phosphate, so matriglycan is not producible
        self.assertLess(self.J("matriglycan-aDG[g]"), 1e-6)

    def test_15ag6p_clearance(self):
        # 1,5-AG uptake is a gap-filled route, so the clearance objective is not producible without it
        self.assertLess(self.J("1,5-AG6P-clearance"), 1e-6)


class CofactorCoupling(_Base):
    TAG = "cofactor"

    def test_mn_transport_loss_blocks_mn_dependent_glycan(self):
        wt = self.J("matriglycan-aDG[g]")
        self.assertGreater(wt, 1e-6)
        self.assertLess(self.J("matriglycan-aDG[g]", ["SLC39A8"]), 1e-6)
        self.assertLess(self.J("matriglycan-aDG[g]", ["TMEM165"]), 1e-6)


if __name__ == "__main__":
    unittest.main()
