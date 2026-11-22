"""Tests of the atlas builder: route finder rules on a toy model, renderer, parsers and invariants of the built data.

Run from the atlas folder: python -I -m pytest -q tests/
The data tests are skipped when data/atlas.json has not been built.
"""
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "code"))
import leads  # noqa: E402
import modelgraph as G  # noqa: E402
import render_svg as RS  # noqa: E402


def toy_model(reactions: dict, species: dict) -> G.Model:
    """Build a Model without an SBML file: species id -> (name, compartment); reaction id -> (subs, prods, lb, ub, genes)."""
    m = G.Model.__new__(G.Model)
    m.species = {s: {"name": n, "comp": c} for s, (n, c) in species.items()}
    m.reactions = {}
    for rid, (subs, prods, lb, ub, genes) in reactions.items():
        m.reactions[rid] = {"name": rid, "subs": [(s, 1.0) for s in subs], "prods": [(s, 1.0) for s in prods], "lb": lb, "ub": ub, "gpr": " or ".join(genes), "genes": sorted(genes)}
    m.gene_symbol = {}
    m.name_deg = {}
    for r in m.reactions.values():
        for n in {m.species[s]["name"] for s, _ in r["subs"] + r["prods"]}:
            m.name_deg[n] = m.name_deg.get(n, 0) + 1
    return m


SPECIES = {"a_e": ("sugarA", "e"), "a_c": ("sugarA", "c"), "ap": ("sugarA-6-P", "c"), "b": ("sugarB-6-P", "c"), "atp": ("ATP", "c"), "adp": ("ADP", "c"), "glu": ("glutamate", "c"),
           "x": ("metaboliteX", "c"), "y": ("metaboliteY", "c"), "udp": ("UDP", "c"), "udpg": ("UDP-glucose", "c"), "g1p": ("glucose-1-phosphate", "c"), "gal1p": ("galactose-1-phosphate", "c"),
           "udpgal": ("UDP-galactose", "c")}
RX = {"T": (["a_e"], ["a_c"], -1000, 1000, ["TRANS1"]), "K": (["a_c", "atp"], ["ap", "adp"], 0, 1000, ["KIN"]), "I": (["ap"], ["b"], -1000, 1000, ["ISO"]),
      "VIA_GLU": (["ap"], ["glu"], 0, 1000, ["BAD"]), "GLU_B": (["glu"], ["b"], 0, 1000, ["BAD2"])}


def test_route_uses_kinase_and_isomerase_not_hub():
    m = toy_model(RX, SPECIES)
    g = G.Graph(m)
    r = G.find_route(m, g, ["a_e"], {"b"}, k=1)
    assert r, "a route exists"
    names = [m.sname(s) for s in r[0]["species"]]
    assert names == ["sugarA", "sugarA", "sugarA-6-P", "sugarB-6-P"], names
    assert "glutamate" not in names, "carbon hubs are never intermediates"


def test_currency_never_connects_steps():
    m = toy_model(RX, SPECIES)
    g = G.Graph(m)
    assert all(m.sname(b) not in G.CURRENCY for lst in g.adj.values() for b, _, _ in lst)


def test_antiport_links_only_same_species():
    sp = {"u_c": ("UDP-glucose", "c"), "u_g": ("UDP-glucose", "g"), "m_c": ("UMP", "c"), "m_g": ("UMP", "g")}
    rx = {"ANTI": (["u_c", "m_g"], ["u_g", "m_c"], -1000, 1000, ["SLC35X"])}
    m = toy_model(rx, sp)
    g = G.Graph(m, allow_names={"UMP"})
    pairs = {(m.sname(a), m.sname(b)) for a, lst in g.adj.items() for b, _, _ in lst}
    assert ("UDP-glucose", "UMP") not in pairs and ("UMP", "UDP-glucose") not in pairs
    assert ("UDP-glucose", "UDP-glucose") in pairs


def test_phosphate_exchange_links_only_same_base():
    """CMPK1-style exchange UDP + CDP to UMP + CTP moves a phosphate: UDP to UMP and CDP to CTP are steps, UDP to CTP is not."""
    sp = {"udp": ("UDP", "c"), "cdp": ("CDP", "c"), "ctp": ("CTP", "c"), "ump": ("UMP", "c")}
    m = toy_model({"EXCH": (["udp", "cdp"], ["ctp", "ump"], -1000, 1000, ["CMPK1"])}, sp)
    g = G.Graph(m, allow_names={"UDP", "CDP", "CTP", "UMP"})
    pairs = {(m.sname(a), m.sname(b)) for a, lst in g.adj.items() for b, _, _ in lst}
    assert ("UDP", "CTP") not in pairs and ("CDP", "UMP") not in pairs and ("CTP", "UDP") not in pairs
    assert ("UDP", "UMP") in pairs and ("CDP", "CTP") in pairs


def test_base_conversion_is_not_blocked_by_the_exchange_rule():
    """CTP synthase turns UTP into CTP with ATP as the phosphate donor: a different base on the product side, so the step stays."""
    sp = {"utp": ("UTP", "c"), "ctp": ("CTP", "c"), "atp": ("ATP", "c"), "adp": ("ADP", "c")}
    m = toy_model({"CTPS": (["utp", "atp"], ["ctp", "adp"], 0, 1000, ["CTPS1"])}, sp)
    g = G.Graph(m, allow_names={"UTP", "CTP"})
    pairs = {(m.sname(a), m.sname(b)) for a, lst in g.adj.items() for b, _, _ in lst}
    assert ("UTP", "CTP") in pairs


def test_redox_and_rna_pools_never_link_steps():
    """Ribonucleotide reductase writes CDP + thioredoxin to dCDP + oxidized thioredoxin: the co-product must not join CDP to another nucleotide."""
    sp = {"cdp": ("CDP", "c"), "dcdp": ("dCDP", "c"), "trx": ("thioredoxin", "c"), "trxox": ("oxidized thioredoxin", "c"), "dadp": ("dADP", "c"), "adp": ("ADP", "c")}
    rx = {"R1": (["cdp", "trx"], ["dcdp", "trxox"], 0, 1000, ["RRM1"]), "R2": (["dadp", "trxox"], ["adp", "trx"], -1000, 1000, ["RRM2"])}
    m = toy_model(rx, sp)
    g = G.Graph(m, allow_names={"CDP", "ADP", "dCDP", "dADP"})
    assert "oxidized thioredoxin" in g.currency and "thioredoxin" in g.currency
    assert G.find_route(m, g, ["cdp"], {"adp"}, k=1) == []


def test_depleted_pool_cannot_be_consumed_by_a_route():
    """UGP2 makes UDP-glucose from glucose-1-phosphate and UTP: for CAD, which makes the UTP, that is no bypass, while it is fine for any other gene."""
    import re
    sp = {"g1p": ("glucose-1-phosphate", "c"), "udpg": ("UDP-glucose", "c"), "utp": ("UTP", "c"), "ppi": ("PPi", "c")}
    m = toy_model({"UGP2": (["g1p", "utp"], ["udpg", "ppi"], -1000, 1000, ["UGP2"])}, sp)
    route = {"species": ["g1p", "udpg"], "steps": [("g1p", "UGP2", 1)], "cost": 1.0}
    assert G.verify_route(m, route)["ok"]
    assert not G.verify_route(m, route, depleted=re.compile(r"^(UTP|CTP|UDP|CDP|UMP|CMP)$|^(UDP|CDP|CMP)-"))["ok"]


def test_banned_gene_removes_its_reactions():
    m = toy_model(RX, SPECIES)
    g = G.Graph(m, banned_genes={"ISO"})
    assert G.find_route(m, g, ["a_e"], {"b"}, k=1) == []


def test_strict_knockout_removes_isozyme_reactions_too():
    rx = dict(RX)
    rx["I"] = (["ap"], ["b"], -1000, 1000, ["ISO", "ISO2"])      # reaction shared by two isozymes
    m = toy_model(rx, SPECIES)
    assert G.find_route(m, G.Graph(m, banned_genes={"ISO"}), ["a_e"], {"b"}, k=1) == []


def test_verify_rejects_cosubstrate_swap():
    """GALT-like swap: glucose-1-P and galactose-1-P are co-product and co-substrate of one reaction, so a 'route' between them must fail the balance check."""
    m = toy_model({"GALT": (["g1p", "udpgal"], ["gal1p", "udpg"], -1000, 1000, ["GALT"])}, SPECIES)
    route = {"species": ["g1p", "gal1p"], "steps": [("g1p", "GALT", 1)], "cost": 1.0}
    assert not G.verify_route(m, route)["ok"]


def test_verify_accepts_balanced_route():
    m = toy_model(RX, SPECIES)
    route = {"species": ["a_e", "a_c", "ap", "b"], "steps": [("a_e", "T", 1), ("a_c", "K", 1), ("ap", "I", 1)], "cost": 3.0}
    v = G.verify_route(m, route)
    assert v["ok"] and v["yield"] == pytest.approx(1.0)


def test_nucleotides_are_currency_unless_allowed():
    assert G.is_nucleotide("UTP") and G.is_nucleotide("dATP") and not G.is_nucleotide("UDP-glucose")
    m = toy_model(RX, SPECIES)
    assert "UDP" in G.Graph(m).currency and "UDP" not in G.Graph(m, allow_names={"UDP"}).currency


def test_wrap_respects_width_and_lines():
    lines = RS.wrap("alpha-D-galactose-1-phosphate and a very long compound name that keeps going", 100, 13, 3)
    assert 1 <= len(lines) <= 3
    assert all(RS.text_w(x.rstrip("…"), 13) <= 104 for x in lines)


def test_render_is_wellformed_and_marker_ids_differ_between_maps():
    spec1 = {"pathway": [{"label": "a", "type": "met"}, {"label": "GENE", "type": "gene"}, {"label": "b", "type": "target"}], "edges": [{"style": "solid"}, {"style": "blocked"}],
             "feeders": [{"side": "below", "attach": 2, "chain": [{"label": "s", "type": "supp"}, {"label": "t", "type": "met"}], "edge_labels": ["G1/G2/G3"], "final_label": "X"}]}
    spec2 = {"pathway": [{"label": "c", "type": "met"}, {"label": "GENE2", "type": "gene"}], "edges": [{"style": "solid"}]}
    s1, s2 = RS.render(spec1), RS.render(spec2)
    for s in (s1, s2):
        ET.fromstring(s)                       # raises if not well-formed
    ids = lambda s: {e.get("id") for e in ET.fromstring(s).iter() if e.get("id")}  # noqa: E731
    assert ids(s1).isdisjoint(ids(s2))
    assert "+1" in s1                          # three genes on one arrow show two and a counter


def test_render_is_deterministic():
    spec = {"pathway": [{"label": "a", "type": "met"}, {"label": "G", "type": "gene"}], "edges": [{"style": "solid"}]}
    assert RS.render(spec) == RS.render(spec)


def test_item_classes():
    assert leads.item_class("manganese atom", "")["category"] == "metal"
    assert leads.item_class("UDP-galactose", "")["actionability"] == "participant"
    assert leads.item_class("ATP", "")["actionability"] == "participant" or leads.item_class("ATP", "")["actionability"] == "bulk"
    assert leads.item_class("Na+", "")["actionability"] == "bulk"
    assert leads.item_class("galactose", "class:monosaccharide")["category"] == "sugar"
    assert leads.metal_of("manganese(II) chloride") == ("manganese", "Mn2+")
    assert leads.metal_of("calcium gluconate") == ("calcium", "Ca2+")
    assert leads.metal_of("mannose") is None


def test_parse_notes_and_ligands():
    atoms = leads.parse_notes("tier 1 cofactor_comment (Mn(2+); experimental) | keyword Manganese")
    assert atoms[0]["kind"] == "tier" and atoms[0]["tier"] == 1 and atoms[0]["ligand"] == "Mn(2+)" and atoms[1]["kind"] == "keyword"
    km = leads.parse_notes("tier 4 binding_ligand (NAD(1-); experimental) | Km: 5/22 disease missense 3-D within 6 A of the NAD(+) site (p=0.66)")[1]
    assert (km["near"], km["total"], km["p"]) == (5, 22, 0.66)
    assert leads.ligand_species("NADPH(4-)") == "NADPH" and leads.ligand_species("NAD(1-)") == "NAD+" and leads.ligand_species("Mn(2+)") == "Mn2+"
    assert leads.nucleotide_sugar_species("UDP-N-acetyl-alpha-D-glucosamine(2-)") == "UDP-N-acetylglucosamine"
    assert leads.nucleotide_sugar_species("GDP-beta-L-fucose(2-)") == "GDP-L-fucose"


def test_adenine_nucleotides_are_energy_currency():
    for n in ("ATP", "ADP", "AMP", "dATP"):
        assert leads.item_class(n, "")["actionability"] == "bulk", n
    for n in ("GTP", "UDP", "CMP", "UTP"):
        assert leads.item_class(n, "")["actionability"] == "participant", n


def test_pathway_short_labels():
    assert leads.pathway_short("4.7 Disorders of glycosaminoglycan synthesis including O-Xylosylation") == "GAG synthesis"
    assert leads.pathway_short("3. Disorders of N-linked protein glycosylation") == "N-linked protein glycosylation"


ATLAS = ROOT / "data" / "atlas.json"


@pytest.fixture(scope="module")
def A():
    return json.loads(ATLAS.read_text(encoding="utf-8"))


built = pytest.mark.skipif(not ATLAS.exists(), reason="atlas.json not built")


@built
def test_counts_match_meta(A):
    assert len(A["leads"]) == A["meta"]["rows"] and len(A["genes"]) == A["meta"]["genes"]
    tiers = {}
    for l in A["leads"]:
        tiers[l["tier"]] = tiers.get(l["tier"], 0) + 1
    assert tiers == A["meta"]["tiers"]


@built
def test_ids_and_svg_indices(A):
    ids = [l["id"] for l in A["leads"]]
    assert len(ids) == len(set(ids))
    n = len(A["svgs"])
    assert all(l["svg"] is None or 0 <= l["svg"] < n for l in A["leads"])
    assert all(0 <= x["svg"] < n for x in A["library"])


@built
def test_every_specific_lead_is_explained(A):
    for l in A["leads"]:
        if l["ec"].startswith(("specific", "known")):
            assert l["explain"], (l["g"], l["item"])


@built
def test_tier_a_has_a_route_or_a_transport_mechanism(A):
    for l in A["leads"]:
        if l["tier"] == "A" and l["cat"] != "metal":
            assert l["route"] or l["role"] in ("transported", "precursor_transported"), (l["g"], l["item"])


@built
def test_every_gene_of_the_hit_table_is_present(A):
    assert len({g["g"] for g in A["genes"]}) == 198


@built
def test_svgs_are_wellformed_and_have_unique_markers(A):
    seen = set()
    for s in A["svgs"]:
        root = ET.fromstring(s)
        ids = {e.get("id") for e in root.iter() if e.get("id")}
        assert ids and ids.isdisjoint(seen)
        seen |= ids


@built
def test_no_em_dash_in_text(A):
    assert "\u2014" not in json.dumps(A, ensure_ascii=False)


@built
@pytest.mark.parametrize("gene,item", [("PGM1", "galactose"), ("GALE", "galactose"), ("GFUS", "\u03b1-L-fucose"), ("MPI", "mannose"), ("CAD", "uridine")])
def test_rank_one_flux_leads_are_present_with_a_route(A, gene, item):
    """The first hit table lost flux leads whose item is an equivalence group (galactose, fucose); they must be in the atlas and, for the bypass leads, have a map."""
    hit = [l for l in A["leads"] if l["g"] == gene and l["item"] == item and l["role"] == "bypass"]
    assert hit, (gene, item)
    if (gene, item) != ("GALE", "galactose"):          # galactose in GALE deficiency is a contradicted lead: it is listed without a route on purpose
        assert hit[0]["svg"] is not None and hit[0]["route"], (gene, item)


def test_nucleotide_kinase_is_not_penalised_for_either_direction():
    """NDP kinase is written ADP + UTP to ATP + UDP in Human-GEM; making UTP from UDP uses it backwards, which is the physiological use."""
    sp = {"udp": ("UDP", "c"), "utp": ("UTP", "c"), "atp": ("ATP", "c"), "adp": ("ADP", "c"), "ump": ("UMP", "c")}
    rx = {"NDPK": (["adp", "utp"], ["atp", "udp"], -1000, 1000, ["NME1", "NME2"]), "DISP": (["udp"], ["ump", "utp"], -1000, 1000, ["CMPK1"])}
    m = toy_model(rx, sp)
    g = G.Graph(m, allow_names={"UDP", "UTP", "UMP"})
    r = G.find_route(m, g, ["udp"], {"utp"}, k=1)
    assert r and [rid for _, rid, _ in r[0]["steps"]] == ["NDPK"], r


@built
def test_nucleotide_precursors_belong_to_the_same_base_family(A):
    """A pyrimidine nucleotide is reached from uridine, uracil or cytidine, a guanine nucleotide from guanine, guanosine or xanthosine; adenine nucleotides have no supply route."""
    import re
    pyr = re.compile(r"uridine|uracil|cytidine|cytosine|orotate|thymidine|thymine", re.I)
    pur = re.compile(r"adenosine|adenine|guanosine|guanine|inosine|hypoxanthine|xanthosine|xanthine", re.I)
    checked = 0
    for l in A["leads"]:
        text = " ".join(l["explain"])
        if "Precursors that reach it in the model: " not in text or not re.match(r"^d?[ACGUTI](MP|DP|TP)$", l["item"]):
            continue
        assert l["item"] not in ("ATP", "ADP", "AMP"), (l["g"], l["item"])
        names = [e.split(" (")[0].strip() for e in text.split("Precursors that reach it in the model: ")[1].rstrip(".").split("); ")]
        fam = pyr if l["item"][:1] in "UCT" else pur
        assert all(fam.search(n) for n in names), (l["g"], l["item"], names)
        checked += 1
    assert checked > 40


@built
def test_no_redox_or_rna_pool_in_a_displayed_route(A):
    for l in A["leads"]:
        text = " ".join(l["explain"]) + " " + (l["route"] or "")
        assert "thioredoxin" not in text and "] RNA" not in text and "] DNA" not in text and "tRNA" not in text, (l["g"], l["item"])


DIST = ROOT / "dist"
PAGES = ["CDG_treatment_hypothesis_atlas.html", "CDG_results_review.html"]


@pytest.mark.skipif(not all((DIST / n).exists() for n in PAGES), reason="pages not built")
@pytest.mark.parametrize("name", PAGES)
def test_standalone_pages_need_nothing_outside_themselves(name):
    """Each page opens from disk without a network: no external image, script, stylesheet or font, and every image is a data URI.
    A link to a source (a paper, a database) may point outside; it is navigation, not something the page needs (tests/test_sources.py checks those links)."""
    import re
    s = (DIST / name).read_text(encoding="utf-8")
    assert not re.search(r'\bsrc="(?!data:)', s)
    markup = re.sub(r"<script.*?</script>", "", s, flags=re.S)           # the static markup; the page script builds its links from data
    for tag in re.findall(r"<[a-zA-Z][^>]*\bhref=[^>]*>", markup):
        assert tag.startswith("<a ") and (re.search(r'href="#[^"]*"', tag) or re.search(r'href="https://[^"]+"', tag)), tag[:100]
    assert "/_blob/" not in s and "@import" not in s
    assert not re.search(r"url\((?!data:)['\"]?(?:https?:)?//", s)
    assert "<script src" not in s and "<link " not in s
    for m in re.finditer(r'<img [^>]*src="([^"]{0,40})', s):
        assert m.group(1).startswith("data:image/"), m.group(1)


@built
def test_no_missing_value_is_shown_as_nan(A):
    """A table cell without a value must be empty, never the word 'nan'."""
    for g in A["genes"]:
        for k, v in g.items():
            if isinstance(v, str):
                assert v.strip().lower() not in ("nan", "none", "null"), (g["g"], k)
    for l in A["leads"]:
        for f in ("explain", "caveats", "atoms"):
            for x in l[f]:
                assert x.strip().lower() not in ("nan", "none"), (l["g"], l["item"], f)


@built
def test_caps_never_leave_a_lead_above_its_cap(A):
    """Caps lower a tier: cobalt and nickel, toxic or waste items and flux-only leads without a route are at most C or D; degradative enzymes have no product lead above C."""
    for l in A["leads"]:
        if not l["ec"].startswith("specific"):
            continue
        if l["item"] in ("cobalt", "nickel", "oxalate", "sulfite", "galactitol"):
            assert l["tier"] in "CD", (l["g"], l["item"], l["tier"])
        if l["g"] in leads.DEGRADATIVE_GENES and l["role"] in ("product", "bypass"):
            raise AssertionError(("degradative gene with a product lead", l["g"], l["item"]))
        if l["role"] == "bypass" and not l["route"] and not any("Precursors that reach" in e for e in l["explain"]):
            assert l["tier"] in "CD", (l["g"], l["item"], l["tier"])


@built
def test_nad_pool_members_other_than_the_ligand_or_its_precursor_are_tier_c(A):
    for l in A["leads"]:
        if l["cat"] == "cofactor form" and l["role"] == "cofactor" and any("one pyridine nucleotide pool" in e for e in l["explain"]):
            assert l["tier"] in "CD", (l["g"], l["item"], l["tier"])


@built
def test_cad_has_no_sugar_route_to_its_own_pyrimidine_pool(A):
    for l in A["leads"]:
        if l["g"] == "CAD" and l["item"] in ("UDP-glucose", "UDP-glucuronate", "CMP-N-acetylneuraminate"):
            assert l["tier"] in "CD" and "glucose →[" not in " ".join(l["explain"]), (l["item"], l["tier"])


@built
def test_explanations_and_caveats_do_not_contradict_or_start_in_lower_case(A):
    for l in A["leads"]:
        cav = " ".join(l["caveats"])
        assert not ("cannot be traced" in cav and "A participant of the gene's reaction" in cav), (l["g"], l["item"])
        for x in l["explain"] + l["caveats"]:
            assert x[:1] == x[:1].upper(), (l["g"], l["item"], x[:40])


@built
def test_uptake_notes_follow_every_route_that_shows_the_gene(A):
    for l in A["leads"]:
        shown = " ".join(l["explain"])
        for gene, note in leads.UPTAKE_NOTES.items():
            if f"[{gene}]" in shown or f"/{gene}]" in shown or f"[{gene}/" in shown:
                assert note in l["caveats"], (l["g"], l["item"], gene)



# ---------------------------------------------------------------------------------------------------------------------------------
# Other methods tab: top results of the drug stacks, target matcher, MATRIX, accumulation, flux, L1000, OREVID and expression reversal
# ---------------------------------------------------------------------------------------------------------------------------------
OMJ = ROOT / "data" / "other_methods.json"
built_om = pytest.mark.skipif(not (OMJ.exists() and ATLAS.exists()), reason="other_methods.json not built")


@pytest.fixture(scope="module")
def OM():
    return json.loads(OMJ.read_text(encoding="utf-8"))


def method(OM, key):
    return next(m for m in OM["methods"] if m["key"] == key)


def source_layout():
    from layout import Layout
    return Layout(ROOT.parent)


@built_om
def test_other_methods_has_every_method_and_rows_match_their_columns(OM, A):
    assert [m["key"] for m in OM["methods"]] == ["d2", "d1", "targets", "matrix", "accumulation", "flux", "l1000", "orevid", "reversal"]
    genes = {g["g"] for g in A["genes"]}
    for m in OM["methods"]:
        assert m["n_rows"] == len(m["rows"]) > 0 and m["verdict"] and m["facts"] and m["reading"] and m["limits"], m["key"]
        assert {r[0] for r in m["rows"]} <= genes, m["key"]
        assert all(len(r) == len(m["cols"]) for r in m["rows"]), m["key"]
        for b in m["blocks"]:
            assert all(len(r) == len(b["cols"]) for r in b["rows"]), (m["key"], b["title"])
    for k in ("d1", "d2"):
        per = {}
        for r in method(OM, k)["rows"]:
            per.setdefault(r[0], []).append(r)
        assert set(per) == genes and all(len(v) == 10 for v in per.values()), k
        assert all(1 <= r[1] <= 10 for v in per.values() for r in v), k


@built_om
def test_stack_menu_is_the_drugs_in_the_top_ten_of_half_of_the_genes(OM, A):
    half = len(A["genes"]) / 2
    for k in ("d1", "d2"):
        m = method(OM, k)
        cnt = {}
        for r in m["rows"]:
            cnt[r[2]] = cnt.get(r[2], 0) + 1
        for name, n, _share, flag in m["blocks"][0]["rows"]:
            assert cnt[name] == n and (flag == 1) == (n >= half), (k, name)
        assert {r[2] for r in m["rows"] if r[4] == 1} == {name for name, n in cnt.items() if n >= half}, k


@built_om
def test_numbers_of_the_scored_methods_are_those_of_the_scorer_summaries(OM):
    res = source_layout().bench / "results"
    if not res.exists():
        pytest.skip("scorer summaries not found next to the atlas folder")
    names = {"d2": "stack_v2_D2_drug_with_matrix_sealedB", "d1": "stack_v2_D1_drug_without_matrix_sealedB", "targets": "targets_sealedA_amended", "matrix": "matrix_sealedA_amended", "flux": "metabolic_v2_sealedA_amended"}
    for k, n in names.items():
        d = json.loads((res / f"{n}_summary.json").read_text(encoding="utf-8"))
        g = method(OM, k)["glance"]
        assert g["mpr"] == pytest.approx(d["skill"]["mpr"], abs=1e-12), k
        assert g["gain"] == pytest.approx(d["skill"]["gain_vs_gene_shuffle_null"], abs=1e-12), k
        assert g["top25"] == pytest.approx(d["skill"]["topk"]["25"]["recall"], abs=1e-12), k


@built_om
def test_target_matcher_rows_are_every_row_of_its_cdg_output(OM):
    import pandas as pd
    lay = source_layout()
    f = lay.targets / "results" / "hits_detailed.csv"
    if not f.exists():
        pytest.skip("target matcher output not found")
    src = pd.read_csv(f)
    m = method(OM, "targets")
    assert len(m["rows"]) == len(src) and {r[0] for r in m["rows"]} == set(src["gene"])
    assert {(r[0], r[2].upper()) for r in m["rows"] if r[4] == "yes"} == {(g, i.upper()) for g, i, d in zip(src["gene"], src["intervention"], src["direction_compatible"]) if d == "yes"}


@built_om
def test_matrix_lists_have_twenty_ranked_drugs_per_gene_and_label(OM):
    lists = {}
    for r in method(OM, "matrix")["rows"]:
        lists.setdefault((r[0], r[1]), []).append(r[2])
    assert len(lists) == 194 and all(sorted(v) == list(range(1, 21)) for v in lists.values())


@built_om
def test_flux_rows_say_map_only_when_the_atlas_lead_has_a_map(OM, A):
    by = {}
    for lead in A["leads"]:
        for nm in [lead["item"]] + list(lead.get("syn") or []):
            by.setdefault((lead["g"], nm.lower()), lead)
    for r in method(OM, "flux")["rows"]:
        lead = by.get((r[0], r[2].lower()))
        if r[7] == 2:
            assert lead is not None and lead["svg"] is not None, r
        elif r[7] == 1:
            assert lead is not None and lead["svg"] is None, r
        else:
            assert lead is None, r


@built_om
def test_other_methods_text_has_no_nan_and_no_em_dash(OM):
    def walk(x):
        if isinstance(x, str):
            yield x
        elif isinstance(x, list):
            for y in x:
                yield from walk(y)
        elif isinstance(x, dict):
            for y in x.values():
                yield from walk(y)
    for s in walk(OM):
        assert s.strip().lower() not in ("nan", "none"), s
        assert "—" not in s, s


@pytest.mark.skipif(not ((ROOT / "dist" / "cdg_other_methods_top_results.csv").exists() and OMJ.exists()), reason="not built")
def test_other_methods_csv_has_every_row(OM):
    import csv
    with open(ROOT / "dist" / "cdg_other_methods_top_results.csv", encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh))
    assert rows[0] == ["method", "gene", "rank", "item", "score", "direction", "stage", "detail"]
    assert len(rows) - 1 == sum(m["n_rows"] for m in OM["methods"])


@pytest.mark.skipif(not (ROOT / "dist" / "CDG_treatment_hypothesis_atlas.html").exists(), reason="pages not built")
def test_atlas_page_has_the_other_methods_tab():
    s = (ROOT / "dist" / "CDG_treatment_hypothesis_atlas.html").read_text(encoding="utf-8")
    assert 'id="p-methods"' in s and "Other methods" in s and '"methods":{"meta"' in s
    assert 'id="p-sources"' in s and '"refs":{"meta"' in s


def test_deck_lists_the_other_methods_slides():
    d = json.loads((ROOT / "deck" / "deck.json").read_text(encoding="utf-8"))
    ids = [i for i in d["order"] if i.startswith("om-")]
    assert len(ids) == 8 and len(set(d["order"])) == len(d["order"])
    assert all((ROOT / "deck" / "slides" / f"{i}.html").exists() for i in ids)
    assert d["sections"]["other"]["start"] == "om-overview" and d["order"].index("om-overview") > d["order"].index("val-next")


QA_RESULT = ROOT / "qa" / "overflow_result.json"


@pytest.mark.skipif(not QA_RESULT.exists(), reason="overflow check not run")
def test_the_last_overflow_check_found_nothing():
    r = json.loads(QA_RESULT.read_text(encoding="utf-8"))
    assert r["maps"]["bad"] == 0 and r["slides"]["bad"] == 0, r
    for p in r.get("page") or []:
        assert p["bad"] == 0 and not p["errors"] and p["routes"] > 200 and p.get("csv_matches_file") is True and p.get("sources_csv_matches_file") is True and p.get("confidence_csv_matches_file") is True and p.get("weights_csv_matches_file") is True, p


@built_om
def test_every_file_named_on_the_page_exists_in_the_package(OM):
    """The 'Files in the package' lines name paths relative to the package folder; the test runs where the package layout is present."""
    pkg = ROOT.parent
    if not (pkg / "methods").is_dir():
        pytest.skip("not the package layout")
    for m in OM["methods"]:
        for f in m["files"]:
            assert (pkg / f).exists(), (m["key"], f)
