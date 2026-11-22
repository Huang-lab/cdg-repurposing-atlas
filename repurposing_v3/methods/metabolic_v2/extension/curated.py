"""Hand-curated patch rows for the Human-GEM v2.1.1 CDG extension (cdgx).

Every row becomes one line of extension/patch.tsv (build_patch.py merges these rows with the
rule-generated ones).  Conventions:
- Metabolite ids: existing Human-GEM ids (MAMxxxxx + compartment letter); new compartment
  variants of existing metabolites keep the Human-GEM base id (for example MAM01950r, GDP-L-fucose in
  the ER); new metabolites use the base "MCX_<name>" + compartment letter.
- Equations use "=>" (irreversible, lb 0) or "<=>" (reversible); bounds can be overridden.
- GPRs use HGNC symbols; apply_patch.py maps them to Ensembl gene ids (gene_ids.tsv).
- formula "BALANCE:<rxn id>" means: derive formula and charge so that <rxn id> is mass and charge
  balanced (used for glycoprotein intermediates whose protein part is the Human-GEM pseudo-element X).
- confidence A: Rhea reaction plus reviewed UniProt entry; B: literature or UniProt function text
  without a Rhea reaction for the exact step; C: inferred (gap-filled, gene unknown).
- group: a uptake and metals, b absent pathways, c GPR corrections, d 1,5-anhydroglucitol module,
  e cofactor coupling (rule-generated only).
"""

UP = "UniProtKB 2026_04"

ROWS = []


def met(id_, name, formula, charge, chebi="", group="b", evidence="", confidence="A", rule="curated", notes=""):
    ROWS.append(dict(id=id_, group=group, type="metabolite", equation="", gpr="", lb="", ub="", target="",
                     met_name=name, formula=formula, charge=str(charge), compartment=id_[-1], chebi=chebi,
                     route_class="", rhea="", uniprot="", evidence=evidence, confidence=confidence, rule=rule,
                     notes=notes))


def rxn(id_, equation, gpr, group="b", type_="reaction", rhea="", uniprot="", evidence="", confidence="A",
        rule="curated", notes="", route_class="", lb="", ub="", name=""):
    ROWS.append(dict(id=id_, group=group, type=type_, equation=equation, gpr=gpr, lb=str(lb), ub=str(ub), target="",
                     met_name=name, formula="", charge="", compartment="", chebi="", route_class=route_class,
                     rhea=rhea, uniprot=uniprot, evidence=evidence, confidence=confidence, rule=rule, notes=notes))


def gprfix(id_, target, gpr, group="c", uniprot="", evidence="", confidence="B", rule="curated_gpr", notes="", rhea=""):
    ROWS.append(dict(id=id_, group=group, type="gpr_fix", equation="", gpr=gpr, lb="", ub="", target=target,
                     met_name="", formula="", charge="", compartment="", chebi="", route_class="", rhea=rhea,
                     uniprot=uniprot, evidence=evidence, confidence=confidence, rule=rule, notes=notes))


def boundfix(id_, target, lb, ub, group="c", evidence="", confidence="A", rule="curated_bounds", notes=""):
    ROWS.append(dict(id=id_, group=group, type="bounds_fix", equation="", gpr="", lb=str(lb), ub=str(ub), target=target,
                     met_name="", formula="", charge="", compartment="", chebi="", route_class="", rhea="",
                     uniprot="", evidence=evidence, confidence=confidence, rule=rule, notes=notes))


# =====================================================================================================
# (a) metals and nutrient uptake gaps (curated part; plasma-membrane and organelle metal transport
#     reactions themselves are generated from UniProt Rhea transport annotations by build_patch.py)
# =====================================================================================================
for c in "ecgr":
    met(f"MCX_mn2{c}", "Mn2+", "Mn", 2, "CHEBI:29035", group="a",
        evidence="Human-GEM v2.1.1 has no manganese species; Mn(2+) is the UniProt cofactor of many Golgi glycosyltransferases",
        notes="new species (no Mn2+ in Human-GEM)")
rxn("MCX_EX_mn2", "MCX_mn2e <=>", "", group="a", type_="exchange", confidence="A",
    evidence="exchange for the new Mn2+ species; closed for uptake unless a medium opens it", name="Exchange of Mn2+")
rxn("MCX_UPT_fuc", "MAM01159e => MAM01159c", "", group="a", type_="transport", route_class="gapfilled_unknown",
    confidence="C", rule="uptake_gap_audit",
    evidence="L-fucose (6-deoxy-L-galactose) has an exchange but no uptake route in Human-GEM; no human plasma-membrane L-fucose transporter has a Rhea transport annotation in UniProtKB 2026_04",
    notes="replaces first-program unlabelled gap-fill UPT_MAM01159; disabled by the no-gapfill switch",
    name="Gap-filled uptake of L-fucose (transporter unknown)")
rxn("MCX_UPT_rbo_kin", "MAM02841c + MAM01371c => MCX_rbo5pc + MAM01285c + MAM02039c", "", group="b",
    route_class="gapfilled_unknown", confidence="C", rule="pathway_gap",
    evidence="PMID:27194101 (Gerin 2016): 'glycosylation can be partially restored by addition of ribitol to the culture medium' implies a cellular route ribitol to ribitol 5-phosphate; no human ribitol kinase in UniProtKB 2026_04",
    notes="gene unknown; needed for any ribitol-to-CDP-ribitol route and for de novo ribitol 5-phosphate (via the Human-GEM ribose to ribitol reaction)",
    name="Ribitol phosphorylation (kinase unknown)")

# =====================================================================================================
# (b) absent pathways
# -----------------------------------------------------------------------------------------------------
# b1 CDP-ribitol and alpha-dystroglycan O-mannosyl core M3 / matriglycan (ER then Golgi)
# =====================================================================================================
met("MCX_rbo5pc", "D-ribitol 5-phosphate", "C5H11O8P", -2, "CHEBI:57695")
met("MCX_cdprboc", "CDP-L-ribitol", "BALANCE:MCX_CRPPA", 0, "CHEBI:57608")
met("MCX_cdprbog", "CDP-L-ribitol", "BALANCE:MCX_CRPPA", 0, "CHEBI:57608")
rxn("MCX_CRPPA", "MCX_rbo5pc + MAM01623c + MAM02039c => MCX_cdprboc + MAM02759c", "CRPPA", rhea="RHEA:12456",
    uniprot="A4D126", evidence=f"{UP} CRPPA: 'D-ribitol 5-phosphate + CTP + H(+) = CDP-L-ribitol + diphosphate' (PubMed 26687144, 26923585, 27130732); PMID:27194101", name="CDP-ribitol synthesis (CRPPA/ISPD)")
rxn("MCX_T_cdprbo", "MCX_cdprboc + MAM01590g => MCX_cdprbog + MAM01590c", "SLC35A1 or SLC35A4", type_="transport",
    route_class="known_transporter", confidence="B", rhea="RHEA:71579", uniprot="P78382;Q96G79",
    evidence=f"{UP} SLC35A1 and SLC35A4: 'CDP-L-ribitol(in) + CDP(out) = CDP-L-ribitol(out) + CDP(in)'",
    notes="CMP used as the Golgi antiport partner (Golgi CDP is not a Human-GEM species); confidence B for that substitution",
    name="Golgi import of CDP-ribitol")
met("MCX_aDGr", "alpha-dystroglycan mucin-domain [protein]-L-Thr (acceptor)", "XH", 0, "",
    notes="pseudo-protein acceptor, Human-GEM convention (X = protein residue)")
rxn("MCX_SRC_aDG", "=> MCX_aDGr", "", type_="reaction", confidence="A", rule="acceptor_supply",
    evidence="acceptor supply, as Human-GEM supplies [protein]-L-asparagine for N-glycosylation", name="Supply of alpha-dystroglycan acceptor")
for c in "rg":
    met(f"MCX_aDG_M{c}", "3-O-(alpha-D-mannosyl)-L-Thr-[alpha-DG]", "BALANCE:MCX_POMT", 0, "")
rxn("MCX_POMT", "MAM01734r + MCX_aDGr => MCX_aDG_Mr + MAM01733r + MAM02039r", "POMT1 and POMT2",
    rhea="RHEA:53396", uniprot="Q9Y6A1;Q9UKY4", evidence=f"{UP} POMT1, POMT2: 'dolichyl beta-D-mannosyl phosphate + L-threonyl-[protein] = 3-O-(alpha-D-mannosyl)-L-threonyl-[protein] + dolichyl phosphate + H(+)'",
    notes="POMT1-POMT2 heterocomplex (both required)", name="Protein O-mannosyltransferase (alpha-DG)")
met("MCX_aDG_GnMr", "GlcNAc-b1,4-Man-O-Thr-[alpha-DG]", "BALANCE:MCX_POMGNT2", 0)
rxn("MCX_POMGNT2", "MAM03111r + MCX_aDG_Mr => MCX_aDG_GnMr + MAM03106r + MAM02039r", "POMGNT2", rhea="RHEA:37663",
    uniprot="Q8NAT1", evidence=f"{UP} POMGNT2: 'O-(alpha-D-mannosyl)-L-threonyl-[protein] + UDP-GlcNAc = O-(GlcNAc-beta-1,4-Man)-Thr + UDP + H(+)'", name="POMGNT2")
met("MCX_aDG_GaGnMr", "GalNAc-b1,3-GlcNAc-b1,4-Man-O-Thr-[alpha-DG] (core M3)", "BALANCE:MCX_B3GALNT2", 0)
rxn("MCX_B3GALNT2", "MAM03110r + MCX_aDG_GnMr => MCX_aDG_GaGnMr + MAM03106r + MAM02039r", "B3GALNT2", rhea="RHEA:37667",
    uniprot="Q8NCR0", evidence=f"{UP} B3GALNT2 (RHEA:37667), ER and Golgi", name="B3GALNT2")
met("MCX_aDG_GaGnMPr", "GalNAc-b1,3-GlcNAc-b1,4-(6-P-Man)-O-Thr-[alpha-DG]", "BALANCE:MCX_POMK", 0)
met("MCX_aDG_GaGnMPg", "GalNAc-b1,3-GlcNAc-b1,4-(6-P-Man)-O-Thr-[alpha-DG]", "BALANCE:MCX_POMK", 0)
rxn("MCX_POMK", "MAM01371r + MCX_aDG_GaGnMr => MCX_aDG_GaGnMPr + MAM01285r + MAM02039r", "POMK", rhea="RHEA:52616",
    uniprot="Q9H5K3", evidence=f"{UP} POMK (RHEA:52616), ER", name="POMK")
rxn("MCX_V_aDG", "MCX_aDG_GaGnMPr => MCX_aDG_GaGnMPg", "", type_="transport", route_class="vesicular_secretory",
    confidence="B", rule="secretory_transit", evidence="glycoprotein ER-to-Golgi transit (COPII), not gene-specific in the model", name="ER to Golgi transit of phospho-core-M3 alpha-DG")
met("MCX_aDG_R1g", "Rbo5P-core M3-[alpha-DG]", "BALANCE:MCX_FKTN", 0)
rxn("MCX_FKTN", "MCX_cdprbog + MCX_aDG_GaGnMPg => MCX_aDG_R1g + MAM01590g + MAM02039g", "FKTN", rhea="RHEA:36551",
    uniprot="O75072", evidence=f"{UP} FKTN (RHEA:36551); PMID:27194101", name="FKTN ribitol-5-phosphate transferase")
met("MCX_aDG_R2g", "Rbo5P-Rbo5P-core M3-[alpha-DG]", "BALANCE:MCX_FKRP", 0)
rxn("MCX_FKRP", "MCX_cdprbog + MCX_aDG_R1g => MCX_aDG_R2g + MAM01590g + MAM02039g", "FKRP", rhea="RHEA:39867",
    uniprot="Q9H9S5", evidence=f"{UP} FKRP (RHEA:39867); PMID:27194101", name="FKRP ribitol-5-phosphate transferase")
met("MCX_aDG_XR2g", "Xyl-b1,4-Rbo5P-Rbo5P-core M3-[alpha-DG]", "BALANCE:MCX_RXYLT1", 0)
rxn("MCX_RXYLT1", "MAM03112g + MCX_aDG_R2g => MCX_aDG_XR2g + MAM03106g + MAM02039g", "RXYLT1", rhea="RHEA:57880",
    uniprot="Q9Y2B1", evidence=f"{UP} RXYLT1 (RHEA:57880)", name="RXYLT1")
met("MCX_aDG_GXR2g", "GlcA-b1,3-Xyl-Rbo5P2-core M3-[alpha-DG]", "BALANCE:MCX_B4GAT1", 0)
rxn("MCX_B4GAT1", "MAM03109g + MCX_aDG_XR2g => MCX_aDG_GXR2g + MAM03106g + MAM02039g", "B4GAT1", rhea="RHEA:46860",
    uniprot="O43505", evidence=f"{UP} B4GAT1 (RHEA:46860)", name="B4GAT1")
met("MCX_aDG_LXg", "Xyl-a1,3-GlcA-...-[alpha-DG] (matriglycan, first xylose)", "BALANCE:MCX_LARGE_X", 0)
rxn("MCX_LARGE_X", "MAM03112g + MCX_aDG_GXR2g => MCX_aDG_LXg + MAM03106g + MAM02039g", "LARGE1 or LARGE2",
    rhea="RHEA:57336", uniprot="O95461;Q8N3Y3", evidence=f"{UP} LARGE1, LARGE2 (RHEA:57336)", name="LARGE xylosyltransferase")
met("MCX_aDG_MGg", "matriglycan-bearing alpha-DG (one [Xyl-GlcA] repeat, functional-glycan proxy)", "BALANCE:MCX_LARGE_G", 0)
rxn("MCX_LARGE_G", "MAM03109g + MCX_aDG_LXg => MCX_aDG_MGg + MAM03106g + MAM02039g", "LARGE1 or LARGE2",
    rhea="RHEA:67924", uniprot="O95461;Q8N3Y3", evidence=f"{UP} LARGE1, LARGE2 (RHEA:67924)",
    notes="one repeat stands for the matriglycan polymer", name="LARGE glucuronyltransferase")
# core M1 (POMGNT1) on Golgi O-Man
rxn("MCX_V_aDG_M", "MCX_aDG_Mr => MCX_aDG_Mg", "", type_="transport", route_class="vesicular_secretory", confidence="B",
    rule="secretory_transit", evidence="glycoprotein ER-to-Golgi transit", name="ER to Golgi transit of O-Man alpha-DG")
met("MCX_aDG_M1g", "GlcNAc-b1,2-Man-O-Thr-[alpha-DG] (core M1)", "BALANCE:MCX_POMGNT1", 0)
rxn("MCX_POMGNT1", "MAM03111g + MCX_aDG_Mg => MCX_aDG_M1g + MAM03106g + MAM02039g", "POMGNT1", rhea="RHEA:54128",
    uniprot="Q8WZA1", evidence=f"{UP} POMGNT1 (RHEA:54128, GlcNAc-beta-1,2 onto O-Man-Thr)",
    name="POMGNT1 (core M1)")

# b2 O-fucose, O-glucose, O-GlcNAc on EGF repeats and TSRs (ER, then Golgi for Fringe)
met("MAM01950r", "GDP-L-fucose", "C16H23N5O15P2", -2, "CHEBI:57964", notes="ER pool of GDP-L-fucose (new compartment variant)")
met("MAM01948r", "GDP", "C10H12N5O11P2", -3, "CHEBI:58189", notes="ER pool of GDP (new compartment variant)")
rxn("MCX_T_gdpfuc_r", "MAM01950c + MAM01948r => MAM01950r + MAM01948c", "", type_="transport", route_class="gapfilled_unknown",
    confidence="C", rule="pathway_gap",
    evidence="POFUT1 and POFUT2 are ER enzymes (UniProt location) that use GDP-L-fucose; no ER GDP-fucose transporter has a Rhea annotation in UniProtKB 2026_04",
    name="ER import of GDP-fucose (transporter unknown)")
met("MCX_egfr", "EGF-like domain [protein]-L-Ser/Thr (acceptor)", "XH", 0, notes="pseudo-protein acceptor")
rxn("MCX_SRC_egf", "=> MCX_egfr", "", rule="acceptor_supply", evidence="acceptor supply", name="Supply of EGF-repeat acceptor")
met("MCX_tsrr", "thrombospondin type-1 repeat [protein]-L-Ser/Thr (acceptor)", "XH", 0, notes="pseudo-protein acceptor")
rxn("MCX_SRC_tsr", "=> MCX_tsrr", "", rule="acceptor_supply", evidence="acceptor supply", name="Supply of TSR acceptor")
for c in "rg":
    met(f"MCX_egf_F{c}", "3-O-(alpha-L-fucosyl)-Ser/Thr-[EGF]", "BALANCE:MCX_POFUT1", 0)
rxn("MCX_POFUT1", "MAM01950r + MCX_egfr => MCX_egf_Fr + MAM01948r + MAM02039r", "POFUT1", rhea="RHEA:70491",
    uniprot="Q9H488", evidence=f"{UP} POFUT1 (RHEA:63644, RHEA:70491), ER", name="POFUT1")
rxn("MCX_V_egf_F", "MCX_egf_Fr => MCX_egf_Fg", "", type_="transport", route_class="vesicular_secretory", confidence="B",
    rule="secretory_transit", evidence="glycoprotein ER-to-Golgi transit", name="ER to Golgi transit of O-Fuc EGF")
met("MCX_egf_GnFg", "GlcNAc-b1,3-Fuc-O-[EGF] (Fringe product)", "BALANCE:MCX_FNG", 0)
rxn("MCX_FNG", "MAM03111g + MCX_egf_Fg => MCX_egf_GnFg + MAM03106g + MAM02039g", "LFNG or MFNG or RFNG",
    rhea="RHEA:70531", uniprot="Q8NES3", evidence=f"{UP} LFNG (RHEA:70531, RHEA:70511); MFNG, RFNG paralogs checked in qc", name="Fringe GlcNAc-transferase")
met("MCX_tsr_Fr", "3-O-(alpha-L-fucosyl)-Ser/Thr-[TSR]", "BALANCE:MCX_POFUT2", 0)
rxn("MCX_POFUT2", "MAM01950r + MCX_tsrr => MCX_tsr_Fr + MAM01948r + MAM02039r", "POFUT2", rhea="RHEA:70491",
    uniprot="Q9Y2G5", evidence=f"{UP} POFUT2 (RHEA:63644, RHEA:70491), ER", name="POFUT2")
met("MCX_tsr_GFr", "Glc-b1,3-Fuc-O-[TSR]", "BALANCE:MCX_B3GLCT", 0)
rxn("MCX_B3GLCT", "MAM03108r + MCX_tsr_Fr => MCX_tsr_GFr + MAM03106r + MAM02039r", "B3GLCT", rhea="RHEA:70547",
    uniprot="Q6Y288", evidence=f"{UP} B3GLCT (RHEA:70543, RHEA:70547), ER", name="B3GLCT")
met("MCX_egf_Gr", "3-O-(beta-D-glucosyl)-Ser-[EGF]", "BALANCE:MCX_POGLUT1", 0)
rxn("MCX_POGLUT1", "MAM03108r + MCX_egfr => MCX_egf_Gr + MAM03106r + MAM02039r", "POGLUT1", rhea="RHEA:58116",
    uniprot="Q8NBL1", evidence=f"{UP} POGLUT1 (RHEA:58116), ER lumen", name="POGLUT1")
met("MCX_egf_XGr", "Xyl-a1,3-Glc-O-[EGF]", "BALANCE:MCX_GXYLT", 0)
rxn("MCX_GXYLT", "MAM03112r + MCX_egf_Gr => MCX_egf_XGr + MAM03106r + MAM02039r", "GXYLT1 or GXYLT2", rhea="RHEA:56064",
    uniprot="Q4G148", evidence=f"{UP} GXYLT1 (RHEA:56064)", name="GXYLT1/2")
met("MCX_egf_XXGr", "Xyl-a1,3-Xyl-a1,3-Glc-O-[EGF]", "BALANCE:MCX_XXYLT1", 0)
rxn("MCX_XXYLT1", "MAM03112r + MCX_egf_XGr => MCX_egf_XXGr + MAM03106r + MAM02039r", "XXYLT1", rhea="RHEA:22820",
    uniprot="Q8NBI6", evidence=f"{UP} XXYLT1 (RHEA:22820), ER", name="XXYLT1")
met("MCX_egf_Gnr", "3-O-(N-acetyl-beta-D-glucosaminyl)-Ser/Thr-[EGF]", "BALANCE:MCX_EOGT", 0)
rxn("MCX_EOGT", "MAM03111r + MCX_egfr => MCX_egf_Gnr + MAM03106r + MAM02039r", "EOGT", rhea="RHEA:48908",
    uniprot="Q5NDL2", evidence=f"{UP} EOGT (RHEA:48904, RHEA:48908), ER lumen", name="EOGT")
# b3 nucleocytoplasmic O-GlcNAc
met("MCX_oglcnacc", "3-O-(N-acetyl-beta-D-glucosaminyl)-L-seryl-[protein] (nucleocytoplasmic)", "BALANCE:MCX_OGT", 0)
rxn("MCX_OGT", "MAM03111c + MAM00205c => MCX_oglcnacc + MAM03106c + MAM02039c", "OGT", rhea="RHEA:48904",
    uniprot="O15294", evidence=f"{UP} OGT (RHEA:48904), nucleus and cytoplasm", name="OGT")
rxn("MCX_OGA", "MCX_oglcnacc + MAM02040c => MAM02527c + MAM00205c", "OGA", rhea="RHEA:48876", uniprot="O60502",
    evidence=f"{UP} OGA (RHEA:48876)", name="OGA")
# b4 TMTC and TMEM260 O-mannosylation (cadherins, IPT domains)
met("MCX_cadhr", "cadherin EC-domain [protein]-L-Ser/Thr (acceptor)", "XH", 0)
rxn("MCX_SRC_cadh", "=> MCX_cadhr", "", rule="acceptor_supply", evidence="acceptor supply", name="Supply of cadherin acceptor")
met("MCX_cadh_Mr", "O-Man-Ser/Thr-[cadherin]", "BALANCE:MCX_TMTC", 0)
rxn("MCX_TMTC", "MAM01734r + MCX_cadhr => MCX_cadh_Mr + MAM01733r + MAM02039r", "TMTC1 or TMTC2 or TMTC3 or TMTC4",
    rhea="RHEA:53396", uniprot="Q6ZXV5", evidence=f"{UP} TMTC3 (RHEA:17377, RHEA:53396); TMTC1, 2, 4 paralogs checked in qc", name="TMTC O-mannosyltransferases")
met("MCX_iptr", "IPT/TIG domain [protein]-L-Ser/Thr (acceptor)", "XH", 0)
rxn("MCX_SRC_ipt", "=> MCX_iptr", "", rule="acceptor_supply", evidence="acceptor supply", name="Supply of IPT-domain acceptor")
met("MCX_ipt_Mr", "O-Man-Ser/Thr-[IPT domain]", "BALANCE:MCX_TMEM260", 0)
rxn("MCX_TMEM260", "MAM01734r + MCX_iptr => MCX_ipt_Mr + MAM01733r + MAM02039r", "TMEM260", rhea="RHEA:53396",
    uniprot="Q9NX78", evidence=f"{UP} TMEM260 (RHEA:17377, RHEA:53396)", name="TMEM260")
# b5 dolichol synthesis (polyprenol to dolichol via polyprenal and dolichal)
met("MCX_polyprenalc", "di-trans,poly-cis-polyprenal", "BALANCE:MCX_DHRSX_1", 0, "")
met("MCX_dolichalc", "di-trans,poly-cis-dolichal", "BALANCE:MCX_SRD5A3", 0, "")
rxn("MCX_DHRSX_1", "MAM01656c + MAM02552c => MCX_polyprenalc + MAM02553c + MAM02039c", "DHRSX", rhea="RHEA:80719",
    uniprot="Q8N5I4", evidence=f"{UP} DHRSX: 'polyprenol + NAD(+) = polyprenal + NADH + H(+)' (RHEA:80719)",
    notes="Human-GEM polyprenol species is 'dehydrodolichol' (MAM01656)", name="DHRSX polyprenol dehydrogenase")
rxn("MCX_SRD5A3", "MCX_polyprenalc + MAM02555c + MAM02039c => MCX_dolichalc + MAM02554c", "SRD5A3", rhea="RHEA:80727",
    uniprot="Q9H8P0", evidence=f"{UP} SRD5A3: 'dolichal + NADP(+) = polyprenal + NADPH + H(+)', physiological direction right-to-left (RHEA:80727)",
    name="SRD5A3 polyprenal reductase")
rxn("MCX_DHRSX_2", "MCX_dolichalc + MAM02555c + MAM02039c => MAM01730c + MAM02554c", "DHRSX", rhea="RHEA:80731",
    uniprot="Q8N5I4", evidence=f"{UP} DHRSX: 'dolichol + NADP(+) = dolichal + NADPH + H(+)', physiological direction right-to-left (RHEA:80731)",
    name="DHRSX dolichal reductase")
boundfix("MCX_FIX_MAR07260", "MAR07260", 0, 0, group="b",
         evidence="gene-free one-step 'dehydrodolichol + NADPH => dolichol' replaced by the DHRSX, SRD5A3, DHRSX route (UniProt Q8N5I4, Q9H8P0)",
         notes="otherwise SRD5A3 and DHRSX defects are bypassed by a gene-free shortcut")
# b6 GPI-anchor remodelling after attachment (ER MPPE1, Golgi PGAP3 and PGAP2)
for c in "rg":
    met(f"MCX_gpiap_d{c}", "GPI-anchored protein, inositol-deacylated, side-chain EtNP removed", "BALANCE:MCX_MPPE1", 0)
rxn("MCX_MPPE1", "MAM01687r + MAM02040r => MCX_gpiap_dr + MAM01798r + MAM02039r", "MPPE1", rhea="RHEA:83747",
    uniprot="Q53F39", evidence=f"{UP} MPPE1 (RHEA:83747), ER-Golgi intermediate compartment", name="MPPE1 (PGAP5) EtNP removal")
rxn("MCX_V_gpiap", "MCX_gpiap_dr => MCX_gpiap_dg", "", type_="transport", route_class="vesicular_secretory", confidence="B",
    rule="secretory_transit", evidence="GPI-AP ER-to-Golgi transit", name="ER to Golgi transit of GPI-AP")
met("MCX_fa_sn2g", "fatty acid released from GPI sn-2 (generic)", "RCO2", -1, "CHEBI:28868", notes="generic fatty acid; drained by a sink")
rxn("MCX_SINK_fa_sn2", "MCX_fa_sn2g =>", "", type_="reaction", rule="sink", confidence="A", evidence="sink for the generic fatty acid", name="Sink of generic fatty acid")
met("MCX_gpiap_lysog", "lyso-GPI-anchored protein", "BALANCE:MCX_PGAP3", 0)
rxn("MCX_PGAP3", "MCX_gpiap_dg + MAM02040g => MCX_gpiap_lysog + MCX_fa_sn2g + MAM02039g", "PGAP3", rhea="RHEA:83847",
    uniprot="Q96FM1", evidence=f"{UP} PGAP3 (RHEA:83847), Golgi", name="PGAP3 GPI deacylase")
met("MCX_gpiap_matg", "mature GPI-anchored protein (sn-2 stearoyl)", "BALANCE:MCX_PGAP2", 0)
rxn("MCX_PGAP2", "MCX_gpiap_lysog + MAM02941c => MCX_gpiap_matg + MAM01597c", "PGAP2", rhea="RHEA:83851",
    uniprot="Q9UHJ9", confidence="B", evidence=f"{UP} PGAP2 (RHEA:83851, octadecanoyl-CoA), Golgi",
    notes="stearoyl-CoA taken from the cytosolic pool across the Golgi membrane (no Golgi acyl-CoA species in Human-GEM)", name="PGAP2 GPI reacylation")
# b7 ER quality control (UGGT1 reglucosylation, EDEM3 trimming)
rxn("MCX_UGGT1", "MAM03108r + MAM00153r => MAM00138r + MAM03106r + MAM02039r", "UGGT1 or UGGT2", rhea="RHEA:61304",
    uniprot="Q9NYU2", evidence=f"{UP} UGGT1 (RHEA:61304), ER lumen", notes="UGGT2 paralog checked in qc", name="UGGT reglucosylation")

# =====================================================================================================
# (c) GPR corrections
# =====================================================================================================
gprfix("MCX_GPR_MAR07185", "MAR07185", "PIGA and PIGC and PIGH and PIGP and PIGQ and PIGY", uniprot="Q3MUY2;P57054",
       evidence="first-program finding: PIGP, PIGY and PYURF listed as isozymes; UniProt PIGP and PIGY are subunits of the GPI-GlcNAc transferase complex, PYURF is mitochondrial (UniProt Q96I23 location)",
       notes="PYURF removed; PIGP and PIGY made obligate subunits")
gprfix("MCX_GPR_MAR08379", "MAR08379", "PIGA and PIGC and PIGH and PIGP and PIGQ and PIGY", uniprot="Q3MUY2;P57054",
       evidence="as MCX_GPR_MAR07185 (cytosolic copy of the same step)")
gprfix("MCX_GPR_MAR07271", "MAR07271", "DPM1 and DPM2 and DPM3", uniprot="O60762;O94777;Q9P2X0",
       evidence="ALG12 is the Man7 to Man8 alpha-1,6-mannosyltransferase (UniProt Q9BV10), not a Dol-P-Man synthase subunit")
gprfix("MCX_GPR_MAR07275", "MAR07275", "ALG9", uniprot="Q9H6U8", confidence="A",
       evidence="Man6 to Man7 alpha-1,2-mannosylation is ALG9 (UniProt Q9H6U8 catalytic activity); DPM complex listed in error")
gprfix("MCX_GPR_MAR07276", "MAR07276", "ALG12", uniprot="Q9BV10", confidence="A",
       evidence="Man7 to Man8 alpha-1,6-mannosylation is ALG12 (UniProt Q9BV10 catalytic activity); ALG3 is the Man5 to Man6 step")
gprfix("MCX_GPR_MAR07281", "MAR07281", "ALG10 or ALG10B", uniprot="Q5BKT4", confidence="A",
       evidence="the third glucose (Glc2 to Glc3) is ALG10 (UniProt Q5BKT4); ALG8 adds the second glucose")
gprfix("MCX_GPR_MAR07261", "MAR07261", "", evidence="ALG10 is a glucosyltransferase, not a dolichyl-phosphate phosphatase; the gene of this ER Dol-P phosphatase is left unknown",
       notes="reaction kept, gene removed")
gprfix("MCX_GPR_MAR07254", "MAR07254", "DHDDS and NUS1", uniprot="Q86SQ9;Q96E22", confidence="A", rhea="RHEA:53008",
       evidence=f"{UP} NUS1: subunit of the cis-prenyltransferase complex with DHDDS (RHEA:53008 listed for NUS1)")
gprfix("MCX_GPR_MAR20098", "MAR20098", "DHDDS and NUS1", uniprot="Q86SQ9;Q96E22", confidence="A", rhea="RHEA:53008",
       evidence=f"{UP} NUS1 and DHDDS form the cis-prenyltransferase")
gprfix("MCX_GPR_MAR07285", "MAR07285",
       "(STT3A and DDOST and RPN1 and RPN2 and DAD1 and OSTC) or (STT3B and DDOST and RPN1 and RPN2 and DAD1 and (TUSC3 or MAGT1))",
       uniprot="Q9NRP0;Q9H0U3", evidence="UniProt OSTC: subunit of the STT3A-containing OST complex; MAGT1: subunit of the STT3B-containing OST complex, paralog of TUSC3",
       notes="OSTC and MAGT1 added (both CDG genes absent from Human-GEM)")
gprfix("MCX_GPR_MAR09547", "MAR09547", "GNPTAB and GNPTG", uniprot="Q9UJJ9",
       evidence="UniProt GNPTG: non-catalytic gamma subunit of the GlcNAc-1-phosphotransferase complex")
gprfix("MCX_GPR_MAR07287", "MAR07287", "GANAB and PRKCSH", uniprot="P14314",
       evidence="UniProt PRKCSH: regulatory beta subunit of glucosidase II (GANAB)")
gprfix("MCX_GPR_MAR07273", "MAR07273", "RFT1", uniprot="Q96AA3", confidence="B",
       evidence="UniProt RFT1: 'intramembrane glycolipid transporter' of the dolichol-linked oligosaccharide pathway (Man5GlcNAc2-PP-Dol translocation)")
gprfix("MCX_GPR_MAR07272", "MAR07272", "MPDU1", uniprot="O75352", confidence="C",
       evidence="UniProt MPDU1: required for normal utilization of the mannose and glucose donors Dol-P-Man and Dol-P-Glc; the flip is the only model step that represents utilization across the ER membrane",
       notes="proxy assignment")
gprfix("MCX_GPR_MAR00316", "MAR00316", "MPDU1", uniprot="O75352", confidence="C", evidence="as MCX_GPR_MAR07272 (Dol-P-Glc)",
       notes="proxy assignment")
gprfix("MCX_GPR_MAR07293", "MAR07293", "MAN1A1 or MAN1C1 or MAN1B1 or MAN1A2 or EDEM3", uniprot="Q9BZQ6", confidence="A",
       rhea="RHEA:56008", evidence=f"{UP} EDEM3 alpha-1,2-mannosidase (RHEA:56008), ER lumen")

# =====================================================================================================
# (d) 1,5-anhydroglucitol module
# =====================================================================================================
for c in "ecr":
    met(f"MCX_15ag{c}", "1,5-anhydro-D-glucitol", "C6H12O5", 0, "CHEBI:16070", group="d")
for c in "cr":
    met(f"MCX_15ag6p{c}", "1,5-anhydro-D-glucitol 6-phosphate", "C6H11O8P", -2, "CHEBI:85216", group="d")
rxn("MCX_EX_15ag", "MCX_15age <=>", "", group="d", type_="exchange", evidence="exchange for 1,5-AG (plasma polyol)", name="Exchange of 1,5-anhydroglucitol")
rxn("MCX_UPT_15ag", "MCX_15age <=> MCX_15agc", "", group="d", type_="transport", route_class="gapfilled_unknown", confidence="C",
    rule="pathway_gap", evidence="PMID:30626647: 1,5-AG 'a compound normally present in human plasma' is phosphorylated inside neutrophils; the cellular uptake route is not annotated in UniProtKB 2026_04",
    name="Uptake of 1,5-anhydroglucitol (transporter unknown)")
rxn("MCX_HK_15ag", "MCX_15agc + MAM01371c => MCX_15ag6pc + MAM01285c + MAM02039c", "HK1 or HK2 or HK3", group="d",
    confidence="B", evidence="PMID:30626647: '1,5AG6P is made by phosphorylation of 1,5-anhydroglucitol ... by side activities of ADP-glucokinase and low-KM hexokinases'",
    name="Hexokinase side activity on 1,5-AG")
rxn("MCX_ADPGK_15ag", "MCX_15agc + MAM01285c => MCX_15ag6pc + MAM01334c + MAM02039c", "ADPGK", group="d", confidence="B",
    evidence="PMID:30626647 (ADP-glucokinase side activity)", name="ADP-glucokinase side activity on 1,5-AG")
rxn("MCX_SLC37A4_15ag6p", "MCX_15ag6pc + MAM02751r <=> MCX_15ag6pr + MAM02751c", "SLC37A4", group="d", type_="transport",
    route_class="known_transporter", confidence="B",
    evidence="PMID:30626647: 'G6PT and G6PC3 collaborate to destroy 1,5-anhydroglucitol-6-phosphate'; antiport stoichiometry as UniProt O43826 RHEA:71535 (G6P/Pi)",
    name="ER import of 1,5-AG6P by G6PT")
rxn("MCX_G6PC3_15ag6p", "MCX_15ag6pr + MAM02040r => MCX_15agr + MAM02751r", "G6PC3", group="d", confidence="B",
    evidence="PMID:30626647 (G6PC3 dephosphorylates 1,5AG6P)", name="G6PC3 1,5-AG6P phosphatase")
rxn("MCX_T_15ag_r", "MCX_15agr <=> MCX_15agc", "", group="d", type_="transport", route_class="gapfilled_unknown", confidence="C",
    rule="pathway_gap", evidence="return of 1,5-AG from the ER lumen (route not characterised)", name="ER exit of 1,5-AG")

# =====================================================================================================
# (a) manganese routes, curated per direction (UniProt Rhea transport text, direction from function text)
# =====================================================================================================
rxn("MCX_MN_IMPORT", "MCX_mn2e => MCX_mn2c", "SLC39A8 or SLC39A14 or SLC11A2", group="a", type_="transport",
    route_class="known_transporter", confidence="A", rhea="RHEA:62260;RHEA:29007", uniprot="Q9C0K1;Q15043;P49281",
    evidence="UniProtKB 2026_04 SLC39A8, SLC39A14: 'Mn(2+)(out) + 2 hydrogencarbonate(out) = Mn(2+)(in) + 2 hydrogencarbonate(in)' (PubMed 31699897 for SLC39A8); SLC11A2 Mn(2+) transport (RHEA:29007)",
    notes="plasma-membrane Mn2+ import; TRP channels listed by UniProt as Mn-permeable are not included", name="Mn2+ import")
rxn("MCX_MN_EXPORT", "MCX_mn2c => MCX_mn2e", "SLC30A10", group="a", type_="transport", route_class="known_transporter",
    confidence="A", rhea="RHEA:73059", uniprot="Q6XR72",
    evidence="UniProtKB 2026_04 SLC30A10: 'Mn(2+)(out) + Ca(2+)(in) = Mn(2+)(in) + Ca(2+)(out)' (manganese efflux)",
    name="Mn2+ export")
rxn("MCX_MN_GOLGI", "MCX_mn2c => MCX_mn2g", "TMEM165 or ATP2C1 or ATP2C2", group="a", type_="transport",
    route_class="known_transporter", confidence="A", rhea="RHEA:76635;RHEA:66820", uniprot="Q9HC07;P98194;O75185",
    evidence="UniProtKB 2026_04 TMEM165: 'Mn(2+)(in) + n H(+)(out) = Mn(2+)(out) + n H(+)(in)' (Golgi; PubMed 32047108); ATP2C1/ATP2C2: 'Mn(2+)(in) + ATP + H2O = Mn(2+)(out) + ADP + phosphate + H(+)'",
    notes="cytosol to Golgi lumen; ATP use of ATP2C1/2 not modelled", name="Mn2+ import into the Golgi")

# GPI-anchored protein precursor: Human-GEM supplies it only through an extracellular exchange; an ER acceptor
# supply (as for the other pseudo-protein acceptors) lets the remodelling objective be evaluated in the defined medium
rxn("MCX_SRC_gpiprot", "=> MAM02001r", "", group="b", rule="acceptor_supply", confidence="A",
    evidence="acceptor supply for GPI-anchored-protein precursor in the ER (Human-GEM opens it only through MAR09204)",
    name="Supply of GPI-AP precursor protein in the ER")
