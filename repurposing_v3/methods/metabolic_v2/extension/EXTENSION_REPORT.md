# Human-GEM v2.1.1 cdgx extension (Stage 1)

Version 1.0, built on 19 Nov 2026.
The patch is `extension/patch.tsv` (one row per addition or correction, with evidence, confidence and the rule that made it).
`extension/apply_patch.py` applies it to the pinned Human-GEM v2.1.1 SBML and writes `build/Human-GEM_cdgx.xml` (primary) and `build/Human-GEM_cdgx_cofactor.xml` (cofactor-coupling switch on).
Hashes are in `extension/EXTENSION_FROZEN.json`.

## What the patch contains

| group | content | rows |
| --- | --- | --- |
| a | Mn2+ species (e, c, g, r), exchange, curated Mn import (SLC39A8, SLC39A14, SLC11A2), export (SLC30A10) and Golgi import (TMEM165, ATP2C1, ATP2C2) | 4 species, 1 exchange, 3 transports |
| a | rule A_TRANSPORT: UniProt Rhea transport annotations put GPRs on gene-free Human-GEM transports | 221 GPR rows |
| a | rule A_TRANSPORT: new plasma-membrane uniports where no route existed (GDP, GMP, GTP via SLC22A7; taurine-like species via SLC6A family; N-acetylglucosamine via UNC93A) | 5 |
| a | rule A_GAP: labelled gap-filled uptakes (route class `gapfilled_unknown`) for nutrient-like exchange species without any uptake route (for example N-acetylmannosamine, N-acetylgalactosamine, L-arabitol), plus the curated L-fucose route | 67 + 1 |
| b | absent pathways: CDP-ribitol (CRPPA) and the alpha-dystroglycan core M3 and matriglycan chain (POMT1/2, POMGNT2, B3GALNT2, POMK, FKTN, FKRP, RXYLT1, B4GAT1, LARGE1/2), core M1 (POMGNT1), O-fucose and Fringe (POFUT1, LFNG/MFNG/RFNG), TSR O-fucose (POFUT2, B3GLCT), EGF O-glucose (POGLUT1, GXYLT1/2, XXYLT1), EOGT, OGT and OGA, TMTC1-4 and TMEM260 O-mannosylation, dolichol via polyprenal and dolichal (DHRSX, SRD5A3, DHRSX), GPI-AP remodelling (MPPE1, PGAP3, PGAP2), UGGT1/2 | 42 species, 39 reactions, 6 transports, 1 bounds fix |
| c | curated GPR corrections (GPI-GlcNAc transferase subunits, DPM synthase, ALG3/9/12 steps, ALG10, OST subunits OSTC and MAGT1, NUS1, GNPTG, PRKCSH, RFT1, MPDU1, EDEM3) | 16 |
| c | rule C_RHEA: genes removed from plain-OR GPRs when UniProt assigns the reaction's Rhea id to other listed genes but not to them | 303 |
| d | 1,5-anhydroglucitol module (exchange, uptake, hexokinase and ADP-glucokinase phosphorylation, SLC37A4 ER import, G6PC3 dephosphorylation) | 5 species, 6 reactions |
| e | rule E_COFACTOR: tiny cofactor usage (1e-6 per unit flux) for reactions whose every catalytic alternative lists exactly one metal or one vitamin-derived cofactor in UniProt | 858 (857 applied, 1 dropped: Mn2+ cannot reach the ER) |

Confidence: A (Rhea plus reviewed UniProt) 637 rows, B 876 rows (mostly cofactor coupling), C 74 rows (gap-filled routes and unknown-gene steps).
Every truth-motivated item is listed in `extension/MOTIVATED_BY_TRUTH.csv`.
CDG genes that remain outside the model are in `extension/unmodelable_genes.csv` (37 genes: trafficking, protein targeting, V-ATPase assembly, unknown function, and CHST8 as a metabolic gene not added).

Note: after the 02:20 and 07:35 fixes (DEVIATIONS.md) rule A_TRANSPORT writes 173 merged GPR rows (no duplicate ids) and rule E_COFACTOR writes 734 couplings on irreversible reactions only (732 applied; 2 dropped as not deliverable); `patch.tsv` has 1,407 rows.

## Quality gates (results/stage1/)

- G1 mass and charge balance: 120 of 120 added reactions balanced; 7 boundary supplies or sinks exempt (`qc_g1_balance.csv`).
- G2 flux capability: 129 of 129 added reactions carry flux in an open medium (`qc_g2_flux_capability.csv`).
- G3 Human-GEM essential tasks: 57 of 57 pass in the original model, in the primary model and in the no-gap-fill variant.
  The cofactor-coupled variant passed 55 of 57 before the 07:35 rule change; its rerun on the corrected variant was still running at freeze time (not verified).
- G4 wild-type invariance: all 24 first-program objectives (23 precursors and biomass) keep their Human-GEM wild-type maxima in the primary model.
  With the first coupling rule only 31 of 88 objectives were invariant (cofactor creation through reversible reactions); this is why the rule was restricted; the corrected variant is not verified.
- Unit tests (`tests/test_extension.py`, 21 tests) pass: parsers and schema, MPI with mannose, PGM1 with galactose, GFUS with fucose only when gap-filled routes are on, PMM2 not rescued by mannose, every matriglycan-pathway gene blocks matriglycan, DHRSX, SRD5A3, NUS1 and DHDDS block dolichol, G6PC3 and SLC37A4 block 1,5-AG6P clearance, POFUT1, POGLUT1 and B3GLCT block their products, and with cofactor coupling SLC39A8 or TMEM165 loss blocks Mn-dependent matriglycan.

## Coverage (strict knockout, 88 general objectives, defined medium)

| gene set | modelled | with a lost objective |
| --- | --- | --- |
| CDG genes (198) | 162 (first program 134) | 96 (first program 52 with its 23 precursor objectives) |
| Stage 2 gene set (CDG or inherited-metabolic-disorder genes in the model) | 723 | 258 |

36 CDG genes remain outside the model (`unmodelable_genes.csv`); SLC35A3 entered through rule A_TRANSPORT.
The whole-model scan (2,977 genes) was stopped for load reasons (DEVIATIONS.md), so whole-model counts are not reported.
Objective `lipoamide[m]` is not producible in the defined medium and is dropped.
