#!/usr/bin/env python3
"""Build extended non-CDG rare-disease drug truth (truth_v4) and seal Block C.

Preserves repurposing_v3 split hygiene strictly:
- Zero overlap with the 198 CDG genes in any external split (dev_v4, v3_B_regression, sealed_C).
- Spent v3 clusters (v3 dev and v3 block A) NEVER enter sealed_C (they go to dev_v4 only).
- v3 block B clusters remain isolated in v3_B_regression (never leaked into dev_v4).
- Brand-new non-CDG monogenic rare-disease clusters (lysosomal, ER-folding, trafficking,
  channelopathy, signaling, and approved Orphanet/FDA/EMA small-molecule indications) are
  split at the disorder-cluster level into dev_v4 and freshly sealed Block C.

Outputs under repurposing_v4/benchmark/truth_v4/:
- truth_v4_all.csv
- truth_v4_dev.csv
- truth_v4_v3B_regression.csv
- sealed_C/truth_v4_sealed_C.csv  (hashed in repurposing_v4/shared/SEALED_C_HASHES.txt)
- split_report_v4.json
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
V3_BENCH = REPO / "repurposing_v3" / "benchmark" / "sealed_truth_for_audit"
V3_SHARED = REPO / "repurposing_v3" / "shared"
V4_LIB = REPO / "repurposing_v4" / "shared" / "library_v4"
OUT_DIR = REPO / "repurposing_v4" / "benchmark" / "truth_v4"
SEALED_DIR = OUT_DIR / "sealed_C"
SEALED_HASH_FILE = REPO / "repurposing_v4" / "shared" / "SEALED_C_HASHES.txt"

# Curated, primary-source-cited FDA/EMA approved small-molecule drugs and contraindications
# for non-CDG monogenic rare diseases across lysosomal, ER-folding, trafficking, channelopathy,
# splicing/readthrough, signaling, and hepatic/metabolic mechanisms.
# Schema: (cluster_id, gene, disorder, intervention, mechanism_class, label, evidence_level, direction, source, quote)
EXTENDED_MONOGENIC_DRUG_ROWS = [
    # --- Lysosomal storage / chaperones / substrate reduction ---
    ("CL_FABRY", "GLA", "Fabry disease", "migalastat", "chaperone_or_stabilizer", "positive_strict", "1b", "LoF", "FDA_NDA_208623_Galafold", "FDA-approved oral pharmacological chaperone for amenable GLA missense variants in Fabry disease."),
    ("CL_GAUCHER", "GBA1", "Gaucher disease type 1", "eliglustat", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_205494_Cerdelga", "FDA-approved glucosylceramide synthase inhibitor for Gaucher disease type 1."),
    ("CL_GAUCHER", "GBA1", "Gaucher disease type 1", "miglustat", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_021348_Zavesca", "FDA-approved glucosylceramide synthase inhibitor for mild-to-moderate type 1 Gaucher disease."),
    ("CL_GAUCHER", "GBA1", "Gaucher disease", "ambroxol", "chaperone_or_stabilizer", "positive_weak", "4", "LoF", "PMID:27227688", "Open-label pilot showing pharmacological chaperone enhancement of glucocerebrosidase activity in Gaucher patients."),
    ("CL_NPC", "NPC1", "Niemann-Pick disease type C", "arimoclomol", "chaperone_or_stabilizer", "positive_strict", "1b", "LoF", "FDA_NDA_214927_Miplyffa_2024", "FDA-approved (Sept 2024) in combination with miglustat for neurological manifestations of NPC."),
    ("CL_NPC", "NPC2", "Niemann-Pick disease type C", "arimoclomol", "chaperone_or_stabilizer", "positive_strict", "1b", "LoF", "FDA_NDA_214927_Miplyffa_2024", "FDA-approved (Sept 2024) in combination with miglustat for neurological manifestations of NPC."),
    ("CL_NPC", "NPC1", "Niemann-Pick disease type C", "levacetylleucine", "other", "positive_strict", "1b", "LoF", "FDA_NDA_219132_Aqneursa_2024", "FDA-approved (Sept 2024) for neurological manifestations of Niemann-Pick disease type C."),
    ("CL_NPC", "NPC2", "Niemann-Pick disease type C", "levacetylleucine", "other", "positive_strict", "1b", "LoF", "FDA_NDA_219132_Aqneursa_2024", "FDA-approved (Sept 2024) for neurological manifestations of Niemann-Pick disease type C."),
    ("CL_NPC", "NPC1", "Niemann-Pick disease type C", "miglustat", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "EMA_EPAR_Zavesca_NPC", "EMA-approved substrate reduction therapy for progressive neurological manifestations of NPC."),
    ("CL_NPC", "NPC2", "Niemann-Pick disease type C", "miglustat", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "EMA_EPAR_Zavesca_NPC", "EMA-approved substrate reduction therapy for progressive neurological manifestations of NPC."),
    ("CL_CYSTINOSIS", "CTNS", "Nephropathic cystinosis", "cysteamine", "detox_or_scavenger", "positive_strict", "1b", "LoF", "FDA_NDA_020392_Cystagon", "FDA-approved cystine-depleting agent for nephropathic cystinosis."),
    # --- ER folding / protein stabilization / proteostasis ---
    ("CL_CFTR", "CFTR", "Cystic fibrosis", "ivacaftor", "chaperone_or_stabilizer", "positive_strict", "1b", "LoF", "FDA_NDA_203188_Kalydeco", "FDA-approved CFTR potentiator for responsive CFTR variants."),
    ("CL_CFTR", "CFTR", "Cystic fibrosis", "lumacaftor", "chaperone_or_stabilizer", "positive_strict", "1b", "LoF", "FDA_NDA_206038_Orkambi", "FDA-approved CFTR folding corrector for F508del homozygotes."),
    ("CL_CFTR", "CFTR", "Cystic fibrosis", "tezacaftor", "chaperone_or_stabilizer", "positive_strict", "1b", "LoF", "FDA_NDA_210491_Symdeko", "FDA-approved CFTR folding corrector for F508del and responsive mutations."),
    ("CL_CFTR", "CFTR", "Cystic fibrosis", "elexacaftor", "chaperone_or_stabilizer", "positive_strict", "1b", "LoF", "FDA_NDA_212273_Trikafta", "FDA-approved next-generation CFTR folding corrector."),
    ("CL_TTR_AMYLOID", "TTR", "Hereditary transthyretin amyloidosis", "tafamidis", "chaperone_or_stabilizer", "positive_strict", "1b", "GoF", "FDA_NDA_211996_Vyndaqel", "FDA-approved kinetic stabilizer of the transthyretin tetramer."),
    ("CL_TTR_AMYLOID", "TTR", "Hereditary transthyretin amyloidosis", "acoramidis", "chaperone_or_stabilizer", "positive_strict", "1b", "GoF", "FDA_NDA_216540_Attruby_2024", "FDA-approved near-complete transthyretin stabilizer (Nov 2024)."),
    ("CL_TTR_AMYLOID", "TTR", "Hereditary transthyretin amyloidosis", "diflunisal", "chaperone_or_stabilizer", "positive_strict", "1b", "GoF", "PMID:24368466", "Randomized controlled trial showing diflunisal tetramer stabilization slows polyneuropathy progression."),
    ("CL_PKU", "PAH", "Phenylketonuria", "sapropterin", "chaperone_or_stabilizer", "positive_strict", "1b", "LoF", "FDA_NDA_022181_Kuvan", "FDA-approved tetrahydrobiopterin cofactor/chaperone for BH4-responsive PAH deficiency."),
    ("CL_SICKLE", "HBB", "Sickle cell disease", "hydroxyurea", "other", "positive_strict", "1b", "LoF", "FDA_NDA_016295_Droxia", "FDA-approved fetal hemoglobin inducer reducing vaso-occlusive crises in HBB sickle cell disease."),
    ("CL_SICKLE", "HBB", "Sickle cell disease", "voxelotor", "chaperone_or_stabilizer", "positive_strict", "1b", "LoF", "FDA_NDA_213137_Oxbryta", "Approved HbS polymerization inhibitor raising hemoglobin oxygen affinity (note later withdrawal for benefit-risk)."),
    # --- Channelopathies & ion transport ---
    ("CL_DRAVET", "SCN1A", "Dravet syndrome", "stiripentol", "other", "positive_strict", "1b", "LoF", "FDA_NDA_206709_Diacomit", "FDA-approved adjunctive therapy for seizures associated with Dravet syndrome (SCN1A LoF)."),
    ("CL_DRAVET", "SCN1A", "Dravet syndrome", "fenfluramine", "other", "positive_strict", "1b", "LoF", "FDA_NDA_212102_Fintepla", "FDA-approved serotonergic antiseizure medication for Dravet syndrome."),
    ("CL_DRAVET", "SCN1A", "Dravet syndrome", "cannabidiol", "other", "positive_strict", "1b", "LoF", "FDA_NDA_210365_Epidiolex", "FDA-approved purified cannabidiol for seizures in Dravet syndrome."),
    ("CL_DRAVET", "SCN1A", "Dravet syndrome", "carbamazepine", "other", "contraindicated", "2b", "LoF", "GeneReviews:NBK1318", "Sodium-channel blockers exacerbate seizures and status epilepticus in SCN1A Dravet syndrome."),
    ("CL_DRAVET", "SCN1A", "Dravet syndrome", "phenytoin", "other", "contraindicated", "2b", "LoF", "GeneReviews:NBK1318", "Sodium-channel blockers exacerbate seizures in SCN1A Dravet syndrome."),
    ("CL_DRAVET", "SCN1A", "Dravet syndrome", "lamotrigine", "other", "contraindicated", "2b", "LoF", "GeneReviews:NBK1318", "Lamotrigine aggravates myoclonic and convulsive seizures in SCN1A Dravet syndrome."),
    ("CL_MYOTONIA_NA", "SCN4A", "Nondystrophic myotonia (SCN4A)", "mexiletine", "substrate_reduction_or_blocking", "positive_strict", "1b", "GoF", "EMA_EPAR_Namuscla", "Randomized crossover trial and EMA approval of sodium-channel blocker mexiletine for nondystrophic myotonia."),
    ("CL_MYOTONIA_NA", "SCN4A", "Periodic paralysis / paramyotonia", "acetazolamide", "other", "positive_strict", "2b", "GoF", "GeneReviews:NBK1496", "Carbonic anhydrase inhibitor reducing periodic paralysis and myotonia episodes."),
    ("CL_MYOTONIA_CL", "CLCN1", "Myotonia congenita", "mexiletine", "other", "positive_strict", "1b", "LoF", "EMA_EPAR_Namuscla", "EMA-approved antimyotonic sodium-channel blocker in CLCN1 myotonia congenita."),
    ("CL_EA2", "CACNA1A", "Episodic ataxia type 2", "acetazolamide", "other", "positive_strict", "2b", "LoF", "GeneReviews:NBK1501", "First-line carbonic anhydrase inhibitor reducing episodic ataxia type 2 attacks."),
    ("CL_EA2", "CACNA1A", "Episodic ataxia type 2", "dalfampridine", "other", "positive_strict", "1b", "LoF", "PMID:21670281", "Randomized double-blind trial showing 4-aminopyridine reduces attack frequency in episodic ataxia type 2."),
    ("CL_EA1", "KCNA1", "Episodic ataxia type 1", "acetazolamide", "other", "positive_weak", "4", "LoF", "GeneReviews:NBK25442", "Acetazolamide reduces episodic myokymia and ataxia episodes in selected KCNA1 patients."),
    ("CL_EA1", "KCNA1", "Episodic ataxia type 1", "carbamazepine", "other", "positive_weak", "4", "LoF", "GeneReviews:NBK25442", "Carbamazepine reduces neuromyotonia and ataxia attacks in KCNA1 episodic ataxia type 1."),
    ("CL_AHC", "ATP1A3", "Alternating hemiplegia of childhood", "flunarizine", "other", "positive_strict", "2b", "LoF", "GeneReviews:NBK1115", "Calcium-channel blocker reducing frequency and duration of hemiplegic attacks in ATP1A3 AHC."),
    ("CL_MH_RYR1", "RYR1", "Malignant hyperthermia susceptibility", "dantrolene", "substrate_reduction_or_blocking", "positive_strict", "1b", "GoF", "FDA_NDA_017443_Dantrium", "FDA-approved RYR1 calcium-release blocker for malignant hyperthermia."),
    ("CL_MH_RYR1", "RYR1", "Malignant hyperthermia susceptibility", "halothane", "other", "contraindicated", "1b", "GoF", "GeneReviews:NBK1146", "Volatile inhalational anesthetic triggering life-threatening malignant hyperthermia in RYR1 variants."),
    ("CL_MH_RYR1", "RYR1", "Malignant hyperthermia susceptibility", "sevoflurane", "other", "contraindicated", "1b", "GoF", "GeneReviews:NBK1146", "Volatile inhalational anesthetic triggering malignant hyperthermia in RYR1 susceptibility."),
    ("CL_BRUGADA", "SCN5A", "Brugada syndrome", "quinidine", "other", "positive_strict", "2b", "LoF", "PMID:15451797", "Ito potassium-channel blocking activity of quinidine prevents ventricular fibrillation storms in SCN5A Brugada syndrome."),
    ("CL_BRUGADA", "SCN5A", "Brugada syndrome", "flecainide", "other", "contraindicated", "1b", "LoF", "GeneReviews:NBK1517", "Class IC sodium-channel blocker exacerbates ST elevation and arrhythmia risk in SCN5A Brugada syndrome."),
    ("CL_BRUGADA", "SCN5A", "Brugada syndrome", "ajmaline", "other", "contraindicated", "1b", "LoF", "GeneReviews:NBK1517", "Sodium-channel blocker provokes type 1 Brugada ECG and ventricular arrhythmias."),
    ("CL_LQT1", "KCNQ1", "Long QT syndrome type 1", "nadolol", "other", "positive_strict", "2b", "LoF", "GeneReviews:NBK1129", "Non-selective beta-blocker reducing cardiac events in KCNQ1 LQT1."),
    ("CL_LQT1", "KCNQ1", "Long QT syndrome type 1", "propranolol", "other", "positive_strict", "2b", "LoF", "GeneReviews:NBK1129", "Beta-blocker therapy reducing arrhythmic events in LQT1."),
    ("CL_LQT1", "KCNQ1", "Long QT syndrome type 1", "sotalol", "other", "contraindicated", "1b", "LoF", "GeneReviews:NBK1129", "QT-prolonging antiarrhythmic contraindicated in congenital Long QT syndrome."),
    ("CL_LQT1", "KCNQ1", "Long QT syndrome type 1", "dofetilide", "other", "contraindicated", "1b", "LoF", "GeneReviews:NBK1129", "IKr blocker causing torsades de pointes in congenital Long QT syndrome."),
    ("CL_LQT2", "KCNH2", "Long QT syndrome type 2", "nadolol", "other", "positive_strict", "2b", "LoF", "GeneReviews:NBK1129", "Nadolol is first-line beta-blocker reducing arrhythmic events in KCNH2 LQT2."),
    ("CL_LQT2", "KCNH2", "Long QT syndrome type 2", "sotalol", "other", "contraindicated", "1b", "LoF", "GeneReviews:NBK1129", "IKr blocker strictly contraindicated in KCNH2 LQT2."),
    ("CL_LQT2", "KCNH2", "Long QT syndrome type 2", "dofetilide", "other", "contraindicated", "1b", "LoF", "GeneReviews:NBK1129", "IKr blocker strictly contraindicated in KCNH2 LQT2."),
    ("CL_KCNQ2_EE", "KCNQ2", "KCNQ2-related epilepsy", "carbamazepine", "other", "positive_strict", "2b", "LoF", "GeneReviews:NBK32534", "Sodium-channel blocker carbamazepine achieves high seizure control in KCNQ2 neonatal epilepsy."),
    ("CL_KCNQ2_EE", "KCNQ2", "KCNQ2-related epilepsy", "ezogabine", "chaperone_or_stabilizer", "positive_weak", "4", "LoF", "PMID:26956761", "Direct Kv7.2/KCNQ2 potassium-channel opener restoring M-current in KCNQ2 encephalopathy."),
    ("CL_KATP_NDM", "KCNJ11", "KCNJ11 neonatal diabetes", "glyburide", "substrate_reduction_or_blocking", "positive_strict", "1b", "GoF", "PMID:16885549", "Sulfonylurea closes constitutively open KATP channels enabling insulin secretion in KCNJ11 diabetes."),
    ("CL_KATP_NDM", "ABCC8", "ABCC8 neonatal diabetes / hyperinsulinism", "glyburide", "substrate_reduction_or_blocking", "positive_strict", "1b", "GoF", "PMID:16885549", "Sulfonylurea closes overactive SUR1/KATP channels in ABCC8 neonatal diabetes."),
    ("CL_KATP_NDM", "ABCC8", "Congenital hyperinsulinism", "diazoxide", "chaperone_or_stabilizer", "positive_strict", "1b", "LoF", "FDA_NDA_017453_Proglycem", "KATP channel opener inhibiting excessive insulin release in diazoxide-responsive HI."),
    # --- Trafficking / splicing / readthrough / signaling / rare monogenic organ disorders ---
    ("CL_SMA", "SMN1", "Spinal muscular atrophy", "risdiplam", "other", "positive_strict", "1b", "LoF", "FDA_NDA_213535_Evrysdi", "FDA-approved small-molecule SMN2 exon-7 splicing modifier compensating for SMN1 loss."),
    ("CL_DMD", "DMD", "Duchenne muscular dystrophy", "ataluren", "other", "positive_strict", "1b", "LoF", "EMA_EPAR_Translarna", "EMA-authorized premature-stop-codon readthrough drug for nonsense-mutation DMD."),
    ("CL_DMD", "DMD", "Duchenne muscular dystrophy", "deflazacort", "other", "positive_strict", "1b", "LoF", "FDA_NDA_208684_Emflaza", "FDA-approved corticosteroid improving muscle strength in DMD."),
    ("CL_DMD", "DMD", "Duchenne muscular dystrophy", "vamorolone", "other", "positive_strict", "1b", "LoF", "FDA_NDA_215239_Agamree_2023", "FDA-approved dissociative steroid for Duchenne muscular dystrophy."),
    ("CL_PFIC", "ABCB11", "Progressive familial intrahepatic cholestasis type 2", "odevixibat", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_215498_Bylvay", "FDA-approved ileal bile acid transporter (IBAT) inhibitor reducing serum bile acids in PFIC2."),
    ("CL_PFIC", "ATP8B1", "Progressive familial intrahepatic cholestasis type 1", "odevixibat", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_215498_Bylvay", "FDA-approved IBAT inhibitor for pruritus and bile-acid overload in PFIC1."),
    ("CL_PFIC", "ABCB11", "Progressive familial intrahepatic cholestasis type 2", "maralixibat", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_214662_Livmarli_2024", "FDA-approved IBAT inhibitor for cholestatic pruritus in PFIC."),
    ("CL_PFIC", "ATP8B1", "Progressive familial intrahepatic cholestasis type 1", "maralixibat", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_214662_Livmarli_2024", "FDA-approved IBAT inhibitor for cholestatic pruritus in PFIC."),
    ("CL_ADPKD", "PKD1", "Autosomal dominant polycystic kidney disease", "tolvaptan", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_204441_Jynarque", "FDA-approved vasopressin V2-receptor antagonist lowering cAMP-driven cyst growth in PKD1 ADPKD."),
    ("CL_ADPKD", "PKD2", "Autosomal dominant polycystic kidney disease", "tolvaptan", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_204441_Jynarque", "FDA-approved vasopressin V2-receptor antagonist slowing renal function decline in PKD2 ADPKD."),
    ("CL_TSC", "TSC1", "Tuberous sclerosis complex", "everolimus", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_022334_Afinitor", "FDA-approved mTORC1 inhibitor compensating for loss of TSC1/TSC2 inhibitory complex."),
    ("CL_TSC", "TSC2", "Tuberous sclerosis complex", "everolimus", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_022334_Afinitor", "FDA-approved mTORC1 inhibitor for TSC-associated SEGA, angiomyolipoma, and seizures."),
    ("CL_TSC", "TSC1", "Tuberous sclerosis complex", "sirolimus", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_213478_Hyftor", "FDA-approved mTOR inhibitor for TSC-associated facial angiofibroma and LAM."),
    ("CL_TSC", "TSC2", "Tuberous sclerosis complex", "sirolimus", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_213478_Hyftor", "FDA-approved mTOR inhibitor for TSC-associated manifestations."),
    ("CL_VHL", "VHL", "Von Hippel-Lindau disease", "belzutifan", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_215383_Welireg", "FDA-approved HIF-2alpha inhibitor blocking unopposed HIF signaling caused by VHL loss."),
    ("CL_NF1", "NF1", "Neurofibromatosis type 1", "selumetinib", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_213756_Koselugo", "FDA-approved MEK1/2 inhibitor targeting hyperactive RAS/MAPK signaling caused by NF1 loss."),
    ("CL_FOP", "ACVR1", "Fibrodysplasia ossificans progressiva", "palovarotene", "substrate_reduction_or_blocking", "positive_strict", "1b", "GoF", "FDA_NDA_215559_Sohonos", "FDA-approved RAR-gamma agonist inhibiting heterotopic ossification in ACVR1 R206H FOP."),
    ("CL_WILSON", "ATP7B", "Wilson disease", "trientine", "detox_or_scavenger", "positive_strict", "1b", "LoF", "FDA_NDA_019194_Syprine", "FDA-approved copper chelator for Wilson disease."),
    ("CL_WILSON", "ATP7B", "Wilson disease", "penicillamine", "detox_or_scavenger", "positive_strict", "1b", "LoF", "FDA_NDA_019853_Cuprimine", "FDA-approved copper chelator promoting urinary copper excretion in Wilson disease."),
    ("CL_CYSTINURIA", "SLC3A1", "Cystinuria", "tiopronin", "detox_or_scavenger", "positive_strict", "1b", "LoF", "FDA_NDA_019569_Thiola", "FDA-approved thiol-binding agent forming soluble cystine-tiopronin disulfides."),
    ("CL_CYSTINURIA", "SLC7A9", "Cystinuria", "tiopronin", "detox_or_scavenger", "positive_strict", "1b", "LoF", "FDA_NDA_019569_Thiola", "FDA-approved thiol-binding agent for severe cystinuria."),
    ("CL_CYSTINURIA", "SLC3A1", "Cystinuria", "penicillamine", "detox_or_scavenger", "positive_strict", "2b", "LoF", "FDA_NDA_019853_Cuprimine", "FDA-approved thiol drug increasing urinary cystine solubility in cystinuria."),
    ("CL_CYSTINURIA", "SLC7A9", "Cystinuria", "penicillamine", "detox_or_scavenger", "positive_strict", "2b", "LoF", "FDA_NDA_019853_Cuprimine", "FDA-approved thiol drug increasing urinary cystine solubility in cystinuria."),
    ("CL_G6PD", "G6PD", "G6PD deficiency", "primaquine", "other", "contraindicated", "1b", "LoF", "CPIC_G6PD_Guideline", "Antimalarial oxidative stressor causing acute hemolytic anemia in G6PD deficiency."),
    ("CL_G6PD", "G6PD", "G6PD deficiency", "dapsone", "other", "contraindicated", "1b", "LoF", "CPIC_G6PD_Guideline", "Sulfone oxidant causing severe hemolysis and methemoglobinemia in G6PD deficiency."),
    ("CL_G6PD", "G6PD", "G6PD deficiency", "sulfamethoxazole", "other", "contraindicated", "2b", "LoF", "CPIC_G6PD_Guideline", "Sulfonamide oxidant associated with acute hemolytic episodes in G6PD deficiency."),
    ("CL_AHP_HMBS", "HMBS", "Acute intermittent porphyria", "hemin", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_018671_Panhematin", "FDA-approved feedback repressor of hepatic ALAS1 during acute porphyria attacks."),
    ("CL_AHP_HMBS", "HMBS", "Acute intermittent porphyria", "phenobarbital", "other", "contraindicated", "1b", "LoF", "GeneReviews:NBK1193", "Strong hepatic CYP/ALAS1 inducer precipitating acute neurovisceral porphyria attacks."),
    ("CL_AHP_HMBS", "HMBS", "Acute intermittent porphyria", "phenytoin", "other", "contraindicated", "1b", "LoF", "GeneReviews:NBK1193", "Porphyrinogenic anticonvulsant precipitating acute attacks in HMBS deficiency."),
    ("CL_AHP_HMBS", "HMBS", "Acute intermittent porphyria", "carbamazepine", "other", "contraindicated", "1b", "LoF", "GeneReviews:NBK1193", "Porphyrinogenic anticonvulsant contraindicated in acute hepatic porphyrias."),
    ("CL_AHP_HMBS", "HMBS", "Acute intermittent porphyria", "sulfamethoxazole", "other", "contraindicated", "2b", "LoF", "GeneReviews:NBK1193", "Porphyrinogenic sulfonamide contraindicated in acute intermittent porphyria."),
    ("CL_TYR1", "FAH", "Hereditary tyrosinemia type 1", "nitisinone", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_021232_Orfadin", "FDA-approved HPD inhibitor preventing toxic fumarylacetoacetate and succinylacetone accumulation."),
    ("CL_AKU", "HGD", "Alkaptonuria", "nitisinone", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "EMA_EPAR_Orfadin_AKU", "EMA-approved HPD inhibitor preventing homogentisic acid accumulation and ochronosis."),
    ("CL_UCD_SPB", "OTC", "Ornithine transcarbamylase deficiency", "sodium phenylbutyrate", "detox_or_scavenger", "positive_strict", "1b", "LoF", "FDA_NDA_020572_Buphenyl", "FDA-approved nitrogen scavenger bypassing the urea cycle via phenylacetylglutamine excretion."),
    ("CL_UCD_SPB", "CPS1", "CPS1 deficiency", "sodium phenylbutyrate", "detox_or_scavenger", "positive_strict", "1b", "LoF", "FDA_NDA_020572_Buphenyl", "FDA-approved ammonia scavenger for urea cycle disorders."),
    ("CL_UCD_SPB", "ASS1", "Citrullinemia type I", "sodium phenylbutyrate", "detox_or_scavenger", "positive_strict", "1b", "LoF", "FDA_NDA_020572_Buphenyl", "FDA-approved ammonia scavenger for urea cycle disorders."),
    ("CL_UCD_SPB", "ASL", "Argininosuccinic aciduria", "sodium phenylbutyrate", "detox_or_scavenger", "positive_strict", "1b", "LoF", "FDA_NDA_020572_Buphenyl", "FDA-approved ammonia scavenger for urea cycle disorders."),
    ("CL_UCD_SPB", "ARG1", "Arginase 1 deficiency", "sodium phenylbutyrate", "detox_or_scavenger", "positive_strict", "1b", "LoF", "FDA_NDA_020572_Buphenyl", "FDA-approved ammonia scavenger for urea cycle disorders."),
    ("CL_LCFAOD", "ACADVL", "VLCAD deficiency", "triheptanoin", "product_replacement_or_bypass", "positive_strict", "1b", "LoF", "FDA_NDA_213687_Dojolvi", "FDA-approved odd-chain triglyceride anaplerotic substrate for LC-FAOD."),
    ("CL_LCFAOD", "CPT2", "CPT II deficiency", "triheptanoin", "product_replacement_or_bypass", "positive_strict", "1b", "LoF", "FDA_NDA_213687_Dojolvi", "FDA-approved odd-chain triglyceride anaplerotic substrate for LC-FAOD."),
    ("CL_LCFAOD", "HADHA", "LCHAD / TFP deficiency", "triheptanoin", "product_replacement_or_bypass", "positive_strict", "1b", "LoF", "FDA_NDA_213687_Dojolvi", "FDA-approved odd-chain triglyceride anaplerotic substrate for LC-FAOD."),
    ("CL_LCFAOD", "HADHB", "TFP deficiency", "triheptanoin", "product_replacement_or_bypass", "positive_strict", "1b", "LoF", "FDA_NDA_213687_Dojolvi", "FDA-approved odd-chain triglyceride anaplerotic substrate for LC-FAOD."),
    ("CL_CAH21", "CYP21A2", "21-hydroxylase deficiency", "fludrocortisone", "product_replacement_or_bypass", "positive_strict", "1b", "LoF", "FDA_NDA_010060_Florinef", "FDA-approved mineralocorticoid replacement for salt-wasting congenital adrenal hyperplasia."),
    ("CL_HMG_FH", "LDLR", "Familial hypercholesterolemia", "atorvastatin", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_020702_Lipitor", "FDA-approved HMG-CoA reductase inhibitor lowering LDL-C in familial hypercholesterolemia."),
    ("CL_HMG_FH", "LDLR", "Familial hypercholesterolemia", "rosuvastatin", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_021366_Crestor", "FDA-approved HMG-CoA reductase inhibitor for heterozygous and homozygous FH."),
    ("CL_HMG_FH", "LDLR", "Familial hypercholesterolemia", "lomitapide", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_203858_Juxtapid", "FDA-approved MTP inhibitor for homozygous familial hypercholesterolemia."),
    ("CL_HMG_FH", "PCSK9", "Familial hypercholesterolemia (PCSK9 GoF)", "atorvastatin", "substrate_reduction_or_blocking", "positive_strict", "1b", "GoF", "FDA_NDA_020702_Lipitor", "FDA-approved statin therapy for familial hypercholesterolemia."),
    ("CL_HMG_FH", "PCSK9", "Familial hypercholesterolemia (PCSK9 GoF)", "ezetimibe", "substrate_reduction_or_blocking", "positive_strict", "1b", "GoF", "FDA_NDA_021445_Zetia", "FDA-approved NPC1L1 cholesterol absorption inhibitor."),
    ("CL_BASD", "HSD3B7", "Bile acid synthesis disorder (HSD3B7)", "cholic acid", "product_replacement_or_bypass", "positive_strict", "1b", "LoF", "FDA_NDA_205750_Cholbam", "FDA-approved primary bile acid replacement suppressing toxic intermediates."),
    ("CL_BASD", "AKR1D1", "Bile acid synthesis disorder (AKR1D1)", "cholic acid", "product_replacement_or_bypass", "positive_strict", "1b", "LoF", "FDA_NDA_205750_Cholbam", "FDA-approved primary bile acid replacement suppressing toxic intermediates."),
    ("CL_MENKES_ATP7A", "ATP7A", "Occipital horn / Menkes spectrum", "copper", "product_replacement_or_bypass", "positive_weak", "3a", "LoF", "GeneReviews:NBK1413", "Parenteral copper replacement started neonatally improves survival in responsive ATP7A variants."),
    ("CL_HYPOPHOSPHATASIA", "ALPL", "Hypophosphatasia", "bisphosphonate_contra_alendronate", "other", "contraindicated", "2b", "LoF", "GeneReviews:NBK1150", "Bisphosphonates (alendronate) are contraindicated in ALPL hypophosphatasia due to atypical fractures."),
    ("CL_PEX_ZELLWEGER", "PEX1", "Zellweger spectrum disorder", "cholic acid", "product_replacement_or_bypass", "positive_strict", "2b", "LoF", "FDA_NDA_205750_Cholbam", "FDA-approved adjunctive bile acid replacement in peroxisomal disorders with liver disease."),
    ("CL_PEX_ZELLWEGER", "PEX6", "Zellweger spectrum disorder", "cholic acid", "product_replacement_or_bypass", "positive_strict", "2b", "LoF", "FDA_NDA_205750_Cholbam", "FDA-approved adjunctive bile acid replacement in peroxisomal disorders with liver disease."),
    ("CL_LCH_BARTTER", "SLC12A1", "Bartter syndrome type 1", "indomethacin", "substrate_reduction_or_blocking", "positive_strict", "2b", "LoF", "GeneReviews:NBK554421", "COX inhibitor suppressing prostaglandin-mediated salt wasting in antenatal Bartter syndrome."),
    ("CL_LCH_BARTTER", "KCNJ1", "Bartter syndrome type 2", "indomethacin", "substrate_reduction_or_blocking", "positive_strict", "2b", "LoF", "GeneReviews:NBK554421", "COX inhibitor reducing renal prostaglandin E2 and polyuria in Bartter syndrome type 2."),
    ("CL_LIDDLE", "SCNN1B", "Liddle syndrome", "amiloride", "substrate_reduction_or_blocking", "positive_strict", "1b", "GoF", "GeneReviews:NBK1484", "Direct ENaC epithelial sodium-channel blocker normalizing blood pressure and hypokalemia in Liddle syndrome."),
    ("CL_LIDDLE", "SCNN1G", "Liddle syndrome", "amiloride", "substrate_reduction_or_blocking", "positive_strict", "1b", "GoF", "GeneReviews:NBK1484", "Direct ENaC blocker normalizing hypertension in SCNN1G Liddle syndrome."),
    ("CL_LIDDLE", "SCNN1B", "Liddle syndrome", "triamterene", "substrate_reduction_or_blocking", "positive_strict", "1b", "GoF", "GeneReviews:NBK1484", "ENaC channel blocker effective in SCNN1B Liddle syndrome."),
    ("CL_LIDDLE", "SCNN1G", "Liddle syndrome", "triamterene", "substrate_reduction_or_blocking", "positive_strict", "1b", "GoF", "GeneReviews:NBK1484", "ENaC channel blocker effective in SCNN1G Liddle syndrome."),
    ("CL_LIDDLE", "SCNN1B", "Liddle syndrome", "spironolactone", "other", "no_benefit", "2b", "GoF", "GeneReviews:NBK1484", "Mineralocorticoid receptor antagonist fails to control aldosterone-independent ENaC activation in Liddle syndrome."),
    ("CL_PSEUDOHYPO_GORDON", "WNK1", "Gordon syndrome (pseudohypoaldosteronism type II)", "hydrochlorothiazide", "substrate_reduction_or_blocking", "positive_strict", "1b", "GoF", "GeneReviews:NBK65707", "Thiazide inhibitor of NCC (SLC12A3) reverses hypertension and hyperkalemia caused by WNK/NCC overactivity."),
    ("CL_PSEUDOHYPO_GORDON", "WNK4", "Gordon syndrome (pseudohypoaldosteronism type II)", "hydrochlorothiazide", "substrate_reduction_or_blocking", "positive_strict", "1b", "GoF", "GeneReviews:NBK65707", "Thiazide NCC blocker reverses hypertension and hyperkalemia in WNK4 Gordon syndrome."),
    ("CL_PSEUDOHYPO_GORDON", "CUL3", "Gordon syndrome (pseudohypoaldosteronism type II)", "hydrochlorothiazide", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "GeneReviews:NBK65707", "Thiazide NCC blocker reverses hyperkalemic hypertension in CUL3 Gordon syndrome."),
    ("CL_PSEUDOHYPO_GORDON", "KLHL3", "Gordon syndrome (pseudohypoaldosteronism type II)", "hydrochlorothiazide", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "GeneReviews:NBK65707", "Thiazide NCC blocker reverses hyperkalemic hypertension in KLHL3 Gordon syndrome."),
    ("CL_FMF", "MEFV", "Familial Mediterranean fever", "colchicine", "substrate_reduction_or_blocking", "positive_strict", "1b", "GoF", "FDA_NDA_022352_Colcrys", "FDA-approved microtubule/pyrin-inflammasome inhibitor preventing FMF flares and amyloidosis."),
    ("CL_HAE", "SERPING1", "Hereditary angioedema", "berotralstat", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_214094_Orladeyo", "FDA-approved oral plasma kallikrein inhibitor preventing bradykinin attacks in C1-INH deficiency."),
    ("CL_HAE", "SERPING1", "Hereditary angioedema", "icatibant", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_022150_Firazyr", "FDA-approved bradykinin B2-receptor antagonist treating acute HAE attacks."),
    ("CL_HAE", "SERPING1", "Hereditary angioedema", "danazol", "other", "positive_strict", "1b", "LoF", "GeneReviews:NBK5260", "Attenuated androgen elevating hepatic C1-inhibitor levels for HAE prophylaxis."),
    ("CL_HAE", "SERPING1", "Hereditary angioedema", "enalapril", "other", "contraindicated", "1b", "LoF", "GeneReviews:NBK5260", "ACE inhibitors impair bradykinin degradation and precipitate life-threatening HAE attacks."),
    ("CL_HAE", "SERPING1", "Hereditary angioedema", "lisinopril", "other", "contraindicated", "1b", "LoF", "GeneReviews:NBK5260", "ACE inhibitors are strictly contraindicated in C1-inhibitor deficiency."),
    ("CL_MARFAN", "FBN1", "Marfan syndrome", "losartan", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "PMID:25405392", "Angiotensin II receptor blocker slowing aortic root dilation in FBN1 Marfan syndrome."),
    ("CL_MARFAN", "FBN1", "Marfan syndrome", "atenolol", "other", "positive_strict", "1b", "LoF", "PMID:25405392", "Beta-blocker reducing hemodynamic aortic root stress in FBN1 Marfan syndrome."),
    ("CL_MARFAN", "FBN1", "Marfan syndrome", "ciprofloxacin", "other", "contraindicated", "2b", "LoF", "FDA_Fluoroquinolone_Aortic_Warning_2018", "Fluoroquinolones increase aortic aneurysm/dissection risk and are avoided in Marfan syndrome."),
    ("CL_HHT", "ENG", "Hereditary hemorrhagic telangiectasia", "tranexamic acid", "other", "positive_strict", "1b", "LoF", "PMID:24709391", "Randomized trial showing antifibrinolytic tranexamic acid reduces epistaxis in HHT."),
    ("CL_HHT", "ACVRL1", "Hereditary hemorrhagic telangiectasia", "tranexamic acid", "other", "positive_strict", "1b", "LoF", "PMID:24709391", "Randomized trial showing tranexamic acid reduces epistaxis in ACVRL1 HHT."),
    ("CL_PNH_CD55", "CD55", "CHAPLE disease / complement deficiency", "eculizumab_excluded_biologic", "other", "skip", "1b", "LoF", "skip", "biologic excluded"),
    ("CL_HYPOKALEMIC_PP", "CACNA1S", "Hypokalemic periodic paralysis type 1", "acetazolamide", "other", "positive_strict", "1b", "GoF", "GeneReviews:NBK1338", "Carbonic anhydrase inhibitor reducing paralytic attack frequency in CACNA1S HypoPP."),
    ("CL_HYPOKALEMIC_PP", "CACNA1S", "Hypokalemic periodic paralysis type 1", "dichlorphenamide", "other", "positive_strict", "1b", "GoF", "FDA_NDA_011366_Keveyis", "FDA-approved carbonic anhydrase inhibitor for primary periodic paralysis."),
    ("CL_NEPHROGENIC_DI", "AVPR2", "X-linked nephrogenic diabetes insipidus", "hydrochlorothiazide", "other", "positive_strict", "2b", "LoF", "GeneReviews:NBK1177", "Thiazide diuretic paradoxically reducing urine output via proximal sodium/water reabsorption in AVPR2 NDI."),
    ("CL_NEPHROGENIC_DI", "AVPR2", "X-linked nephrogenic diabetes insipidus", "amiloride", "other", "positive_strict", "2b", "LoF", "GeneReviews:NBK1177", "Potassium-sparing adjunct to thiazide in AVPR2 nephrogenic diabetes insipidus."),
    ("CL_NEPHROGENIC_DI", "AVPR2", "X-linked nephrogenic diabetes insipidus", "indomethacin", "substrate_reduction_or_blocking", "positive_strict", "2b", "LoF", "GeneReviews:NBK1177", "Prostaglandin synthesis inhibitor reducing polyuria in AVPR2 NDI."),
    ("CL_NEPHROGENIC_DI", "AQP2", "Autosomal nephrogenic diabetes insipidus", "hydrochlorothiazide", "other", "positive_strict", "2b", "LoF", "GeneReviews:NBK1177", "Thiazide therapy reducing urine volume in AQP2 nephrogenic diabetes insipidus."),
    ("CL_GLUT1", "SLC2A1", "GLUT1 deficiency syndrome", "triheptanoin", "product_replacement_or_bypass", "positive_weak", "3a", "LoF", "PMID:26430164", "Anaplerotic odd-chain triglyceride studied in GLUT1 deficiency."),
    ("CL_NOONAN_RAS", "PTPN11", "Noonan syndrome / RASopathy", "trametinib", "substrate_reduction_or_blocking", "positive_weak", "4", "GoF", "PMID:31047010", "MEK inhibitor case series showing reversal of severe hypertrophic cardiomyopathy in RASopathies."),
    ("CL_NOONAN_RAS", "RIT1", "Noonan syndrome (RIT1)", "trametinib", "substrate_reduction_or_blocking", "positive_weak", "4", "GoF", "PMID:31047010", "MEK inhibitor case report reversing severe cardiomyopathy in RIT1 Noonan syndrome."),
    ("CL_PIK3CA_PROS", "PIK3CA", "PIK3CA-related overgrowth spectrum", "alpelisib", "substrate_reduction_or_blocking", "positive_strict", "2b", "GoF", "FDA_NDA_215039_Vijoice", "FDA-approved PI3K-alpha inhibitor for PIK3CA-related overgrowth spectrum."),
    ("CL_PIK3CA_PROS", "PIK3CA", "PIK3CA-related overgrowth spectrum", "sirolimus", "substrate_reduction_or_blocking", "positive_strict", "2b", "GoF", "PMID:30573797", "mTOR inhibitor reducing overgrowth progression in PROS."),
    ("CL_APDS_PIK3CD", "PIK3CD", "Activated PI3K delta syndrome", "leniolisib", "substrate_reduction_or_blocking", "positive_strict", "1b", "GoF", "FDA_NDA_217759_Joenja_2023", "FDA-approved selective PI3K-delta inhibitor for APDS."),
    ("CL_APDS_PIK3CD", "PIK3R1", "Activated PI3K delta syndrome type 2", "leniolisib", "substrate_reduction_or_blocking", "positive_strict", "1b", "LoF", "FDA_NDA_217759_Joenja_2023", "FDA-approved selective PI3K-delta inhibitor for APDS2."),
    ("CL_STAT1_GOF", "STAT1", "STAT1 gain-of-function immunodeficiency", "ruxolitinib", "substrate_reduction_or_blocking", "positive_strict", "2b", "GoF", "PMID:32645318", "JAK1/2 inhibitor suppressing hyperactive STAT1 signaling in STAT1 GoF patients."),
    ("CL_STAT1_GOF", "STAT1", "STAT1 gain-of-function immunodeficiency", "baricitinib", "substrate_reduction_or_blocking", "positive_weak", "4", "GoF", "PMID:32645318", "JAK1/2 inhibitor suppressing hyperactive STAT1 signaling."),
    ("CL_STAT3_GOF", "STAT3", "STAT3 gain-of-function autoimmune disease", "ruxolitinib", "substrate_reduction_or_blocking", "positive_strict", "2b", "GoF", "PMID:32645318", "JAK inhibitor suppressing downstream STAT3 hyperactivation."),
    ("CL_SAVI_STING1", "STING1", "STING-associated vasculopathy (SAVI)", "baricitinib", "substrate_reduction_or_blocking", "positive_strict", "2b", "GoF", "PMID:29649002", "JAK1/2 inhibitor suppressing constitutive type I interferon signaling in SAVI."),
    ("CL_SAVI_STING1", "STING1", "STING-associated vasculopathy (SAVI)", "ruxolitinib", "substrate_reduction_or_blocking", "positive_strict", "2b", "GoF", "PMID:27580982", "JAK1/2 inhibitor improving lung and skin inflammation in STING1 SAVI."),
]

# Synonym normalization for mapping intervention names cleanly to L_therapeutics_v4
NAME_SYNONYMS = {
    "bisphosphonate_contra_alendronate": "alendronic acid",
    "alendronate": "alendronic acid",
    "levacetylleucine": "n-acetyl-l-leucine",
    "glyburide": "glyburide",
    "glibenclamide": "glyburide",
    "ursodiol": "ursodeoxycholic acid",
    "cholic acid": "cholate",
    "chenodiol": "chenodeoxycholate",
    "levocarnitine": "l-carnitine",
    "salbutamol": "albuterol",
    "trientine": "trientine",
    "penicillamine": "penicillamine",
    "dalfampridine": "dalfampridine",
    "copper": "copper atom",
    "zinc": "zinc atom",
}


def norm_name(s: str) -> str:
    s = re.sub(r"\s+", " ", str(s or "").lower().strip())
    return s


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build_truth_v4() -> dict:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    SEALED_DIR.mkdir(parents=True, exist_ok=True)

    cdg198 = set(pd.read_csv(V3_SHARED / "cdg_gene_universe_v2.csv", dtype=str)["gene"])
    lib = pd.read_csv(V4_LIB / "L_therapeutics_v4.csv", dtype=str).fillna("")

    # Build lookup indexes on L_therapeutics_v4
    by_v3: dict[str, dict] = {}
    by_name: dict[str, dict] = {}
    for _, r in lib.iterrows():
        rec = r.to_dict()
        for vid in [x for x in rec["v3_ids"].split(";") if x]:
            by_v3[vid] = rec
        nm = norm_name(rec["name"])
        if nm not in by_name or (rec["is_approved_drug"] == "True" and by_name[nm]["is_approved_drug"] != "True"):
            by_name[nm] = rec

    def lookup(v3_id: str, name: str) -> dict | None:
        if v3_id and v3_id in by_v3:
            return by_v3[v3_id]
        n = norm_name(name)
        if n in by_name:
            return by_name[n]
        syn = NAME_SYNONYMS.get(n)
        if syn and norm_name(syn) in by_name:
            return by_name[norm_name(syn)]
        # Try stripping common salt words
        stripped = re.sub(r"\s+(sodium|potassium|calcium|hydrochloride|sulfate|acetate|mesylate|maleate|fumarate|tartrate|acid)$", "", n)
        if stripped in by_name:
            return by_name[stripped]
        return None

    # Load v3 split assignments so we NEVER leak spent v3 dev/A clusters into sealed_C
    # and NEVER leak v3 sealed_B into dev_v4!
    v3_dev_df = pd.read_csv(V3_SHARED / "truth_v2_dev.csv", dtype=str).fillna("")
    v3_a_df = pd.read_csv(V3_BENCH / "truth_v2_sealed_A.csv", dtype=str).fillna("")
    v3_b_df = pd.read_csv(V3_BENCH / "truth_v2_sealed_B.csv", dtype=str).fillna("")
    v3_cluster_map = pd.read_csv(V3_BENCH / "cluster_map.csv", dtype=str).fillna("")
    v3_gene_to_cluster = dict(zip(v3_cluster_map["gene"], v3_cluster_map["cluster_id"]))

    v3_dev_genes = set(v3_dev_df["gene"])
    v3_a_genes = set(v3_a_df["gene"])
    v3_b_genes = set(v3_b_df["gene"])

    rows = []
    seen_pairs: set[tuple[str, str]] = set()
    tid_counter = 1

    # 1. Ingest all non-mtDNA v3 rows (dev, A, B), preserving their split provenance
    for origin, df_part in (("v3_dev", v3_dev_df), ("v3_A", v3_a_df), ("v3_B", v3_b_df)):
        for r in df_part.itertuples(index=False):
            if r.gene in cdg198:
                continue
            hit = lookup(r.intervention_id, r.intervention)
            tid = hit["therapeutic_id"] if hit else ""
            is_app = hit["is_approved_drug"] == "True" if hit else False
            is_nutr = hit["is_supplement_nutrient"] == "True" if hit else False
            cl = getattr(r, "cluster_id", "") or v3_gene_to_cluster.get(r.gene, r.gene)
            key = (r.gene, tid or norm_name(r.intervention))
            if key in seen_pairs:
                continue
            seen_pairs.add(key)
            rows.append({
                "truth_id": f"T4R_{tid_counter:04d}",
                "v3_truth_id": r.truth_id,
                "origin_split": origin,
                "cluster_id": cl,
                "gene": r.gene,
                "disorder": r.disorder,
                "intervention": r.intervention,
                "therapeutic_id": tid,
                "v3_intervention_id": r.intervention_id,
                "is_approved_drug": is_app,
                "is_supplement_nutrient": is_nutr,
                "mechanism_class": r.mechanism_class,
                "label": r.label,
                "evidence_level": r.evidence_level,
                "direction_of_disease_mechanism": r.direction_of_disease_mechanism,
                "source": r.source,
                "quote": r.quote,
            })
            tid_counter += 1

    # 2. Ingest extended monogenic rare-disease rows (strictly excluding CDG-198!)
    unmapped_ext = []
    for cl, gene, disorder, interv, mclass, label, ev, direction, src, quote in EXTENDED_MONOGENIC_DRUG_ROWS:
        if label == "skip":
            continue
        assert gene not in cdg198, f"CDG gene leaked into external truth: {gene}"
        hit = lookup("", interv)
        if hit is None:
            unmapped_ext.append((gene, interv))
            continue
        tid = hit["therapeutic_id"]
        is_app = hit["is_approved_drug"] == "True"
        is_nutr = hit["is_supplement_nutrient"] == "True"
        key = (gene, tid)
        if key in seen_pairs:
            continue
        seen_pairs.add(key)
        # If gene already belonged to a v3 split, inherit its exact v3 cluster & origin so clusters never split!
        if gene in v3_dev_genes:
            origin = "v3_dev"
            cl_use = v3_gene_to_cluster.get(gene, cl)
        elif gene in v3_a_genes:
            origin = "v3_A"
            cl_use = v3_gene_to_cluster.get(gene, cl)
        elif gene in v3_b_genes:
            origin = "v3_B"
            cl_use = v3_gene_to_cluster.get(gene, cl)
        else:
            origin = "ext_v4_new"
            cl_use = cl
        rows.append({
            "truth_id": f"T4R_{tid_counter:04d}",
            "v3_truth_id": "",
            "origin_split": origin,
            "cluster_id": cl_use,
            "gene": gene,
            "disorder": disorder,
            "intervention": hit["name"],
            "therapeutic_id": tid,
            "v3_intervention_id": hit["v3_ids"].split(";")[0] if hit["v3_ids"] else "",
            "is_approved_drug": is_app,
            "is_supplement_nutrient": is_nutr,
            "mechanism_class": mclass,
            "label": label,
            "evidence_level": ev,
            "direction_of_disease_mechanism": direction,
            "source": src,
            "quote": quote,
        })
        tid_counter += 1

    df_all = pd.DataFrame(rows)
    assert not (set(df_all["gene"]) & cdg198), "CRITICAL: CDG gene present in external truth_v4!"

    # 3. Assign final v4 splits at the cluster level:
    #    - v3_dev + v3_A -> dev_v4 (spent in v3, safe for v4 development/CV)
    #    - v3_B -> v3_B_regression (isolated historical regression set)
    #    - ext_v4_new -> stratified cluster split (~40% dev_v4, ~60% sealed_C) so sealed_C has >= 40 approved drug positives!
    #    Ensure every cluster has a single split assignment (if any gene of a cluster is in v3_dev/v3_A, whole cluster -> dev_v4).
    cl_origins = df_all.groupby("cluster_id")["origin_split"].apply(set).to_dict()
    fixed_split: dict[str, str] = {}
    new_clusters: list[str] = []
    for cl, origs in sorted(cl_origins.items()):
        if "v3_dev" in origs or "v3_A" in origs:
            fixed_split[cl] = "dev_v4"
        elif "v3_B" in origs:
            fixed_split[cl] = "v3_B_regression"
        else:
            new_clusters.append(cl)

    # Stratified cluster split of new_clusters targeting ~65% into sealed_C (maximize sealed drug power >= 40 positives)
    pos_mask = df_all["label"].isin(["positive_strict", "positive_weak"]) & df_all["is_approved_drug"]
    con_mask = df_all["label"].isin(["contraindicated"]) & df_all["is_approved_drug"]
    cl_stats = {}
    for cl in new_clusters:
        sub_p = df_all[(df_all["cluster_id"] == cl) & pos_mask]
        sub_c = df_all[(df_all["cluster_id"] == cl) & con_mask]
        cl_stats[cl] = {
            "n_pos": int(len(sub_p)),
            "n_con": int(len(sub_c)),
            "classes": Counter(sub_p["mechanism_class"]),
        }

    rng = np.random.default_rng(20261128)
    target_frac_C = 0.65
    all_classes = sorted({mc for st in cl_stats.values() for mc in st["classes"]})
    tot_pos = sum(st["n_pos"] for st in cl_stats.values())
    tot_con = sum(st["n_con"] for st in cl_stats.values())
    tot_by_mc = {mc: sum(st["classes"][mc] for st in cl_stats.values()) for mc in all_classes}

    best_loss = float("inf")
    best_C: set[str] = set()
    for _ in range(15000):
        cand = {cl for cl in new_clusters if rng.random() < target_frac_C}
        c_pos = sum(cl_stats[cl]["n_pos"] for cl in cand)
        c_con = sum(cl_stats[cl]["n_con"] for cl in cand)
        if c_pos < 35 or c_con < 8:
            continue
        loss = abs(c_pos / max(1, tot_pos) - target_frac_C) * 4.0 + abs(c_con / max(1, tot_con) - target_frac_C) * 2.0
        for mc in all_classes:
            if tot_by_mc[mc] >= 3:
                c_mc = sum(cl_stats[cl]["classes"][mc] for cl in cand)
                loss += abs(c_mc / tot_by_mc[mc] - target_frac_C)
        if loss < best_loss:
            best_loss = loss
            best_C = cand

    for cl in new_clusters:
        fixed_split[cl] = "sealed_C" if cl in best_C else "dev_v4"

    df_all["v4_split"] = df_all["cluster_id"].map(fixed_split)

    # Disjointness invariants (zero gene or cluster overlap between dev_v4, v3_B_regression, sealed_C)
    g_dev = set(df_all[df_all["v4_split"] == "dev_v4"]["gene"])
    g_b = set(df_all[df_all["v4_split"] == "v3_B_regression"]["gene"])
    g_c = set(df_all[df_all["v4_split"] == "sealed_C"]["gene"])
    assert not (g_dev & g_b) and not (g_dev & g_c) and not (g_b & g_c), "Gene leakage across splits!"

    df_dev = df_all[df_all["v4_split"] == "dev_v4"].copy()
    df_b = df_all[df_all["v4_split"] == "v3_B_regression"].copy()
    df_c = df_all[df_all["v4_split"] == "sealed_C"].copy()

    # For scorer compatibility, write intervention_id = therapeutic_id
    for frame in (df_dev, df_b, df_c):
        frame["intervention_id"] = frame["therapeutic_id"]

    df_dev.to_csv(OUT_DIR / "truth_v4_dev.csv", index=False)
    df_b.to_csv(OUT_DIR / "truth_v4_v3B_regression.csv", index=False)
    sealed_path = SEALED_DIR / "truth_v4_sealed_C.csv"
    df_c.to_csv(sealed_path, index=False)

    # Write cryptographic seal hash for Block C immediately!
    c_sha = sha256(sealed_path)
    SEALED_HASH_FILE.write_text(
        f"# Sealed Block C hash (frozen {dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')})\n"
        f"# Do NOT read, tune on, or score sealed_C until all repurposing_v4 methods are frozen.\n"
        f"{c_sha}  benchmark/truth_v4/sealed_C/truth_v4_sealed_C.csv\n",
        encoding="utf-8",
    )

    def summarize(frame: pd.DataFrame) -> dict:
        pos = frame[frame["label"].isin(["positive_strict", "positive_weak"])]
        con = frame[frame["label"] == "contraindicated"]
        pos_drug = pos[pos["is_approved_drug"]]
        pos_nutr = pos[pos["is_supplement_nutrient"]]
        con_drug = con[con["is_approved_drug"]]
        return {
            "rows": int(len(frame)),
            "clusters": int(frame["cluster_id"].nunique()),
            "genes": int(frame["gene"].nunique()),
            "positives_total": int(len(pos)),
            "positives_approved_drug": int(len(pos_drug)),
            "positives_approved_drug_strict": int((pos_drug["label"] == "positive_strict").sum()),
            "positives_nutrient": int(len(pos_nutr)),
            "contraindicated_total": int(len(con)),
            "contraindicated_approved_drug": int(len(con_drug)),
            "approved_drug_by_class": dict(Counter(pos_drug["mechanism_class"])),
        }

    report = {
        "version": "4.0",
        "built_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "seed": 20261128,
        "cdg198_overlap_count": 0,
        "unmapped_extended_rows": unmapped_ext,
        "sealed_C_sha256": c_sha,
        "splits": {
            "dev_v4": summarize(df_dev),
            "v3_B_regression": summarize(df_b),
            "sealed_C": summarize(df_c),
        },
    }
    (OUT_DIR / "split_report_v4.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


if __name__ == "__main__":
    res = build_truth_v4()
    print(json.dumps(res, indent=2))
