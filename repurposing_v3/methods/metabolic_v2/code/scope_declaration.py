"""Scope declaration for the truth-set rows, written BEFORE any scoring.

The declaration is rule based.  It uses only (i) the mechanism class stated in the truth set, and
(ii) coverage facts about Human-GEM v2.1.1 that were established by inspecting the model (no Mn2+
metabolite, no 1,5-anhydroglucitol, no CDP-ribitol, FKRP/NUS1/TMEM165 absent, SRD5A3 present only in
steroid 5-alpha-reduction reactions).  It does not use any screen outcome.

Rules (first match wins)
  R1  symptomatic label                         -> out: not a glycosylation-precursor mechanism
  R2  downstream / receptor / transcriptional /
      carbonic-anhydrase mechanisms             -> out: acts outside the modelled metabolic network
  R3  augmentation of a hypomorphic transporter -> out: needs saturation kinetics (FBA cannot represent it)
  R4  manganese cofactor                        -> out: no Mn2+ metabolite and no Mn-dependent enzyme activity in Human-GEM
  R5  1,5-anhydroglucitol lowering              -> out: metabolite and renal handling not modelled
  R6  gene absent from Human-GEM                -> out
  R7  gene present but CDG function not modelled (SRD5A3) -> out
  R8  intervention metabolite absent (CDP-ribitol) -> out
  R9  nutrient bypass supplementation           -> in
  R10 aldose reductase inhibition (AKR1B1 is modelled) -> in, via the inhibitor / substrate-redirect arm
  R11 no_bypass knowledge row                   -> in (must not be predicted)
"""
from __future__ import annotations

import csv
import hashlib
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hgem_core as C  # noqa: E402

# truth_id -> (in_scope, rule, reason)
DECLARATION = {
    "T01": (True, "R9", "MPI: mannose enters through hexokinase and bypasses MPI; both are in Human-GEM"),
    "T02": (True, "R9", "PGM1: galactose (Leloir) supplies UDP-Gal/UDP-Glc/Glc-1-P without PGM1; in Human-GEM"),
    "T03": (False, "R3", "SLC35A2: augmentation of residual UDP-Gal transport; FBA has no saturation kinetics"),
    "T04": (False, "R3", "SLC35C1: augmentation of residual GDP-fucose transport; FBA has no saturation kinetics"),
    "T05": (True, "R9", "GFUS: fucose salvage (FCSK/FPGT) bypasses de novo GDP-fucose synthesis; in Human-GEM"),
    "T06": (False, "R4", "SLC39A8: manganese; no Mn2+ metabolite in Human-GEM"),
    "T07": (False, "R4", "TMEM165: manganese (+ galactose); TMEM165 absent and no Mn2+ in Human-GEM"),
    "T08": (True, "R9", "CAD: uridine salvage bypasses de novo pyrimidine synthesis; in Human-GEM"),
    "T09": (False, "R5", "G6PC3: empagliflozin lowers 1,5-anhydroglucitol; metabolite and renal handling not modelled"),
    "T10": (False, "R5", "SLC37A4: empagliflozin lowers 1,5-anhydroglucitol; metabolite and renal handling not modelled"),
    "T11": (False, "R2", "PIGM: phenylbutyrate acts on promoter transcription (HDAC); not a metabolic-network mechanism"),
    "T12": (False, "R2", "DHDDS: miglustat acts through GM1/lysosomal substrate reduction; not linked to the modelled precursors"),
    "T13": (False, "R6", "FKRP: gene, CDP-ribitol and the dystroglycan pathway are absent from Human-GEM"),
    "T14": (False, "R7", "SRD5A3: present only as steroid 5-alpha-reductase; polyprenol reductase function is not modelled"),
    "T15": (False, "R2", "DPAGT1: prochlorperazine acts through a D2 downstream modifier pathway"),
    "T16": (False, "R2", "NGLY1: lithium acts through GSK3 downstream modification"),
    "T17": (False, "R2", "NGLY1: trimipramine is a downstream modifier"),
    "T18": (False, "R2", "MAN1B1: ibuprofen is a downstream modifier"),
    "T19": (False, "R2", "PIGA: quetiapine is a downstream modifier"),
    "T20": (False, "R6", "NUS1: gene absent from Human-GEM; cyclodextrin acts on lipid trafficking"),
    "T21": (True, "R10", "PMM2: aldose reductase (AKR1B1) inhibition; AKR1B1 is modelled; reachable only through the inhibitor / substrate-redirect arm"),
    "T22": (False, "R1", "symptomatic neuromuscular (pyridostigmine)"),
    "T23": (False, "R1", "symptomatic neuromuscular (pyridostigmine)"),
    "T24": (False, "R1", "symptomatic neuromuscular (pyridostigmine)"),
    "T25": (False, "R1", "symptomatic neuromuscular (pyridostigmine)"),
    "T26": (False, "R1", "symptomatic neuromuscular (pyridostigmine)"),
    "T27": (False, "R1", "symptomatic neuromuscular (salbutamol)"),
    "T28": (False, "R1", "symptomatic neuromuscular (salbutamol)"),
    "T29": (True, "R10", "PMM2: epalrestat (aldose reductase inhibitor, negative trial); AKR1B1 is modelled; inhibitor / substrate-redirect arm"),
    "T30": (False, "R2", "PMM2: acetazolamide (carbonic anhydrase inhibition for ataxia); not a metabolic-network mechanism"),
    "T31": (False, "R2", "EXT1: palovarotene is a retinoid receptor agonist; not a metabolic-network mechanism"),
    "T32": (False, "R2", "EXT2: palovarotene is a retinoid receptor agonist; not a metabolic-network mechanism"),
    "T33": (True, "R11", "PMM2: mannose must NOT rescue PMM2 (PMM2 is the Man-6-P to Man-1-P step)"),
}


def main():
    out = C.RESULTS / "scope_declaration.csv"
    C.RESULTS.mkdir(exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["truth_id", "in_scope", "rule", "reason"])
        for tid, (ins, rule, reason) in DECLARATION.items():
            w.writerow([tid, str(ins).lower(), rule, reason])
    sha = hashlib.sha256(out.read_bytes()).hexdigest()
    (C.RESULTS / "scope_declaration.sha256").write_text(f"{sha}  scope_declaration.csv  written {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
    print("wrote", out, sha)


if __name__ == "__main__":
    main()
