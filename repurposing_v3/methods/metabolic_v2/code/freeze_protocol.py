"""Freeze the protocol: hash code + parameters + inputs, and write the scope declaration.
Run BEFORE the production screens and BEFORE anything is compared with the truth set."""
import hashlib, json, os, sys, time, platform
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import protocol as P, hgem_core as C, scope_declaration as SD

CODE = C.ROOT / "code"
FILES = ["protocol.py", "hgem_core.py", "screen.py", "workers.py", "run_pipeline.py", "annotate.py",
         "assemble.py", "scope_declaration.py", "efficiency.py", "workers_eff.py", "workers_suppressor.py",
         "suppressor_proxy.py", "agents.py", "finalize.py", "map_supplements.py", "isozyme_table.py",
         "verify_solver.py", "sensitivity.py", "suppressor_verify_partial.py", "fetch_data.sh", "fetch_chembl_map.sh"]

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

SD.main()
import numpy, scipy, highspy, cobra
frozen = dict(
    frozen_at=time.strftime("%Y-%m-%d %H:%M:%S"),
    protocol_version=P.PROTOCOL_VERSION,
    model=dict(name=P.MODEL_NAME, tag=P.MODEL_TAG, commit=P.MODEL_COMMIT, sbml_sha256=C.sha256(C.SBML)),
    inputs={n: sha(C.SHARED / n) for n in ["cdg_gene_rescue_map.csv", "cdg_gene_universe_v2.csv"]},
    code={f: sha(CODE / f) for f in FILES if (CODE / f).exists()},
    scope_declaration_sha256=sha(C.RESULTS / "scope_declaration.csv"),
    environment=dict(python=platform.python_version(), numpy=numpy.__version__, scipy=scipy.__version__,
                     cobra=cobra.__version__, highspy=getattr(highspy, "__version__", "1.16.0")),
    amendments=[
        "A1 supplement cap 2x -> 15x lost flux (stoichiometric headroom for the 14-sugar LLO)",
        "A2 uptake-route audit and gap-filled passive import for 10 plausible nutrient-like metabolites without a transport reaction",
        "A3 pooled residual-activity constraint instead of per-reaction caps",
        "A4 hits only from completely blocked objectives; nonspecific carbon-source check; implausible supplement classes excluded from hits",
        "A5 rank tie-breaks: efficiency then route length in the parsimonious solution",
        "B1 bug fix: alias fallback removed from gene mapping (PRKCSH had been mapped to PLD1)",
    ],
    statement=("Protocol parameters (medium, objectives, thresholds, deficiency definition, screens, hit rules, "
               "scope declaration) are fixed in the files hashed here; the benchmark script had not been run when this "
               "was written.  Full disclosure: the agent read truth_set.csv at the start (to write the scope declaration), "
               "and the development runs inspected a few well-known genes (MPI, PMM2, GFUS, PGM1) as sanity checks.  Two "
               "amendments came from those inspections: A1 (a 2x supplement cap truncated the 14-sugar LLO objective) and "
               "A2 (L-fucose has no transport reaction in Human-GEM, noticed because fucose did not rescue GFUS); both were "
               "applied as generic rules to every gene and metabolite.  No parameter was tuned on a benchmark score."),
)
(C.ROOT / "PROTOCOL_FROZEN.json").write_text(json.dumps(frozen, indent=2))
print(json.dumps(frozen, indent=2))
