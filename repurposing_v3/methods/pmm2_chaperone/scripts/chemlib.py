"""Chemistry helpers shared by every script of the PMM2 chaperone task.

Everything here is deterministic.
The functions follow PROTOCOL.md section 3 (standardisation, ionisation, properties, conformers).
"""
import hashlib

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, Lipinski, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

SEED = 20261119

# ----------------------------------------------------------------------------------------------
# Standardisation
# ----------------------------------------------------------------------------------------------

_UNCHARGER = rdMolStandardize.Uncharger()
_TAUT = rdMolStandardize.TautomerEnumerator()
_TAUT.SetMaxTautomers(200)
_TAUT.SetMaxTransforms(200)


def standardize(smiles):
    """Cleanup, largest fragment and neutralisation.

    The tautomer drawn by the source is kept for properties and docking.
    Tautomer canonicalisation is used only to build deduplication keys (see tautomer_key).
    Returns an RDKit Mol (neutral where possible) or None.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        mol = rdMolStandardize.Cleanup(mol)
        mol = rdMolStandardize.FragmentParent(mol)
        mol = _UNCHARGER.uncharge(mol)
        Chem.SanitizeMol(mol)
    except Exception:
        return None
    # Phosphorus stereo tags that some PDB dictionary entries carry are not meaningful here.
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "P":
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return mol


def tautomer_key(mol):
    """Canonical-tautomer SMILES without stereo flattening, used only to deduplicate structures."""
    try:
        return Chem.MolToSmiles(_TAUT.Canonicalize(mol), isomericSmiles=True)
    except Exception:
        return Chem.MolToSmiles(mol, isomericSmiles=True)


def canonical_smiles(mol):
    return Chem.MolToSmiles(mol, isomericSmiles=True)


def inchikey(mol):
    from rdkit.Chem import inchi

    return inchi.MolToInchiKey(mol)


# ----------------------------------------------------------------------------------------------
# Ionisation at about pH 7.4 (rule based, identical for actives, decoys and library)
# ----------------------------------------------------------------------------------------------

_ACIDS = [
    # (name, SMARTS of the acidic hydrogen-bearing atom, matched oxygen index in the pattern)
    ("carboxylic", "[CX3](=[OX1])[OX2H1]", 2),
    ("phosphorus_oxoacid", "[PX4](=[OX1])[OX2H1]", 2),
    ("sulfonic_sulfate", "[SX4](=[OX1])(=[OX1])[OX2H1]", 3),
]
_TETRAZOLE_H = Chem.MolFromSmarts("[nH;r5;$([nH]1nnnc1),$([nH]1nncn1),$([nH]1nnc[n]1)]")
_BASES = [
    # aliphatic amines (not amides, anilines, sulfonamides, N-hetero, enamines, nitriles)
    Chem.MolFromSmarts(
        "[NX3;H2,H1,H0;!$(N-[!#6;!#1]);!$(N-C=[O,S,N]);!$(N-S);!$(N-a);!$(N-C#N);!$(N-C=C);!$(N-[CX3]);!$([N]-C(F)(F)F)]"
    ),
    # amidines and guanidines (not acylated, not aromatic)
    Chem.MolFromSmarts("[NX2;H1,H0;!$(N-C=O);!$(N-a);!$(N-S);!$(N-[!#6;!#1])]=[CX3;!$(C-a)]([#7X3;!$(N-C=O)])"),
]


def ionize_ph74(mol):
    """Return a copy of the neutral molecule in its approximate pH 7.4 ionisation state."""
    m = Chem.RWMol(mol)
    # acids
    for _name, smarts, o_idx in _ACIDS:
        patt = Chem.MolFromSmarts(smarts)
        for match in m.GetSubstructMatches(patt):
            o = m.GetAtomWithIdx(match[o_idx])
            if o.GetFormalCharge() == 0 and o.GetTotalNumHs() == 1:
                o.SetFormalCharge(-1)
                o.SetNumExplicitHs(0)
                o.SetNoImplicit(True)
    # tetrazoles
    for match in m.GetSubstructMatches(_TETRAZOLE_H):
        a = m.GetAtomWithIdx(match[0])
        a.SetFormalCharge(-1)
        a.SetNumExplicitHs(0)
        a.SetNoImplicit(True)
    # bases
    protonated = set()
    amidine_hits = set()
    dist = Chem.GetDistanceMatrix(mol)
    for k, patt in enumerate(_BASES):
        for match in m.GetSubstructMatches(patt):
            idx = match[0]
            if idx in protonated:
                continue
            a = m.GetAtomWithIdx(idx)
            if a.GetFormalCharge() != 0:
                continue
            # skip quaternised or already four-coordinate nitrogens
            if a.GetTotalDegree() >= 4:
                continue
            if k == 1:
                # one positive charge per amidine, guanidine or biguanide system (a second one within four bonds is not added)
                if any(dist[idx][j] <= 4 for j in amidine_hits):
                    continue
                amidine_hits.add(idx)
            a.SetFormalCharge(1)
            a.SetNumExplicitHs(a.GetTotalNumHs() + 1)
            a.SetNoImplicit(True)
            protonated.add(idx)
    try:
        Chem.SanitizeMol(m)
    except Exception:
        return Chem.Mol(mol)
    return m.GetMol()


def net_charge(mol):
    return int(sum(a.GetFormalCharge() for a in mol.GetAtoms()))


# ----------------------------------------------------------------------------------------------
# Properties and fingerprints
# ----------------------------------------------------------------------------------------------

PROP_COLUMNS = ["mw", "logp", "hbd", "hba", "rotb", "charge", "heavy_atoms", "tpsa", "arom_rings"]


def properties(mol_neutral, mol_ion=None):
    """Matching properties computed on the neutral standardised molecule; charge on the ionised one."""
    if mol_ion is None:
        mol_ion = ionize_ph74(mol_neutral)
    return {
        "mw": float(rdMolDescriptors.CalcExactMolWt(mol_neutral)),
        "logp": float(Crippen.MolLogP(mol_neutral)),
        "hbd": int(Lipinski.NumHDonors(mol_neutral)),
        "hba": int(Lipinski.NumHAcceptors(mol_neutral)),
        "rotb": int(rdMolDescriptors.CalcNumRotatableBonds(mol_neutral)),
        "charge": net_charge(mol_ion),
        "heavy_atoms": int(mol_neutral.GetNumHeavyAtoms()),
        "tpsa": float(rdMolDescriptors.CalcTPSA(mol_neutral)),
        "arom_rings": int(rdMolDescriptors.CalcNumAromaticRings(mol_neutral)),
    }


_ECFP4 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
_FCFP4 = rdFingerprintGenerator.GetMorganGenerator(
    radius=2, fpSize=2048, atomInvariantsGenerator=rdFingerprintGenerator.GetMorganFeatureAtomInvGen()
)


def ecfp4(mol):
    return _ECFP4.GetFingerprint(mol)


def fcfp4(mol):
    return _FCFP4.GetFingerprint(mol)


def tanimoto_matrix(fps_a, fps_b):
    """Pairwise Tanimoto similarity as a numpy array (len(a) x len(b))."""
    out = np.zeros((len(fps_a), len(fps_b)), dtype=np.float32)
    for i, fa in enumerate(fps_a):
        out[i, :] = DataStructs.BulkTanimotoSimilarity(fa, list(fps_b))
    return out


# ----------------------------------------------------------------------------------------------
# Conformers
# ----------------------------------------------------------------------------------------------


def embed_conformers(mol_ion, n_confs=20, seed=SEED, prune_rms=0.5, max_iters=2000):
    """ETKDGv3 conformers with MMFF (or UFF) minimisation. Returns (mol_with_Hs, [energies]) or (None, [])."""
    mh = Chem.AddHs(mol_ion)
    params = AllChem.ETKDGv3()
    params.randomSeed = int(seed)
    params.pruneRmsThresh = float(prune_rms)
    params.useRandomCoords = True
    params.numThreads = 1
    cids = list(AllChem.EmbedMultipleConfs(mh, numConfs=int(n_confs), params=params))
    if not cids:
        params.useRandomCoords = True
        params.maxIterations = 2000
        cids = list(AllChem.EmbedMultipleConfs(mh, numConfs=max(1, int(n_confs) // 2), params=params))
    if not cids:
        return None, []
    energies = []
    try:
        if AllChem.MMFFHasAllMoleculeParams(mh):
            res = AllChem.MMFFOptimizeMoleculeConfs(mh, maxIters=max_iters, numThreads=1)
        else:
            res = AllChem.UFFOptimizeMoleculeConfs(mh, maxIters=max_iters, numThreads=1)
        energies = [float(e) for (_c, e) in res]
    except Exception:
        energies = [float("nan")] * len(cids)
    return mh, energies


def short_hash(text, n=10):
    return hashlib.sha1(text.encode()).hexdigest()[:n]


# ----------------------------------------------------------------------------------------------
# Decoy hygiene: chemotypes that are plausible binders of a benchmark target are never used as decoys
# ----------------------------------------------------------------------------------------------


def _fused_ring_systems(mol):
    rings = [set(r) for r in mol.GetRingInfo().AtomRings() if 5 <= len(r) <= 7]
    systems = []
    for r in rings:
        merged = [s for s in systems if s & r]
        for s in merged:
            systems.remove(s)
            r = r | s
        systems.append(r)
    return systems


def _oh_substituents(mol, atoms):
    """Number of hydroxyl groups (and CH2-OH groups) attached to a set of ring atoms; also counts O-P esters when asked separately."""
    n_oh = 0
    for i in atoms:
        a = mol.GetAtomWithIdx(i)
        for nb in a.GetNeighbors():
            if nb.GetIdx() in atoms:
                continue
            if nb.GetSymbol() == "O" and nb.GetDegree() == 1 and nb.GetTotalNumHs() == 1:
                n_oh += 1
            elif nb.GetSymbol() == "C" and not nb.IsInRing() and nb.GetTotalNumHs() == 2:
                for nb2 in nb.GetNeighbors():
                    if nb2.GetSymbol() == "O" and nb2.GetDegree() == 1 and nb2.GetTotalNumHs() == 1:
                        n_oh += 1
    return n_oh


def is_glycomimetic(mol):
    """Saturated (fused) ring system of 5-7 atoms made of C, N and O carrying at least three hydroxyl or hydroxymethyl groups.

    Covers pyranoses, furanoses, cyclitols and iminosugars (piperidines, pyrrolidines, azepanes, indolizidines).
    """
    for system in _fused_ring_systems(mol):
        syms = {mol.GetAtomWithIdx(i).GetSymbol() for i in system}
        if not syms <= {"C", "N", "O"}:
            continue
        if any(mol.GetAtomWithIdx(i).GetIsAromatic() for i in system):
            continue
        if _oh_substituents(mol, system) >= 3:
            return True
    return False


def is_sugar_phosphate(mol, min_substituents=4):
    """A phosphate or phosphonate ester on a hydroxylated saturated ring system (hexose or pentose phosphates and analogues)."""
    patt = Chem.MolFromSmarts("[PX4](=O)([OX2,OX1])([OX2,OX1])[OX2][#6]")
    if not mol.HasSubstructMatch(patt):
        return False
    for system in _fused_ring_systems(mol):
        syms = {mol.GetAtomWithIdx(i).GetSymbol() for i in system}
        if not syms <= {"C", "N", "O"} or any(mol.GetAtomWithIdx(i).GetIsAromatic() for i in system):
            continue
        n = _oh_substituents(mol, system)
        # count phosphate ester oxygens bonded to ring atoms or to a CH2 on the ring as additional polar substituents
        for i in system:
            for nb in mol.GetAtomWithIdx(i).GetNeighbors():
                if nb.GetIdx() in system:
                    continue
                if nb.GetSymbol() == "O" and any(x.GetSymbol() == "P" for x in nb.GetNeighbors()):
                    n += 1
                elif nb.GetSymbol() == "C" and not nb.IsInRing():
                    for nb2 in nb.GetNeighbors():
                        if nb2.GetSymbol() == "O" and any(x.GetSymbol() == "P" for x in nb2.GetNeighbors()):
                            n += 1
        if n >= min_substituents:
            return True
    return False


_PAH_PATTERNS = [Chem.MolFromSmarts(s) for s in (
    "c1nc2nccnc2c(=O)[nH]1",                  # pterin core
    "[#6]1:[#7]:[#6]2:[#7]:[#6]:[#6]:[#7]:[#6]:2:[#6](=O):[#7]:1",
    "[NX3;!$(N-C=O)][CX4][CX4]c1ccc(O)c(O)c1",  # catecholamines
    "[NX3;!$(N-C=O)][CX4]([CX4]c1ccc(O)c(O)c1)C(=O)[OX2H1,OX1-]",  # dopa-like amino acids
    "[NX3;!$(N-C=O)][CX4]([CX4]c1ccccc1)C(=O)[OX2H1,OX1-]",  # phenylalanine-like amino acids
)]


def is_pah_ligand_like(mol):
    return any(mol.HasSubstructMatch(p) for p in _PAH_PATTERNS if p is not None)
