"""Structure helpers: reading, superposition, SASA, pocket detection, receptor preparation.

PROTOCOL.md section 4 describes the receptors, the pocket definitions and the preparation steps.
"""
import os
import re
import subprocess
import sys
import warnings

import gemmi
import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VENV_BIN = os.path.join(ROOT, ".venv", "bin")
SANDBOX = os.path.join(ROOT, "tools", "nonet.sb")

MAX_ASA = {"ALA": 129, "ARG": 274, "ASN": 195, "ASP": 193, "CYS": 167, "GLU": 223, "GLN": 225, "GLY": 104, "HIS": 224, "ILE": 197,
           "LEU": 201, "LYS": 236, "MET": 224, "PHE": 240, "PRO": 159, "SER": 155, "THR": 172, "TRP": 285, "TYR": 263, "VAL": 174}


def read_structure(path):
    st = gemmi.read_structure(path)
    st.setup_entities()
    st.remove_hydrogens()
    return st


def chain_ca(st, chain_id):
    """dict residue number -> (resname, numpy xyz) for the C-alpha atoms of a chain (first model)."""
    out = {}
    for ch in st[0]:
        if ch.name != chain_id:
            continue
        for res in ch:
            if res.het_flag == "A" or res.name in MAX_ASA:
                for atom in res:
                    if atom.name == "CA":
                        out[res.seqid.num] = (res.name, np.array([atom.pos.x, atom.pos.y, atom.pos.z]))
                        break
    return out


def kabsch(P, Q):
    """Rotation R and translation t that map P onto Q (least squares). Returns (R, t, rmsd)."""
    pc, qc = P.mean(axis=0), Q.mean(axis=0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    t = qc - R @ pc
    rmsd = float(np.sqrt(np.mean(np.sum((P @ R.T + t - Q) ** 2, axis=1))))
    return R, t, rmsd


def superpose_chains(mobile_st, mobile_chain, fixed_st, fixed_chain, exclude=()):
    """Superpose mobile chain onto fixed chain by C-alpha atoms of residues with the same number and name.

    Returns (R, t, rmsd, n_pairs). Two rounds of 3-sigma outlier removal protect against flexible loops.
    """
    a = chain_ca(mobile_st, mobile_chain)
    b = chain_ca(fixed_st, fixed_chain)
    common = sorted(n for n in a if n in b and a[n][0] == b[n][0] and n not in exclude)
    P = np.array([a[n][1] for n in common])
    Q = np.array([b[n][1] for n in common])
    keep = np.ones(len(common), bool)
    for _ in range(3):
        R, t, rmsd = kabsch(P[keep], Q[keep])
        d = np.linalg.norm(P @ R.T + t - Q, axis=1)
        cutoff = max(2.0, d[keep].mean() + 3 * d[keep].std())
        new_keep = d <= cutoff
        if new_keep.sum() == keep.sum():
            break
        keep = new_keep
    return R, t, rmsd, int(keep.sum())


def ligand_atoms(st, chain_id, resname, resnum=None):
    """Heavy-atom coordinates of the first matching HETATM residue in a chain (None if absent)."""
    for ch in st[0]:
        if chain_id is not None and ch.name != chain_id:
            continue
        for res in ch:
            if res.name == resname and (resnum is None or res.seqid.num == resnum):
                return np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res if a.element.name != "H"])
    return None


def find_ligand_any_chain(st, resname):
    for ch in st[0]:
        for res in ch:
            if res.name == resname:
                return ch.name, res.seqid.num, np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res if a.element.name != "H"])
    return None, None, None


# ----------------------------------------------------------------------------------------------
# SASA (Shrake-Rupley on heavy atoms, residue level)
# ----------------------------------------------------------------------------------------------
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "MG": 1.73, "FE": 1.40, "CL": 1.75, "NA": 2.27, "ZN": 1.39}


def _sphere_points(n=240):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)


def residue_sasa(atoms, radii, probe=1.4, n_points=240):
    """atoms: (N,3); radii: (N,). Returns per-atom SASA array."""
    sph = _sphere_points(n_points)
    tree = cKDTree(atoms)
    sasa = np.zeros(len(atoms))
    rmax = radii.max() + 2 * probe
    for i in range(len(atoms)):
        r = radii[i] + probe
        pts = atoms[i] + r * sph
        neigh = tree.query_ball_point(atoms[i], r + rmax)
        neigh = [j for j in neigh if j != i]
        if neigh:
            nb = atoms[neigh]
            rr = radii[neigh] + probe
            d = np.linalg.norm(pts[:, None, :] - nb[None, :, :], axis=2)
            exposed = np.all(d >= rr[None, :], axis=1)
        else:
            exposed = np.ones(len(pts), bool)
        sasa[i] = 4 * np.pi * r * r * exposed.mean()
    return sasa


def chain_residue_sasa(st, chains_present, chains_report):
    """SASA per residue for chains_report when only chains_present exist in the model."""
    atoms, radii, keys = [], [], []
    for ch in st[0]:
        if ch.name not in chains_present:
            continue
        for res in ch:
            if res.name not in MAX_ASA:
                continue
            for a in res:
                if a.element.name == "H":
                    continue
                atoms.append([a.pos.x, a.pos.y, a.pos.z])
                radii.append(VDW.get(a.element.name.upper(), 1.7))
                keys.append((ch.name, res.seqid.num, res.name))
    atoms = np.array(atoms)
    radii = np.array(radii)
    sasa = residue_sasa(atoms, radii)
    out = {}
    for (cn, num, name), s in zip(keys, sasa):
        if cn in chains_report:
            out[(cn, num, name)] = out.get((cn, num, name), 0.0) + float(s)
    return out


# ----------------------------------------------------------------------------------------------
# Pocket detection (grid, ray-casting buriedness)
# ----------------------------------------------------------------------------------------------


def detect_pockets(st, chains, include_metals=("MG",), spacing=1.0, min_clear=3.2, rays=34, ray_len=11.0, bur_cut=0.62, min_points=30):
    """Return a list of dicts describing buried cavities of the protein (heavy atoms of the given chains).

    A grid point is a cavity probe point if it is at least min_clear from every protein heavy atom and at least
    bur_cut of rays_len-long rays from it hit protein atoms. Connected probe points form a pocket.
    """
    atoms, info = [], []
    for ch in st[0]:
        if ch.name not in chains:
            continue
        for res in ch:
            if res.name in MAX_ASA or res.name in include_metals:
                for a in res:
                    if a.element.name == "H":
                        continue
                    atoms.append([a.pos.x, a.pos.y, a.pos.z])
                    info.append((ch.name, res.seqid.num, res.name, a.name))
    atoms = np.array(atoms)
    tree = cKDTree(atoms)
    lo, hi = atoms.min(axis=0) - 4.0, atoms.max(axis=0) + 4.0
    grid = np.stack(np.meshgrid(*[np.arange(l, h, spacing) for l, h in zip(lo, hi)], indexing="ij"), axis=-1)
    shape = grid.shape[:3]
    pts = grid.reshape(-1, 3)
    d, _ = tree.query(pts, distance_upper_bound=min_clear)
    free = np.isfinite(d) == False  # noqa: E712  (no atom within min_clear)
    cand = pts[free]
    # keep only points near the protein surface region (within 9 A of an atom) to limit the work
    dn, _ = tree.query(cand, distance_upper_bound=9.0)
    cand = cand[np.isfinite(dn)]
    # ray casting
    i = np.arange(rays) + 0.5
    phi = np.arccos(1 - 2 * i / rays)
    theta = np.pi * (1 + 5 ** 0.5) * i
    dirs = np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)
    steps = np.arange(1.5, ray_len + 1e-6, 1.5)
    blocked = np.zeros(len(cand))
    for dvec in dirs:
        hit = np.zeros(len(cand), bool)
        for s in steps:
            q = cand + s * dvec
            dd, _ = tree.query(q, distance_upper_bound=2.0)
            hit |= np.isfinite(dd)
        blocked += hit
    bur = blocked / rays
    pocket_pts = cand[bur >= bur_cut]
    pocket_bur = bur[bur >= bur_cut]
    if len(pocket_pts) == 0:
        return []
    idx = np.round((pocket_pts - lo) / spacing).astype(int)
    vol = np.zeros(shape, bool)
    vol[idx[:, 0], idx[:, 1], idx[:, 2]] = True
    labels, n = ndimage.label(vol, structure=np.ones((3, 3, 3)))
    lab_of_pt = labels[idx[:, 0], idx[:, 1], idx[:, 2]]
    pockets = []
    for k in range(1, n + 1):
        sel = lab_of_pt == k
        if sel.sum() < min_points:
            continue
        P = pocket_pts[sel]
        centroid = P.mean(axis=0)
        near = set()
        for p in P:
            for j in tree.query_ball_point(p, 4.5):
                near.add(info[j][:3])
        by_chain = {}
        for cn, num, name in near:
            by_chain.setdefault(cn, set()).add((num, name))
        pockets.append({"n_points": int(sel.sum()), "volume_A3": float(sel.sum()) * spacing ** 3, "centroid": centroid, "mean_buriedness": float(pocket_bur[sel].mean()),
                        "lining": sorted(near, key=lambda x: (x[0], x[1])), "residues_per_chain": {c: len(v) for c, v in by_chain.items()}, "points": P})
    pockets.sort(key=lambda p: -p["volume_A3"])
    return pockets


# ----------------------------------------------------------------------------------------------
# Receptor preparation
# ----------------------------------------------------------------------------------------------


def write_protein_pdb(st, chains, out_path, altloc_pref="A"):
    """Write ATOM records of the standard amino acids of the chosen chains (no hydrogens, no waters, one altloc)."""
    st2 = st.clone()
    st2.remove_hydrogens()
    lines = []
    serial = 1
    cmap = {c: chr(ord("A") + i) for i, c in enumerate(chains)}
    for ch in st2[0]:
        if ch.name not in chains:
            continue
        for res in ch:
            if res.name not in MAX_ASA:
                continue
            # keep altloc A (or the blank one)
            seen = set()
            for a in res:
                if a.altloc not in ("\0", " ", altloc_pref):
                    continue
                if a.name in seen:
                    continue
                seen.add(a.name)
                name = a.name if len(a.name) == 4 else " " + a.name
                lines.append("ATOM  %5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s" % (
                    serial, name[:4], res.name, cmap[ch.name], res.seqid.num, a.pos.x, a.pos.y, a.pos.z, 1.0, a.b_iso, a.element.name.upper().rjust(2)))
                serial += 1
        lines.append("TER")
    with open(out_path, "w") as fh:
        fh.write("\n".join(lines) + "\nEND\n")
    return out_path


def metal_lines(st, chains, names=("MG",)):
    lines = []
    cmap = {c: chr(ord("A") + i) for i, c in enumerate(chains)}
    for ch in st[0]:
        if ch.name not in chains:
            continue
        for res in ch:
            if res.name in names:
                for a in res:
                    rn = "FE" if res.name in ("FE2", "FE") else res.name
                    lines.append((cmap[ch.name], res.seqid.num, rn, "FE" if rn == "FE" else a.name, a.pos.x, a.pos.y, a.pos.z, a.element.name.upper()))
    return lines


def run(cmd, cwd=None, sandbox=False):
    if sandbox:
        cmd = ["sandbox-exec", "-f", SANDBOX] + cmd
    res = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    return res


def prepare_receptor(name, st, chains, center, box_size, out_dir, metals=("MG",), ph=7.4):
    """Protonate with PDB2PQR/PROPKA, add metals, convert with Meeko. Returns a dict of paths and ignored residues."""
    os.makedirs(out_dir, exist_ok=True)
    prot = os.path.join(out_dir, "protein_heavy.pdb")
    write_protein_pdb(st, chains, prot)
    hpdb = os.path.join(out_dir, "protein_H.pdb")
    pqr = os.path.join(out_dir, "protein_H.pqr")
    res = run([os.path.join(VENV_BIN, "pdb2pqr"), "--ff=AMBER", "--ffout=AMBER", f"--with-ph={ph}", "--titration-state-method=propka", "--keep-chain",
               "--pdb-output", hpdb, prot, pqr], cwd=out_dir)
    if res.returncode != 0 or not os.path.exists(hpdb):
        raise RuntimeError("pdb2pqr failed: " + res.stderr[-2000:])
    atoms = [l for l in open(hpdb).read().splitlines() if l.startswith("ATOM")]
    n = len(atoms)
    extra = []
    for k, (cn, num, rn, an, x, y, z, el) in enumerate(metal_lines(st, chains, metals), start=1):
        extra.append("HETATM%5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s" % (n + k, an[:4].upper(), rn, cn, num, x, y, z, 1.0, 0.0, el.rjust(2)))
    full = os.path.join(out_dir, "receptor_H.pdb")
    with open(full, "w") as fh:
        fh.write("\n".join(atoms + extra) + "\nEND\n")
    base = os.path.join(out_dir, "receptor")
    cmd = [os.path.join(VENV_BIN, "mk_prepare_receptor.py"), "--read_pdb", full, "-o", base, "-p", "-v", "--allow_bad_res",
           "--box_size", *[str(s) for s in box_size], "--box_center", *["%.3f" % c for c in center]]
    res = run(cmd, cwd=out_dir, sandbox=True)
    log = res.stdout + res.stderr
    with open(os.path.join(out_dir, "meeko_receptor.log"), "w") as fh:
        fh.write(log)
    if not os.path.exists(base + ".pdbqt"):
        raise RuntimeError("meeko failed: " + log[-2000:])
    ignored = re.findall(r"Template matching failed for: \[(.*?)\]", log)
    return {"pdbqt": base + ".pdbqt", "box": base + ".box.txt", "ignored": ignored, "log": log}


# ----------------------------------------------------------------------------------------------
# Chain resolution and ligand-lining residues (robust to chain naming and multi-copy files)
# ----------------------------------------------------------------------------------------------


def amino_chain_sizes(st):
    out = {}
    for ch in st[0]:
        n = sum(1 for r in ch if r.name in MAX_ASA)
        if n:
            out[ch.name] = n
    return out


def main_chain(st, prefer="A", min_res=50):
    """The preferred chain if it holds at least min_res amino acids, otherwise the chain with the most."""
    sizes = amino_chain_sizes(st)
    if sizes.get(prefer, 0) >= min_res:
        return prefer
    return max(sizes, key=sizes.get)


def ligand_copies(st, code):
    """All copies of a ligand residue: list of (chain, resnum, heavy-atom coordinates)."""
    out = []
    for ch in st[0]:
        for res in ch:
            if res.name == code:
                out.append((ch.name, res.seqid.num, np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res if a.element.name != "H"])))
    return out


def lining_residues(st, lig_xyz, cutoff=5.0):
    """Amino-acid residues (any chain) with a heavy atom within cutoff of the ligand: dict (resnum, resname) -> chain."""
    atoms, keys = [], []
    for ch in st[0]:
        for res in ch:
            if res.name not in MAX_ASA:
                continue
            for a in res:
                if a.element.name == "H":
                    continue
                atoms.append([a.pos.x, a.pos.y, a.pos.z])
                keys.append((res.seqid.num, res.name, ch.name))
    tree = cKDTree(np.array(atoms))
    hit = set()
    for p in lig_xyz:
        for j in tree.query_ball_point(p, cutoff):
            hit.add(keys[j])
    return {(n, r): c for (n, r, c) in hit}


def best_lining(st, code, rec_st, rec_chain, cutoff=5.0):
    """For the ligand copy whose lining residues map best onto the receptor chain, return (lining dict, matched keys, chain)."""
    rec_ca = chain_ca(rec_st, rec_chain)
    best = None
    for chain, num, xyz in ligand_copies(st, code):
        lin = lining_residues(st, xyz, cutoff)
        matched = [k for k in lin if k[0] in rec_ca and rec_ca[k[0]][0] == k[1]]
        score = len(matched) / max(1, len(lin))
        if best is None or (score, len(matched)) > (best[0], len(best[2])):
            best = (score, lin, matched, chain)
    return best


def local_superposition_center(ref_st, lig_code, rec_st, rec_chain, cutoff=5.0, min_pairs=8):
    """Map the reference ligand into the receptor frame by superposing the C-alpha atoms of the matched pocket-lining residues.

    Returns (ligand centroid in the receptor frame, ligand coordinates in the receptor frame, info dict) or None.
    """
    rec_ca = chain_ca(rec_st, rec_chain)
    best = None
    for chain, num, xyz in ligand_copies(ref_st, lig_code):
        lin = lining_residues(ref_st, xyz, cutoff)
        pairs = []
        for (rnum, rname), rchain in lin.items():
            if rnum in rec_ca and rec_ca[rnum][0] == rname:
                ref_ca = chain_ca(ref_st, rchain)
                if rnum in ref_ca:
                    pairs.append((ref_ca[rnum][1], rec_ca[rnum][1]))
        if len(pairs) >= min_pairs and (best is None or len(pairs) > best[0]):
            best = (len(pairs), pairs, xyz, lin, chain)
    if best is None:
        return None
    n, pairs, xyz, lin, chain = best
    P = np.array([p for p, _ in pairs])
    Q = np.array([q for _, q in pairs])
    R, t, rmsd = kabsch(P, Q)
    moved = xyz @ R.T + t
    return moved.mean(axis=0), moved, {"pairs": n, "n_lining": len(lin), "rmsd": rmsd, "ref_ligand_chain": chain}
