"""Map target genes to approved / clinical-stage inhibitors.

Primary source: public ChEMBL REST API (mechanism endpoint, action_type = INHIBITOR, molecule max_phase).
Fallback (used when the ChEMBL service is unavailable): Open Targets Platform public GraphQL API, whose
drug-target mechanism-of-action records are derived from ChEMBL.  The source actually used is recorded
for every row.  Only public gene symbols / Ensembl ids / UniProt accessions are sent, with a generic
User-Agent.  No credentials.
"""
from __future__ import annotations

import json
import time

import requests

HEADERS = {"User-Agent": "generic-client", "Accept": "application/json"}
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
OT = "https://api.platform.opentargets.org/api/v4/graphql"

OT_STAGE = {"APPROVAL": 4, "PHASE_4": 4, "WITHDRAWAL": 4, "PHASE_3": 3, "PHASE_2_3": 3, "PHASE_2": 2,
            "PHASE_1_2": 2, "PHASE_1": 1, "EARLY_PHASE_1": 1, "PRECLINICAL": 0, "UNKNOWN": 0, "IND": 0}


class Unavailable(Exception):
    pass


def _get(url, params=None, timeout=30, tries=2):
    last = None
    for i in range(tries):
        try:
            r = requests.get(url, params=params, headers=HEADERS, timeout=timeout)
            if r.status_code == 200:
                return r.json()
            last = f"HTTP {r.status_code}"
        except Exception as e:      # noqa: BLE001
            last = repr(e)
        time.sleep(2)
    raise Unavailable(last)


def chembl_status():
    try:
        _get(f"{CHEMBL}/molecule/CHEMBL25.json", timeout=60, tries=3)
        return True
    except Unavailable:
        return False


_UNIPROT_MAP = None


def _uniprot_map():
    """UniProt accession -> ChEMBL single-protein target ids, from the public chembl_uniprot_mapping.txt
    (ChEMBL release file; avoids the slow/unstable target endpoint)."""
    global _UNIPROT_MAP
    if _UNIPROT_MAP is None:
        import os
        _UNIPROT_MAP = {}
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "chembl_37", "chembl_uniprot_mapping.txt")
        if os.path.exists(path):
            with open(path, encoding="utf-8") as f:
                for line in f:
                    if line.startswith("#"):
                        continue
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) >= 4 and parts[3] == "SINGLE PROTEIN":
                        _UNIPROT_MAP.setdefault(parts[0], []).append(parts[1])
    return _UNIPROT_MAP


def chembl_inhibitors(symbol, uniprot):
    """Return list of dict(name, id, max_phase, mechanism, target_chembl_id) or raise Unavailable."""
    out = []
    accs = [a for a in (uniprot or "").split(";") if a]
    target_ids = []
    m = _uniprot_map()
    for acc in accs[:2]:
        if acc in m:
            target_ids.extend(m[acc])
        elif not m:
            d = _get(f"{CHEMBL}/target.json", params={"target_components__accession": acc, "limit": 10})
            for t in d.get("targets", []):
                if t.get("target_type") == "SINGLE PROTEIN" and t.get("organism") == "Homo sapiens":
                    target_ids.append(t["target_chembl_id"])
    seen = set()
    for tid in dict.fromkeys(target_ids):
        d = _get(f"{CHEMBL}/mechanism.json", params={"target_chembl_id": tid, "action_type": "INHIBITOR", "limit": 200}, timeout=25, tries=1)
        mols = {}
        for mm in d.get("mechanisms", []):
            if mm.get("molecule_chembl_id"):
                mols[mm["molecule_chembl_id"]] = mm.get("mechanism_of_action", "")
        ids = list(mols)
        for i in range(0, len(ids), 50):
            chunk = ids[i:i + 50]
            dm = _get(f"{CHEMBL}/molecule.json", params={"molecule_chembl_id__in": ",".join(chunk), "limit": 100}, timeout=25, tries=2)
            for mol in dm.get("molecules", []):
                cid = mol["molecule_chembl_id"]
                if cid in seen:
                    continue
                seen.add(cid)
                mp = mol.get("max_phase")
                try:
                    mp = float(mp) if mp is not None else 0.0
                except Exception:   # noqa: BLE001
                    mp = 0.0
                out.append(dict(name=mol.get("pref_name") or cid, id=cid, max_phase=mp, mechanism=mols.get(cid, ""),
                                target_chembl_id=tid, source="ChEMBL REST (mechanism endpoint, action_type=INHIBITOR; max_phase from molecule endpoint)"))
    return out


def ot_inhibitors(symbol, ensembl):
    q = """query T($id:String!){ target(ensemblId:$id){ approvedSymbol
      drugAndClinicalCandidates { count rows { maxClinicalStage drug { id name drugType maximumClinicalStage
        mechanismsOfAction { rows { mechanismOfAction actionType targets { approvedSymbol } } } } } } } }"""
    last = None
    d = None
    for _ in range(3):
        try:
            r = requests.post(OT, json={"query": q, "variables": {"id": ensembl}}, headers=HEADERS, timeout=45)
            if r.status_code == 200:
                d = r.json()
                break
            last = f"HTTP {r.status_code}"
        except Exception as e:  # noqa: BLE001
            last = repr(e)
        time.sleep(2)
    if d is None:
        raise Unavailable(last)
    t = (d.get("data") or {}).get("target")
    if not t:
        return []
    out = []
    for row in (t.get("drugAndClinicalCandidates") or {}).get("rows", []) or []:
        drug = row.get("drug") or {}
        moas = ((drug.get("mechanismsOfAction") or {}).get("rows")) or []
        mech = [m for m in moas if m.get("actionType") == "INHIBITOR"
                and symbol in [x.get("approvedSymbol") for x in (m.get("targets") or [])]]
        if not mech:
            continue
        stage = row.get("maxClinicalStage") or drug.get("maximumClinicalStage") or "UNKNOWN"
        out.append(dict(name=drug.get("name") or drug.get("id"), id=drug.get("id"), max_phase=float(OT_STAGE.get(stage, 0)),
                        mechanism=mech[0].get("mechanismOfAction", ""), target_chembl_id="",
                        stage_label=stage,
                        source="Open Targets Platform 26.09 drugAndClinicalCandidates (ChEMBL-derived mechanism of action; ChEMBL REST unavailable)"))
    return out
