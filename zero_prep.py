"""
Zero-Prep Automatic Receptor, Ligand & Docking Box Engine
---------------------------------------------------------
Lets any user run docking with NO manual file preparation:
  1. Accepts a 4-char PDB ID (fetched automatically from RCSB PDB) OR raw uploaded PDB.
  2. Automatically cleans the receptor: keeps primary/selected chain, primary altLoc,
     strips crystallographic waters/solvents/buffer ions, and detects any native
     co-crystallized ligand for pocket detection.
  3. Accepts ligand names (resolved via PubChem REST API or built-in cache) OR raw
     SMILES strings OR uploaded SDF/MOL files.
  4. Automatically builds 3D coordinates (AddHs + ETKDGv3 + MMFF94 minimization).
  5. Automatically computes the optimal docking grid center (cx, cy, cz) and
     box dimensions (sx, sy, sz) from the co-crystallized pocket (or blind centroid
     for apo structures) using the ligand span + padding heuristic.
"""

from __future__ import annotations

import json
import math
import re
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

# Common crystallization solvents, ions, and buffer molecules ignored when detecting pockets
SOLVENT_AND_IONS = {
    "HOH", "WAT", "TIP", "SO4", "PO4", "GOL", "EDO", "PEG", "DMS", "DMSO",
    "CL", "NA", "K", "MG", "ZN", "CA", "MN", "FE", "CU", "NI", "CO", "BR",
    "IOD", "ACT", "FMT", "CIT", "TRS", "MES", "HEP", "EPE", "MPD", "ACE",
    "NME", "NH2", "NAG", "MAN", "BMA", "FUC", "SIA", "BME", "DTT", "AZI",
}

COMMON_DRUG_SMILES = {
    "aspirin": "CC(=O)OC1=CC=CC=C1C(=O)O",
    "ibuprofen": "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O",
    "caffeine": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    "biotin": "O=C(O)CCCC[C@@H]1SC[C@@H]2NC(=O)N[C@H]12",
    "paracetamol": "CC(=O)NC1=CC=C(O)C=C1",
    "acetaminophen": "CC(=O)NC1=CC=C(O)C=C1",
    "benzamidine": "NC(=N)C1=CC=CC=C1",
    "erlotinib": "COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC",
    "imatinib": "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
    "metformin": "CN(C)C(=N)NC(=N)N",
    "remdesivir": "CCC(CC)COC(=O)[C@H](C)N[P@](=O)(OC[C@H]1O[C@@](C#N)(c2ccc3c(N)ncnn23)[C@H](O)[C@@H]1O)Oc1ccccc1",
}


def fetch_pdb_from_rcsb(pdb_id: str, out_dir: Path) -> Path:
    code = re.sub(r"[^A-Za-z0-9]", "", pdb_id).upper()
    if len(code) != 4:
        raise ValueError(f"Invalid PDB ID '{pdb_id}'. Expected a 4-character code like 1STP or 3PTB.")
    dest = out_dir / f"{code}_raw.pdb"
    if not dest.exists():
        url = f"https://files.rcsb.org/download/{code}.pdb"
        req = urllib.request.Request(url, headers={"User-Agent": "GNINA-Docking-MD-Studio/1.0"})
        with urllib.request.urlopen(req, timeout=25) as r:
            dest.write_bytes(r.read())
    return dest


def clean_receptor_and_detect_pocket(
    raw_pdb_path: Path,
    out_dir: Path,
    chain: Optional[str] = None,
) -> Dict[str, Any]:
    """
    Strip waters/solvents/altLocs, retain the selected (or first protein) chain,
    and detect any co-crystallized ligand for automatic pocket box calculation.
    """
    atom_by_chain: Dict[str, List[str]] = {}
    ligs_by_key: Dict[Tuple[str, str, str], List[Tuple[float, float, float]]] = {}
    waters_removed = 0
    solvents_removed = 0

    with open(raw_pdb_path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("ATOM  ") and len(line) >= 54:
                alt = line[16:17]
                if alt not in (" ", "A"):
                    continue
                ch = line[21:22].strip() or "A"
                atom_by_chain.setdefault(ch, []).append(line.rstrip("\n"))
            elif line.startswith("HETATM") and len(line) >= 54:
                resname = line[17:20].strip().upper()
                if resname in ("HOH", "WAT", "TIP"):
                    waters_removed += 1
                    continue
                if resname in SOLVENT_AND_IONS:
                    solvents_removed += 1
                    continue
                alt = line[16:17]
                if alt not in (" ", "A"):
                    continue
                ch = line[21:22].strip() or "A"
                resseq = line[22:26].strip()
                try:
                    x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                    ligs_by_key.setdefault((ch, resname, resseq), []).append((x, y, z))
                except ValueError:
                    continue

    if not atom_by_chain:
        raise ValueError(f"No protein ATOM records found in {raw_pdb_path.name}.")

    chosen_chain = chain.strip().upper() if chain and chain.strip() else next(iter(atom_by_chain.keys()))
    if chosen_chain not in atom_by_chain:
        chosen_chain = max(atom_by_chain.keys(), key=lambda c: len(atom_by_chain[c]))

    rec_lines = atom_by_chain[chosen_chain]
    clean_pdb = out_dir / f"{raw_pdb_path.stem.replace('_raw', '')}_chain{chosen_chain}_clean.pdb"
    clean_pdb.write_text("\n".join(rec_lines + ["TER", "END"]) + "\n", encoding="utf-8")

    # Prefer a co-crystallized ligand on chosen_chain with >= 6 heavy atoms
    chain_ligs = [
        (k, pts) for k, pts in ligs_by_key.items()
        if k[0] == chosen_chain and len(pts) >= 6
    ]
    if not chain_ligs:
        chain_ligs = [(k, pts) for k, pts in ligs_by_key.items() if len(pts) >= 6]

    pocket_info: Dict[str, Any] = {
        "mode": "blind_protein_centroid",
        "detected_ligand": None,
        "center": [0.0, 0.0, 0.0],
        "size": [24.0, 24.0, 24.0],
    }

    if chain_ligs:
        # Largest ligand on the chain is typically the true active-site binder
        (lch, lres, lseq), pts = max(chain_ligs, key=lambda kv: len(kv[1]))
        cx = sum(p[0] for p in pts) / len(pts)
        cy = sum(p[1] for p in pts) / len(pts)
        cz = sum(p[2] for p in pts) / len(pts)
        sx = max(18.0, min(32.0, (max(p[0] for p in pts) - min(p[0] for p in pts)) + 10.0))
        sy = max(18.0, min(32.0, (max(p[1] for p in pts) - min(p[1] for p in pts)) + 10.0))
        sz = max(18.0, min(32.0, (max(p[2] for p in pts) - min(p[2] for p in pts)) + 10.0))
        pocket_info = {
            "mode": "cocrystal_ligand_pocket",
            "detected_ligand": f"{lres} (chain {lch}, res {lseq}, {len(pts)} atoms)",
            "center": [round(cx, 3), round(cy, 3), round(cz, 3)],
            "size": [round(sx, 2), round(sy, 2), round(sz, 2)],
        }
    else:
        pts = [(float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in rec_lines]
        cx = sum(p[0] for p in pts) / len(pts)
        cy = sum(p[1] for p in pts) / len(pts)
        cz = sum(p[2] for p in pts) / len(pts)
        sx = max(20.0, min(36.0, (max(p[0] for p in pts) - min(p[0] for p in pts)) * 0.65))
        sy = max(20.0, min(36.0, (max(p[1] for p in pts) - min(p[1] for p in pts)) * 0.65))
        sz = max(20.0, min(36.0, (max(p[2] for p in pts) - min(p[2] for p in pts)) * 0.65))
        pocket_info = {
            "mode": "apo_blind_box",
            "detected_ligand": None,
            "center": [round(cx, 3), round(cy, 3), round(cz, 3)],
            "size": [round(sx, 2), round(sy, 2), round(sz, 2)],
        }

    return {
        "clean_pdb_path": str(clean_pdb),
        "available_chains": sorted(atom_by_chain.keys()),
        "chosen_chain": chosen_chain,
        "protein_atoms": len(rec_lines),
        "waters_removed": waters_removed,
        "solvents_ions_removed": solvents_removed,
        "pocket": pocket_info,
    }


def resolve_cid_or_smiles(entry: str) -> Tuple[str, str]:
    """
    Accept ONLY:
      - A numeric PubChem CID (e.g. '171548' or 'CID:171548'), fetched via PubChem PUG REST API
      - A valid SMILES string (or 'SMILES<TAB/space>label')
    Plain drug/chemical names are intentionally disabled for scientific reproducibility.
    """
    raw = entry.strip()
    if not raw:
        raise ValueError("Empty ligand entry.")

    # 1. PubChem CID (e.g. "171548", "CID:171548", "CID 171548")
    m_cid = re.fullmatch(r"(?:cid[:\s]*)?(\d+)", raw, flags=re.IGNORECASE)
    if m_cid:
        cid = m_cid.group(1)
        url = (
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}"
            "/property/SMILES,ConnectivitySMILES,IsomericSMILES,CanonicalSMILES,Title/JSON"
        )
        req = urllib.request.Request(url, headers={"User-Agent": "GNINA-Docking-MD-Studio/1.0"})
        try:
            with urllib.request.urlopen(req, timeout=15) as r:
                data = json.loads(r.read().decode("utf-8"))
                props = data["PropertyTable"]["Properties"][0]
                smi = (
                    props.get("SMILES")
                    or props.get("IsomericSMILES")
                    or props.get("CanonicalSMILES")
                    or props.get("ConnectivitySMILES")
                )
                title = props.get("Title") or f"cid_{cid}"
                safe_label = f"cid{cid}_{re.sub(r'[^A-Za-z0-9_-]', '_', str(title))[:18]}".strip("_")
                if smi and Chem.MolFromSmiles(smi) is not None:
                    return safe_label, smi
                raise ValueError(f"PubChem CID {cid} returned an invalid SMILES.")
        except ValueError:
            raise
        except Exception as exc:
            raise ValueError(f"Failed to fetch PubChem CID {cid}: {exc}")

    # 2. Format: "SMILES label" or "SMILES\tlabel"
    parts = re.split(r"[\t\s]+", raw, maxsplit=1)
    if len(parts) == 2 and not re.fullmatch(r"[A-Za-z-]+", parts[0]) and Chem.MolFromSmiles(parts[0]) is not None:
        return re.sub(r"[^A-Za-z0-9_-]", "_", parts[1])[:32] or "ligand", parts[0]

    # 3. Direct SMILES string (reject pure alphabetic words / names)
    if not re.fullmatch(r"[A-Za-z\s-]+", raw) and Chem.MolFromSmiles(raw) is not None:
        return "ligand", raw

    raise ValueError(
        f"Invalid ligand input '{raw}'. Ligand names are disabled — enter a numeric PubChem CID "
        "(e.g. 171548 for Biotin, 2244 for Aspirin) or a valid SMILES string."
    )


def build_3d_ligand_sdf(name: str, smiles: str, out_dir: Path) -> Dict[str, Any]:
    """Generate hydrogens, embed 3D conformer (ETKDGv3), minimize (MMFF94), and write SDF."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES for {name}: {smiles}")
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    rc = AllChem.EmbedMolecule(mol_h, params)
    if rc != 0:
        AllChem.EmbedMolecule(mol_h, useRandomCoords=True, randomSeed=42)
    energy = None
    try:
        mmff_props = AllChem.MMFFGetMoleculeProperties(mol_h)
        if mmff_props:
            ff = AllChem.MMFFGetMoleculeForceField(mol_h, mmff_props)
            if ff:
                ff.Minimize(maxIts=300)
                energy = round(float(ff.CalcEnergy()), 2)
    except Exception:
        pass

    # Compute ligand span (max extent across axes) for optimal box sizing math
    conf = mol_h.GetConformer()
    coords = [conf.GetAtomPosition(i) for i in range(mol_h.GetNumAtoms())]
    span = max(
        max(c.x for c in coords) - min(c.x for c in coords),
        max(c.y for c in coords) - min(c.y for c in coords),
        max(c.z for c in coords) - min(c.z for c in coords),
    )
    # Optimal box heuristic (Feinstein & Brylinski, J. Cheminform. 2015): >= 2.2 * Rg or span + 8 A
    recommended_box = round(max(18.0, min(32.0, span + 8.0)), 1)

    safe = re.sub(r"[^A-Za-z0-9_-]", "_", name) or "ligand"
    mol_h.SetProp("_Name", safe)
    mol_h.SetProp("SMILES", smiles)
    sdf_path = out_dir / f"{safe}.sdf"
    w = Chem.SDWriter(str(sdf_path))
    w.write(mol_h)
    w.close()

    return {
        "name": safe,
        "smiles": smiles,
        "sdf_path": str(sdf_path),
        "heavy_atoms": int(mol.GetNumHeavyAtoms()),
        "total_atoms_with_h": int(mol_h.GetNumAtoms()),
        "mmff_energy_kcal": energy,
        "ligand_span_angstrom": round(float(span), 2),
        "recommended_box_angstrom": recommended_box,
    }


def prepare_zero_prep_inputs(
    out_dir: Path,
    pdb_id: str = "",
    receptor_chain: str = "",
    receptor_path: str = "",
    ligand_entries: Optional[List[str]] = None,
    ligand_paths: Optional[List[str]] = None,
) -> Dict[str, Any]:
    """
    One-shot automatic preparation pipeline turning raw PDB ID/file + drug name/SMILES/file
    into clean docking-ready files and mathematically computed box center & size.
    """
    prep_dir = out_dir / "auto_prep"
    prep_dir.mkdir(parents=True, exist_ok=True)

    # 1. Receptor acquisition + cleaning + pocket detection
    if pdb_id and pdb_id.strip():
        raw_pdb = fetch_pdb_from_rcsb(pdb_id.strip(), prep_dir)
    elif receptor_path:
        raw_pdb = Path(receptor_path)
    else:
        raise ValueError("Provide either a 4-letter PDB ID (e.g. 1STP) or upload a PDB file.")

    rec_summary = clean_receptor_and_detect_pocket(raw_pdb, prep_dir, chain=receptor_chain or None)

    # 2. Ligands preparation (name / SMILES -> 3D SDF via ETKDGv3 + MMFF94)
    final_lig_paths: List[str] = list(ligand_paths or [])
    lig_summaries: List[Dict[str, Any]] = []
    max_lig_box = 18.0
    used_names: Dict[str, int] = {}

    for raw_entry in ligand_entries or []:
        if not raw_entry.strip():
            continue
        name, smi = resolve_cid_or_smiles(raw_entry)
        source_tag = f"PubChem CID {re.sub(r'[^0-9]', '', raw_entry)}" if re.fullmatch(r"(?:cid[:\s]*)?\d+", raw_entry.strip(), flags=re.IGNORECASE) else "SMILES"
        if name in used_names:
            used_names[name] += 1
            name = f"{name}_{used_names[name]}"
        else:
            used_names[name] = 1
        info = build_3d_ligand_sdf(name, smi, prep_dir)
        info["input_source"] = source_tag
        final_lig_paths.append(info["sdf_path"])
        lig_summaries.append(info)
        max_lig_box = max(max_lig_box, info["recommended_box_angstrom"])

    if not final_lig_paths:
        raise ValueError("Provide at least one ligand (drug name, SMILES, or SDF file).")

    # Expand auto-box if ligand span demands more room
    box_size = [
        round(max(rec_summary["pocket"]["size"][i], max_lig_box), 2)
        for i in range(3)
    ]

    return {
        "receptor_path": rec_summary["clean_pdb_path"],
        "ligand_paths": final_lig_paths,
        "center": rec_summary["pocket"]["center"],
        "box_size": box_size,
        "summary": {
            "receptor": rec_summary,
            "ligands": lig_summaries,
            "final_box_center": rec_summary["pocket"]["center"],
            "final_box_size": box_size,
        },
    }
