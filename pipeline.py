"""
GNINA-to-MD Integrated Pipeline
================================
Automates:
  1. Standard GNINA multi-run docking protocol generation & execution
     (supports native `gnina`, WSL `gnina`, or local AutoDock Vina v1.2+ fallback)
  2. Best pose/complex selection and clean PDB/SDF merging
  3. Local RDKit drug-likeness & ADMET pre-screen + ADMETlab 3.0 & BioSig Deep-PK
     batch exports (and CSV import hook for live web-server predictions)
  4. CHARMM-GUI Solution Builder configuration, checklist, and starter GROMACS MDPs
  5. Fast dummy model generator for end-to-end validation

Note on scientific honesty:
  - When `gnina` is NOT installed locally, docking runs through AutoDock Vina (real
    3D pose sampling & kcal/mol energy scoring). CNNscore / CNNaffinity / CNN_VS are
    reported as None (not fabricated) and a ready-to-run `gnina_protocol.sh` script is
    generated for Linux/WSL/Docker execution with true GNINA CNN scoring.
"""

from __future__ import annotations

import csv
import datetime as dt
import html
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, FilterCatalog, Lipinski, QED, rdMolDescriptors

BASE_DIR = Path(__file__).resolve().parent
DUMMY_DIR = BASE_DIR / "dummy_data"
OUTPUTS_DIR = BASE_DIR / "outputs"
REFERENCES_PATH = BASE_DIR / "references.json"


# ---------------------------------------------------------------------------
# Configuration Dataclasses (with sensible standard defaults)
# ---------------------------------------------------------------------------

@dataclass
class DockingConfig:
    receptor_path: str = ""
    ligand_paths: List[str] = field(default_factory=list)
    exhaustiveness: int = 8
    num_runs: int = 3
    num_modes: int = 9
    center_x: float = 0.0
    center_y: float = 0.0
    center_z: float = 0.0
    size_x: float = 20.0
    size_y: float = 20.0
    size_z: float = 20.0
    use_autobox: bool = False
    autobox_ligand: str = ""
    autobox_add: float = 4.0
    cnn_scoring: str = "rescore"          # none | rescore | refinement | all
    cnn_model: str = "crossdock_default2018"
    base_seed: int = 42
    engine: str = "auto"                  # auto | gnina | wsl_gnina | vina | script_only
    cpu: int = 4
    energy_range: float = 3.0


@dataclass
class CharmmGuiConfig:
    module: str = "Solution Builder"
    protein_force_field: str = "CHARMM36m"
    ligand_force_field: str = "CGenFF"
    water_model: str = "TIP3P"
    box_shape: str = "Rectangular"
    edge_distance_angstrom: float = 10.0
    ion_type: str = "KCl"
    ion_concentration_m: float = 0.15
    ion_placement: str = "Monte-Carlo"
    system_ph: float = 7.4
    md_engines: List[str] = field(default_factory=lambda: ["GROMACS"])
    temperature_k: float = 303.15
    equilibration_ensemble: str = "NVT -> NPT"
    hmr_enabled: bool = False
    production_ns: float = 100.0
    generate_starter_mdp: bool = True


@dataclass
class AdmetConfig:
    include_admetlab3: bool = True
    include_deeppk: bool = True
    include_pkcsm: bool = True
    run_local_rdkit: bool = True
    external_csv_path: str = ""


DEFAULT_DOCKING_INFO: Dict[str, Any] = {
    "exhaustiveness": {"default": 8, "range": "1–64 (standard: 8; thorough: 16–32)"},
    "num_runs": {"default": 3, "range": "1–10 independent random seeds"},
    "num_modes": {"default": 9, "range": "1–20 binding modes per run"},
    "box_size": {"default": "20 × 20 × 20 Å", "range": "15–30 Å (or autobox + 4 Å)"},
    "grid_center": {"default": "0.0, 0.0, 0.0 Å (auto-computed if blank)", "range": "Pocket centroid (x, y, z)"},
    "cnn_scoring": {"default": "rescore", "options": ["rescore", "refinement", "all", "none"]},
    "cnn_model": {"default": "crossdock_default2018", "options": ["crossdock_default2018", "dense", "default2017", "redock_default2018"]},
}

DEFAULT_CHARMM_OPTIONS: Dict[str, Any] = {
    "module": ["Solution Builder", "Membrane Builder", "Multicomponent Assembler"],
    "protein_force_field": ["CHARMM36m", "CHARMM36", "AMBER ff19SB"],
    "ligand_force_field": ["CGenFF", "GAFF2", "OpenFF 2.1.0"],
    "water_model": ["TIP3P", "OPC", "SPC/E"],
    "box_shape": ["Rectangular", "Octahedral"],
    "ion_type": ["KCl", "NaCl", "CaCl2", "MgCl2"],
    "ion_placement": ["Monte-Carlo", "Distance"],
    "md_engines": ["GROMACS", "AMBER", "NAMD", "OpenMM", "CHARMM"],
    "equilibration_ensemble": ["NVT -> NPT", "NPT only"],
}


def load_references() -> List[Dict[str, Any]]:
    if REFERENCES_PATH.exists():
        return json.loads(REFERENCES_PATH.read_text(encoding="utf-8"))
    return []


def detect_tools() -> Dict[str, Optional[str]]:
    """Detect installed docking & chemistry binaries."""
    gnina_path = shutil.which("gnina")
    vina_path = shutil.which("vina")
    obabel_path = shutil.which("obabel")
    wsl_path = shutil.which("wsl")

    if not vina_path:
        cand = Path.home() / ".local" / "bin" / "vina.exe"
        if cand.exists():
            vina_path = str(cand)

    if not obabel_path:
        for cand in [
            Path(r"C:\Program Files\OpenBabel-2.4.1\obabel.exe"),
            Path(r"C:\Program Files\OpenBabel-3.1.1\obabel.exe"),
        ]:
            if cand.exists():
                obabel_path = str(cand)
                break

    wsl_gnina = None
    if wsl_path and not gnina_path:
        try:
            proc = subprocess.run(
                [wsl_path, "which", "gnina"],
                capture_output=True, text=True, timeout=4, check=False
            )
            if proc.returncode == 0 and proc.stdout.strip():
                wsl_gnina = proc.stdout.strip()
        except Exception:
            wsl_gnina = None

    return {
        "gnina": gnina_path,
        "wsl_gnina": wsl_gnina,
        "vina": vina_path,
        "obabel": obabel_path,
        "wsl": wsl_path,
    }


def resolve_engine(requested: str, tools: Dict[str, Optional[str]]) -> str:
    if requested == "script_only":
        return "script_only"
    if requested == "gnina" and tools.get("gnina"):
        return "gnina"
    if requested == "wsl_gnina" and tools.get("wsl_gnina"):
        return "wsl_gnina"
    if requested == "vina" and tools.get("vina"):
        return "vina"
    # Auto selection
    if tools.get("gnina"):
        return "gnina"
    if tools.get("wsl_gnina"):
        return "wsl_gnina"
    if tools.get("vina"):
        return "vina"
    return "script_only"


# ---------------------------------------------------------------------------
# Dummy Model Builder (real compact receptor pocket + 3 drug molecules)
# ---------------------------------------------------------------------------

def _ideal_alpha_helix_coords(n_res: int = 12) -> List[Tuple[str, float, float, float, str]]:
    """Generate a clean, compact hydrophobic/polar dummy alpha-helix pocket PDB."""
    seq = [
        ("ALA", "CB"), ("LEU", "CB"), ("PHE", "CB"), ("HIS", "CB"),
        ("SER", "CB"), ("VAL", "CB"), ("TRP", "CB"), ("ASP", "CB"),
        ("TYR", "CB"), ("GLN", "CB"), ("ILE", "CB"), ("GLU", "CB"),
    ][:n_res]
    atoms: List[Tuple[str, float, float, float, str]] = []
    # Two short antiparallel-ish helix segments forming a shallow open cleft
    for idx, (resname, _) in enumerate(seq):
        seg = 0 if idx < 6 else 1
        local_i = idx if seg == 0 else idx - 6
        angle = math.radians(local_i * 100.0)
        radius = 2.3
        y_off = -5.5 if seg == 0 else 5.5
        z_base = local_i * 1.5 - 3.75
        if seg == 1:
            z_base = -z_base
        ca_x = radius * math.cos(angle)
        ca_y = y_off + radius * math.sin(angle)
        ca_z = z_base
        # N, CA, C, O, CB approximations
        atoms.append(("N",  ca_x - 1.2, ca_y - 0.5, ca_z - 0.4, f"{resname}:{idx+1}"))
        atoms.append(("CA", ca_x,       ca_y,       ca_z,       f"{resname}:{idx+1}"))
        atoms.append(("C",  ca_x + 1.2, ca_y + 0.4, ca_z + 0.5, f"{resname}:{idx+1}"))
        atoms.append(("O",  ca_x + 1.7, ca_y + 1.3, ca_z + 1.1, f"{resname}:{idx+1}"))
        if resname != "GLY":
            # Point side-chain stubs inward toward cleft (y=0) for realistic pocket walls
            dir_y = -1.0 if y_off > 0 else 1.0
            atoms.append(("CB", ca_x * 0.6, ca_y + dir_y * 1.5, ca_z, f"{resname}:{idx+1}"))
    return atoms


def build_dummy_model(target_dir: Optional[Path] = None) -> Dict[str, Any]:
    """Create a tiny, fast, chemically valid dummy docking system."""
    out_dir = Path(target_dir) if target_dir else DUMMY_DIR
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Receptor PDB (12-residue two-helix cleft around origin 0,0,0)
    receptor_path = out_dir / "dummy_pocket.pdb"
    atoms = _ideal_alpha_helix_coords(12)
    lines = ["HEADER    DUMMY PEPTIDE BINDING POCKET FOR FAST PIPELINE TEST"]
    atom_serial = 1
    for atom_name, x, y, z, res_tag in atoms:
        resname, resnum = res_tag.split(":")
        elem = atom_name[0]
        chain = "A" if int(resnum) <= 6 else "B"
        lines.append(
            f"ATOM  {atom_serial:5d}  {atom_name:<3s} {resname:>3s} {chain}{int(resnum):4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           {elem:>2s}"
        )
        atom_serial += 1
    lines.append("TER")
    lines.append("END")
    receptor_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # 2. Three small real drug ligands built in 3D with RDKit MMFF optimization
    ligands_spec = [
        ("aspirin", "CC(=O)OC1=CC=CC=C1C(=O)O"),
        ("ibuprofen", "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O"),
        ("caffeine", "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"),
    ]
    ligand_paths: List[str] = []
    for name, smi in ligands_spec:
        mol = Chem.MolFromSmiles(smi)
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
        try:
            AllChem.MMFFOptimizeMolecule(mol, maxIters=200)
        except Exception:
            pass
        mol.SetProp("_Name", name)
        mol.SetProp("SMILES", smi)
        sdf_path = out_dir / f"{name}.sdf"
        writer = Chem.SDWriter(str(sdf_path))
        writer.write(mol)
        writer.close()
        ligand_paths.append(str(sdf_path))

    # Pocket centroid
    cx, cy, cz = compute_pdb_centroid(str(receptor_path))

    return {
        "receptor_path": str(receptor_path),
        "ligand_paths": ligand_paths,
        "recommended_center": [round(cx, 3), round(cy, 3), round(cz, 3)],
        "recommended_box": [18.0, 18.0, 18.0],
        "ligands": [{"name": n, "smiles": s} for n, s in ligands_spec],
    }


def compute_pdb_centroid(pdb_path: str) -> Tuple[float, float, float]:
    xs, ys, zs = [], [], []
    with open(pdb_path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 54:
                try:
                    xs.append(float(line[30:38]))
                    ys.append(float(line[38:46]))
                    zs.append(float(line[46:54]))
                except ValueError:
                    continue
    if not xs:
        return (0.0, 0.0, 0.0)
    return (sum(xs) / len(xs), sum(ys) / len(ys), sum(zs) / len(zs))


# ---------------------------------------------------------------------------
# Standard GNINA Protocol Script Generator
# ---------------------------------------------------------------------------

def generate_gnina_protocol_script(cfg: DockingConfig) -> str:
    """Return a clean, reproducible bash script following the standard GNINA protocol."""
    rec = Path(cfg.receptor_path).name if cfg.receptor_path else "receptor.pdb"
    lines = [
        "#!/usr/bin/env bash",
        "# =============================================================================",
        "# Standard GNINA Multi-Run Molecular Docking Protocol",
        "# References: McNutt et al., J. Cheminform. 13, 43 (2021) [DOI: 10.1186/s13321-021-00522-2]",
        "#             McNutt et al., J. Cheminform. 17, 28 (2025) [DOI: 10.1186/s13321-025-00973-x]",
        "# =============================================================================",
        "set -euo pipefail",
        "",
        f'RECEPTOR="{rec}"',
        f"EXHAUSTIVENESS={cfg.exhaustiveness}",
        f"NUM_MODES={cfg.num_modes}",
        f"NUM_RUNS={cfg.num_runs}",
        f'CNN_SCORING="{cfg.cnn_scoring}"',
        f'CNN_MODEL="{cfg.cnn_model}"',
        f"BASE_SEED={cfg.base_seed}",
        f"CPU={cfg.cpu}",
        'OUT_DIR="gnina_runs"',
        'mkdir -p "${OUT_DIR}"',
        "",
    ]
    if cfg.use_autobox and cfg.autobox_ligand:
        autobox_name = Path(cfg.autobox_ligand).name
        box_args = f'--autobox_ligand "{autobox_name}" --autobox_add {cfg.autobox_add}'
    else:
        box_args = (
            f"--center_x {cfg.center_x:.3f} --center_y {cfg.center_y:.3f} --center_z {cfg.center_z:.3f} "
            f"--size_x {cfg.size_x:.2f} --size_y {cfg.size_y:.2f} --size_z {cfg.size_z:.2f}"
        )

    lig_names = [Path(p).name for p in cfg.ligand_paths] or ["ligand.sdf"]
    lig_array = " ".join(f'"{n}"' for n in lig_names)
    lines.extend([
        f"LIGANDS=({lig_array})",
        "",
        'for LIG in "${LIGANDS[@]}"; do',
        '  LIG_STEM="$(basename "${LIG}" .sdf)"',
        '  for RUN in $(seq 1 "${NUM_RUNS}"); do',
        "    SEED=$((BASE_SEED + RUN - 1))",
        '    OUT_SDF="${OUT_DIR}/${LIG_STEM}_run${RUN}.sdf"',
        '    OUT_LOG="${OUT_DIR}/${LIG_STEM}_run${RUN}.log"',
        '    echo "[GNINA] Docking ${LIG_STEM} (run ${RUN}/${NUM_RUNS}, seed=${SEED})..."',
        '    gnina -r "${RECEPTOR}" -l "${LIG}" \\',
        f"      {box_args} \\",
        '      --exhaustiveness "${EXHAUSTIVENESS}" \\',
        '      --num_modes "${NUM_MODES}" \\',
        '      --cnn_scoring "${CNN_SCORING}" \\',
        '      --cnn "${CNN_MODEL}" \\',
        '      --cpu "${CPU}" \\',
        '      --seed "${SEED}" \\',
        '      -o "${OUT_SDF}" \\',
        '      --log "${OUT_LOG}"',
        "  done",
        "done",
        "",
        'echo "[DONE] Rank poses by CNN_VS = CNNscore * CNNaffinity (fallback: minimizedAffinity kcal/mol)."',
    ])
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Docking Execution & Parsing
# ---------------------------------------------------------------------------

def _run_cmd(cmd: List[str], timeout: int = 300) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, check=False)


def _convert_receptor_to_pdbqt(receptor_pdb: str, out_pdbqt: str, obabel_path: str) -> None:
    cmd = [obabel_path, "-ipdb", receptor_pdb, "-opdbqt", "-O", out_pdbqt, "-xr", "-xh"]
    proc = _run_cmd(cmd, timeout=60)
    if proc.returncode != 0 or not Path(out_pdbqt).exists():
        # Retry without -xh if needed
        cmd2 = [obabel_path, "-ipdb", receptor_pdb, "-opdbqt", "-O", out_pdbqt, "-xr"]
        proc2 = _run_cmd(cmd2, timeout=60)
        if proc2.returncode != 0 or not Path(out_pdbqt).exists():
            raise RuntimeError(f"OpenBabel receptor conversion failed: {proc2.stderr or proc.stderr}")


def _convert_ligand_to_pdbqt(ligand_sdf: str, out_pdbqt: str, obabel_path: str) -> None:
    cmd = [obabel_path, "-isdf", ligand_sdf, "-opdbqt", "-O", out_pdbqt, "-xh"]
    proc = _run_cmd(cmd, timeout=60)
    if proc.returncode != 0 or not Path(out_pdbqt).exists():
        raise RuntimeError(f"OpenBabel ligand conversion failed for {ligand_sdf}: {proc.stderr}")


def _parse_vina_pdbqt_poses(pdbqt_path: str) -> List[Dict[str, Any]]:
    """Parse models and REMARK VINA RESULT energies from a docked PDBQT file."""
    text = Path(pdbqt_path).read_text(encoding="utf-8", errors="ignore")
    blocks = re.split(r"(?=^MODEL\s+\d+)", text, flags=re.MULTILINE)
    poses: List[Dict[str, Any]] = []
    for blk in blocks:
        if "ATOM" not in blk and "HETATM" not in blk:
            continue
        m_mode = re.search(r"^MODEL\s+(\d+)", blk, flags=re.MULTILINE)
        mode_num = int(m_mode.group(1)) if m_mode else len(poses) + 1
        m_vina = re.search(
            r"REMARK\s+VINA\s+RESULT:\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)",
            blk
        )
        affinity = float(m_vina.group(1)) if m_vina else None
        rmsd_lb = float(m_vina.group(2)) if m_vina else None
        rmsd_ub = float(m_vina.group(3)) if m_vina else None
        poses.append({
            "mode": mode_num,
            "affinity_kcal": affinity,
            "rmsd_lb": rmsd_lb,
            "rmsd_ub": rmsd_ub,
            "cnn_score": None,
            "cnn_affinity": None,
            "cnn_vs": None,
            "pdbqt_block": blk.strip() + "\n",
        })
    return poses


def _parse_gnina_sdf_poses(sdf_path: str) -> List[Dict[str, Any]]:
    suppl = Chem.SDMolSupplier(sdf_path, removeHs=False, sanitize=False)
    poses: List[Dict[str, Any]] = []
    for idx, mol in enumerate(suppl, start=1):
        if mol is None:
            continue
        props = mol.GetPropsAsDict()
        aff = props.get("minimizedAffinity")
        cnn_score = props.get("CNNscore")
        cnn_aff = props.get("CNNaffinity")
        cnn_vs = props.get("CNN_VS")
        if cnn_vs is None and cnn_score is not None and cnn_aff is not None:
            cnn_vs = float(cnn_score) * float(cnn_aff)
        poses.append({
            "mode": idx,
            "affinity_kcal": float(aff) if aff is not None else None,
            "rmsd_lb": None,
            "rmsd_ub": None,
            "cnn_score": float(cnn_score) if cnn_score is not None else None,
            "cnn_affinity": float(cnn_aff) if cnn_aff is not None else None,
            "cnn_vs": float(cnn_vs) if cnn_vs is not None else None,
            "mol": mol,
        })
    return poses


def _load_ligand_smiles(ligand_path: str) -> Tuple[str, str]:
    p = Path(ligand_path)
    name = p.stem
    if p.suffix.lower() in (".sdf", ".mol"):
        suppl = Chem.SDMolSupplier(str(p), removeHs=True)
        for mol in suppl:
            if mol is not None:
                if mol.HasProp("_Name") and mol.GetProp("_Name").strip():
                    name = mol.GetProp("_Name").strip()
                smi = Chem.MolToSmiles(mol, isomericSmiles=True)
                return name, smi
    raise ValueError(f"Could not read molecule from {ligand_path}")


def _pdbqt_block_to_pdb_hetatm(pdbqt_block: str, resname: str = "LIG", chain: str = "L") -> str:
    """Convert a single PDBQT ligand pose block cleanly into PDB HETATM lines."""
    lines: List[str] = []
    serial = 1
    for line in pdbqt_block.splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 54:
            atom_name = line[12:16].strip()
            x = line[30:38]
            y = line[38:46]
            z = line[46:54]
            # Infer element cleanly from PDBQT atom type or atom name
            parts = line.split()
            ad_type = parts[-1] if parts else ""
            elem = re.sub(r"[^A-Za-z]", "", ad_type)[:2].upper()
            if elem in ("OA", "OS", "OW"):
                elem = "O"
            elif elem in ("NA", "NS"):
                elem = "N"
            elif elem in ("SA",):
                elem = "S"
            elif elem in ("HD", "HS"):
                elem = "H"
            elif elem in ("A",):
                elem = "C"
            if not elem or len(elem) > 2:
                elem = re.sub(r"[^A-Za-z]", "", atom_name)[:1].upper() or "C"
            elem = elem.capitalize() if len(elem) == 2 else elem
            lines.append(
                f"HETATM{serial:5d} {atom_name:<4s} {resname:>3s} {chain:1s}   1    "
                f"{x}{y}{z}  1.00  0.00           {elem:>2s}"
            )
            serial += 1
    lines.append("TER")
    return "\n".join(lines) + "\n"


def _merge_receptor_and_ligand_pdb(receptor_pdb: str, ligand_pdb_text: str, out_complex_pdb: str) -> None:
    rec_lines: List[str] = []
    with open(receptor_pdb, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("ATOM  ", "TER", "HETATM")):
                rec_lines.append(line.rstrip("\n"))
    if rec_lines and not rec_lines[-1].startswith("TER"):
        rec_lines.append("TER")
    lig_lines = [l for l in ligand_pdb_text.splitlines() if l.startswith(("HETATM", "ATOM  ", "TER"))]
    merged = rec_lines + lig_lines + ["END"]
    Path(out_complex_pdb).write_text("\n".join(merged) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
# Local RDKit ADMET & Drug-Feasibility Scoring + Web-Server Exports
# ---------------------------------------------------------------------------

def _make_filter_catalog(kind: str):
    params = FilterCatalog.FilterCatalogParams()
    if kind == "PAINS":
        params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    elif kind == "BRENK":
        params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    return FilterCatalog.FilterCatalog(params)


_PAINS_CAT = _make_filter_catalog("PAINS")
_BRENK_CAT = _make_filter_catalog("BRENK")


def compute_local_admet(name: str, smiles: str, best_affinity_kcal: Optional[float] = None,
                        best_cnn_vs: Optional[float] = None) -> Dict[str, Any]:
    """Compute transparent RDKit physicochemical, drug-likeness, and structural-alert metrics."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"name": name, "smiles": smiles, "error": "Invalid SMILES"}

    mw = float(Descriptors.MolWt(mol))
    logp = float(Crippen.MolLogP(mol))
    hbd = int(Lipinski.NumHDonors(mol))
    hba = int(Lipinski.NumHAcceptors(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    rot_bonds = int(Lipinski.NumRotatableBonds(mol))
    arom_rings = int(rdMolDescriptors.CalcNumAromaticRings(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    heavy_atoms = int(mol.GetNumHeavyAtoms())
    qed_score = float(QED.qed(mol))

    # Lipinski Rule of Five
    ro5_violations = sum([mw > 500.0, logp > 5.0, hbd > 5, hba > 10])
    ro5_pass = ro5_violations <= 1

    # Veber oral bioavailability rules
    veber_pass = (rot_bonds <= 10) and (tpsa <= 140.0)

    # Egan absorption rule
    egan_pass = (logp <= 5.88) and (tpsa <= 131.6)

    # Lead-likeness (Teague/Oprea)
    lead_like = (250.0 <= mw <= 350.0) and (logp <= 3.5) and (rot_bonds <= 7)

    # Approximate BBB passive permeation window (rough physicochemical heuristic)
    bbb_likely = (tpsa <= 90.0) and (1.0 <= logp <= 4.0) and (mw <= 450.0) and (hbd <= 3)

    # Structural alerts
    pains_matches = [m.GetDescription() for m in _PAINS_CAT.GetMatches(mol)]
    brenk_matches = [m.GetDescription() for m in _BRENK_CAT.GetMatches(mol)]

    # Drug feasibility classification (transparent point rubric)
    flags: List[str] = []
    strengths: List[str] = []
    score = 0

    if ro5_pass:
        score += 2
        strengths.append(f"Lipinski Ro5 pass ({ro5_violations} violation(s))")
    else:
        flags.append(f"Lipinski Ro5 violated ({ro5_violations} violations)")

    if veber_pass:
        score += 1
        strengths.append("Veber oral bioavailability pass")
    else:
        flags.append(f"Veber concern (TPSA={tpsa:.1f}, RotB={rot_bonds})")

    if egan_pass:
        score += 1
        strengths.append("Egan passive absorption pass")
    else:
        flags.append("Outside Egan absorption ellipse")

    if qed_score >= 0.65:
        score += 2
        strengths.append(f"Strong QED drug-likeness ({qed_score:.2f})")
    elif qed_score >= 0.45:
        score += 1
        strengths.append(f"Acceptable QED ({qed_score:.2f})")
    else:
        flags.append(f"Low QED ({qed_score:.2f})")

    if not pains_matches:
        score += 2
        strengths.append("No PAINS structural alerts")
    else:
        score -= 2
        flags.append(f"PAINS alert: {', '.join(pains_matches[:2])}")

    if brenk_matches:
        score -= 1
        flags.append(f"Brenk alert: {', '.join(brenk_matches[:2])}")

    if best_affinity_kcal is not None:
        if best_affinity_kcal <= -7.0:
            score += 2
            strengths.append(f"Strong binding energy ({best_affinity_kcal:.2f} kcal/mol)")
        elif best_affinity_kcal <= -5.0:
            score += 1
            strengths.append(f"Moderate binding energy ({best_affinity_kcal:.2f} kcal/mol)")
        else:
            flags.append(f"Weak binding energy ({best_affinity_kcal:.2f} kcal/mol) — expected for tiny dummy cleft or non-optimized hit")

    if pains_matches or not ro5_pass or score <= 3:
        verdict = "RED FLAG"
        verdict_level = "danger"
    elif score >= 7 and not flags:
        verdict = "HIGHLY FEASIBLE"
        verdict_level = "success"
    elif score >= 6:
        verdict = "FEASIBLE"
        verdict_level = "success"
    else:
        verdict = "CAUTION"
        verdict_level = "warning"

    return {
        "name": name,
        "smiles": smiles,
        "mw": round(mw, 2),
        "logp": round(logp, 2),
        "hbd": hbd,
        "hba": hba,
        "tpsa": round(tpsa, 2),
        "rot_bonds": rot_bonds,
        "arom_rings": arom_rings,
        "fsp3": round(fsp3, 2),
        "heavy_atoms": heavy_atoms,
        "qed": round(qed_score, 3),
        "lipinski_violations": ro5_violations,
        "lipinski_pass": ro5_pass,
        "veber_pass": veber_pass,
        "egan_pass": egan_pass,
        "lead_like": lead_like,
        "bbb_heuristic": "Likely" if bbb_likely else "Low/Unlikely",
        "pains_alerts": pains_matches,
        "brenk_alerts": brenk_matches,
        "best_affinity_kcal": round(best_affinity_kcal, 2) if best_affinity_kcal is not None else None,
        "best_cnn_vs": round(best_cnn_vs, 3) if best_cnn_vs is not None else None,
        "feasibility_score": score,
        "feasibility_verdict": verdict,
        "feasibility_level": verdict_level,
        "strengths": strengths,
        "flags": flags,
        "note": "Local RDKit pre-screen (confirm hERG, CYP, Ames, DILI, clearance & hepatotoxicity on ADMETlab 3.0 and BioSig Deep-PK).",
    }


def export_admet_server_files(ligands: List[Dict[str, str]], out_dir: Path) -> Dict[str, str]:
    """Generate ready-to-upload batch SMILES files for ADMETlab 3.0, Deep-PK, and pkCSM."""
    # ADMETlab 3.0 accepts SMILES (one per line or tab/space with name)
    admetlab_path = out_dir / "admetlab3_batch.smi"
    admetlab_path.write_text(
        "\n".join(f"{l['smiles']}\t{l['name']}" for l in ligands) + "\n",
        encoding="utf-8",
    )

    # BioSig Deep-PK batch upload (.smi: SMILES [whitespace] ID)
    deeppk_path = out_dir / "deeppk_batch.smi"
    deeppk_path.write_text(
        "\n".join(f"{l['smiles']} {l['name']}" for l in ligands) + "\n",
        encoding="utf-8",
    )

    # BioSig pkCSM batch upload (.smi: one SMILES per line)
    pkcsm_path = out_dir / "pkcsm_batch.smi"
    pkcsm_path.write_text(
        "\n".join(l["smiles"] for l in ligands) + "\n",
        encoding="utf-8",
    )

    guide_path = out_dir / "admet_submission_guide.md"
    guide_lines = [
        "# External ADMET & PK Submission Guide",
        "",
        "## 1. ADMETlab 3.0 (Fu et al., *Nucleic Acids Res.* 2024; DOI: 10.1093/nar/gkae236)",
        "- **URL:** https://admetlab3.scbdd.com/server/screening",
        f"- **File to upload:** `{admetlab_path.name}`",
        "- **What to check:** Physicochemical, Absorption (Caco-2, HIA, P-gp), Distribution (PPB, BBB, VD), Metabolism (CYP1A2/2C19/2C9/2D6/3A4), Excretion (CL, T1/2), Toxicity (hERG, DILI, AMES, Carcinogenicity, Hepatotoxicity), and Medicinal Chemistry alerts.",
        "",
        "## 2. BioSig Deep-PK (Myung et al., *Nucleic Acids Res.* 2024; DOI: 10.1093/nar/gkae254)",
        "- **URL:** https://biosig.lab.uq.edu.au/deeppk/",
        f"- **File to upload:** `{deeppk_path.name}`",
        "- **Mode:** Choose **ADMET** (all endpoints) and submit as batch SMILES file.",
        "",
        "## 3. BioSig pkCSM (Pires et al., *J. Med. Chem.* 2015; DOI: 10.1021/acs.jmedchem.5b00104)",
        "- **URL:** https://biosig.lab.uq.edu.au/pkcsm/prediction",
        f"- **File to upload:** `{pkcsm_path.name}`",
        "- **Mode:** Batch SMILES upload → click **ADMET**.",
        "",
        "### Exported Ligands",
        "| Ligand | SMILES |",
        "|---|---|",
    ]
    for l in ligands:
        guide_lines.append(f"| {l['name']} | `{l['smiles']}` |")
    guide_path.write_text("\n".join(guide_lines) + "\n", encoding="utf-8")

    return {
        "admetlab3_smi": str(admetlab_path),
        "deeppk_smi": str(deeppk_path),
        "pkcsm_smi": str(pkcsm_path),
        "admet_guide_md": str(guide_path),
    }


def load_external_admet_csv(csv_path: str) -> List[Dict[str, Any]]:
    if not csv_path or not Path(csv_path).exists():
        return []
    rows: List[Dict[str, Any]] = []
    with open(csv_path, "r", encoding="utf-8-sig", errors="ignore") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            rows.append(dict(row))
    return rows


# ---------------------------------------------------------------------------
# CHARMM-GUI Preparation Artifacts
# ---------------------------------------------------------------------------

def generate_charmm_gui_artifacts(cfg: CharmmGuiConfig, best_complex_pdb: str,
                                  best_ligand_sdf: str, out_dir: Path) -> Dict[str, str]:
    config_path = out_dir / "charmm_gui_config.json"
    config_payload = {
        "charmm_gui_url": "https://www.charmm-gui.org/?doc=input/solution",
        "ligand_reader_url": "https://www.charmm-gui.org/?doc=input/ligandrm",
        "input_files": {
            "complex_pdb": Path(best_complex_pdb).name,
            "ligand_sdf": Path(best_ligand_sdf).name,
        },
        "options": asdict(cfg),
        "generated_at": dt.datetime.now(dt.timezone.utc).isoformat(),
    }
    config_path.write_text(json.dumps(config_payload, indent=2), encoding="utf-8")

    engines_str = ", ".join(cfg.md_engines) if cfg.md_engines else "GROMACS"
    hmr_str = "Enabled (4 fs timestep possible)" if cfg.hmr_enabled else "Disabled (standard 2 fs timestep)"

    checklist_path = out_dir / "charmm_gui_checklist.md"
    checklist = f"""# CHARMM-GUI Preparation Checklist

> Generated from your selected options (defaults applied for any parameter left blank).
> References: Jo et al., *J. Comput. Chem.* 2008 (10.1002/jcc.20945); Lee et al., *J. Chem. Theory Comput.* 2016 (10.1021/acs.jctc.5b00935); Kim et al., *J. Comput. Chem.* 2017 (10.1002/jcc.24829).

## Input Files
- **Complex PDB:** `{Path(best_complex_pdb).name}` (cleaned receptor + top-ranked docked ligand pose)
- **Standalone Ligand SDF:** `{Path(best_ligand_sdf).name}` (for Ligand Reader & Modeler if hetero-residue parameterization needs inspection)

## Step-by-Step Options to Select
1. **Open CHARMM-GUI Module:** `{cfg.module}` — https://www.charmm-gui.org/?doc=input/solution
2. **Step 1 — Read Structure:** Upload `{Path(best_complex_pdb).name}`, format `PDB`, select protein chain(s) + ligand hetero-residue (`LIG`).
3. **Step 1b — Manipulate PDB & Ligand Parameterization:**
   - Assign physiological protonation at **pH {cfg.system_ph}**.
   - Under Hetero-Chain / Ligand parameterization, choose **`{cfg.ligand_force_field}`** (via CHARMM-GUI Ligand Reader & Modeler / ParamChem; verify penalty scores < 50).
   - Keep termini capped/default unless experimentally truncated (`ACE`/`CT3` or standard charged termini).
4. **Step 2 — Solvator (Periodic Box):**
   - Box shape: **`{cfg.box_shape}`**
   - Edge distance / padding: **`{cfg.edge_distance_angstrom:.1f} Å`**
   - Water model: **`{cfg.water_model}`**
5. **Step 2b — Ions:**
   - Salt: **`{cfg.ion_type}`**
   - Concentration: **`{cfg.ion_concentration_m:.2f} M`** (auto-neutralizes system net charge)
   - Ion placement method: **`{cfg.ion_placement}`**
6. **Step 3 — Assemble & Force Field:**
   - Protein force field: **`{cfg.protein_force_field}`**
   - Ligand force field: **`{cfg.ligand_force_field}`**
7. **Step 4 — Equilibration & Input Generation:**
   - Target MD Engine(s): **`{engines_str}`**
   - Temperature: **`{cfg.temperature_k:.2f} K`**
   - Ensemble schedule: **`{cfg.equilibration_ensemble}`**
   - Hydrogen Mass Repartitioning (HMR): **`{hmr_str}`**
   - Planned Production Length: **`{cfg.production_ns} ns`**
8. **Download & Run MD:** Download the `.tgz` archive (`charmm-gui.tgz`), verify `step3_input.pdb`, topology/str files, and run `minimization -> equilibration -> production`.
"""
    checklist_path.write_text(checklist, encoding="utf-8")

    artifacts = {
        "charmm_gui_config": str(config_path),
        "charmm_gui_checklist": str(checklist_path),
    }

    if cfg.generate_starter_mdp and "GROMACS" in (cfg.md_engines or ["GROMACS"]):
        dt_ps = 0.004 if cfg.hmr_enabled else 0.002
        nsteps = max(1000, int(round((cfg.production_ns * 1000.0) / dt_ps)))
        mdp_dir = out_dir / "starter_gromacs_mdp"
        mdp_dir.mkdir(exist_ok=True)
        (mdp_dir / "minim.mdp").write_text(
            "integrator              = steep\n"
            "emtol                   = 1000.0\n"
            "emstep                  = 0.01\n"
            "nsteps                  = 50000\n"
            "nstlist                 = 10\n"
            "cutoff-scheme           = Verlet\n"
            "coulombtype             = PME\n"
            "rcoulomb                = 1.2\n"
            "rvdw                    = 1.2\n"
            "vdw-modifier            = Force-switch\n"
            "rvdw-switch             = 1.0\n"
            "pbc                     = xyz\n",
            encoding="utf-8",
        )
        (mdp_dir / "nvt.mdp").write_text(
            "define                  = -DPOSRES\n"
            "integrator              = md\n"
            f"dt                      = {dt_ps}\n"
            "nsteps                  = 50000\n"
            "tcoupl                  = V-rescale\n"
            "tc-grps                 = SOLU SOLV\n"
            "tau_t                   = 1.0 1.0\n"
            f"ref_t                   = {cfg.temperature_k:.2f} {cfg.temperature_k:.2f}\n"
            "pcoupl                  = no\n"
            "coulombtype             = PME\n"
            "rcoulomb                = 1.2\n"
            "rvdw                    = 1.2\n"
            "vdw-modifier            = Force-switch\n"
            "rvdw-switch             = 1.0\n"
            "constraints             = h-bonds\n",
            encoding="utf-8",
        )
        (mdp_dir / "md_production.mdp").write_text(
            f"; Starter template — prefer CHARMM-GUI generated step5_production.mdp for exact atom groups\n"
            f"integrator              = md\n"
            f"dt                      = {dt_ps}\n"
            f"nsteps                  = {nsteps}\n"
            f"tcoupl                  = V-rescale\n"
            f"tc-grps                 = SOLU SOLV\n"
            f"tau_t                   = 1.0 1.0\n"
            f"ref_t                   = {cfg.temperature_k:.2f} {cfg.temperature_k:.2f}\n"
            f"pcoupl                  = C-rescale\n"
            f"pcoupltype              = isotropic\n"
            f"tau_p                   = 5.0\n"
            f"ref_p                   = 1.0\n"
            f"compressibility         = 4.5e-5\n"
            f"coulombtype             = PME\n"
            f"rcoulomb                = 1.2\n"
            f"rvdw                    = 1.2\n"
            f"vdw-modifier            = Force-switch\n"
            f"rvdw-switch             = 1.0\n"
            f"constraints             = h-bonds\n",
            encoding="utf-8",
        )
        artifacts["starter_mdp_dir"] = str(mdp_dir)

    return artifacts


# ---------------------------------------------------------------------------
# Compact 3D Coordinates Extractor for Built-in Accessible Complex Viewer
# ---------------------------------------------------------------------------

def generate_pymol_complex_scripts(best_complex_pdb: str, out_dir: Path, ligand_name: str = "ligand") -> Dict[str, str]:
    """Generate both a headless/scriptable PyMOL Python script (.py) and GUI .pml script
    for inspecting the top docked protein-ligand complex, pocket residues, and polar contacts.
    """
    pdb_name = Path(best_complex_pdb).name
    stem = re.sub(r"[^A-Za-z0-9_-]", "_", ligand_name) or "ligand"

    # 1. Interactive PyMOL GUI script (.pml)
    pml_path = out_dir / "view_complex.pml"
    pml_text = f"""# PyMOL Interactive Complex Viewer — {ligand_name}
# Usage: pymol {pml_path.name}
reinitialize
load {pdb_name}, complex

# Isolate receptor, docked ligand, and 5 A binding pocket
select receptor, complex and polymer
select ligand, complex and (resn LIG or chain L)
select pocket, byres (receptor within 5.0 of ligand)

# High-visibility publication styling
bg_color white
hide everything, all
show cartoon, receptor
color slate, receptor
set cartoon_transparency, 0.25, receptor

show sticks, pocket
util.cbac pocket
set stick_radius, 0.14, pocket

show sticks, ligand
color cyan, ligand and elem C
util.cnc ligand
set stick_radius, 0.22, ligand

# Optional translucent pocket surface
create pocket_surf, receptor
show surface, pocket_surf
color lightblue, pocket_surf
set transparency, 0.68, pocket_surf

# Polar contacts / hydrogen bonds (within 3.5 A)
distance hbonds, ligand, receptor, 3.5, mode=2
color yelloworange, hbonds
set dash_gap, 0.25, hbonds
set dash_width, 2.5, hbonds

# Frame docked ligand & pocket cleanly
orient ligand
zoom ligand, 8.0
set antialias, 2
set ray_opaque_background, 1
save complex_{stem}.pse
"""
    pml_path.write_text(pml_text, encoding="utf-8")

    # 2. Headless / automated PyMOL Python script (PEP 0723 header for `uv run`)
    py_path = out_dir / "pymol_complex_viewer.py"
    py_text = f'''# /// script
# requires-python = ">=3.10, <3.13"
# dependencies = [
#     "pymol-open-source-whl",
# ]
# ///
"""
PyMOL Protein-Ligand Complex Viewer & Renderer
----------------------------------------------
Run headless (renders PNG + saves .pse session for interactive PyMOL):
    uv run pymol_complex_viewer.py
Or open interactively in desktop PyMOL:
    pymol view_complex.pml

Note: Check the PyMOL license terms at https://www.pymol.org/ before redistribution.
"""

import os
from pathlib import Path

os.environ["PYOPENGL_PLATFORM"] = "osmesa"

import pymol  # type: ignore
pymol.pymol_argv = ["pymol", "-cq"]
pymol.finish_launching()

from pymol import cmd  # type: ignore

HERE = Path(__file__).resolve().parent
PDB_PATH = HERE / "{pdb_name}"
OUT_PNG = HERE / "complex_{stem}_pymol.png"
OUT_PSE = HERE / "complex_{stem}.pse"

if not PDB_PATH.exists():
    print(f"[ERROR] Structure file not found: {{PDB_PATH}}")
    cmd.quit()
    raise SystemExit(1)

cmd.load(str(PDB_PATH), "complex")
total_atoms = cmd.count_atoms("all")
if total_atoms == 0:
    print("[ERROR] Loaded 0 atoms from PDB.")
    cmd.quit()
    raise SystemExit(1)

print(f"[INFO] Loaded {{total_atoms}} atoms from {{PDB_PATH.name}}")

# Auto-detect CA-only trace
if cmd.count_atoms("name CA") == cmd.count_atoms("polymer"):
    cmd.set("cartoon_trace_atoms", 1)

cmd.select("receptor", "complex and polymer")
cmd.select("ligand", "complex and (resn LIG or chain L)")
cmd.select("pocket", "byres (receptor within 5.0 of ligand)")

print(f"[INFO] Receptor atoms: {{cmd.count_atoms('receptor')}} | Ligand atoms: {{cmd.count_atoms('ligand')}} | Pocket atoms: {{cmd.count_atoms('pocket')}}")

cmd.bg_color("white")
cmd.hide("everything", "all")
cmd.show("cartoon", "receptor")
cmd.color("slate", "receptor")
cmd.set("cartoon_transparency", 0.25, "receptor")

cmd.show("sticks", "pocket")
cmd.color("gray70", "pocket and elem C")
cmd.util.cnc("pocket")
cmd.set("stick_radius", 0.14, "pocket")

cmd.show("sticks", "ligand")
cmd.color("cyan", "ligand and elem C")
cmd.util.cnc("ligand")
cmd.set("stick_radius", 0.22, "ligand")

# Transparent pocket surface
cmd.create("pocket_surf", "receptor")
cmd.show("surface", "pocket_surf")
cmd.color("lightblue", "pocket_surf")
cmd.set("transparency", 0.68, "pocket_surf")

# Polar contacts (H-bonds / close polar interactions <= 3.5 A)
cmd.distance("hbonds", "ligand", "receptor", 3.5, mode=2)
cmd.color("yelloworange", "hbonds")
cmd.set("dash_gap", 0.25, "hbonds")
cmd.set("dash_width", 2.5, "hbonds")

# Closest ligand-receptor contact summary
dists = []
lig_model = cmd.get_model("ligand")
rec_model = cmd.get_model("pocket")
for la in lig_model.atom:
    for ra in rec_model.atom:
        d = ((la.coord[0]-ra.coord[0])**2 + (la.coord[1]-ra.coord[1])**2 + (la.coord[2]-ra.coord[2])**2) ** 0.5
        if d <= 4.0:
            dists.append((d, f"{{ra.chain}}:{{ra.resn}}{{ra.resi}}:{{ra.name}}", f"{{la.name}}"))
dists.sort()
print(f"[INFO] Contacts <= 4.0 A: {{len(dists)}}")
for d, rlabel, llabel in dists[:8]:
    print(f"   {{llabel}} <-> {{rlabel}} : {{d:.2f}} A")

cmd.orient("ligand")
cmd.zoom("ligand", 8.0)
cmd.set("ray_opaque_background", 1)
cmd.save(str(OUT_PSE))
cmd.png(str(OUT_PNG), width=1200, height=900, dpi=150)
print(f"[OK] Saved PyMOL session: {{OUT_PSE}}")
print(f"[OK] Saved rendered PNG:  {{OUT_PNG}}")
cmd.quit()
'''
    py_path.write_text(py_text, encoding="utf-8")

    return {
        "pymol_script_py": str(py_path),
        "pymol_script_pml": str(pml_path),
    }


def extract_pdb_coords_for_viewer(pdb_path: str, max_atoms: int = 1200) -> Dict[str, Any]:
    """Return lightweight JSON-serializable atom array for offline HTML5 Canvas 3D preview."""
    receptor_atoms = []
    ligand_atoms = []
    with open(pdb_path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 54:
                atom_name = line[12:16].strip()
                resname = line[17:20].strip()
                chain = line[21:22].strip()
                try:
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                except ValueError:
                    continue
                elem = line[76:78].strip() if len(line) >= 78 else atom_name[0]
                item = {
                    "x": round(x, 3), "y": round(y, 3), "z": round(z, 3),
                    "e": elem or "C", "a": atom_name, "r": resname, "c": chain,
                }
                if line.startswith("HETATM") or resname == "LIG" or chain == "L":
                    ligand_atoms.append(item)
                else:
                    receptor_atoms.append(item)

    if len(receptor_atoms) > max_atoms:
        # Keep CA backbone atoms for clarity
        ca = [a for a in receptor_atoms if a["a"] == "CA"]
        receptor_atoms = ca if ca else receptor_atoms[:max_atoms]

    return {"receptor": receptor_atoms, "ligand": ligand_atoms}


# ---------------------------------------------------------------------------
# Standalone Accessible HTML Summary Report
# ---------------------------------------------------------------------------

def write_standalone_html_report(report: Dict[str, Any], out_path: Path) -> None:
    best = report.get("best_pose") or {}
    admet_rows = report.get("admet_summary", [])
    rows_html = ""
    for p in report.get("ranked_poses", [])[:30]:
        cnn_s = f"{p['cnn_score']:.3f}" if p.get("cnn_score") is not None else "N/A (Vina)"
        cnn_a = f"{p['cnn_affinity']:.2f}" if p.get("cnn_affinity") is not None else "N/A"
        cnn_vs = f"{p['cnn_vs']:.3f}" if p.get("cnn_vs") is not None else "N/A"
        aff = f"{p['affinity_kcal']:.2f}" if p.get("affinity_kcal") is not None else "N/A"
        rows_html += (
            f"<tr><td>{p['rank']}</td><td>{html.escape(str(p['ligand']))}</td>"
            f"<td>{p['run']}</td><td>{p['mode']}</td><td>{aff}</td>"
            f"<td>{cnn_s}</td><td>{cnn_a}</td><td>{cnn_vs}</td></tr>\n"
        )
    admet_html = ""
    for a in admet_rows:
        admet_html += (
            f"<tr><td>{html.escape(a['name'])}</td><td>{a['mw']}</td><td>{a['logp']}</td>"
            f"<td>{a['tpsa']}</td><td>{a['qed']}</td>"
            f"<td>{'Pass' if a['lipinski_pass'] else 'Fail'} ({a['lipinski_violations']})</td>"
            f"<td><strong>{html.escape(a['feasibility_verdict'])}</strong></td></tr>\n"
        )
    refs_html = "".join(
        f"<li><strong>{html.escape(r['category'])}:</strong> {html.escape(r['authors'])} ({r['year']}). "
        f"<em>{html.escape(r['title'])}</em>. {html.escape(r['journal'])}. "
        f"<a href='{html.escape(r['url'])}' target='_blank' rel='noopener'>DOI: {html.escape(r['doi'])}</a></li>"
        for r in report.get("references", [])
    )
    doc = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>GNINA-to-MD Pipeline Report — {html.escape(report.get('run_id',''))}</title>
<style>
  body{{font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;max-width:1040px;margin:2rem auto;padding:0 1.25rem;color:#111827;line-height:1.55}}
  h1,h2{{color:#0b57d0}} table{{border-collapse:collapse;width:100%;margin:1rem 0}}
  th,td{{border:1px solid #d1d5db;padding:.55rem .7rem;text-align:left;font-size:.92rem}}
  th{{background:#eff6ff}} .card{{border:1px solid #cbd5e1;border-radius:10px;padding:1rem 1.25rem;margin:1rem 0;background:#f8fafc}}
</style>
</head>
<body>
<h1>GNINA-to-MD Docking, ADMET &amp; CHARMM-GUI Report</h1>
<div class="card">
  <strong>Run ID:</strong> {html.escape(report.get('run_id',''))}<br>
  <strong>Engine Used:</strong> {html.escape(report.get('engine_used',''))}<br>
  <strong>Engine Note:</strong> {html.escape(report.get('engine_note',''))}<br>
  <strong>Best Complex:</strong> {html.escape(str(best.get('ligand','—')))} (Run {best.get('run','—')}, Mode {best.get('mode','—')}, Affinity: {best.get('affinity_kcal','—')} kcal/mol)
</div>
<h2>Ranked Docking Poses</h2>
<table><thead><tr><th>Rank</th><th>Ligand</th><th>Run</th><th>Mode</th><th>Affinity (kcal/mol)</th><th>CNNscore</th><th>CNNaffinity</th><th>CNN_VS</th></tr></thead><tbody>{rows_html}</tbody></table>
<h2>Drug Feasibility &amp; Local ADMET Pre-Screen</h2>
<table><thead><tr><th>Ligand</th><th>MW</th><th>LogP</th><th>TPSA</th><th>QED</th><th>Lipinski Ro5</th><th>Verdict</th></tr></thead><tbody>{admet_html}</tbody></table>
<h2>References</h2>
<ol>{refs_html}</ol>
</body></html>"""
    out_path.write_text(doc, encoding="utf-8")


# ---------------------------------------------------------------------------
# Main Orchestrator
# ---------------------------------------------------------------------------

def run_pipeline(
    docking_cfg: DockingConfig,
    charmm_cfg: CharmmGuiConfig,
    admet_cfg: Optional[AdmetConfig] = None,
    run_id: Optional[str] = None,
) -> Dict[str, Any]:
    admet_cfg = admet_cfg or AdmetConfig()
    tools = detect_tools()
    engine_used = resolve_engine(docking_cfg.engine, tools)

    ts = dt.datetime.now().strftime("%Y%m%d_%H%M%S")
    rid = run_id or f"run_{ts}"
    out_dir = OUTPUTS_DIR / rid
    out_dir.mkdir(parents=True, exist_ok=True)
    dock_dir = out_dir / "docking_runs"
    dock_dir.mkdir(exist_ok=True)

    # Always write standard GNINA protocol bash script
    gnina_script = generate_gnina_protocol_script(docking_cfg)
    gnina_script_path = out_dir / "gnina_protocol.sh"
    gnina_script_path.write_text(gnina_script, encoding="utf-8")

    # Collect ligand metadata
    ligand_meta: List[Dict[str, str]] = []
    for lp in docking_cfg.ligand_paths:
        name, smi = _load_ligand_smiles(lp)
        ligand_meta.append({"name": name, "smiles": smi, "path": lp})

    all_poses: List[Dict[str, Any]] = []
    engine_note = ""

    if engine_used in ("gnina", "wsl_gnina"):
        has_gpu = bool(shutil.which("nvidia-smi"))
        engine_note = (
            "Executed using GNINA with deep-learning CNN scoring (GPU enabled)."
            if has_gpu
            else "Executed using GNINA with deep-learning CNN scoring (CPU mode via --no_gpu)."
        )
        for lm in ligand_meta:
            for r in range(1, docking_cfg.num_runs + 1):
                seed = docking_cfg.base_seed + r - 1
                out_sdf = dock_dir / f"{lm['name']}_run{r}.sdf"
                out_log = dock_dir / f"{lm['name']}_run{r}.log"
                cmd = (["gnina"] if engine_used == "gnina" else [tools["wsl"], "gnina"]) + [
                    "-r", docking_cfg.receptor_path,
                    "-l", lm["path"],
                ]
                if not has_gpu:
                    cmd.append("--no_gpu")
                if docking_cfg.use_autobox and docking_cfg.autobox_ligand:
                    cmd += ["--autobox_ligand", docking_cfg.autobox_ligand, "--autobox_add", str(docking_cfg.autobox_add)]
                else:
                    cmd += [
                        "--center_x", str(docking_cfg.center_x),
                        "--center_y", str(docking_cfg.center_y),
                        "--center_z", str(docking_cfg.center_z),
                        "--size_x", str(docking_cfg.size_x),
                        "--size_y", str(docking_cfg.size_y),
                        "--size_z", str(docking_cfg.size_z),
                    ]
                cmd += [
                    "--exhaustiveness", str(docking_cfg.exhaustiveness),
                    "--num_modes", str(docking_cfg.num_modes),
                    "--cnn_scoring", docking_cfg.cnn_scoring,
                    "--cnn", docking_cfg.cnn_model,
                    "--cpu", str(docking_cfg.cpu),
                    "--seed", str(seed),
                    "-o", str(out_sdf),
                    "--log", str(out_log),
                ]
                proc = _run_cmd(cmd, timeout=600)
                if proc.returncode != 0 or not out_sdf.exists():
                    raise RuntimeError(f"GNINA run failed for {lm['name']} run {r}: {proc.stderr}")
                for pose in _parse_gnina_sdf_poses(str(out_sdf)):
                    pose.update({"ligand": lm["name"], "smiles": lm["smiles"], "run": r, "seed": seed, "source_file": str(out_sdf)})
                    all_poses.append(pose)

    elif engine_used == "vina":
        obabel = tools.get("obabel")
        vina = tools.get("vina")
        if not obabel or not vina:
            raise RuntimeError("Vina fallback requires both `vina` and `obabel`.")
        engine_note = (
            "GNINA binary is not installed on this Windows host; executed REAL 3D docking using "
            "AutoDock Vina v1.2.7 (real kcal/mol energies & coordinates). CNNscore/CNNaffinity/CNN_VS "
            "are intentionally blank (N/A) until run via Linux/WSL/Docker using the generated `gnina_protocol.sh`."
        )
        rec_pdbqt = dock_dir / "receptor.pdbqt"
        _convert_receptor_to_pdbqt(docking_cfg.receptor_path, str(rec_pdbqt), obabel)

        for lm in ligand_meta:
            lig_pdbqt = dock_dir / f"{lm['name']}.pdbqt"
            _convert_ligand_to_pdbqt(lm["path"], str(lig_pdbqt), obabel)
            for r in range(1, docking_cfg.num_runs + 1):
                seed = docking_cfg.base_seed + r - 1
                out_pdbqt = dock_dir / f"{lm['name']}_run{r}_out.pdbqt"
                cmd = [
                    vina,
                    "--receptor", str(rec_pdbqt),
                    "--ligand", str(lig_pdbqt),
                    "--center_x", f"{docking_cfg.center_x:.3f}",
                    "--center_y", f"{docking_cfg.center_y:.3f}",
                    "--center_z", f"{docking_cfg.center_z:.3f}",
                    "--size_x", f"{docking_cfg.size_x:.2f}",
                    "--size_y", f"{docking_cfg.size_y:.2f}",
                    "--size_z", f"{docking_cfg.size_z:.2f}",
                    "--exhaustiveness", str(docking_cfg.exhaustiveness),
                    "--num_modes", str(docking_cfg.num_modes),
                    "--energy_range", str(docking_cfg.energy_range),
                    "--cpu", str(docking_cfg.cpu),
                    "--seed", str(seed),
                    "--out", str(out_pdbqt),
                ]
                proc = _run_cmd(cmd, timeout=300)
                if proc.returncode != 0 or not out_pdbqt.exists():
                    raise RuntimeError(f"Vina failed for {lm['name']} run {r}: {proc.stderr}\n{proc.stdout}")
                for pose in _parse_vina_pdbqt_poses(str(out_pdbqt)):
                    pose.update({"ligand": lm["name"], "smiles": lm["smiles"], "run": r, "seed": seed, "source_file": str(out_pdbqt)})
                    all_poses.append(pose)
    else:
        engine_note = (
            "No local GNINA or Vina binary detected. Generated reproducible `gnina_protocol.sh`, "
            "ADMETlab 3.0 / BioSig Deep-PK batch files, local RDKit pre-screen, and CHARMM-GUI checklist."
        )

    # Sort poses: prioritize CNN_VS (if GNINA) desc, else affinity_kcal asc
    has_cnn = any(p.get("cnn_vs") is not None for p in all_poses)
    if has_cnn:
        all_poses.sort(key=lambda p: (-(p["cnn_vs"] if p["cnn_vs"] is not None else -1e9),
                                      p["affinity_kcal"] if p["affinity_kcal"] is not None else 1e9))
    else:
        all_poses.sort(key=lambda p: (p["affinity_kcal"] if p["affinity_kcal"] is not None else 1e9))

    for rank, pose in enumerate(all_poses, start=1):
        pose["rank"] = rank

    # Export best complex PDB & best ligand SDF
    best_complex_pdb = out_dir / "best_complex.pdb"
    best_ligand_sdf = out_dir / "best_ligand.sdf"
    best_pose_summary: Optional[Dict[str, Any]] = None

    if all_poses:
        bp = all_poses[0]
        if "mol" in bp and bp["mol"] is not None:
            writer = Chem.SDWriter(str(best_ligand_sdf))
            writer.write(bp["mol"])
            writer.close()
            lig_pdb_text = Chem.MolToPDBBlock(bp["mol"]).replace("ATOM  ", "HETATM").replace("UNL", "LIG")
            _merge_receptor_and_ligand_pdb(docking_cfg.receptor_path, lig_pdb_text, str(best_complex_pdb))
        elif "pdbqt_block" in bp:
            lig_pdb_text = _pdbqt_block_to_pdb_hetatm(bp["pdbqt_block"], resname="LIG", chain="L")
            _merge_receptor_and_ligand_pdb(docking_cfg.receptor_path, lig_pdb_text, str(best_complex_pdb))
            # Convert best pose PDBQT to SDF cleanly via OpenBabel (or fallback RDKit)
            tmp_pdbqt = dock_dir / "best_pose_single.pdbqt"
            tmp_pdbqt.write_text(bp["pdbqt_block"], encoding="utf-8")
            if tools.get("obabel"):
                _run_cmd([tools["obabel"], "-ipdbqt", str(tmp_pdbqt), "-osdf", "-O", str(best_ligand_sdf)], timeout=30)
            if not best_ligand_sdf.exists():
                mol_fb = Chem.MolFromPDBBlock(lig_pdb_text, removeHs=False)
                if mol_fb:
                    w = Chem.SDWriter(str(best_ligand_sdf))
                    w.write(mol_fb)
                    w.close()
        best_pose_summary = {
            k: v for k, v in bp.items() if k not in ("mol", "pdbqt_block")
        }
    elif ligand_meta:
        # Script-only mode: copy receptor + first ligand
        shutil.copy2(docking_cfg.receptor_path, best_complex_pdb)
        shutil.copy2(ligand_meta[0]["path"], best_ligand_sdf)

    # Write ranked_poses.csv
    ranked_csv = out_dir / "ranked_poses.csv"
    clean_poses = [{k: v for k, v in p.items() if k not in ("mol", "pdbqt_block")} for p in all_poses]
    with open(ranked_csv, "w", newline="", encoding="utf-8") as fh:
        cols = ["rank", "ligand", "run", "seed", "mode", "affinity_kcal", "cnn_score", "cnn_affinity", "cnn_vs", "rmsd_lb", "rmsd_ub", "smiles"]
        writer = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(clean_poses)

    # Best score per ligand for ADMET feasibility integration
    best_by_lig: Dict[str, Dict[str, Any]] = {}
    for p in clean_poses:
        if p["ligand"] not in best_by_lig:
            best_by_lig[p["ligand"]] = p

    admet_summary: List[Dict[str, Any]] = []
    if admet_cfg.run_local_rdkit:
        for lm in ligand_meta:
            lp = best_by_lig.get(lm["name"], {})
            admet_summary.append(
                compute_local_admet(
                    lm["name"],
                    lm["smiles"],
                    best_affinity_kcal=lp.get("affinity_kcal"),
                    best_cnn_vs=lp.get("cnn_vs"),
                )
            )
    admet_summary_path = out_dir / "admet_report.json"
    admet_summary_path.write_text(json.dumps(admet_summary, indent=2), encoding="utf-8")

    # Export ADMETlab 3.0 & BioSig Deep-PK / pkCSM batch files
    server_files = export_admet_server_files(ligand_meta, out_dir)
    external_rows = load_external_admet_csv(admet_cfg.external_csv_path)

    # CHARMM-GUI artifacts
    charmm_artifacts = generate_charmm_gui_artifacts(
        charmm_cfg, str(best_complex_pdb), str(best_ligand_sdf), out_dir
    )

    # PyMOL interactive & headless complex viewer scripts
    pymol_artifacts: Dict[str, str] = {}
    if best_complex_pdb.exists():
        best_lig_name = (best_pose_summary or {}).get("ligand") or "ligand"
        pymol_artifacts = generate_pymol_complex_scripts(str(best_complex_pdb), out_dir, ligand_name=best_lig_name)

    # Extract lightweight 3D coords for offline canvas viewer
    viewer_coords = extract_pdb_coords_for_viewer(str(best_complex_pdb)) if best_complex_pdb.exists() else {"receptor": [], "ligand": []}

    artifacts = {
        "gnina_protocol_sh": str(gnina_script_path),
        "ranked_poses_csv": str(ranked_csv),
        "best_complex_pdb": str(best_complex_pdb),
        "best_ligand_sdf": str(best_ligand_sdf),
        "admet_report_json": str(admet_summary_path),
        **server_files,
        **charmm_artifacts,
        **pymol_artifacts,
    }

    report: Dict[str, Any] = {
        "run_id": rid,
        "output_dir": str(out_dir),
        "generated_at": dt.datetime.now(dt.timezone.utc).isoformat(),
        "detected_tools": tools,
        "engine_used": engine_used,
        "engine_note": engine_note,
        "docking_config": asdict(docking_cfg),
        "charmm_gui_config": asdict(charmm_cfg),
        "gnina_protocol_script": gnina_script,
        "total_poses": len(clean_poses),
        "best_pose": best_pose_summary,
        "ranked_poses": clean_poses,
        "admet_summary": admet_summary,
        "external_admet_rows": external_rows,
        "viewer_coords": viewer_coords,
        "artifacts": artifacts,
        "references": load_references(),
    }

    html_report_path = out_dir / "summary_report.html"
    write_standalone_html_report(report, html_report_path)
    artifacts["summary_report_html"] = str(html_report_path)

    report_json_path = out_dir / "pipeline_report.json"
    report_json_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    artifacts["pipeline_report_json"] = str(report_json_path)

    return report


def run_dummy_test(
    exhaustiveness: int = 4,
    num_runs: int = 2,
    num_modes: int = 5,
    box_size: float = 18.0,
    production_ns: float = 0.01,
) -> Dict[str, Any]:
    """Build tiny dummy receptor + 3 drug ligands and execute the full pipeline end-to-end."""
    dummy = build_dummy_model()
    cx, cy, cz = dummy["recommended_center"]
    dock_cfg = DockingConfig(
        receptor_path=dummy["receptor_path"],
        ligand_paths=dummy["ligand_paths"],
        exhaustiveness=exhaustiveness,
        num_runs=num_runs,
        num_modes=num_modes,
        center_x=cx,
        center_y=cy,
        center_z=cz,
        size_x=box_size,
        size_y=box_size,
        size_z=box_size,
        cnn_scoring="rescore",
        cnn_model="crossdock_default2018",
        base_seed=42,
        engine="auto",
        cpu=4,
    )
    charmm_cfg = CharmmGuiConfig(
        production_ns=production_ns,
    )
    return run_pipeline(dock_cfg, charmm_cfg, run_id="dummy_test_latest")
