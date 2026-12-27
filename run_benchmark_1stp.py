"""
Fast Established High-Affinity Docking Benchmark: 1STP (Streptavidin + Biotin)
------------------------------------------------------------------------------
Settings requested:
  - num_modes = 1
  - num_runs  = 1
  - exhaustiveness = 8
Also computes heavy-atom RMSD vs the co-crystallized Biotin pose (gold-standard validation).
"""

from __future__ import annotations

import json
import math
import urllib.request
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

from pipeline import (
    CharmmGuiConfig,
    DockingConfig,
    run_pipeline,
)

BASE_DIR = Path(__file__).resolve().parent
BENCH_DIR = BASE_DIR / "benchmark_1stp"
BENCH_DIR.mkdir(parents=True, exist_ok=True)


def fetch_and_prepare_1stp():
    pdb_raw = BENCH_DIR / "1STP_raw.pdb"
    if not pdb_raw.exists():
        print("[1/4] Downloading 1STP from RCSB PDB...")
        urllib.request.urlretrieve("https://files.rcsb.org/download/1STP.pdb", str(pdb_raw))

    rec_lines = []
    btn_lines = []
    bx, by, bz = [], [], []
    with open(pdb_raw, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("ATOM  ") and line[21:22] == "A":
                # Keep primary altLoc (' ' or 'A')
                if line[16:17] in (" ", "A"):
                    rec_lines.append(line.rstrip("\n"))
            elif line.startswith("HETATM") and line[17:20].strip() == "BTN" and line[21:22] == "A":
                if line[16:17] in (" ", "A"):
                    btn_lines.append(line.rstrip("\n"))
                    bx.append(float(line[30:38]))
                    by.append(float(line[38:46]))
                    bz.append(float(line[46:54]))

    rec_path = BENCH_DIR / "1STP_chainA_receptor.pdb"
    rec_path.write_text("\n".join(rec_lines + ["TER", "END"]) + "\n", encoding="utf-8")

    # Save crystallographic Biotin reference PDB (for RMSD check)
    ref_btn_pdb = BENCH_DIR / "1STP_BTN_crystal.pdb"
    ref_btn_pdb.write_text("\n".join(btn_lines + ["TER", "END"]) + "\n", encoding="utf-8")

    # Build clean 3D starting Biotin ligand SDF from canonical SMILES (true redocking test!)
    biotin_smiles = "O=C(O)CCCC[C@@H]1SC[C@@H]2NC(=O)N[C@H]12"
    mol = Chem.MolFromSmiles(biotin_smiles)
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
    AllChem.MMFFOptimizeMolecule(mol, maxIters=300)
    mol.SetProp("_Name", "biotin")
    mol.SetProp("SMILES", biotin_smiles)
    lig_sdf = BENCH_DIR / "biotin.sdf"
    w = Chem.SDWriter(str(lig_sdf))
    w.write(mol)
    w.close()

    cx = sum(bx) / len(bx)
    cy = sum(by) / len(by)
    cz = sum(bz) / len(bz)
    print(f"[INFO] Chain A receptor atoms: {len(rec_lines)}")
    print(f"[INFO] Crystal Biotin atoms  : {len(btn_lines)}")
    print(f"[INFO] Pocket center (Å)     : ({cx:.3f}, {cy:.3f}, {cz:.3f})")
    return rec_path, lig_sdf, ref_btn_pdb, (cx, cy, cz)


def compute_heavy_atom_rmsd_centroid(ref_pdb: Path, docked_complex_pdb: Path):
    """Simple symmetric-free heavy-atom centroid shift + nearest-neighbor RMSD sanity metric."""
    def load_coords(path: Path, het_res: str):
        pts = []
        with open(path, "r", encoding="utf-8", errors="ignore") as fh:
            for line in fh:
                if line.startswith("HETATM") and line[17:20].strip() == het_res:
                    elem = (line[76:78].strip() or line[12:16].strip()[0]).upper()
                    if elem != "H":
                        pts.append((float(line[30:38]), float(line[38:46]), float(line[46:54]), elem))
        return pts

    ref = load_coords(ref_pdb, "BTN")
    dock = load_coords(docked_complex_pdb, "LIG")
    if not ref or not dock:
        return None, None
    rc = [sum(p[i] for p in ref) / len(ref) for i in range(3)]
    dc = [sum(p[i] for p in dock) / len(dock) for i in range(3)]
    centroid_shift = math.dist(rc, dc)

    # Nearest matching-element atom RMSD (approx. lower bound when atom order differs)
    sq_dists = []
    for rp in ref:
        cands = [dp for dp in dock if dp[3] == rp[3]] or dock
        dmin = min(math.dist(rp[:3], dp[:3]) for dp in cands)
        sq_dists.append(dmin * dmin)
    nn_rmsd = math.sqrt(sum(sq_dists) / len(sq_dists))
    return round(centroid_shift, 3), round(nn_rmsd, 3)


def main():
    rec_path, lig_sdf, ref_btn_pdb, (cx, cy, cz) = fetch_and_prepare_1stp()

    dock_cfg = DockingConfig(
        receptor_path=str(rec_path),
        ligand_paths=[str(lig_sdf)],
        exhaustiveness=8,
        num_runs=1,
        num_modes=1,
        center_x=round(cx, 3),
        center_y=round(cy, 3),
        center_z=round(cz, 3),
        size_x=18.0,
        size_y=18.0,
        size_z=18.0,
        cnn_scoring="rescore",
        cnn_model="crossdock_default2018",
        base_seed=42,
        engine="auto",
        cpu=4,
    )
    charmm_cfg = CharmmGuiConfig(production_ns=100.0)

    print("[2/4] Running docking (1 mode, 1 run, exhaustiveness=8)...")
    report = run_pipeline(dock_cfg, charmm_cfg, run_id="benchmark_1stp_biotin")

    c_shift, nn_rmsd = compute_heavy_atom_rmsd_centroid(
        ref_btn_pdb,
        Path(report["artifacts"]["best_complex_pdb"]),
    )
    report["benchmark_validation"] = {
        "pdb_id": "1STP",
        "chain": "A",
        "receptor": "Streptavidin",
        "ligand": "Biotin (BTN)",
        "known_kd": "~4 × 10⁻¹⁴ M (femtomolar gold-standard complex)",
        "centroid_shift_angstrom": c_shift,
        "nearest_element_rmsd_angstrom": nn_rmsd,
    }
    Path(report["artifacts"]["pipeline_report_json"]).write_text(json.dumps(report, indent=2), encoding="utf-8")

    best = report["best_pose"]
    print("\n" + "=" * 70)
    print(f"  BENCHMARK COMPLETE: 1STP Chain A (Streptavidin) + Biotin")
    print(f"  Engine            : {report['engine_used']}")
    print(f"  Settings          : 1 mode | 1 run | exhaustiveness = 8 | box = 18 Å")
    print(f"  Binding Affinity  : {best['affinity_kcal']} kcal/mol")
    print(f"  Centroid Shift    : {c_shift} Å (vs crystal BTN)")
    print(f"  Elem-NN RMSD      : {nn_rmsd} Å (approx. lower bound)")
    for a in report["admet_summary"]:
        print(f"  ADMET Pre-Screen  : {a['name']} | MW={a['mw']} | LogP={a['logp']} | TPSA={a['tpsa']} | QED={a['qed']} | Ro5={'PASS' if a['lipinski_pass'] else 'FAIL'} | {a['feasibility_verdict']} (score {a['feasibility_score']})")
    print(f"  Outputs           : {report['output_dir']}")
    print("=" * 70)


if __name__ == "__main__":
    main()
