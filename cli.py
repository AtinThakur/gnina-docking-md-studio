"""
Interactive CLI Wizard for the GNINA-to-MD Pipeline
---------------------------------------------------
Asks all required GNINA docking and CHARMM-GUI preparation options upfront.
Pressing Enter accepts the documented scientific default.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from pipeline import (
    CharmmGuiConfig,
    DockingConfig,
    build_dummy_model,
    compute_pdb_centroid,
    detect_tools,
    run_dummy_test,
    run_pipeline,
)


def _prompt(label: str, default):
    raw = input(f"  {label} [default: {default}]: ").strip()
    return raw if raw != "" else str(default)


def _prompt_bool(label: str, default: bool) -> bool:
    d_str = "y" if default else "n"
    raw = input(f"  {label} (y/n) [default: {d_str}]: ").strip().lower()
    if raw == "":
        return default
    return raw in ("y", "yes", "true", "1")


def interactive_wizard() -> None:
    print("=" * 72)
    print("  GNINA -> ADMETlab 3.0 / BioSig Deep-PK -> CHARMM-GUI Pipeline Wizard")
    print("=" * 72)
    tools = detect_tools()
    print("Detected tools:", {k: v for k, v in tools.items() if v})
    print()

    use_dummy = _prompt_bool("Start with the fast tiny dummy model test?", True)
    if use_dummy:
        print("\n--- GNINA / Docking Settings (press Enter for fast dummy defaults) ---")
        exh = int(_prompt("Exhaustiveness", 4))
        runs = int(_prompt("Number of runs (independent seeds)", 2))
        modes = int(_prompt("Number of modes per run", 5))
        box = float(_prompt("Cubic box size (Å)", 18.0))
        prod_ns = float(_prompt("CHARMM-GUI planned production MD (ns)", 0.01))
        print("\n[RUNNING] Building dummy model & executing full pipeline...")
        report = run_dummy_test(
            exhaustiveness=exh,
            num_runs=runs,
            num_modes=modes,
            box_size=box,
            production_ns=prod_ns,
        )
    else:
        print("\n--- STEP 1: GNINA Docking Parameters (all asked at once) ---")
        rec = _prompt("Receptor PDB path", "")
        ligs_raw = _prompt("Ligand SDF path(s), comma-separated", "")
        ligs = [x.strip() for x in ligs_raw.split(",") if x.strip()]
        cx_def, cy_def, cz_def = compute_pdb_centroid(rec) if rec and Path(rec).exists() else (0.0, 0.0, 0.0)

        exh = int(_prompt("Exhaustiveness", 8))
        runs = int(_prompt("Number of runs (replicates / seeds)", 3))
        modes = int(_prompt("Number of modes (--num_modes)", 9))
        use_auto = _prompt_bool("Use autobox ligand instead of manual center/size?", False)
        auto_lig, auto_add = "", 4.0
        cx, cy, cz, sx, sy, sz = cx_def, cy_def, cz_def, 20.0, 20.0, 20.0
        if use_auto:
            auto_lig = _prompt("Reference ligand SDF for --autobox_ligand", "")
            auto_add = float(_prompt("Autobox padding --autobox_add (Å)", 4.0))
        else:
            cx = float(_prompt("Grid center X (Å)", round(cx_def, 3)))
            cy = float(_prompt("Grid center Y (Å)", round(cy_def, 3)))
            cz = float(_prompt("Grid center Z (Å)", round(cz_def, 3)))
            sx = float(_prompt("Box size X (Å)", 20.0))
            sy = float(_prompt("Box size Y (Å)", 20.0))
            sz = float(_prompt("Box size Z (Å)", 20.0))

        cnn_scoring = _prompt("CNN scoring mode (rescore/refinement/all/none)", "rescore")
        cnn_model = _prompt("CNN model", "crossdock_default2018")
        seed = int(_prompt("Base random seed", 42))
        cpu = int(_prompt("CPU threads", 4))

        print("\n--- STEP 2: CHARMM-GUI Options (blank = documented default) ---")
        module = _prompt("CHARMM-GUI Module", "Solution Builder")
        ff = _prompt("Protein Force Field (CHARMM36m/CHARMM36/AMBER ff19SB)", "CHARMM36m")
        lig_ff = _prompt("Ligand Force Field (CGenFF/GAFF2/OpenFF 2.1.0)", "CGenFF")
        water = _prompt("Water Model (TIP3P/OPC/SPC/E)", "TIP3P")
        box_shape = _prompt("Box Shape (Rectangular/Octahedral)", "Rectangular")
        padding = float(_prompt("Box Edge Distance / Padding (Å)", 10.0))
        ion_type = _prompt("Ion Type (KCl/NaCl/CaCl2/MgCl2)", "KCl")
        ion_conc = float(_prompt("Ion Concentration (M)", 0.15))
        ph = float(_prompt("System pH", 7.4))
        engines = [e.strip() for e in _prompt("MD Engine(s), comma-separated (GROMACS/AMBER/NAMD/OpenMM/CHARMM)", "GROMACS").split(",") if e.strip()]
        temp_k = float(_prompt("Temperature (K)", 303.15))
        hmr = _prompt_bool("Enable Hydrogen Mass Repartitioning (HMR)?", False)
        prod_ns = float(_prompt("Planned Production MD (ns)", 100.0))

        dock_cfg = DockingConfig(
            receptor_path=rec,
            ligand_paths=ligs,
            exhaustiveness=exh,
            num_runs=runs,
            num_modes=modes,
            center_x=cx,
            center_y=cy,
            center_z=cz,
            size_x=sx,
            size_y=sy,
            size_z=sz,
            use_autobox=use_auto,
            autobox_ligand=auto_lig,
            autobox_add=auto_add,
            cnn_scoring=cnn_scoring,
            cnn_model=cnn_model,
            base_seed=seed,
            cpu=cpu,
        )
        charmm_cfg = CharmmGuiConfig(
            module=module,
            protein_force_field=ff,
            ligand_force_field=lig_ff,
            water_model=water,
            box_shape=box_shape,
            edge_distance_angstrom=padding,
            ion_type=ion_type,
            ion_concentration_m=ion_conc,
            system_ph=ph,
            md_engines=engines,
            temperature_k=temp_k,
            hmr_enabled=hmr,
            production_ns=prod_ns,
        )
        report = run_pipeline(dock_cfg, charmm_cfg)

    print("\n" + "=" * 72)
    print(f"  COMPLETED: {report['run_id']}")
    print(f"  Engine:    {report['engine_used']}")
    print(f"  Note:      {report['engine_note']}")
    best = report.get("best_pose") or {}
    if best:
        print(f"  Best Pose: {best['ligand']} | run {best['run']} mode {best['mode']} | affinity = {best['affinity_kcal']} kcal/mol")
    print(f"  Outputs:   {report['output_dir']}")
    print("\n  Drug Feasibility Pre-Screen (local RDKit; confirm on ADMETlab 3.0 & Deep-PK):")
    for a in report.get("admet_summary", []):
        print(f"    - {a['name']:12s} | QED={a['qed']:.3f} | Ro5={'PASS' if a['lipinski_pass'] else 'FAIL'} | PAINS={len(a['pains_alerts'])} | {a['feasibility_verdict']}")
    print("=" * 72)


def main() -> None:
    parser = argparse.ArgumentParser(description="GNINA-to-MD Pipeline CLI")
    parser.add_argument("--dummy", action="store_true", help="Run fast dummy model test non-interactively")
    parser.add_argument("--exhaustiveness", type=int, default=4)
    parser.add_argument("--runs", type=int, default=2)
    parser.add_argument("--modes", type=int, default=5)
    parser.add_argument("--box-size", type=float, default=18.0)
    parser.add_argument("--production-ns", type=float, default=0.01)
    args = parser.parse_args()

    if args.dummy:
        report = run_dummy_test(
            exhaustiveness=args.exhaustiveness,
            num_runs=args.runs,
            num_modes=args.modes,
            box_size=args.box_size,
            production_ns=args.production_ns,
        )
        print(f"[OK] Dummy run complete: {report['output_dir']}")
        print(f"     Engine: {report['engine_used']} | Total poses: {report['total_poses']}")
        best = report.get("best_pose") or {}
        if best:
            print(f"     Best pose: {best['ligand']} (run {best['run']}, mode {best['mode']}, {best['affinity_kcal']} kcal/mol)")
    else:
        interactive_wizard()


if __name__ == "__main__":
    main()
