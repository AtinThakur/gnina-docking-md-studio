# /// script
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
PDB_PATH = HERE / "best_complex.pdb"
OUT_PNG = HERE / "complex_ibuprofen_pymol.png"
OUT_PSE = HERE / "complex_ibuprofen.pse"

if not PDB_PATH.exists():
    print(f"[ERROR] Structure file not found: {PDB_PATH}")
    cmd.quit()
    raise SystemExit(1)

cmd.load(str(PDB_PATH), "complex")
total_atoms = cmd.count_atoms("all")
if total_atoms == 0:
    print("[ERROR] Loaded 0 atoms from PDB.")
    cmd.quit()
    raise SystemExit(1)

print(f"[INFO] Loaded {total_atoms} atoms from {PDB_PATH.name}")

# Auto-detect CA-only trace
if cmd.count_atoms("name CA") == cmd.count_atoms("polymer"):
    cmd.set("cartoon_trace_atoms", 1)

cmd.select("receptor", "complex and polymer")
cmd.select("ligand", "complex and (resn LIG or chain L)")
cmd.select("pocket", "byres (receptor within 5.0 of ligand)")

print(f"[INFO] Receptor atoms: {cmd.count_atoms('receptor')} | Ligand atoms: {cmd.count_atoms('ligand')} | Pocket atoms: {cmd.count_atoms('pocket')}")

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
            dists.append((d, f"{ra.chain}:{ra.resn}{ra.resi}:{ra.name}", f"{la.name}"))
dists.sort()
print(f"[INFO] Contacts <= 4.0 A: {len(dists)}")
for d, rlabel, llabel in dists[:8]:
    print(f"   {llabel} <-> {rlabel} : {d:.2f} A")

cmd.orient("ligand")
cmd.zoom("ligand", 8.0)
cmd.set("ray_opaque_background", 1)
cmd.save(str(OUT_PSE))
cmd.png(str(OUT_PNG), width=1200, height=900, dpi=150)
print(f"[OK] Saved PyMOL session: {OUT_PSE}")
print(f"[OK] Saved rendered PNG:  {OUT_PNG}")
cmd.quit()
