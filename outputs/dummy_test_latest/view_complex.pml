# PyMOL Interactive Complex Viewer — ibuprofen
# Usage: pymol view_complex.pml
reinitialize
load best_complex.pdb, complex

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
save complex_ibuprofen.pse
