# CHARMM-GUI Preparation Checklist

> Generated from your selected options (defaults applied for any parameter left blank).
> References: Jo et al., *J. Comput. Chem.* 2008 (10.1002/jcc.20945); Lee et al., *J. Chem. Theory Comput.* 2016 (10.1021/acs.jctc.5b00935); Kim et al., *J. Comput. Chem.* 2017 (10.1002/jcc.24829).

## Input Files
- **Complex PDB:** `best_complex.pdb` (cleaned receptor + top-ranked docked ligand pose)
- **Standalone Ligand SDF:** `best_ligand.sdf` (for Ligand Reader & Modeler if hetero-residue parameterization needs inspection)

## Step-by-Step Options to Select
1. **Open CHARMM-GUI Module:** `Solution Builder` — https://www.charmm-gui.org/?doc=input/solution
2. **Step 1 — Read Structure:** Upload `best_complex.pdb`, format `PDB`, select protein chain(s) + ligand hetero-residue (`LIG`).
3. **Step 1b — Manipulate PDB & Ligand Parameterization:**
   - Assign physiological protonation at **pH 7.4**.
   - Under Hetero-Chain / Ligand parameterization, choose **`CGenFF`** (via CHARMM-GUI Ligand Reader & Modeler / ParamChem; verify penalty scores < 50).
   - Keep termini capped/default unless experimentally truncated (`ACE`/`CT3` or standard charged termini).
4. **Step 2 — Solvator (Periodic Box):**
   - Box shape: **`Rectangular`**
   - Edge distance / padding: **`10.0 Å`**
   - Water model: **`TIP3P`**
5. **Step 2b — Ions:**
   - Salt: **`KCl`**
   - Concentration: **`0.15 M`** (auto-neutralizes system net charge)
   - Ion placement method: **`Monte-Carlo`**
6. **Step 3 — Assemble & Force Field:**
   - Protein force field: **`CHARMM36m`**
   - Ligand force field: **`CGenFF`**
7. **Step 4 — Equilibration & Input Generation:**
   - Target MD Engine(s): **`GROMACS`**
   - Temperature: **`303.15 K`**
   - Ensemble schedule: **`NVT -> NPT`**
   - Hydrogen Mass Repartitioning (HMR): **`Disabled (standard 2 fs timestep)`**
   - Planned Production Length: **`100.0 ns`**
8. **Download & Run MD:** Download the `.tgz` archive (`charmm-gui.tgz`), verify `step3_input.pdb`, topology/str files, and run `minimization -> equilibration -> production`.
