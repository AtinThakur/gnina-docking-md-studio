# GNINA Docking & MD Studio

> **Live Web App (GitHub Pages):** https://atinthakur.github.io/gnina-docking-md-studio/  
> **Single-Go Linux Installer Page:** https://atinthakur.github.io/gnina-docking-md-studio/install.html  
> **One-Command Linux Install:** `curl -fsSL https://atinthakur.github.io/gnina-docking-md-studio/install_linux.sh | bash`  
> **Firebase Hosting Target:** `https://gnina-docking-md-studio.web.app/`  
> **Google Drive Archive:** https://drive.google.com/file/d/1AYeM3p2BTQMpf_ftBWEOP_-VdoUVcskQ/view  

An accessible, easy-to-use pipeline and high-visibility web GUI (WCAG 2.1 AA, zero web-framework dependencies) that takes you from **multi-run molecular docking** → **best complex selection** → **ADMET & drug-feasibility screening** → **CHARMM-GUI Solution Builder MD preparation**.

---

## 1. Quick Start

### A. Launch the Accessible Web GUI
```powershell
python C:\Users\ARCH\.gemini\antigravity\scratch\gnina_md_pipeline\app.py
```
Then open `http://127.0.0.1:8765/` in your browser and click **Run Fast Dummy Model Test**.

### B. Run the Interactive CLI Wizard (asks all parameters at once)
```powershell
python C:\Users\ARCH\.gemini\antigravity\scratch\gnina_md_pipeline\cli.py
```

### C. Run the Fast Dummy Test Non-Interactively
```powershell
python C:\Users\ARCH\.gemini\antigravity\scratch\gnina_md_pipeline\cli.py --dummy --exhaustiveness 4 --runs 2 --modes 5 --box-size 18 --production-ns 0.01
```

---

## 2. Standard GNINA Protocol

1. **Receptor preparation**: Remove crystallization waters/artifacts, keep required cofactors/metals, protonate at physiological pH (`7.4`), save clean PDB.
2. **Ligand preparation**: Standardize salt/tautomer, protonate at pH `7.4`, embed 3D conformer (`ETKDGv3`) and minimize (`MMFF94`), save SDF.
3. **Multi-run docking command** (independent random seeds for pose reproducibility):
   ```bash
   gnina -r receptor.pdb -l ligand.sdf \
     --center_x X --center_y Y --center_z Z \
     --size_x 20 --size_y 20 --size_z 20 \
     --exhaustiveness 8 --num_modes 9 \
     --cnn_scoring rescore \
     --cnn crossdock_default2018 \
     --cpu 4 --seed SEED \
     -o gnina_runs/ligand_runR.sdf \
     --log gnina_runs/ligand_runR.log
   ```
   *(Alternatively, replace `--center_*`/`--size_*` with `--autobox_ligand ref_ligand.sdf --autobox_add 4`.)*
4. **Pose ranking**: Sort across all runs & ligands by **`CNN_VS = CNNscore × CNNaffinity`** (higher is better; fallback when using Vina-only scoring: **`minimizedAffinity` in kcal/mol**, lower/more negative is better).
5. **Best complex export**: Merge receptor PDB + top-ranked ligand pose (`HETATM`, chain `L`, residue `LIG`) into `best_complex.pdb` and export `best_ligand.sdf`.

> **Environment transparency note**: On Windows hosts where the native `gnina` binary is not installed, `pipeline.py` automatically performs **real 3D docking** using **AutoDock Vina v1.2.7** (if installed) and leaves `CNNscore`/`CNNaffinity`/`CNN_VS` intentionally blank (`N/A`) rather than fabricating values. It simultaneously generates `gnina_protocol.sh` ready for execution in Linux, WSL2, or Docker with true GNINA CNN scoring.

---

## 3. CHARMM-GUI Preparation Options (Defaults if Left Blank)

| Parameter | Default (if chosen nothing) | Common Alternatives |
|---|---|---|
| Module | `Solution Builder` | `Membrane Builder`, `Multicomponent Assembler` |
| Protein Force Field | `CHARMM36m` | `CHARMM36`, `AMBER ff19SB` |
| Ligand Force Field | `CGenFF` (Ligand Reader & Modeler) | `GAFF2`, `OpenFF 2.1.0` |
| Water Model | `TIP3P` | `OPC`, `SPC/E` |
| Box Shape | `Rectangular` | `Octahedral` |
| Box Edge Padding | `10.0 Å` | `12.0–15.0 Å` for large/flexible proteins |
| Ion Type & Conc. | `KCl`, `0.15 M` | `NaCl`, `CaCl2`, `MgCl2` |
| Ion Placement | `Monte-Carlo` | `Distance` |
| System pH | `7.4` | Target-specific (e.g., `6.5` endosomal) |
| MD Engine(s) | `GROMACS` | `AMBER`, `NAMD`, `OpenMM`, `CHARMM` |
| Temperature | `303.15 K` | `300.0 K`, `310.15 K` |
| Ensemble | `NVT -> NPT` | `NPT only` |
| Hydrogen Mass Repartitioning | `No` (2 fs timestep) | `Yes` (4 fs timestep) |
| Production Duration | `100 ns` (`0.01 ns` dummy test) | `200–500 ns` |

Generated outputs:
- `best_complex.pdb` & `best_ligand.sdf`
- `charmm_gui_config.json`
- `charmm_gui_checklist.md` (click-by-click instructions for https://www.charmm-gui.org/?doc=input/solution)
- `starter_gromacs_mdp/` (`minim.mdp`, `nvt.mdp`, `md_production.mdp` starter templates)

---

## 4. ADMETlab 3.0 & BioSig Deep-PK Screening

Every run computes an instant **local RDKit drug-feasibility pre-screen** (MW, LogP, TPSA, HBD, HBA, RotBonds, QED, Lipinski Ro5, Veber, Egan, PAINS & Brenk alerts) with traffic-light verdicts (`HIGHLY FEASIBLE` / `FEASIBLE` / `CAUTION` / `RED FLAG`), and exports ready-to-upload batch files:

- **`admetlab3_batch.smi`** → https://admetlab3.scbdd.com/server/screening
- **`deeppk_batch.smi`** → https://biosig.lab.uq.edu.au/deeppk/
- **`pkcsm_batch.smi`** → https://biosig.lab.uq.edu.au/pkcsm/prediction
- **`admet_submission_guide.md`**

---

## 5. Publishing the Accessible Web Interface

The frontend inside `static/` (`index.html`, `styles.css`, `app.js`) is pure HTML5/CSS3/ES6 with **zero CDN dependencies**, WCAG 2.1 AA contrast, skip links, keyboard focus rings, light/dark themes, and font scaling (`A` / `A+` / `A++`).
To publish publicly:
- **Static report/UI:** Host `static/` + exported `summary_report.html` on Firebase Hosting, GitHub Pages, or Netlify.
- **Live Python backend:** Containerize `app.py` + `pipeline.py` (with GNINA CUDA base image) and deploy to Google Cloud Run.

---

## 6. Verified Scientific References

1. **GNINA 1.0:** McNutt, A. T., et al. (2021). *Journal of Cheminformatics*, 13, 43. DOI: `10.1186/s13321-021-00522-2`
2. **GNINA 1.3:** McNutt, A. T., et al. (2025). *Journal of Cheminformatics*, 17, 28. DOI: `10.1186/s13321-025-00973-x`
3. **CHARMM-GUI:** Jo, S., Kim, T., Iyer, V. G., & Im, W. (2008). *Journal of Computational Chemistry*, 29(11), 1859–1865. DOI: `10.1002/jcc.20945`
4. **CHARMM-GUI Input Generator:** Lee, J., et al. (2016). *Journal of Chemical Theory and Computation*, 12(1), 405–413. DOI: `10.1021/acs.jctc.5b00935`
5. **CHARMM-GUI Ligand Reader & Modeler:** Kim, S., et al. (2017). *Journal of Computational Chemistry*, 38(21), 1879–1886. DOI: `10.1002/jcc.24829`
6. **CHARMM36m:** Huang, J., et al. (2017). *Nature Methods*, 14, 71–73. DOI: `10.1038/nmeth.4067`
7. **CGenFF:** Vanommeslaeghe, K., et al. (2010). *Journal of Computational Chemistry*, 31(4), 671–690. DOI: `10.1002/jcc.21367`
8. **ADMETlab 3.0:** Fu, L., et al. (2024). *Nucleic Acids Research*, 52(W1), W422–W431. DOI: `10.1093/nar/gkae236`
9. **Deep-PK (BioSig):** Myung, Y., de Sá, A. G. C., & Ascher, D. B. (2024). *Nucleic Acids Research*, 52(W1), W469–W475. DOI: `10.1093/nar/gkae254`
10. **pkCSM (BioSig):** Pires, D. E. V., Blundell, T. L., & Ascher, D. B. (2015). *Journal of Medicinal Chemistry*, 58(9), 4066–4072. DOI: `10.1021/acs.jmedchem.5b00104`
11. **Lipinski Ro5:** Lipinski, C. A., et al. (2001). *Advanced Drug Delivery Reviews*, 46(1–3), 3–26. DOI: `10.1016/s0169-409x(00)00129-0`
12. **Veber:** Veber, D. F., et al. (2002). *Journal of Medicinal Chemistry*, 45(12), 2615–2623. DOI: `10.1021/jm020017n`
13. **Egan:** Egan, W. J., Merz, K. M., Jr., & Baldwin, J. J. (2000). *Journal of Medicinal Chemistry*, 43(21), 3867–3877. DOI: `10.1021/jm000292e`
14. **QED:** Bickerton, G. R., et al. (2012). *Nature Chemistry*, 4(2), 90–98. DOI: `10.1038/nchem.1243`
