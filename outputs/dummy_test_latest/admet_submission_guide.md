# External ADMET & PK Submission Guide

## 1. ADMETlab 3.0 (Fu et al., *Nucleic Acids Res.* 2024; DOI: 10.1093/nar/gkae236)
- **URL:** https://admetlab3.scbdd.com/server/screening
- **File to upload:** `admetlab3_batch.smi`
- **What to check:** Physicochemical, Absorption (Caco-2, HIA, P-gp), Distribution (PPB, BBB, VD), Metabolism (CYP1A2/2C19/2C9/2D6/3A4), Excretion (CL, T1/2), Toxicity (hERG, DILI, AMES, Carcinogenicity, Hepatotoxicity), and Medicinal Chemistry alerts.

## 2. BioSig Deep-PK (Myung et al., *Nucleic Acids Res.* 2024; DOI: 10.1093/nar/gkae254)
- **URL:** https://biosig.lab.uq.edu.au/deeppk/
- **File to upload:** `deeppk_batch.smi`
- **Mode:** Choose **ADMET** (all endpoints) and submit as batch SMILES file.

## 3. BioSig pkCSM (Pires et al., *J. Med. Chem.* 2015; DOI: 10.1021/acs.jmedchem.5b00104)
- **URL:** https://biosig.lab.uq.edu.au/pkcsm/prediction
- **File to upload:** `pkcsm_batch.smi`
- **Mode:** Batch SMILES upload → click **ADMET**.

### Exported Ligands
| Ligand | SMILES |
|---|---|
| aspirin | `CC(=O)Oc1ccccc1C(=O)O` |
| ibuprofen | `CC(C)Cc1ccc([C@@H](C)C(=O)O)cc1` |
| caffeine | `Cn1c(=O)c2c(ncn2C)n(C)c1=O` |
