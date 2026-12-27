#!/usr/bin/env bash
# =============================================================================
# Standard GNINA Multi-Run Molecular Docking Protocol
# References: McNutt et al., J. Cheminform. 13, 43 (2021) [DOI: 10.1186/s13321-021-00522-2]
#             McNutt et al., J. Cheminform. 17, 28 (2025) [DOI: 10.1186/s13321-025-00973-x]
# =============================================================================
set -euo pipefail

RECEPTOR="1STP_chainA_receptor.pdb"
EXHAUSTIVENESS=8
NUM_MODES=1
NUM_RUNS=1
CNN_SCORING="rescore"
CNN_MODEL="crossdock_default2018"
BASE_SEED=42
CPU=4
OUT_DIR="gnina_runs"
mkdir -p "${OUT_DIR}"

LIGANDS=("biotin.sdf")

for LIG in "${LIGANDS[@]}"; do
  LIG_STEM="$(basename "${LIG}" .sdf)"
  for RUN in $(seq 1 "${NUM_RUNS}"); do
    SEED=$((BASE_SEED + RUN - 1))
    OUT_SDF="${OUT_DIR}/${LIG_STEM}_run${RUN}.sdf"
    OUT_LOG="${OUT_DIR}/${LIG_STEM}_run${RUN}.log"
    echo "[GNINA] Docking ${LIG_STEM} (run ${RUN}/${NUM_RUNS}, seed=${SEED})..."
    gnina -r "${RECEPTOR}" -l "${LIG}" \
      --center_x 11.118 --center_y 1.680 --center_z -10.755 --size_x 18.00 --size_y 18.00 --size_z 18.00 \
      --exhaustiveness "${EXHAUSTIVENESS}" \
      --num_modes "${NUM_MODES}" \
      --cnn_scoring "${CNN_SCORING}" \
      --cnn "${CNN_MODEL}" \
      --cpu "${CPU}" \
      --seed "${SEED}" \
      -o "${OUT_SDF}" \
      --log "${OUT_LOG}"
  done
done

echo "[DONE] Rank poses by CNN_VS = CNNscore * CNNaffinity (fallback: minimizedAffinity kcal/mol)."
