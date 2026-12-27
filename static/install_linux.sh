#!/usr/bin/env bash
# =============================================================================
# GNINA-to-MD Scientific Studio — Single-Go Linux Dependency Installer
# =============================================================================
# Installs all required open-source software in one pass on Ubuntu/Debian/WSL2:
#   1. System utilities, OpenBabel, runtime libs (+ optional GROMACS & PyMOL)
#   2. GNINA v1.3 (deep-learning molecular docking)
#   3. AutoDock Vina v1.2.7 (classical empirical docking fallback)
#   4. Python 3 virtual environment (rdkit, biopython, numpy, pandas, scipy, requests)
#   5. Self-verification check
#
# Usage:
#   bash install_linux.sh
#   bash install_linux.sh --skip-gromacs
#   bash install_linux.sh --skip-pymol --prefix "$HOME/.local"
#   bash install_linux.sh --dry-run
#
# One-line remote install (replace YOUR_DOMAIN with your published hosting URL):
#   curl -fsSL https://gnina-docking-md-studio-240c6.web.app/install_linux.sh | bash
# =============================================================================
set -euo pipefail

PREFIX="${HOME}/.local"
VENV_DIR="${HOME}/gnina-md-env"
SKIP_GROMACS=0
SKIP_PYMOL=0
DRY_RUN=0
GNINA_URL="https://github.com/gnina/gnina/releases/download/v1.3/gnina"
VINA_URL="https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_linux_x86_64"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --prefix)       PREFIX="$2"; shift 2 ;;
    --venv)         VENV_DIR="$2"; shift 2 ;;
    --skip-gromacs) SKIP_GROMACS=1; shift ;;
    --skip-pymol)   SKIP_PYMOL=1; shift ;;
    --dry-run)      DRY_RUN=1; shift ;;
    -h|--help)
      sed -n '2,22p' "$0"
      exit 0
      ;;
    *) echo "[WARN] Ignoring unknown option: $1"; shift ;;
  esac
done

run() {
  if [[ "$DRY_RUN" -eq 1 ]]; then
    echo "[DRY-RUN] $*"
  else
    "$@"
  fi
}

echo "========================================================================"
echo "  GNINA-to-MD Scientific Studio — Single-Go Linux Installer"
echo "========================================================================"
echo "  Install prefix : ${PREFIX}"
echo "  Python venv    : ${VENV_DIR}"
echo "  Install GROMACS: $([[ $SKIP_GROMACS -eq 0 ]] && echo yes || echo no)"
echo "  Install PyMOL  : $([[ $SKIP_PYMOL -eq 0 ]] && echo yes || echo no)"
echo "  Dry-run mode   : $([[ $DRY_RUN -eq 1 ]] && echo yes || echo no)"
echo "========================================================================"

if [[ "$(uname -s)" != "Linux" ]]; then
  echo "[ERROR] This installer targets Linux (or Windows WSL2 Ubuntu)." >&2
  exit 1
fi

ARCH="$(uname -m)"
if [[ "$ARCH" != "x86_64" ]]; then
  echo "[WARN] Detected architecture '${ARCH}'. Pre-built GNINA/Vina binaries target x86_64."
fi

# -----------------------------------------------------------------------------
# 1. System packages (Ubuntu / Debian / WSL2)
# -----------------------------------------------------------------------------
SUDO=""
if [[ "${EUID:-$(id -u)}" -ne 0 ]] && command -v sudo >/dev/null 2>&1; then
  SUDO="sudo"
fi

if command -v apt-get >/dev/null 2>&1; then
  echo ""
  echo "[1/5] Installing system packages via apt-get..."
  APT_PKGS=(
    ca-certificates curl wget git
    python3 python3-venv python3-pip
    openbabel libopenbabel-dev
    libgomp1 libgl1 libglib2.0-0 libxrender1 libxext6
  )
  if [[ "$SKIP_PYMOL" -eq 0 ]]; then
    APT_PKGS+=(pymol)
  fi
  if [[ "$SKIP_GROMACS" -eq 0 ]]; then
    APT_PKGS+=(gromacs)
  fi
  run $SUDO apt-get update -y
  run $SUDO DEBIAN_FRONTEND=noninteractive apt-get install -y "${APT_PKGS[@]}"
else
  echo "[WARN] apt-get not found. Please install curl, wget, python3, python3-venv, openbabel, libgomp1 (and optional pymol, gromacs) via your distro package manager."
fi

# -----------------------------------------------------------------------------
# 2. Binaries: GNINA v1.3 + AutoDock Vina v1.2.7
# -----------------------------------------------------------------------------
BIN_DIR="${PREFIX}/bin"
run mkdir -p "${BIN_DIR}"

echo ""
echo "[2/5] Installing GNINA v1.3 -> ${BIN_DIR}/gnina"
if [[ -x "${BIN_DIR}/gnina" ]]; then
  echo "  [SKIP] gnina already exists at ${BIN_DIR}/gnina"
else
  run curl -fL --retry 3 -o "${BIN_DIR}/gnina" "${GNINA_URL}"
  run chmod +x "${BIN_DIR}/gnina"
fi

echo ""
echo "[3/5] Installing AutoDock Vina v1.2.7 -> ${BIN_DIR}/vina"
if [[ -x "${BIN_DIR}/vina" ]]; then
  echo "  [SKIP] vina already exists at ${BIN_DIR}/vina"
else
  run curl -fL --retry 3 -o "${BIN_DIR}/vina" "${VINA_URL}"
  run chmod +x "${BIN_DIR}/vina"
fi

# Ensure ~/.local/bin is on PATH in bashrc
if [[ "$DRY_RUN" -eq 0 ]] && [[ ":${PATH}:" != *":${BIN_DIR}:"* ]]; then
  if ! grep -q "${BIN_DIR}" "${HOME}/.bashrc" 2>/dev/null; then
    echo "export PATH=\"${BIN_DIR}:\$PATH\"" >> "${HOME}/.bashrc"
  fi
  export PATH="${BIN_DIR}:${PATH}"
fi

# -----------------------------------------------------------------------------
# 3. Python virtual environment + scientific stack
# -----------------------------------------------------------------------------
echo ""
echo "[4/5] Creating Python environment at ${VENV_DIR}..."
if [[ ! -d "${VENV_DIR}" ]]; then
  run python3 -m venv "${VENV_DIR}"
fi
run "${VENV_DIR}/bin/pip" install --upgrade pip setuptools wheel
run "${VENV_DIR}/bin/pip" install rdkit biopython numpy pandas scipy requests

# -----------------------------------------------------------------------------
# 4. Post-install verification
# -----------------------------------------------------------------------------
echo ""
echo "[5/5] Verifying installed software..."
if [[ "$DRY_RUN" -eq 1 ]]; then
  echo "[DRY-RUN] Skipping live version checks."
else
  echo "  - obabel : $(obabel -V 2>&1 | head -n 1 || echo 'MISSING')"
  echo "  - vina   : $(vina --version 2>&1 | head -n 1 || echo 'MISSING')"
  if command -v gnina >/dev/null 2>&1; then
    echo "  - gnina  : $(gnina --version 2>&1 | head -n 1 || echo 'Installed (check CUDA runtime if error)')"
  else
    echo "  - gnina  : NOT ON PATH (${BIN_DIR}/gnina)"
  fi
  if [[ "$SKIP_PYMOL" -eq 0 ]]; then
    echo "  - pymol  : $(command -v pymol || echo 'MISSING')"
  fi
  if [[ "$SKIP_GROMACS" -eq 0 ]]; then
    echo "  - gmx    : $(gmx --version 2>&1 | grep -m1 'GROMACS version' || echo 'MISSING')"
  fi
  "${VENV_DIR}/bin/python" -c "import rdkit, Bio, numpy, pandas, scipy, requests; print('  - python : rdkit', rdkit.__version__, '| biopython', Bio.__version__, '| OK')"
fi

echo ""
echo "========================================================================"
echo "  SETUP COMPLETE!"
echo "  Next steps:"
echo "    source \"${VENV_DIR}/bin/activate\""
echo "    export PATH=\"${BIN_DIR}:\$PATH\""
echo "    python3 app.py              # Launch Web GUI on http://127.0.0.1:8765/"
echo "    python3 cli.py --dummy      # Run fast end-to-end docking test"
echo "========================================================================"
