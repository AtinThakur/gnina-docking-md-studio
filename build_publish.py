"""
Assemble the publish-ready static bundle in `public/` for Firebase Hosting,
GitHub Pages, Netlify, or Cloudflare Pages.

Usage:
    python build_publish.py
"""

from __future__ import annotations

import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent
STATIC_DIR = ROOT / "static"
PUBLIC_DIR = ROOT / "public"
LATEST_RUN = ROOT / "outputs" / "benchmark_1stp_biotin"
if not LATEST_RUN.exists():
    LATEST_RUN = ROOT / "outputs" / "dummy_test_latest"


def main() -> None:
    if PUBLIC_DIR.exists():
        shutil.rmtree(PUBLIC_DIR)
    PUBLIC_DIR.mkdir(parents=True, exist_ok=True)

    # Copy all web frontend assets + single-go Linux installer
    for src in STATIC_DIR.iterdir():
        if src.is_file():
            shutil.copy2(src, PUBLIC_DIR / src.name)

    # Copy verified references & sample artifacts for static hosting mode
    refs = ROOT / "references.json"
    if refs.exists():
        shutil.copy2(refs, PUBLIC_DIR / "references.json")

    sample_dir = PUBLIC_DIR / "sample_dummy_run"
    if LATEST_RUN.exists():
        sample_dir.mkdir(parents=True, exist_ok=True)
        for name in (
            "summary_report.html",
            "best_complex.pdb",
            "best_ligand.sdf",
            "gnina_protocol.sh",
            "ranked_poses.csv",
            "admet_report.json",
            "admetlab3_batch.smi",
            "deeppk_batch.smi",
            "pkcsm_batch.smi",
            "charmm_gui_config.json",
            "charmm_gui_checklist.md",
            "view_complex.pml",
            "pymol_complex_viewer.py",
            "pipeline_report.json",
        ):
            src = LATEST_RUN / name
            if src.exists():
                shutil.copy2(src, sample_dir / name)

    # Copy Dockerfile for downloadable container publishing
    df = ROOT / "Dockerfile"
    if df.exists():
        shutil.copy2(df, PUBLIC_DIR / "Dockerfile")

    files = sorted(p.relative_to(PUBLIC_DIR) for p in PUBLIC_DIR.rglob("*") if p.is_file())
    print(f"[OK] Built publish bundle at: {PUBLIC_DIR}")
    for f in files:
        print(f"  - {f}")


if __name__ == "__main__":
    main()
