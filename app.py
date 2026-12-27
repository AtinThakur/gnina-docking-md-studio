"""
Accessible Scientific Web GUI Server for GNINA-to-MD Pipeline
-------------------------------------------------------------
Zero external web-framework dependencies (uses Python stdlib http.server).
Serves a WCAG 2.1 AA scientific interface inspired by Google AI Studio /
AlphaFold Server / ADMETlab 3.0.

Usage:
    python app.py
    python app.py --port 8765
"""

from __future__ import annotations

import argparse
import base64
import hashlib
import hmac
import json
import mimetypes
import os
import re
import time
import traceback
import urllib.parse
import urllib.request
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Dict

from pipeline import (
    BASE_DIR,
    DEFAULT_CHARMM_OPTIONS,
    DEFAULT_DOCKING_INFO,
    OUTPUTS_DIR,
    AdmetConfig,
    CharmmGuiConfig,
    DockingConfig,
    build_dummy_model,
    detect_tools,
    load_references,
    run_dummy_test,
    run_pipeline,
)
from zero_prep import prepare_zero_prep_inputs

STATIC_DIR = BASE_DIR / "static"
UPLOADS_DIR = BASE_DIR / "uploads"
UPLOADS_DIR.mkdir(parents=True, exist_ok=True)
OUTPUTS_DIR.mkdir(parents=True, exist_ok=True)


# Verified Google Cloud Run request-based billing rates (us-central1, Tier 1)
PRICING_CONFIG: Dict[str, Any] = {
    "currency": "USD",
    "region": "us-central1",
    "vcpu_per_sec_usd": 0.000024,
    "gib_per_sec_usd": 0.0000025,
    "request_per_million_usd": 0.40,
    "free_tier": {
        "name": "Option A — Free (AutoDock Vina v1.2.7)",
        "engine": "vina",
        "vcpu": 2,
        "memory_gib": 2,
        "user_price_usd": 0.0,
        "monthly_free_allowance": "180,000 vCPU-s & 360,000 GiB-s / month on GCP Always Free",
    },
    "pro_tier": {
        "name": "Option B — Pro (GNINA v1.3 Deep-Learning CNN)",
        "engine": "gnina",
        "vcpu": 4,
        "memory_gib": 8,
        "est_seconds_per_run_exh8": 120,
        "markup_multiplier": 2.0,
        "stripe_credit_pack_usd": 5.0,
        "razorpay_credit_pack_inr": 420.0,
    },
}


def estimate_run_cost(num_ligands: int = 1, num_runs: int = 1, exhaustiveness: int = 8) -> Dict[str, Any]:
    pro = PRICING_CONFIG["pro_tier"]
    rate_per_sec = pro["vcpu"] * PRICING_CONFIG["vcpu_per_sec_usd"] + pro["memory_gib"] * PRICING_CONFIG["gib_per_sec_usd"]
    work_factor = max(1, num_ligands) * max(1, num_runs) * max(0.25, exhaustiveness / 8.0)
    est_seconds = pro["est_seconds_per_run_exh8"] * work_factor
    raw_cloud_cost = est_seconds * rate_per_sec + (PRICING_CONFIG["request_per_million_usd"] / 1_000_000.0)
    billed_price_2x = raw_cloud_cost * pro["markup_multiplier"]
    return {
        "num_ligands": num_ligands,
        "num_runs": num_runs,
        "exhaustiveness": exhaustiveness,
        "free_tier_price_usd": 0.0,
        "pro_est_seconds": round(est_seconds, 1),
        "pro_raw_gcp_cost_usd": round(raw_cloud_cost, 4),
        "pro_user_price_2x_usd": round(billed_price_2x, 4),
        "markup_multiplier": pro["markup_multiplier"],
        "stripe_configured": bool(os.environ.get("STRIPE_SECRET_KEY")),
        "razorpay_configured": bool(os.environ.get("RAZORPAY_KEY_ID") and os.environ.get("RAZORPAY_KEY_SECRET")),
        "gnina_pro_url_configured": bool(os.environ.get("GNINA_PRO_API_URL")),
        "note": "Estimate based on us-central1 request-based Cloud Run rates. Use Razorpay prepaid credit packs (₹420 ≈ $5) or Stripe ($5) to avoid fixed per-txn fees.",
    }


def _safe_filename(name: str) -> str:
    clean = re.sub(r"[^A-Za-z0-9._-]", "_", Path(name).name)
    return clean or "upload.dat"


def _save_uploaded_file(entry: Dict[str, Any]) -> str:
    fname = _safe_filename(str(entry.get("name", "file.dat")))
    raw_content = entry.get("content", "")
    is_b64 = bool(entry.get("is_base64", False))
    dest = UPLOADS_DIR / fname
    if is_b64:
        dest.write_bytes(base64.b64decode(raw_content))
    else:
        dest.write_text(str(raw_content), encoding="utf-8")
    return str(dest)


class PipelineHTTPHandler(BaseHTTPRequestHandler):
    server_version = "GNINAToMDServer/1.0"

    def log_message(self, format: str, *args: Any) -> None:
        # Concise request logging
        print(f"[HTTP] {self.address_string()} - {format % args}")

    def _send_json(self, payload: Any, status: int = 200) -> None:
        data = json.dumps(payload, indent=2).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(data)

    def _send_file(self, path: Path, as_download: bool = False) -> None:
        if not path.exists() or not path.is_file():
            self._send_json({"error": "File not found"}, status=404)
            return
        mime, _ = mimetypes.guess_type(str(path))
        if not mime:
            mime = "text/plain; charset=utf-8" if path.suffix in (".pdb", ".sdf", ".smi", ".sh", ".mdp", ".md") else "application/octet-stream"
        data = path.read_bytes()
        self.send_response(200)
        self.send_header("Content-Type", mime)
        self.send_header("Content-Length", str(len(data)))
        if as_download:
            self.send_header("Content-Disposition", f'attachment; filename="{path.name}"')
        self.end_headers()
        self.wfile.write(data)

    def _read_json_body(self) -> Dict[str, Any]:
        length = int(self.headers.get("Content-Length", "0"))
        if length == 0:
            return {}
        raw = self.rfile.read(length)
        return json.loads(raw.decode("utf-8"))

    def do_GET(self) -> None:
        parsed = urllib.parse.urlparse(self.path)
        path = parsed.path

        if path == "/api/meta":
            self._send_json({
                "tools": detect_tools(),
                "default_docking": DEFAULT_DOCKING_INFO,
                "default_charmm": DEFAULT_CHARMM_OPTIONS,
                "pricing": PRICING_CONFIG,
                "stripe_configured": bool(os.environ.get("STRIPE_SECRET_KEY")),
                "references": load_references(),
            })
            return

        if path == "/api/pricing":
            qs = urllib.parse.parse_qs(parsed.query)
            n_lig = int(qs.get("ligands", ["1"])[0])
            n_runs = int(qs.get("runs", ["1"])[0])
            exh = int(qs.get("exhaustiveness", ["8"])[0])
            self._send_json(estimate_run_cost(n_lig, n_runs, exh))
            return

        if path == "/api/latest-report":
            latest = OUTPUTS_DIR / "dummy_test_latest" / "pipeline_report.json"
            if not latest.exists():
                # Look for newest run directory
                candidates = sorted(
                    OUTPUTS_DIR.glob("*/pipeline_report.json"),
                    key=lambda p: p.stat().st_mtime,
                    reverse=True,
                )
                latest = candidates[0] if candidates else latest
            if latest.exists():
                self._send_json(json.loads(latest.read_text(encoding="utf-8")))
            else:
                self._send_json({"report": None})
            return

        if path == "/api/runs":
            runs = []
            for rep in sorted(OUTPUTS_DIR.glob("*/pipeline_report.json"), key=lambda p: p.stat().st_mtime, reverse=True):
                try:
                    data = json.loads(rep.read_text(encoding="utf-8"))
                    runs.append({
                        "run_id": data.get("run_id"),
                        "generated_at": data.get("generated_at"),
                        "engine_used": data.get("engine_used"),
                        "total_poses": data.get("total_poses"),
                        "best_ligand": (data.get("best_pose") or {}).get("ligand"),
                    })
                except Exception:
                    continue
            self._send_json({"runs": runs})
            return

        if path.startswith("/api/artifact/"):
            # /api/artifact/<run_id>/<filename>
            parts = path[len("/api/artifact/"):].split("/", 1)
            if len(parts) != 2:
                self._send_json({"error": "Invalid artifact path"}, status=400)
                return
            run_id, fname = parts
            # Prevent directory traversal
            safe_run = _safe_filename(run_id)
            safe_rel = Path(fname)
            if safe_rel.is_absolute() or ".." in safe_rel.parts:
                self._send_json({"error": "Forbidden path"}, status=403)
                return
            target = (OUTPUTS_DIR / safe_run / safe_rel).resolve()
            if OUTPUTS_DIR.resolve() not in target.parents:
                self._send_json({"error": "Forbidden path"}, status=403)
                return
            self._send_file(target, as_download=("download=1" in parsed.query))
            return

        # Serve static UI files
        if path == "/" or path == "/index.html":
            self._send_file(STATIC_DIR / "index.html")
            return
        rel = path.lstrip("/")
        static_target = (STATIC_DIR / rel).resolve()
        if STATIC_DIR.resolve() in static_target.parents and static_target.is_file():
            self._send_file(static_target)
            return

        self._send_json({"error": f"Not found: {path}"}, status=404)

    def do_POST(self) -> None:
        parsed = urllib.parse.urlparse(self.path)
        try:
            if parsed.path == "/api/razorpay/create-order":
                body = self._read_json_body()
                key_id = os.environ.get("RAZORPAY_KEY_ID", "").strip()
                key_secret = os.environ.get("RAZORPAY_KEY_SECRET", "").strip()
                if not key_id or not key_secret:
                    self._send_json({
                        "status": "razorpay_not_configured",
                        "message": (
                            "Razorpay is not active yet. Store RAZORPAY_KEY_ID and RAZORPAY_KEY_SECRET in "
                            "Google Cloud Secret Manager and attach them to Cloud Run (`gnina-md-studio`) to enable "
                            "live ₹420 (~$5) prepaid credit packs via UPI, cards, and netbanking."
                        ),
                        "estimate": estimate_run_cost(
                            int(body.get("num_ligands", 1) or 1),
                            int(body.get("num_runs", 1) or 1),
                            int(body.get("exhaustiveness", 8) or 8),
                        ),
                    }, status=501)
                    return

                amount_inr = max(100, min(50000, int(round(float(body.get("amount_inr", 420) or 420)))))
                order_payload = json.dumps({
                    "amount": amount_inr * 100,  # paise
                    "currency": "INR",
                    "receipt": f"gnina_{int(time.time())}",
                    "notes": {"product": "GNINA Pro Credit Pack (2x compute cost)"},
                }).encode("utf-8")
                auth_b64 = base64.b64encode(f"{key_id}:{key_secret}".encode("utf-8")).decode("ascii")
                req = urllib.request.Request(
                    "https://api.razorpay.com/v1/orders",
                    data=order_payload,
                    headers={
                        "Content-Type": "application/json",
                        "Authorization": f"Basic {auth_b64}",
                    },
                    method="POST",
                )
                with urllib.request.urlopen(req, timeout=20) as r:
                    order = json.loads(r.read().decode("utf-8"))
                self._send_json({
                    "status": "order_created",
                    "key_id": key_id,  # Safe publishable key ID only; never return key_secret!
                    "order_id": order["id"],
                    "amount": order["amount"],
                    "currency": order["currency"],
                }, status=200)
                return

            if parsed.path == "/api/razorpay/verify":
                body = self._read_json_body()
                key_secret = os.environ.get("RAZORPAY_KEY_SECRET", "").strip()
                order_id = str(body.get("razorpay_order_id", "")).strip()
                payment_id = str(body.get("razorpay_payment_id", "")).strip()
                signature = str(body.get("razorpay_signature", "")).strip()
                if not key_secret:
                    self._send_json({"verified": False, "error": "Razorpay secret not configured."}, status=501)
                    return
                if not order_id or not payment_id or not signature:
                    self._send_json({"verified": False, "error": "Missing Razorpay payment fields."}, status=400)
                    return
                expected = hmac.new(
                    key_secret.encode("utf-8"),
                    f"{order_id}|{payment_id}".encode("utf-8"),
                    hashlib.sha256,
                ).hexdigest()
                if hmac.compare_digest(expected, signature):
                    self._send_json({"verified": True, "order_id": order_id, "payment_id": payment_id}, status=200)
                else:
                    self._send_json({"verified": False, "error": "Signature mismatch."}, status=400)
                return

            if parsed.path == "/api/create-checkout-session":
                body = self._read_json_body()
                stripe_key = os.environ.get("STRIPE_SECRET_KEY", "").strip()
                if not stripe_key:
                    self._send_json({
                        "status": "stripe_not_configured",
                        "message": (
                            "Billing is not active yet. To charge users 2× compute cost to their card safely "
                            "(without touching raw card details), connect a Stripe account and set STRIPE_SECRET_KEY "
                            "on Cloud Run (recommended: $5 prepaid credit packs covering ~150+ GNINA runs)."
                        ),
                        "estimate": estimate_run_cost(
                            int(body.get("num_ligands", 1) or 1),
                            int(body.get("num_runs", 1) or 1),
                            int(body.get("exhaustiveness", 8) or 8),
                        ),
                    }, status=501)
                    return
                # Placeholder hook for live Stripe Checkout API once STRIPE_SECRET_KEY is supplied via Secret Manager
                self._send_json({
                    "status": "stripe_ready",
                    "message": "STRIPE_SECRET_KEY detected; attach stripe SDK & webhook handler to activate live charging.",
                }, status=200)
                return

            if parsed.path == "/api/run-dummy":
                body = self._read_json_body()
                report = run_dummy_test(
                    exhaustiveness=int(body.get("exhaustiveness", 4)),
                    num_runs=int(body.get("num_runs", 2)),
                    num_modes=int(body.get("num_modes", 5)),
                    box_size=float(body.get("box_size", 18.0)),
                    production_ns=float(body.get("production_ns", 0.01)),
                )
                self._send_json(report)
                return

            if parsed.path == "/api/run":
                body = self._read_json_body()
                d_in = body.get("docking", {})
                c_in = body.get("charmm", {})
                a_in = body.get("admet", {})

                # Handle uploaded receptor/ligands OR zero-prep PDB ID + SMILES/drug names!
                pdb_id = str(d_in.get("pdb_id", "") or "").strip()
                receptor_chain = str(d_in.get("receptor_chain", "") or "").strip()
                ligand_text = str(d_in.get("ligand_text", "") or "").strip()
                ligand_entries = [l.strip() for l in ligand_text.splitlines() if l.strip()]
                auto_prep_summary = None

                rec_path = d_in.get("receptor_path", "")
                if d_in.get("receptor_upload"):
                    rec_path = _save_uploaded_file(d_in["receptor_upload"])

                lig_paths = list(d_in.get("ligand_paths") or [])
                for lu in d_in.get("ligand_uploads") or []:
                    lig_paths.append(_save_uploaded_file(lu))

                auto_box = bool(d_in.get("auto_box_math", False))

                if pdb_id or ligand_entries or (auto_box and rec_path):
                    prep_out = prepare_zero_prep_inputs(
                        out_dir=UPLOADS_DIR,
                        pdb_id=pdb_id,
                        receptor_chain=receptor_chain,
                        receptor_path=rec_path,
                        ligand_entries=ligand_entries,
                        ligand_paths=lig_paths,
                    )
                    rec_path = prep_out["receptor_path"]
                    lig_paths = prep_out["ligand_paths"]
                    auto_prep_summary = prep_out["summary"]
                    if auto_box or d_in.get("center_x") in (None, "", 0, 0.0):
                        cx, cy, cz = prep_out["center"]
                        sx, sy, sz = prep_out["box_size"]
                        d_in["center_x"], d_in["center_y"], d_in["center_z"] = cx, cy, cz
                        d_in["size_x"], d_in["size_y"], d_in["size_z"] = sx, sy, sz
                elif not rec_path or not lig_paths:
                    dummy = build_dummy_model()
                    rec_path = rec_path or dummy["receptor_path"]
                    lig_paths = lig_paths or dummy["ligand_paths"]
                    cx, cy, cz = dummy["recommended_center"]
                    d_in.setdefault("center_x", cx)
                    d_in.setdefault("center_y", cy)
                    d_in.setdefault("center_z", cz)

                dock_cfg = DockingConfig(
                    receptor_path=rec_path,
                    ligand_paths=lig_paths,
                    exhaustiveness=int(d_in.get("exhaustiveness", 8) or 8),
                    num_runs=int(d_in.get("num_runs", 3) or 3),
                    num_modes=int(d_in.get("num_modes", 9) or 9),
                    center_x=float(d_in.get("center_x", 0.0) or 0.0),
                    center_y=float(d_in.get("center_y", 0.0) or 0.0),
                    center_z=float(d_in.get("center_z", 0.0) or 0.0),
                    size_x=float(d_in.get("size_x", 20.0) or 20.0),
                    size_y=float(d_in.get("size_y", 20.0) or 20.0),
                    size_z=float(d_in.get("size_z", 20.0) or 20.0),
                    use_autobox=bool(d_in.get("use_autobox", False)),
                    autobox_ligand=str(d_in.get("autobox_ligand", "")),
                    autobox_add=float(d_in.get("autobox_add", 4.0) or 4.0),
                    cnn_scoring=str(d_in.get("cnn_scoring", "rescore") or "rescore"),
                    cnn_model=str(d_in.get("cnn_model", "crossdock_default2018") or "crossdock_default2018"),
                    base_seed=int(d_in.get("base_seed", 42) or 42),
                    engine=str(d_in.get("engine", "auto") or "auto"),
                    cpu=int(d_in.get("cpu", 4) or 4),
                )

                engines = c_in.get("md_engines")
                if isinstance(engines, str):
                    engines = [e.strip() for e in engines.split(",") if e.strip()]
                if not engines:
                    engines = ["GROMACS"]

                charmm_cfg = CharmmGuiConfig(
                    module=str(c_in.get("module", "Solution Builder") or "Solution Builder"),
                    protein_force_field=str(c_in.get("protein_force_field", "CHARMM36m") or "CHARMM36m"),
                    ligand_force_field=str(c_in.get("ligand_force_field", "CGenFF") or "CGenFF"),
                    water_model=str(c_in.get("water_model", "TIP3P") or "TIP3P"),
                    box_shape=str(c_in.get("box_shape", "Rectangular") or "Rectangular"),
                    edge_distance_angstrom=float(c_in.get("edge_distance_angstrom", 10.0) or 10.0),
                    ion_type=str(c_in.get("ion_type", "KCl") or "KCl"),
                    ion_concentration_m=float(c_in.get("ion_concentration_m", 0.15) or 0.15),
                    ion_placement=str(c_in.get("ion_placement", "Monte-Carlo") or "Monte-Carlo"),
                    system_ph=float(c_in.get("system_ph", 7.4) or 7.4),
                    md_engines=engines,
                    temperature_k=float(c_in.get("temperature_k", 303.15) or 303.15),
                    equilibration_ensemble=str(c_in.get("equilibration_ensemble", "NVT -> NPT") or "NVT -> NPT"),
                    hmr_enabled=bool(c_in.get("hmr_enabled", False)),
                    production_ns=float(c_in.get("production_ns", 100.0) or 100.0),
                    generate_starter_mdp=bool(c_in.get("generate_starter_mdp", True)),
                )

                admet_cfg = AdmetConfig(
                    include_admetlab3=bool(a_in.get("include_admetlab3", True)),
                    include_deeppk=bool(a_in.get("include_deeppk", True)),
                    include_pkcsm=bool(a_in.get("include_pkcsm", True)),
                    run_local_rdkit=bool(a_in.get("run_local_rdkit", True)),
                    external_csv_path=str(a_in.get("external_csv_path", "")),
                )

                report = run_pipeline(dock_cfg, charmm_cfg, admet_cfg)
                if auto_prep_summary is not None:
                    report["auto_prep_summary"] = auto_prep_summary
                self._send_json(report)
                return

            self._send_json({"error": f"Unknown endpoint: {parsed.path}"}, status=HTTPStatus.NOT_FOUND)
        except Exception as exc:
            traceback.print_exc()
            self._send_json({"error": str(exc)}, status=500)


def main() -> None:
    parser = argparse.ArgumentParser(description="Start the GNINA-to-MD accessible web GUI")
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()

    httpd = ThreadingHTTPServer((args.host, args.port), PipelineHTTPHandler)
    print(f"[SERVER] GNINA-to-MD Scientific Studio running at http://{args.host}:{args.port}/")
    print("[SERVER] Press Ctrl+C to stop.")
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\n[SERVER] Shutting down.")
        httpd.server_close()


if __name__ == "__main__":
    main()
