"use strict";

/* GNINA-to-MD Scientific Studio Client
 * - Accessible WCAG 2.1 AA interactions
 * - Live Standard GNINA protocol generator
 * - Offline 3D receptor-ligand complex preview (HTML5 Canvas)
 */

// Firebase Hosting (.web.app / .firebaseapp.com) proxies /api/** directly to live Google Cloud Run!
// GitHub Pages / Netlify static mirrors remain in static demo mode unless paired with a backend.
const IS_STATIC_HOST =
  typeof window !== "undefined" &&
  (/\.(github\.io|netlify\.app|pages\.dev)$/i.test(window.location.hostname));

const state = {
  report: null,
  staticMode: IS_STATIC_HOST,
  viewer: {
    rotX: 0.35,
    rotY: 0.65,
    zoom: 1.0,
    dragging: false,
    lastX: 0,
    lastY: 0,
    showContacts: true,
    showSurface: false,
    glViewer: null,
    pdbText: "",
    receptor: [],
    ligand: [],
  },
};

const $ = (id) => document.getElementById(id);

let _progressTimer = null;

function setProgress(pct, subtitle, activeStep = 0, stepDetails = {}, failedStep = 0) {
  const card = $("progressCard");
  if (!card) return;
  card.hidden = false;
  const clamped = Math.max(0, Math.min(100, Math.round(pct)));
  $("progressPct").textContent = `${clamped}%`;
  $("progressFill").style.width = `${clamped}%`;
  $("progressBar").setAttribute("aria-valuenow", String(clamped));
  $("progressSubtitle").textContent = subtitle || "";

  document.querySelectorAll("#progressSteps li").forEach((li) => {
    const num = Number(li.getAttribute("data-step"));
    const badge = li.querySelector(".step-badge");
    const detail = li.querySelector(".step-detail");
    li.className = "";
    if (failedStep && num === failedStep) {
      li.className = "error";
      badge.textContent = "!";
      if (detail) detail.textContent = stepDetails[num] || "Failed";
    } else if (clamped >= 100 || (activeStep > 0 && num < activeStep)) {
      li.className = "done";
      badge.textContent = "✓";
      if (detail) detail.textContent = stepDetails[num] || "Done";
    } else if (num === activeStep) {
      li.className = "active";
      badge.textContent = String(num);
      if (detail) detail.textContent = stepDetails[num] || "Working…";
    } else {
      badge.textContent = String(num);
      if (detail) detail.textContent = stepDetails[num] || "Pending";
    }
  });
}

function startSimulatedProgress() {
  stopSimulatedProgress();
  const stages = [
    { t: 0, pct: 12, step: 1, msg: "Fetching & cleaning receptor PDB…" },
    { t: 2500, pct: 32, step: 2, msg: "Fetching PubChem CID / SMILES & building 3D ligand (ETKDGv3 + MMFF94)…" },
    { t: 6000, pct: 50, step: 3, msg: "Detecting binding pocket & computing optimal box math…" },
    { t: 10000, pct: 72, step: 4, msg: "Running docking & ranking binding modes…" },
    { t: 20000, pct: 86, step: 5, msg: "Merging best complex & computing RDKit ADMET feasibility…" },
  ];
  const started = Date.now();
  setProgress(stages[0].pct, stages[0].msg, stages[0].step);
  _progressTimer = setInterval(() => {
    const elapsed = Date.now() - started;
    let cur = stages[0];
    for (const st of stages) {
      if (elapsed >= st.t) cur = st;
    }
    const trickle = Math.min(92, cur.pct + Math.floor((elapsed - cur.t) / 4000));
    setProgress(trickle, cur.msg, cur.step);
  }, 800);
}

function stopSimulatedProgress() {
  if (_progressTimer) {
    clearInterval(_progressTimer);
    _progressTimer = null;
  }
}

function renderCompletedProgress(report) {
  stopSimulatedProgress();
  const ap = report.auto_prep_summary || {};
  const rec = ap.receptor || {};
  const lig = (ap.ligands || [])[0] || {};
  const p = rec.pocket || {};
  const best = report.best_pose || {};
  const artCount = Object.keys(report.artifacts || {}).length;
  setProgress(100, `Complete — Run ${report.run_id} finished all 6 steps.`, 7, {
    1: rec.chosen_chain ? `Chain ${rec.chosen_chain} (${rec.protein_atoms} atoms, ${rec.waters_removed} waters stripped)` : "Receptor ready",
    2: lig.name ? `${lig.input_source || "3D SDF"} → ${lig.heavy_atoms} heavy atoms (MMFF E=${lig.mmff_energy_kcal} kcal/mol)` : `${(report.admet_summary || []).length} ligand(s) ready`,
    3: ap.final_box_center ? `Center (${ap.final_box_center.join(", ")}) Å · Box ${(ap.final_box_size || []).join("×")} Å` : "Grid box configured",
    4: `${report.total_poses || 0} pose(s) via ${report.engine_used} · Best: ${best.affinity_kcal ?? "—"} kcal/mol`,
    5: best.ligand ? `${best.ligand} merged · ${(report.admet_summary || []).length} ADMET scorecard(s)` : "Complex & ADMET complete",
    6: `${artCount} artifacts ready (CHARMM-GUI, ADMET, PyMOL, HTML)`,
  });
}

function setStatus(message, kind = "info") {
  const el = $("statusBanner");
  el.hidden = !message;
  el.textContent = message;
  el.className = "status-banner" + (kind === "error" ? " error" : kind === "success" ? " success" : "");
}

function escapeHtml(str) {
  return String(str ?? "")
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

/* -------------------------------------------------------------------------
 * Accessibility Controls (Theme + Text Scale)
 * ---------------------------------------------------------------------- */
function initA11yControls() {
  const html = document.documentElement;
  $("btnThemeToggle").addEventListener("click", () => {
    const isDark = html.getAttribute("data-theme") === "dark";
    html.setAttribute("data-theme", isDark ? "light" : "dark");
    $("btnThemeToggle").setAttribute("aria-pressed", String(!isDark));
    $("themeLabel").textContent = isDark ? "Dark mode" : "Light mode";
  });

  const setFont = (mode, activeId) => {
    html.setAttribute("data-font", mode);
    ["btnFontNormal", "btnFontLarge", "btnFontXL"].forEach((id) => {
      $(id).setAttribute("aria-pressed", String(id === activeId));
    });
  };
  $("btnFontNormal").addEventListener("click", () => setFont("normal", "btnFontNormal"));
  $("btnFontLarge").addEventListener("click", () => setFont("large", "btnFontLarge"));
  $("btnFontXL").addEventListener("click", () => setFont("xl", "btnFontXL"));
}

/* -------------------------------------------------------------------------
 * Live Standard GNINA Protocol Preview
 * ---------------------------------------------------------------------- */
function updateProtocolPreview() {
  const exh = $("exhaustiveness").value || 8;
  const runs = $("numRuns").value || 3;
  const modes = $("numModes").value || 9;
  const cx = Number($("centerX").value || 0).toFixed(3);
  const cy = Number($("centerY").value || 0).toFixed(3);
  const cz = Number($("centerZ").value || 0).toFixed(3);
  const sx = Number($("sizeX").value || 20).toFixed(2);
  const sy = Number($("sizeY").value || 20).toFixed(2);
  const sz = Number($("sizeZ").value || 20).toFixed(2);
  const useAuto = $("useAutobox").checked;
  const autoAdd = $("autoboxAdd").value || 4.0;
  const cnnScoring = $("cnnScoring").value || "rescore";
  const cnnModel = $("cnnModel").value || "crossdock_default2018";
  const seed = $("baseSeed").value || 42;
  const cpu = $("cpuCount").value || 4;

  const boxArgs = useAuto
    ? `--autobox_ligand "reference_ligand.sdf" --autobox_add ${autoAdd}`
    : `--center_x ${cx} --center_y ${cy} --center_z ${cz} --size_x ${sx} --size_y ${sy} --size_z ${sz}`;

  const script = `#!/usr/bin/env bash
# Standard GNINA Multi-Run Docking Protocol (McNutt et al., 2021 / 2025)
set -euo pipefail
RECEPTOR="receptor.pdb"
LIGANDS=("aspirin.sdf" "ibuprofen.sdf" "caffeine.sdf")
mkdir -p gnina_runs

for LIG in "\${LIGANDS[@]}"; do
  STEM="$(basename "\${LIG}" .sdf)"
  for RUN in $(seq 1 ${runs}); do
    SEED=$(( ${seed} + RUN - 1 ))
    gnina -r "\${RECEPTOR}" -l "\${LIG}" \\
      ${boxArgs} \\
      --exhaustiveness ${exh} --num_modes ${modes} \\
      --cnn_scoring ${cnnScoring} --cnn ${cnnModel} \\
      --cpu ${cpu} --seed "\${SEED}" \\
      -o "gnina_runs/\${STEM}_run\${RUN}.sdf" \\
      --log "gnina_runs/\${STEM}_run\${RUN}.log"
  done
done`;
  $("protocolPreview").textContent = script;
}

/* -------------------------------------------------------------------------
 * Metadata & References Loading
 * ---------------------------------------------------------------------- */
async function loadMeta() {
  if (state.staticMode) {
    $("envList").innerHTML = `<li class="chip chip-ok">✓ Static Mode: Ready</li><li class="chip chip-neutral">Use One-Link Linux Installer for local docking</li>`;
    try {
      const r = await fetch("references.json");
      if (r.ok) renderReferences(await r.json());
    } catch (_) {}
    return;
  }
  try {
    const res = await fetch("/api/meta", { cache: "no-store" });
    const ct = res.headers.get("content-type") || "";
    if (!res.ok || !ct.includes("application/json")) throw new Error("no backend");
    const data = await res.json();
    const tools = data.tools || {};
    const list = $("envList");
    const items = [
      { label: "GNINA (native)", val: tools.gnina },
      { label: "GNINA (WSL)", val: tools.wsl_gnina },
      { label: "AutoDock Vina", val: tools.vina },
      { label: "OpenBabel", val: tools.obabel },
    ];
    list.innerHTML = items
      .map(
        (it) =>
          `<li class="chip ${it.val ? "chip-ok" : "chip-warn"}">${it.val ? "✓" : "○"} ${escapeHtml(it.label)}: ${it.val ? "Ready" : "Not found"}</li>`
      )
      .join("");
    renderReferences(data.references || []);
  } catch (err) {
    state.staticMode = true;
    $("envList").innerHTML = `<li class="chip chip-ok">✓ Static Mode: Ready</li><li class="chip chip-neutral">Use One-Link Linux Installer for local docking</li>`;
    try {
      const r = await fetch("references.json");
      if (r.ok) renderReferences(await r.json());
    } catch (_) {}
  }
}

function renderReferences(refs) {
  const grid = $("refsGrid");
  if (!refs.length) {
    grid.innerHTML = `<div class="card">No references loaded.</div>`;
    return;
  }
  grid.innerHTML = refs
    .map(
      (r) => `
    <article class="card ref-card">
      <div class="ref-cat">${escapeHtml(r.category)}</div>
      <div class="ref-title">${escapeHtml(r.title)}</div>
      <p class="ref-meta">${escapeHtml(r.authors)} (${escapeHtml(r.year)}). <em>${escapeHtml(r.journal)}</em>.</p>
      <a class="ref-link" href="${escapeHtml(r.url)}" target="_blank" rel="noopener">DOI: ${escapeHtml(r.doi)} ↗</a>
    </article>`
    )
    .join("");
}

/* -------------------------------------------------------------------------
 * Render Full Pipeline Report
 * ---------------------------------------------------------------------- */
function renderReport(report) {
  if (!report || !report.run_id) return;
  state.report = report;

  const best = report.best_pose || {};
  $("resultsSubtitle").textContent = `Run ID: ${report.run_id} · Generated ${new Date(report.generated_at).toLocaleString()}`;

  // Engine callout (+ zero-prep background math summary if present)
  const callout = $("engineCallout");
  callout.hidden = false;
  callout.className = "callout" + (report.engine_used.includes("gnina") ? " ok" : "");
  let noteTxt = report.engine_note || `Engine used: ${report.engine_used}`;
  if (report.auto_prep_summary) {
    const r = report.auto_prep_summary.receptor || {};
    const p = r.pocket || {};
    noteTxt += ` | Auto-Prep: Chain ${r.chosen_chain || "?"} (${r.protein_atoms || 0} atoms), stripped ${r.waters_removed || 0} waters & ${r.solvents_ions_removed || 0} ions/solvents, pocket=${p.detected_ligand || p.mode}, box center (${(report.auto_prep_summary.final_box_center || []).join(", ")}) Å, size (${(report.auto_prep_summary.final_box_size || []).join(" × ")}) Å.`;
  }
  callout.textContent = noteTxt;

  // KPIs
  $("kpiLigand").textContent = best.ligand || "—";
  $("kpiRunMode").textContent = best.ligand ? `Run ${best.run} · Mode ${best.mode} · Seed ${best.seed}` : "No poses";
  $("kpiAffinity").textContent = best.affinity_kcal != null ? `${Number(best.affinity_kcal).toFixed(2)}` : "—";
  if (best.cnn_vs != null) {
    $("kpiCnn").textContent = Number(best.cnn_vs).toFixed(3);
    $("kpiCnnMeta").textContent = `CNNscore ${Number(best.cnn_score).toFixed(3)}`;
  } else {
    $("kpiCnn").textContent = "N/A";
    $("kpiCnnMeta").textContent = "Vina mode (run gnina_protocol.sh for CNN)";
  }
  $("kpiPoses").textContent = report.total_poses ?? 0;
  $("kpiEngine").textContent = `Engine: ${report.engine_used}`;

  // Protocol box
  if (report.gnina_protocol_script) {
    $("protocolPreview").textContent = report.gnina_protocol_script;
  }

  // Poses table
  renderPosesTable(report.ranked_poses || []);

  // ADMET cards
  renderAdmetCards(report.admet_summary || []);

  // Downloads & CHARMM-GUI checklist
  renderDownloads(report);

  // 3D Viewer (prefer open-source 3Dmol.js WebGL; automatic fallback to offline Canvas)
  if (report.viewer_coords) {
    state.viewer.receptor = report.viewer_coords.receptor || [];
    state.viewer.ligand = report.viewer_coords.ligand || [];
    state.viewer.rotX = 0.35;
    state.viewer.rotY = 0.65;
    state.viewer.zoom = 1.0;
  }
  const rid = encodeURIComponent(report.run_id);
  const pdbUrl = state.staticMode ? "sample_dummy_run/best_complex.pdb?v=3" : `/api/artifact/${rid}/best_complex.pdb`;
  fetch(pdbUrl)
    .then((r) => (r.ok ? r.text() : ""))
    .then((pdbTxt) => {
      state.viewer.pdbText = pdbTxt;
      render3DViewer();
    })
    .catch(() => render3DViewer());
}

function renderPosesTable(poses) {
  const filter = ($("poseFilter").value || "").trim().toLowerCase();
  const rows = filter ? poses.filter((p) => String(p.ligand).toLowerCase().includes(filter)) : poses;
  const tbody = $("posesTbody");
  if (!rows.length) {
    tbody.innerHTML = `<tr><td colspan="7" class="empty-cell">No matching poses.</td></tr>`;
    return;
  }
  tbody.innerHTML = rows
    .map(
      (p) => `
    <tr class="${p.rank === 1 ? "top-row" : ""}">
      <td>${p.rank}${p.rank === 1 ? " ★" : ""}</td>
      <td>${escapeHtml(p.ligand)}</td>
      <td>${p.run}</td>
      <td>${p.mode}</td>
      <td>${p.affinity_kcal != null ? Number(p.affinity_kcal).toFixed(2) : "—"}</td>
      <td>${p.cnn_score != null ? Number(p.cnn_score).toFixed(3) : "N/A"}</td>
      <td>${p.cnn_vs != null ? Number(p.cnn_vs).toFixed(3) : "N/A"}</td>
    </tr>`
    )
    .join("");
}

function verdictIcon(level) {
  if (level === "success") return "✓";
  if (level === "warning") return "!";
  return "✕";
}

function renderAdmetCards(items) {
  const container = $("admetCards");
  if (!items.length) {
    container.innerHTML = `<div class="card empty-cell">No ADMET results available.</div>`;
    return;
  }
  container.innerHTML = items
    .map((a) => {
      const badgeCls =
        a.feasibility_level === "success"
          ? "badge-success"
          : a.feasibility_level === "warning"
            ? "badge-warning"
            : "badge-danger";
      const strengthsHtml = (a.strengths || [])
        .map((s) => `<li class="strength-item">✓ ${escapeHtml(s)}</li>`)
        .join("");
      const flagsHtml = (a.flags || [])
        .map((f) => `<li class="flag-item">! ${escapeHtml(f)}</li>`)
        .join("");
      return `
      <article class="card">
        <div class="admet-card-head">
          <div>
            <h3>${escapeHtml(a.name)}</h3>
            <p class="smiles-line">${escapeHtml(a.smiles)}</p>
          </div>
          <span class="badge ${badgeCls}">${verdictIcon(a.feasibility_level)} ${escapeHtml(a.feasibility_verdict)}</span>
        </div>
        <div class="metrics-grid">
          <div class="metric-box"><span>MW</span><strong>${a.mw} Da</strong></div>
          <div class="metric-box"><span>LogP</span><strong>${a.logp}</strong></div>
          <div class="metric-box"><span>TPSA</span><strong>${a.tpsa} Å²</strong></div>
          <div class="metric-box"><span>QED</span><strong>${a.qed}</strong></div>
          <div class="metric-box"><span>HBD / HBA</span><strong>${a.hbd} / ${a.hba}</strong></div>
          <div class="metric-box"><span>Ro5 Viol.</span><strong>${a.lipinski_violations} (${a.lipinski_pass ? "Pass" : "Fail"})</strong></div>
          <div class="metric-box"><span>Veber</span><strong>${a.veber_pass ? "Pass" : "Fail"}</strong></div>
          <div class="metric-box"><span>Egan</span><strong>${a.egan_pass ? "Pass" : "Fail"}</strong></div>
          <div class="metric-box"><span>PAINS</span><strong>${(a.pains_alerts || []).length} alerts</strong></div>
        </div>
        <ul class="pill-list">${strengthsHtml}${flagsHtml}</ul>
        <p class="env-note" style="margin-top:0.55rem">${escapeHtml(a.note || "")}</p>
      </article>`;
    })
    .join("");
}

function renderDownloads(report) {
  const rid = encodeURIComponent(report.run_id);
  const dlUrl = (file) => state.staticMode ? `sample_dummy_run/${file}` : `/api/artifact/${rid}/${file}?download=1`;
  const viewUrl = (file) => state.staticMode ? `sample_dummy_run/${file}` : `/api/artifact/${rid}/${file}`;
  const items = [
    ["best_complex.pdb", "Best Complex (PDB for CHARMM-GUI)"],
    ["best_ligand.sdf", "Best Ligand Pose (SDF)"],
    ["view_complex.pml", "PyMOL Interactive Script (.pml)"],
    ["pymol_complex_viewer.py", "PyMOL Headless Script (.py)"],
    ["gnina_protocol.sh", "Standard GNINA Protocol (.sh)"],
    ["ranked_poses.csv", "Ranked Docking Poses (.csv)"],
    ["charmm_gui_config.json", "CHARMM-GUI Config (.json)"],
    ["charmm_gui_checklist.md", "CHARMM-GUI Checklist (.md)"],
    ["admetlab3_batch.smi", "ADMETlab 3.0 Batch (.smi)"],
    ["deeppk_batch.smi", "BioSig Deep-PK Batch (.smi)"],
    ["pkcsm_batch.smi", "BioSig pkCSM Batch (.smi)"],
    ["admet_report.json", "Local ADMET Report (.json)"],
    ["summary_report.html", "Standalone HTML Report"],
    ["pipeline_report.json", "Full Pipeline JSON"],
  ];
  $("downloadGrid").innerHTML = items
    .map(
      ([file, label]) =>
        `<a class="dl-item" href="${dlUrl(file)}" download="${escapeHtml(file)}"><span>${escapeHtml(label)}</span><span aria-hidden="true">↓</span></a>`
    )
    .join("");

  // Hook server handoff buttons
  const hook = (elId, file) => {
    const el = $(elId);
    el.href = dlUrl(file);
    el.hidden = false;
  };
  hook("dlAdmetlab", "admetlab3_batch.smi");
  hook("dlDeeppk", "deeppk_batch.smi");
  hook("dlPkcsm", "pkcsm_batch.smi");
  hook("dlPymolPml", "view_complex.pml");
  hook("dlPymolPy", "pymol_complex_viewer.py");

  fetch(viewUrl("view_complex.pml"))
    .then((r) => (r.ok ? r.text() : ""))
    .then((txt) => {
      if (txt) {
        $("pymolPreview").textContent = txt;
        $("pymolPreview").hidden = false;
      }
    })
    .catch(() => {});

  // Fetch checklist markdown preview
  fetch(viewUrl("charmm_gui_checklist.md"))
    .then((r) => (r.ok ? r.text() : ""))
    .then((txt) => {
      if (txt) {
        $("checklistPreview").textContent = txt;
        $("checklistBox").hidden = false;
      }
    })
    .catch(() => {});
}

/* -------------------------------------------------------------------------
 * Offline 3D Canvas Viewer (Pointer drag + wheel zoom)
 * ---------------------------------------------------------------------- */
const ELEM_COLORS = {
  C: "#38bdf8",
  N: "#818cf8",
  O: "#f87171",
  S: "#facc15",
  P: "#fb923c",
  F: "#4ade80",
  Cl: "#22c55e",
  H: "#cbd5e1",
};

function drawComplex() {
  const canvas = $("complexCanvas");
  const ctx = canvas.getContext("2d");
  const w = canvas.width;
  const h = canvas.height;
  ctx.fillStyle = "#0f172a";
  ctx.fillRect(0, 0, w, h);

  const rec = state.viewer.receptor;
  const lig = state.viewer.ligand;
  if (!rec.length && !lig.length) {
    ctx.fillStyle = "#94a3b8";
    ctx.font = "14px system-ui, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText("Run docking to preview the best 3D receptor–ligand complex.", w / 2, h / 2);
    return;
  }

  // Compute centroid across both sets
  const all = rec.concat(lig);
  let cx = 0, cy = 0, cz = 0;
  for (const a of all) { cx += a.x; cy += a.y; cz += a.z; }
  cx /= all.length; cy /= all.length; cz /= all.length;

  let maxR = 1;
  for (const a of all) {
    const d = Math.hypot(a.x - cx, a.y - cy, a.z - cz);
    if (d > maxR) maxR = d;
  }
  const scale = (Math.min(w, h) * 0.42 * state.viewer.zoom) / maxR;
  const cosY = Math.cos(state.viewer.rotY), sinY = Math.sin(state.viewer.rotY);
  const cosX = Math.cos(state.viewer.rotX), sinX = Math.sin(state.viewer.rotX);

  const project = (a) => {
    const x0 = a.x - cx, y0 = a.y - cy, z0 = a.z - cz;
    const x1 = x0 * cosY + z0 * sinY;
    const z1 = -x0 * sinY + z0 * cosY;
    const y2 = y0 * cosX - z1 * sinX;
    const z2 = y0 * sinX + z1 * cosX;
    const persp = 1 / (1 - z2 * 0.012);
    return {
      sx: w / 2 + x1 * scale * persp,
      sy: h / 2 - y2 * scale * persp,
      z: z2,
      e: a.e,
    };
  };

  // Draw receptor CA trace lines
  const caAtoms = rec.filter((a) => a.a === "CA");
  if (caAtoms.length > 1) {
    ctx.strokeStyle = "rgba(148, 163, 184, 0.55)";
    ctx.lineWidth = 2.4;
    ctx.beginPath();
    caAtoms.forEach((a, i) => {
      const p = project(a);
      if (i === 0) ctx.moveTo(p.sx, p.sy);
      else ctx.lineTo(p.sx, p.sy);
    });
    ctx.stroke();
  }

  // Draw PyMOL-style polar/close contacts (<= 3.5 A) between ligand and receptor
  if (state.viewer.showContacts && lig.length && rec.length) {
    ctx.save();
    ctx.setLineDash([4, 3]);
    ctx.strokeStyle = "rgba(251, 191, 36, 0.9)";
    ctx.lineWidth = 1.6;
    for (const la of lig) {
      if (la.e === "H") continue;
      for (const ra of rec) {
        if (ra.e === "H") continue;
        const dist = Math.hypot(la.x - ra.x, la.y - ra.y, la.z - ra.z);
        if (dist <= 3.5) {
          const pl = project(la);
          const pr = project(ra);
          ctx.beginPath();
          ctx.moveTo(pl.sx, pl.sy);
          ctx.lineTo(pr.sx, pr.sy);
          ctx.stroke();
        }
      }
    }
    ctx.restore();
  }

  // Draw ligand covalent bonds (simple distance threshold <= 1.9 A)
  ctx.strokeStyle = "rgba(56, 189, 248, 0.85)";
  ctx.lineWidth = 2.2;
  for (let i = 0; i < lig.length; i++) {
    if (lig[i].e === "H") continue;
    for (let j = i + 1; j < lig.length; j++) {
      if (lig[j].e === "H") continue;
      const d = Math.hypot(lig[i].x - lig[j].x, lig[i].y - lig[j].y, lig[i].z - lig[j].z);
      if (d <= 1.9) {
        const p1 = project(lig[i]);
        const p2 = project(lig[j]);
        ctx.beginPath();
        ctx.moveTo(p1.sx, p1.sy);
        ctx.lineTo(p2.sx, p2.sy);
        ctx.stroke();
      }
    }
  }

  // Draw depth-sorted atoms
  const drawables = [];
  for (const a of rec) drawables.push({ ...project(a), kind: "rec", r: a.a === "CA" ? 4.2 : 2.3 });
  for (const a of lig) drawables.push({ ...project(a), kind: "lig", r: a.e === "H" ? 3.2 : 5.8 });
  drawables.sort((a, b) => a.z - b.z);

  for (const d of drawables) {
    ctx.beginPath();
    ctx.arc(d.sx, d.sy, d.r * Math.min(1.5, Math.max(0.7, state.viewer.zoom * 0.85)), 0, Math.PI * 2);
    if (d.kind === "rec") {
      ctx.fillStyle = "rgba(100, 116, 139, 0.72)";
      ctx.fill();
    } else {
      ctx.fillStyle = ELEM_COLORS[d.e] || "#38bdf8";
      ctx.fill();
      ctx.strokeStyle = "#ffffff";
      ctx.lineWidth = 0.8;
      ctx.stroke();
    }
  }
}

function render3DViewer() {
  const molEl = $("viewer3dmol");
  const canvasEl = $("complexCanvas");
  const labelEl = $("viewerEngineLabel");

  if (typeof window.$3Dmol !== "undefined" && state.viewer.pdbText) {
    molEl.hidden = false;
    canvasEl.hidden = true;
    if (labelEl) labelEl.textContent = "3Dmol.js WebGL (BSD-3-Clause)";

    if (!state.viewer.glViewer) {
      state.viewer.glViewer = window.$3Dmol.createViewer(molEl, { backgroundColor: "#0f172a" });
    }
    const v = state.viewer.glViewer;
    v.clear();
    v.addModel(state.viewer.pdbText, "pdb");

    // Receptor: translucent slate cartoon + pocket sticks
    v.setStyle({ not: { resn: "LIG" } }, { cartoon: { color: "#94a3b8", opacity: 0.85 } });
    v.addStyle({ byres: true, within: { distance: 5.0, sel: { resn: "LIG" } }, not: { resn: "LIG" } }, {
      stick: { colorscheme: "Jmol", radius: 0.14 },
    });

    // Ligand: cyan CPK sticks
    v.setStyle({ resn: "LIG" }, { stick: { colorscheme: "cyanCarbon", radius: 0.24 } });

    // Optional translucent surface
    if (state.viewer.showSurface) {
      v.addSurface(window.$3Dmol.SurfaceType.VDW, { opacity: 0.35, color: "#38bdf8" }, { not: { resn: "LIG" } });
    }

    // Optional polar/close contacts (<= 3.5 A)
    if (state.viewer.showContacts) {
      const ligAtoms = v.selectedAtoms({ resn: "LIG" });
      const recAtoms = v.selectedAtoms({ not: { resn: "LIG" } });
      for (const la of ligAtoms) {
        if (la.elem === "H") continue;
        for (const ra of recAtoms) {
          if (ra.elem === "H") continue;
          const d = Math.hypot(la.x - ra.x, la.y - ra.y, la.z - ra.z);
          if (d <= 3.5) {
            v.addCylinder({
              start: { x: la.x, y: la.y, z: la.z },
              end: { x: ra.x, y: ra.y, z: ra.z },
              radius: 0.04,
              color: "#fbbf24",
              dashed: true,
            });
          }
        }
      }
    }

    v.zoomTo({ resn: "LIG" });
    v.zoom(0.85);
    v.render();
    return;
  }

  // Offline fallback to pure HTML5 Canvas viewer
  molEl.hidden = true;
  canvasEl.hidden = false;
  if (labelEl) labelEl.textContent = "Offline Canvas 3D (No CDN needed)";
  drawComplex();
}

function initViewerControls() {
  const canvas = $("complexCanvas");
  canvas.addEventListener("pointerdown", (e) => {
    state.viewer.dragging = true;
    state.viewer.lastX = e.clientX;
    state.viewer.lastY = e.clientY;
    canvas.setPointerCapture(e.pointerId);
  });
  canvas.addEventListener("pointermove", (e) => {
    if (!state.viewer.dragging) return;
    const dx = e.clientX - state.viewer.lastX;
    const dy = e.clientY - state.viewer.lastY;
    state.viewer.rotY += dx * 0.01;
    state.viewer.rotX += dy * 0.01;
    state.viewer.lastX = e.clientX;
    state.viewer.lastY = e.clientY;
    drawComplex();
  });
  canvas.addEventListener("pointerup", () => { state.viewer.dragging = false; });
  canvas.addEventListener("wheel", (e) => {
    e.preventDefault();
    state.viewer.zoom = Math.max(0.5, Math.min(3.5, state.viewer.zoom * (e.deltaY > 0 ? 0.92 : 1.08)));
    drawComplex();
  }, { passive: false });
  $("btnResetView").addEventListener("click", () => {
    state.viewer.rotX = 0.35;
    state.viewer.rotY = 0.65;
    state.viewer.zoom = 1.0;
    render3DViewer();
  });
  $("btnStyleCartoon").addEventListener("click", () => {
    state.viewer.showSurface = false;
    $("btnStyleCartoon").setAttribute("aria-pressed", "true");
    $("btnStyleSurface").setAttribute("aria-pressed", "false");
    render3DViewer();
  });
  $("btnStyleSurface").addEventListener("click", () => {
    state.viewer.showSurface = !state.viewer.showSurface;
    $("btnStyleSurface").setAttribute("aria-pressed", String(state.viewer.showSurface));
    $("btnStyleCartoon").setAttribute("aria-pressed", String(!state.viewer.showSurface));
    render3DViewer();
  });
  $("btnToggleHbonds").addEventListener("click", () => {
    state.viewer.showContacts = !state.viewer.showContacts;
    $("btnToggleHbonds").setAttribute("aria-pressed", String(state.viewer.showContacts));
    render3DViewer();
  });
  $("btnCopyPymol").addEventListener("click", async () => {
    const txt = $("pymolPreview").textContent;
    if (!txt) {
      setStatus("Run the pipeline first to generate the PyMOL script.", "error");
      return;
    }
    await navigator.clipboard.writeText(txt);
    setStatus("PyMOL view_complex.pml script copied to clipboard.", "success");
  });
}

/* -------------------------------------------------------------------------
 * Pipeline Execution Handlers
 * ---------------------------------------------------------------------- */
function readFileAsText(file) {
  return new Promise((resolve, reject) => {
    const reader = new FileReader();
    reader.onload = () => resolve({ name: file.name, content: reader.result, is_base64: false });
    reader.onerror = reject;
    reader.readAsText(file);
  });
}

async function runDummyModel() {
  const btn = $("btnRunDummy");
  btn.disabled = true;
  startSimulatedProgress();
  setStatus("Running fast dummy model (12-residue pocket + Aspirin, Ibuprofen, Caffeine)…");
  try {
    if (!state.staticMode) {
      const res = await fetch("/api/run-dummy", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ exhaustiveness: 4, num_runs: 2, num_modes: 5, box_size: 18.0, production_ns: 0.01 }),
      });
      const ct = res.headers.get("content-type") || "";
      if (ct.includes("application/json")) {
        const data = await res.json();
        if (!res.ok) throw new Error(data.error || "Dummy run failed");
        renderReport(data);
        renderCompletedProgress(data);
        setStatus(`Dummy test completed (${data.total_poses} poses ranked via ${data.engine_used}). Best complex: ${data.best_pose?.ligand || "—"}.`, "success");
        $("section-results").scrollIntoView({ behavior: "smooth" });
        return;
      }
      state.staticMode = true;
    }

    const sRes = await fetch("sample_dummy_run/pipeline_report.json?v=6", { cache: "no-store" });
    if (!sRes.ok) throw new Error("Static dummy dataset could not be loaded.");
    const sData = await sRes.json();
    renderReport(sData);
    renderCompletedProgress(sData);
    setStatus(
      `Static Web Mode: Loaded real benchmark (${sData.run_id} — ${sData.total_poses} pose(s); best complex: ${sData.best_pose?.ligand || "—"} at ${sData.best_pose?.affinity_kcal ?? "—"} kcal/mol via ${sData.engine_used}).`,
      "success"
    );
    $("section-results").scrollIntoView({ behavior: "smooth" });
  } catch (err) {
    stopSimulatedProgress();
    setProgress(0, `Error: ${err.message}`, 0, { 1: err.message }, 1);
    setStatus(`Error: ${err.message}`, "error");
  } finally {
    btn.disabled = false;
  }
}

async function runCustomPipeline(ev) {
  ev.preventDefault();
  const ligRaw = ($("ligandText").value || "").trim();
  if (ligRaw) {
    const lines = ligRaw.split(/\r?\n/).map((s) => s.trim()).filter(Boolean);
    for (const ln of lines) {
      if (/^[A-Za-z\s-]+$/.test(ln)) {
        setProgress(0, "Invalid ligand input — plain ligand names are disabled.", 0, { 2: `Rejected '${ln}': enter a PubChem CID (e.g. 171548) or SMILES` }, 2);
        setStatus(`Ligand names are disabled ('${ln}'). Enter a numeric PubChem CID (e.g. 171548 for Biotin, 2244 for Aspirin) or a valid SMILES string.`, "error");
        $("progressCard").scrollIntoView({ behavior: "smooth" });
        return;
      }
    }
  }
  const btn = $("btnRunCustom");
  btn.disabled = true;
  startSimulatedProgress();
  $("progressCard").scrollIntoView({ behavior: "smooth" });
  setStatus("Executing docking, best-complex merge, local ADMET pre-screen, and CHARMM-GUI prep…");
  try {
    if (state.staticMode) {
      stopSimulatedProgress();
      updateProtocolPreview();
      setProgress(100, "Static mode: Standard GNINA protocol updated locally.", 6);
      setStatus(
        "Static Web Mode: Updated your Standard GNINA Protocol script below. Live docking runs require the Cloud Run or local Python backend.",
        "info"
      );
      $("section-protocol").scrollIntoView({ behavior: "smooth" });
      return;
    }

    const recInput = $("receptorFile");
    const ligInput = $("ligandFiles");
    const recUpload = recInput.files[0] ? await readFileAsText(recInput.files[0]) : null;
    const ligUploads = [];
    for (const f of ligInput.files) {
      ligUploads.push(await readFileAsText(f));
    }

    const mdEngines = Array.from(document.querySelectorAll('input[name="mdEngine"]:checked')).map((el) => el.value);

    const payload = {
      docking: {
        pdb_id: ($("pdbId").value || "").trim(),
        receptor_chain: ($("receptorChain").value || "").trim(),
        ligand_text: ($("ligandText").value || "").trim(),
        auto_box_math: $("autoBoxMath").checked,
        receptor_upload: recUpload,
        ligand_uploads: ligUploads,
        exhaustiveness: Number($("exhaustiveness").value || 8),
        num_runs: Number($("numRuns").value || 3),
        num_modes: Number($("numModes").value || 9),
        center_x: Number($("centerX").value || 0),
        center_y: Number($("centerY").value || 0),
        center_z: Number($("centerZ").value || 0),
        size_x: Number($("sizeX").value || 20),
        size_y: Number($("sizeY").value || 20),
        size_z: Number($("sizeZ").value || 20),
        use_autobox: $("useAutobox").checked,
        autobox_add: Number($("autoboxAdd").value || 4),
        cnn_scoring: $("cnnScoring").value,
        cnn_model: $("cnnModel").value,
        base_seed: Number($("baseSeed").value || 42),
        engine: $("engineSelect").value,
        cpu: Number($("cpuCount").value || 4),
      },
      charmm: {
        module: $("cgModule").value,
        protein_force_field: $("cgProteinFF").value,
        ligand_force_field: $("cgLigandFF").value,
        water_model: $("cgWater").value,
        box_shape: $("cgBoxShape").value,
        edge_distance_angstrom: Number($("cgPadding").value || 10),
        ion_type: $("cgIonType").value,
        ion_concentration_m: Number($("cgIonConc").value || 0.15),
        ion_placement: $("cgIonMethod").value,
        system_ph: Number($("cgPH").value || 7.4),
        md_engines: mdEngines.length ? mdEngines : ["GROMACS"],
        temperature_k: Number($("cgTemp").value || 303.15),
        equilibration_ensemble: $("cgEnsemble").value,
        hmr_enabled: $("cgHmr").checked,
        production_ns: Number($("cgProdNs").value || 100),
      },
    };

    const res = await fetch("/api/run", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload),
    });
    const ct = res.headers.get("content-type") || "";
    if (!ct.includes("application/json")) {
      state.staticMode = true;
      updateProtocolPreview();
      setStatus(
        "Static Web Mode: Updated your Standard GNINA Protocol script below. Live docking runs require the local Python backend (`python3 app.py`).",
        "info"
      );
      $("section-protocol").scrollIntoView({ behavior: "smooth" });
      return;
    }
    const data = await res.json();
    if (!res.ok) throw new Error(data.error || "Pipeline failed");
    renderReport(data);
    renderCompletedProgress(data);
    setStatus(`Pipeline run ${data.run_id} finished (${data.total_poses} poses ranked).`, "success");
    $("section-results").scrollIntoView({ behavior: "smooth" });
  } catch (err) {
    stopSimulatedProgress();
    setProgress(0, `Error: ${err.message}`, 0, { 2: err.message }, 2);
    setStatus(`Error: ${err.message}`, "error");
  } finally {
    btn.disabled = false;
  }
}

/* -------------------------------------------------------------------------
 * Live Option B (GNINA Pro) 2x Compute Cost Estimator
 * Rates: Cloud Run us-central1 request-based ($0.000024/vCPU-s, $0.0000025/GiB-s)
 * ---------------------------------------------------------------------- */
function updateProCostEstimate() {
  const exh = Math.max(1, Number($("exhaustiveness")?.value || 8));
  const runs = Math.max(1, Number($("numRuns")?.value || 1));
  const ligLines = ($("ligandText")?.value || "").split(/\r?\n/).map((s) => s.trim()).filter(Boolean);
  const fileCount = $("ligandFiles")?.files?.length || 0;
  const nLig = Math.max(1, ligLines.length + fileCount);

  const vcpu = 4, gib = 8;
  const ratePerSec = vcpu * 0.000024 + gib * 0.0000025; // $0.000116 / sec
  const estSec = 120 * nLig * runs * Math.max(0.25, exh / 8.0);
  const rawUsd = estSec * ratePerSec + 0.40 / 1_000_000;
  const price2x = rawUsd * 2.0;

  const estEl = $("proPriceEstimate");
  const brkEl = $("proCostBreakdown");
  if (estEl) estEl.innerHTML = `$${price2x.toFixed(price2x < 0.1 ? 3 : 2)} <span class="opt">/ est. run</span>`;
  if (brkEl) {
    brkEl.innerHTML = `${nLig} lig × ${runs} run(s) × exh ${exh} (~${Math.round(estSec)}s) · Raw GCP est.: <strong>$${rawUsd.toFixed(4)}</strong> × <strong>2.0</strong> markup = <strong>$${price2x.toFixed(4)}</strong> (us-central1). Recommended: <strong>₹420 (~$5) prepaid credit packs via Razorpay</strong>.`;
  }
}

/* -------------------------------------------------------------------------
 * Init
 * ---------------------------------------------------------------------- */
document.addEventListener("DOMContentLoaded", async () => {
  initA11yControls();
  initViewerControls();
  updateProtocolPreview();
  updateProCostEstimate();
  drawComplex();

  ["exhaustiveness", "numRuns", "numModes", "centerX", "centerY", "centerZ", "sizeX", "sizeY", "sizeZ", "useAutobox", "autoboxAdd", "cnnScoring", "cnnModel", "baseSeed", "cpuCount", "ligandText", "ligandFiles"].forEach((id) => {
    if (!$(id)) return;
    $(id).addEventListener("input", () => { updateProtocolPreview(); updateProCostEstimate(); });
    $(id).addEventListener("change", () => { updateProtocolPreview(); updateProCostEstimate(); });
  });

  $("btnPickFree")?.addEventListener("click", () => {
    $("engineSelect").value = "vina";
    setStatus("Selected Option A (Free Tier — AutoDock Vina v1.2.7, $0.00 / run).", "success");
    $("section-setup").scrollIntoView({ behavior: "smooth" });
  });
  $("btnPickPro")?.addEventListener("click", () => {
    $("engineSelect").value = "gnina";
    setStatus("Selected Option B (Pro GNINA v1.3 CNN — 2× estimated compute cost). Requires Pro GNINA backend (`Dockerfile.gnina`) & Stripe billing when enabled.", "info");
    $("section-setup").scrollIntoView({ behavior: "smooth" });
  });
  $("btnCheckoutPro")?.addEventListener("click", async () => {
    try {
      const res = await fetch("/api/razorpay/create-order", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          amount_inr: 420,
          num_ligands: Math.max(1, ($("ligandText").value || "").split(/\r?\n/).filter(Boolean).length),
          num_runs: Number($("numRuns").value || 1),
          exhaustiveness: Number($("exhaustiveness").value || 8),
        }),
      });
      const data = await res.json();
      if (res.status === 200 && data.order_id && typeof window.Razorpay !== "undefined") {
        const rzp = new window.Razorpay({
          key: data.key_id,
          amount: data.amount,
          currency: data.currency,
          order_id: data.order_id,
          name: "GNINA Docking & MD Studio",
          description: "Pro GNINA Credit Pack (2× compute cost)",
          handler: async function (resp) {
            const vr = await fetch("/api/razorpay/verify", {
              method: "POST",
              headers: { "Content-Type": "application/json" },
              body: JSON.stringify(resp),
            });
            const vd = await vr.json();
            if (vd.verified) {
              setStatus(`Payment verified (${vd.payment_id}). Pro GNINA credits activated!`, "success");
            } else {
              setStatus(`Payment verification failed: ${vd.error || "Unknown error"}`, "error");
            }
          },
        });
        rzp.open();
        return;
      }
      setStatus(data.message || "Razorpay setup required before live payments.", "info");
    } catch (_) {
      setStatus("Razorpay uses RAZORPAY_KEY_ID & RAZORPAY_KEY_SECRET in Google Cloud Secret Manager on Cloud Run.", "info");
    }
  });

  $("btnCopyProtocol").addEventListener("click", async () => {
    await navigator.clipboard.writeText($("protocolPreview").textContent);
    setStatus("Standard GNINA protocol copied to clipboard.", "success");
  });

  $("btnRunDummy").addEventListener("click", runDummyModel);
  $("pipelineForm").addEventListener("submit", runCustomPipeline);
  $("btnResetDefaults").addEventListener("click", () => {
    $("pipelineForm").reset();
    updateProtocolPreview();
    setStatus("All docking and CHARMM-GUI fields reset to standard defaults.");
  });
  $("poseFilter").addEventListener("input", () => {
    if (state.report) renderPosesTable(state.report.ranked_poses || []);
  });

  await loadMeta();
  // Auto-load latest completed run (skip /api entirely on static hosts to avoid 404 noise)
  if (!state.staticMode) {
    try {
      const res = await fetch("/api/latest-report", { cache: "no-store" });
      const ct = res.headers.get("content-type") || "";
      if (res.ok && ct.includes("application/json")) {
        const data = await res.json();
        if (data && data.run_id) {
          renderReport(data);
          return;
        }
      }
      state.staticMode = true;
    } catch (_) {
      state.staticMode = true;
    }
  }
  try {
    const res = await fetch("sample_dummy_run/pipeline_report.json?v=3");
    if (res.ok) {
      const data = await res.json();
      if (data && data.run_id) renderReport(data);
    }
  } catch (__) {}
});
