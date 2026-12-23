const state = {
  batch: null,
  scored: null,
  pca: null,
  scoreFilter: "all",
  scoreSortKey: "rank",
  scoreSortDir: 1,
  sortKey: "name",
  sortDir: 1,
  filter: "all",
  viewers: {},
  complex: null,
  complexBox: null,
  complexOpenSteps: [],
  groupsTouched: false,
};

const statusEl = document.getElementById("status");
const tooltip = document.getElementById("tooltip");

function showStatus(message, kind = "") {
  statusEl.hidden = !message;
  statusEl.textContent = message || "";
  statusEl.className = `banner ${kind}`.trim();
  if (message) statusEl.scrollIntoView({ behavior: "smooth", block: "nearest" });
}

function setBusy(button, busy, label) {
  if (!button) return;
  if (busy) {
    button.dataset.label = button.textContent;
    button.textContent = label || "Working…";
    button.disabled = true;
  } else {
    button.textContent = button.dataset.label || button.textContent;
    button.disabled = false;
  }
}

async function api(url, options = {}) {
  const response = await fetch(url, options);
  const contentType = response.headers.get("content-type") || "";
  const payload = contentType.includes("application/json") ? await response.json() : await response.text();
  if (!response.ok) {
    const detail = payload && payload.detail ? payload.detail : payload;
    throw new Error(typeof detail === "string" ? detail : JSON.stringify(detail));
  }
  return payload;
}

function downloadBlob(blob, filename) {
  const url = URL.createObjectURL(blob);
  const link = document.createElement("a");
  link.href = url;
  link.download = filename;
  link.click();
  URL.revokeObjectURL(url);
}

function escapeHtml(value) {
  return String(value ?? "")
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll(">", "&gt;")
    .replaceAll('"', "&quot;");
}

function badge(text, pass) {
  return `<span class="badge ${pass ? "pass" : "fail"}">${escapeHtml(text)}</span>`;
}

function metricCards(descriptors) {
  const items = [
    ["MW", `${descriptors.molecular_weight} Da`],
    ["LogP", descriptors.logp],
    ["TPSA", `${descriptors.tpsa} Å²`],
    ["HBD", descriptors.hbd],
    ["HBA", descriptors.hba],
    ["Rotatable bonds", descriptors.rotatable_bonds],
    ["Heavy atoms", descriptors.heavy_atoms],
    ["Rings", descriptors.ring_count],
  ];
  return `<div class="cards">${items.map(([label, value]) =>
    `<div class="metric"><span>${label}</span><strong>${value}</strong></div>`
  ).join("")}</div>`;
}

function ruleList(rules) {
  return rules.map((rule) =>
    `<div class="rule"><span>${escapeHtml(rule.label)}</span><strong>${rule.passed ? "PASS" : "FAIL"}</strong></div>`
  ).join("");
}

function dockingRuleList(rules) {
  return (rules || []).map((rule) => `
    <div class="rule docking-rule ${rule.passed ? "pass" : "fail"}">
      <div class="rule-head">
        <span>${escapeHtml(rule.label)}</span>
        <strong>${rule.passed ? "PASS" : "FAIL"}</strong>
      </div>
      <p class="rule-measure">${escapeHtml(rule.comparison || "")}</p>
      <p class="rule-why">${escapeHtml(rule.explanation || "")}</p>
    </div>
  `).join("");
}

function failedDockingPanel(docking) {
  const failed = docking.failed || (docking.rules || []).filter((rule) => !rule.passed);
  if (!failed.length) {
    return `<p class="flag-ok">All docking-oriented checks passed. These filters flag ligand properties that commonly complicate pose sampling, pocket fit, or desolvation; they do not predict binding.</p>`;
  }
  return `
    <section class="flag-panel" aria-live="polite">
      <h3>Why these docking flags triggered</h3>
      <p class="muted">Each failed check shows the measured value against the docking threshold and why that property matters before docking.</p>
      ${failed.map((rule) => `
        <article class="flag-item">
          <div class="rule-head">
            <strong>${escapeHtml(rule.label)}</strong>
            ${badge("FAIL", false)}
          </div>
          <p class="rule-measure">${escapeHtml(rule.comparison || "")}</p>
          <p class="rule-why">${escapeHtml(rule.explanation || "")}</p>
        </article>
      `).join("")}
    </section>
  `;
}

function batchFlagCell(row) {
  const rules = row.docking_rules || [];
  const failed = rules.filter((rule) => !rule.passed);
  if (!failed.length) {
    return `<div class="flag-cell">${badge("No flags", true)}</div>`;
  }
  return `
    <div class="flag-cell">
      <div class="flag-badges">
        ${failed.map((rule) => badge(rule.label, false)).join("")}
      </div>
      <details class="flag-details">
        <summary>${failed.length} flag${failed.length === 1 ? "" : "s"} · why they matter</summary>
        ${failed.map((rule) => `
          <article class="flag-item">
            <strong>${escapeHtml(rule.label)}</strong>
            <p class="rule-measure">${escapeHtml(rule.comparison || "")}</p>
            <p class="rule-why">${escapeHtml(rule.explanation || "")}</p>
          </article>
        `).join("")}
      </details>
    </div>
  `;
}

function batchCards(rows) {
  return `
    <div class="batch-cards">
      ${rows.map((row) => `
        <article class="batch-card">
          <strong class="batch-card-name">${escapeHtml(row.name)}</strong>
          <div class="batch-card-head">
            <div class="thumb">${row.svg || ""}</div>
            <div>
              <p class="meta">MW ${row.molecular_weight} · LogP ${row.logp} · TPSA ${row.tpsa}</p>
              <p class="meta">Lipinski ${row.passes_lipinski ? "Pass" : "Fail"} (${row.lipinski_violations})</p>
            </div>
          </div>
          ${batchFlagCell(row)}
          <p class="smiles">${escapeHtml(row.smiles)}</p>
          <button type="button" class="row-action" data-view3d="${escapeHtml(row.smiles)}" data-name="${escapeHtml(row.name)}">View 3D</button>
        </article>
      `).join("")}
    </div>
  `;
}

function viewerMarkup(id, title) {
  return `
    <div class="viewer-panel">
      <div class="viewer-toolbar">
        <strong>${title}</strong>
        <button type="button" data-style="stick">Stick</button>
        <button type="button" data-style="ballstick">Ball & Stick</button>
        <button type="button" data-style="spacefill">Spacefill</button>
        <button type="button" data-surface="toggle">Surface</button>
        <button type="button" data-reset="true">Reset view</button>
      </div>
      <div id="${id}" class="viewer-canvas"></div>
    </div>
  `;
}

function mol3dReady() {
  return typeof window.$3Dmol !== "undefined";
}

function waitFor3Dmol(timeoutMs = 4000) {
  return new Promise((resolve) => {
    if (mol3dReady()) {
      resolve(true);
      return;
    }
    const started = Date.now();
    const timer = setInterval(() => {
      if (mol3dReady()) {
        clearInterval(timer);
        resolve(true);
      } else if (Date.now() - started > timeoutMs) {
        clearInterval(timer);
        resolve(false);
      }
    }, 50);
  });
}

function applyViewerStyle(viewer, style) {
  viewer.setStyle({}, {});
  if (style === "spacefill") viewer.setStyle({}, { sphere: {} });
  else if (style === "ballstick") viewer.setStyle({}, { stick: {}, sphere: { scale: 0.28 } });
  else viewer.setStyle({}, { stick: {} });
  viewer.render();
}

async function mountViewer(containerId, smiles, name) {
  const container = document.getElementById(containerId);
  if (!container) return;
  const ready = await waitFor3Dmol();
  if (!ready) {
    container.innerHTML = `<p class="viewer-fallback">The interactive 3D viewer needs 3Dmol.js and could not load it. Download the SDF to inspect the conformer offline.</p>`;
    return;
  }
  container.innerHTML = "";
  try {
    const response = await fetch(`/api/sdf?smiles=${encodeURIComponent(smiles)}&name=${encodeURIComponent(name || "ligand")}`);
    if (!response.ok) {
      const payload = await response.json();
      throw new Error(payload.detail || "Could not generate a 3D conformer.");
    }
    const sdf = await response.text();
    const viewer = window.$3Dmol.createViewer(container, { backgroundColor: "#fcfcfb" });
    viewer.addModel(sdf, "sdf");
    applyViewerStyle(viewer, "stick");
    viewer.zoomTo();
    viewer.render();
    const record = { viewer, style: "stick", surface: false };
    state.viewers[containerId] = record;
    const panel = container.closest(".viewer-panel");
    panel.querySelectorAll("[data-style]").forEach((button) => {
      button.onclick = () => {
        record.style = button.dataset.style;
        applyViewerStyle(viewer, record.style);
        if (record.surface) {
          viewer.removeAllSurfaces();
          viewer.addSurface(window.$3Dmol.SurfaceType.VDW, { opacity: 0.72, color: "white" });
          viewer.render();
        }
      };
    });
    panel.querySelector("[data-surface]").onclick = () => {
      record.surface = !record.surface;
      viewer.removeAllSurfaces();
      if (record.surface) {
        viewer.addSurface(window.$3Dmol.SurfaceType.VDW, { opacity: 0.72, color: "white" });
      }
      viewer.render();
    };
    panel.querySelector("[data-reset]").onclick = () => {
      viewer.zoomTo();
      viewer.render();
    };
  } catch (error) {
    container.innerHTML = `<p class="viewer-fallback">${error.message}</p>`;
  }
}

function renderSingle(report) {
  const root = document.getElementById("single-result");
  const ligand = report.ligand;
  const structure = report.structure;
  root.hidden = false;
  root.innerHTML = `
    <article class="card">
      <div class="viewer-layout">
        <div class="structure">${report.svg}</div>
        ${viewerMarkup("single-viewer", "3D conformer")}
      </div>
      <div>
          <h2>${ligand.name}</h2>
          <p class="meta">${ligand.source}${ligand.external_id ? " · " + ligand.external_id : ""}</p>
          <p class="smiles">${ligand.smiles}</p>
          ${structure ? `<p class="meta">PDB ${structure.pdb_id} · ${structure.method} · ${structure.resolution ?? "n/a"} Å<br>${structure.title}</p>` : ""}
          <div class="badges">
            ${badge(report.lipinski.passes ? "Lipinski pass" : "Lipinski fail", report.lipinski.passes)}
            ${badge(report.docking.flags === 0 ? "No docking flags" : report.docking.flags + " docking flags", report.docking.flags === 0)}
          </div>
          ${failedDockingPanel(report.docking)}
          <button class="primary" id="download-sdf">Download 3D SDF</button>
      </div>
      ${metricCards(report.descriptors)}
      <div class="rules">
        <div><h3>Lipinski rules</h3>${ruleList(report.lipinski.rules)}</div>
        <div><h3>Docking-oriented checks</h3>${dockingRuleList(report.docking.rules)}</div>
      </div>
      <p class="note">${report.limitation}</p>
    </article>
  `;
  document.getElementById("download-sdf").onclick = async () => {
    const response = await fetch("/api/sdf", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ smiles: ligand.smiles, name: ligand.name }),
    });
    if (!response.ok) {
      const payload = await response.json();
      throw new Error(payload.detail || "SDF export failed");
    }
    downloadBlob(await response.blob(), `${ligand.name.replaceAll(" ", "_")}.sdf`);
  };
  mountViewer("single-viewer", ligand.smiles, ligand.name);
}

function renderLigandChoice(payload, query) {
  const box = document.getElementById("ligand-choice");
  box.hidden = false;
  box.innerHTML = `
    <h3>Choose a ligand from PDB ${payload.pdb_id}</h3>
    <div class="choice-list">
      ${payload.ligands.map((ligand) =>
        `<button type="button" data-code="${ligand.code}">${ligand.name} (${ligand.code})</button>`
      ).join("")}
    </div>
  `;
  box.querySelectorAll("button").forEach((button) => {
    button.onclick = () => screenSingle(query, "pdb", button.dataset.code);
  });
}

async function screenSingle(query, type, ligandCode) {
  showStatus("Resolving ligand…");
  document.getElementById("ligand-choice").hidden = true;
  const payload = await api("/api/screen", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ query, type: type || null, ligand_code: ligandCode || null }),
  });
  if (payload.needs_ligand_choice) {
    showStatus("This PDB entry contains several ligands. Choose one to continue.");
    renderLigandChoice(payload, query);
    return;
  }
  renderSingle(payload);
  showStatus("");
}

document.getElementById("single-form").addEventListener("submit", async (event) => {
  event.preventDefault();
  const button = event.target.querySelector("button");
  setBusy(button, true, "Screening…");
  try {
    await screenSingle(
      document.getElementById("single-query").value,
      document.getElementById("single-type").value,
    );
  } catch (error) {
    const result = document.getElementById("single-result");
    result.hidden = true;
    result.innerHTML = "";
    document.getElementById("ligand-choice").hidden = true;
    showStatus(error.message, "error");
  } finally {
    setBusy(button, false);
  }
});

function filteredRows() {
  if (!state.batch) return [];
  let rows = [...state.batch.results];
  if (state.filter === "pass") rows = rows.filter((row) => row.passes_lipinski);
  if (state.filter === "fail") rows = rows.filter((row) => !row.passes_lipinski);
  if (state.filter === "clean") rows = rows.filter((row) => row.docking_flags === 0);
  rows.sort((a, b) => {
    const left = a[state.sortKey];
    const right = b[state.sortKey];
    if (left === right) return 0;
    return (left > right ? 1 : -1) * state.sortDir;
  });
  return rows;
}

function renderBatch() {
  const root = document.getElementById("batch-result");
  const summary = state.batch.summary;
  const rows = filteredRows();
  root.hidden = false;
  root.innerHTML = `
    <article class="card">
      <div class="toolbar">
        <div>
          <strong>${summary.screened}</strong> screened ·
          ${summary.skipped} skipped ·
          ${summary.duplicates_removed} duplicates removed ·
          ${summary.pass_lipinski} pass Lipinski
        </div>
        <div class="actions">
          <select id="batch-filter">
            <option value="all">All ligands</option>
            <option value="pass">Lipinski pass</option>
            <option value="fail">Lipinski fail</option>
            <option value="clean">No docking flags</option>
          </select>
          <button type="button" id="export-csv">Export CSV</button>
          <button type="button" class="primary" id="export-sdf">Export 3D SDF</button>
          <button type="button" class="primary" id="score-batch">Run ADMET check</button>
        </div>
      </div>
      ${batchCards(rows)}
      <div class="table-wrap batch-table">
        <table>
          <thead>
            <tr>
              <th></th>
              <th data-key="name">Name</th>
              <th data-key="molecular_weight">MW</th>
              <th data-key="logp">LogP</th>
              <th data-key="tpsa">TPSA</th>
              <th data-key="lipinski_violations">Lipinski</th>
              <th data-key="docking_flags">Docking flags</th>
              <th>SMILES</th>
              <th></th>
            </tr>
          </thead>
          <tbody>
            ${rows.map((row) => `
              <tr>
                <td class="thumb">${row.svg || ""}</td>
                <td>${escapeHtml(row.name)}</td>
                <td>${row.molecular_weight}</td>
                <td>${row.logp}</td>
                <td>${row.tpsa}</td>
                <td>${row.passes_lipinski ? "Pass" : "Fail"} (${row.lipinski_violations})</td>
                <td>${batchFlagCell(row)}</td>
                <td class="smiles">${escapeHtml(row.smiles)}</td>
                <td><button type="button" class="row-action" data-view3d="${escapeHtml(row.smiles)}" data-name="${escapeHtml(row.name)}">View 3D</button></td>
              </tr>
            `).join("")}
          </tbody>
        </table>
      </div>
    </article>
    <article class="card" id="batch-viewer-card" hidden>
      <h2 id="batch-viewer-title">3D preview</h2>
      ${viewerMarkup("batch-viewer", "Selected ligand")}
    </article>
    <article class="card">
      <h2>Chemical space</h2>
      <p class="muted">Molecular weight vs LogP. The shaded region is MW ≤ 500 Da and LogP ≤ 5.</p>
      <canvas id="chem-plot" class="plot"></canvas>
    </article>
    ${state.batch.errors.length ? `
      <article class="card">
        <h2>Error log</h2>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Input</th><th>Error</th></tr></thead>
            <tbody>
              ${state.batch.errors.map((item) => `<tr><td>${item.input}</td><td>${item.error}</td></tr>`).join("")}
            </tbody>
          </table>
        </div>
      </article>` : ""}
  `;
  document.getElementById("batch-filter").value = state.filter;
  document.getElementById("batch-filter").onchange = (event) => {
    state.filter = event.target.value;
    renderBatch();
  };
  root.querySelectorAll("th[data-key]").forEach((header) => {
    header.onclick = () => {
      const key = header.dataset.key;
      state.sortDir = state.sortKey === key ? -state.sortDir : 1;
      state.sortKey = key;
      renderBatch();
    };
  });
  document.getElementById("export-csv").onclick = exportCsv;
  document.getElementById("export-sdf").onclick = exportSdf;
  document.getElementById("score-batch").onclick = (event) => scoreCurrentBatch(event.target, "batch-score");
  root.querySelectorAll("[data-view3d]").forEach((button) => {
    button.onclick = () => {
      const card = document.getElementById("batch-viewer-card");
      card.hidden = false;
      document.getElementById("batch-viewer-title").textContent = `3D preview · ${button.dataset.name}`;
      mountViewer("batch-viewer", button.dataset.view3d, button.dataset.name);
      card.scrollIntoView({ behavior: "smooth", block: "start" });
    };
  });
  drawScatter(
    document.getElementById("chem-plot"),
    state.batch.results.map((row) => ({
      x: row.molecular_weight,
      y: row.logp,
      label: row.name,
      pass: row.passes_lipinski,
      detail: `${row.name}<br>MW ${row.molecular_weight} · LogP ${row.logp}`,
    })),
    { xlabel: "Molecular weight (Da)", ylabel: "LogP", lipinski: true },
  );
  if (state.scored) renderScorePanels();
  updateMlPanel();
}

const CSV_EXTENSIONS = /\.(csv|txt)$/i;
const CSV_MIME_TYPES = new Set([
  "",
  "text/csv",
  "text/plain",
  "text/comma-separated-values",
  "application/csv",
  "application/vnd.ms-excel",
  "application/octet-stream",
]);

function csvUploadError(file) {
  if (!file) return "No file was selected. Choose a .csv file and try again.";
  if (!file.size) return "The selected file is empty. Choose a CSV with an input column.";
  const name = file.name || "";
  const type = (file.type || "").toLowerCase();
  const looksLikeCsv = CSV_EXTENSIONS.test(name) || CSV_MIME_TYPES.has(type) || type.includes("csv");
  if (!looksLikeCsv && name.includes(".")) {
    return `"${name}" does not look like a CSV file. Choose a .csv file with an input column.`;
  }
  return "";
}

function setFilePickerBusy(busy) {
  const picker = document.getElementById("choose-file");
  const input = document.getElementById("batch-file");
  if (picker) picker.classList.toggle("busy", busy);
  if (input) input.disabled = busy;
}

async function runBatch(file) {
  const problem = csvUploadError(file);
  if (problem) throw new Error(problem);
  const label = file.name ? ` ${file.name}` : "";
  showStatus(`Screening batch${label}… this can take a moment if names need PubChem lookups.`);
  const body = new FormData();
  body.append("file", file, file.name || "ligands.csv");
  state.batch = await api("/api/batch", { method: "POST", body });
  state.scored = null;
  state.pca = null;
  renderBatch();
  showStatus(`Screened ${state.batch.summary.screened} unique ligands.`, "ok");
}

async function handleBatchFile(file, input) {
  if (input) input.value = "";
  setFilePickerBusy(true);
  try {
    await runBatch(file);
  } catch (error) {
    showStatus(error.message || "Could not upload the CSV file.", "error");
  } finally {
    setFilePickerBusy(false);
  }
}

async function exportCsv() {
  const response = await fetch("/api/batch/export/csv", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ molecules: state.batch.results }),
  });
  downloadBlob(await response.blob(), "dockassist_results.csv");
}

async function exportSdf() {
  showStatus("Generating 3D conformers…");
  const response = await fetch("/api/batch/export/sdf", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ molecules: state.batch.results }),
  });
  if (!response.ok) {
    const payload = await response.json();
    showStatus(payload.detail || "SDF export failed", "error");
    return;
  }
  downloadBlob(await response.blob(), "dockassist_ligands_3d.sdf");
  showStatus("3D SDF downloaded.", "ok");
}

const dropzone = document.getElementById("dropzone");
document.getElementById("batch-file").addEventListener("change", async (event) => {
  const input = event.target;
  const file = input.files && input.files[0];
  await handleBatchFile(file, input);
});
document.getElementById("batch-file").addEventListener("cancel", () => {
  showStatus("No file was selected. Choose a .csv file and try again.", "error");
});
async function loadExampleBatch(button) {
  setBusy(button, true, "Loading…");
  try {
    showStatus("Screening example ligands…");
    state.batch = await api("/api/batch/example");
    state.scored = null;
    state.pca = null;
    renderBatch();
    showStatus(`Screened ${state.batch.summary.screened} unique ligands from example_ligands.csv.`, "ok");
  } catch (error) {
    showStatus(error.message, "error");
  } finally {
    setBusy(button, false);
  }
}

document.getElementById("load-example").onclick = (event) => {
  loadExampleBatch(event.target);
};
["dragenter", "dragover"].forEach((name) => {
  dropzone.addEventListener(name, (event) => {
    event.preventDefault();
    dropzone.classList.add("drag");
  });
});
["dragleave", "drop"].forEach((name) => {
  dropzone.addEventListener(name, (event) => {
    event.preventDefault();
    dropzone.classList.remove("drag");
  });
});
dropzone.addEventListener("drop", async (event) => {
  const file = event.dataTransfer.files[0];
  await handleBatchFile(file);
});

function drawScatter(canvas, points, options) {
  if (!canvas) return;
  const ratio = window.devicePixelRatio || 1;
  const width = canvas.clientWidth || 640;
  const height = canvas.clientHeight || 360;
  canvas.width = width * ratio;
  canvas.height = height * ratio;
  const ctx = canvas.getContext("2d");
  ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
  ctx.clearRect(0, 0, width, height);

  const pad = { l: 54, r: 18, t: 18, b: 42 };
  const xs = points.map((p) => p.x);
  const ys = points.map((p) => p.y);
  let xMin = options.lipinski ? Math.min(0, ...xs) : Math.min(...xs);
  let xMax = options.lipinski ? Math.max(650, ...xs) : Math.max(...xs);
  let yMin = options.lipinski ? Math.min(-2, ...ys) : Math.min(...ys);
  let yMax = options.lipinski ? Math.max(7, ...ys) : Math.max(...ys);
  if (xMin === xMax) xMax += 1;
  if (yMin === yMax) yMax += 1;
  const xPad = (xMax - xMin) * 0.08;
  const yPad = (yMax - yMin) * 0.08;
  xMin -= options.lipinski ? 0 : xPad;
  xMax += xPad;
  yMin -= yPad;
  yMax += yPad;

  const xScale = (x) => pad.l + ((x - xMin) / (xMax - xMin)) * (width - pad.l - pad.r);
  const yScale = (y) => height - pad.b - ((y - yMin) / (yMax - yMin)) * (height - pad.t - pad.b);

  if (options.lipinski) {
    ctx.fillStyle = "rgba(42,120,214,0.08)";
    const x0 = xScale(0);
    const x1 = xScale(500);
    const y0 = yScale(5);
    const y1 = yScale(yMin);
    ctx.fillRect(x0, y0, x1 - x0, y1 - y0);
    ctx.strokeStyle = "#6b6a66";
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    ctx.moveTo(xScale(500), pad.t);
    ctx.lineTo(xScale(500), height - pad.b);
    ctx.moveTo(pad.l, yScale(5));
    ctx.lineTo(width - pad.r, yScale(5));
    ctx.stroke();
    ctx.setLineDash([]);
  }

  ctx.strokeStyle = "#d9d6ce";
  ctx.beginPath();
  ctx.moveTo(pad.l, pad.t);
  ctx.lineTo(pad.l, height - pad.b);
  ctx.lineTo(width - pad.r, height - pad.b);
  ctx.stroke();
  ctx.fillStyle = "#6b6a66";
  ctx.font = "12px Segoe UI, sans-serif";
  ctx.fillText(options.xlabel, width / 2 - 50, height - 12);
  ctx.save();
  ctx.translate(16, height / 2 + 30);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText(options.ylabel, 0, 0);
  ctx.restore();

  const drawn = [];
  points.forEach((point) => {
    const x = xScale(point.x);
    const y = yScale(point.y);
    ctx.beginPath();
    ctx.fillStyle = point.color || (point.pass === false ? "#eb6834" : "#2a78d6");
    ctx.arc(x, y, 6, 0, Math.PI * 2);
    ctx.fill();
    drawn.push({ ...point, cx: x, cy: y });
  });

  const showHit = (clientX, clientY) => {
    const rect = canvas.getBoundingClientRect();
    const mx = clientX - rect.left;
    const my = clientY - rect.top;
    const hit = drawn.find((point) => Math.hypot(point.cx - mx, point.cy - my) < 12);
    if (!hit) {
      tooltip.hidden = true;
      return;
    }
    tooltip.hidden = false;
    tooltip.innerHTML = hit.detail || hit.label;
    tooltip.style.left = `${Math.min(clientX + 12, window.innerWidth - 180)}px`;
    tooltip.style.top = `${clientY + 12}px`;
  };
  canvas.onmousemove = (event) => showHit(event.clientX, event.clientY);
  canvas.onclick = (event) => showHit(event.clientX, event.clientY);
  canvas.ontouchstart = (event) => {
    const touch = event.touches[0];
    if (touch) showHit(touch.clientX, touch.clientY);
  };
  canvas.onmouseleave = () => { tooltip.hidden = true; };
}

function renderBars(rows, valueKey = "importance") {
  const max = Math.max(...rows.map((row) => Math.abs(row[valueKey])), 0.0001);
  return `<div class="bars">${rows.map((row) => `
    <div class="bar-row">
      <span>${row.label || row.feature}</span>
      <div class="bar"><span style="width:${(Math.abs(row[valueKey]) / max) * 100}%"></span></div>
      <span>${row[valueKey]}</span>
    </div>
  `).join("")}</div>`;
}

const CLUSTER_COLORS = ["#2a78d6", "#eb6834", "#1f7a4d", "#7c3aed", "#b45309", "#0f766e"];

function batchReadyForMl() {
  return Boolean(state.batch && state.batch.results && state.batch.results.length);
}

function updateMlPanel() {
  const empty = document.getElementById("ml-empty");
  const status = document.getElementById("ml-batch-status");
  const tools = document.getElementById("ml-tools");
  const ready = batchReadyForMl();
  if (empty) empty.hidden = ready;
  if (tools) tools.hidden = !ready;
  if (status) {
    if (ready) {
      status.hidden = false;
      status.textContent = `Using ${state.batch.results.length} screened ligand${state.batch.results.length === 1 ? "" : "s"}.`;
    } else {
      status.hidden = true;
      status.textContent = "";
    }
  }
  const groupButton = document.getElementById("run-pca");
  const admetButton = document.getElementById("score-screened-batch");
  if (groupButton) groupButton.disabled = !ready;
  if (admetButton) admetButton.disabled = !ready;
  refreshGroupChoices();
  if (!ready) {
    const pcaRoot = document.getElementById("pca-result");
    const mlRoot = document.getElementById("ml-score");
    if (pcaRoot) pcaRoot.innerHTML = "";
    if (mlRoot) mlRoot.innerHTML = "";
  }
}

function refreshGroupChoices() {
  const select = document.getElementById("kmeans-k");
  if (!select) return;
  const n = batchReadyForMl() ? state.batch.results.length : 12;
  const maxK = Math.max(2, Math.min(6, n - 1));
  const current = Number(select.value) || 3;
  [...select.options].forEach((option) => {
    const value = Number(option.value);
    option.disabled = value > maxK;
    option.hidden = value > maxK;
  });
  if (current > maxK || current < 2) select.value = String(Math.min(3, maxK));
  else if (!state.groupsTouched && !state.pca) select.value = String(Math.min(3, maxK));
}

function clusterMembers(points) {
  const groups = {};
  points.forEach((point) => {
    const key = String(point.cluster);
    groups[key] = groups[key] || [];
    groups[key].push(point);
  });
  return Object.keys(groups)
    .map(Number)
    .sort((a, b) => a - b)
    .map((cluster) => ({ cluster, members: groups[String(cluster)] }));
}

function representativeForGroup(members) {
  const cx = members.reduce((sum, point) => sum + point.pc1, 0) / members.length;
  const cy = members.reduce((sum, point) => sum + point.pc2, 0) / members.length;
  return members.reduce((best, point) => {
    const distance = (point.pc1 - cx) ** 2 + (point.pc2 - cy) ** 2;
    return distance < best.distance ? { point, distance } : best;
  }, { point: members[0], distance: Infinity }).point;
}

function drawPcaPlot(payload) {
  drawScatter(
    document.getElementById("pca-plot"),
    payload.points.map((point) => ({
      x: point.pc1,
      y: point.pc2,
      label: point.name,
      color: CLUSTER_COLORS[point.cluster % CLUSTER_COLORS.length],
      detail: `${point.name}<br>Group ${point.cluster + 1}`,
    })),
    { xlabel: "Map 1", ylabel: "Map 2", lipinski: false },
  );
}

function renderPcaResult(payload) {
  const root = document.getElementById("pca-result");
  const kmeans = payload.kmeans;
  const groups = clusterMembers(payload.points);
  const picks = groups.map((group) => representativeForGroup(group.members));
  const suggested = kmeans.suggested_k_by_silhouette;
  const suggestion = suggested && suggested !== kmeans.k
    ? ` A diversity check suggests ${suggested} groups may be a clearer split for this set.`
    : "";
  root.innerHTML = `
    <div class="takeaway">
      <strong>Found ${kmeans.k} group${kmeans.k === 1 ? "" : "s"}.</strong>
      A diverse starter pick is one molecule from each group:
      ${picks.map((point) => escapeHtml(point.name)).join(", ")}.
      ${suggestion}
    </div>
    <div class="group-legend">
      ${groups.map((group) => `
        <span class="chip">
          <span class="swatch" style="background:${CLUSTER_COLORS[group.cluster % CLUSTER_COLORS.length]}"></span>
          Group ${group.cluster + 1} · ${group.members.length}
        </span>
      `).join("")}
    </div>
    <canvas id="pca-plot" class="plot"></canvas>
    <div class="group-picks">
      ${groups.map((group) => {
        const pick = representativeForGroup(group.members);
        return `
          <article class="group-card">
            <div class="check-head">
              <strong>Group ${group.cluster + 1}</strong>
              <span class="badge note">${group.members.length} molecule${group.members.length === 1 ? "" : "s"}</span>
            </div>
            <p class="meta">Starter pick: ${escapeHtml(pick.name)}</p>
            <p>${group.members.map((point) => escapeHtml(point.name)).join(", ")}</p>
          </article>
        `;
      }).join("")}
    </div>
    <details class="ml-details">
      <summary>Details</summary>
      <p>The map uses PCA. Map 1 explains ${(payload.explained_variance_ratio.pc1 * 100).toFixed(1)}% of the descriptor spread, Map 2 explains ${(payload.explained_variance_ratio.pc2 * 100).toFixed(1)}%, and together they explain ${(payload.explained_variance_total * 100).toFixed(1)}%.</p>
      <p>K-Means used ${kmeans.k} groups. Silhouette ${kmeans.silhouette ?? "n/a"} · inertia ${kmeans.inertia} · silhouette suggests ${suggested} groups.</p>
      <h3>Group-count check</h3>
      <div class="table-wrap">
        <table class="metrics-table">
          <thead><tr><th>Groups</th><th>Inertia</th><th>Silhouette</th></tr></thead>
          <tbody>
            ${kmeans.elbow.map((row) => `
              <tr>
                <td>${row.k}${row.k === kmeans.k ? " · selected" : ""}</td>
                <td>${row.inertia}</td>
                <td>${row.silhouette ?? "n/a"}</td>
              </tr>
            `).join("")}
          </tbody>
        </table>
      </div>
      <h3>What drives Map 1</h3>
      ${renderBars(payload.loadings.map((row) => ({ ...row, importance: row.pc1 })), "importance")}
      <h3>Map coordinates</h3>
      <div class="table-wrap">
        <table class="metrics-table">
          <thead><tr><th>Molecule</th><th>Group</th><th>Map 1</th><th>Map 2</th></tr></thead>
          <tbody>
            ${payload.points.map((point) => `
              <tr>
                <td>${escapeHtml(point.name)}</td>
                <td>${point.cluster + 1}</td>
                <td>${point.pc1}</td>
                <td>${point.pc2}</td>
              </tr>
            `).join("")}
          </tbody>
        </table>
      </div>
      <p class="muted">${payload.note} ${kmeans.note}</p>
    </details>
  `;
  drawPcaPlot(payload);
}

async function findSimilarGroups(button) {
  if (!batchReadyForMl()) {
    updateMlPanel();
    showStatus("Load the example batch, or screen a CSV in Batch CSV, then find similar groups.", "error");
    document.getElementById("ml-empty").scrollIntoView({ behavior: "smooth", block: "nearest" });
    return;
  }
  if (state.batch.results.length < 3) {
    showStatus("Grouping needs at least three screened molecules.", "error");
    return;
  }
  setBusy(button, true, "Grouping…");
  try {
    const requestGroups = async (k) => api("/api/ml/pca", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        smiles: state.batch.results.map((row) => row.smiles),
        names: state.batch.results.map((row) => row.name),
        k,
      }),
    });
    const select = document.getElementById("kmeans-k");
    let payload = await requestGroups(Number(select.value));
    const suggested = payload.kmeans.suggested_k_by_silhouette;
    if (!state.groupsTouched && suggested && suggested !== payload.kmeans.k) {
      select.value = String(suggested);
      payload = await requestGroups(suggested);
    }
    state.pca = payload;
    renderPcaResult(payload);
    showStatus(`Found ${payload.kmeans.k} groups in the screened batch.`, "ok");
  } catch (error) {
    showStatus(error.message, "error");
  } finally {
    setBusy(button, false);
    updateMlPanel();
  }
}

document.getElementById("kmeans-k").addEventListener("change", () => {
  state.groupsTouched = true;
});
document.getElementById("run-pca").onclick = (event) => {
  findSimilarGroups(event.target);
};

function filteredScoreRows() {
  if (!state.scored) return [];
  let rows = [...state.scored.results];
  if (state.scoreFilter === "shortlist") {
    rows = rows.filter((row) => row.docking_ready && row.bbb_prediction === "BBB+");
  }
  if (state.scoreFilter === "docking") rows = rows.filter((row) => row.docking_ready);
  if (state.scoreFilter === "bbb") rows = rows.filter((row) => row.bbb_prediction === "BBB+");
  if (state.scoreFilter === "soluble") {
    rows = rows.filter((row) => solubilityBand(row.predicted_logs).label === "Good");
  }
  rows.sort((a, b) => {
    const left = a[state.scoreSortKey];
    const right = b[state.scoreSortKey];
    if (left === right) return 0;
    return (left > right ? 1 : -1) * state.scoreSortDir;
  });
  return rows;
}

function solubilityBand(logS) {
  if (logS >= -4) return { label: "Good", kind: "pass" };
  if (logS >= -6) return { label: "Moderate", kind: "mid" };
  return { label: "Low", kind: "fail" };
}

function brainEntry(row) {
  return row.bbb_prediction === "BBB+"
    ? { label: "Likely", kind: "pass" }
    : { label: "Unlikely", kind: "fail" };
}

function admetTakeaway(row) {
  const solubility = solubilityBand(row.predicted_logs).label.toLowerCase();
  const brain = brainEntry(row).label.toLowerCase();
  const dissolve = solubility === "good"
    ? "likely to dissolve in water"
    : solubility === "moderate"
      ? "only moderately likely to dissolve in water"
      : "unlikely to dissolve well in water";
  const entry = brain === "likely"
    ? "likely to cross into the brain"
    : "unlikely to cross into the brain";
  return `${row.name} looks ${dissolve} and ${entry}.`;
}

function admetBadge(text, kind) {
  return `<span class="badge ${kind}">${escapeHtml(text)}</span>`;
}

function scoreTableHtml() {
  const payload = state.scored;
  const rows = filteredScoreRows();
  return `
    <p>${payload.n_molecules} scored · ${payload.shortlist_count} docking-ready BBB+ ·
       BBB ${payload.bbb_model_name} · solubility ${payload.solubility_model_name}</p>
    <div class="toolbar">
      <select class="score-filter">
        <option value="all">All scored ligands</option>
        <option value="shortlist">Docking-ready + BBB+</option>
        <option value="docking">Docking-ready only</option>
        <option value="bbb">BBB+ only</option>
      </select>
      <button type="button" class="primary download-combined-csv">Download Combined CSV</button>
    </div>
    <div class="table-wrap">
      <table>
        <thead>
          <tr>
            <th data-score-key="rank">Rank</th>
            <th data-score-key="name">Molecule</th>
            <th data-score-key="passes_lipinski">Lipinski</th>
            <th data-score-key="docking_ready">Docking Ready</th>
            <th data-score-key="bbb_probability">Predicted BBB</th>
            <th data-score-key="predicted_logs">Predicted logS</th>
          </tr>
        </thead>
        <tbody>
          ${rows.map((row) => `
            <tr>
              <td>${row.rank}</td>
              <td>${row.name}</td>
              <td>${row.passes_lipinski ? "Pass" : "Fail"}</td>
              <td>${row.docking_ready ? "Yes" : "No"}</td>
              <td>${row.bbb_prediction} (${row.bbb_probability})</td>
              <td>${row.predicted_logs}</td>
            </tr>
          `).join("")}
        </tbody>
      </table>
    </div>
    <div class="note">${payload.notes.join(" ")}</div>
  `;
}

function admetResultsHtml() {
  const payload = state.scored;
  const rows = filteredScoreRows();
  const good = payload.results.filter((row) => solubilityBand(row.predicted_logs).label === "Good").length;
  const likely = payload.results.filter((row) => row.bbb_prediction === "BBB+").length;
  return `
    <div class="takeaway">
      <strong>${payload.n_molecules} molecules checked.</strong>
      ${good} look good for water solubility, and ${likely} look likely to enter the brain.
    </div>
    <div class="toolbar">
      <select class="score-filter">
        <option value="all">All molecules</option>
        <option value="soluble">Good solubility</option>
        <option value="bbb">Likely brain entry</option>
        <option value="shortlist">Good docking start + likely brain entry</option>
      </select>
      <button type="button" class="primary download-combined-csv">Download CSV</button>
    </div>
    <div class="admet-cards">
      ${rows.map((row) => {
        const solubility = solubilityBand(row.predicted_logs);
        const brain = brainEntry(row);
        return `
          <article class="admet-card">
            <strong class="batch-card-name">${escapeHtml(row.name)}</strong>
            <div class="badges">
              ${admetBadge(`${solubility.label} solubility`, solubility.kind)}
              ${admetBadge(`${brain.label} brain entry`, brain.kind)}
            </div>
            <p>${escapeHtml(admetTakeaway(row))}</p>
            <p class="meta">Solubility score ${row.predicted_logs} · brain-entry chance ${Math.round(row.bbb_probability * 100)}%</p>
            <details class="ml-details">
              <summary>Details</summary>
              <p class="meta">Predicted logS ${row.predicted_logs}. Higher values mean easier dissolving in water.</p>
              <p class="meta">Brain-entry probability ${row.bbb_probability} (${row.bbb_prediction}).</p>
              <p class="meta">Lipinski ${row.passes_lipinski ? "pass" : "fail"} · docking-ready ${row.docking_ready ? "yes" : "no"}</p>
            </details>
          </article>
        `;
      }).join("")}
    </div>
    <div class="table-wrap admet-table">
      <table>
        <thead>
          <tr>
            <th data-score-key="name">Molecule</th>
            <th>Solubility</th>
            <th>Brain entry</th>
            <th>Takeaway</th>
          </tr>
        </thead>
        <tbody>
          ${rows.map((row) => {
            const solubility = solubilityBand(row.predicted_logs);
            const brain = brainEntry(row);
            return `
              <tr>
                <td>${escapeHtml(row.name)}</td>
                <td>${admetBadge(solubility.label, solubility.kind)}<div class="meta">logS ${row.predicted_logs}</div></td>
                <td>${admetBadge(brain.label, brain.kind)}<div class="meta">${Math.round(row.bbb_probability * 100)}%</div></td>
                <td class="wrap-cell">${escapeHtml(admetTakeaway(row))}</td>
              </tr>
            `;
          }).join("")}
        </tbody>
      </table>
    </div>
    <details class="ml-details admet-raw-details">
      <summary>Details</summary>
      <p class="meta">Raw teaching-model scores. Higher logS means easier dissolving in water. Brain-entry chance is a probability from 0 to 1.</p>
      <div class="table-wrap">
        <table class="metrics-table">
          <thead>
            <tr>
              <th>Molecule</th>
              <th>Predicted logS</th>
              <th>Brain-entry probability</th>
              <th>Model class</th>
              <th>Lipinski</th>
              <th>Docking-ready</th>
            </tr>
          </thead>
          <tbody>
            ${rows.map((row) => `
              <tr>
                <td>${escapeHtml(row.name)}</td>
                <td>${row.predicted_logs}</td>
                <td>${row.bbb_probability}</td>
                <td>${row.bbb_prediction}</td>
                <td>${row.passes_lipinski ? "Pass" : "Fail"}</td>
                <td>${row.docking_ready ? "Yes" : "No"}</td>
              </tr>
            `).join("")}
          </tbody>
        </table>
      </div>
    </details>
  `;
}

function bindScoreTableControls(root) {
  const filter = root.querySelector(".score-filter");
  if (filter) {
    filter.value = state.scoreFilter;
    filter.onchange = (event) => {
      state.scoreFilter = event.target.value;
      renderScorePanels();
    };
  }
  const download = root.querySelector(".download-combined-csv");
  if (download) download.onclick = downloadCombinedCsv;
  root.querySelectorAll("[data-score-key]").forEach((header) => {
    header.onclick = () => {
      const key = header.dataset.scoreKey;
      state.scoreSortDir = state.scoreSortKey === key ? -state.scoreSortDir : 1;
      state.scoreSortKey = key;
      renderScorePanels();
    };
  });
}

function renderScorePanels() {
  if (!state.scored) return;
  const batchRoot = document.getElementById("batch-score");
  if (batchRoot) {
    batchRoot.hidden = false;
    batchRoot.innerHTML = `<article class="card"><h2>ML-scored docking shortlist</h2>${scoreTableHtml()}</article>`;
    bindScoreTableControls(batchRoot);
  }
  const mlRoot = document.getElementById("ml-score");
  if (mlRoot) {
    mlRoot.hidden = false;
    mlRoot.innerHTML = admetResultsHtml();
    bindScoreTableControls(mlRoot);
  }
}

async function downloadCombinedCsv() {
  if (!state.scored || !state.batch) return;
  const response = await fetch("/api/ml/score-batch/export", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ molecules: state.batch.results }),
  });
  if (!response.ok) {
    const payload = await response.json();
    showStatus(payload.detail || "Combined CSV export failed", "error");
    return;
  }
  downloadBlob(await response.blob(), "dockassist_ml_shortlist.csv");
}

async function scoreCurrentBatch(button, targetId) {
  if (!batchReadyForMl()) {
    updateMlPanel();
    showStatus(
      targetId === "ml-score"
        ? "Load the example batch, or screen a CSV in Batch CSV, then run the ADMET check."
        : "Screen a batch first, then score those ligands.",
      "error",
    );
    const empty = document.getElementById("ml-empty");
    if (empty && targetId === "ml-score") empty.scrollIntoView({ behavior: "smooth", block: "nearest" });
    return;
  }
  setBusy(button, true, "Checking…");
  try {
    showStatus("Running the quick ADMET check…");
    state.scored = await api("/api/ml/score-batch", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ molecules: state.batch.results }),
    });
    state.scoreFilter = "all";
    renderScorePanels();
    if (targetId === "batch-score") {
      document.getElementById("batch-score").scrollIntoView({ behavior: "smooth", block: "start" });
    }
    showStatus(`Checked ${state.scored.n_molecules} molecules for solubility and brain entry.`, "ok");
  } catch (error) {
    showStatus(error.message, "error");
  } finally {
    setBusy(button, false);
    updateMlPanel();
  }
}

document.getElementById("score-screened-batch").onclick = (event) => {
  scoreCurrentBatch(event.target, "ml-score");
};

function statusBadge(status, label) {
  const kind = status === "pass" ? "pass" : status === "info" ? "note" : "fail";
  return `<span class="badge ${kind}">${escapeHtml(label)}</span>`;
}

function pdbUploadError(file) {
  if (!file) return "No file was selected. Choose a .pdb file and try again.";
  if (!file.size) return "The selected file is empty. Choose a PDB file with ATOM records.";
  const name = file.name || "";
  if (name.includes(".") && !/\.(pdb|ent)$/i.test(name)) {
    return `"${name}" does not look like a PDB file. Choose a .pdb file.`;
  }
  return "";
}

function setPdbPickerBusy(busy) {
  const picker = document.getElementById("choose-pdb");
  const input = document.getElementById("complex-file");
  if (picker) picker.classList.toggle("busy", busy);
  if (input) input.disabled = busy;
}

function boxFromPadding(pocket, padding) {
  const pad = Math.max(4, Math.min(Number(padding) || 9, 16));
  const sizeFor = (span) => {
    let size = Math.min(40, Math.max(16, span + 2 * pad));
    if (span + 8 > size) size = span + 8;
    return Math.round(size * 10) / 10;
  };
  return {
    center_x: pocket.box.center_x,
    center_y: pocket.box.center_y,
    center_z: pocket.box.center_z,
    size_x: sizeFor(pocket.native_span.span_x),
    size_y: sizeFor(pocket.native_span.span_y),
    size_z: sizeFor(pocket.native_span.span_z),
    padding: pad,
  };
}

function vinaSnippet(box) {
  return [
    `center_x = ${box.center_x}`,
    `center_y = ${box.center_y}`,
    `center_z = ${box.center_z}`,
    `size_x = ${box.size_x}`,
    `size_y = ${box.size_y}`,
    `size_z = ${box.size_z}`,
  ].join("\n");
}

function checklistDetails(report, item) {
  if (item.id === "select_structure") {
    const chains = (report.structure.chains || []).map((chain) =>
      `<span class="chip">Chain ${escapeHtml(chain.chain)} · ${chain.residue_count} residues</span>`
    ).join("");
    return `
      <p class="meta">${escapeHtml(report.title)}</p>
      <div class="hero-meta">
        <span class="chip">${escapeHtml(report.method || "Method not listed")}</span>
        <span class="chip">${report.resolution != null ? report.resolution + " Å" : "Resolution not listed"}</span>
      </div>
      <div class="chip-row">${chains || "<span class='chip'>No protein chain found</span>"}</div>
    `;
  }
  if (item.id === "structural_defects") {
    const missing = (report.flags.find((flag) => flag.id === "missing_residues") || {}).details || {};
    const residues = (missing.residues || []).slice(0, 12).map((label) => `<span class="chip">${escapeHtml(label)}</span>`).join("");
    const breaks = (report.chain_breaks || []).slice(0, 8).map((itemBreak) =>
      `<p class="meta">${escapeHtml(itemBreak.after)} → ${escapeHtml(itemBreak.before)} · ${escapeHtml(itemBreak.reason)}</p>`
    ).join("");
    return `
      ${residues ? `<div class="chip-row">${residues}</div>` : "<p class='meta'>No missing-residue list.</p>"}
      ${breaks || "<p class='meta'>No chain breaks detected from residue numbering or backbone gaps.</p>"}
    `;
  }
  if (item.id === "strip_molecules") {
    const details = (report.flags.find((flag) => flag.id === "hetero_groups") || {}).details || {};
    const ligands = (details.ligands || []).map((code) => `<span class="chip">Ligand ${escapeHtml(code)}</span>`).join("");
    const additives = (details.additives || []).map((code) => `<span class="chip">Usually remove ${escapeHtml(code)}</span>`).join("");
    return `
      <div class="chip-row">${ligands}${additives}</div>
      <div class="actions" style="margin-top:10px">
        <button type="button" id="download-cleaned">Download cleaned receptor PDB</button>
      </div>
      <p class="meta">The cleaned file keeps protein atoms and the chosen ligand, and removes waters plus other extra molecules. It does not add hydrogens or repair gaps.</p>
    `;
  }
  if (item.id === "waters") {
    const pocketWaters = (report.waters.pocket || []).map((water) => `<span class="chip">${escapeHtml(water.label)}</span>`).join("");
    return `
      <p class="meta">${report.waters.total} total · ${report.waters.pocket_count} near the pocket · ${report.waters.bulk_count} bulk</p>
      <div class="chip-row">${pocketWaters || "<span class='chip'>No pocket waters highlighted</span>"}</div>
    `;
  }
  if (item.id === "locate_pocket" && report.pocket) {
    const residues = report.pocket.residues.map((residue) => `<span class="chip">${escapeHtml(residue.label)}</span>`).join("");
    const composition = report.pocket.composition;
    return `
      <div class="chip-row">${residues}</div>
      <p class="meta">Nearby residues: ${composition.hydrophobic}% greasy, ${composition.polar_uncharged}% polar, ${composition.positively_charged}% positive, ${composition.negatively_charged}% negative, ${composition.aromatic}% aromatic.</p>
    `;
  }
  if (item.id === "box_dimensions" && report.pocket) {
    const box = state.complexBox || report.pocket.box;
    return `
      <div class="box-controls">
        <label>Padding (Å)<input id="box-padding" type="number" min="4" max="16" step="1" value="${box.padding || 9}" /></label>
        <label>Size X<input id="box-size-x" type="number" min="8" step="0.5" value="${box.size_x}" /></label>
        <label>Size Y<input id="box-size-y" type="number" min="8" step="0.5" value="${box.size_y}" /></label>
        <label>Size Z<input id="box-size-z" type="number" min="8" step="0.5" value="${box.size_z}" /></label>
      </div>
      <textarea id="vina-config" class="config-box" readonly>${escapeHtml(vinaSnippet(box))}</textarea>
      <div class="actions" style="margin-top:10px">
        <button type="button" id="copy-vina">Copy box settings</button>
        <button type="button" id="toggle-box">Show box in 3D</button>
      </div>
    `;
  }
  if (item.id === "ligand_prep") {
    const pre = report.precheck;
    return `
      <form id="candidate-form" class="form-row">
        <label class="grow">Candidate ligand
          <input id="candidate-query" placeholder="aspirin or CC(=O)OC1=CC=CC=C1C(=O)O" autocomplete="off" />
        </label>
        <button type="submit" class="primary">Check ligand</button>
      </form>
      ${pre ? `
        <p class="meta">${escapeHtml(pre.ligand.name)} · ${escapeHtml(pre.ligand.smiles)}</p>
        <div class="chip-row">
          <span class="chip">${Math.round(pre.descriptors.rotatable_bonds)} rotatable bonds</span>
          <span class="chip">MW ${pre.descriptors.molecular_weight} Da</span>
          <span class="chip">${Math.round(pre.descriptors.heavy_atoms)} heavy atoms</span>
          <span class="chip">${pre.prep.minimisation.method || "No"} minimisation</span>
        </div>
        <p>${escapeHtml(pre.prep.protonation)}</p>
        <p>${escapeHtml(pre.prep.minimisation.summary)}</p>
        <p>${escapeHtml(pre.prep.charges)}</p>
        ${pre.insights.map((insight) => `<p class="meta"><strong>${escapeHtml(insight.title)}.</strong> ${escapeHtml(insight.detail)}</p>`).join("")}
        <p class="note">${escapeHtml(pre.limitation)}</p>
      ` : "<p class='meta'>You can skip this if you only want to inspect the protein.</p>"}
    `;
  }
  return "";
}

function renderComplex(report) {
  state.complex = report;
  if (report.pocket) state.complexBox = { ...report.pocket.box };
  const root = document.getElementById("complex-result");
  const choice = document.getElementById("complex-ligand-choice");
  root.hidden = false;
  if (report.needs_ligand_choice) {
    choice.hidden = false;
    choice.innerHTML = `
      <h3>Which bound ligand marks the pocket?</h3>
      <p class="muted">This file has more than one ligand. Pick the one you care about.</p>
      <div class="choice-list">
        ${report.ligands.map((ligand) =>
          `<button type="button" data-code="${escapeHtml(ligand.code)}" data-chain="${escapeHtml(ligand.chain)}" data-resseq="${ligand.resseq}">${escapeHtml(ligand.label)}</button>`
        ).join("")}
      </div>
    `;
    choice.querySelectorAll("button").forEach((button) => {
      button.onclick = () => reloadComplex({
        ligand_code: button.dataset.code,
        ligand_chain: button.dataset.chain,
        ligand_resseq: Number(button.dataset.resseq),
      });
    });
  } else {
    choice.hidden = true;
    choice.innerHTML = "";
  }

  const readyCount = (report.checklist || []).filter((item) => item.status === "pass").length;
  root.innerHTML = `
    <article class="card">
      <div class="toolbar">
        <div>
          <h2>${escapeHtml(report.pdb_id || "Uploaded structure")}</h2>
          <p class="meta">${escapeHtml(report.source)} · ${readyCount} of ${report.checklist.length} steps look ready</p>
        </div>
        <div class="hero-meta">
          ${statusBadge(report.flag_count ? "flag" : "pass", report.flag_count ? "Needs Prep" : "Ready")}
        </div>
      </div>
      <div class="complex-viewer viewer-panel">
        <div class="viewer-toolbar">
          <strong>3D view</strong>
          <button type="button" data-complex-view="cartoon">Cartoon</button>
          <button type="button" data-complex-view="pocket">Pocket</button>
          <button type="button" data-complex-view="surface">Surface</button>
          <button type="button" data-complex-reset="true">Reset</button>
        </div>
        <div id="complex-viewer" class="viewer-canvas"></div>
      </div>
      <div class="checklist">
        ${report.checklist.map((item) => `
          <article class="check-item ${item.status}">
            <div class="check-head">
              <div>
                <div class="check-step">Step ${item.step}</div>
                <h3>${escapeHtml(item.title)}</h3>
              </div>
              ${statusBadge(item.status, item.badge)}
            </div>
            <p>${escapeHtml(item.summary)}</p>
            ${item.fix_in_prep_tool ? `<p class="prep-note">Fix this in your prep tool if it applies.</p>` : ""}
            <details data-step="${item.step}" ${state.complexOpenSteps.includes(item.step) ? "open" : ""}>
              <summary>More detail</summary>
              ${checklistDetails(report, item)}
            </details>
          </article>
        `).join("")}
      </div>
      <p class="note">${escapeHtml(report.limitation)}</p>
    </article>
  `;
  root.querySelectorAll("details[data-step]").forEach((detail) => {
    detail.addEventListener("toggle", () => {
      const step = Number(detail.dataset.step);
      const open = new Set(state.complexOpenSteps);
      if (detail.open) open.add(step);
      else open.delete(step);
      state.complexOpenSteps = [...open];
    });
  });
  bindComplexResult(report);
  mountComplexViewer(report);
}

function currentComplexRequest(extra = {}) {
  const report = state.complex || {};
  return {
    pdb_id: report.pdb_id || null,
    pdb_text: report.pdb_id ? null : report.pdb_text,
    ligand_code: report.selected_ligand ? report.selected_ligand.code : extra.ligand_code || null,
    ligand_chain: report.selected_ligand ? report.selected_ligand.chain : extra.ligand_chain || null,
    ligand_resseq: report.selected_ligand ? report.selected_ligand.resseq : extra.ligand_resseq || null,
    ...extra,
  };
}

async function reloadComplex(extra = {}) {
  const report = state.complex;
  if (!report) return;
  showStatus("Updating the checklist…");
  if (report.pdb_id) {
    state.complex = await api("/api/complex/validate", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        pdb_id: report.pdb_id,
        ligand_code: extra.ligand_code || (report.selected_ligand && report.selected_ligand.code) || null,
        ligand_chain: extra.ligand_chain || (report.selected_ligand && report.selected_ligand.chain) || null,
        ligand_resseq: extra.ligand_resseq || (report.selected_ligand && report.selected_ligand.resseq) || null,
      }),
    });
  } else {
    const body = new FormData();
    body.append("file", new Blob([report.pdb_text], { type: "chemical/x-pdb" }), "upload.pdb");
    if (extra.ligand_code) body.append("ligand_code", extra.ligand_code);
    if (extra.ligand_chain) body.append("ligand_chain", extra.ligand_chain);
    if (extra.ligand_resseq) body.append("ligand_resseq", String(extra.ligand_resseq));
    state.complex = await api("/api/complex/validate-upload", { method: "POST", body });
  }
  renderComplex(state.complex);
  showStatus("");
}

function bindComplexResult(report) {
  const download = document.getElementById("download-cleaned");
  if (download) {
    download.onclick = async () => {
      const payload = currentComplexRequest();
      const response = await fetch("/api/complex/cleaned", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(payload),
      });
      if (!response.ok) {
        const body = await response.json();
        showStatus(body.detail || "Could not build a cleaned receptor file.", "error");
        return;
      }
      downloadBlob(await response.blob(), `${(report.pdb_id || "receptor").toLowerCase()}_cleaned_receptor.pdb`);
    };
  }
  const padding = document.getElementById("box-padding");
  const sizeX = document.getElementById("box-size-x");
  const sizeY = document.getElementById("box-size-y");
  const sizeZ = document.getElementById("box-size-z");
  const config = document.getElementById("vina-config");
  const refreshBox = (fromPadding) => {
    if (!report.pocket || !config) return;
    if (fromPadding && padding) state.complexBox = boxFromPadding(report.pocket, padding.value);
    else if (state.complexBox) {
      state.complexBox = {
        ...state.complexBox,
        size_x: Number(sizeX.value),
        size_y: Number(sizeY.value),
        size_z: Number(sizeZ.value),
      };
    }
    if (fromPadding) {
      if (sizeX) sizeX.value = state.complexBox.size_x;
      if (sizeY) sizeY.value = state.complexBox.size_y;
      if (sizeZ) sizeZ.value = state.complexBox.size_z;
    }
    config.value = vinaSnippet(state.complexBox);
    const viewer = state.viewers["complex-viewer"];
    if (viewer) {
      viewer.box = state.complexBox;
      applyComplexView(viewer, viewer.mode);
    }
  };
  if (padding) padding.oninput = () => refreshBox(true);
  [sizeX, sizeY, sizeZ].forEach((input) => {
    if (input) input.oninput = () => refreshBox(false);
  });
  const copy = document.getElementById("copy-vina");
  if (copy) {
    copy.onclick = async () => {
      try {
        await navigator.clipboard.writeText(config.value);
        showStatus("Box settings copied.", "ok");
      } catch (_error) {
        config.select();
        showStatus("Select the box settings and copy them.", "ok");
      }
    };
  }
  const toggleBox = document.getElementById("toggle-box");
  if (toggleBox) {
    toggleBox.onclick = () => {
      const viewer = state.viewers["complex-viewer"];
      if (!viewer) return;
      viewer.showBox = !viewer.showBox;
      toggleBox.textContent = viewer.showBox ? "Hide box in 3D" : "Show box in 3D";
      applyComplexView(viewer, viewer.mode);
    };
  }
  const candidateForm = document.getElementById("candidate-form");
  if (candidateForm) {
    candidateForm.onsubmit = async (event) => {
      event.preventDefault();
      const query = document.getElementById("candidate-query").value.trim();
      if (!query) {
        showStatus("Enter a ligand name or SMILES to check.", "error");
        return;
      }
      const button = candidateForm.querySelector("button");
      setBusy(button, true, "Checking…");
      try {
        showStatus("Checking the ligand against this pocket…");
        state.complex = await api("/api/complex/precheck", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ ...currentComplexRequest(), candidate: query }),
        });
        if (!state.complexOpenSteps.includes(8)) state.complexOpenSteps.push(8);
        renderComplex(state.complex);
        showStatus("Ligand check finished. This is a prep hint, not a docking score.", "ok");
      } catch (error) {
        showStatus(error.message, "error");
      } finally {
        setBusy(button, false);
      }
    };
  }
}

function applyComplexView(record, mode) {
  const viewer = record.viewer;
  record.mode = mode;
  viewer.removeAllSurfaces();
  viewer.removeAllShapes();
  viewer.setStyle({}, {});
  viewer.setStyle(
    { hetflag: false },
    { cartoon: { colorscheme: "chain", opacity: mode === "pocket" ? 0.45 : 1 } },
  );
  if (record.ligand) {
    viewer.addStyle({
      resn: record.ligand.code,
      chain: record.ligand.chain || undefined,
      resi: record.ligand.resseq,
    }, { stick: { colorscheme: "greenCarbon", radius: mode === "pocket" ? 0.35 : 0.25 } });
  }
  if (mode === "pocket" && record.pocket.length) {
    const grouped = {};
    record.pocket.forEach((residue) => {
      grouped[residue.chain] = grouped[residue.chain] || [];
      grouped[residue.chain].push(residue.resseq);
    });
    Object.entries(grouped).forEach(([chain, resi]) => {
      viewer.addStyle({ chain, resi }, { stick: { radius: 0.12 } });
    });
    if (record.ligand) {
      viewer.zoomTo({ resn: record.ligand.code, chain: record.ligand.chain || undefined, resi: record.ligand.resseq }, 14);
    }
  } else {
    viewer.zoomTo();
  }
  if (mode === "surface") {
    viewer.addSurface(window.$3Dmol.SurfaceType.VDW, { opacity: 0.62, color: "white" }, { hetflag: false });
  }
  if (record.showBox && record.box) {
    viewer.addBox({
      center: { x: record.box.center_x, y: record.box.center_y, z: record.box.center_z },
      dimensions: { w: record.box.size_x, h: record.box.size_y, d: record.box.size_z },
      color: "#2a78d6",
      opacity: 0.85,
    });
  }
  viewer.render();
}

async function mountComplexViewer(report) {
  const container = document.getElementById("complex-viewer");
  if (!container) return;
  const ready = await waitFor3Dmol();
  if (!ready) {
    container.innerHTML = `<p class="viewer-fallback">The 3D viewer could not load. You can still use the checklist and copy the box settings.</p>`;
    return;
  }
  container.innerHTML = "";
  const viewer = window.$3Dmol.createViewer(container, { backgroundColor: "#fcfcfb" });
  viewer.addModel(report.pdb_text, "pdb");
  const record = {
    viewer,
    mode: "cartoon",
    ligand: report.selected_ligand,
    pocket: (report.viewer && report.viewer.pocket_residues) || [],
    box: state.complexBox || (report.pocket && report.pocket.box),
    showBox: false,
  };
  state.viewers["complex-viewer"] = record;
  applyComplexView(record, record.mode);
  const panel = container.closest(".viewer-panel");
  const markActive = (mode) => {
    panel.querySelectorAll("[data-complex-view]").forEach((button) => {
      button.classList.toggle("active", button.dataset.complexView === mode);
    });
  };
  markActive(record.mode);
  panel.querySelectorAll("[data-complex-view]").forEach((button) => {
    button.onclick = () => {
      applyComplexView(record, button.dataset.complexView);
      markActive(button.dataset.complexView);
    };
  });
  panel.querySelector("[data-complex-reset]").onclick = () => {
    applyComplexView(record, "cartoon");
    markActive("cartoon");
  };
}

async function validateComplexById(pdbId, extra = {}) {
  showStatus("Checking the structure…");
  const payload = await api("/api/complex/validate", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ pdb_id: pdbId, ...extra }),
  });
  renderComplex(payload);
  showStatus(payload.needs_ligand_choice ? "Pick the ligand that marks the pocket." : "Checklist ready.", payload.needs_ligand_choice ? "" : "ok");
}

async function validateComplexFile(file) {
  const problem = pdbUploadError(file);
  if (problem) throw new Error(problem);
  showStatus(`Checking ${file.name || "the PDB file"}…`);
  const body = new FormData();
  body.append("file", file, file.name || "upload.pdb");
  const payload = await api("/api/complex/validate-upload", { method: "POST", body });
  renderComplex(payload);
  showStatus(payload.needs_ligand_choice ? "Pick the ligand that marks the pocket." : "Checklist ready.", payload.needs_ligand_choice ? "" : "ok");
}

document.getElementById("complex-form").addEventListener("submit", async (event) => {
  event.preventDefault();
  const button = event.target.querySelector("button.primary");
  const pdbId = document.getElementById("complex-pdb-id").value.trim();
  if (!pdbId) {
    showStatus("Enter a 4-character PDB ID, try an example, or choose a PDB file.", "error");
    return;
  }
  setBusy(button, true, "Checking…");
  try {
    await validateComplexById(pdbId);
  } catch (error) {
    document.getElementById("complex-result").hidden = true;
    document.getElementById("complex-ligand-choice").hidden = true;
    showStatus(error.message, "error");
  } finally {
    setBusy(button, false);
  }
});

document.querySelectorAll("[data-example-pdb]").forEach((button) => {
  button.onclick = async () => {
    document.getElementById("complex-pdb-id").value = button.dataset.examplePdb;
    setBusy(button, true, "Checking…");
    try {
      await validateComplexById(button.dataset.examplePdb);
    } catch (error) {
      showStatus(error.message, "error");
    } finally {
      setBusy(button, false);
    }
  };
});

document.getElementById("complex-file").addEventListener("change", async (event) => {
  const input = event.target;
  const file = input.files && input.files[0];
  input.value = "";
  setPdbPickerBusy(true);
  try {
    await validateComplexFile(file);
  } catch (error) {
    showStatus(error.message || "Could not read the PDB file.", "error");
  } finally {
    setPdbPickerBusy(false);
  }
});

const complexDropzone = document.getElementById("complex-dropzone");
["dragenter", "dragover"].forEach((name) => {
  complexDropzone.addEventListener(name, (event) => {
    event.preventDefault();
    complexDropzone.classList.add("drag");
  });
});
["dragleave", "drop"].forEach((name) => {
  complexDropzone.addEventListener(name, (event) => {
    event.preventDefault();
    complexDropzone.classList.remove("drag");
  });
});
complexDropzone.addEventListener("drop", async (event) => {
  const file = event.dataTransfer.files[0];
  if (!file) return;
  try {
    await validateComplexFile(file);
  } catch (error) {
    showStatus(error.message, "error");
  }
});

async function showAppVersion() {
  try {
    const health = await api("/api/health");
    const label = health.version ? `v${health.version}` : "";
    if (!label) return;
    const badgeEl = document.getElementById("version-badge");
    const footerEl = document.getElementById("footer-version");
    if (badgeEl) badgeEl.textContent = label;
    if (footerEl) footerEl.textContent = label;
    document.title = `DockAssist ${label} — Ligand pre-screener`;
  } catch (_error) {
    // Keep the static v2.0.0 labels if the health check is unavailable.
  }
}

document.getElementById("ml-load-example").onclick = (event) => {
  loadExampleBatch(event.target);
};

window.addEventListener("resize", () => {
  if (state.batch && document.getElementById("chem-plot")) {
    drawScatter(
      document.getElementById("chem-plot"),
      state.batch.results.map((row) => ({
        x: row.molecular_weight,
        y: row.logp,
        label: row.name,
        pass: row.passes_lipinski,
        detail: `${row.name}<br>MW ${row.molecular_weight} · LogP ${row.logp}`,
      })),
      { xlabel: "Molecular weight (Da)", ylabel: "LogP", lipinski: true },
    );
  }
  if (state.pca && document.getElementById("pca-plot")) drawPcaPlot(state.pca);
});

updateMlPanel();
showAppVersion();

document.querySelectorAll(".tab").forEach((tab) => {
  tab.addEventListener("click", () => {
    document.querySelectorAll(".tab").forEach((item) => {
      item.classList.toggle("active", item === tab);
      item.setAttribute("aria-selected", item === tab ? "true" : "false");
    });
    document.querySelectorAll(".panel").forEach((panel) => {
      panel.classList.toggle("active", panel.id === `panel-${tab.dataset.tab}`);
    });
    if (tab.dataset.tab === "ml") {
      updateMlPanel();
      if (state.pca) renderPcaResult(state.pca);
      if (state.scored) renderScorePanels();
    }
  });
});
