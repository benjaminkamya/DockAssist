const state = {
  batch: null,
  scored: null,
  scoreFilter: "all",
  scoreSortKey: "rank",
  scoreSortDir: 1,
  sortKey: "name",
  sortDir: 1,
  filter: "all",
  viewers: {},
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
          <button type="button" class="primary" id="score-batch">Score batch with ML</button>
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
document.getElementById("load-example").onclick = async (event) => {
  setBusy(event.target, true, "Loading…");
  try {
    showStatus("Screening example ligands…");
    state.batch = await api("/api/batch/example");
    state.scored = null;
    renderBatch();
    showStatus(`Screened ${state.batch.summary.screened} unique ligands from example_ligands.csv.`, "ok");
  } catch (error) {
    showStatus(error.message, "error");
  } finally {
    setBusy(event.target, false);
  }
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
  let xMin = Math.min(0, ...xs);
  let xMax = Math.max(options.lipinski ? 650 : 1, ...xs);
  let yMin = Math.min(options.lipinski ? -2 : Math.min(...ys) - 0.5, ...ys);
  let yMax = Math.max(options.lipinski ? 7 : Math.max(...ys) + 0.5, ...ys);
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

  canvas.onmousemove = (event) => {
    const rect = canvas.getBoundingClientRect();
    const mx = event.clientX - rect.left;
    const my = event.clientY - rect.top;
    const hit = drawn.find((point) => Math.hypot(point.cx - mx, point.cy - my) < 9);
    if (!hit) {
      tooltip.hidden = true;
      return;
    }
    tooltip.hidden = false;
    tooltip.innerHTML = hit.detail || hit.label;
    tooltip.style.left = `${event.clientX + 12}px`;
    tooltip.style.top = `${event.clientY + 12}px`;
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

document.getElementById("run-pca").onclick = async (event) => {
  if (!state.batch) {
    showStatus("Run a batch screen first so PCA has a descriptor table.", "error");
    return;
  }
  setBusy(event.target, true, "Projecting…");
  try {
    const payload = await api("/api/ml/pca", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        smiles: state.batch.results.map((row) => row.smiles),
        names: state.batch.results.map((row) => row.name),
        k: Number(document.getElementById("kmeans-k").value),
      }),
    });
    const root = document.getElementById("pca-result");
    const kmeans = payload.kmeans;
    root.innerHTML = `
      <p>PC1 ${(payload.explained_variance_ratio.pc1 * 100).toFixed(1)}% ·
         PC2 ${(payload.explained_variance_ratio.pc2 * 100).toFixed(1)}% ·
         total ${(payload.explained_variance_total * 100).toFixed(1)}%</p>
      <p>K-Means k=${kmeans.k} · silhouette ${kmeans.silhouette ?? "n/a"} ·
         inertia ${kmeans.inertia} · silhouette suggests k=${kmeans.suggested_k_by_silhouette}</p>
      <canvas id="pca-plot" class="plot"></canvas>
      <h3>Elbow / silhouette</h3>
      <div class="table-wrap">
      <table class="metrics-table">
        <thead><tr><th>k</th><th>Inertia</th><th>Silhouette</th></tr></thead>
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
      <h3>Descriptor loadings</h3>
      ${renderBars(payload.loadings.map((row) => ({ ...row, importance: row.pc1 })), "importance")}
      <p class="muted">${payload.note} ${kmeans.note}</p>
    `;
    drawScatter(
      document.getElementById("pca-plot"),
      payload.points.map((point) => ({
        x: point.pc1,
        y: point.pc2,
        label: point.name,
        color: CLUSTER_COLORS[point.cluster % CLUSTER_COLORS.length],
        detail: `${point.name}<br>cluster ${point.cluster + 1} · PC1 ${point.pc1} · PC2 ${point.pc2}`,
      })),
      { xlabel: "PC1", ylabel: "PC2", lipinski: false },
    );
    showStatus("");
  } catch (error) {
    showStatus(error.message, "error");
  } finally {
    setBusy(event.target, false);
  }
};

function filteredScoreRows() {
  if (!state.scored) return [];
  let rows = [...state.scored.results];
  if (state.scoreFilter === "shortlist") {
    rows = rows.filter((row) => row.docking_ready && row.bbb_prediction === "BBB+");
  }
  if (state.scoreFilter === "docking") rows = rows.filter((row) => row.docking_ready);
  if (state.scoreFilter === "bbb") rows = rows.filter((row) => row.bbb_prediction === "BBB+");
  rows.sort((a, b) => {
    const left = a[state.scoreSortKey];
    const right = b[state.scoreSortKey];
    if (left === right) return 0;
    return (left > right ? 1 : -1) * state.scoreSortDir;
  });
  return rows;
}

function scoreTableHtml() {
  const payload = state.scored;
  const rows = filteredScoreRows();
  return `
    <p>${payload.n_molecules} scored · ${payload.shortlist_count} docking-ready BBB+ ·
       BBB ${payload.bbb_model_name} · solubility ${payload.solubility_model_name}</p>
    <div class="toolbar">
      <select id="score-filter">
        <option value="all">All scored ligands</option>
        <option value="shortlist">Docking-ready + BBB+</option>
        <option value="docking">Docking-ready only</option>
        <option value="bbb">BBB+ only</option>
      </select>
      <button type="button" class="primary" id="download-combined-csv">Download Combined CSV</button>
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

function bindScoreTableControls(root) {
  const filter = root.querySelector("#score-filter");
  if (filter) {
    filter.value = state.scoreFilter;
    filter.onchange = (event) => {
      state.scoreFilter = event.target.value;
      renderScorePanels();
    };
  }
  const download = root.querySelector("#download-combined-csv");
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
  const html = scoreTableHtml();
  ["batch-score", "ml-score"].forEach((id) => {
    const root = document.getElementById(id);
    if (!root) return;
    root.hidden = false;
    root.innerHTML = id === "batch-score" ? `<article class="card"><h2>ML-scored docking shortlist</h2>${html}</article>` : html;
    bindScoreTableControls(root);
  });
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
  if (!state.batch) {
    showStatus("Screen a batch in Tab 2 first, then score those ligands with the ML models.", "error");
    const mlRoot = document.getElementById("ml-score");
    if (mlRoot) {
      mlRoot.innerHTML = `<p class="muted">No screened batch is loaded yet. Open Batch CSV, screen a file, then return here.</p>`;
    }
    return;
  }
  setBusy(button, true, "Scoring…");
  try {
    showStatus("Fitting teaching models and scoring the screened batch…");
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
    showStatus(`Scored ${state.scored.n_molecules} ligands with the BBB and solubility models.`, "ok");
  } catch (error) {
    showStatus(error.message, "error");
  } finally {
    setBusy(button, false);
  }
}

document.getElementById("score-screened-batch").onclick = (event) => {
  scoreCurrentBatch(event.target, "ml-score");
};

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
    if (tab.dataset.tab === "ml" && !state.batch) {
      document.getElementById("ml-score").innerHTML =
        `<p class="muted">No screened batch is loaded yet. Open Batch CSV, screen a file, then return here.</p>`;
    }
  });
});
