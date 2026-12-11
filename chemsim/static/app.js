/* ChemSimLab Interactive Virtual Chemistry Workbench */

const PALETTE = [
  "#38bdf8", "#f472b6", "#4ade80", "#facc15",
  "#c084fc", "#fb923c", "#2dd4bf", "#f87171",
  "#a3e635", "#818cf8"
];

const SPECIES_COLORS = {
  "MnO4-(aq)": [147, 51, 234],
  "Fe^2+(aq)": [167, 243, 208],
  "Fe^3+(aq)": [245, 158, 11],
  "Cu^2+(aq)": [14, 165, 233],
  "NO2(g)": [180, 83, 9],
  "O3(g)": [147, 197, 253],
  "H2O(l)": [56, 189, 248],
  "I2(g)": [138, 43, 226],
  "Cl2(g)": [181, 230, 29],
  "CH4(g)": [148, 163, 184],
};

let presets = [];
let currentSteps = [];
let currentConc = {};
let currentFeed = {};
let lastResult = null;
let animFrameIdx = 0;
let isPlaying = true;
let animTimer = null;
let bubblePhase = 0;

// --- DOM Helpers ---
const $ = (id) => document.getElementById(id);

function showError(elId, msg) {
  const el = $(elId);
  if (!msg) {
    el.classList.add("hidden");
    el.textContent = "";
  } else {
    el.textContent = msg;
    el.classList.remove("hidden");
  }
}

// --- Tab Navigation ---
document.querySelectorAll(".tab-btn").forEach((btn) => {
  btn.addEventListener("click", () => {
    document.querySelectorAll(".tab-btn").forEach((b) => b.classList.remove("active"));
    document.querySelectorAll(".tab-panel").forEach((p) => p.classList.remove("active"));
    btn.classList.add("active");
    $(btn.dataset.tab).classList.add("active");
  });
});

// --- Conditional Reactor Fields ---
function updateReactorFieldVisibility() {
  const rtype = $("reactor-type").value;
  $("tau-group").classList.toggle("hidden", rtype !== "cstr");
  $("feed-rate-group").classList.toggle("hidden", rtype !== "semi_batch");
  $("jacket-group").classList.toggle("hidden", rtype !== "batch_jacketed");
  $("coolant-group").classList.toggle("hidden", rtype !== "batch_jacketed");
  renderConcInputs();
}
$("reactor-type").addEventListener("change", updateReactorFieldVisibility);

// --- Reaction Steps Builder ---
function renderReactionSteps() {
  const container = $("reaction-steps-container");
  container.innerHTML = "";
  currentSteps.forEach((step, idx) => {
    const card = document.createElement("div");
    card.className = "step-card";
    card.innerHTML = `
      <div class="step-top">
        <input type="text" class="input-text step-eq" data-idx="${idx}" value="${escapeHtml(step.equation)}" placeholder="e.g. A + 2 B <=> C" />
        <button class="btn btn-sm btn-danger" data-del="${idx}" title="Remove step">✕</button>
      </div>
      <div class="step-params">
        <div>
          <label>Rate Law</label>
          <select data-field="rate_law" data-idx="${idx}">
            <option value="mass_action" ${step.rate_law === "mass_action" ? "selected" : ""}>Mass Action</option>
            <option value="eyring" ${step.rate_law === "eyring" ? "selected" : ""}>Eyring TST</option>
            <option value="michaelis_menten" ${step.rate_law === "michaelis_menten" ? "selected" : ""}>Michaelis-Menten</option>
            <option value="langmuir_hinshelwood" ${step.rate_law === "langmuir_hinshelwood" ? "selected" : ""}>Langmuir-Hinshelwood</option>
            <option value="photochemical" ${step.rate_law === "photochemical" ? "selected" : ""}>Photochemical</option>
            <option value="electrochemical" ${step.rate_law === "electrochemical" ? "selected" : ""}>Electrochemical</option>
          </select>
        </div>
        <div>
          <label>${step.rate_law === "michaelis_menten" ? "k_cat (1/s)" : step.rate_law === "electrochemical" ? "E0 (V)" : "Pre-exp A"}</label>
          <input type="number" step="any" data-field="${step.rate_law === "michaelis_menten" ? "k_cat" : step.rate_law === "electrochemical" ? "e0_v" : "pre_exp_a"}" data-idx="${idx}"
            value="${step.rate_law === "michaelis_menten" ? (step.k_cat ?? 10) : step.rate_law === "electrochemical" ? (step.e0_v ?? 0) : (step.pre_exp_a ?? 1e4)}" />
        </div>
        <div>
          <label>${step.rate_law === "photochemical" ? "Light Flux" : step.rate_law === "electrochemical" ? "E_applied (V)" : "Ea (kJ/mol)"}</label>
          <input type="number" step="any" data-field="${step.rate_law === "photochemical" ? "light_intensity" : step.rate_law === "electrochemical" ? "applied_potential_v" : "ea_kj"}" data-idx="${idx}"
            value="${step.rate_law === "photochemical" ? (step.light_intensity ?? 1) : step.rate_law === "electrochemical" ? (step.applied_potential_v ?? 0.2) : (step.ea_kj ?? 45)}" />
        </div>
      </div>
    `;
    container.appendChild(card);
  });

  container.querySelectorAll(".step-eq").forEach((inp) => {
    inp.addEventListener("input", (e) => {
      currentSteps[Number(e.target.dataset.idx)].equation = e.target.value;
    });
  });

  container.querySelectorAll("[data-field]").forEach((inp) => {
    inp.addEventListener("change", (e) => {
      const idx = Number(e.target.dataset.idx);
      const field = e.target.dataset.field;
      const val = e.target.tagName === "SELECT" ? e.target.value : Number(e.target.value);
      currentSteps[idx][field] = val;
      if (field === "rate_law") renderReactionSteps();
    });
  });

  container.querySelectorAll("[data-del]").forEach((btn) => {
    btn.addEventListener("click", (e) => {
      if (currentSteps.length <= 1) return;
      currentSteps.splice(Number(e.target.dataset.del), 1);
      renderReactionSteps();
    });
  });
}

$("add-step-btn").addEventListener("click", () => {
  currentSteps.push({
    equation: "A -> B",
    rate_law: "mass_action",
    pre_exp_a: 1.0e4,
    ea_kj: 35.0,
    auto_balance: true,
  });
  renderReactionSteps();
});

function extractSpeciesTokensFromSteps() {
  const speciesSet = new Set(Object.keys(currentConc));
  currentSteps.forEach((st) => {
    const eq = st.equation || "";
    const sides = eq.split(/<=>|<->|⇌|⇄|-->|->|=>|→|=/);
    sides.forEach((side) => {
      side.split(/\s+\+\s+/).forEach((raw) => {
        const cleaned = raw.trim().replace(/^\d+(?:\.\d+)?\s*/, "");
        if (cleaned) speciesSet.add(cleaned);
      });
    });
  });
  return Array.from(speciesSet);
}

$("sync-species-btn").addEventListener("click", () => {
  const tokens = extractSpeciesTokensFromSteps();
  tokens.forEach((t) => {
    if (!(t in currentConc)) currentConc[t] = 0.0;
    if (!(t in currentFeed)) currentFeed[t] = 0.0;
  });
  renderConcInputs();
});

function renderConcInputs() {
  const container = $("species-conc-container");
  const showFeed = ["cstr", "semi_batch"].includes($("reactor-type").value);
  const keys = Array.from(new Set([...Object.keys(currentConc), ...Object.keys(currentFeed)]));
  container.innerHTML = `<div class="conc-row"><span class="field-label">Species</span><span class="field-label">Init (M)</span><span class="field-label">${showFeed ? "Feed (M)" : ""}</span></div>`;
  keys.forEach((sp) => {
    const row = document.createElement("div");
    row.className = "conc-row";
    row.innerHTML = `
      <span class="conc-name" title="${escapeHtml(sp)}">${escapeHtml(sp)}</span>
      <input type="number" step="0.01" min="0" class="input-num" data-conc="${escapeHtml(sp)}" value="${currentConc[sp] ?? 0}" />
      ${showFeed ? `<input type="number" step="0.01" min="0" class="input-num" data-feed="${escapeHtml(sp)}" value="${currentFeed[sp] ?? 0}" />` : `<span></span>`}
    `;
    container.appendChild(row);
  });

  container.querySelectorAll("[data-conc]").forEach((inp) => {
    inp.addEventListener("input", (e) => {
      currentConc[e.target.dataset.conc] = Number(e.target.value) || 0;
    });
  });
  container.querySelectorAll("[data-feed]").forEach((inp) => {
    inp.addEventListener("input", (e) => {
      currentFeed[e.target.dataset.feed] = Number(e.target.value) || 0;
    });
  });
}

// --- Load Presets ---
async function loadPresets() {
  const res = await fetch("/api/presets");
  const data = await res.json();
  presets = data.presets;
  const sel = $("preset-select");
  sel.innerHTML = "";
  presets.forEach((p) => {
    const opt = document.createElement("option");
    opt.value = p.id;
    opt.textContent = `[${p.category}] ${p.title}`;
    sel.appendChild(opt);
  });
  applyPreset(presets[0].id);
  runSimulation();
}

function applyPreset(presetId) {
  const p = presets.find((x) => x.id === presetId);
  if (!p) return;
  $("preset-desc").textContent = p.description;
  $("preset-learning").textContent = p.learning_note;
  const cfg = p.config;
  currentSteps = JSON.parse(JSON.stringify(cfg.reactions));
  currentConc = { ...cfg.initial_concentrations };
  currentFeed = { ...cfg.feed_concentrations };

  $("reactor-type").value = cfg.reactor_type;
  $("temp-k").value = cfg.temperature_k;
  $("pressure-bar").value = cfg.pressure_bar;
  $("t-end").value = cfg.t_end_s;
  $("volume-l").value = cfg.volume_l;
  $("tau-s").value = cfg.residence_time_s ?? 50;
  $("feed-rate").value = cfg.feed_rate_l_s ?? 0.01;
  $("ua-val").value = cfg.ua_w_per_k ?? 15;
  $("coolant-t").value = cfg.coolant_temp_k ?? cfg.temperature_k;

  renderReactionSteps();
  updateReactorFieldVisibility();
}

$("preset-select").addEventListener("change", (e) => {
  applyPreset(e.target.value);
  runSimulation();
});

function buildSimulatePayload() {
  return {
    reactions: currentSteps,
    initial_concentrations: currentConc,
    reactor_type: $("reactor-type").value,
    temperature_k: Number($("temp-k").value) || 298.15,
    pressure_bar: Number($("pressure-bar").value) || 1.0,
    volume_l: Number($("volume-l").value) || 1.0,
    t_end_s: Number($("t-end").value) || 30.0,
    n_points: 180,
    coolant_temp_k: Number($("coolant-t").value) || 298.15,
    ua_w_per_k: Number($("ua-val").value) || 0.0,
    residence_time_s: Number($("tau-s").value) || 50.0,
    feed_rate_l_s: Number($("feed-rate").value) || 0.0,
    feed_concentrations: currentFeed,
    feed_temperature_k: Number($("temp-k").value) || 298.15,
  };
}

// --- Run Simulation ---
async function runSimulation() {
  showError("sim-error", null);
  const payload = buildSimulatePayload();
  try {
    const res = await fetch("/api/simulate", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload),
    });
    const data = await res.json();
    if (!res.ok) {
      showError("sim-error", data.detail || "Simulation failed");
      return;
    }
    lastResult = data;
    // Update conc inputs cleanly to match compiled canonical species
    const syncedConc = {};
    data.species.forEach((sp) => {
      syncedConc[sp] = data.concentrations[sp][0];
    });
    currentConc = syncedConc;
    renderConcInputs();

    renderSimulationResults(data);
    startPlayback();
  } catch (err) {
    showError("sim-error", String(err));
  }
}

$("run-sim-btn").addEventListener("click", runSimulation);

function renderSimulationResults(data) {
  const n = data.times_s.length;
  $("time-scrubber").max = String(n - 1);
  $("time-scrubber").value = "0";
  animFrameIdx = 0;

  // KPIs (final / peak summary)
  const finalT = data.summary.final_temperature_k;
  $("kpi-temp").textContent = `${finalT.toFixed(1)} K`;
  $("kpi-pres").textContent = `${data.summary.final_pressure_bar.toFixed(2)} bar`;

  if (data.cell_potential_v) {
    const v0 = data.cell_potential_v[0];
    const vf = data.cell_potential_v[n - 1];
    $("kpi-sec").textContent = `${v0.toFixed(2)} → ${vf.toFixed(2)} V`;
  } else if (data.ph_series) {
    const ph0 = data.ph_series[0];
    const phf = data.ph_series[n - 1];
    $("kpi-sec").textContent = `pH ${ph0?.toFixed(2) ?? "-"} → ${phf?.toFixed(2) ?? "-"}`;
  } else {
    $("kpi-sec").textContent = `${data.summary.peak_reaction_rate_mol_l_s.toExponential(2)} M/s`;
  }

  $("kpi-drift").textContent = `${data.summary.mass_balance_drift_pct.toFixed(4)} %`;
  const riskEl = $("kpi-risk");
  riskEl.textContent = data.safety.runaway_risk;
  riskEl.className = `kpi-val risk-${data.safety.runaway_risk}`;

  // Charts
  drawConcentrationChart(data);
  drawThermoChart(data);
  drawAuxChart(data);
  renderDiagnostics(data);
  updateFrameAt(0);
}

// --- Animated Reactor Vessel ---
function updateFrameAt(idx) {
  if (!lastResult) return;
  animFrameIdx = Math.max(0, Math.min(lastResult.times_s.length - 1, idx));
  $("time-scrubber").value = String(animFrameIdx);
  $("time-readout").textContent = `t = ${lastResult.times_s[animFrameIdx].toFixed(2)} s`;

  // Badges
  const badgeBox = $("species-badges");
  badgeBox.innerHTML = "";
  lastResult.species.forEach((sp, i) => {
    const val = lastResult.concentrations[sp][animFrameIdx];
    const badge = document.createElement("span");
    badge.className = "sp-badge";
    badge.innerHTML = `<span class="sp-dot" style="background:${PALETTE[i % PALETTE.length]}"></span>${escapeHtml(sp)}: <b>${val.toFixed(3)}</b> M`;
    badgeBox.appendChild(badge);
  });

  drawVesselCanvas(lastResult, animFrameIdx);
  drawConcentrationChart(lastResult, animFrameIdx);
}

function startPlayback() {
  if (animTimer) clearInterval(animTimer);
  isPlaying = true;
  $("play-pause-btn").textContent = "❚❚ Pause";
  animTimer = setInterval(() => {
    if (!lastResult || !isPlaying) return;
    bubblePhase += 0.18;
    const nextIdx = (animFrameIdx + 1) % lastResult.times_s.length;
    updateFrameAt(nextIdx);
  }, 55);
}

$("play-pause-btn").addEventListener("click", () => {
  isPlaying = !isPlaying;
  $("play-pause-btn").textContent = isPlaying ? "❚❚ Pause" : "▶ Play";
});

$("time-scrubber").addEventListener("input", (e) => {
  isPlaying = false;
  $("play-pause-btn").textContent = "▶ Play";
  updateFrameAt(Number(e.target.value));
});

function computeMixtureColor(data, idx) {
  let r = 20, g = 90, b = 155, weight = 0.25;
  data.species.forEach((sp) => {
    const c = data.concentrations[sp][idx];
    const rgb = SPECIES_COLORS[sp];
    if (rgb && c > 0) {
      r += rgb[0] * c * 1.4;
      g += rgb[1] * c * 1.4;
      b += rgb[2] * c * 1.4;
      weight += c * 1.4;
    }
  });
  return `rgba(${Math.min(255, Math.round(r / weight))}, ${Math.min(255, Math.round(g / weight))}, ${Math.min(255, Math.round(b / weight))}, 0.72)`;
}

function drawVesselCanvas(data, idx) {
  const canvas = $("vessel-canvas");
  const ctx = canvas.getContext("2d");
  const w = canvas.width, h = canvas.height;
  ctx.clearRect(0, 0, w, h);

  const temp = data.temperatures_k[idx];
  const pres = data.pressures_bar[idx];
  const rtype = data.reactor_type;

  // Thermal background glow for high temperatures
  if (temp > 450) {
    const heat = Math.min(1, (temp - 450) / 1400);
    const grad = ctx.createRadialGradient(w / 2, h / 2 + 10, 20, w / 2, h / 2 + 10, 170);
    grad.addColorStop(0, `rgba(249, 115, 22, ${0.45 * heat})`);
    grad.addColorStop(1, "rgba(0,0,0,0)");
    ctx.fillStyle = grad;
    ctx.fillRect(0, 0, w, h);
  }

  // Vessel geometry
  const vx = 115, vy = 48, vw = 190, vh = 210;
  ctx.strokeStyle = "#64748b";
  ctx.lineWidth = 3;

  if (rtype === "pfr") {
    // Horizontal tubular PFR
    ctx.beginPath();
    ctx.roundRect(50, 105, 320, 100, 18);
    ctx.fillStyle = computeMixtureColor(data, idx);
    ctx.fill();
    ctx.stroke();
  } else {
    // Liquid fill level (grows in semi-batch)
    const fillFrac = rtype === "semi_batch" ? 0.45 + 0.38 * (idx / Math.max(1, data.times_s.length - 1)) : 0.72;
    const liqH = vh * fillFrac;
    const liqY = vy + vh - liqH;

    ctx.save();
    ctx.beginPath();
    ctx.roundRect(vx, vy, vw, vh, [8, 8, 28, 28]);
    ctx.clip();

    ctx.fillStyle = computeMixtureColor(data, idx);
    ctx.fillRect(vx, liqY, vw, liqH);

    // Meniscus wave
    ctx.strokeStyle = "rgba(255,255,255,0.45)";
    ctx.lineWidth = 2;
    ctx.beginPath();
    for (let x = vx; x <= vx + vw; x += 6) {
      const yOff = Math.sin((x + bubblePhase * 15) * 0.06) * 2.5;
      if (x === vx) ctx.moveTo(x, liqY + yOff);
      else ctx.lineTo(x, liqY + yOff);
    }
    ctx.stroke();

    // Animated bubbles / molecular agitation
    const rateMag = Object.values(data.rates[idx] || {}).reduce((a, b) => a + Math.abs(b), 0);
    const bubbleCount = Math.min(24, Math.max(4, Math.round(rateMag * 40 + 4)));
    ctx.fillStyle = "rgba(255,255,255,0.42)";
    for (let b = 0; b < bubbleCount; b++) {
      const bx = vx + 18 + ((b * 37) % (vw - 36));
      const travel = (bubblePhase * (18 + (b % 5) * 4) + b * 29) % liqH;
      const by = vy + vh - travel;
      ctx.beginPath();
      ctx.arc(bx, by, 2 + (b % 3), 0, Math.PI * 2);
      ctx.fill();
    }
    ctx.restore();

    // Vessel outline
    ctx.strokeStyle = "#94a3b8";
    ctx.lineWidth = 3;
    ctx.beginPath();
    ctx.roundRect(vx, vy, vw, vh, [8, 8, 28, 28]);
    ctx.stroke();

    // Impeller shaft
    const bladeSpan = 28 * Math.abs(Math.cos(bubblePhase * 1.4)) + 4;
    ctx.strokeStyle = "#cbd5e1";
    ctx.lineWidth = 3;
    ctx.beginPath();
    ctx.moveTo(w / 2, 26);
    ctx.lineTo(w / 2, vy + vh - 32);
    ctx.moveTo(w / 2 - bladeSpan, vy + vh - 32);
    ctx.lineTo(w / 2 + bladeSpan, vy + vh - 32);
    ctx.stroke();

    // CSTR inlet/outlet pipes
    if (rtype === "cstr" || rtype === "semi_batch") {
      ctx.strokeStyle = "#38bdf8";
      ctx.lineWidth = 4;
      ctx.beginPath();
      ctx.moveTo(40, 80);
      ctx.lineTo(vx, 80);
      ctx.stroke();
      ctx.fillStyle = "#38bdf8";
      ctx.font = "11px monospace";
      ctx.fillText("FEED", 44, 72);
    }
    if (rtype === "cstr") {
      ctx.strokeStyle = "#4ade80";
      ctx.beginPath();
      ctx.moveTo(vx + vw, 220);
      ctx.lineTo(w - 35, 220);
      ctx.stroke();
      ctx.fillStyle = "#4ade80";
      ctx.fillText("OUT", w - 70, 212);
    }
  }

  // Live telemetry overlay
  ctx.fillStyle = "#e2e8f0";
  ctx.font = "bold 12px monospace";
  ctx.fillText(`T = ${temp.toFixed(1)} K (${(temp - 273.15).toFixed(1)} °C)`, 14, 24);
  ctx.fillText(`P = ${pres.toFixed(2)} bar`, 14, 42);
  if (data.ph_series && data.ph_series[idx] !== null) {
    ctx.fillStyle = "#a855f7";
    ctx.fillText(`pH = ${data.ph_series[idx].toFixed(2)}`, w - 105, 24);
  } else if (data.cell_potential_v) {
    ctx.fillStyle = "#facc15";
    ctx.fillText(`E = ${data.cell_potential_v[idx].toFixed(3)} V`, w - 115, 24);
  }
}

// --- High-DPI Canvas Line Charts ---
function drawMultiSeriesChart(canvasId, xVals, seriesList, yLabel, cursorIdx = null) {
  const canvas = $(canvasId);
  const ctx = canvas.getContext("2d");
  const w = canvas.width, h = canvas.height;
  ctx.clearRect(0, 0, w, h);

  const pad = { top: 24, right: 20, bottom: 34, left: 56 };
  const plotW = w - pad.left - pad.right;
  const plotH = h - pad.top - pad.bottom;

  let yMin = Infinity, yMax = -Infinity;
  seriesList.forEach((s) => {
    s.values.forEach((v) => {
      if (v < yMin) yMin = v;
      if (v > yMax) yMax = v;
    });
  });
  if (!isFinite(yMin) || !isFinite(yMax)) return;
  if (Math.abs(yMax - yMin) < 1e-9) {
    yMin -= 0.5;
    yMax += 0.5;
  } else {
    const margin = (yMax - yMin) * 0.08;
    yMin = Math.max(0, yMin) === 0 && yMin >= 0 ? 0 : yMin - margin;
    yMax += margin;
  }

  const xMin = xVals[0], xMax = xVals[xVals.length - 1];
  const mapX = (x) => pad.left + ((x - xMin) / Math.max(1e-12, xMax - xMin)) * plotW;
  const mapY = (y) => pad.top + plotH - ((y - yMin) / Math.max(1e-12, yMax - yMin)) * plotH;

  // Gridlines
  ctx.strokeStyle = "#1e293b";
  ctx.lineWidth = 1;
  ctx.fillStyle = "#94a3b8";
  ctx.font = "11px monospace";
  for (let i = 0; i <= 4; i++) {
    const gy = pad.top + (plotH * i) / 4;
    const val = yMax - ((yMax - yMin) * i) / 4;
    ctx.beginPath();
    ctx.moveTo(pad.left, gy);
    ctx.lineTo(w - pad.right, gy);
    ctx.stroke();
    ctx.fillText(Math.abs(val) < 0.01 && val !== 0 ? val.toExponential(1) : val.toFixed(2), 6, gy + 4);
  }

  for (let i = 0; i <= 4; i++) {
    const gx = pad.left + (plotW * i) / 4;
    const xVal = xMin + ((xMax - xMin) * i) / 4;
    ctx.beginPath();
    ctx.moveTo(gx, pad.top);
    ctx.lineTo(gx, pad.top + plotH);
    ctx.stroke();
    ctx.fillText(xVal.toFixed(1), gx - 12, h - 10);
  }

  // Cursor line
  if (cursorIdx !== null && xVals[cursorIdx] !== undefined) {
    const cx = mapX(xVals[cursorIdx]);
    ctx.strokeStyle = "rgba(255,255,255,0.28)";
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    ctx.moveTo(cx, pad.top);
    ctx.lineTo(cx, pad.top + plotH);
    ctx.stroke();
    ctx.setLineDash([]);
  }

  // Curves
  seriesList.forEach((s) => {
    ctx.strokeStyle = s.color;
    ctx.lineWidth = 2.2;
    ctx.beginPath();
    s.values.forEach((v, idx) => {
      const px = mapX(xVals[idx]);
      const py = mapY(v);
      if (idx === 0) ctx.moveTo(px, py);
      else ctx.lineTo(px, py);
    });
    ctx.stroke();
  });

  // Top legend
  let lx = pad.left;
  ctx.font = "11px sans-serif";
  seriesList.slice(0, 6).forEach((s) => {
    ctx.fillStyle = s.color;
    ctx.fillRect(lx, 7, 10, 10);
    ctx.fillStyle = "#e2e8f0";
    ctx.fillText(s.label, lx + 14, 16);
    lx += Math.min(130, ctx.measureText(s.label).width + 26);
  });
}

function drawConcentrationChart(data, cursorIdx = 0) {
  const series = data.species.map((sp, i) => ({
    label: sp,
    color: PALETTE[i % PALETTE.length],
    values: data.concentrations[sp],
  }));
  drawMultiSeriesChart("conc-chart", data.times_s, series, "mol/L", cursorIdx);
}

function drawThermoChart(data) {
  const series = [
    { label: "Temp (K)", color: "#fb923c", values: data.temperatures_k },
    { label: "Pressure (bar x10)", color: "#38bdf8", values: data.pressures_bar.map((p) => p * 10) },
  ];
  drawMultiSeriesChart("thermo-chart", data.times_s, series, "K / bar");
}

function drawAuxChart(data) {
  if (data.cell_potential_v) {
    $("aux-chart-title").textContent = "Nernst Cell Potential E(t)";
    $("aux-chart-sub").textContent = "Volts (V)";
    drawMultiSeriesChart("aux-chart", data.times_s, [
      { label: "E_cell (V)", color: "#facc15", values: data.cell_potential_v },
    ], "V");
  } else if (data.ph_series) {
    $("aux-chart-title").textContent = "Aqueous pH Trajectory";
    $("aux-chart-sub").textContent = "pH units";
    drawMultiSeriesChart("aux-chart", data.times_s, [
      { label: "pH", color: "#c084fc", values: data.ph_series.map((v) => v ?? 7.0) },
    ], "pH");
  } else {
    $("aux-chart-title").textContent = "Net Reaction Rates r_j(t)";
    $("aux-chart-sub").textContent = "mol/(L·s)";
    const stepKeys = Object.keys(data.rates[0] || {});
    const series = stepKeys.map((rk, i) => ({
      label: rk,
      color: PALETTE[(i + 2) % PALETTE.length],
      values: data.rates.map((row) => row[rk]),
    }));
    drawMultiSeriesChart("aux-chart", data.times_s, series, "mol/(L·s)");
  }
}

function renderDiagnostics(data) {
  const box = $("diagnostics-body");
  const convEntries = Object.entries(data.summary.conversions_pct || {});
  const convHtml = convEntries.length
    ? convEntries.map(([sp, v]) => `<div><code>${escapeHtml(sp)}</code>: <b>${v}%</b></div>`).join("")
    : `<div class="muted-small">No net reactant consumption / equilibrium at t=0.</div>`;

  const hazardsHtml = data.safety.species_hazards.length
    ? data.safety.species_hazards.map((h) => `<span class="sp-badge">${escapeHtml(h)}</span>`).join(" ")
    : `<span class="muted-small">No special GHS hazard flags triggered.</span>`;

  box.innerHTML = `
    <div class="diag-box">
      <h4>Compiled Reaction Steps</h4>
      ${data.compiled_equations.map((eq) => `<div><code>${escapeHtml(eq)}</code></div>`).join("")}
    </div>
    <div class="diag-box">
      <h4>Reactant Conversions</h4>
      ${convHtml}
    </div>
    <div class="diag-box">
      <h4>Thermal &amp; Pressure Safety</h4>
      <div>Runaway Risk: <b class="risk-${data.safety.runaway_risk}">${data.safety.runaway_risk}</b></div>
      <div>Peak T: <b>${data.safety.max_temperature_k} K</b> (ΔT = ${data.safety.adiabatic_temp_rise_k} K)</div>
      <div>Peak P: <b>${data.safety.max_pressure_bar} bar</b></div>
    </div>
    <div class="diag-box">
      <h4>Material Hazard Alerts</h4>
      ${hazardsHtml}
    </div>
  `;
}

// --- Exports ---
$("export-json-btn").addEventListener("click", () => {
  if (!lastResult) return;
  downloadFile("chemsim_trajectory.json", JSON.stringify(lastResult, null, 2), "application/json");
});

$("export-csv-btn").addEventListener("click", () => {
  if (!lastResult) return;
  const cols = ["time_s", "temp_k", "pressure_bar", ...lastResult.species];
  const rows = [cols.join(",")];
  lastResult.times_s.forEach((t, i) => {
    const vals = [t, lastResult.temperatures_k[i], lastResult.pressures_bar[i], ...lastResult.species.map((sp) => lastResult.concentrations[sp][i])];
    rows.push(vals.join(","));
  });
  downloadFile("chemsim_trajectory.csv", rows.join("\n"), "text/csv");
});

function downloadFile(filename, content, mime) {
  const blob = new Blob([content], { type: mime });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = filename;
  a.click();
}

// --- TAB 2: Balancer & Thermodynamics Studio ---
async function analyzeThermo() {
  showError("thermo-error", null);
  const eq = $("thermo-eq-input").value.trim();
  const T = Number($("thermo-t-input").value) || 298.15;
  const P = Number($("thermo-p-input").value) || 1.0;

  try {
    const [balRes, thRes] = await Promise.all([
      fetch("/api/balance", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ equation: eq }),
      }),
      fetch("/api/thermo", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ equation: eq, temperature_k: T, pressure_bar: P }),
      }),
    ]);

    const bal = await balRes.json();
    const th = await thRes.json();
    if (!balRes.ok || !thRes.ok) {
      showError("thermo-error", bal.detail || th.detail || "Analysis failed");
      return;
    }

    $("thermo-results").classList.remove("hidden");
    $("balanced-eq-box").textContent = bal.formatted;

    const badges = Object.entries(bal.atom_balance)
      .map(([el, cnt]) => `<span class="sp-badge">${el}: ${cnt} balanced</span>`)
      .join("");
    $("conservation-badges").innerHTML =
      badges + `<span class="sp-badge">Net Charge: ${bal.charge_balance}</span>`;

    $("thermo-kpis").innerHTML = `
      <div class="kpi-card"><span class="kpi-label">ΔH(${T} K)</span><strong class="kpi-val">${th.delta_h_t_kj.toFixed(2)} kJ/mol</strong></div>
      <div class="kpi-card"><span class="kpi-label">ΔG(${T} K)</span><strong class="kpi-val">${th.delta_g_t_kj.toFixed(2)} kJ/mol</strong></div>
      <div class="kpi-card"><span class="kpi-label">ΔS(${T} K)</span><strong class="kpi-val">${th.delta_s_t_j.toFixed(2)} J/mol·K</strong></div>
      <div class="kpi-card"><span class="kpi-label">K_eq(T)</span><strong class="kpi-val">${th.k_eq.toExponential(3)}</strong></div>
    `;

    $("le-chatelier-list").innerHTML = th.le_chatelier_notes
      .map((n) => `<li>${escapeHtml(n)}</li>`)
      .join("");

    const rowsHtml = th.species_data
      .map(
        (s) => `
      <tr>
        <td><b>${s.stoich_coeff}</b></td>
        <td><code>${escapeHtml(s.canonical)}</code></td>
        <td>${escapeHtml(s.name)}</td>
        <td>${s.dh_f.toFixed(1)}</td>
        <td>${s.dg_f.toFixed(1)}</td>
        <td>${s.s_0.toFixed(1)}</td>
        <td>${s.cp.toFixed(1)}</td>
        <td>${escapeHtml(s.source)}</td>
      </tr>`
      )
      .join("");

    $("species-thermo-table").innerHTML = `
      <table class="data-table">
        <thead><tr><th>ν</th><th>Species</th><th>Name</th><th>ΔHf°</th><th>ΔGf°</th><th>S°</th><th>Cp°</th><th>Source</th></tr></thead>
        <tbody>${rowsHtml}</tbody>
      </table>
    `;
  } catch (err) {
    showError("thermo-error", String(err));
  }
}

$("analyze-thermo-btn").addEventListener("click", analyzeThermo);
document.querySelectorAll(".chip[data-eq]").forEach((btn) => {
  btn.addEventListener("click", () => {
    $("thermo-eq-input").value = btn.dataset.eq;
    analyzeThermo();
  });
});

// --- TAB 3: Parameter Sweep Lab ---
$("run-sweep-btn").addEventListener("click", async () => {
  showError("sweep-error", null);
  const param = $("sweep-param").value;
  const minVal = Number($("sweep-min").value);
  const maxVal = Number($("sweep-max").value);
  const steps = Math.max(3, Math.min(40, Number($("sweep-steps").value) || 12));
  const values = [];
  for (let i = 0; i < steps; i++) {
    values.push(minVal + ((maxVal - minVal) * i) / (steps - 1));
  }

  try {
    const res = await fetch("/api/sweep", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        simulation: buildSimulatePayload(),
        parameter: param,
        values,
      }),
    });
    const data = await res.json();
    if (!res.ok) {
      showError("sweep-error", data.detail || "Sweep failed");
      return;
    }

    const pts = data.points;
    const xVals = pts.map((p) => p.value);
    const speciesKeys = Object.keys(pts[0].final_concentrations);
    const series = speciesKeys.map((sp, idx) => ({
      label: `${sp} (final M)`,
      color: PALETTE[idx % PALETTE.length],
      values: pts.map((p) => p.final_concentrations[sp]),
    }));
    drawMultiSeriesChart("sweep-chart", xVals, series, "mol/L");
  } catch (err) {
    showError("sweep-error", String(err));
  }
});

function escapeHtml(str) {
  return String(str)
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

// Init
loadPresets();
analyzeThermo();
