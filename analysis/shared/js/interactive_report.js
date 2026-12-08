/**
 * GLASS interactive analysis report UI (plot + table + 3Dmol viewer).
 * Boot: window.GLASS_REPORT = { embedded, chain, construct, motif, markerMap }
 * DEBUG: window.GLASS_HTML_VIEW_DEBUG = true
 */
(function () {
"use strict";

const BOOT = window.GLASS_REPORT || {};
const EMBEDDED = BOOT.embedded || {};
const CHAIN = BOOT.chain || "A";
const CONSTRUCT = BOOT.construct || "";
const MOTIF = BOOT.motif || "NxS/T";
const MARKER_MAP = BOOT.markerMap || {};

let DATA = EMBEDDED;
let selectedPos = null;
let sortKey = "position";
let sortAsc = true;
let sortPreset = "pos";  // ptm | reu | both | pos | custom
let viewer = null;
let nativeModel = null;
let surfaceObj = null;
let surfaceGen = 0;
const overlayModels = {};
let _wtSequonCache = null;

const G3 = window.Glass3D;
if (!G3) console.error("Glass3D missing — expected js/glass_3dmol.js");

function dbg() {
  if (!window.GLASS_HTML_VIEW_DEBUG) return;
  console.debug.apply(console, ["[glass-report]"].concat([].slice.call(arguments)));
}

function isLightBg() {
  return !!(document.getElementById("chkWhiteBg") || {}).checked;
}
function syncAccentCssVars() {
  G3.syncAccentCssVars(document.documentElement, isLightBg(), { WT: "--wt", INTRO: "--intro" });
}
function ptmColor(v) { return G3.ptmColor(v, isLightBg()); }

const DEFAULT_VIEW = {
  cartoon: true,
  atoms: false,
  surface: false,
  surfacePtm: false,
  ptmColor: false,
  showSelectedGlycan: true,
  decoyBackbone: false,
  alignDecoy: true,
  hideNativeWithDecoy: false,
  whiteBg: false,
};

const chainColor = G3.makeChainColorFn(CHAIN, { getLightBg: isLightBg });
let _posByNum = null;
let _posByResi = null;
let _chainListCache = null;

function applyViewerBackground() {
  if (!viewer) return;
  syncAccentCssVars();
  const el = document.getElementById("viewerCanvas") || document.getElementById("viewer");
  G3.setBackground(viewer, isLightBg(), el);
  viewer.render();
}

function rebuildPositionIndexes() {
  _wtSequonCache = null;
  _posByNum = Object.create(null);
  _posByResi = Object.create(null);
  _chainListCache = null;
  for (const p of DATA.positions || []) {
    const n = Number(p.position);
    if (!Number.isFinite(n)) continue;
    _posByNum[n] = p;
    for (let r = n; r <= n + 2; r++) _posByResi[r] = p;
  }
}

function wtSequonSet() {
  if (_wtSequonCache) return _wtSequonCache;
  _wtSequonCache = new Set((DATA.wt_sequon_positions || []).map(Number));
  return _wtSequonCache;
}

function positionRow(pos) {
  if (!_posByNum) rebuildPositionIndexes();
  const n = Number(pos);
  return Number.isFinite(n) ? (_posByNum[n] || null) : null;
}

function positionByResi(resi) {
  if (!_posByResi) rebuildPositionIndexes();
  const r = Number(resi);
  return Number.isFinite(r) ? (_posByResi[r] || null) : null;
}

function isWildtypePosition(pos) {
  const n = Number(pos);
  if (wtSequonSet().has(n)) return true;
  const p = positionRow(n);
  return !!(p && String(p.color || "").toLowerCase().includes("wild-type"));
}

function sequonColor(pos) {
  if (document.getElementById("chkPtmColor").checked) {
    const p = positionRow(pos);
    if (p && Number.isFinite(Number(p.ptm))) return ptmColor(Number(p.ptm));
  }
  return isWildtypePosition(pos)
    ? G3.accentHex("WT", isLightBg())
    : G3.accentHex("INTRO", isLightBg());
}

function designChainAtomColor(atom, usePtm) {
  const ch = atom.chain ? String(atom.chain) : "";
  if (ch && ch !== String(CHAIN)) return chainColor(ch);
  if (!usePtm) return chainColor(CHAIN);
  const hit = positionByResi(atom.resi);
  if (hit) return ptmColor(Number(hit.ptm));
  return chainColor(CHAIN);
}

function syncPtmColorbar() {
  const el = document.getElementById("ptmColorbar");
  const ramp = document.getElementById("ptmColorbarRamp");
  if (!el || !ramp || !G3) return;
  const on = !!(document.getElementById("chkPtmColor").checked
    || document.getElementById("chkSurfacePtm").checked);
  el.classList.toggle("visible", on);
  el.classList.toggle("light", isLightBg());
  el.setAttribute("aria-hidden", on ? "false" : "true");
  const css = G3.ptmColorScaleCss(isLightBg(), "to top");
  ramp.style.background = css;
  dbg("syncPtmColorbar", { on, light: isLightBg(), css });
}

/** Color N–X–S/T triplet (Asn and +1,+2) on the native/start model. */
function styleSequonTriplet(pos, color, opacity) {
  const n = Number(pos);
  for (const resi of [n, n + 1, n + 2]) {
    viewer.setStyle(
      { model: nativeModel, chain: CHAIN, resi },
      {
        cartoon: { color, opacity },
        stick: { color, radius: 0.2 },
      }
    );
  }
}

function cutoffs() {
  return {
    ptm: Number.isFinite(DATA.ptm_cutoff) ? DATA.ptm_cutoff : 0.5,
    reu: Number.isFinite(DATA.score_cutoff) ? DATA.score_cutoff : Infinity,
  };
}

function parseOptNumber(id) {
  const raw = (document.getElementById(id).value || "").trim();
  if (raw === "") return null;
  const v = Number(raw);
  return Number.isFinite(v) ? v : null;
}

function setSortPreset(preset) {
  sortPreset = preset;
  if (preset === "ptm") { sortKey = "ptm"; sortAsc = false; }          // higher PTM better
  else if (preset === "reu") { sortKey = "d_total_score"; sortAsc = true; } // lower ΔE better
  else if (preset === "both") { sortKey = "ptm"; sortAsc = false; }     // then ΔE asc as tie-break
  else { sortKey = "position"; sortAsc = true; }
  document.querySelectorAll(".score-filters [data-preset]").forEach(btn => {
    btn.classList.toggle("active", btn.getAttribute("data-preset") === preset);
  });
}

function formatSeqDiff(before, after, pos) {
  const a = before || "";
  const b = after || "";
  if (!a && !b) return "—";
  const n = Math.max(a.length, b.length);
  const wt = isWildtypePosition(pos);
  // Motif windows are typically 7-mers with Asn at index 2 (N–X–S/T).
  let html = "";
  for (let i = 0; i < n; i++) {
    const ca = a[i] || "";
    const cb = b[i] || "";
    const ch = cb || ca;
    const inSequon = n >= 5 && i >= 2 && i <= 4;
    if (wt && inSequon) html += `<span class="wt-seq">${ch}</span>`;
    else if (!wt && ca && cb && ca !== cb) html += `<span class="mut">${cb}</span>`;
    else if (!wt && inSequon) html += `<span class="mut">${ch}</span>`;
    else html += ch;
  }
  return html || "—";
}

async function loadJSON() {
  try {
    const r = await fetch("data/positions.json");
    if (r.ok) DATA = await r.json();
  } catch (e) {
    console.warn("Using embedded positions.json", e);
  }
  rebuildPositionIndexes();
  document.getElementById("status").textContent =
    `${DATA.positions.length} positions · serve via http.server for 3D PDB fetch`;
}

function passesScoreFilters(p) {
  const c = cutoffs();
  const ptmOk = Number.isFinite(p.ptm);
  const reuOk = Number.isFinite(p.d_total_score);
  const wantPtm = document.getElementById("fltPtmPass").checked;
  const wantReu = document.getElementById("fltReuPass").checked;
  const wantBoth = document.getElementById("fltBothPass").checked;
  if (wantBoth || (wantPtm && wantReu)) {
    if (!(ptmOk && reuOk && p.ptm >= c.ptm && p.d_total_score <= c.reu)) return false;
  } else {
    if (wantPtm && !(ptmOk && p.ptm >= c.ptm)) return false;
    if (wantReu && !(reuOk && p.d_total_score <= c.reu)) return false;
  }
  const ptmMin = parseOptNumber("fltPtmMin");
  const ptmMax = parseOptNumber("fltPtmMax");
  const reuMin = parseOptNumber("fltReuMin");
  const reuMax = parseOptNumber("fltReuMax");
  if (ptmMin != null && !(ptmOk && p.ptm >= ptmMin)) return false;
  if (ptmMax != null && !(ptmOk && p.ptm <= ptmMax)) return false;
  if (reuMin != null && !(reuOk && p.d_total_score >= reuMin)) return false;
  if (reuMax != null && !(reuOk && p.d_total_score <= reuMax)) return false;
  return true;
}

function cmpNum(a, b, asc) {
  const aOk = Number.isFinite(a), bOk = Number.isFinite(b);
  if (!aOk && !bOk) return 0;
  if (!aOk) return 1;
  if (!bOk) return -1;
  if (a === b) return 0;
  return (a < b ? -1 : 1) * (asc ? 1 : -1);
}

function filteredPositions() {
  const q = (document.getElementById("filterText").value || "").trim().toLowerCase();
  let rows = DATA.positions.slice();
  if (q) {
    rows = rows.filter(p =>
      String(p.position).includes(q) ||
      (p.color || "").toLowerCase().includes(q) ||
      (p.sequon_type || "").toLowerCase().includes(q) ||
      (p.seq_before || "").toLowerCase().includes(q) ||
      (p.seq_after || "").toLowerCase().includes(q)
    );
  }
  rows = rows.filter(passesScoreFilters);
  rows.sort((a, b) => {
    if (sortPreset === "both") {
      // Best candidates: high PTM first, then low ΔE; keep position as final tie-break.
      let c = cmpNum(a.ptm, b.ptm, false);
      if (c) return c;
      c = cmpNum(a.d_total_score, b.d_total_score, true);
      if (c) return c;
      return cmpNum(a.position, b.position, true);
    }
    if (sortKey === "ptm" || sortKey === "d_total_score" || sortKey === "position") {
      const c = cmpNum(a[sortKey], b[sortKey], sortAsc);
      if (c) return c;
      return cmpNum(a.position, b.position, true);
    }
    const av = a[sortKey], bv = b[sortKey];
    if (av === bv) return 0;
    if (av == null || av === "") return 1;
    if (bv == null || bv === "") return -1;
    return (av < bv ? -1 : 1) * (sortAsc ? 1 : -1);
  });
  return rows;
}

function renderTable() {
  const tb = document.querySelector("#posTable tbody");
  tb.innerHTML = "";
  const rows = filteredPositions();
  const countEl = document.getElementById("filterCount");
  if (countEl) {
    const c = cutoffs();
    countEl.textContent =
      `showing ${rows.length} / ${DATA.positions.length}` +
      ` · cutoffs PTM≥${c.ptm} , ΔE≤${Number.isFinite(c.reu) ? c.reu.toFixed(2) : "—"}`;
  }
  for (const p of rows) {
    const tr = document.createElement("tr");
    if (selectedPos === p.position) tr.classList.add("selected");
    tr.innerHTML = `
      <td>${p.position}</td>
      <td class="seq">${p.seq_before || "—"}</td>
      <td class="seq">${formatSeqDiff(p.seq_before, p.seq_after, p.position)}</td>
      <td>${Number.isFinite(p.ptm) ? p.ptm.toFixed(3) : "—"}</td>
      <td>${Number.isFinite(p.d_total_score) ? p.d_total_score.toFixed(2) : "—"}</td>
      <td>${p.sequon_type || "—"}</td>
      <td>${p.color || "—"}</td>
      <td><span class="badge ${p.has_glycan ? "ok" : "miss"}">${p.pdb ? (p.has_glycan ? "yes" : "protein only") : "missing"}</span></td>`;
    tr.addEventListener("click", () => selectPosition(p.position));
    tb.appendChild(tr);
  }
}

function renderGlycanToggles() {
  const box = document.getElementById("glycanToggles");
  box.innerHTML = "";
  for (const p of DATA.positions) {
    if (!p.has_glycan || !p.pdb) continue;
    const lab = document.createElement("label");
    lab.innerHTML = `<input type="checkbox" data-pos="${p.position}"/> ${p.position}`;
    lab.querySelector("input").addEventListener("change", (ev) => {
      toggleGlycanOverlay(p.position, ev.target.checked);
    });
    box.appendChild(lab);
  }
  if (!box.children.length) box.textContent = "(no decoy glycan PDBs found)";
}

function renderPlot() {
  const rows = DATA.positions;
  const colorMap = Object.assign({}, DATA.color_map || {});
  const traces = {};
  for (const p of rows) {
    const cls = p.color || "Other";
    if (!traces[cls]) {
      const m = MARKER_MAP[p.marker] || "circle";
      traces[cls] = {
        x: [], y: [], text: [], customdata: [], name: cls,
        mode: "markers+text", type: "scatter",
        textposition: "top center",
        textfont: { size: 10, color: colorMap[cls] || G3.accentHex("INTRO", false) },
        marker: {
          size: 9,
          color: colorMap[cls] || G3.accentHex("INTRO", false),
          symbol: m,
          line: { width: 0 },
        },
      };
    }
    traces[cls].x.push(p.ptm);
    traces[cls].y.push(p.d_total_score);
    traces[cls].text.push(String(p.position));
    traces[cls].customdata.push(p.position);
  }

  const ys = rows.map(r => r.d_total_score).filter(Number.isFinite);
  const ymin0 = ys.length ? Math.min(...ys) : -1;
  const ymax0 = ys.length ? Math.max(...ys) : 1;
  const ypad = Math.max((ymax0 - ymin0) * 0.05, 0.5);
  const xmin = 0, xmax = 1;
  const ymin = ymin0 - ypad, ymax = ymax0 + ypad;

  const ptmCut = Number.isFinite(DATA.ptm_cutoff) ? DATA.ptm_cutoff : 0.5;
  const scoreCut = Number.isFinite(DATA.score_cutoff) ? DATA.score_cutoff : ymax;
  dbg("renderPlot axes", { xmin, xmax, ymin, ymax, ptmCut, scoreCut });

  const shapes = [
    {
      type: "rect", xref: "x", yref: "y",
      x0: ptmCut, x1: xmax, y0: ymin - 1e6, y1: scoreCut,
      fillcolor: "lightgray", opacity: 0.55, line: { width: 0 }, layer: "below",
    },
    {
      type: "line", xref: "paper", yref: "y",
      x0: 0, x1: 1, y0: scoreCut, y1: scoreCut,
      line: { color: "black", width: 1, dash: "dash" },
    },
    {
      type: "line", xref: "x", yref: "paper",
      x0: ptmCut, x1: ptmCut, y0: 0, y1: 1,
      line: { color: "black", width: 1, dash: "dash" },
    },
  ];

  const data = Object.values(traces);
  data.push({
    x: [null], y: [null], mode: "lines", name: "Threshold cutoff",
    line: { color: "black", width: 1, dash: "dash" },
    showlegend: true, hoverinfo: "skip",
  });

  const layout = {
    title: {
      text: `${MOTIF} motif<br><b>Results of ${CONSTRUCT} glycan masking</b>`,
      font: { size: 14, color: "#000" },
      x: 0.5,
    },
    paper_bgcolor: "#ffffff",
    plot_bgcolor: "#ffffff",
    font: { color: "#000", size: 12, family: "Helvetica, Arial, sans-serif" },
    margin: { t: 64, r: 20, b: 56, l: 64 },
    xaxis: {
      title: { text: "<b>PTMPredictionMetric</b>", font: { size: 14 } },
      range: [xmin, xmax],
      autorange: false,
      tickangle: -45,
      gridcolor: "#e6e6e6",
      zeroline: false,
      showline: true,
      linecolor: "#000",
      mirror: true,
    },
    yaxis: {
      title: { text: "<b>dtotal_score [REU]</b>", font: { size: 14 } },
      range: [ymin, ymax],
      autorange: false,
      gridcolor: "#e6e6e6",
      zeroline: false,
      showline: true,
      linecolor: "#000",
      mirror: true,
    },
    shapes,
    legend: {
      bgcolor: "rgba(255,255,255,0.9)",
      bordercolor: "#ccc",
      borderwidth: 1,
      font: { size: 11 },
    },
    hovermode: "closest",
  };
  const plotEl = document.getElementById("plot");
  Plotly.newPlot(plotEl, data, layout, {responsive: true, displayModeBar: true});
  plotEl.on("plotly_click", (ev) => {
    if (!ev.points || !ev.points.length) return;
    const cd = ev.points[0].customdata;
    if (cd != null) selectPosition(cd);
  });
  // Clamp zoom-out so axes never exceed PTM [0,1] / initial ΔE window.
  let _clampBusy = false;
  plotEl.on("plotly_relayout", (ev) => {
    if (_clampBusy || !ev) return;
    const xr = plotEl.layout && plotEl.layout.xaxis && plotEl.layout.xaxis.range;
    const yr = plotEl.layout && plotEl.layout.yaxis && plotEl.layout.yaxis.range;
    if (!xr || !yr || xr.length < 2 || yr.length < 2) return;
    let x0 = +xr[0], x1 = +xr[1], y0 = +yr[0], y1 = +yr[1];
    if (![x0, x1, y0, y1].every(Number.isFinite)) return;
    const nx0 = Math.max(xmin, Math.min(x0, x1));
    const nx1 = Math.min(xmax, Math.max(x0, x1));
    const ny0 = Math.max(ymin, Math.min(y0, y1));
    const ny1 = Math.min(ymax, Math.max(y0, y1));
    if (nx0 === x0 && nx1 === x1 && ny0 === y0 && ny1 === y1) return;
    dbg("clamp plot zoom", { from: [x0, x1, y0, y1], to: [nx0, nx1, ny0, ny1] });
    _clampBusy = true;
    Plotly.relayout(plotEl, { "xaxis.range": [nx0, nx1], "yaxis.range": [ny0, ny1] })
      .finally(() => { _clampBusy = false; });
  });
}

async function fetchPDB(path) {
  const r = await fetch(path);
  if (!r.ok) throw new Error(`Failed to fetch ${path}: ${r.status}`);
  return await r.text();
}

async function initViewer() {
  const el = document.getElementById("viewerCanvas");
  syncAccentCssVars();
  viewer = G3.createViewer(el, { lightBg: isLightBg() });
  try {
    const pdb = await fetchPDB(DATA.native_pdb || "models/native.pdb");
    nativeModel = viewer.addModel(pdb, "pdb");
    await applyNativeStyle();
    viewer.zoomTo();
    G3.centerModel(viewer, { model: nativeModel, duration: 0 });
    viewer.render();
  } catch (e) {
    document.getElementById("status").textContent =
      "3D: could not load native PDB — run: python -m http.server 8765 in this folder";
    console.error(e);
  }
}

function clearSurface() {
  if (!viewer) return;
  surfaceObj = G3.clearSurfaces(viewer, surfaceObj);
}

function listModelChains() {
  if (!viewer || !nativeModel) return [String(CHAIN)];
  if (_chainListCache) return _chainListCache;
  _chainListCache = G3.listChains(nativeModel, CHAIN);
  return _chainListCache;
}

async function applyNativeStyle() {
  if (!viewer || !nativeModel) return;
  syncAccentCssVars();
  const showCartoon = document.getElementById("chkCartoon").checked;
  const showAtoms = document.getElementById("chkAtoms").checked;
  const showSurf = document.getElementById("chkSurface").checked;
  const surfPtm = document.getElementById("chkSurfacePtm").checked;
  const sitePtm = document.getElementById("chkPtmColor").checked;
  const decoyActive = Object.keys(overlayModels).length > 0;
  const showDecoyBB = document.getElementById("chkDecoyBackbone").checked;
  const hideNative = decoyActive && showDecoyBB && document.getElementById("chkHideNativeWithDecoy").checked;
  const ghostNative = decoyActive && showDecoyBB && !hideNative;
  const nativeOpacity = hideNative ? 0.0 : (ghostNative ? 0.18 : 0.95);
  const myGen = ++surfaceGen;  // invalidate any in-flight surface from a prior call

  clearSurface();
  applyViewerBackground();

  viewer.setStyle({ model: nativeModel }, {});
  if (hideNative) {
    viewer.setStyle({ model: nativeModel }, { cartoon: { hidden: true }, stick: { hidden: true } });
  } else {
    for (const ch of listModelChains()) {
      const col = chainColor(ch);
      if (showCartoon) {
        viewer.setStyle(
          { model: nativeModel, chain: ch },
          { cartoon: { color: col, opacity: nativeOpacity } }
        );
      }
      if (showAtoms) {
        viewer.setStyle(
          { model: nativeModel, chain: ch, hetflag: false },
          {
            cartoon: showCartoon ? { color: col, opacity: Math.min(nativeOpacity, 0.85) } : undefined,
            stick: { color: col, radius: 0.15 },
          }
        );
      }
    }
  }

  if (!hideNative && !ghostNative && sitePtm) {
    for (const p of DATA.positions) {
      const n = Number(p.position);
      if (!Number.isFinite(n)) continue;
      const col = ptmColor(Number(p.ptm));
      styleSequonTriplet(n, col, nativeOpacity);
    }
  }

  if (!hideNative && selectedPos != null) {
    const col = sitePtm ? sequonColor(selectedPos) : chainColor(CHAIN);
    styleSequonTriplet(selectedPos, col, Math.max(nativeOpacity, 0.45));
    viewer.setStyle(
      { model: nativeModel, chain: CHAIN, resi: selectedPos },
      { stick: { color: col, radius: 0.28 } }
    );
  }

  if (showSurf && !hideNative) {
    const surfStyle = {
      opacity: ghostNative ? 0.25 : 0.75,
      colorfunc: (atom) => designChainAtomColor(atom, surfPtm || sitePtm),
    };
    try {
      const ret = viewer.addSurface(
        $3Dmol.SurfaceType.VDW,
        surfStyle,
        { model: nativeModel, hetflag: false }
      );
      const surf = (ret && typeof ret.then === "function") ? await ret : ret;
      if (myGen !== surfaceGen) {
        G3.clearSurfaces(viewer, surf);
      } else if (!document.getElementById("chkSurface").checked) {
        surfaceObj = G3.clearSurfaces(viewer, surf);
      } else {
        surfaceObj = surf;
      }
    } catch (e) {
      console.warn("addSurface failed", e);
    }
  }

  if (myGen !== surfaceGen) return; // superseded by a newer style pass
  syncPtmColorbar();
  viewer.render();
}

async function resetDefaultView() {
  selectedPos = null;
  document.getElementById("chkCartoon").checked = DEFAULT_VIEW.cartoon;
  document.getElementById("chkAtoms").checked = DEFAULT_VIEW.atoms;
  document.getElementById("chkSurface").checked = DEFAULT_VIEW.surface;
  document.getElementById("chkSurfacePtm").checked = DEFAULT_VIEW.surfacePtm;
  document.getElementById("chkPtmColor").checked = DEFAULT_VIEW.ptmColor;
  document.getElementById("chkShowSelectedGlycan").checked = DEFAULT_VIEW.showSelectedGlycan;
  document.getElementById("chkDecoyBackbone").checked = DEFAULT_VIEW.decoyBackbone;
  document.getElementById("chkAlignDecoy").checked = DEFAULT_VIEW.alignDecoy;
  document.getElementById("chkHideNativeWithDecoy").checked = DEFAULT_VIEW.hideNativeWithDecoy;
  document.getElementById("chkWhiteBg").checked = DEFAULT_VIEW.whiteBg;
  document.getElementById("selInfo").textContent = "none selected";
  await clearAllGlycanOverlays();
  document.querySelectorAll("#glycanToggles input[type=checkbox]").forEach(cb => { cb.checked = false; });
  renderTable();
  await applyNativeStyle();
  if (viewer && nativeModel) {
    viewer.zoomTo();
    G3.centerModel(viewer, { model: nativeModel, duration: 0 });
    viewer.render();
  }
}

async function selectPosition(pos) {
  selectedPos = pos;
  const p = positionRow(pos);
  document.getElementById("selInfo").textContent = p
    ? `pos ${pos} · ${p.seq_before || "?"}→${p.seq_after || "?"} · PTM ${p.ptm?.toFixed?.(3) ?? p.ptm} · ΔE ${p.d_total_score?.toFixed?.(2) ?? p.d_total_score}`
    : `pos ${pos}`;
  renderTable();

  const showSelGlycan = document.getElementById("chkShowSelectedGlycan").checked;
  const willLoadGlycan = !!(showSelGlycan && p && p.has_glycan && p.pdb);
  // Overlay path calls applyNativeStyle once; avoid a duplicate full restyle first.
  if (!willLoadGlycan) await applyNativeStyle();

  if (showSelGlycan) {
    document.querySelectorAll("#glycanToggles input[type=checkbox]").forEach((cb) => {
      const match = String(cb.getAttribute("data-pos")) === String(pos);
      cb.checked = !!(match && p && p.has_glycan);
    });
    await clearAllGlycanOverlays();
    if (willLoadGlycan) {
      await toggleGlycanOverlay(pos, true);
      return;
    }
  }

  if (viewer && nativeModel && !Object.keys(overlayModels).length) {
    G3.centerModel(viewer, { model: nativeModel, duration: 250 });
    viewer.render();
  }
}

function overlayPathFor(p) {
  const align = document.getElementById("chkAlignDecoy").checked;
  if (align && p.pdb_aligned) return p.pdb_aligned;
  return p.pdb;
}

function styleGlycanOverlay(m, pos) {
  const showBB = document.getElementById("chkDecoyBackbone").checked;
  const col = sequonColor(pos);
  viewer.setStyle({ model: m }, { cartoon: { hidden: true }, stick: { hidden: true } });
  if (showBB) {
    viewer.setStyle(
      { model: m, hetflag: false },
      { cartoon: { color: G3.accentHex("DECOY_BB", isLightBg()), opacity: 0.85 } }
    );
  }
  viewer.setStyle(
    { model: m, resn: ["Glc", "Man", "NAG", "BMA", "MAN", "NDG", "BGC", "A2G", "FUC"] },
    { stick: { color: col, radius: 0.25 } }
  );
  for (const resi of [Number(pos), Number(pos) + 1, Number(pos) + 2]) {
    viewer.setStyle(
      { model: m, chain: CHAIN, resi },
      { stick: { color: col, radius: 0.22 } }
    );
  }
}

async function clearAllGlycanOverlays() {
  for (const key of Object.keys(overlayModels)) {
    try { viewer.removeModel(overlayModels[key]); } catch (_) {}
    delete overlayModels[key];
  }
}

async function reloadActiveGlycanOverlays() {
  const active = Object.keys(overlayModels).map(Number);
  for (const pos of active) {
    await toggleGlycanOverlay(pos, true);
  }
  if (!active.length) {
    await applyNativeStyle();
    if (viewer) viewer.render();
  }
}

async function toggleGlycanOverlay(pos, on) {
  if (!viewer) return;
  const key = String(pos);
  const showBB = document.getElementById("chkDecoyBackbone").checked;

  if (!on) {
    if (overlayModels[key]) {
      viewer.removeModel(overlayModels[key]);
      delete overlayModels[key];
    }
    await applyNativeStyle();
    viewer.render();
    return;
  }
  const p = positionRow(pos);
  if (!p || !p.pdb) {
    dbg("toggleGlycanOverlay: no pdb for", pos);
    return;
  }

  if (showBB) {
    document.querySelectorAll("#glycanToggles input[type=checkbox]").forEach(cb => {
      cb.checked = String(cb.getAttribute("data-pos")) === String(pos);
    });
    await clearAllGlycanOverlays();
  } else if (overlayModels[key]) {
    viewer.removeModel(overlayModels[key]);
    delete overlayModels[key];
  }

  const path = overlayPathFor(p);
  try {
    const pdb = await fetchPDB(path);
    const m = viewer.addModel(pdb, "pdb");
    overlayModels[key] = m;
    styleGlycanOverlay(m, pos);
    await applyNativeStyle();
    G3.centerModel(viewer, { model: nativeModel || m, duration: 250 });
    viewer.render();
  } catch (e) {
    console.error(e);
    if (path !== p.pdb) {
      try {
        const pdb = await fetchPDB(p.pdb);
        const m = viewer.addModel(pdb, "pdb");
        overlayModels[key] = m;
        styleGlycanOverlay(m, pos);
        await applyNativeStyle();
        viewer.render();
        return;
      } catch (e2) { console.error(e2); }
    }
    document.getElementById("status").textContent = `Failed to load glycan PDB for ${pos}`;
  }
}

document.querySelectorAll("#posTable th").forEach(th => {
  th.addEventListener("click", () => {
    const k = th.getAttribute("data-key");
    sortPreset = "custom";
    document.querySelectorAll(".score-filters [data-preset]").forEach(btn => btn.classList.remove("active"));
    if (sortKey === k) sortAsc = !sortAsc;
    else {
      sortKey = k;
      // Sensible default direction for score columns
      sortAsc = !(k === "ptm");  // PTM: high first; ΔE/pos: low first
      if (k === "d_total_score") sortAsc = true;
      if (k === "position") sortAsc = true;
    }
    renderTable();
  });
});
document.getElementById("filterText").addEventListener("input", renderTable);
["fltPtmPass","fltReuPass","fltBothPass"].forEach(id => {
  document.getElementById(id).addEventListener("change", (ev) => {
    if (id === "fltBothPass" && ev.target.checked) {
      document.getElementById("fltPtmPass").checked = true;
      document.getElementById("fltReuPass").checked = true;
    }
    renderTable();
  });
});
["fltPtmMin","fltPtmMax","fltReuMin","fltReuMax"].forEach(id => {
  document.getElementById(id).addEventListener("input", renderTable);
});
document.getElementById("btnClearFilters").addEventListener("click", () => {
  document.getElementById("fltPtmPass").checked = false;
  document.getElementById("fltReuPass").checked = false;
  document.getElementById("fltBothPass").checked = false;
  ["fltPtmMin","fltPtmMax","fltReuMin","fltReuMax"].forEach(id => {
    document.getElementById(id).value = "";
  });
  document.getElementById("filterText").value = "";
  renderTable();
});
document.getElementById("btnSortPtm").addEventListener("click", () => { setSortPreset("ptm"); renderTable(); });
document.getElementById("btnSortReu").addEventListener("click", () => { setSortPreset("reu"); renderTable(); });
document.getElementById("btnSortBoth").addEventListener("click", () => {
  // One-click: restrict to pass region and rank by best PTM then best ΔE
  document.getElementById("fltBothPass").checked = true;
  document.getElementById("fltPtmPass").checked = true;
  document.getElementById("fltReuPass").checked = true;
  setSortPreset("both");
  renderTable();
});
document.getElementById("btnSortPos").addEventListener("click", () => { setSortPreset("pos"); renderTable(); });
["chkCartoon","chkAtoms","chkSurface","chkSurfacePtm","chkPtmColor"].forEach(id => {
  document.getElementById(id).addEventListener("change", () => { applyNativeStyle(); });
});
document.getElementById("chkWhiteBg").addEventListener("change", async () => {
  await applyNativeStyle();
  await reloadActiveGlycanOverlays();
});
document.getElementById("chkShowSelectedGlycan").addEventListener("change", async (ev) => {
  if (ev.target.checked && selectedPos != null) await selectPosition(selectedPos);
  if (!ev.target.checked) {
    document.querySelectorAll("#glycanToggles input[type=checkbox]").forEach(cb => { cb.checked = false; });
    await clearAllGlycanOverlays();
    await applyNativeStyle();
    if (viewer) viewer.render();
  }
});
document.getElementById("chkDecoyBackbone").addEventListener("change", async () => {
  await reloadActiveGlycanOverlays();
});
document.getElementById("chkAlignDecoy").addEventListener("change", async () => {
  await reloadActiveGlycanOverlays();
});
document.getElementById("chkHideNativeWithDecoy").addEventListener("change", async () => {
  await applyNativeStyle();
  if (viewer) viewer.render();
});
document.getElementById("btnResetView").addEventListener("click", () => { resetDefaultView(); });

(async function main() {
  await loadJSON();
  const logo = document.getElementById("logoImg");
  if (logo) {
    const src = DATA.logo || "assets/logo.png";
    logo.src = src;
    logo.onload = () => { logo.hidden = false; };
    logo.onerror = () => { logo.hidden = true; };
  }
  setSortPreset("pos");
  renderPlot();
  renderTable();
  renderGlycanToggles();
  await initViewer();
})();

})();
