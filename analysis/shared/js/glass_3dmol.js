/**
 * Shared 3Dmol helpers for GLASS launcher + interactive analysis viewers.
 *
 * Site accents match analysis/plotting_utils.PlottingUtils:
 *   WT = COLOR_WILDTYPE (#DC143C), design/selection = COLOR_NEW (#34495E).
 * Work/design-chain cartoon uses a third hue (teal) so it never collides with
 * WT crimson or selection slate. Light/dark variants keep contrast on both BGs.
 *
 * DEBUG: window.GLASS_3D_DEBUG = true
 */
(function (global) {
  "use strict";

  const DEBUG = !!(global.GLASS_3D_DEBUG);

  function dbg() {
    if (!DEBUG) return;
    // eslint-disable-next-line no-console
    console.log.apply(console, ["[Glass3D]"].concat([].slice.call(arguments)));
  }

  const BG_DARK = "#0a0e12";
  const BG_LIGHT = "#ffffff";

  // Canonical CLI plot hues (PlottingUtils.COLOR_WILDTYPE / COLOR_NEW).
  const CLI_WT = "#DC143C";
  const CLI_DESIGN = "#34495E";

  /**
   * Semantic accents — WT + selection/intro match CLI plot; DESIGN_CHAIN is a
   * distinct third color (teal) so the work-chain cartoon ≠ WT ≠ selection.
   */
  const ACCENTS_DARK = {
    WT: CLI_WT,
    INTRO: "#8FA3B8",
    SEL: "#8FA3B8",
    EXCL: "#E6B84D",
    DESIGN_CHAIN: "#2ECC9A",
    DECOY_BB: "#D4B896",
    CLI_WT: CLI_WT,
    CLI_DESIGN: CLI_DESIGN,
  };

  const ACCENTS_LIGHT = {
    WT: CLI_WT,
    INTRO: CLI_DESIGN,
    SEL: CLI_DESIGN,
    EXCL: "#A67C00",
    DESIGN_CHAIN: "#0B8F6A",
    DECOY_BB: "#8B7355",
    CLI_WT: CLI_WT,
    CLI_DESIGN: CLI_DESIGN,
  };

  /** Default COLORS mirrors dark accents (legacy keys); prefer accents(). */
  const COLORS = Object.assign(
    {
      BG_DARK: BG_DARK,
      BG_LIGHT: BG_LIGHT,
    },
    ACCENTS_DARK
  );

  /**
   * Partner-chain palettes — avoid CLI crimson (#DC143C), CLI slate (#34495E),
   * and work-chain teal so overlays stay readable.
   */
  const CHAIN_PALETTE = [
    "#E69F00", // orange
    "#CC79A7", // reddish purple
    "#56B4E9", // sky blue (partners only — work chain uses DESIGN_CHAIN teal)
    "#F0C14D", // gold
    "#B07CC6", // violet
    "#4ECDC4", // cyan
    "#C0C8D0", // light grey
    "#D55E00", // vermillion
  ];

  const CHAIN_PALETTE_LIGHT_BG = [
    "#A66F00", // dark orange
    "#8A5272", // reddish purple
    "#0072B2", // blue
    "#8A7000", // olive gold
    "#6B3A8A", // violet
    "#0A7A74", // dark cyan
    "#4B5563", // dark grey
    "#A34400", // dark vermillion
  ];

  function stripHash(hex) {
    const s = String(hex || "").trim();
    return s.charAt(0) === "#" ? s.slice(1) : s;
  }

  /** "#0072B2" / "0072B2" → "0x0072B2" (3Dmol style). */
  function to0x(hex) {
    return "0x" + stripHash(hex).toLowerCase();
  }

  /** Prefer CSS "#rrggbb"; accept 0xrrggbb. */
  function toCss(hex) {
    const s = String(hex || "").trim();
    if (!s) return accents(false).DESIGN_CHAIN;
    if (s.charAt(0) === "#") return s;
    if (s.indexOf("0x") === 0 || s.indexOf("0X") === 0) return "#" + s.slice(2);
    return "#" + s;
  }

  function accents(lightBg) {
    return lightBg ? ACCENTS_LIGHT : ACCENTS_DARK;
  }

  /** CSS hex for a semantic role (WT, INTRO, SEL, IFACE, DESIGN_CHAIN, DECOY_BB). */
  function accentHex(role, lightBg) {
    const a = accents(!!lightBg);
    return a[role] || a.WT;
  }

  function accent0x(role, lightBg) {
    return to0x(accentHex(role, lightBg));
  }

  /**
   * Push adaptive accents onto CSS variables.
   * @param {Element|null} root — defaults to document.documentElement
   * @param {boolean} lightBg
   * @param {object} [names] — map logical role → CSS var name, e.g. { WT: "--wt", SEL: "--sel" }
   */
  function syncAccentCssVars(root, lightBg, names) {
    const el = root || (global.document && global.document.documentElement);
    if (!el || !el.style) return accents(!!lightBg);
    const a = accents(!!lightBg);
    const map = names || { WT: "--wt", INTRO: "--intro", SEL: "--sel" };
    Object.keys(map).forEach(function (role) {
      if (a[role]) el.style.setProperty(map[role], a[role]);
    });
    return a;
  }

  function chainPalette(lightBg) {
    return lightBg ? CHAIN_PALETTE_LIGHT_BG : CHAIN_PALETTE;
  }

  function bgHex(lightBg) {
    return lightBg ? BG_LIGHT : BG_DARK;
  }

  function bg0x(lightBg) {
    return to0x(bgHex(lightBg));
  }

  /**
   * Stable per-chain color. Design/work chain uses teal (DESIGN_CHAIN) so it
   * stays distinct from CLI WT crimson and selection slate.
   */
  function makeChainColorFn(designChain, opts) {
    const options = opts || {};
    const cache = Object.create(null);
    const getLight = typeof options.getLightBg === "function"
      ? options.getLightBg
      : function () { return !!options.lightBg; };
    const design = String(designChain || "").trim() || "A";

    return function chainColor(ch) {
      const light = !!getLight();
      const key = (light ? "L:" : "D:") + (String(ch || "").trim() || "?");
      if (cache[key]) return cache[key];
      const palette = chainPalette(light);
      const acc = accents(light);
      const c = String(ch || "").trim() || "?";
      if (c === design) {
        cache[key] = toCss(options.designColor || acc.DESIGN_CHAIN);
        return cache[key];
      }
      let h = 0;
      for (let i = 0; i < c.length; i++) h = (h * 31 + c.charCodeAt(i)) >>> 0;
      // Skip index 0 (blue family) so partners collide less with WT overlays.
      cache[key] = palette[(h % (palette.length - 1)) + 1];
      return cache[key];
    };
  }

  /** Indexed palette lookup (launcher: chains discovered in model order). */
  function colorForChainIndex(chains, ch, lightBg) {
    const palette = chainPalette(!!lightBg);
    const list = chains || [];
    let idx = list.indexOf(String(ch));
    if (idx < 0) idx = 0;
    return palette[idx % palette.length];
  }

  /** PTM ramp stops: blue (low) → off-white (mid) → red (high). */
  function ptmColorStops(lightBg) {
    // Light BG: deeper blue/red for contrast on white.
    return lightBg
      ? [
          [0.0, 0x1f, 0x4e, 0xb5],
          [0.5, 0xf5, 0xf2, 0xea],
          [1.0, 0xc4, 0x1e, 0x3a],
        ]
      : [
          [0.0, 0x3a, 0x7b, 0xd5],
          [0.5, 0xf5, 0xf2, 0xea],
          [1.0, 0xe6, 0x39, 0x46],
        ];
  }

  function _stopRgb(stop) {
    return "rgb(" + stop[1] + "," + stop[2] + "," + stop[3] + ")";
  }

  /** CSS gradient matching ptmColor (default: low at bottom → high at top). */
  function ptmColorScaleCss(lightBg, dir) {
    const parts = ptmColorStops(lightBg).map(function (s) {
      return _stopRgb(s) + " " + Math.round(s[0] * 100) + "%";
    });
    return "linear-gradient(" + (dir || "to top") + ", " + parts.join(", ") + ")";
  }

  function ptmColor(v, lightBg) {
    const t = Math.max(0, Math.min(1, Number.isFinite(v) ? Number(v) : 0));
    const stops = ptmColorStops(lightBg);
    let a = stops[0];
    let b = stops[stops.length - 1];
    for (let i = 0; i < stops.length - 1; i++) {
      if (t >= stops[i][0] && t <= stops[i + 1][0]) {
        a = stops[i];
        b = stops[i + 1];
        break;
      }
    }
    const u = (t - a[0]) / Math.max(1e-9, b[0] - a[0]);
    return (
      "rgb(" +
      Math.round(a[1] + u * (b[1] - a[1])) +
      "," +
      Math.round(a[2] + u * (b[2] - a[2])) +
      "," +
      Math.round(a[3] + u * (b[3] - a[3])) +
      ")"
    );
  }

  function createViewer(el, opts) {
    const options = opts || {};
    if (typeof global.$3Dmol === "undefined") {
      throw new Error("3Dmol.js is not loaded");
    }
    const light = !!options.lightBg;
    const bg = options.backgroundColor != null ? options.backgroundColor : bg0x(light);
    dbg("createViewer", bg);
    return global.$3Dmol.createViewer(el, { backgroundColor: bg });
  }

  function setBackground(viewer, lightBg, cssEl) {
    if (!viewer) return;
    const css = bgHex(lightBg);
    viewer.setBackgroundColor(to0x(css));
    if (cssEl) cssEl.style.background = css;
  }

  function clearSurfaces(viewer, surfaceObj) {
    if (!viewer) return null;
    try {
      if (typeof viewer.removeAllSurfaces === "function") viewer.removeAllSurfaces();
      else if (surfaceObj != null) viewer.removeSurface(surfaceObj);
    } catch (e) {
      dbg("clearSurfaces", e);
    }
    return null;
  }

  /**
   * Color each chain's cartoon from the shared palette.
   */
  function applyCartoonByChain(viewer, opts) {
    const o = opts || {};
    if (!viewer) return;
    const chains = o.chains || [];
    const opacity = o.opacity != null ? o.opacity : 0.95;
    const showCartoon = o.showCartoon !== false;
    const selBase = o.model != null ? { model: o.model } : {};
    const light = !!o.lightBg;

    if (o.hidden || !showCartoon) {
      viewer.setStyle(selBase, { cartoon: { hidden: true } });
      return;
    }

    const colorFn = o.useIndexPalette
      ? function (ch) { return colorForChainIndex(chains, ch, light); }
      : makeChainColorFn(o.designChain, { lightBg: light });

    chains.forEach(function (ch) {
      const sel = Object.assign({}, selBase, { chain: ch });
      viewer.setStyle(sel, {
        cartoon: { color: colorFn(ch), opacity: opacity, hidden: false },
      });
    });
  }

  function listChains(viewerOrModel, fallback) {
    const fb = fallback != null ? [String(fallback)] : ["A"];
    try {
      const atoms =
        viewerOrModel && typeof viewerOrModel.selectedAtoms === "function"
          ? viewerOrModel.selectedAtoms({})
          : viewerOrModel && viewerOrModel.selectedAtoms
            ? viewerOrModel.selectedAtoms({})
            : null;
      if (!atoms) return fb;
      const seen = {};
      const out = [];
      for (let i = 0; i < atoms.length; i++) {
        const a = atoms[i];
        if (a && a.chain != null && a.chain !== "") {
          const c = String(a.chain);
          if (!seen[c]) {
            seen[c] = 1;
            out.push(c);
          }
        }
      }
      out.sort();
      return out.length ? out : fb;
    } catch (e) {
      dbg("listChains", e);
      return fb;
    }
  }

  /**
   * Center the camera on the model's approximate center of mass (all atoms),
   * without changing zoom. Keeps the structure framed in the middle of the
   * viewer after selections / overlays.
   *
   * @param {object} viewer — 3Dmol GLViewer
   * @param {object} [opts]
   * @param {*} [opts.model] — limit to one model; omit for whole scene
   * @param {number} [opts.duration=300]
   */
  function centerModel(viewer, opts) {
    const o = opts || {};
    if (!viewer || typeof viewer.center !== "function") return;
    const duration = o.duration != null ? +o.duration : 300;
    const sel = {};
    if (o.model != null) sel.model = o.model;
    try {
      viewer.center(sel, duration);
    } catch (e) {
      dbg("centerModel", e);
    }
  }

  /**
   * Gently frame a site after selection.
   * Default: center the whole model (COM) with no zoom.
   * Optional mild residue zoom: opts.zoom=true with a large pad.
   */
  function zoomToSite(viewer, opts) {
    const o = opts || {};
    if (!viewer) return;
    const duration = o.duration != null ? +o.duration : 300;
    if (o.zoom && o.resi != null && typeof viewer.zoomTo === "function") {
      const centerRes = +o.resi;
      if (!isFinite(centerRes)) return;
      const pad = o.pad != null ? Math.max(0, +o.pad) : 40;
      const lo = Math.max(1, Math.floor(centerRes - pad));
      const hi = Math.floor(centerRes + pad + 2);
      const resis = [];
      for (let r = lo; r <= hi; r++) resis.push(r);
      const sel = { resi: resis };
      if (o.chain != null) sel.chain = o.chain;
      if (o.model != null) sel.model = o.model;
      try {
        viewer.zoomTo(sel, duration);
      } catch (e) {
        dbg("zoomToSite", e);
      }
      return;
    }
    centerModel(viewer, { model: o.model, duration: duration });
  }

  const api = {
    COLORS: COLORS,
    ACCENTS_DARK: ACCENTS_DARK,
    ACCENTS_LIGHT: ACCENTS_LIGHT,
    CHAIN_PALETTE: CHAIN_PALETTE,
    CHAIN_PALETTE_LIGHT_BG: CHAIN_PALETTE_LIGHT_BG,
    accents: accents,
    accentHex: accentHex,
    accent0x: accent0x,
    syncAccentCssVars: syncAccentCssVars,
    to0x: to0x,
    toCss: toCss,
    chainPalette: chainPalette,
    bgHex: bgHex,
    bg0x: bg0x,
    makeChainColorFn: makeChainColorFn,
    colorForChainIndex: colorForChainIndex,
    ptmColorStops: ptmColorStops,
    ptmColorScaleCss: ptmColorScaleCss,
    ptmColor: ptmColor,
    createViewer: createViewer,
    setBackground: setBackground,
    clearSurfaces: clearSurfaces,
    applyCartoonByChain: applyCartoonByChain,
    listChains: listChains,
    centerModel: centerModel,
    zoomToSite: zoomToSite,
    dbg: dbg,
  };

  global.Glass3D = api;
})(typeof window !== "undefined" ? window : globalThis);
