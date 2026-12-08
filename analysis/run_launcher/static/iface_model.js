/**
 * Pure helpers for launcher interface-exclude state.
 * Loaded before the main index.html script. DEBUG: window.GLASS_IFACE_DEBUG
 */
(function (global) {
  "use strict";

  function parseExcludeField(str) {
    const userExcludes = new Set();
    const userOther = [];
    const interfacePartners = [];
    for (const raw of String(str || "").split(",")) {
      const item = raw.trim();
      if (!item) continue;
      const m = /^interface_([A-Za-z]+)$/i.exec(item);
      if (m) {
        interfacePartners.push(m[1]);
        continue;
      }
      if (/^\d+$/.test(item)) {
        userExcludes.add(+item);
        continue;
      }
      userOther.push(item);
    }
    return { userExcludes, userOther, interfacePartners };
  }

  /** Always emit interface_<partners> when enabled — never explode preview to numbers. */
  function serializeExcludeField(model) {
    const parts = [...(model.userOther || [])];
    for (const n of [...(model.userExcludes || [])].sort(function (a, b) {
      return a - b;
    })) {
      parts.push(String(n));
    }
    if (model.enabled && model.partners) {
      parts.push("interface_" + model.partners);
    }
    return parts.join(",");
  }

  /**
   * Mutates selected / wtSelected / overrides. Returns { dropped, wtKept }.
   */
  function applyIfaceToSelection(iface, selected, wtSelected, knownWt) {
    let dropped = 0;
    let wtKept = 0;
    if (!iface.enabled || !iface.preview.size) {
      iface.overrides.clear();
      return { dropped: dropped, wtKept: wtKept };
    }
    for (const p of [...iface.overrides]) {
      if (!iface.preview.has(p) || !selected.has(p) || knownWt.has(p)) {
        iface.overrides.delete(p);
      }
    }
    for (const p of [...selected]) {
      if (!iface.preview.has(p)) continue;
      if (knownWt.has(p) || wtSelected.has(p)) continue;
      if (iface.overrides.has(p)) continue;
      selected.delete(p);
      dropped += 1;
    }
    for (const p of knownWt) {
      if (iface.userExcludes.has(p)) continue;
      if (!selected.has(p)) wtKept += 1;
      selected.add(p);
      wtSelected.add(p);
    }
    return { dropped: dropped, wtKept: wtKept };
  }

  global.GlassIface = {
    parseExcludeField: parseExcludeField,
    serializeExcludeField: serializeExcludeField,
    applyIfaceToSelection: applyIfaceToSelection,
  };
})(typeof window !== "undefined" ? window : globalThis);
