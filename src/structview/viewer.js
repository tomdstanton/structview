// Unified vanilla JS 3Dmol.js viewer core powering both StructureWidget (AnyWidget) and standalone HTML exports.

function esc(str) {
  return String(str ?? "")
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

function get3Dmol() {
  return globalThis.$3Dmol || globalThis["3Dmol"] || null;
}

function isDarkMode(el) {
  if (el && (el.closest(".dark") || el.closest('[data-theme="dark"]'))) {
    return true;
  }
  if (el && (el.closest(".light") || el.closest('[data-theme="light"]'))) {
    return false;
  }
  return Boolean(globalThis.matchMedia && globalThis.matchMedia("(prefers-color-scheme: dark)").matches);
}

function plddtColor(score) {
  if (score >= 90) return "#1d4ed8";
  if (score >= 70) return "#38bdf8";
  if (score >= 50) return "#facc15";
  return "#f97316";
}

function variantFreqColor(freq, isDark) {
  if (!freq || freq <= 0) return isDark ? "#475569" : "#cbd5e1";
  const t = Math.min(1, Math.max(0.15, Math.log10(1 + freq * 99) / 2));
  if (t < 0.5) {
    return "#f59e0b";
  }
  return "#e11d48";
}

function inSpans(pos, spans) {
  if (!spans || !spans.length) return false;
  for (let i = 0; i < spans.length; i++) {
    if (pos >= spans[i][0] && pos <= spans[i][1]) return true;
  }
  return false;
}

function expandSpans(spans) {
  const out = [];
  for (const [a, b] of spans || []) {
    for (let p = a; p <= b; p++) out.push(p);
  }
  return out;
}

function createModelStore(model) {
  return {
    get: (k) => model.get(k),
    setMany: (patch) => {
      for (const [k, v] of Object.entries(patch)) {
        model.set(k, v);
      }
      model.save_changes();
    },
    on: (key, cb) => model.on(`change:${key}`, cb),
  };
}

function createLocalStore(initial) {
  const state = { ...initial };
  const listeners = new Map();
  return {
    get: (k) => state[k],
    setMany: (patch) => {
      const changed = [];
      for (const [k, v] of Object.entries(patch)) {
        state[k] = v;
        changed.push(k);
      }
      for (const k of changed) {
        for (const fn of listeners.get(k) || []) fn();
      }
    },
    on: (key, cb) => {
      if (!listeners.has(key)) listeners.set(key, []);
      listeners.get(key).push(cb);
    },
  };
}

function mountViewer(store, hostEl) {
  const $3Dmol = get3Dmol();
  if (!$3Dmol) {
    hostEl.innerHTML = `<div class="sv-root" style="padding:14px;">3Dmol.js failed to initialize.</div>`;
    return () => {};
  }

  const root = document.createElement("div");
  root.className = "sv-root";

  const toolbar = document.createElement("div");
  toolbar.className = "sv-toolbar";

  const stageWrap = document.createElement("div");
  stageWrap.className = "sv-stage-wrap";
  const heightPx = store.get("height") || 520;
  stageWrap.style.height = `${heightPx}px`;

  const canvasHost = document.createElement("div");
  canvasHost.className = "sv-canvas";

  const hud = document.createElement("div");
  hud.className = "sv-hud";
  hud.textContent = "Hover or click any residue to inspect annotations & variants";

  const banner = document.createElement("div");
  banner.className = "sv-banner";

  const footer = document.createElement("div");
  footer.className = "sv-footer";

  stageWrap.appendChild(canvasHost);
  stageWrap.appendChild(hud);
  stageWrap.appendChild(banner);
  root.appendChild(toolbar);
  root.appendChild(stageWrap);
  root.appendChild(footer);
  hostEl.innerHTML = "";
  hostEl.appendChild(root);

  let viewer = null;
  let activeSites = new Set();
  let spinning = false;
  let didInitialZoom = false;
  let residueByPos = new Map();
  let siteMembership = new Map();
  let alleleById = new Map();
  let activeSurfaces = [];

  function rebuildLookups(payload) {
    residueByPos = new Map();
    for (const r of payload.residues || []) {
      residueByPos.set(r.pos, r);
    }
    alleleById = new Map();
    for (const a of payload.alleles || []) {
      alleleById.set(a.id, a);
    }
    siteMembership = new Map();
    const allSiteNames = [];
    for (const s of payload.sites || []) {
      allSiteNames.push(s.name);
      for (const p of s.positions || []) {
        if (!siteMembership.has(p)) siteMembership.set(p, []);
        siteMembership.get(p).push(s);
      }
    }
    if (activeSites.size === 0 && allSiteNames.length > 0) {
      for (const nm of allSiteNames) activeSites.add(nm);
    }
  }

  function formatResidueSummary(pos) {
    const r = residueByPos.get(pos);
    if (!r) return `Res ${pos}`;
    const parts = [`${r.aa}${r.pos} (${r.resn})`, `pLDDT ${r.plddt.toFixed(1)}`];
    const sites = siteMembership.get(pos) || [];
    if (sites.length) {
      parts.push(sites.map((s) => (s.accession ? `${s.name} [${s.accession}]` : s.name)).join(", "));
    }
    if (r.varCount > 0) {
      parts.push(r.varSummary || `${r.varCount} variant(s)`);
    }
    return parts.join(" • ");
  }

  function renderToolbar() {
    const payload = store.get("payload") || {};
    const colorBy = store.get("color_by") || "plddt";
    const selectedId = store.get("selected_id") || "";
    const muteFixed = Boolean(store.get("mute_fixed"));
    const alleles = payload.alleles || [];
    const sites = payload.sites || [];
    const hasFixed = (payload.fixedPositions || []).length > 0;

    toolbar.innerHTML = "";

    // 1. Allele / Mutant selector
    if (alleles.length > 0) {
      const field = document.createElement("label");
      field.className = "sv-field";
      field.innerHTML = `<span>Allele</span>`;
      const sel = document.createElement("select");
      sel.className = "sv-select";

      const optAll = document.createElement("option");
      optAll.value = "";
      optAll.textContent = `Cohort overview (${alleles.length} alleles, N=${payload.totalIsolates || 0})`;
      sel.appendChild(optAll);

      const disrupted = alleles.filter((a) => (a.badges || []).length > 0);
      const intact = alleles.filter((a) => (a.badges || []).length === 0);

      if (disrupted.length > 0) {
        const ogDis = document.createElement("optgroup");
        ogDis.label = `Frameshift / Split / Truncated (${disrupted.length})`;
        for (const a of disrupted) {
          const opt = document.createElement("option");
          opt.value = a.id;
          const bStr = a.badges.map((b) => `[${b}]`).join("");
          opt.textContent = `${a.id} ${bStr} (${a.meta}) — ${a.variantsLabel}`;
          ogDis.appendChild(opt);
        }
        sel.appendChild(ogDis);
      }

      if (intact.length > 0) {
        const ogInt = document.createElement("optgroup");
        ogInt.label = `Intact alleles (${intact.length})`;
        for (const a of intact) {
          const opt = document.createElement("option");
          opt.value = a.id;
          opt.textContent = `${a.id} (${a.meta}) — ${a.variantsLabel}`;
          ogInt.appendChild(opt);
        }
        sel.appendChild(ogInt);
      }

      sel.value = alleleById.has(selectedId) ? selectedId : "";
      sel.addEventListener("change", () => {
        store.setMany({ selected_id: sel.value });
      });
      field.appendChild(sel);
      toolbar.appendChild(field);
    }

    // 2. Backbone Color Track segmented buttons
    const segWrap = document.createElement("div");
    segWrap.className = "sv-field";
    segWrap.innerHTML = `<span>Color</span>`;
    const seg = document.createElement("div");
    seg.className = "sv-seg";
    for (const [mode, label] of [
      ["plddt", "pLDDT"],
      ["sites", "Sites"],
      ["variants", "Variants"],
    ]) {
      const b = document.createElement("button");
      b.type = "button";
      b.textContent = label;
      if (colorBy === mode) b.classList.add("is-active");
      b.addEventListener("click", () => {
        store.setMany({ color_by: mode });
      });
      seg.appendChild(b);
    }
    segWrap.appendChild(seg);
    toolbar.appendChild(segWrap);

    // 3. Site overlay toggle chips
    if (sites.length > 0) {
      const chips = document.createElement("div");
      chips.className = "sv-chips";
      for (const s of sites) {
        const chip = document.createElement("button");
        chip.type = "button";
        const on = activeSites.has(s.name);
        chip.className = `sv-chip${on ? " is-on" : ""}`;
        chip.title = "Click to toggle overlay • Double-click to zoom to site";
        chip.innerHTML = `<span class="sv-dot" style="background:${on ? esc(s.color) : "transparent"};border:1.5px solid ${esc(s.color)};"></span><span>${esc(s.name)} (${s.positions.length})</span>`;
        chip.addEventListener("click", () => {
          if (activeSites.has(s.name)) activeSites.delete(s.name);
          else activeSites.add(s.name);
          renderToolbar();
          applySceneStyles(false);
        });
        chip.addEventListener("dblclick", (ev) => {
          ev.preventDefault();
          activeSites.add(s.name);
          renderToolbar();
          applySceneStyles(false);
          if (viewer && s.positions.length) {
            viewer.zoomTo({ chain: payload.chain, resi: s.positions }, 450);
          }
        });
        chips.appendChild(chip);
      }
      toolbar.appendChild(chips);
    }

    // 4. Mute fixed 100%-cohort variants toggle
    if (hasFixed) {
      const muteBtn = document.createElement("button");
      muteBtn.type = "button";
      muteBtn.className = `sv-btn${muteFixed ? " is-active" : ""}`;
      const fixedDesc = (payload.fixedPositions || [])
        .map((p) => {
          const r = residueByPos.get(p);
          return r && r.varSummary ? r.varSummary.split(" ")[0] : `pos ${p}`;
        })
        .join(", ");
      muteBtn.textContent = `Mute fixed (${fixedDesc})`;
      muteBtn.title = "Mute reference-offset variants present in 100% of cohort records";
      muteBtn.addEventListener("click", () => {
        store.setMany({ mute_fixed: !muteFixed });
      });
      toolbar.appendChild(muteBtn);
    }

    // 5. Spin & Reset camera controls
    const spinBtn = document.createElement("button");
    spinBtn.type = "button";
    spinBtn.className = `sv-btn${spinning ? " is-active" : ""}`;
    spinBtn.textContent = "Spin";
    spinBtn.addEventListener("click", () => {
      spinning = !spinning;
      spinBtn.classList.toggle("is-active", spinning);
      if (viewer) viewer.spin(spinning ? "y" : false, 0.6);
    });
    toolbar.appendChild(spinBtn);

    const resetBtn = document.createElement("button");
    resetBtn.type = "button";
    resetBtn.className = "sv-btn";
    resetBtn.textContent = "Reset view";
    resetBtn.addEventListener("click", () => {
      if (viewer) {
        viewer.zoomTo();
        viewer.render();
      }
    });
    toolbar.appendChild(resetBtn);
  }

  function renderFooter() {
    const payload = store.get("payload") || {};
    const colorBy = store.get("color_by") || "plddt";
    const selectedRes = store.get("selected_residues") || [];
    const selectedId = store.get("selected_id") || "";
    const activeAllele = alleleById.get(selectedId) || null;

    let legendHtml = "";
    if (colorBy === "plddt") {
      legendHtml = `
        <span class="sv-legend-item"><span class="sv-dot" style="background:#1d4ed8"></span>pLDDT ≥90</span>
        <span class="sv-legend-item"><span class="sv-dot" style="background:#38bdf8"></span>70–90</span>
        <span class="sv-legend-item"><span class="sv-dot" style="background:#facc15"></span>50–70</span>
        <span class="sv-legend-item"><span class="sv-dot" style="background:#f97316"></span>&lt;50</span>
      `;
    } else if (colorBy === "variants") {
      legendHtml = `
        <span class="sv-legend-item"><span class="sv-dot" style="background:#94a3b8"></span>Conserved</span>
        <span class="sv-legend-item"><span class="sv-dot" style="background:#f59e0b"></span>Polymorphic</span>
        <span class="sv-legend-item"><span class="sv-dot" style="background:#e11d48"></span>Hotspot</span>
      `;
    } else {
      legendHtml = (payload.sites || [])
        .map(
          (s) =>
            `<span class="sv-legend-item"><span class="sv-dot" style="background:${esc(s.color)}"></span>${esc(s.name)}</span>`
        )
        .join("");
    }
    if (activeAllele && ((activeAllele.outOfFrameSpans || []).length || (activeAllele.lostSpans || []).length)) {
      legendHtml += `
        <span class="sv-legend-item"><span class="sv-dot" style="background:#f59e0b"></span>Out-of-frame tail</span>
        <span class="sv-legend-item"><span class="sv-dot" style="background:rgba(148,163,184,0.35);border:1px dashed #94a3b8"></span>Ghosted C-term loss</span>
      `;
    }

    let selHtml = "";
    if (selectedRes.length > 0) {
      const preview = selectedRes
        .slice(0, 4)
        .map((p) => {
          const r = residueByPos.get(p);
          return r ? `${r.aa}${p}` : `${p}`;
        })
        .join(", ");
      selHtml = `<span>Selected: <strong>${esc(preview)}${selectedRes.length > 4 ? ` +${selectedRes.length - 4}` : ""}</strong> <button type="button" class="sv-btn" data-clear-sel="1" style="padding:1px 6px;margin-left:4px;">Clear</button></span>`;
    } else {
      selHtml = `<span>${esc(payload.title || "")} • Chain ${esc(payload.chain || "A")} (${(payload.residues || []).length} aa) • Click residue in 3D to filter</span>`;
    }

    footer.innerHTML = `<div class="sv-legend">${legendHtml}</div><div>${selHtml}</div>`;
    const clearBtn = footer.querySelector("[data-clear-sel]");
    if (clearBtn) {
      clearBtn.addEventListener("click", () => {
        store.setMany({ selected_residues: [] });
      });
    }
  }

  function applySceneStyles(resetZoom = false) {
    if (!viewer) return;
    const payload = store.get("payload") || {};
    const chain = payload.chain || "A";
    const colorBy = store.get("color_by") || "plddt";
    const selectedId = store.get("selected_id") || "";
    const muteFixed = Boolean(store.get("mute_fixed"));
    const selectedRes = store.get("selected_residues") || [];
    const dark = isDarkMode(root);
    const activeAllele = alleleById.get(selectedId) || null;

    viewer.setBackgroundColor(dark ? "#0f172a" : "#ffffff", 1.0);
    viewer.removeAllLabels();
    viewer.removeAllShapes();
    for (const surf of activeSurfaces) {
      try {
        viewer.removeSurface(surf);
      } catch (_) {
        // ignore stale surface handle
      }
    }
    activeSurfaces = [];

    const oofSpans = activeAllele ? activeAllele.outOfFrameSpans || [] : [];
    const lostSpans = activeAllele ? activeAllele.lostSpans || [] : [];

    const baseColorFunc = (atom) => {
      const pos = atom.resi;
      if (inSpans(pos, oofSpans)) return "#f59e0b";
      if (inSpans(pos, lostSpans)) return dark ? "#64748b" : "#94a3b8";

      if (colorBy === "sites") {
        const groups = (siteMembership.get(pos) || []).filter((s) => activeSites.has(s.name));
        if (groups.length > 0) return groups[0].color;
        return dark ? "#475569" : "#cbd5e1";
      }
      if (colorBy === "variants") {
        const r = residueByPos.get(pos);
        if (!r || (r.isFixed && muteFixed)) return dark ? "#475569" : "#cbd5e1";
        return variantFreqColor(r.varFreq, dark);
      }
      return plddtColor(atom.b ?? 90);
    };

    // 1. Intact + out-of-frame cartoon at full opacity
    viewer.setStyle({}, { cartoon: { colorfunc: baseColorFunc, opacity: 1.0, arrows: true } });

    // 2. Ghosted translucent C-terminal / truncated loss spans
    const lostPositions = expandSpans(lostSpans);
    if (lostPositions.length > 0) {
      viewer.setStyle(
        { chain, resi: lostPositions },
        {
          cartoon: {
            color: dark ? "#64748b" : "#94a3b8",
            opacity: 0.18,
            arrows: true,
          },
        }
      );
    }

    // 3. Out-of-frame translated peptide tail sticks + vivid amber cartoon
    const oofPositions = expandSpans(oofSpans);
    if (oofPositions.length > 0) {
      viewer.setStyle(
        { chain, resi: oofPositions },
        {
          cartoon: { color: "#f59e0b", opacity: 0.96, arrows: true },
          stick: { radius: 0.16, colorscheme: "orangeCarbon", opacity: 0.85 },
        }
      );
    }

    // 4. Active functional site overlays (pockets get sticks + translucent surface; domains get tint)
    for (const s of payload.sites || []) {
      if (!activeSites.has(s.name) || !s.positions.length) continue;
      const nonLostSitePos = s.positions.filter((p) => !inSpans(p, lostSpans));
      if (!nonLostSitePos.length) continue;

      if (s.kind === "pocket") {
        viewer.addStyle(
          { chain, resi: nonLostSitePos },
          {
            stick: { radius: 0.24, color: s.color },
            sphere: { scale: 0.28, color: s.color },
          }
        );
        try {
          const surfId = viewer.addSurface(
            $3Dmol.SurfaceType.VDW,
            { opacity: 0.30, color: s.color },
            { chain, resi: nonLostSitePos }
          );
          if (surfId !== undefined && surfId !== null) activeSurfaces.push(surfId);
        } catch (_) {
          // fallback if surface worker unavailable
        }
        for (const p of nonLostSitePos) {
          const r = residueByPos.get(p);
          viewer.addLabel(
            r ? `${r.aa}${p}` : `${p}`,
            {
              fontSize: 11,
              fontColor: "#ffffff",
              backgroundColor: s.color,
              backgroundOpacity: 0.86,
              borderThickness: 0,
              inFront: true,
            },
            { chain, resi: p, atom: "CA" }
          );
        }
      } else if (colorBy !== "sites") {
        // Subtle backbone trace accent for broad domain overlays (e.g. N-terminal plug) when viewing pLDDT/variants
        viewer.addStyle(
          { chain, resi: nonLostSitePos, atom: "CA" },
          { sphere: { radius: 0.42, color: s.color, opacity: 0.55 } }
        );
      }
    }

    // 5. Cohort hotspots (overview mode) OR Selected Allele mutations + frameshift/split junctions
    if (!activeAllele) {
      banner.classList.remove("is-visible");
      banner.innerHTML = "";
      // In overview mode on Variants track, highlight polymorphic CA spheres
      if (colorBy === "variants") {
        for (const r of payload.residues || []) {
          if (r.varCount > 0 && !(r.isFixed && muteFixed)) {
            const col = variantFreqColor(r.varFreq, dark);
            viewer.addStyle(
              { chain, resi: r.pos },
              {
                stick: { radius: 0.18, color: col },
                sphere: { radius: 0.85, color: col, opacity: 0.9 },
              }
            );
          }
        }
      }
    } else {
      // Selected allele banner & structural markers
      const badgeHtml = (activeAllele.badges || [])
        .map((b) => `<span class="sv-badge ${b === "fs" || b === "stop" ? "sv-badge-fs" : "sv-badge-warn"}">${esc(b)}</span>`)
        .join("");
      let detailLine = esc(activeAllele.variantsLabel);
      if (oofSpans.length) {
        detailLine += ` • Out-of-frame AA ${oofSpans[0][0]}–${oofSpans[0][1]}`;
      }
      if (lostSpans.length) {
        detailLine += ` • Lost AA ${lostSpans.map(([a, b]) => `${a}–${b}`).join(", ")}`;
      }
      banner.innerHTML = `<div>${badgeHtml}<strong>${esc(activeAllele.id)}</strong> <span style="color:var(--sv-muted)">(${esc(activeAllele.meta)})</span></div><div style="margin-top:2px;color:var(--sv-muted)">${detailLine}</div>`;
      banner.classList.add("is-visible");

      for (const sub of activeAllele.substitutions || []) {
        const r = residueByPos.get(sub.pos);
        const muted = Boolean(r && r.isFixed && muteFixed);
        if (muted) {
          viewer.addStyle(
            { chain, resi: sub.pos, atom: "CA" },
            { sphere: { radius: 0.55, color: "#64748b", opacity: 0.65 } }
          );
        } else {
          viewer.addStyle(
            { chain, resi: sub.pos },
            { stick: { radius: 0.24, color: "#f97316" } }
          );
          viewer.addStyle(
            { chain, resi: sub.pos, atom: "CA" },
            { sphere: { radius: 1.25, color: "#f97316", opacity: 0.95 } }
          );
          viewer.addLabel(
            sub.label,
            {
              fontSize: 11.5,
              fontColor: "#ffffff",
              backgroundColor: "#ea580c",
              backgroundOpacity: 0.92,
              inFront: true,
            },
            { chain, resi: sub.pos, atom: "CA" }
          );
        }
      }

      if (activeAllele.fsPos) {
        viewer.addStyle(
          { chain, resi: activeAllele.fsPos, atom: "CA" },
          { sphere: { radius: 1.55, color: "#e11d48", opacity: 0.98 } }
        );
        const fsText = activeAllele.fsLabel
          ? `fs @ AA ${activeAllele.fsPos} (${activeAllele.fsLabel})`
          : `fs @ AA ${activeAllele.fsPos}`;
        viewer.addLabel(
          fsText,
          {
            fontSize: 11.5,
            fontColor: "#ffffff",
            backgroundColor: "#be123c",
            backgroundOpacity: 0.94,
            inFront: true,
          },
          { chain, resi: activeAllele.fsPos, atom: "CA" }
        );
      }

      for (const sp of activeAllele.splitPositions || []) {
        viewer.addStyle(
          { chain, resi: sp, atom: "CA" },
          { sphere: { radius: 1.4, color: "#8b5cf6", opacity: 0.95 } }
        );
        viewer.addLabel(
          `split @ AA ${sp}`,
          {
            fontSize: 11,
            fontColor: "#ffffff",
            backgroundColor: "#7c3aed",
            backgroundOpacity: 0.92,
            inFront: true,
          },
          { chain, resi: sp, atom: "CA" }
        );
      }
    }

    // 6. Selected residues halo (bidirectional click selection)
    if (selectedRes.length > 0) {
      viewer.addStyle(
        { chain, resi: selectedRes },
        { stick: { radius: 0.26, color: "#06b6d4" } }
      );
      viewer.addStyle(
        { chain, resi: selectedRes, atom: "CA" },
        { sphere: { radius: 1.65, color: "#06b6d4", opacity: 0.55 } }
      );
    }

    if (resetZoom) {
      if (canvasHost.clientWidth > 0 && canvasHost.clientHeight > 0) {
        didInitialZoom = true;
        viewer.zoomTo();
      } else {
        didInitialZoom = false;
      }
    }
    viewer.render();
    renderFooter();
  }

  function loadModelIntoViewer() {
    const payload = store.get("payload") || {};
    if (!payload.structureText) return;
    rebuildLookups(payload);

    if (!viewer) {
      viewer = $3Dmol.createViewer(canvasHost, {
        backgroundColor: isDarkMode(root) ? "#0f172a" : "#ffffff",
        antialias: true,
      });
    } else {
      viewer.clear();
    }

    viewer.addModel(payload.structureText, payload.format || "cif");

    viewer.setHoverable(
      {},
      true,
      (atom) => {
        if (!atom) return;
        hud.textContent = formatResidueSummary(atom.resi);
      },
      () => {
        hud.textContent = "Hover or click any residue to inspect annotations & variants";
      }
    );

    viewer.setClickable({}, true, (atom, _viewer, event) => {
      if (!atom || typeof atom.resi !== "number") return;
      const pos = atom.resi;
      const cur = store.get("selected_residues") || [];
      const multi = Boolean(event && (event.shiftKey || event.metaKey || event.ctrlKey));
      let next;
      if (multi) {
        next = cur.includes(pos) ? cur.filter((p) => p !== pos) : [...cur, pos].sort((a, b) => a - b);
      } else {
        next = cur.length === 1 && cur[0] === pos ? [] : [pos];
      }
      store.setMany({ selected_residues: next });
    });

    renderToolbar();
    applySceneStyles(true);
  }

  loadModelIntoViewer();

  const ro = new ResizeObserver(() => {
    if (viewer && canvasHost.clientWidth > 0 && canvasHost.clientHeight > 0) {
      viewer.resize();
      if (!didInitialZoom) {
        didInitialZoom = true;
        viewer.zoomTo();
      }
      viewer.render();
    }
  });
  ro.observe(stageWrap);

  const mq = globalThis.matchMedia ? globalThis.matchMedia("(prefers-color-scheme: dark)") : null;
  const onThemeChange = () => applySceneStyles(false);
  if (mq && mq.addEventListener) mq.addEventListener("change", onThemeChange);

  store.on("payload", () => loadModelIntoViewer());
  store.on("color_by", () => {
    renderToolbar();
    applySceneStyles(false);
  });
  store.on("selected_id", () => {
    renderToolbar();
    applySceneStyles(false);
  });
  store.on("mute_fixed", () => {
    renderToolbar();
    applySceneStyles(false);
  });
  store.on("selected_residues", () => {
    applySceneStyles(false);
  });
  store.on("height", () => {
    stageWrap.style.height = `${store.get("height") || 520}px`;
    if (viewer) {
      viewer.resize();
      viewer.render();
    }
  });

  return () => {
    ro.disconnect();
    if (mq && mq.removeEventListener) mq.removeEventListener("change", onThemeChange);
    if (viewer) {
      viewer.spin(false);
      viewer.clear();
    }
  };
}

export function mountStandalone(hostEl, initialState) {
  const store = createLocalStore(initialState);
  return mountViewer(store, hostEl);
}

function render({ model, el }) {
  const store = createModelStore(model);
  return mountViewer(store, el);
}

export default { render };
