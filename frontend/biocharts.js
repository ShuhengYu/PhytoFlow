/* PhytoFlow BioChart Gallery & Workbench Controller (Zero-Bundler Vanilla ES)
 * Powers 24 offline publication-grade bioinformatics charts with:
 *   - ECharts-inspired categorized visual SVG thumbnail gallery
 *   - 4 input modes: Plant Demo + Template, File Upload (.xlsx/.csv/.tsv), Excel Clipboard Paste, Completed Job Import
 *   - Smart column auto-mapping, live table preview, publication style controls, and SVG/PDF/PNG/Repro-ZIP export
 */

(function () {
  "use strict";

  const bcState = {
    initialized: false,
    catalog: null,
    activeCategory: "all",
    activeSubcategory: "",
    activeChart: null,
    dataset: null,
    lastUploadPayload: null, // Retained so encoding/sheet changes re-parse immediately
    lastRender: null,
    jobArtifacts: [],
    rendering: false,
    renderSeq: 0,
    rev: 0,
    renderedRev: -1,
    pendingRender: false,
  };

  function setExportsEnabled(enabled) {
    ["bc-dl-png", "bc-dl-svg", "bc-dl-pdf", "bc-dl-zip", "bc-btn-zoom"].forEach((id) => {
      const el = $(id);
      if (!el) return;
      if (!enabled && el.tagName === "A") el.removeAttribute("href");
      if (el.tagName === "BUTTON") el.disabled = !enabled;
      el.style.pointerEvents = enabled ? "" : "none";
      el.style.opacity = enabled ? "" : "0.42";
      el.setAttribute("aria-disabled", enabled ? "false" : "true");
    });
    const preview = $("bc-canvas-img");
    preview.style.pointerEvents = enabled ? "" : "none";
    if (!enabled) preview.onclick = null;
  }

  function markPreviewStale() {
    bcState.rev += 1;
    setExportsEnabled(false);
    if (bcState.lastRender) {
      $("bc-canvas-status").textContent = isEn()
        ? "Preview stale — click Render to update exports"
        : "参数或数据已变更（预览已过期，请点击重新生成后再导出）";
    }
  }

  function chartFileUrl(path, extra = {}) {
    const params = new URLSearchParams();
    if (FILE_TOKEN) params.set("token", FILE_TOKEN);
    for (const [k, v] of Object.entries(extra)) {
      params.set(k, String(v));
    }
    const qs = params.toString();
    return `${path}${qs ? `?${qs}` : ""}`;
  }

  function isEn() {
    return state.lang === "en";
  }

  function chartName(c) {
    return isEn() ? c.name_en : c.name_zh;
  }

  function chartDesc(c) {
    return isEn() ? c.desc_en : c.desc_zh;
  }

  function chartSubcat(c) {
    return isEn() ? c.subcategory_en : c.subcategory_zh;
  }

  async function ensureInitialized() {
    if (!bcState.catalog) {
      try {
        bcState.catalog = await api("/api/charts/catalog");
      } catch (err) {
        toast(`BioChart catalog error: ${err.message}`);
        return;
      }
    }
    if (!bcState.initialized) {
      bindWorkbenchEvents();
      bcState.initialized = true;
    }
    renderGalleryControls();
    renderGalleryGrid();
    refreshJobArtifacts();
  }

  /* ---------------- GALLERY SCREEN ---------------- */

  const favoriteKey = "phytoflow_favorite_charts";
  const favorites = new Set();
  try {
    const saved = JSON.parse(localStorage.getItem(favoriteKey) || "[]");
    if (Array.isArray(saved)) saved.forEach(id => favorites.add(id));
  } catch { /* Ignore invalid preferences. */ }

  function inCategory(chart) {
    const category = bcState.activeCategory;
    return category === "all" || category === chart.category || (category === "favorites" && favorites.has(chart.id));
  }

  function renderGalleryControls() {
    if (!bcState.catalog) return;
    const charts = bcState.catalog.charts;
    const categories = [...bcState.catalog.categories, {
      id: "favorites", count: charts.filter(c => favorites.has(c.id)).length,
      label_en: t("bc_favorites"), label_zh: t("bc_favorites")
    }];
    const pills = $("bc-cat-pills");
    pills.innerHTML = categories.map(c => {
      const active = bcState.activeCategory === c.id;
      const lbl = isEn() ? c.label_en : c.label_zh;
      return `<button class="chip ${active ? "active" : ""}" aria-pressed="${active}" data-bc-cat="${esc(c.id)}">${esc(lbl)} <span>${c.count}</span></button>`;
    }).join("");
    pills.querySelectorAll("button").forEach(btn => {
      btn.onclick = () => {
        bcState.activeCategory = btn.dataset.bcCat;
        bcState.activeSubcategory = "";
        renderGalleryControls();
        renderGalleryGrid();
        pills.querySelector(".active").focus({preventScroll:true});
      };
    });

    const select = $("bc-subcategory");
    const subs = new Map(charts.filter(inCategory).map(c => [c.subcategory_en, chartSubcat(c)]));
    if (!subs.has(bcState.activeSubcategory)) bcState.activeSubcategory = "";
    select.replaceChildren(new Option(t("all_categories"), ""));
    for (const [key, label] of subs) select.add(new Option(label, key));
    select.value = bcState.activeSubcategory;
    select.onchange = () => {
      bcState.activeSubcategory = select.value;
      renderGalleryGrid();
    };
  }

  function renderGalleryGrid() {
    if (!bcState.catalog) return;
    const q = $("bc-search").value.trim().toLowerCase();
    const first = ["volcano_plot", "cluster_heatmap", "pca_score", "enrich_bubble"];
    const rank = c => first.includes(c.id) ? first.indexOf(c.id) : first.length;
    const charts = bcState.catalog.charts.filter(c => {
      if (!inCategory(c)) return false;
      if (bcState.activeSubcategory && c.subcategory_en !== bcState.activeSubcategory) return false;
      const terms = [c.id, c.name_zh, c.name_en, c.desc_zh, c.desc_en, c.subcategory_zh, c.subcategory_en, ...(c.tags || [])];
      return !q || terms.join(" ").toLowerCase().includes(q);
    }).sort((a, b) => rank(a) - rank(b));

    const grid = $("bc-cards-grid");
    if (!charts.length) {
      const empty = bcState.activeCategory === "favorites" && !favorites.size;
      const message = empty ? t("bc_empty_fav") : (isEn() ? "No matching charts found." : "未找到匹配的图表。");
      grid.innerHTML = `<div class="placeholder card">${esc(message)}<p><button class="btn secondary small">${esc(t("clear_search"))}</button></p></div>`;
      grid.querySelector("button").onclick = () => {
        $("bc-search").value = "";
        $("bc-cat-pills").querySelector('[data-bc-cat="all"]').click();
      };
      return;
    }
    grid.innerHTML = charts.map(c => {
      const active = favorites.has(c.id);
      const label = t(active ? "bc_unstar" : "bc_star");
      return `<article class="bc-tile">
        <button type="button" class="bc-card" data-chart-id="${esc(c.id)}">
          <span class="bc-thumb-box" aria-hidden="true">${c.thumbnail_svg || ""}</span>
          <span class="bc-card-title">${esc(chartName(c))}</span>
          <span class="bc-card-desc">${esc(chartDesc(c))}</span>
        </button>
        <button type="button" class="star" data-star="${esc(c.id)}" title="${esc(label)}" aria-pressed="${active}" aria-label="${esc(label + " · " + chartName(c))}">
          <svg class="glyph" viewBox="0 0 24 24" aria-hidden="true"><path d="m12 3 2.8 5.8 6.4 1-4.6 4.5 1.1 6.3-5.7-3-5.7 3 1.1-6.3-4.6-4.5 6.4-1Z"/></svg>
        </button>
      </article>`;
    }).join("");

    grid.querySelectorAll("[data-chart-id]").forEach(card => {
      card.onclick = () => {
        bcState.galleryScroll = window.scrollY;
        openChartWorkbench(card.dataset.chartId, true);
      };
    });
    grid.querySelectorAll("[data-star]").forEach(star => {
      star.onclick = () => {
        const id = star.dataset.star;
        if (favorites.has(id)) favorites.delete(id);
        else favorites.add(id);
        try { localStorage.setItem(favoriteKey, JSON.stringify([...favorites])); }
        catch { toast(isEn() ? "Saved for this session only" : "仅在本次会话保存"); }
        renderGalleryControls();
        renderGalleryGrid();
        const next = [...grid.querySelectorAll("[data-star]")].find(b => b.dataset.star === id);
        (next || $("bc-cat-pills").querySelector(".active")).focus({preventScroll:true});
      };
    });
  }

  /* ---------------- WORKBENCH SCREEN ---------------- */

  function showGalleryScreen() {
    $("bc-workbench-screen").style.display = "none";
    $("bc-gallery-screen").style.display = "block";
    const last = [...document.querySelectorAll("[data-chart-id]")].find(c => c.dataset.chartId === bcState.activeChart?.id);
    (last || $("bc-search")).focus({preventScroll:true});
    window.scrollTo(0, bcState.galleryScroll || 0);
  }

  async function openChartWorkbench(chartId, autoLoadDemo = true) {
    await ensureInitialized();
    const spec = (bcState.catalog?.charts || []).find((c) => c.id === chartId);
    if (!spec) return toast(`Unknown chart: ${chartId}`);

    bcState.activeChart = spec;
    bcState.dataset = null;
    bcState.lastUploadPayload = null;
    bcState.lastRender = null;
    bcState.renderSeq += 1;
    bcState.rev += 1;
    bcState.renderedRev = -1;
    bcState.pendingRender = false;
    setExportsEnabled(false);

    $("bc-gallery-screen").style.display = "none";
    $("bc-workbench-screen").style.display = "block";
    window.scrollTo(0, 0);
    $("bc-btn-back").focus({preventScroll:true});

    updateWorkbenchHeader();
    buildChartOptionsForm(spec);
    $("bc-mapping-form").innerHTML = "";
    $("bc-preview-table").innerHTML = "";
    $("bc-data-dims").textContent = "0 × 0";
    $("bc-source-pill").textContent = isEn() ? "Loading..." : "载入中...";
    $("bc-warnings").style.display = "none";
    $("bc-sheet-select").innerHTML = "";
    $("bc-opt-title").value = "";
    $("bc-opt-xlabel").value = "";
    $("bc-opt-ylabel").value = "";
    $("bc-sheet-row").style.display = "none";
    $("bc-export-bar").style.display = "none";
    $("bc-canvas-img").style.display = "none";
    $("bc-canvas-empty").style.display = "block";
    $("bc-canvas-empty").textContent = t("bc_canvas_empty");
    $("bc-canvas-status").textContent = t("bc_canvas_ready");
    $("bc-stats-bar").textContent = "";

    await refreshJobArtifacts();
    if (autoLoadDemo) {
      switchInputTab("demo");
      await loadDemoAndRender();
    }
  }

  function updateWorkbenchHeader() {
    const spec = bcState.activeChart;
    if (!spec) return;
    $("bc-wb-title").textContent = chartName(spec);
    $("bc-wb-subcat").textContent = chartSubcat(spec);
    $("bc-wb-desc").textContent = chartDesc(spec);
    $("bc-btn-template").href = chartFileUrl(`/api/charts/file/template/${encodeURIComponent(spec.id)}`);
    $("bc-btn-template").setAttribute("download", `${spec.id}_template.tsv`);
  }

  function switchInputTab(tab) {
    document.querySelectorAll("#bc-input-tabs .chip").forEach((b) => {
      b.classList.toggle("active", b.dataset.bcIn === tab);
    });
    document.querySelectorAll(".bc-in-pane").forEach((p) => {
      p.classList.toggle("active", p.id === `bc-in-${tab}`);
    });
  }

  function applyDataset(ds) {
    bcState.dataset = ds;
    const srcLabel =
      ds.source_kind === "job"
        ? `Job: ${ds.source_meta?.job_name || ds.source_meta?.job_id} / ${ds.filename}`
        : ds.source_kind === "demo"
          ? `Plant Demo: ${ds.filename}`
          : ds.source_kind === "paste"
            ? `Clipboard (${ds.rows} × ${ds.cols})`
            : `${ds.filename} (${ds.encoding})`;
    $("bc-source-pill").textContent = srcLabel;
    $("bc-data-dims").textContent = `${ds.rows} × ${ds.cols}`;

    // Warnings
    const warnBox = $("bc-warnings");
    if (ds.warnings && ds.warnings.length) {
      warnBox.style.display = "block";
      warnBox.textContent = ds.warnings.join(" | ");
    } else {
      warnBox.style.display = "none";
    }

    // Excel multi-sheet selector
    if (ds.available_sheets && ds.available_sheets.length > 1) {
      $("bc-sheet-row").style.display = "block";
      const shSel = $("bc-sheet-select");
      shSel.innerHTML = ds.available_sheets.map((s) => `<option value="${esc(s)}">${esc(s)}</option>`).join("");
      shSel.value = ds.sheet_name || ds.available_sheets[0];
    } else {
      $("bc-sheet-row").style.display = "none";
    }

    renderDataPreview(ds);
    if (bcState.activeChart) {
      buildColumnMapper(bcState.activeChart, ds);
    }
  }

  function renderDataPreview(ds) {
    const tbl = $("bc-preview-table");
    const cols = (ds.columns || []).map((c) => c.name);
    const rows = (ds.preview || []).slice(0, 10);
    if (!cols.length) {
      tbl.innerHTML = "";
      return;
    }
    const showCols = cols.slice(0, 12);
    const head = `<thead><tr>${showCols.map((c) => `<th>${esc(c)}</th>`).join("")}${cols.length > 12 ? "<th>...</th>" : ""}</tr></thead>`;
    const body = `<tbody>${rows
      .map(
        (r) =>
          `<tr>${showCols.map((c) => `<td>${esc(r[c])}</td>`).join("")}${cols.length > 12 ? "<td>...</td>" : ""}</tr>`
      )
      .join("")}</tbody>`;
    tbl.innerHTML = head + body;
  }

  function buildColumnMapper(spec, ds, overrideMapping = null) {
    const box = $("bc-mapping-form");
    const cols = ds.columns || [];
    const suggested = overrideMapping || ds.suggested_mapping || {};

    box.innerHTML = (spec.roles || [])
      .map((role) => {
        const lbl = isEn() ? role.label_en : role.label_zh;
        const reqTag = role.required ? '<span style="color:var(--danger)">*</span>' : "";
        if (role.kind === "multi_numeric" || role.kind === "multi_any") {
          const picked = new Set(Array.isArray(suggested[role.key]) ? suggested[role.key] : []);
          const chips = cols
            .map((c) => {
              const checked = picked.has(c.name) ? "checked" : "";
              const badge = c.type === "numeric" ? "#" : "Aa";
              return `<label class="bc-multi-chip"><input type="checkbox" data-map-multi="${esc(role.key)}" value="${esc(c.name)}" ${checked} /><span>${esc(c.name)}</span><span class="muted">${badge}</span></label>`;
            })
            .join("");
          return `
            <div class="form-row">
              <div class="bc-multi-actions">
                <label style="margin:0;">${esc(lbl)} ${reqTag}</label>
                <div class="plot-actions">
                  <button type="button" class="btn ghost xs" data-multi-all="${esc(role.key)}">${esc(t("bc_select_all_num"))}</button>
                  <button type="button" class="btn ghost xs" data-multi-clear="${esc(role.key)}">${esc(t("bc_clear_cols"))}</button>
                </div>
              </div>
              <div class="bc-multi-box" data-multi-wrap="${esc(role.key)}">${chips}</div>
            </div>`;
        }

        const val = String(suggested[role.key] || "");
        const noneOpt = role.required
          ? (val ? "" : `<option value="" selected>-- (${isEn() ? "Select required column" : "请手动选择列"}) --</option>`)
          : `<option value="">-- (${isEn() ? "None" : "不使用"}) --</option>`;
        const opts = cols
          .map((c) => {
            const sel = c.name === val ? "selected" : "";
            const badge = c.type === "numeric" ? "[num]" : "[cat]";
            return `<option value="${esc(c.name)}" ${sel}>${esc(c.name)} ${badge}</option>`;
          })
          .join("");
        return `
          <div class="form-row">
            <label>${esc(lbl)} ${reqTag}</label>
            <select data-map-role="${esc(role.key)}">${noneOpt}${opts}</select>
          </div>`;
      })
      .join("");

    // Quick select/clear helpers for multi-column roles
    box.querySelectorAll("[data-multi-all]").forEach((btn) => {
      btn.onclick = () => {
        const key = btn.dataset.multiAll;
        const role = spec.roles.find((r) => r.key === key);
        const numSet = new Set((ds.columns || []).filter((c) => c.type === "numeric").map((c) => c.name));
        box.querySelectorAll(`input[data-map-multi="${key}"]`).forEach((cb) => {
          cb.checked = role?.kind === "multi_any" ? true : numSet.has(cb.value);
        });
        markPreviewStale();
      };
    });
    box.querySelectorAll("[data-multi-clear]").forEach((btn) => {
      btn.onclick = () => {
        const key = btn.dataset.multiClear;
        box.querySelectorAll(`input[data-map-multi="${key}"]`).forEach((cb) => {
          cb.checked = false;
        });
        markPreviewStale();
      };
    });
    box.querySelectorAll("select, input").forEach((el) => {
      el.addEventListener("change", markPreviewStale);
    });
  }

  function buildChartOptionsForm(spec, overrideOpts = null) {
    const box = $("bc-options-form");
    const opts = spec.options || [];
    if (!opts.length) {
      box.innerHTML = "";
      return;
    }
    box.innerHTML = opts
      .map((o) => {
        const lbl = isEn() ? o.label_en : o.label_zh;
        const curVal = overrideOpts && Object.prototype.hasOwnProperty.call(overrideOpts, o.key) ? overrideOpts[o.key] : o.default;
        if (o.input_type === "checkbox") {
          return `<label class="checkbox-row"><input type="checkbox" data-chart-opt="${esc(o.key)}" ${curVal ? "checked" : ""} /><span>${esc(lbl)}</span></label>`;
        }
        if (o.input_type === "select") {
          const choices = (o.choices || [])
            .map((ch) => `<option value="${esc(ch.value)}" ${String(ch.value) === String(curVal) ? "selected" : ""}>${esc(ch.label)}</option>`)
            .join("");
          return `<div class="form-row"><label>${esc(lbl)}</label><select data-chart-opt="${esc(o.key)}">${choices}</select></div>`;
        }
        if (o.input_type === "number") {
          const minA = o.min != null ? `min="${o.min}"` : "";
          const maxA = o.max != null ? `max="${o.max}"` : "";
          const stepA = o.step != null ? `step="${o.step}"` : "";
          return `<div class="form-row"><label>${esc(lbl)}</label><input type="number" data-chart-opt="${esc(o.key)}" value="${esc(curVal)}" ${minA} ${maxA} ${stepA} /></div>`;
        }
        return `<div class="form-row"><label>${esc(lbl)}</label><input type="text" data-chart-opt="${esc(o.key)}" value="${esc(curVal)}" /></div>`;
      })
      .join("");
    box.querySelectorAll("select, input").forEach((el) => {
      el.addEventListener("change", markPreviewStale);
      if (el.type === "text" || el.type === "number") {
        el.addEventListener("input", markPreviewStale);
      }
    });
  }

  function collectMapping() {
    const mapping = {};
    const box = $("bc-mapping-form");
    box.querySelectorAll("select[data-map-role]").forEach((sel) => {
      mapping[sel.dataset.mapRole] = sel.value;
    });
    box.querySelectorAll("[data-multi-wrap]").forEach((wrap) => {
      const key = wrap.dataset.multiWrap;
      mapping[key] = Array.from(wrap.querySelectorAll(`input[data-map-multi="${key}"]:checked`)).map((cb) => cb.value);
    });
    return mapping;
  }

  function collectOptions() {
    const opts = {
      palette: $("bc-opt-palette").value,
      dpi: parseInt($("bc-opt-dpi").value || "300", 10) || 300,
      title: $("bc-opt-title").value.trim(),
      xlabel: $("bc-opt-xlabel").value.trim(),
      ylabel: $("bc-opt-ylabel").value.trim(),
    };
    const w = parseFloat($("bc-opt-width").value);
    const h = parseFloat($("bc-opt-height").value);
    const fs = parseFloat($("bc-opt-fontsize").value);
    if (Number.isFinite(w)) opts.width = w;
    if (Number.isFinite(h)) opts.height = h;
    if (Number.isFinite(fs)) opts.font_size = fs;

    $("bc-options-form")
      .querySelectorAll("[data-chart-opt]")
      .forEach((el) => {
        const key = el.dataset.chartOpt;
        if (el.type === "checkbox") {
          opts[key] = el.checked;
        } else if (el.type === "number") {
          const val = parseFloat(el.value);
          if (el.value.trim() !== "" && Number.isFinite(val)) opts[key] = val;
        } else {
          opts[key] = el.value;
        }
      });
    return opts;
  }

  async function renderCurrentChart() {
    if (!bcState.activeChart || !bcState.dataset) return;
    if (bcState.rendering) {
      bcState.pendingRender = true;
      return;
    }
    const seq = ++bcState.renderSeq;
    const revSnap = bcState.rev;
    const chartSnap = bcState.activeChart;
    const dsSnap = bcState.dataset;
    bcState.rendering = true;
    bcState.pendingRender = false;
    setExportsEnabled(false);
    const btn = $("bc-btn-render");
    btn.disabled = true;
    $("bc-canvas-status").textContent = isEn() ? "Rendering vector figure..." : "正在渲染出版级矢量图...";

    try {
      const res = await api("/api/charts/render", {
        method: "POST",
        body: JSON.stringify({
          chart_id: chartSnap.id,
          dataset_id: dsSnap.dataset_id,
          mapping: collectMapping(),
          options: collectOptions(),
        }),
      });
      // Discard stale response if user switched charts, reloaded data, or modified options/mapping
      if (seq !== bcState.renderSeq || revSnap !== bcState.rev || bcState.activeChart?.id !== chartSnap.id) {
        return;
      }
      bcState.lastRender = res;
      bcState.renderedRev = revSnap;
      const ts = Date.now();
      const pngSrc = chartFileUrl(res.files.png, { t: ts });
      const pngDl = chartFileUrl(res.files.png, { download: 1 });
      const svgDl = chartFileUrl(res.files.svg, { download: 1 });
      const pdfDl = chartFileUrl(res.files.pdf, { download: 1 });
      const zipDl = chartFileUrl(res.files.zip, { download: 1 });

      const img = $("bc-canvas-img");
      img.src = pngSrc;
      img.style.display = "block";
      img.onclick = () => openLightbox(chartName(chartSnap), pngSrc, svgDl, pngDl);
      $("bc-canvas-empty").style.display = "none";

      $("bc-export-bar").style.display = "flex";
      $("bc-dl-png").href = pngDl;
      $("bc-dl-svg").href = svgDl;
      $("bc-dl-pdf").href = pdfDl;
      $("bc-dl-zip").href = zipDl;
      $("bc-btn-zoom").onclick = () => openLightbox(chartName(chartSnap), pngSrc, svgDl, pngDl);
      setExportsEnabled(true);

      const statsPairs = Object.entries(res.stats || {})
        .filter(([, v]) => v !== "" && v != null)
        .map(([k, v]) => `${k}: ${v}`)
        .join("  ·  ");
      $("bc-stats-bar").textContent = statsPairs;
      $("bc-canvas-status").textContent = t("bc_canvas_ready");
    } catch (err) {
      if (seq === bcState.renderSeq && revSnap === bcState.rev) {
        setExportsEnabled(false);
        $("bc-canvas-status").textContent = `Error: ${err.message}`;
        toast(`Plot error: ${err.message}`);
      }
    } finally {
      bcState.rendering = false;
      btn.disabled = false;
      if (bcState.pendingRender) {
        bcState.pendingRender = false;
        renderCurrentChart();
      }
    }
  }

  /* ---------------- 4 DATA INPUT ACTIONS ---------------- */

  async function loadDemoAndRender() {
    if (!bcState.activeChart) return;
    const chartSnap = bcState.activeChart;
    const loadRev = ++bcState.rev;
    setExportsEnabled(false);
    try {
      const ds = await api(`/api/charts/demo/${encodeURIComponent(chartSnap.id)}`, { method: "POST" });
      if (loadRev !== bcState.rev || bcState.activeChart?.id !== chartSnap.id) return;
      applyDataset(ds);
      await renderCurrentChart();
    } catch (err) {
      if (loadRev === bcState.rev) toast(`Demo load error: ${err.message}`);
    }
  }

  async function handleFileUpload(file) {
    if (!file || !bcState.activeChart) return;
    if (file.size > 15 * 1024 * 1024) {
      return toast("File exceeds 15 MB safety limit.");
    }
    const chartSnap = bcState.activeChart;
    const prepRev = ++bcState.rev;
    setExportsEnabled(false);
    const b64 = await new Promise((resolve, reject) => {
      const reader = new FileReader();
      reader.onload = () => {
        const res = String(reader.result || "");
        const comma = res.indexOf(",");
        resolve(comma >= 0 ? res.slice(comma + 1) : res);
      };
      reader.onerror = () => reject(new Error("Failed to read file"));
      reader.readAsDataURL(file);
    });
    if (prepRev !== bcState.rev || bcState.activeChart?.id !== chartSnap.id) return;
    bcState.lastUploadPayload = { filename: file.name, content_b64: b64 };
    $("bc-sheet-row").style.display = "none";
    $("bc-sheet-select").innerHTML = "";
    await parseStoredUpload(null, true);
  }

  async function parseStoredUpload(sheetOverride = null, freshUpload = false) {
    if (!bcState.lastUploadPayload || !bcState.activeChart) return;
    const chartSnap = bcState.activeChart;
    const loadRev = ++bcState.rev;
    setExportsEnabled(false);
    try {
      const sheetName = freshUpload
        ? null
        : sheetOverride || ($("bc-sheet-row").style.display !== "none" ? $("bc-sheet-select").value : null);
      const ds = await api("/api/charts/parse", {
        method: "POST",
        body: JSON.stringify({
          chart_id: chartSnap.id,
          filename: bcState.lastUploadPayload.filename,
          content_b64: bcState.lastUploadPayload.content_b64,
          encoding: $("bc-encoding").value,
          sheet_name: sheetName,
          source_kind: "upload",
        }),
      });
      if (loadRev !== bcState.rev || bcState.activeChart?.id !== chartSnap.id) return;
      applyDataset(ds);
      await renderCurrentChart();
      toast(`Loaded ${ds.filename} (${ds.rows} × ${ds.cols})`);
    } catch (err) {
      if (loadRev === bcState.rev) toast(`Parse error: ${err.message}`);
    }
  }

  async function handlePasteParse() {
    if (!bcState.activeChart) return;
    const raw = $("bc-paste-area").value || "";
    if (!raw.trim()) return toast("Please paste tabular data first.");
    const chartSnap = bcState.activeChart;
    const loadRev = ++bcState.rev;
    setExportsEnabled(false);
    try {
      const ds = await api("/api/charts/parse", {
        method: "POST",
        body: JSON.stringify({
          chart_id: chartSnap.id,
          filename: "clipboard_paste.tsv",
          content_text: raw,
          encoding: "utf-8",
          source_kind: "paste",
        }),
      });
      if (loadRev !== bcState.rev || bcState.activeChart?.id !== chartSnap.id) return;
      applyDataset(ds);
      await renderCurrentChart();
      toast(`Parsed ${ds.rows} × ${ds.cols} from clipboard`);
    } catch (err) {
      if (loadRev === bcState.rev) toast(`Paste error: ${err.message}`);
    }
  }

  async function refreshJobArtifacts() {
    bcState.jobArtifacts = await api("/api/charts/job-artifacts").catch(() => []);
    const jSel = $("bc-job-select");
    const aSel = $("bc-artifact-select");
    if (!jSel || !aSel) return;
    if (!bcState.jobArtifacts.length) {
      jSel.innerHTML = `<option value="">${esc(t("bc_no_job_artifacts"))}</option>`;
      aSel.innerHTML = `<option value="">--</option>`;
      return;
    }
    const curJ = jSel.value;
    jSel.innerHTML = bcState.jobArtifacts
      .map((j) => `<option value="${esc(j.job_id)}">${esc(j.job_name)} (${esc(j.job_id)})</option>`)
      .join("");
    if (curJ && bcState.jobArtifacts.some((j) => j.job_id === curJ)) jSel.value = curJ;
    syncArtifactDropdown();
  }

  function syncArtifactDropdown() {
    const jId = $("bc-job-select").value;
    const item = bcState.jobArtifacts.find((j) => j.job_id === jId);
    const aSel = $("bc-artifact-select");
    if (!item || !item.artifacts.length) {
      aSel.innerHTML = `<option value="">--</option>`;
      return;
    }
    aSel.innerHTML = item.artifacts
      .map((a) => `<option value="${esc(a.filename)}">${esc(a.filename)} (${esc(a.size_kb)} KB)</option>`)
      .join("");
    // Auto-select compatible artifact for active chart if present
    const compat = bcState.activeChart?.compatible_job_files || [];
    const match = item.artifacts.find((a) => compat.includes(a.filename));
    if (match) aSel.value = match.filename;
  }

  async function handleImportJobArtifact(jobIdOverride = null, artifactOverride = null) {
    if (!bcState.activeChart) return;
    const jobId = jobIdOverride || $("bc-job-select").value;
    const artifact = artifactOverride || $("bc-artifact-select").value;
    if (!jobId || !artifact) return toast(t("bc_no_job_artifacts"));
    const chartSnap = bcState.activeChart;
    const loadRev = ++bcState.rev;
    setExportsEnabled(false);
    try {
      const ds = await api("/api/charts/import-job", {
        method: "POST",
        body: JSON.stringify({
          job_id: jobId,
          artifact_name: artifact,
          chart_id: chartSnap.id,
        }),
      });
      if (loadRev !== bcState.rev || bcState.activeChart?.id !== chartSnap.id) return;
      applyDataset(ds);
      await renderCurrentChart();
      toast(`Imported ${artifact} (${ds.rows} × ${ds.cols})`);
    } catch (err) {
      if (loadRev === bcState.rev) toast(`Import error: ${err.message}`);
    }
  }

  async function openWithJobArtifact(jobId, artifactName, chartId) {
    await openChartWorkbench(chartId, false);
    switchInputTab("job");
    await refreshJobArtifacts();
    if ($("bc-job-select")) {
      $("bc-job-select").value = jobId;
      syncArtifactDropdown();
      $("bc-artifact-select").value = artifactName;
    }
    await handleImportJobArtifact(jobId, artifactName);
  }

  /* ---------------- EVENT BINDINGS ---------------- */

  function bindWorkbenchEvents() {
    for (const fmt of ["png", "svg", "pdf", "zip"]) {
      const link = $("bc-dl-" + fmt);
      let saving = false;
      link.addEventListener("click", async (event) => {
        const api = window.pywebview?.api;
        if (!api?.save_chart) return;
        event.preventDefault();
        if (saving || !link.hasAttribute("href") || !bcState.lastRender) return;
        saving = true;
        try {
          const saved = await api.save_chart(bcState.lastRender.render_id, fmt);
          if (saved) toast(t("bc_saved"));
        } catch {
          toast(t("bc_save_failed"));
        } finally {
          saving = false;
        }
      });
    }
    $("bc-search").addEventListener("input", () => renderGalleryGrid());
    $("bc-btn-back").onclick = showGalleryScreen;
    $("bc-btn-render").onclick = renderCurrentChart;
    $("bc-btn-load-demo").onclick = loadDemoAndRender;
    $("bc-btn-parse-paste").onclick = handlePasteParse;
    $("bc-btn-import-job").onclick = () => handleImportJobArtifact();
    $("bc-job-select").onchange = syncArtifactDropdown;

    document.querySelectorAll("#bc-input-tabs .chip").forEach((btn) => {
      btn.onclick = () => switchInputTab(btn.dataset.bcIn);
    });

    const fInput = $("bc-file-input");
    $("bc-dropzone").onkeydown = e => {
      if (["Enter", " "].includes(e.key)) {
        e.preventDefault();
        fInput.click();
      }
    };
    fInput.onchange = (e) => {
      const f = e.target.files?.[0];
      if (f) handleFileUpload(f);
      fInput.value = "";
    };

    const dz = $("bc-dropzone");
    dz.addEventListener("dragover", (e) => {
      e.preventDefault();
      dz.classList.add("dragover");
    });
    dz.addEventListener("dragleave", () => dz.classList.remove("dragover"));
    dz.addEventListener("drop", (e) => {
      e.preventDefault();
      dz.classList.remove("dragover");
      const f = e.dataTransfer?.files?.[0];
      if (f) handleFileUpload(f);
    });

    $("bc-encoding").onchange = () => {
      if (bcState.lastUploadPayload) parseStoredUpload();
    };
    $("bc-sheet-select").onchange = () => {
      if (bcState.lastUploadPayload) parseStoredUpload($("bc-sheet-select").value);
    };
    ["bc-opt-palette", "bc-opt-dpi", "bc-opt-title", "bc-opt-xlabel", "bc-opt-ylabel", "bc-opt-width", "bc-opt-height", "bc-opt-fontsize"].forEach((id) => {
      const el = $(id);
      if (!el) return;
      el.addEventListener("change", markPreviewStale);
      if (el.tagName === "INPUT") el.addEventListener("input", markPreviewStale);
    });
  }

  function onLangChange() {
    if (!bcState.catalog) return;
    renderGalleryControls();
    renderGalleryGrid();
    if (bcState.activeChart) {
      if (bcState.renderedRev === bcState.rev) $("bc-canvas-status").textContent = t("bc_canvas_ready");
      const prevMap = bcState.dataset ? collectMapping() : null;
      const prevOpts = collectOptions();
      updateWorkbenchHeader();
      if (bcState.dataset) buildColumnMapper(bcState.activeChart, bcState.dataset, prevMap);
      buildChartOptionsForm(bcState.activeChart, prevOpts);
    }
  }

  window.BioCharts = {
    ensureInitialized,
    openChartWorkbench,
    openWithJobArtifact,
    onLangChange,
  };
})();
