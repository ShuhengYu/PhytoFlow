/* PhytoFlow BioChart Gallery & Workbench Controller (Zero-Bundler Vanilla ES)
 * Powers offline publication-grade bioinformatics charts with:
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
    opening: 0,
    recent: [],
    restored: null,
  };

  function setExportsEnabled(enabled) {
    $("bc-add-story").disabled=!enabled;
    ["bc-dl-png", "bc-dl-svg", "bc-dl-pdf", "bc-dl-zip", "bc-dl-table", "bc-btn-zoom"].forEach((id) => {
      const el = $(id);
      if (!el) return;
      if (!enabled && el.tagName === "A") el.removeAttribute("href");
      if (el.tagName === "BUTTON") el.disabled = !enabled;
      el.style.pointerEvents = enabled ? "" : "none";
      el.style.opacity = enabled ? "" : "0.42";
      el.setAttribute("aria-disabled", enabled ? "false" : "true");
    });
    const preview = $("bc-canvas-img");
    $("bc-dl-table").hidden = !enabled || !$("bc-dl-table").hasAttribute("href");
    preview.style.pointerEvents = enabled ? "" : "none";
    if (!enabled) {
      preview.onclick = preview.onmousemove = preview.onmouseleave = null;
      preview.removeAttribute("title");
      preview.style.cursor = "";
    }
  }

  function markPreviewStale() {
    clearTimeout(bcState.styleTimer);
    bcState.opening++;
    if (bcState.restored) {
      bcState.restored.edited = true;
      originNote();
    }
    bcState.rev += 1;
    setExportsEnabled(false);
    $("bc-inspector").hidden = true;
    $("bc-stats-bar").textContent = "";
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
    const first = ["synteny_atlas", "genome_circos", "network_venn", "interaction_network",
                   "volcano_plot", "cluster_heatmap", "pca_score", "enrich_bubble"];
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
          <span class="bc-card-title">${esc(chartName(c))}${c.category==="studio" ? '<small class="bc-new">0.6</small>' : ""}</span>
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
    clearTimeout(bcState.styleTimer);
    bcState.opening++;
    $("bc-zip-message").hidden = true;
    listRecent();
    $("bc-workbench-screen").style.display = "none";
    $("bc-gallery-screen").style.display = "block";
    const last = [...document.querySelectorAll("[data-chart-id]")].find(c => c.dataset.chartId === bcState.activeChart?.id);
    (last || $("bc-search")).focus({preventScroll:true});
    window.scrollTo(0, bcState.galleryScroll || 0);
  }

  async function openChartWorkbench(chartId, autoLoadDemo = true) {
    clearTimeout(bcState.styleTimer);
    const opening = ++bcState.opening;
    await ensureInitialized();
    if (opening !== bcState.opening) return;
    const spec = (bcState.catalog?.charts || []).find((c) => c.id === chartId);
    if (!spec) return toast(`Unknown chart: ${chartId}`);

    bcState.activeChart = spec;
    bcState.restored = null;
    $("bc-reopen-note").hidden = true;
    $("bc-zip-message").hidden = true;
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
    $("bc-mapper").open = spec.category !== "studio";
    $("bc-mapper-count").textContent = "";
    $("bc-inspector").replaceChildren();
    $("bc-inspector").hidden = true;
    $("bc-anchor-file").value = "";
    $("bc-loci-file").value = "";
    $("bc-paste-area").value = "";
    $("bc-mapping-form").innerHTML = "";
    $("bc-preview-table").innerHTML = "";
    $("bc-data-dims").textContent = "0 × 0";
    $("bc-source-pill").textContent = isEn() ? "Loading..." : "载入中...";
    $("bc-warnings").style.display = "none";
    $("bc-sheet-select").innerHTML = "";
    $("bc-opt-title").value = "";
    $("bc-opt-xlabel").value = "";
    $("bc-opt-ylabel").value = "";
    $("bc-opt-dpi").querySelectorAll("[data-custom]").forEach(node => node.remove());
    $("bc-opt-dpi").value = "300";
    setPublicationStyle();
    $("bc-opt-width").value = "7.6";
    $("bc-opt-height").value = "5.2";
    $("bc-opt-fontsize").value = "10";
    $("bc-sheet-row").style.display = "none";
    $("bc-export-bar").style.display = "none";
    $("bc-canvas-img").style.display = "none";
    $("bc-canvas-empty").style.display = "block";
    $("bc-canvas-empty").textContent = t("bc_canvas_empty");
    $("bc-canvas-status").textContent = t("bc_canvas_ready");
    $("bc-stats-bar").textContent = "";

    const opened = bcState.rev;
    await refreshJobArtifacts();
    if (opening !== bcState.opening || bcState.activeChart !== spec || bcState.rev !== opened) return;
    if (autoLoadDemo) {
      switchInputTab("demo");
      await loadDemoAndRender();
    }
    return true;
  }

  function updateWorkbenchHeader() {
    const spec = bcState.activeChart;
    if (!spec) return;
    $("bc-wb-title").textContent = chartName(spec);
    $("bc-wb-subcat").textContent = chartSubcat(spec);
    $("bc-wb-desc").textContent = chartDesc(spec);
    $("bc-guide").hidden = !spec.guide_zh;
    $("bc-guide").textContent = (isEn() ? spec.guide_en : spec.guide_zh) || "";
    $("bc-anchor-tab").hidden = spec.id !== "synteny_atlas";
    $("bc-anchor-tab").textContent = isEn() ? "Anchor files" : "共线性文件";
    $("bc-anchor-label").textContent = isEn() ? "1. Paired anchors" : "1. 锚点文件";
    $("bc-loci-label").textContent = isEn() ? "2. Gene coordinates · CSV / TSV" : "2. 基因坐标表 · CSV / TSV";
    $("bc-anchor-note").textContent = (isEn() ? "UTF-8 · 15 MB combined. Unique gene IDs. Headers" : "UTF-8 · 两个文件合计不超过 15 MB。基因 ID 全局唯一。表头") + "  gene, genome, chr, length, start, end, strand";
    $("bc-join").textContent = isEn() ? "Join & plot" : "合并并绘图";
    $("bc-anchor-example").textContent = isEn() ? "Try file pair" : "试用配对示例";
    $("bc-dl-table").textContent = isEn() ? "Plot data TSV" : "图中数据 TSV";
    $("bc-dl-table").title = isEn()
      ? "Import IDs as text. Review coordinates and identifiers before sharing."
      : "导入时请把 ID 列设为文本。分享前请检查坐标和标识符。";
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

  // A pending input must never be rendered or exported with the previous table.
  function replaceDataset() {
    const wasWgcna = bcState.dataset?.source_meta?.wgcna;
    bcState.restored = null;
    $("bc-reopen-note").hidden = true;
    bcState.dataset = null;
    if (wasWgcna) {
      buildChartOptionsForm(bcState.activeChart);
      $("bc-opt-title").value = "";
    }
    bcState.lastRender = null;
    bcState.pendingRender = false;
    markPreviewStale();
    $("bc-btn-render").disabled = true;
    $("bc-source-pill").textContent = isEn() ? "Awaiting data" : "等待载入数据";
    $("bc-canvas-status").textContent = isEn() ? "Plot preview" : "图形预览";
    $("bc-canvas-img").style.display = "none";
    $("bc-canvas-empty").style.display = "block";
    $("bc-canvas-empty").textContent = isEn() ? "Load a table to preview the chart." : "载入表格后在此预览图形。";
    $("bc-preview-table").replaceChildren();
    $("bc-mapping-form").replaceChildren();
    $("bc-data-dims").textContent = "0 × 0";
    $("bc-mapper-count").textContent = "";
    $("bc-warnings").style.display = "none";
    return bcState.rev;
  }

  function applyDataset(ds) {
    $("bc-btn-render").disabled = bcState.rendering || !!ds.warnings?.length;
    bcState.dataset = ds;
    bcState.lastRender = null;
    $("bc-stats-bar").textContent = "";
    $("bc-inspector").hidden = true;
    $("bc-canvas-img").style.display = "none";
    $("bc-canvas-empty").style.display = "block";
    $("bc-canvas-empty").textContent = t("bc_canvas_empty");
    for (const key of ["focus","order","genes","pin_genes"]) {
      const el = document.querySelector(`[data-chart-opt="${key}"]`);
      if (el) el.value = "";
    }
    if (bcState.activeChart?.id === "network_venn") {
      document.querySelector('[data-chart-opt="format"]').value = "auto";
    }
    if (bcState.activeChart?.id === "synteny_atlas") {
      chartOption("offset").value = 0;
      chartOption("scale").value = useAnchorRanks(ds) ? "rank" : "bp";
      viewSwitcher(bcState.activeChart);
    }
    const srcLabel =
      ds.source_kind === "job"
        ? `Job: ${ds.source_meta?.job_name || ds.source_meta?.job_id} / ${ds.filename}`
        : ds.source_kind === "demo"
          ? (isEn() ? "Simulated demo" : "模拟示例") + " · " + ds.rows
          : ds.source_kind === "paste"
            ? `Clipboard (${ds.rows} × ${ds.cols})`
            : `${ds.filename} (${ds.encoding})`;
    $("bc-source-pill").textContent = srcLabel;
    $("bc-data-dims").textContent = `${ds.rows} × ${ds.cols}`;

    // Warnings
    const warnBox = $("bc-warnings");
    const warnings = [...(ds.warnings || [])];
    if (warnings.length) warnings.unshift(isEn()
      ? "Preview only. Your table was truncated. Select a complete subset before plotting."
      : "仅供预览。导入表格超出限制，绘图已暂停。请明确选取所需行列后重新导入。");
    if (bcState.activeChart?.id === "synteny_atlas" && useAnchorRanks(ds)) warnings.push(isEn()
      ? "Missing chromosome lengths. Axes show ranks of anchored positions."
      : "缺少完整染色体长度，坐标轴按锚点顺序排列，间距不代表物理距离。");
    if (ds.source_meta?.self_comparison) warnings.push(isEn()
      ? "Self-comparison. [A] and [B] denote the two axes."
      : "同一基因组自比较，[A] 和 [B] 仅用于区分两轴。");
    if (ds.source_meta?.wgcna) warnings.push(isEn()
      ? "WGCNA · Undirected TOM edges. Co-expression does not imply regulatory direction."
      : "WGCNA · TOM 边为无向边。共表达不代表调控方向。");
    if (warnings.length) {
      warnBox.style.display = "block";
      warnBox.textContent = warnings.join(" | ");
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
          const order = [...picked];
          const selected = cols.filter(c => picked.has(c.name));
          const sorted = selected.every((c, i) => c.name === order[i]) ? cols
            : [...selected.sort((a,b) => order.indexOf(a.name) - order.indexOf(b.name)), ...cols.filter(c => !picked.has(c.name))];
          const chips = sorted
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

    const missing = spec.roles.filter(r=>r.required && !suggested[r.key]?.length);
    if (missing.length) $("bc-mapper").open = true;
    const updateCount = () => {
      const m = collectMapping();
      const amount = spec.roles.filter(r=>m[r.key]?.length).length;
      $("bc-mapper-count").textContent = amount + " / " + spec.roles.length;
    };
    updateCount();
    box.onchange = updateCount;
    // Quick select/clear helpers for multi-column roles
    box.querySelectorAll("[data-multi-all]").forEach((btn) => {
      btn.onclick = () => {
        const key = btn.dataset.multiAll;
        const role = spec.roles.find((r) => r.key === key);
        const numSet = new Set((ds.columns || []).filter((c) => c.type === "numeric").map((c) => c.name));
        box.querySelectorAll(`input[data-map-multi="${key}"]`).forEach((cb) => {
          cb.checked = role?.kind === "multi_any" ? true : numSet.has(cb.value);
        });
        updateCount();
        markPreviewStale();
      };
    });
    box.querySelectorAll("[data-multi-clear]").forEach((btn) => {
      btn.onclick = () => {
        const key = btn.dataset.multiClear;
        box.querySelectorAll(`input[data-map-multi="${key}"]`).forEach((cb) => {
          cb.checked = false;
        });
        updateCount();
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
    $("bc-view-switcher").hidden = true;
    $("bc-view-switcher").replaceChildren();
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
            .map((ch) => `<option value="${esc(ch.value)}" ${String(ch.value) === String(curVal) ? "selected" : ""}>${esc(optionLabel(ch, spec))}</option>`)
            .join("");
          return `<div class="form-row"><label>${esc(lbl)}</label><select data-chart-opt="${esc(o.key)}">${choices}</select></div>`;
        }
        if (o.input_type === "number") {
          const minA = o.min != null ? `min="${o.min}"` : "";
          const maxA = o.max != null ? `max="${o.max}"` : "";
          const stepA = o.step != null ? `step="${o.step}"` : "";
          return `<div class="form-row"><label>${esc(lbl)}</label><input type="number" data-chart-opt="${esc(o.key)}" value="${esc(curVal)}" ${minA} ${maxA} ${stepA} /></div>`;
        }
        if (o.key === "genes") return `<div class="form-row"><label>${esc(lbl)}</label><textarea rows="3" class="bc-textarea" data-chart-opt="genes">${esc(curVal)}</textarea></div>`;
        return `<div class="form-row"><label>${esc(lbl)}</label><input type="text" data-chart-opt="${esc(o.key)}" value="${esc(curVal)}" /></div>`;
      })
      .join("");
    if (spec.id === "interaction_network" && bcState.dataset?.source_meta?.wgcna) {
      chartOption("directed").checked = false;
      chartOption("directed").disabled = true;
    }
    box.querySelectorAll("select, input, textarea").forEach((el) => {
      // A deferred change on blur can otherwise invalidate a newer file-drop preview.
      const editEvent = el.tagName === "SELECT" || el.type === "checkbox" ? "change" : "input";
      el.addEventListener(editEvent, () => {
        markPreviewStale();
        if (spec.id === "synteny_atlas" && ["window","focus","min_pairs"].includes(el.dataset.chartOpt)) {
          chartOption("offset").value = 0;
        }
        if (el.dataset.chartOpt === "view") viewSwitcher(spec);
      });
    });
    viewSwitcher(spec);
  }

  function optionLabel(choice, spec) {
    if ((spec.category !== "studio" && spec.id !== "volcano_plot") || !choice.label.includes(" / ") || !/[\u4e00-\u9fff]/.test(choice.label)) return choice.label;
    return choice.label.split(" / ")[isEn() ? 1 : 0];
  }

  function useAnchorRanks(ds) {
    return ds.source_meta?.rank_only || !ds.suggested_mapping?.length_a || !ds.suggested_mapping?.length_b;
  }

  function chartOption(key) {
    return $("bc-options-form").querySelector('[data-chart-opt="' + key + '"]');
  }

  function viewSwitcher(spec) {
    const box = $("bc-view-switcher");
    const view = spec.options.find(opt => opt.key === "view");
    if ((spec.category !== "studio" && spec.id !== "volcano_plot") || !view) return;
    const select = document.querySelector('[data-chart-opt="view"]');
    if (spec.id === "synteny_atlas") {
      for (const key of ["window","offset"]) {
        chartOption(key).closest(".form-row").hidden = select.value !== "local";
      }
      chartOption("scale").querySelector('[value="bp"]').disabled = !!bcState.dataset?.source_meta?.rank_only;
    }
    box.hidden = false;
    box.replaceChildren();
    for (const choice of view.choices) {
      const button = document.createElement("button");
      button.className = "chip" + (select.value === choice.value ? " active" : "");
      button.setAttribute("aria-pressed", String(select.value === choice.value));
      button.dataset.quickView = choice.value;
      button.textContent = optionLabel(choice, spec);
      button.onclick = () => {
        if (!bcState.dataset || bcState.activeChart !== spec) return;
        select.value = choice.value;
        select.dispatchEvent(new Event("change"));
        box.querySelector(".active")?.focus({preventScroll:true});
        renderCurrentChart();
      };
      box.append(button);
    }
  }

  function bindPoints(points, activate, readout) {
    const preview = $("bc-canvas-img");
    const hint = readout ? readout.textContent :
      (isEn() ? "Click a point to highlight it" : "点选图中节点或锚点定位");
    let pinned = null;
    const nearest = event => {
      const box = preview.getBoundingClientRect();
      const px = event.clientX - box.left, py = event.clientY - box.top;
      let best = 81, found = null;
      for (const [x,y,key] of points) {
        const d = (x * box.width - px) ** 2 + (y * box.height - py) ** 2;
        if (d < best) { best = d; found = key; }
      }
      return found;
    };
    const show = key => {
      if (readout) readout.textContent = pinned ?? key ?? hint;
      else preview.title = key ?? hint;
      preview.style.cursor = key != null ? "pointer" : "zoom-in";
    };
    preview.onmousemove = event => show(nearest(event));
    preview.onmouseleave = () => show(null);
    preview.onclick = event => {
      const key = nearest(event);
      if (key == null) return $("bc-btn-zoom").click();
      if (!readout) return activate(key);
      pinned = key === pinned ? null : key;
      readout.classList.toggle("pinned", pinned !== null);
      show(key);
    };
  }

  function showInspector(result) {
    const host = $("bc-inspector");
    host.replaceChildren();
    const info = result.inspector;
    host.hidden = !info;
    if (!info) return;
    const control = chartOption("focus");
    if (info.auto_matrix) {
      chartOption("view").value = "matrix";
      viewSwitcher(bcState.activeChart);
      const notice = document.createElement("p");
      notice.className = "muted small-text";
      notice.textContent = isEn() ? "Over 1,200 members. Showing exact intersections. Search and TSV retain all IDs."
        : "超过 1,200 个成员，已切换到精确交集矩阵。仍可检索和导出全部成员。";
      host.append(notice);
    }
    if (info.key === "peek") {
      const row = document.createElement("div");
      row.className = "bc-follow";
      if (control && info.groups?.length > 1) {
        const groups = document.createElement("select");
        groups.id = "bc-group-filter";
        groups.setAttribute("aria-label", isEn() ? "Sampling group" : "样品分组");
        groups.append(new Option(isEn() ? "All groups" : "全部分组", ""));
        for (const value of info.groups) groups.append(new Option(value, value));
        groups.value = control.value;
        groups.onchange = () => {
          control.value = groups.value;
          if (groups.value) chartOption("view").value = "fit";
          viewSwitcher(bcState.activeChart);
          markPreviewStale();
          renderCurrentChart();
        };
        row.append(groups);
      }
      if (info.points?.length) {
        const readout = document.createElement("output");
        readout.id = "bc-peek";
        readout.textContent = isEn() ? "Hover to inspect. Click to pin or release." : "悬停查看数值，点选固定，再点一次取消。";
        row.append(readout);
        bindPoints(info.points, null, readout);
      }
      host.append(row);
    } else if (control) {
      const row = document.createElement("div");
      row.className = "bc-follow";
      const entry = document.createElement("input");
      entry.type = "search";
      entry.placeholder = ({
        synteny_atlas: isEn() ? "Block ID" : "查找区块 ID",
        genome_circos: isEn() ? "Chromosome" : "突出染色体",
        interaction_network: isEn() ? "Node ID" : "查找节点及邻居",
        network_venn: isEn() ? "Member ID" : "查找成员及归属"
      })[result.chart_id];
      entry.setAttribute("aria-label", entry.placeholder);
      const list = document.createElement("datalist");
      list.id = "bc-focus-list";
      entry.setAttribute("list", list.id);
      entry.value = result.stats.focus || control.value;
      if (result.chart_id === "synteny_atlas") control.value = entry.value;
      for (const value of info.values) list.append(new Option(value,value));
      const apply = document.createElement("button");
      apply.className = "btn secondary small";
      apply.textContent = isEn() ? "Highlight" : "定位";
      const highlight = value => {
        if (chartOption("offset")) chartOption("offset").value = 0;
        control.value = value;
        markPreviewStale();
        renderCurrentChart();
      };
      apply.onclick = () => highlight(entry.value);
      entry.onkeydown = ev => {
        if (ev.key === "Enter" && !ev.isComposing) highlight(entry.value);
      };
      row.append(entry, list, apply);
      if (entry.value) {
        const clear = document.createElement("button");
        clear.className = "btn ghost small";
        clear.textContent = isEn() ? "Reset" : "重置";
        clear.onclick = () => highlight("");
        row.append(clear);
      }
      host.append(row);
      if (info.points?.length) {
        entry.placeholder += isEn() ? " · or click a point" : " · 或直接点选图中标记";
        bindPoints(info.points, highlight);
      }
      if (info.pager) {
        const {offset,limit,count,total} = info.pager;
        const nav = document.createElement("div");
        nav.className = "bc-follow bc-pager";
        const pageButton = (id, label, next, disabled) => {
          const button = document.createElement("button");
          button.className = "btn secondary small";
          button.id = id;
          button.textContent = label;
          button.disabled = disabled;
          button.onclick = () => {
            chartOption("offset").value = next;
            markPreviewStale();
            renderCurrentChart();
          };
          return button;
        };
        const range = document.createElement("span");
        range.textContent = (offset + 1) + "–" + (offset + count) + " / " + total +
          (isEn() ? " pairs · TSV covers this page" : " 对 · TSV 仅含当前页");
        nav.append(pageButton("bc-page-prev", isEn() ? "Previous" : "上一页", Math.max(0,offset-limit), !offset),
          range, pageButton("bc-page-next", isEn() ? "Next" : "下一页", offset+count, offset+count >= total));
        host.append(nav);
      }
    }
    if (!info.rows?.length) return;
    const details = document.createElement("details");
    const summary = document.createElement("summary");
    summary.textContent = isEn() ? "Inspect plotted data" : "查看图中数据";
    const wrap = document.createElement("div");
    wrap.className = "data-table-wrap bc-preview-wrap";
    const table = document.createElement("table");
    table.className = "data-table compact-tbl";
    const header = table.createTHead().insertRow();
    for (const field of info.columns) {
      const th = document.createElement("th");
      const translated = {"Exact sets":"精确交集", "n":"数量", "IDs · first 6":"成员示例（前 6 个）",
        "Source":"来源", "Target":"目标", "Type":"关系", "Weight":"权重", "Gene A":"基因 A", "Gene B":"基因 B",
        "Longitude":"经度","Latitude":"纬度","Group":"分组"};
      th.textContent = isEn() ? field : translated[field] || field;
      header.append(th);
    }
    const body = table.createTBody();
    for (const values of info.rows) {
      const line = body.insertRow();
      for (const val of values) line.insertCell().textContent = val;
    }
    if (info.nrows > info.rows.length) {
      summary.textContent += " · " + info.rows.length + " / " + info.nrows;
    }
    wrap.append(table);
    details.append(summary,wrap);
    host.append(details);
  }

  function examplePair(format) {
    const coordinates = ["gene\tgenome\tchr\tlength\tstart\tend\tstrand"];
    const links = [];
    for (const i of [1,2]) {
      links.push(format === "jcvi" ? "###" : (format === "mcscanx" ? "##" : "#") + " Alignment " + i + ":");
      for (let j = 1; j <= 6; j++) {
        const offset = i === 1 ? j : 7-j;
        const a = "A" + i + "g" + j, b = "C" + i + "g" + j;
        coordinates.push([a,"A","A0"+i,100000,j*14000,j*14000+960,"+"].join("\t"));
        coordinates.push([b,"C","C0"+i,110000,offset*15500,offset*15500+800,i===1?"+":"-"].join("\t"));
        links.push(format === "jcvi" ? [a,b,92].join("\t") : format === "mcscanx" ?
          [i+"- "+j+":",a,b,"1e-28"].join("\t") : [a,j,b,offset,i===1?"+":"-"].join(" "));
      }
    }
    return { links:links.join("\n"), coordinates:coordinates.join("\n") };
  }

  async function joinAnchors(example) {
    const revision = replaceDataset();
    const format = $("bc-anchor-format").value;
    const anchors = $("bc-anchor-file").files[0];
    const positions = $("bc-loci-file").files[0];
    try {
      let data;
      if (example) {
        data = examplePair(format);
      } else {
        if (!anchors || !positions) throw new Error(isEn() ? "Choose both files." : "请选择两个文件。");
        if (anchors.size + positions.size > 15*1024*1024) throw new Error("15 MB maximum.");
        const decoder = new TextDecoder("utf-8", { fatal:true });
        data = {links:decoder.decode(await anchors.arrayBuffer()), coordinates:decoder.decode(await positions.arrayBuffer())};
      }
      if (bcState.rev !== revision) return;
      const ds = await api("/api/charts/anchors", {method:"POST",body:JSON.stringify({format,...data})});
      if (bcState.rev !== revision) return;
      applyDataset(ds);
      if (example) $("bc-source-pill").textContent = format.toUpperCase() + (isEn() ? " · simulated" : " · 模拟示例");
      await renderCurrentChart();
    } catch (err) {
      if (bcState.rev === revision) {
        $("bc-canvas-status").textContent = err.message;
        toast(err.message);
      }
    }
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

  const styleDefaults = {
    theme: "default", legend_pos: "auto", legend_ncol: 0, x_label_angle: "auto",
    custom_colors: "", palette: "nature",
  };
  const styleField = key => $("bc-opt-" + key.replaceAll("_", "-"));

  function setPublicationStyle(options = {}) {
    for (const [key, value] of Object.entries(styleDefaults)) {
      styleField(key).value = options[key] ?? value;
    }
    refreshStyleFields();
  }

  function refreshStyleFields() {
    $("bc-publication").querySelectorAll("[data-bc-en]").forEach(el => {
      el.dataset.bcZh ??= el.textContent;
      el.textContent = isEn() ? el.dataset.bcEn : el.dataset.bcZh;
    });
    const theme = styleField("theme").value;
    const palette = styleField("palette");
    palette.options[0].textContent = theme === "default" ? "Nature (NPG)" : (isEn() ? "Preset colors" : "预设配色");
    styleField("legend_ncol").disabled = styleField("legend_pos").value === "none";
    const input = styleField("custom_colors");
    const raw = input.value.trim();
    const colors = raw ? raw.split(",").map(c => c.trim()) : [];
    const valid = colors.every(c => /^#(?:[0-9a-f]{3}){1,2}$/i.test(c));
    const error = isEn() ? "Use comma-separated #RGB or #RRGGBB." : "请用英文逗号分隔 #RGB 或 #RRGGBB。";
    input.setCustomValidity(valid ? "" : error);
    input.setAttribute("aria-invalid", String(!valid));
    $("bc-clear-colors").disabled = !raw;
    $("bc-color-hint").textContent = !valid ? error : (isEn()
      ? "Colors follow group order. Leave blank to use the palette."
      : "按分组顺序配色，用英文逗号分隔。留空使用下方配色方案。");
    const base = palette.value === "nature" ? bcState.catalog.theme_colors?.[theme]
      : bcState.catalog.palette_colors?.[palette.value];
    const strip = valid && colors.length ? colors : (base || []);
    $("bc-color-strip").replaceChildren(...strip.slice(0, 64).map(color => {
      const swatch = document.createElement("span");
      swatch.style.backgroundColor = color;
      swatch.title = color;
      return swatch;
    }));
    return valid;
  }

  function styleChanged() {
    if (!bcState.dataset) return void refreshStyleFields();
    markPreviewStale();
    const rev = bcState.rev;
    if (!refreshStyleFields() || bcState.dataset.warnings?.length) return;
    $("bc-canvas-status").textContent = isEn() ? "Updating style…" : "正在更新样式…";
    bcState.styleTimer = setTimeout(() => {
      if (bcState.rev === rev) renderCurrentChart();
    }, 320);
  }

  function collectOptions() {
    const opts = {
      ...Object.fromEntries(Object.keys(styleDefaults).map(key => [key, styleField(key).value.trim()])),
      legend_ncol: Number(styleField("legend_ncol").value),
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

  function showStats(res) {
    const zh = {
      anchors:"锚点",blocks:"区块",filtered:"已筛除",focus:"定位",chromosomes:"染色体",links:"连线",highlighted_loci:"突出位点",
      labels:"标注",tracks:"轨道",members:"成员",shared:"共有",exclusive:"特有",patterns:"交集组合",
      member_sets:"所属集合",duplicate_entries:"去重条目",nodes:"节点",edges:"边",profiles:"绘制行数",
      input_rows:"输入行数",measurements:"数值列",groups:"分组",row_labels:"行标签",transform:"变换",
      samples:"样品",locations:"地点",co_located_sites:"多样品地点",map:"底图",pairs:"组合",
      missing:"缺失组合",with_padj:"有校正值",significant:"达阈值",
      rows:"行数",cols:"列数",n_vars:"变量数",n_obs:"有效行",n_omitted:"不完整行",n_pairs:"有效变量对",p_adjust:"多重校正",
      n_genes:"有效检验",n_up:"上调",n_down:"下调",n_na_excluded:"缺失排除",n_underflow_p0:"P 值为零",
      n_pinned:"已突出",n_pin_missing:"指定 ID 未绘制",n_missing:"缺失 P 值",label_mode:"标记方式",n_omitted:"超出展示范围",n_clipped:"纵轴截顶",p_scale:"P 值口径"
    };
    const values = {z:"行标准化",raw:"原值",log:"log₂(x+1)",heat:"热图",bar:"柱形"};
    const entries = Object.entries(res.stats || {})
      .filter(([, v]) => v !== "" && v != null && (!Array.isArray(v) || v.length))
      .map(([k, v]) => {
        const key = isEn() ? k.replaceAll("_", " ") : zh[k] || k;
        let value = Array.isArray(v) ? v.join(" / ") : String(v);
        if(k==="p_adjust")value=v==="bh"?"BH":(isEn()?"raw P":"原始 P");
        if (!isEn() && (k === "tracks" || k === "transform"))
          value = value.split(", ").map(part=>values[part] || part).join(" → ");
        return key + " " + value;
      });
    $("bc-stats-bar").textContent = entries.join("  ·  ");
  }

  async function renderCurrentChart() {
    clearTimeout(bcState.styleTimer);
    if (bcState.dataset?.warnings?.length) return;
    if (!bcState.activeChart || !bcState.dataset) return;
    if (!styleField("custom_colors").checkValidity()) {
      $("bc-canvas-status").textContent = $("bc-color-hint").textContent;
      return;
    }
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
      const fallback=res.missing_glyphs?.length>0;
      img.src = fallback ? chartFileUrl(res.files.svg,{t:ts}) : pngSrc;
      img.style.display = "block";
      img.onclick = () => openLightbox(chartName(chartSnap), img.src, svgDl, pngDl);
      $("bc-canvas-empty").style.display = "none";

      $("bc-export-bar").style.display = "flex";
      $("bc-dl-png").href = pngDl;
      $("bc-dl-svg").href = svgDl;
      $("bc-add-story").onclick=async()=>{
        const current=()=>bcState.renderedRev===revSnap&&bcState.rev===revSnap&&bcState.lastRender===res;
        if(!current())return;
        $("bc-add-story").disabled=true;
        try{
          const svg=await Story.svgFile(res.files.svg);
          if(!current())return;
          const demo=dsSnap.source_kind==="demo"||dsSnap.source_meta?.demo===true?true:
            ["paste","upload"].includes(dsSnap.source_kind)?false:null;
          await Story.add({svg,source:"BioChart",name:chartName(chartSnap),demo,
            method:chartSnap.id+" · SHA-256 "+res.input_sha256,
            caption:""});
        }catch(e){toast(e.message);}
        finally{if(current())$("bc-add-story").disabled=false;}
      };
      $("bc-dl-pdf").href = pdfDl;
      $("bc-dl-zip").href = zipDl;
      if (res.files.table) $("bc-dl-table").href = chartFileUrl(res.files.table, {download:1});
      $("bc-btn-zoom").onclick = () => openLightbox(chartName(chartSnap), img.src, svgDl, pngDl);
      setExportsEnabled(true);

      showStats(res);
      showInspector(res);
      rememberPlot(res, chartSnap, dsSnap);
      originNote();
      $("bc-canvas-status").textContent = fallback ? (isEn()
        ?"Showing SVG. Some PNG or PDF glyphs are missing. Install matching fonts and restart, or rename the labels."
        :"已改用 SVG 预览。PNG 或 PDF 缺少部分字形，请安装相应字体后重启，或修改标签。") : t("bc_canvas_ready");
    } catch (err) {
      if (seq === bcState.renderSeq && revSnap === bcState.rev) {
        setExportsEnabled(false);
        $("bc-canvas-status").textContent = `Error: ${err.message}`;
        $("bc-inspector").hidden = true;
        $("bc-canvas-img").style.display = "none";
        $("bc-canvas-empty").style.display = "block";
        $("bc-canvas-empty").textContent = isEn() ? "Check the input and update the figure." : "请检查数据与参数，再更新图形。";
        toast(`Plot error: ${err.message}`);
      }
    } finally {
      bcState.rendering = false;
      btn.disabled = !bcState.dataset || !!bcState.dataset.warnings?.length;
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
    const loadRev = replaceDataset();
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
    if (/\.zip$/i.test(file.name)) return reopen(file);
    const prepRev = replaceDataset();
    bcState.lastUploadPayload = null;
    if (file.size > 15 * 1024 * 1024) {
      return toast("File exceeds 15 MB safety limit.");
    }
    const chartSnap = bcState.activeChart;
    const b64 = await new Promise((resolve, reject) => {
      const reader = new FileReader();
      reader.onload = () => {
        const res = String(reader.result || "");
        const comma = res.indexOf(",");
        resolve(comma >= 0 ? res.slice(comma + 1) : res);
      };
      reader.onerror = () => resolve(null);
      reader.readAsDataURL(file);
    });
    if (prepRev !== bcState.rev || bcState.activeChart?.id !== chartSnap.id) return;
    if (b64 === null) return toast(isEn() ? "Cannot read file." : "文件读取失败。");
    bcState.lastUploadPayload = { filename: file.name, content_b64: b64 };
    $("bc-sheet-row").style.display = "none";
    $("bc-sheet-select").innerHTML = "";
    await parseStoredUpload(null, true);
  }

  async function parseStoredUpload(sheetOverride = null, freshUpload = false) {
    if (!bcState.lastUploadPayload || !bcState.activeChart) return;
    const chartSnap = bcState.activeChart;
    const loadRev = replaceDataset();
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
    const loadRev = replaceDataset();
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
    const loadRev = replaceDataset();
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
    if (!await openChartWorkbench(chartId, false)) return;
    switchInputTab("job");
    if ($("bc-job-select")) {
      $("bc-job-select").value = jobId;
      syncArtifactDropdown();
      $("bc-artifact-select").value = artifactName;
    }
    await handleImportJobArtifact(jobId, artifactName);
  }

  // Session history links to registered renders, never to user-supplied file paths.
  function rememberPlot(res, spec, ds) {
    bcState.recent.unshift({
      id:res.render_id, chart:spec.id, file:ds.filename, image:res.files.png,
      stamp:new Date().toTimeString().slice(0,8), label:$("bc-opt-title").value.trim(),
    });
    bcState.recent.length = Math.min(bcState.recent.length, 6);
  }

  function listRecent() {
    const box = $("bc-recent-items");
    box.replaceChildren();
    $("bc-recents").hidden = !bcState.recent.length;
    if (!bcState.recent.length) return;
    for (const entry of bcState.recent) {
      const btn = document.createElement("button");
      const name = chartName(bcState.catalog.charts.find(c => c.id === entry.chart));
      btn.className = "bc-snapshot";
      btn.title = entry.file;
      const img = document.createElement("img");
      img.alt = "";
      img.loading = "lazy";
      img.src = chartFileUrl(entry.image);
      img.onerror = () => { img.hidden = true; };
      const txt = document.createElement("span");
      txt.textContent = entry.label || name;
      const tag = document.createElement("small");
      tag.textContent = entry.stamp + " · " + (entry.label ? name : entry.file);
      btn.append(img, txt, tag);
      btn.onclick = () => reopen(null, entry.id);
      box.append(btn);
    }
    const clear = document.createElement("button");
    clear.className = "btn ghost small";
    clear.textContent = isEn() ? "Clear list" : "清空列表";
    clear.onclick = () => { bcState.recent = []; listRecent(); };
    box.append(clear);
  }

  function originNote() {
    const info = bcState.restored;
    if (!info) return;
    const box = $("bc-reopen-note");
    box.hidden = false;
    box.classList.remove("attention");
    const add = (zh,en) => isEn() ? en : zh;
    const prefix = bcState.dataset?.source_meta?.demo ? add("模拟数据 · ", "Simulated · ") : "";
    if (!info.original) {
      const tag = bcState.dataset?.source_meta?.tag;
      const scope = bcState.dataset?.source_meta?.common;
      box.textContent = prefix + (bcState.activeChart.id === "volcano_plot"
        ? add("来自基因证据 · 分析 "+tag+"。黑边圈出指定基因，颜色仍按阈值判定。","From Gene evidence · fit "+tag+". Outlines highlight pinned IDs. Colour shows the cutoff-based call.")
        : bcState.activeChart.id === "radial_heatmap"
        ? add("来自基因证据。已按方差选行，原变换已应用。工坊默认按行标准化。", "From Gene evidence. Variance selection and the input transform are already applied. Row z scores are shown by default.")
        : scope ? add("来自基因证据 · 仅共同受检基因中的达标成员。","From Gene evidence · calls among jointly tested genes only.")
        : add("来自基因证据 · 各表所有达标成员。", "From Gene evidence · all qualifying calls per fit."));
      const back = document.createElement("button");
      back.className = "btn ghost small";
      back.textContent = add("返回基因证据","Back to evidence");
      back.onclick = () => switchView("evidence");
      box.append(" ",back);
      return;
    }
    const {version,input_sha256,plot_data_sha256} = info.original;
    let text = add("已核对原输入，沿用归档参数，使用当前程序重绘。","Saved input verified. Rendering the saved settings with this installation.");
    const res = bcState.lastRender;
    if (info.edited) {
      text = add("已编辑。更新图形后可另存新副本，原包保持不变。","Edited. Render and save a new copy. The original ZIP remains unchanged.");
    } else if (res) {
      const same = input_sha256 === res.input_sha256 && (!plot_data_sha256 || plot_data_sha256 === res.plot_data_sha256);
      box.classList.toggle("attention", !same);
      text = same ? (plot_data_sha256
        ? add("已重绘，输入与图中数据的 SHA-256 均与原包一致。","Re-rendered. Input and plotted table SHA-256 match the saved ZIP.")
        : add("已重绘，输入 SHA-256 一致。原包未提供图中数据摘要。","Re-rendered. Input SHA-256 matches. The original has no plotted table digest."))
        : add("本次重绘的输入或图中数据与原包不同，请核对映射、参数与版本。","Input or plotted data differ from the original. Review mappings, settings and versions.");
      const delta = res.derived_comparison;
      if (!same && input_sha256 === res.input_sha256 && delta) {
        const field = delta.column === "neg_log10_display" ? add("火山图纵坐标","volcano Y") : add("热图变换值","transformed heatmap");
        const count = Number(delta.cells).toLocaleString("en-US");
        const gap = Number(delta.max_abs).toExponential(2);
        text = add(
          "输入 SHA-256 一致，图中表摘要不同。仅 "+count+" 个"+field+"有差异，最大绝对差 "+gap+"。其余字段一致。请保留原包。",
          "Input SHA-256 matches. Plot table SHA-256 differs only in "+count+" "+field+" values (max absolute difference "+gap+"). Other fields match. Keep the original ZIP."
        );
      }
    }
    box.textContent = prefix + "PhytoFlow " + version + " · " + text;
  }

  async function openResearch(id, rows, options = {}, demo = false) {
    const field = x => /["\t\r\n]/.test(String(x)) ? '"' + String(x).replaceAll('"','""') + '"' : String(x);
    const body = rows.map(r => r.map(field).join("\t")).join("\n");
    const ds = await api("/api/charts/parse", {method:"POST",body:JSON.stringify({
      chart_id:id,filename:(demo?"Synthetic_":"Research_")+id+".tsv",
      content_text:body,encoding:"utf-8",source_kind:demo?"demo":"upload",wgcna:options.wgcna===true
    })});
    switchStudioTab("gallery");
    switchView("studio");
    if (!await openChartWorkbench(id,false)) return;
    applyDataset(ds);
    const mapping = id==="cluster_heatmap"
      ? {row_id:rows[0][0],values:rows[0].slice(1)}
      : Object.fromEntries(rows[0].map(k=>[k,k]));
    buildColumnMapper(bcState.activeChart, ds, mapping);
    buildChartOptionsForm(bcState.activeChart, options);
    setPublicationStyle(options);
    if(id==="cluster_heatmap"){
      $("bc-opt-width").value=String(Math.min(16,Math.max(8.4,Math.ceil((rows[0].length-1)*.2+4))));
      $("bc-opt-height").value=String(Math.min(12,Math.max(5.2,Math.ceil((rows.length-1)*.24+3))));
    }
    for (const key of ["title","xlabel","ylabel"]) $("bc-opt-"+key).value =
      key==="title" && demo ? (isEn()?"Synthetic · ":"合成示例 · ")+(options[key]||id) : options[key]||"";
    switchInputTab("upload");
    await renderCurrentChart();
  }

  async function openPrepared(spec) {
    if (!await openChartWorkbench(spec.chart_id, false)) return;
    applyDataset(spec.dataset);
    buildColumnMapper(bcState.activeChart, spec.dataset, spec.mapping);
    buildChartOptionsForm(bcState.activeChart, spec.options);
    setPublicationStyle(spec.options);
    for (const [key,id] of Object.entries({dpi:"dpi",title:"title",xlabel:"xlabel",ylabel:"ylabel",width:"width",height:"height",font_size:"fontsize"})) {
      const el = $("bc-opt-"+id);
      if (spec.options[key] == null) continue;
      if (key === "dpi" && ![...el.options].some(o => o.value === String(spec.options.dpi))) {
        const opt = new Option(spec.options.dpi+" DPI", String(spec.options.dpi));
        opt.dataset.custom = "1";
        el.add(opt);
      }
      el.value = spec.options[key];
    }
    switchInputTab("upload");
    bcState.restored = {original:spec.original, edited:false};
    originNote();
    await renderCurrentChart();
  }

  async function reopen(file, id) {
    const key = ++bcState.opening;
    const rev = bcState.rev;
    const gallery = $("bc-gallery-screen").style.display !== "none";
    const box = $(gallery ? "bc-zip-message" : "bc-reopen-note");
    box.hidden = false;
    box.textContent = isEn() ? "Checking saved data and settings…" : "正在核对数据与绘图参数…";
    box.classList.remove("attention");
    try {
      if (file && file.size > 48*1024*1024) throw new Error(isEn() ? "ZIP exceeds 48 MiB." : "ZIP 超过 48 MiB。");
      const payload = await api("/api/charts/reopen" + (id ? "/"+encodeURIComponent(id) : ""), {
        method:"POST", headers:{"Content-Type":"application/octet-stream"}, body:file || undefined
      });
      if (key !== bcState.opening || rev !== bcState.rev) return;
      await openPrepared(payload);
    } catch (err) {
      if (key !== bcState.opening) return;
      box.textContent = (isEn() ? "Could not open the chart. " : "无法回开图稿。") + err.message;
      box.classList.add("attention");
    }
  }

  /* ---------------- EVENT BINDINGS ---------------- */

  function bindWorkbenchEvents() {
    $("bc-open-zip").onclick = () => $("bc-zip-input").click();
    $("bc-zip-input").onchange = e => {
      const file = e.target.files?.[0];
      e.target.value = "";
      if (file) reopen(file);
    };
    const gallery = $("bc-gallery-screen");
    gallery.addEventListener("dragover", e => {
      if (e.dataTransfer?.types.includes("Files")) e.preventDefault();
    });
    gallery.addEventListener("drop", e => {
      e.preventDefault();
      const file=e.dataTransfer?.files?.[0];
      if (file && /\.zip$/i.test(file.name)) reopen(file);
      else toast(isEn() ? "Choose a chart before importing a table." : "要导入表格，请先选择图表。");
    });
    for (const fmt of ["png", "svg", "pdf", "zip", "table"]) {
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
    $("bc-join").onclick = () => joinAnchors(false);
    $("bc-anchor-example").onclick = () => joinAnchors(true);
    for (const id of ["bc-anchor-file", "bc-loci-file", "bc-anchor-format"]) {
      $(id).addEventListener("change", replaceDataset);
    }
    $("bc-paste-area").addEventListener("input", replaceDataset);
    $("bc-artifact-select").addEventListener("change", replaceDataset);
    $("bc-job-select").addEventListener("change", replaceDataset);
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
    Object.keys(styleDefaults).forEach(key => {
      styleField(key).addEventListener(key === "custom_colors" ? "input" : "change", styleChanged);
    });
    $("bc-reset-style").onclick = () => {
      setPublicationStyle();
      styleChanged();
    };
    $("bc-clear-colors").onclick = () => {
      styleField("custom_colors").value = "";
      styleChanged();
    };
    ["bc-opt-dpi", "bc-opt-title", "bc-opt-xlabel", "bc-opt-ylabel", "bc-opt-width", "bc-opt-height", "bc-opt-fontsize"].forEach((id) => {
      const el = $(id);
      if (!el) return;
      el.addEventListener(el.tagName === "INPUT" ? "input" : "change", markPreviewStale);
    });
  }

  function onLangChange() {
    if (!bcState.catalog) return;
    listRecent();
    originNote();
    renderGalleryControls();
    renderGalleryGrid();
    if (bcState.activeChart) {
      refreshStyleFields();
      if (bcState.renderedRev === bcState.rev) $("bc-canvas-status").textContent = t("bc_canvas_ready");
      const prevMap = bcState.dataset ? collectMapping() : null;
      const prevOpts = collectOptions();
      updateWorkbenchHeader();
      if (bcState.dataset) buildColumnMapper(bcState.activeChart, bcState.dataset, prevMap);
      buildChartOptionsForm(bcState.activeChart, prevOpts);
      if (bcState.renderedRev === bcState.rev && bcState.lastRender) {
        showStats(bcState.lastRender);
        showInspector(bcState.lastRender);
      }
    }
  }

  window.BioCharts = {
    reopen,
    canLeave: () => !bcState.dataset || $("bc-workbench-screen").style.display !== "block" ||
      confirm(state.lang==="zh"?"用新图表示例替换绘图工坊中的当前草稿？":"Replace the open chart draft with a new demo?"),
    openResearch,
    ensureInitialized,
    openPrepared,
    openChartWorkbench,
    openWithJobArtifact,
    onLangChange,
  };
})();
