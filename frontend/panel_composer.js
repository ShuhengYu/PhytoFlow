/* One session, two immutable server previews. Raw uploads never enter the DOM. */
window.PanelComposer = (() => {
  "use strict";
  const L = (zh, en) => state.lang === "en" ? en : zh;
  const localized = value => {
    const parts = String(value || "").split(" / ");
    return parts.length === 2 ? L(parts[0], parts[1]) : parts.join(" / ");
  };
  const url = "/api/panel-composer/";
  const mb = 1024 ** 2;
  const clone = value => JSON.parse(JSON.stringify(value));
  const id = name => document.getElementById("pc-" + name);
  const fmt = n => Number(n).toLocaleString(state.lang === "en" ? "en" : "zh-CN", {maximumFractionDigits: 2});
  const letter = i => String.fromCharCode(65 + i);
  const sorted = () => [...layout.panels].sort((a, b) => index(a) - index(b));
  const index = p => p.row * layout.grid.cols + p.col;
  const cells = () => layout.grid.rows * layout.grid.cols;
  const cell = i => layout.panels.find(p => index(p) === i);
  const where = i => ({row: Math.floor(i / layout.grid.cols), col: i % layout.grid.cols});
  const selected = () => cell(active);
  const initial = () => ({
    format: "phytoflow.composer/1", revision: 0,
    page: {preset: "double", width_mm: 180, height_mm: 140, max_height_mm: 230},
    grid: {rows: 2, cols: 2, row_weights: [1,1], col_weights: [1,1], margins_mm: [4,4,4,4], gap_x_mm: 3, gap_y_mm: 3},
    labels: {font_family: "Arial", weight: "bold", size_pt: 8, band_mm: 5, align: "left"}, panels: []
  });
  const shelf = new Map();
  const undo = [];
  const checked = new Set();
  let layout = initial(), dialog, presets, loading, active = 0, serial = 0, sequence = 0, dragging;
  let current = null, historical = null, comparison = null, tab = "grid", fit = true, busy = false;
  let pending = null;
  let dpi = 300, consent = false, message = "", failed = false;

  function fileUrl(path, download = false) {
    if (!/^\/api\/charts\/file\/(?:pv_[a-f0-9]{24}\/svg|ev_[a-f0-9]{24}\/(?:png|pdf|svg|zip))$/.test(path)) {
      throw Error(L("文件标识无效。", "Invalid file identifier."));
    }
    const query = new URLSearchParams();
    if (FILE_TOKEN) query.set("token", FILE_TOKEN);
    if (download) query.set("download", "1");
    return path + (query.toString() ? "?" + query : "");
  }

  async function request(action, data, type = "application/json", method = "POST") {
    const headers = {"Content-Type": type};
    if (API_TOKEN) headers["X-PhytoFlow-Token"] = API_TOKEN;
    const body = data === undefined ? undefined : type === "application/json" ? JSON.stringify(data) : data;
    const controller = method === "POST" ? new AbortController() : null;
    if (controller) pending = controller;
    refreshActions();
    let res, result;
    try {
      res = await fetch(url + action, {method, body, headers, signal: controller?.signal,
        cache: "no-store", referrerPolicy: "no-referrer"});
      if (res.status === 204) return;
      result = await res.json().catch(err => {
        if (err.name === "AbortError") throw err;
        return {};
      });
    } finally {
      if (controller && pending === controller) pending = null;
      refreshActions();
    }
    if (!res.ok) {
      const d = result.detail || {};
      const detail = typeof d === "string" ? d :
        [d.field, localized(d.reason), localized(d.repair)].filter(Boolean).join(" · ");
      const err = Error(detail || "HTTP " + res.status);
      err.panel = d.panel_id;
      err.status = res.status;
      err.code = d.code;
      err.field = d.field;
      throw err;
    }
    return result;
  }

  function note(text = "", error = false) {
    message = text;
    failed = error;
    if (!dialog) return;
    const box = id("message");
    if (!box) return;
    box.textContent = message;
    box.classList.toggle("pc-error", failed);
  }

  async function run(label, operation) {
    if (busy) return;
    busy = true;
    const key = ++sequence;
    const revision = layout.revision;
    const fresh = () => key === sequence && layout.revision === revision;
    note(label);
    refreshActions();
    try {
      return await operation(fresh);
    } catch (err) {
      if (!fresh()) return;
      if (err.name === "AbortError") {
        note(L("已请求取消。正在运行的单图将在当前步骤结束后停止。", "Cancellation requested. A running chart can finish its current step."));
        return;
      }
      if (err.panel) focusPanel(err.panel);
      if (err.code === "stale" || (err.status === 404 && ["preview_id","source_id"].includes(err.field))) {
        invalidate();
        updateWorkspace();
      }
      note(err.message, true);
      if (!dialog?.open) toast(err.message);
    } finally {
      busy = false;
      refreshActions();
    }
  }

  function invalidate() {
    sequence++;
    current = null;
    comparison = null;
    historical = null;
    tab = "grid";
    checked.clear();
    consent = false;
  }

  function remember() {
    undo.push({layout: clone(layout), active});
    if (undo.length > 40) undo.shift();
  }

  function edit(change, hint, full = true) {
    if (busy) return;
    remember();
    change();
    layout.revision++;
    invalidate();
    note(hint || L("布局已更新，请重新预览。", "Layout changed. Preview again."));
    full ? draw() : updateWorkspace();
  }

  function undoEdit() {
    if (busy || !undo.length) return;
    const previous = undo.pop();
    const revision = layout.revision + 1;
    layout = previous.layout;
    layout.revision = revision;
    active = previous.active;
    invalidate();
    note(L("已撤销上次编辑，请重新预览。", "Last edit undone. Preview again."));
    draw();
  }

  function sourceName(source) {
    return source.chart_id || L("静态矢量图", "Static SVG");
  }

  function titleFor(panel) {
    const src = shelf.get(panel.source_id);
    return sourceName(src) + " · " + src.clean_sha256.slice(0,7);
  }

  function firstFree() {
    return Array.from({length: cells()}, (_, i) => i).find(i => !cell(i));
  }

  function put(source, pos) {
    const existing = cell(pos);
    if (existing) existing.source_id = source.source_id;
    else layout.panels.push({...where(pos), source_id: source.source_id, panel_id: "panel" + (++serial)});
    active = pos;
  }

  function attach(source) {
    shelf.set(source.source_id, source);
    const pos = firstFree();
    if (pos === undefined) {
      note(L("网格已满。新材料在来源栏，可增大网格或替换选中面板。", "Grid full. The new source is on the shelf. Enlarge the grid or replace a panel."));
    } else {
      remember();
      put(source, pos);
      layout.revision++;
      invalidate();
      note(L("来源已加入。关闭拼图后可继续绘制并加入其他单图。", "Source added. Close the composer to render and add another chart."));
    }
    draw();
  }

  async function release(key) {
    if (layout.panels.some(p => p.source_id === key)) return;
    await run(L("正在释放快照…", "Releasing snapshot…"), async fresh => {
      await request("sources/" + encodeURIComponent(key), undefined, "application/json", "DELETE");
      if (!fresh()) return;
      shelf.delete(key);
      undo.length = 0;
      layout.revision++;
      invalidate();
      note(L("已释放未使用的来源。", "Unused source released."));
      draw();
    });
  }

  function reorder(a, b, keyboard = false) {
    const moved = cell(a), other = cell(b);
    if (!moved || a === b || b < 0 || b >= cells()) return;
    edit(() => {
      Object.assign(moved, where(b));
      if (other) Object.assign(other, where(a));
      active = b;
    }, L("已按行重排角标，请核对标题和图例引用。", "Letters reordered. Check references in titles and legends."));
    if (keyboard) id("grid")?.querySelector('[data-cell="' + b + '"]')?.focus();
  }

  function changeGrid(key, count) {
    if (layout.panels.some(p => (key === "rows" ? p.row : p.col) >= count)) {
      note(L("请先移走或清空将被删去的格子。", "Move or clear occupied cells before reducing the grid."), true);
      draw();
      return;
    }
    edit(() => {
      const weights = layout.grid[key === "rows" ? "row_weights" : "col_weights"];
      while (weights.length < count) weights.push(1);
      weights.length = count;
      layout.grid[key] = count;
      active = Math.min(active, cells()-1);
    });
  }

  function focusPanel(key) {
    const panel = layout.panels.find(p => p.panel_id === key);
    if (!panel) return;
    active = index(panel);
    tab = "grid";
    updateStage();
    id("grid")?.querySelector('[data-cell="' + active + '"]')?.focus();
  }

  function acceptPreview(value) {
    current = value;
    checked.clear();
    consent = false;
    tab = "preview";
  }

  const binding = () => ({preview_id: current.preview_id, revision: current.revision, recipe_sha256: current.recipe_sha256});
  const live = () => current && current.revision === layout.revision;
  const warnings = () => current?.audit.filter(row => row.severity === "warning") || [];

  async function preview() {
    await run(L("正在检查图元、字体和物理尺寸…", "Checking vectors, fonts and physical size…"), async fresh => {
      const result = await request("preview", layout);
      if (!fresh() || result.revision !== layout.revision) return;
      historical = comparison = null;
      acceptPreview(result);
      note(L("预览已锁定。请核对警告后导出。", "Preview locked. Review the warnings before export."));
      updateWorkspace();
    });
  }

  async function upload(file, asZip) {
    if (!file) return;
    const size = asZip ? 64 : 10;
    if (file.size > size*mb) return note(L("超过大小限制 ", "Size limit exceeded ") + size + " MiB", true);
    await run(L("正在验证文件…", "Validating file…"), async fresh => {
      const result = await request(asZip ? "reopen" : "sources/svg", file, asZip ? "application/zip" : "image/svg+xml");
      if (!fresh()) {
        const created = asZip ? result.sources : [result];
        for (const src of created) await request("sources/" + src.source_id, undefined, "application/json", "DELETE");
        return;
      }
      if (!asZip) return attach(result);
      remember();
      result.sources.forEach(s => shelf.set(s.source_id, s));
      layout = result.layout;
      active = 0;
      historical = null;
      comparison = result;
      acceptPreview(result.preview);
      note(L("已重建配方。原始审核仅作历史记录，请重新核对。", "Recipe rebuilt. Review the new audit independently."));
      draw();
    });
  }

  async function replay(mode) {
    if (!live()) return;
    await run(L("正在复核来源并生成对照版本…", "Verifying sources and building a comparison…"), async fresh => {
      const result = await request("replay", {...binding(), mode});
      if (!fresh()) return;
      historical = {layout: clone(layout), preview: current};
      result.sources.forEach(s => shelf.set(s.source_id, s));
      comparison = result;
      layout = result.layout;
      acceptPreview(result.preview);
      note(mode === "compose" ? L("已用净化源重组。", "Recomposed from cleaned sources.") :
        L("单图重画完成，未重新计算上游统计检验。", "Charts redrawn. Upstream tests were not rerun."));
      draw();
    });
  }

  function swapVersions() {
    if (!historical || busy) return;
    const old = historical;
    historical = {layout: clone(layout), preview: current};
    layout = old.layout;
    acceptPreview(old.preview);
    note(L("已切换到所选版本，请重新确认警告。", "Selected version restored. Confirm its warnings again."));
    draw();
  }

  async function save(fmt) {
    if (!live() || !current.exportable[fmt].available || warnings().some(w => !checked.has(w.warning_id))) return;
    if (fmt === "zip" && current.tables.length && !consent) return;
    await run(L("正在生成并复检成品…", "Writing and verifying the file…"), async fresh => {
      const payload = {...binding(), format: fmt, acknowledged: [...checked]};
      if (fmt === "png") payload.dpi = dpi;
      if (fmt === "zip" && current.tables.length) payload.include_inputs = consent;
      let result;
      try { result = await request("export", payload); }
      catch (err) {
        if (fresh() && err.status === 409 && ["unavailable","verification","pdf_verification","png_verification"].includes(err.code)) {
          current.exportable[fmt] = {available:false, reasons:[{reason:err.message}]};
          updateAudit();
        }
        throw err;
      }
      if (!fresh() || result.recipe_sha256 !== current.recipe_sha256) return;
      const api = window.pywebview?.api;
      if (api?.save_chart) {
        const saved = await api.save_chart(result.render_id, fmt);
        if (!saved) return note(L("已取消另存。", "Save cancelled."));
      } else {
        const a = document.createElement("a");
        a.href = fileUrl(result.file, true);
        a.download = result.name;
        a.referrerPolicy = "no-referrer";
        dialog.appendChild(a);
        a.click();
        a.remove();
      }
      note(result.name + " · " + fmtSize(result.bytes) + " · SHA-256 " + result.sha256);
    });
  }

  const fmtSize = n => n < 1024 ? n + " B" : n < mb ? fmt(n / 1024) + " KiB" : fmt(n / mb) + " MiB";
  const button = (action, text, disabled = false, style = "") =>
    '<button type="button" class="pc-btn ' + style + '" data-act="' + action + '" ' + (disabled ? "disabled" : "") + ">" + esc(text) + "</button>";
  const num = (field, title, v, min, max, step = .01) =>
    '<label class="pc-field">' + esc(title) + '<input type="number" data-field="' + field + '" value="' +
    esc(v ?? "") + '" min="' + min + '" max="' + max + '" step="' + step + '"></label>';
  const choice = (key, title, v, pairs) => '<label class="pc-field">' + esc(title) + '<select data-choice="' + key + '">' +
    pairs.map(([k, name]) => '<option value="' + esc(k) + '" ' + (v === k ? "selected" : "") + ">" + esc(name) + "</option>").join("") + "</select></label>";
  const group = content => '<div class="pc-group">' + content + "</div>";

  function controls() {
    const p = layout.page, g = layout.grid, l = layout.labels, setting = presets.page[p.preset];
    const gridOptions = [1,2,3,4].map(i => [i,i]);
    return '<section id="pc-layout"><h3>' + L("成品尺寸", "Page size") + ' <small>mm</small></h3>' +
      '<div class="pc-tools">' + button("to-sources",L("↑ 返回来源","↑ Sources")) + "</div>" +
      choice("preset", L("栏宽预设", "Column preset"), p.preset, [
        ["single", L("单栏", "Single column")], ["double", L("双栏", "Double column")], ["custom", L("自定义", "Custom")]]) +
      '<div class="pc-tools">' + setting.widths.map(w => button("width-" + w, w + " mm", false, p.width_mm === w ? "pc-mark" : "")).join("") + "</div>" +
      group(num("page.width_mm", L("宽度", "Width"), p.width_mm, ...setting.width) +
        num("page.height_mm", L("高度", "Height"), p.height_mm, 35, p.max_height_mm) +
        num("page.max_height_mm", L("高度上限", "Max height"), p.max_height_mm, 35, setting.max_height)) +
      '<small>' + L("投稿前请核对目标期刊的实际要求。", "Check the target journal’s specifications before submission.") + "</small></section>" +
      '<section><h3>' + L("网格与留白", "Grid and spacing") + "</h3>" +
      group(choice("rows", L("行数", "Rows"), g.rows, gridOptions) + choice("cols", L("列数", "Columns"), g.cols, gridOptions)) +
      group(g.row_weights.map((n,i) => num("grid.row_weights." + i, L("行权重 ", "Row weight ") + (i+1), n, .1, 100, "any")).join("")) +
      group(g.col_weights.map((n,i) => num("grid.col_weights." + i, L("列权重 ", "Col. weight ") + (i+1), n, .1, 100, "any")).join("")) +
      group(num("grid.gap_x_mm", L("列距", "Col. gap"), g.gap_x_mm, 0, 20) +
        num("grid.gap_y_mm", L("行距", "Row gap"), g.gap_y_mm, 0, 20)) +
      '<small>' + L("页边距", "Margins") + " · mm</small>" +
      group(g.margins_mm.map((n,i) => num("grid.margins_mm." + i,
        [L("上","Top"), L("右","Right"), L("下","Bottom"), L("左","Left")][i], n, 0, 40)).join("")) + "</section>" +
      '<section><h3>' + L("面板角标", "Panel lettering") + "</h3>" +
      choice("font_family", L("粗体字族", "Bold family"), l.font_family, presets.publication.fonts.map(f => [f,f])) +
      group(num("labels.size_pt", L("字号", "Size") + " · pt", l.size_pt, 6, 14) +
        num("labels.band_mm", L("预留", "Band") + " · mm", l.band_mm, 1, 15)) +
      choice("align", L("水平对齐", "Alignment"), l.align, [["left",L("左","Left")],["center",L("居中","Centre")],["right",L("右","Right")]]) +
      '<small>' + L("按实际字形自动增加预留，角标不覆盖图形。", "The band expands to fit the measured glyphs.") + "</small></section>";
  }

  function library() {
    return '<section class="pc-library"><h3>' + L("本会话来源", "Session sources") + ' <small>' + shelf.size + "/24</small></h3>" +
      '<div class="pc-tools">' + button("import", L("导入 SVG", "Import SVG")) + button("reopen", L("重开配方 ZIP", "Reopen ZIP")) + "</div>" +
      '<div class="pc-tools">' + button("to-layout", L("↓ 尺寸、网格与角标", "↓ Page, grid and letters")) + "</div>" +
      '<input id="pc-import-file" type="file" accept=".svg,image/svg+xml" hidden>' +
      '<input id="pc-zip-file" type="file" accept=".zip,application/zip" hidden>' +
      '<p>' + L("在单图工坊点“加入拼图”，或导入纯矢量 SVG。静态来源只能重组。", "Add from a rendered BioChart or import a vector SVG. Static sources can only be composed.") + "</p>" +
      [...shelf].map(([key, src]) => {
        const occupied = layout.panels.some(p => p.source_id === key);
        const activeSource = selected()?.source_id === key;
        const replace = !!selected();
        const tag = src.demo ? L("演示", "Demo") : src.imported ? L("已导入", "Imported") : "";
        const caption = occupied && !replace ? L("复制到选中格", "Copy to cell") : replace ? L("替换选中图", "Replace") : L("放入选中格", "Place");
        return '<article data-source="' + key + '" class="' + (activeSource ? "pc-highlight" : "") + '">' +
          '<strong>' + esc(sourceName(src)) + '</strong> <small>' + esc(tag) + '</small><br><code>' +
          esc(src.clean_sha256.slice(0,9)) + " · " + fmt(src.view_box[2]) + " × " + fmt(src.view_box[3]) + "</code>" +
          src.warnings.map(w => '<p class="pc-source-warn">' + esc(localized(w)) + '</p>').join("") +
          '<div class="pc-tools">' + button("place", caption, activeSource) + button("release", L("释放", "Release"), occupied) + "</div></article>";
      }).join("") + "</section>";
  }

  function gridMarkup() {
    const ordered = sorted();
    return '<div class="pc-canvas"><div class="pc-wire" id="pc-grid" role="group" aria-label="' + L("面板网格","Panel grid") + '">' +
      Array.from({length:cells()}, (_,i) => {
        const item = cell(i);
        const caption = item ? titleFor(item) : L("空格", "Empty");
        return '<button type="button" data-cell="' + i + '" draggable="' + !!item + '" aria-pressed="' + (i === active) +
          '" class="pc-cell' + (item ? " pc-filled" : "") + '" title="' + esc(caption) + '">' +
          '<b>' + (item ? letter(ordered.indexOf(item)) : "+") + "</b><span>" + esc(caption) + "</span></button>";
      }).join("") + "</div></div>";
  }
  function updateStage() {
    const p = layout.page, g = layout.grid, has = live();
    const showImage = has && tab === "preview";
    id("stage").innerHTML =
      '<div class="pc-bar"><div class="pc-tools">' +
      button("grid", L("排版", "Arrange"), false, showImage ? "" : "pc-mark") +
      button("show", L("服务端预览","Server preview"), !has, showImage ? "pc-mark" : "") +
      (showImage ? button("fit", fit ? "100%" : L("适合窗口","Fit page")) : "") +
      '</div><strong>' + fmt(p.width_mm) + " × " + fmt(p.height_mm) + " mm</strong></div>" +
      (showImage ? '<div class="pc-canvas pc-image ' + (fit ? "pc-fit" : "") + '"><img id="pc-image" referrerpolicy="no-referrer" alt="' +
        L("净化后的拼图预览", "Sanitized panel preview") + '"></div>' : gridMarkup()) +
      '<div class="pc-stage-footer">' + (showImage ?
       '<small>' + L("页面实际用户单位为 pt，屏幕缩放不影响成品尺寸。", "The page uses points. Screen zoom does not affect output size.") + "</small>" :
       '<div class="pc-tools">' + button("copy", L("复制面板", "Duplicate"), !selected() || firstFree() === undefined) +
         button("clear", L("清空选中格","Clear cell"), !selected()) +
         '<small>' + L("拖放或 Alt + 方向键移位。Delete 清空。线框仅示意。", "Drag or use Alt + arrows to move. Delete clears a cell. Wireframe only.") + "</small></div>") +
      '<div class="pc-bar"><small>' + layout.panels.length + L(" 个面板"," panels") + " · " + L("修订 ","Revision ") + layout.revision +
      '</small>' + button("preview", L("生成并核对预览","Build preview"), layout.panels.length < 2, "pc-primary") + "</div></div>";
    if (showImage) {
      const image = id("image");
      const expected = current.preview_id;
      image.style.width = current.geometry.css_pixels[0] + "px";
      image.style.height = current.geometry.css_pixels[1] + "px";
      image.onerror = () => {
        if (current?.preview_id !== expected || image !== id("image")) return;
        invalidate();
        note(L("预览已过期，请重新生成。","Preview expired. Build a new preview."), true);
        updateWorkspace();
      };
      image.src = fileUrl(current.preview_file);
    } else {
      const grid = id("grid");
      const ratio = p.width_mm/p.height_mm;
      grid.style.aspectRatio = Number.isFinite(ratio) && ratio > 0 ? ratio : 1;
      const weights = values => values.map(v => (v > 0 && v <= 100 ? v : 1) + "fr").join(" ");
      grid.style.gridTemplateColumns = weights(g.col_weights);
      grid.style.gridTemplateRows = weights(g.row_weights);
      grid.style.columnGap = Math.max(0, Math.min(20, g.gap_x_mm)) + "px";
      grid.style.rowGap = Math.max(0, Math.min(20, g.gap_y_mm)) + "px";
    }
    dialog.querySelectorAll("[data-source]").forEach(el => {
      const same = selected()?.source_id === el.dataset.source;
      const occupied = layout.panels.some(p => p.source_id === el.dataset.source);
      el.classList.toggle("pc-highlight", same);
      const place = el.querySelector('[data-act="place"]');
      place.disabled = same;
      place.textContent = selected() ? L("替换选中图","Replace") : occupied ? L("复制到选中格","Copy to cell") : L("放入选中格","Place");
    });
  }

  function panelLink(key) {
    const i = sorted().findIndex(p => p.panel_id === key);
    return i < 0 ? "" : '<button type="button" class="pc-locate" data-locate="' + esc(key) + '">' + letter(i) + "</button>";
  }
  function diffMarkup() {
    if (!comparison) return "";
    const d = comparison.differences;
    const status = [
      [L("字体","Fonts"), d.fonts_changed], [L("几何","Geometry"), d.geometry_changed], [L("文字","Text"), d.text_changed],
      [L("环境","Environment"), d.versions_changed]
    ].filter(([, value]) => value !== undefined).map(([k,v]) => k + " " + (v ? L("有变化","changed") : L("一致","same")));
    const execution = {static_only:L("静态保留","Static retained"), composed:L("已重组","Composed"), rerendered:L("已重画","Redrawn")};
    const executionNote = item => {
      const changes = [[L("数据","Data"),item.data_changed], [L("字体","Fonts"),item.fonts_changed],
        [L("几何","Geometry"),item.geometry_changed], [L("文字","Text"),item.text_changed],
        [L("图元","Artwork"),item.artwork_changed]].filter(([,v]) => v).map(([k]) => k);
      return '<p>' + panelLink(item.panel_id) + " " + esc(execution[item.status]) + " · " +
        (changes.length ? L("有变化的项目 ","Changed fields ") + changes.join(" / ") : L("未见差异","No change")) + "</p>" +
        (item.plot_data_sha256 ? '<details><summary>' + L("派生表摘要","Derived SHA-256") +
          '</summary><code>' + esc(item.plot_data_sha256) + "</code></details>" : "");
    };
    return '<section><h3>' + L("回放对照","Comparison") + "</h3><p>" + status.join(" · ") + "</p>" +
      (d.saved_versions ? '<details><summary>' + L("环境版本","Version details") + "</summary>" +
        Object.keys(d.saved_versions).map(k => '<p>' + esc(k) + " · " + esc(d.saved_versions[k]) + " → " +
          esc(d.current_versions[k]) + '</p>').join("") + '</details>' : "") +
      (comparison.panels || []).map(executionNote).join("") +
      (historical ? '<p>' + L("历史版本","History") + " · " + historical.layout.revision + "</p>" +
        button("history", L("切回此版本并重新确认","Restore this version and review")) : "") + "</section>";
  }

  function updateAudit() {
    const zone = id("audit");
    if (!live()) {
      zone.innerHTML = '<section><h3>' + L("检查与导出","Review and export") + "</h3><p>" +
        L("放入 2–16 个面板并生成预览。服务端会核对视口、字体、裁剪和源图摘要。", "Place 2–16 panels and build a preview. The server checks viewports, fonts, clipping and source digests.") +
        "</p><p>" + L("修改布局会使导出和旧确认立即失效。", "Editing the layout invalidates exports and prior confirmations.") + "</p></section>";
      return;
    }
    const panels = current.geometry.panels;
    const formats = current.exportable;
    zone.innerHTML = '<section><h3>' + L("已核对的页面","Verified page") + '</h3><code>SHA-256 · ' +
      esc(current.recipe_sha256.slice(0,16)) + '</code><div class="pc-tools">' + button("compose", L("净化源重组","Recompose")) +
      button("rerender", L("严格重画","Redraw charts"), !current.rerender) + button("to-export",L("↓ 导出","↓ Export")) +
      '</div><details><summary>' +
      L("实测内容框与缩放","Content boxes and scales") + "</summary>" +
      panels.map(p => '<p>' + p.letter + " · " + fmt(p.content_pt[2]*25.4/72) + " × " + fmt(p.content_pt[3]*25.4/72) +
        " mm · ×" + fmt(p.scale) + "</p>").join("") + "</details></section>" + diffMarkup() +
      '<section><h3>' + L("逐项确认","Review each item") + ' <small id="pc-pending"></small></h3>' +
      current.audit.map(row => '<article class="pc-check pc-' + esc(row.severity) + '"><label>' +
        (row.severity === "warning" ? '<input type="checkbox" data-warning="' + esc(row.warning_id) + '" ' +
          (checked.has(row.warning_id) ? "checked" : "") + '>' : "") + '<span>' + esc(localized(row.remediation)) + '</span></label>' +
        '<div class="pc-tools">' + row.panel_ids.map(panelLink).join("") + '</div><details><summary>' +
        esc(row.field) + '</summary><code>' + esc(JSON.stringify(row.observed)) + ' · ' + esc(row.unit) +
        '</code></details></article>').join("") + '</section>' +
      '<section class="pc-export" id="pc-export"><h3>' + L("导出当前版本","Export current version") + "</h3>" +
      '<div class="pc-tools">' + button("to-next",L("↑ 尚未确认的警告","↑ Next warning")) + "</div>" +
      (current.tables.length ? '<details><summary>' + L("配方内数据表", "Recipe data tables") + " (" + current.tables.length +
        ")</summary>" + current.tables.map(item => "<p>" + panelLink(item.panel_id) + " " + esc(item.name) + " · " +
        fmtSize(item.bytes) + "</p>").join("") + '</details><label class="pc-opt"><input id="pc-consent" type="checkbox" ' +
        (consent ? "checked" : "") + '><span>' + L("允许 ZIP 包含列出的原始输入与派生表，分享前检查隐私。","Include the listed inputs and derived tables in ZIP. Review privacy before sharing.") + "</span></label>" : "") +
      num("dpi", L("PNG 分辨率","PNG resolution") + " · dpi", dpi, 120, 600, 1) +
      '<p id="pc-pixels"></p><div class="pc-tools">' + ["svg","pdf","png","zip"].map(k => button("save-" + k, k.toUpperCase(), true)).join("") +
      '</div>' + Object.entries(formats).filter(([,cap]) => !cap.available).map(([k, cap]) =>
        '<p class="pc-source-warn">' + k.toUpperCase() + " · " + cap.reasons.map(r => (r.panel_id ? panelLink(r.panel_id) : "") +
        esc(localized(r.reason))).join(" · ") + "</p>").join("") + "</section>";
  }

  function refreshActions() {
    if (!dialog?.open) return;
    dialog.setAttribute("aria-busy", String(busy));
    id("body").inert = busy;
    id("undo").disabled = busy || !undo.length;
    id("close").disabled = busy;
    id("cancel").hidden = !pending;
    if (!live() || !id("pending")) return;
    const total = warnings().length;
    id("pending").textContent = checked.size + "/" + total;
    dialog.querySelector('[data-act="to-next"]').hidden = checked.size === total;
    const [w,h] = current.geometry.page_mm.map(mm => Math.floor(mm*dpi/25.4+.5));
    const ok = Number.isInteger(dpi) && dpi >= 120 && dpi <= 600 && w*h <= presets.max_pixels;
    id("pixels").textContent = ok ? w + " × " + h + " px" : L("要求整数 120–600 dpi，最多 4000 万像素。","Use integer 120–600 dpi, up to 40 million pixels.");
    Object.entries(current.exportable).forEach(([k,cap]) => {
      const disabled = busy || checked.size !== total || !cap.available ||
        (k === "zip" && current.tables.length && !consent) || (k === "png" && !ok);
      dialog.querySelector('[data-act="save-' + k + '"]').disabled = !!disabled;
    });
  }

  function updateWorkspace() {
    if (!dialog) return;
    updateStage();
    updateAudit();
    refreshActions();
  }

  function draw() {
    if (!dialog) return;
    const top = id("sidebar")?.scrollTop || 0;
    dialog.innerHTML = '<header class="pc-bar"><div><small>PHYTOFLOW · ' + L("本地工作台","LOCAL WORKSPACE") +
      '</small><h2 id="pc-title">' + L("多面板矢量拼图","Vector panel composer") + '</h2></div><div class="pc-tools">' +
      '<button type="button" id="pc-undo" class="pc-btn" data-act="undo">' + L("撤销","Undo") + "</button>" +
      '<button type="button" id="pc-cancel" class="pc-btn" data-act="cancel" hidden>' + L("取消操作","Cancel action") + "</button>" +
      '<button type="button" id="pc-close" class="pc-btn" data-act="close">' + L("返回工坊","Back to charts") + "</button></div></header>" +
      '<div id="pc-message" aria-live="polite" role="status"></div><div id="pc-body">' +
      '<aside id="pc-sidebar">' + library() + controls() + '</aside><main id="pc-stage"></main><aside id="pc-audit"></aside></div>';
    id("sidebar").scrollTop = top;
    note(message, failed);
    updateWorkspace();
  }

  function choose(field, value) {
    if (field === "rows" || field === "cols") return changeGrid(field, Number(value));
    edit(() => {
      if (field === "preset") {
        const [width_mm, height_mm] = presets.page[value].default;
        layout.page = {preset:value, width_mm, height_mm, max_height_mm:230};
      } else layout.labels[field] = value;
    });
  }

  function click(event) {
    if (event.target.closest('[data-act="cancel"]')) return pending?.abort();
    if (busy) return;
    const target = event.target.closest("button");
    if (!target || target.disabled) return;
    const {act, cell:pos, locate} = target.dataset;
    if (locate) return focusPanel(locate);
    if (pos !== undefined) {
      active = Number(pos);
      updateStage();
      id("grid").querySelector('[data-cell="' + pos + '"]').focus();
      return;
    }
    if (!act) return;
    if (act.startsWith("save-")) return save(act.slice(5));
    if (act.startsWith("width-")) return edit(() => layout.page.width_mm = Number(act.slice(6)));
    const src = shelf.get(target.closest("[data-source]")?.dataset.source);
    switch (act) {
      case "close": dialog.close(); break;
      case "undo": undoEdit(); break;
      case "place":
        if (src) edit(() => put(src, active));
        break;
      case "release": if (src) release(src.source_id); break;
      case "clear": if (selected()) edit(() => layout.panels.splice(layout.panels.indexOf(selected()), 1)); break;
      case "copy":
        if (selected() && firstFree() !== undefined) edit(() => put(shelf.get(selected().source_id), firstFree()));
        break;
      case "show": case "grid": tab = act === "show" ? "preview" : "grid"; updateStage(); break;
      case "fit": fit = !fit; updateStage(); break;
      case "preview": preview(); break;
      case "compose": case "rerender": replay(act); break;
      case "history": swapVersions(); break;
      case "to-layout": id("layout").scrollIntoView({block:"start"}); break;
      case "to-sources": id("sidebar").scrollTop = 0; break;
      case "to-export": id("export").scrollIntoView({block:"start"}); break;
      case "to-next": dialog.querySelector("[data-warning]:not(:checked)")?.focus(); break;
      case "import": id("import-file").click(); break;
      case "reopen": id("zip-file").click(); break;
    }
  }

  function keydown(event) {
    if (busy) return;
    const target = event.target;
    if ((event.ctrlKey || event.metaKey) && event.key.toLowerCase() === "z" && !target.matches("input,textarea")) {
      event.preventDefault();
      undoEdit();
      return;
    }
    const key = target.dataset.cell;
    if (key === undefined) return;
    const i = Number(key);
    active = i;
    if (event.key === "Delete" && selected()) {
      event.preventDefault();
      edit(() => layout.panels.splice(layout.panels.indexOf(selected()), 1));
      return;
    }
    const cols = layout.grid.cols;
    const delta = {ArrowUp:-cols, ArrowDown:cols, ArrowLeft:i % cols ? -1 : 0, ArrowRight:(i+1) % cols ? 1 : 0}[event.key];
    if (delta === undefined) return;
    event.preventDefault();
    if (event.altKey) reorder(i, i + delta, true);
    else id("grid").querySelector('[data-cell="' + (i+delta) + '"]')?.click();
  }

  function wire() {
    dialog = document.createElement("dialog");
    dialog.id = "pf-panel-composer";
    dialog.setAttribute("aria-labelledby", "pc-title");
    dialog.addEventListener("click", click);
    dialog.addEventListener("keydown", keydown);
    dialog.addEventListener("cancel", e => { if (busy) e.preventDefault(); });
    dialog.addEventListener("change", e => {
      const el = e.target;
      if (busy) return;
      if (el.dataset.choice) return choose(el.dataset.choice, el.value);
      if (el.type === "file") {
        const file = el.files?.[0];
        el.value = "";
        return upload(file, el.id === "pc-zip-file");
      }
      const wid = el.dataset.warning;
      if (wid) el.checked ? checked.add(wid) : checked.delete(wid);
      if (el.id === "pc-consent") consent = el.checked;
      refreshActions();
    });
    dialog.addEventListener("input", e => {
      const el = e.target;
      const path = el.dataset.field;
      if (busy || !path) return;
      const value = Number.isFinite(el.valueAsNumber) ? el.valueAsNumber : null;
      if (path === "dpi") {
        dpi = value;
        refreshActions();
      } else {
        const fields = path.split(".");
        const last = fields.pop();
        edit(() => {
          const target = fields.reduce((obj, key) => obj[key], layout);
          target[last] = value;
        }, "", false);
      }
    });
    dialog.addEventListener("dragstart", e => {
      const from = e.target.closest("[data-cell]");
      if (busy || !from || !cell(Number(from.dataset.cell))) return e.preventDefault();
      dragging = Number(from.dataset.cell);
      e.dataTransfer.effectAllowed = "move";
      e.dataTransfer.setData("text/plain", String(dragging));
    });
    dialog.addEventListener("dragover", e => {
      if (dragging !== undefined && e.target.closest("[data-cell]")) e.preventDefault();
    });
    dialog.addEventListener("drop", e => {
      e.preventDefault();
      const to = e.target.closest("[data-cell]");
      if (!busy && to && dragging !== undefined) reorder(dragging, Number(to.dataset.cell));
      dragging = undefined;
    });
    dialog.addEventListener("dragend", () => { dragging = undefined; });
    document.body.appendChild(dialog);
  }

  async function open() {
    try {
      if (!presets) {
        loading ??= request("presets", undefined, "application/json", "GET");
        presets = await loading;
      }
      if (!dialog) wire();
      draw();
      if (!dialog.open) dialog.showModal();
      refreshActions();
      return true;
    } catch (err) {
      loading = null;
      toast(err.message);
      return false;
    }
  }

  async function add(snapshot, isCurrent) {
    // The workbench supplies a closure capturing rev, renderedRev and lastRender.
    if (typeof isCurrent !== "function" || !isCurrent()) return false;
    const {render_id, input_sha256} = snapshot;
    return !!await run(L("正在核对单图…","Checking chart…"), async fresh => {
      const value = await request("sources/chart", {render_id,input_sha256});
      if (!fresh() || !isCurrent() || !await open() || !isCurrent() || !fresh()) {
        await request("sources/" + value.source_id, undefined, "application/json", "DELETE");
        return false;
      }
      attach(value);
      return true;
    });
  }
  return Object.freeze({open, add});
})();
