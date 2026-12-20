"use strict";
(function(){
  // The server owns all preset values, widths, colour stops and the available font stack.
  const $ = id => document.getElementById(id);
  const field = name => $("bc-opt-" + name.replaceAll("_", "-"));
  const physical = ["label_size", "title_size", "axis_width", "line_width"];
  const numeric = ["width", "height", "fontsize", ...physical];
  let catalog, changed, isEn, preset, custom, legacy, bound=false;
  const L = (zh,en) => isEn() ? en : zh;
  const button = (label, name, key) => {
    const b = document.createElement("button");
    b.type = "button";
    b.dataset[name] = key;
    b.textContent = label;
    return b;
  };
  function widths() {
    const buttons = catalog.layouts[preset].widths_mm.map(value => {
      const b = button(value+" mm","widthMm",value);
      b.onclick = () => {
        field("width").value = value;
        changed();
      };
      return b;
    });
    $("bc-layout-widths").replaceChildren(...buttons);
  }
  function choose(key, saved = {}) {
    legacy = false;
    preset = key;
    const item = catalog.layouts[key];
    const width = saved.width_mm ?? item.widths_mm.at(-1);
    field("width").value = width;
    field("height").value = saved.height_mm ?? Math.max(78, Math.round(width * 7.2) / 10);
    field("fontsize").value = saved.font_size ?? item.sizes_pt[0];
    field("label_size").value = saved.label_size ?? item.sizes_pt[1];
    field("title_size").value = saved.title_size ?? item.sizes_pt[2];
    field("font_family").value = saved.font_family ?? item.font;
    field("axis_width").value = saved.axis_width ?? item.axis_pt;
    field("line_width").value = saved.line_width ?? item.line_pt;
    custom = saved.palette_mode === "custom";
    field("custom_colors").value = custom ? saved.custom_colors : "";
    field("theme").value = "default";
    field("palette").value = "okabe_ito";
    widths();
  }
  function init(source, callback, english) {
    catalog = source;
    isEn = english;
    changed = callback;
    if (bound) return;
    bound = true;
    const buttons = [...Object.entries(catalog.layouts).map(([k,item]) => button(item.name,"preset",k)),
        button("Custom HEX","preset","custom")];
    for (const b of buttons) b.onclick = () => {
      const key = b.dataset.preset;
      if (key === "custom") {
        if (legacy) choose(preset || "nature");
        custom = true;
        if (!field("custom_colors").value.trim()) field("custom_colors").value=catalog.categories.join(",");
      } else {
        choose(key);
      }
      changed();
      if (custom) field("custom_colors").focus();
    };
    $("bc-layout-tabs").replaceChildren(...buttons);
    field("font_family").replaceChildren(...catalog.fonts.map(n=>new Option(n,n)));
    field("font_family").addEventListener("change", changed);
    numeric.forEach(name => field(name).addEventListener("input", changed));
  }
  function load(saved, isLegacy) {
    legacy = isLegacy;
    preset = saved.layout_preset || "nature";
    custom = false;
    if (legacy) {
      field("width").value = saved.width ?? 7.6;
      field("height").value = saved.height ?? 5.2;
      field("fontsize").value = saved.font_size ?? 10;
    } else {
      choose(preset, saved);
    }
    $("bc-layout-warnings").textContent = "";
  }
  function refresh() {
    const current = catalog.layouts[preset];
    $("bc-layout-tabs").setAttribute("aria-label", L("可编辑的版式预设","Editable layout presets"));
    for (const b of $("bc-layout-tabs").children) {
      b.setAttribute("aria-pressed",String(!legacy && b.dataset.preset === (custom?"custom":preset)));
    }
    for (const b of $("bc-layout-widths").children) {
      b.setAttribute("aria-pressed",String(Number(field("width").value) === Number(b.dataset.widthMm)));
    }
    for (const id of ["bc-legacy-theme","bc-legacy-palette","bc-legacy-info"]) $(id).hidden = !legacy;
    for (const id of ["bc-type-weights","bc-layout-preset"]) $(id).hidden = legacy;
    $("bc-colors-heading").hidden = field("custom_colors").hidden = !legacy && !custom;
    $("bc-legacy-info").textContent = L("已按原始 ZIP 加载旧主题。选择上方版式可升级副本。",
      "Original style restored. Choose a preset above to upgrade this copy.")+"  legacy/"+field("theme").value;
    $("bc-layout-note").textContent = current.name+" · "+L("可编辑默认值。","Editable defaults. ")+
      (isEn()?current.note_en:current.note_zh);
    const stack = catalog.resolved_fonts[field("font_family").value];
    $("bc-font-resolved").textContent = stack ? L("本机字体顺序","Local font order")+" · "+stack.join(" → ") : "";
    const units = legacy?"in":"mm";
    $("bc-width-label").textContent = L("宽","Width")+` (${units})`;
    $("bc-height-label").textContent = L("高","Height")+` (${units})`;
    $("bc-font-label").textContent = (legacy?L("字号","Size"):L("刻度","Ticks"))+" (pt)";
    for (const [key,min,max] of legacy ? [["width",4,16],["height",3.2,14],["fontsize",7,18]]
        : [["width",45,406.4],["height",35,355.6],["fontsize",5,18]]) {
      field(key).min = min;
      field(key).max = max;
    }
    return numeric.every(k => (legacy && physical.includes(k)) || field(k).checkValidity());
  }
  function warn(colors) {
    const notes = [];
    const rgb = c => [1,3,5].map(i=>parseInt(c.slice(i,i+2),16)/255);
    if (!legacy && custom && colors.length) {
      const linear = c => c <= .04045 ? c/12.92 : ((c+.055)/1.055)**2.4;
      const bright = colors.filter(c=>{
        const [r,g,b] = rgb(c).map(linear);
        return 1.05/(.2126*r+.7152*g+.0722*b+.05) < 3;
      });
      if (bright.length) notes.push(L("白底对比度低于 3∶1","Low contrast on white")+" · "+[...new Set(bright)].join(", "));
      const list = colors.map(rgb);
      if (list.some((v,i)=>i && Math.hypot(...v.map((x,j)=>x-list[i-1][j]))<.12))
        notes.push(L("相邻颜色过于接近","Adjacent colours are very similar"));
    }
    $("bc-contrast").textContent = notes.join(" · ");
  }
  function apply(opts) {
    if (legacy) return;
    delete opts.width;
    delete opts.height;
    delete opts.palette;
    delete opts.theme;
    Object.assign(opts,{style_schema:2,layout_preset:preset,palette_mode:custom?"custom":"okabe_ito",
      width_mm:field("width").valueAsNumber,height_mm:field("height").valueAsNumber,
      font_family:field("font_family").value,custom_colors:custom?field("custom_colors").value.trim():""});
    physical.forEach(key=>opts[key]=field(key).valueAsNumber);
  }
  function report(layout) {
    const messages = (layout?.warnings||[]).filter(m=>!m.includes("低于 3")&&!m.includes("相邻颜色"));
    $("bc-layout-warnings").textContent = messages.join(" · ");
  }
  window.BCLayout = {init, load, refresh, warn, apply, report, get custom(){return custom;}, get legacy(){return legacy;}};
})();
