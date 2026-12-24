/* Opt-in extensions keep the original classification workspace usable on its own. */
"use strict";
window.PanWorkbench=(()=>{
  const L=(c,e)=>state.lang==="zh"?c:e;
  const base=()=>({heaps:false,structure:false,permutations:80,bootstrap:200,seed:731,distance:"jaccard",tree:"upgma",top:20,
    features:"",terms:"",mapping:""});
  const opts=data=>({...base(),...data.pan_options});
  const attachments=()=>({features:L("数值特征","Numeric features"),terms:L("GO / KEGG 注释","GO / KEGG terms"),mapping:L("基因 → 同源群","Gene → group")});
  const fileSize=s=>s?Math.ceil(new Blob([s]).size/1024)+" KiB":L("未载入","Not loaded");
  function controls(data){
    const o=opts(data),pav=data.matrix_type==="presence";
    const num=(k,title,min,max)=>`<label><span>${title}</span><input type="number" min="${min}" max="${max}" data-pa="${k}" step="1" value="${esc(o[k])}" required></label>`;
    const check=(k,t)=>`<label class="pa-check"><input data-pa="${k}" type="checkbox" ${o[k]?"checked":""}>${t}</label>`;
    return `<section class="pa-setup">
      <strong>${L("进阶分析","Advanced analyses")}</strong>
      <small>${L("只纳入内群完整且至少一次检出的同源群。","Only complete ingroup rows with at least one detection.")}</small>
      ${check("heaps",L("Heaps 幂律拟合","Heaps power-law fits"))}
      <div class="pa-grid" data-pa-for="heaps">
        ${num("permutations",L("随机排列","Orders"),10,500)}${num("bootstrap",L("重抽样","Bootstrap"),20,1000)}
        ${num("seed",L("随机种子","Seed"),1,2147483647)}<small>${L("至少 4 份内群材料","At least 4 ingroup materials")}</small>
      </div>
      ${check("structure",L("PCA、PCoA、距离树与交集","PCA, PCoA, tree & sets"))}
      <div class="pa-grid" data-pa-for="structure">
        <label><span>${L("距离","Distance")}</span><select data-pa="distance">
        <option value="jaccard">Jaccard</option><option value="bray_curtis" ${pav?"disabled":""} ${o.distance==="bray_curtis"?"selected":""}>Bray–Curtis</option></select></label>
        <label><span>${L("内容树","Tree")}</span><select data-pa="tree"><option value="upgma">UPGMA</option><option value="nj" ${o.tree==="nj"?"selected":""}>NJ</option></select></label>
        ${num("top",L("交集前 N 项","Top sets"),1,100)}<small>${L("Bray–Curtis 只用实测拷贝","Bray–Curtis needs counts")}</small>
      </div>
      <details ${o.features||o.mapping||o.terms?"open":""}><summary>${L("分层特征及富集 · TSV","Features & enrichment · TSV")}</summary>
      <small>${L("特征与注释首列用 group_id 或 gene_id。缺测填 NA。gene_id 若与群 ID 不同，需映射表。","Begin with group_id or gene_id. Use NA for missing values. Map genes whose IDs differ from group IDs.")}</small>
      ${Object.entries(attachments()).map(([k,t])=>`<div class="pa-file"><label class="rs-file">${t}<input data-pa-file="${k}" type="file" accept=".tsv,.txt"></label>
        <span data-pa-size="${k}">${fileSize(o[k])}</span><button type="button" data-pa-clear="${k}" aria-label="${L("清除 ","Clear ")+t}" ${o[k]?"":"hidden"}>×</button></div>`).join("")}
      <small>${L("特征表后续列为数值。注释需 term_id、term_name、ontology。映射表为 gene_id、group_id。","Features are numeric. Terms need term_id, term_name and ontology. The map uses gene_id and group_id.")}</small>
      </details></section>`;
  }
  function bind(root,d,dirty,paint){
    const section=root.querySelector(".pa-setup"),o=opts(d.data);
    const sync=()=>{
      for(const el of section.querySelectorAll("[data-pa-for]")){
        el.hidden=!o[el.dataset.paFor];
        el.querySelectorAll("input,select").forEach(field=>field.disabled=el.hidden);
      }
      const dist=section.querySelector('[data-pa="distance"]');
      dist.options[1].disabled=d.data.matrix_type==="presence";
      if(dist.options[1].disabled)o.distance=dist.value="jaccard";
      for(const k of Object.keys(attachments())){
        section.querySelector(`[data-pa-size="${k}"]`).textContent=fileSize(o[k]);
        section.querySelector(`[data-pa-clear="${k}"]`).hidden=!o[k];
      }
    };
    const update=()=>{
      sync();
      if(o.heaps||o.structure||o.features||o.terms||o.mapping)d.data.pan_options={...o};
      else delete d.data.pan_options;
      dirty();
    };
    sync();
    root.querySelector("#rs-matrix_type").addEventListener("input",update);
    for(const el of section.querySelectorAll("[data-pa]"))el.oninput=()=>{
      o[el.dataset.pa]=el.type==="checkbox"?el.checked:el.type==="number"?el.valueAsNumber:el.value;
      update();
    };
    for(const el of section.querySelectorAll("[data-pa-clear]"))el.onclick=()=>{o[el.dataset.paClear]="";update();};
    for(const el of section.querySelectorAll("[data-pa-file]"))el.onchange=async()=>{
      const f=el.files[0];el.value="";
      if(!f||d.busy)return;
      d.busy=true;d.progress=L("正在读取附表…","Reading attachment…");paint();
      try{
        if(f.size>24*1024**2)throw Error(L("附表超过 24 MiB","Attachment exceeds 24 MiB"));
        const value=new TextDecoder("utf-8",{fatal:true}).decode(await f.arrayBuffer());
        if(!value.trim())throw Error(L("附表为空","Empty attachment"));
        o[el.dataset.paFile]=value;
        update();
      }catch(e){d.error=e.message;}finally{d.busy=false;d.progress="";paint();}
    };
  }

  const P=window.PanPlots;
  const val=x=>x==null?"NA":typeof x==="number"?P.fmt(x,6):String(x);
  function table(rows,keys=Object.keys(rows[0]||{})){
    if(!rows.length)return `<p class="rs-caption">${L("无可显示结果","No results")}</p>`;
    return `<div class="pa-table" tabindex="0"><table><thead><tr>${keys.map(k=>`<th>${esc(k)}</th>`).join("")}</tr></thead><tbody>${rows.map(r=>`<tr>${keys.map(k=>`<td>${esc(val(r[k]))}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`;
  }
  const note=(s,w=false)=>`<p class="rs-caption ${w?"rs-caution":""}">${esc(s)}</p>`;
  const choices=(fields,value)=>`<select data-pa-choice aria-label="${L("选择图表分层","Choose a comparison")}">${fields.map((s,i)=>`<option value="${i}" ${value===s?"selected":""}>${esc(s)}</option>`).join("")}</select>`;
  function render(box,d,save,download,overview){
    const a=d.result.plot.analyses,s=a.structure,m=d.mode;
    let tabs={};
    if(a.heaps)Object.assign(tabs,{pan:L("累计拟合","Cumulative"),new:L("新增拟合","New groups")});
    if(s)Object.assign(tabs,{pca:"PCA",pcoa:"PCoA",distance:L("距离热图","Distances"),tree:L("内容树","Tree"),upset:"UpSet"});
    if(a.features)tabs.features=L("分层特征","Features");
    if(a.enrichment)tabs.enrichment=L("功能富集","Enrichment");
    if(!Object.hasOwn(tabs,m.advanced))m.advanced=Object.keys(tabs)[0];
    const mode=m.advanced;
    let pick="",items=[],detail="",info="",footer="",make;
    if(mode==="pan"||mode==="new"){
      const r=a.heaps;
      make=()=>P.heaps(r,mode);
      info=note(L("原尺度最小二乘拟合。γ > 0 或 α ≤ 1 分别指向开放，反之指向闭合。有限材料的累计增长本身不能证明开放。","Original-scale least squares. γ > 0 and α ≤ 1 are the respective open directions. Finite cumulative growth alone cannot establish openness."));
      if(r.disagree)info+=note(L("累计与新增模型方向不一致，或有模型不可估计。请分别核查区间和拟合度。","The two models disagree or a fit is unavailable. Inspect intervals and fit quality."),true);
      detail=table(r.fits,["method","target","direction","gamma","alpha","exponent_lo","exponent_hi","r2","kappa","kappa_d","valid","requested","interval_status"])+
        note(L("95% 区间分别重抽同源群、重抽排列。排列区间只反映随机顺序估计的误差。新增拟合从 n = 2 开始。","95% intervals resample groups or orders. Resampling orders measures Monte Carlo error only. New-group fits start at n = 2."));
    }else if(mode==="pca"||mode==="pcoa"){
      make=()=>P.scores(s,mode);
      info=note(mode==="pca"?L("按列中心化，不标准化。输入矩阵为","Centered columns, unscaled. Matrix · ")+(d.result.plot.binary?" PAV":L("拷贝数","counts")):
        P.distName(s.distance)+L(" · 负特征值个数 "," · Negative eigenvalues ")+s.negative_axes);
      detail=table(s.ordination.map(([sample,PC1,PC2,PCo1,PCo2])=>({sample,PC1,PC2,PCo1,PCo2})))+table(s[mode]);
    }else if(mode==="distance"||mode==="tree"){
      make=()=>P.topology(s,mode==="distance");
      info=note(L("基因内容相似性不代表物种系统发育。热图为原始距离。NJ 为无根树，负枝长完整保留。","The tree describes gene content. Heatmap cells show raw distances. NJ is unrooted. Negative lengths are retained.")+" · "+s.tree.negative+L(" 条负枝"," negative branches"));
      detail=`<details><summary>Newick</summary><pre>${esc(s.tree.newick)}</pre></details>`;
      footer=L("工坊按当前树序打开距离矩阵。","Studio opens the distance matrix in leaf order.");
    }else if(mode==="upset"){
      make=()=>P.upset(s);
      info=note(s.sets.remaining+L(" 个同源群在所示组合之外。工坊仅转入所选组合，最多绘制前 30 项。"," groups outside shown intersections. Studio receives the selected combinations and draws up to 30."));
      detail=table(s.sets.top.map(([rank,groups,degree,pattern])=>({rank,groups,degree,pattern})));
    }
    else if(mode==="features"){
      const r=a.features;
      items=r.fields;
      const field=items[m.featureIndex]||items[0];
      pick=choices(items,field);
      make=()=>P.features(r,field);
      info=note(L("每个同源群取已观测基因的中位数。缺测不计入该指标。总体检验与两两检验分别做 BH 校正。","Group medians of observed genes. Missing measurements excluded by feature. BH is separate for omnibus and pairwise tests."));
      detail=table(r.summary.filter(v=>v.feature===field))+table(r.tests.filter(v=>v.feature===field));
      footer=L("工坊按分层中位数绘制柱图。","Studio opens a bar chart of stratum medians.");
    }else if(mode==="enrichment"){
      const r=a.enrichment;
      items=r.summary.map(t=>t.database+" / "+t.stratum);
      const key=items[m.termIndex]||items[0];
      pick=choices(items,key);
      make=()=>P.enriched(r,key);
      info=note(L("背景取该数据库有非根注释的完整检出群。每个数据库和类别单独做 BH，包含零命中的合格条目。最多预览 20 项命中。","Background uses detected groups with non-root annotations in that database. BH includes zero hits within each database and stratum. Preview shows up to 20 hits."));
      detail=table(r.summary)+table(r.hits.filter(t=>t.database+" / "+t.stratum===key),["term_id","term_name","ontology","count","bg_count","fold_enrichment","pvalue","padj"]);
    }
    let plot=null,plotError="";
    try{plot=make();}catch(e){plotError=e.message;}
    const metrics=[[L("可用同源群","Eligible"),a.eligible],[L("缺测排除","Incomplete"),a.excluded_missing],
      [L("全零排除","All zero"),a.excluded_zero],[L("排除外类群","Outgroups"),a.outgroup]];
    const joins=a.joins?`<details class="pa-joins"><summary>${L("附表匹配","Attachment matches")} · ${a.joins.map(r=>esc(attachments()[r.table])+" "+r.matched_groups+" / "+a.eligible).join(" · ")}</summary>
      ${table(a.joins.map(r=>({...r,reasons:JSON.stringify(r.reasons)})))}
      ${note(L("仅按完整 ID 匹配。分母为可用同源群，逐项原因见 attachment_matches.tsv。","Exact IDs only. Coverage denominator is the eligible groups. See attachment_matches.tsv."))}</details>`:"";
    box.innerHTML=`<div class="rs-kpi">${metrics.map(([k,v])=>`<div><strong>${v.toLocaleString()}</strong><span>${k}</span></div>`).join("")}</div>
      <div class="rs-inline pa-tabs"><button type="button" id="pa-overview">← ${L("分类概览","Overview")}</button>${Object.entries(tabs).map(([k,t])=>`<button type="button" data-pa-tab="${k}" aria-pressed="${k===mode}">${t}</button>`).join("")}</div>
      ${joins}${pick}${info}
      ${plot?`<figure class="pa-figure ${plot.wide?"pa-wide":""}">${plot.svg}</figure>`:`<p class="rs-error" role="alert">${esc(plotError)}</p>`}
      <div class="rs-actions"><button type="button" class="btn primary small" id="rs-zip">${L("导出完整结果 ZIP","Export results ZIP")}</button>
      ${plot?`<button class="btn secondary small" type="button" id="rs-svg">${L("保存图形 SVG","Save plot SVG")}</button>
      <button class="btn secondary small" type="button" id="pa-studio">${L("送入绘图工坊","Open in Studio")}</button>`:""}</div>
      <p role="status" class="rs-error"></p>${footer?note(footer):""}
      <small>${L("ZIP 含原始输入、附表、参数与指纹。公开案例的出处仅对应原矩阵。","ZIP includes inputs, attachments, settings and checksums. Public attribution covers the original matrix only.")}</small>
      <div class="pa-detail">${detail}</div>`;
    const refresh=()=>render(box,d,save,download,overview);
    box.querySelector("#pa-overview").onclick=overview;
    box.querySelectorAll("[data-pa-tab]").forEach(b=>b.onclick=()=>{m.advanced=b.dataset.paTab;refresh();box.querySelector('[aria-pressed="true"]').focus({preventScroll:true});});
    const selector=box.querySelector("[data-pa-choice]");
    if(selector)selector.onchange=()=>{m[mode==="features"?"featureIndex":"termIndex"]=+selector.value;refresh();box.querySelector("[data-pa-choice]").focus({preventScroll:true});};
    const zip=box.querySelector("#rs-zip");
    zip.disabled=!!d.busy;zip.onclick=download;
    if(!plot)return;
    const vector=box.querySelector(".pa-figure svg"),studio=box.querySelector("#pa-studio");
    const fail=e=>box.querySelector("[role=status]").textContent=e.message;
    box.querySelector("#rs-svg").onclick=async()=>{
      try{await save(new Blob([vector.outerHTML],{type:"image/svg+xml"}),"PhytoFlow_pan_"+mode+(d.demo?"_demo":"")+".svg");}catch(e){fail(e);}
    };
    studio.disabled=!!d.busy;
    studio.onclick=async()=>{
      studio.disabled=true;
      try{await window.BioCharts.openResearch(...plot.studio,d.demo);}catch(e){fail(e);}finally{studio.disabled=false;}
    };
  }
  return {controls,bind,render};
})();
