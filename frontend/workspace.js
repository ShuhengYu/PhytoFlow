/* One directory for deep links, keyboard search, in-place guides, and the start page.
   Navigation never imports inputs or starts a job. Recent destinations live in memory. */
window.Workspace = (() => {
  "use strict";
  const L=(zh,en)=>state.lang==="zh"?zh:en;
  const topics=["quality","assembly","pan","pan_prep","syri_pair","rna","rna_analysis","network","family","panfamily"];
  const parents={pan_prep:"pan",syri_pair:"pan",quality:"research",assembly:"research",rna:"rnaseq",rna_analysis:"rnaseq",network:"rnaseq",family:"genefamily"};
  const parent=k=>parents[k]||k;
  const section=k=>t("nav_"+(k==="genefamily"?"gf":k));
  const desks={
    genome:["quality","assembly","pan","evolution"],
    families:["genefamily","family","panfamily"],
    transcript:["rnaseq","rna","network","evidence","rna_analysis"]
  };
  function groupLabel(k){
    const id=Object.keys(desks).find(d=>desks[d].includes(k)||desks[d].includes(parent(k)));
    return id?t("bench_"+id):["studio","story"].includes(k)?t("group_work"):"PhytoFlow";
  }
  const label=k=>({
    quality:L("组装与注释评估","Genome assessment"),
    assembly:L("多组装比较","Compare assemblies"),
    pan_prep:L("组装与注释建表","Build matrices"),
    syri_pair:L("双组装变异比较","Pairwise SV discovery"),
    rnaseq:L("双组比较","Two groups"),
    genefamily:L("家族鉴定","Identification"),
    rna:L("多处理比较","Multiple treatments"),
    rna_analysis:L("GSEA 与实验设计","GSEA & study design"),
    family:L("物种与材料比较","Species & accessions"),
    network:L("WGCNA 共表达","Co-expression"),
  })[k]||section(k);
  const short=k=>({quality:"Genome QC",assembly:"Assembly Nx",pan:"PAV · CNV",pan_prep:"OrthoFinder · MMseqs2",syri_pair:"SyRI",panfamily:"Pan-family",rna:"RNA-seq",
    network:"WGCNA",rna_analysis:"GSEA · RNA-seq",family:"Gene family"})[k]||"";
  const tabs={pan:["pan","pan_prep","syri_pair"],research:["quality","assembly"],rnaseq:["rnaseq","rna","rna_analysis","network"],genefamily:["genefamily","family"]};
  const recents=[];
  const navIcon=k=>document.querySelector('.nav-btn[data-view="'+parent(k)+'"] .nav-icon')?.innerHTML||"";
  const arrow='<svg width="17" height="17" viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-linecap="round" stroke-linejoin="round" stroke-width="1.7" aria-hidden="true"><path d="M4 10h12m-5-5 5 5-5 5"/></svg>';
  const guide=k=>window.StudyGuide?.entry(k);
  const helpButton=k=>`<button type="button" data-help="${k}"><span aria-hidden="true">?</span> ${L("使用示例","Quick guide")}</button>`;
  function tabBar(k,host=false){
    const family=tabs[parent(k)];
    if(!family)return "";
    const children=family.map(child=>`<button type="button" ${child===parent(k)?'data-target':host?'data-study':'data-tab'}="${child}"
      aria-pressed="${child===k}" ${child===k?'aria-current="page"':''}>${label(child)}</button>`).join("");
    return host?children+helpButton(k):`<nav class="rs-tabs" aria-label="${section(parent(k))}">${children}</nav>`;
  }
  function visit(name){
    if(name==="home")return;
    const k=name==="research"?Research.kind:name;
    const idx=recents.indexOf(k);
    if(idx!==-1)recents.splice(idx,1);
    recents.unshift(k);recents.splice(5);
  }
  function open(k){
    if(k.startsWith("case:")){
      if(!window.BioCharts?.canLeave?.())return;
      switchView("studio");switchStudioTab("gallery");
      window.BioCharts.openCaseById(k.slice(5)).catch(e=>toast(e.message));
    }else if(k.startsWith("chart:")){
      const id=k.slice(6);
      if(!window.BioCharts?.canLeave?.(id))return;
      switchView("studio");switchStudioTab("gallery");
      window.BioCharts.openChartWorkbench(id).catch(e=>toast(e.message));
    }else if(topics.includes(k)) switchView("research",{study:k});
    else if(k==="research") switchView("research",{study:"quality"});
    else switchView(k);
  }
  const jump=(k,text,cls="")=>`<button type="button" data-go="${k}" class="${cls}">${text||label(k)}</button>`;
  function home(){
    const view=$("view-home");
    const cards=[
      ["genome",L("评估组装与注释，比较基因内容和物种树。","Assess assemblies and annotations, then compare gene content and species trees."),"FASTA · GFF3 · OrthoFinder · Newick"],
      ["families",L("从成员鉴定到家族树、位点、CNV 与剂量表达。","Find members and study trees, loci, copy number and expression."),L("HMM · FASTA · 拷贝数与家族映射","HMM · FASTA · Copies & family map")],
      ["transcript",L("从样本分组到差异、共表达与基因证据。","Connect sample design, differential expression, networks and gene evidence."),L("FASTQ · 计数与样本表","FASTQ · Counts & sample sheet")]
    ];
    // Preserve a pending local file selection when the user visits another screen.
    const previous=$("ws-intake");
    view.innerHTML=`<div class="ws-hero" id="ws-drop">
      <div class="ws-lead">
        <div class="ws-kicker"><i></i> PHYTOFLOW <span>/</span> ${L("研究工作台","WORKBENCH")}</div>
        <h1>${L("从你的数据开始","Start with your data")}</h1>
        <p>${L("拖入文件或选择数据，按表头和内容匹配工具。","Drop your files here to find compatible analyses.")}</p>
        <div class="ws-start"><button type="button" id="ws-choose"><svg viewBox="0 0 22 22" width="18" height="18" stroke="currentColor" stroke-width="1.8" fill="none" stroke-linejoin="round" aria-hidden="true"><path d="M2 18V5h7l2 2h8v3M2 18l3-8h16l-3 8Z"/></svg>${L("选择本地文件","Choose files")}</button>
          <button type="button" id="ws-examples">${L("浏览示例","Example workflows")} ${arrow}</button>
          <input id="ws-files" type="file" multiple hidden>
        </div>
        <small>${L("只在本机识别。选择工具后再导入。","Local inspection only. You choose what to import.")}</small>
      </div>
      <button class="ws-orbit" type="button" data-go="chart:genome_circos" aria-label="${L("打开基因组多轨道圈图","Open the Circos workbench")}">
        ${orbit()}<span>${L("圈图示例","Circos demo")} ↗</span>
      </button>
    </div>
    <div id="ws-intake" role="status" hidden></div>
    ${recents.length?`<div class="ws-recent"><strong>${L("本次访问","Recent")}</strong>${recents.map(k=>jump(k,navIcon(k)+label(k))).join("")}</div>`:""}
    <div class="ws-heading"><h2>${L("三个研究工作台","Research workbenches")}</h2><button data-guide type="button">${L("查看流程和输入格式","Workflows & input formats")} ${arrow}</button></div>
    <div class="ws-cards">${cards.map(([desk,phrase,input])=>`<article class="ws-topic" data-desk="${desk}" data-color="${desks[desk][0]}">
      <div class="ws-card-top"><i>${navIcon(desks[desk][0])}</i><div><h3>${t("bench_"+desk)}</h3><small>${input}</small></div></div>
      <p>${phrase}</p>
      <div class="ws-doors">${desks[desk].map(k=>jump(k,label(k))).join("")}</div>
    </article>`).join("")}</div>
    <section class="ws-tools"><h2>${t("group_work")}</h2>
      <div>${[["studio",L("选择图型或打开绘图包","Charts and plot archives")],["story",L("组合图表与解读","Organize figures and findings")],["jobs",L("跟踪计算进度与结果","Monitor runs and results")]]
      .map(([k,hint])=>jump(k,navIcon(k)+`<span><b>${section(k)}</b><small>${hint}</small></span>${arrow}`)).join("")}</div></section>`;
    if(previous)$("ws-intake").replaceWith(previous);
    window.Intake?.mount();
    $("ws-examples").onclick=()=>StudyGuide.show();
  }

  // Schematic chromosome ribbons, constructed as scalable UI decoration.
  function orbit(){
    const P=(a,r)=>[+(160+r*Math.cos(a)).toFixed(2),+(160+r*Math.sin(a)).toFixed(2)].join(",");
    const arc=(a,b,r)=>"M"+P(a,r)+" A"+r+","+r+" 0 0 1 "+P(b,r);
    const palette=["#bde79c","#70cdad","#e7ce75","#8ee1da","#91c2e2","#a9c77c"];
    const lengths=[34,29,43,33,42,44,28,34,36,37];
    let links="",rings="",ticks="",angle=-Math.PI/2;
    const sectors=lengths.map((d,i)=>{
      const start=angle+.026,end=angle+=d*Math.PI/180;
      const c=palette[i%palette.length];
      rings+=`<path d="${arc(start,end,121)}" stroke="${c}" stroke-width="12"/>`;
      for(let j=0;j<d;j++){
        const a=start+j/d*(end-start),r=(j*19+11*i)%23;
        ticks+=`<path d="M${P(a,129)} L${P(a,j%5===0?135:131)}" stroke="#e0fff1" opacity=".6"/>`;
        rings+=`<path d="M${P(a,111)}L${P(a,107-r*.63)}" stroke="${c}" stroke-width="1.3" opacity="${.35+r/42}"/>`;
      }
      return t=>start+t*(end-start);
    });
    for(let i=0;i<38;i++){
      const s=sectors[i%10],e=sectors[(i+3+i%5)%10],a=(i*17%73)/100,b=(i*37%73)/100,w=.055+(i*11%17)*.01;
      links+=`<path fill="${palette[i%6]}" opacity="${i%3===0?.62:.3}" d="M${P(s(a),89)} Q160,160 ${P(e(b+w),89)} A89,89 0 0 0 ${P(e(b),89)} Q160,160 ${P(s(a+w),89)}Z"/>`;
    }
    return `<svg viewBox="0 0 320 320" aria-hidden="true"><circle cx="160" cy="160" r="147" fill="none" stroke="#ffffff36" stroke-dasharray="1 6"/><g fill="none">${ticks}${rings}</g>${links}</svg>`;
  }

  function dialog(id,title,content){
    let d=$(id);
    if(d)d.remove();
    d=document.createElement("dialog");d.id=id;d.className="ws-modal";
    d.setAttribute("aria-labelledby",id+"-title");
    d.innerHTML=`<header><h2 id="${id}-title">${esc(title)}</h2>
      <button type="button" data-close aria-label="${L("关闭","Close")}">×</button></header>${content}`;
    d.querySelector("[data-close]").onclick=()=>d.close();
    d.addEventListener("close",()=>d.remove(),{once:true});
    d.onclick=e=>{
      if(e.target!==d)return;
      const r=d.getBoundingClientRect();
      if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom)d.close();
    };
    document.body.appendChild(d);
    d.showModal();
    return d;
  }
  const searchKeys=["quality","assembly","pan","pan_prep","syri_pair","rnaseq","rna","rna_analysis","network","genefamily","family","panfamily","evolution","studio",
    "evidence","story","jobs","servers","plugins","home"];
  const simplify=s=>String(s).normalize("NFKC").toLowerCase().replace(/[\s_.\-·]/g,"");
  let catalog;
  async function find(){
    if(document.querySelector("dialog[open],.ex-expanded,.lightbox[aria-hidden=false]"))return;
    const d=dialog("ws-finder",L("查找分析、图型和植物案例","Find analyses, charts and plant cases"),
      `<input type="search" id="ws-query" role="combobox" autocomplete="off" aria-expanded="true" aria-controls="ws-results" aria-autocomplete="list"
         aria-label="${L("工具、图型或案例","Tool, chart or case")}" placeholder="${L("试试 N50、共表达、水稻 盐、火山图…","Try N50, WGCNA, rice salt, volcano…")}">
       <div id="ws-results" role="listbox"></div>
       <footer><span role="status"></span> <small>↑ ↓ ${L("选择","select")}　↵ ${L("打开","open")}　Esc ${L("关闭","close")}</small></footer>`);
    const input=$("ws-query"),box=$("ws-results");
    const rows=searchKeys.map(k=>{
      const g=guide(k), name=label(k), root=section(parent(k));
      return {k,title:name===root?name:root+" · "+name,desc:g?.input||"",terms:[k,g?.tags,root,short(k),name].join(" ")};
    });
    let hits=[],index=0;
    function highlight(i){
      if(!hits.length){input.removeAttribute("aria-activedescendant");return;}
      index=(i+hits.length)%hits.length;
      for(const [j,node] of [...box.children].entries())node.setAttribute("aria-selected",j===index?"true":"false");
      input.setAttribute("aria-activedescendant",box.children[index].id);
      box.children[index].scrollIntoView({block:"nearest"});
    }
    function paint(){
      const terms=input.value.trim().split(/\s+/).filter(Boolean).map(simplify);
      const score=r=>terms.reduce((v,q)=>v+(simplify(r.title).includes(q)?4:simplify(r.terms).includes(q)?2:0),0);
      hits=rows.filter(r=>(!r.plant || terms.some(Boolean)) && terms.every(t=>simplify([r.title,r.terms,r.desc].join(" ")).includes(t)))
        .sort((a,b)=>Number(!!a.plant)-Number(!!b.plant)||score(b)-score(a));
      box.innerHTML=hits.map((r,i)=>`<button type="button" id="ws-hit-${i}" role="option" tabindex="-1" data-go="${esc(r.k)}">
        ${navIcon(r.chart?"studio":r.k)}<span><strong>${esc(r.title)}</strong><small>${esc(r.desc)}</small></span>
        <em>${r.plant?L("模拟案例","Case"):r.chart?L("图表","Chart"):L("工具","Tool")}</em></button>`).join("");
      if(!hits.length)box.innerHTML=`<p>${L("没有匹配项。可试试文件格式或英文缩写。","No matches. Try a file type or abbreviation.")}</p>`;
      d.querySelector("[role=status]").textContent=hits.length+L(" 项"," results");
      box.scrollTop=0;highlight(0);
    }
    input.onkeydown=e=>{
      if(e.isComposing||e.ctrlKey||e.metaKey||e.altKey)return;
      if(["ArrowDown","ArrowUp","Enter","Escape"].includes(e.key)){
        e.preventDefault();
        if(e.key==="Escape")d.close();
        else if(e.key==="Enter"){if(hits.length)box.children[index].click();}
        else highlight(index+(e.key==="ArrowDown"?1:-1));
      }
    };
    input.oninput=paint;input.focus();paint();
    try{
      catalog??=await api("/api/charts/catalog");
      if(!d.open)return;
      for(const c of catalog.charts){
        rows.push({k:"chart:"+c.id,title:L(c.name_zh,c.name_en),chart:true,desc:L(c.purpose_zh,c.purpose_en),
          terms:[c.id,c.name_zh,c.name_en,c.subcategory_zh,c.subcategory_en,...(c.tags||[])].join(" ")});
      }
      const specs=new Map(catalog.charts.map(c=>[c.id,c]));
      const lengths=new Map();
      for(const {study} of catalog.plant_cases||[]) if(study)lengths.set(study,(lengths.get(study)||0)+1);
      for(const c of catalog.plant_cases||[]){
        const g=specs.get(c.chart_id);
        if(!g)continue;
        const context=c.study?L(c.study_zh,c.study_en)+" · "+c.step+"/"+lengths.get(c.study):L(c.area_zh,c.area_en);
        rows.push({k:"case:"+c.id,chart:true,plant:true,title:L(g.name_zh,g.name_en),
          desc:context+" · "+L(c.title_zh,c.title_en),
          terms:[c.id,c.title_zh,c.title_en,c.study_zh,c.study_en,c.area_zh,c.area_en,c.tip_zh,c.tip_en,
            g.name_zh,g.name_en,...(g.tags||[])].join(" ")});
      }
      paint();
    }catch{d.querySelector("footer small").textContent=L("图表暂不可用","Chart index unavailable");}
  }
  $("pf-find").onclick=find;
  $("pf-find").querySelector("kbd").textContent=/Mac/i.test(navigator.platform)?"⌘ K":"Ctrl K";
  $("pf-basket").onclick=()=>open("story");
  document.addEventListener("keydown",e=>{
    if(!e.defaultPrevented&&!e.altKey&&!e.shiftKey&&(e.ctrlKey||e.metaKey)&&e.key.toLowerCase()==="k"){
      e.preventDefault();if(!e.repeat)find();
    }
  });
  document.addEventListener("click",e=>{
    const b=e.target.closest("button");if(!b||b.disabled)return;
    const d=b.dataset;
    if(d.go||d.help||Object.hasOwn(d,"guide")){
      b.closest("dialog.ws-modal")?.close();
      if(d.go)open(d.go);else StudyGuide.show(d.help);
    }else if(d.study&&b.closest(".rs-tabs"))open(d.study);
  });
  function languageChanged(){
    for(const k of Object.keys(tabs)){
      const host=$("tabs-"+k);
      if(!host)continue; // The genome workspace owns its tab bar.
      host.innerHTML=tabBar(k,true);host.setAttribute("aria-label",section(k));
    }
    if($("view-home").classList.contains("active"))home();
  }
  return {open,home,visit,groupLabel,section,label,parent,short,helpButton,tabBar,languageChanged,dialog,jump,navIcon};
})();
