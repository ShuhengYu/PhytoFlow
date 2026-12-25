/* Local, per-session research drafts. No automatic job submission or persistent input storage. */
window.Research = (() => {
  "use strict";
  const root = $("view-research");
  const zh = () => state.lang==="zh";
  const L = (a,b) => zh()?a:b;
  const title=k=>Workspace.label(k);
  const fieldNames=()=>({
    families:"家族数",groups_used:"纳入同源群",incomplete:"内群拷贝缺测格",
    assemblies:"组装数",sequences:"序列数",with_QC:"附评估表",ingroup:"内群",outgroup:"外类群",groups:"所选同源群",uncertain:"待核查",
    species:"物种 / 参考份数",members:"成员数",samples:"样本数",genes:"基因数",comparisons:"处理对照比较",tested_pairs:"已检验项",nodes:"节点",
    edges:"边",candidates:"候选节点",isolates:"孤立点",core:"核心",soft:"软核心",shared:"其他共有",private:"特有",absent:"内群全零"
  });
  const local=k=>zh()?fieldNames()[k]||k:k==="species"?"References":k.replaceAll("_"," ");
  const keyList=(value)=>value.split(/\r?\n/).map(x=>x.trim()).filter(Boolean);
  const summary=(k)=>({
    assembly:L("比较每一份组装的连续性，再对照完整度和功能注释覆盖率。","Compare assembly continuity, completeness and annotation coverage."),
    pan:L("比较同源群的存在与缺失，查看核心集和累积曲线。","Track group presence, copy number, core sets and accumulation."),
    panfamily:L("逐位点核对成员来源、注释拷贝、读深证据和表达。","Check member support, annotation counts, read depth and expression at individual loci."),
    family:L("联合鉴定与建树，追踪跨物种锚点、序列结构和替换率。","Identify members, infer a joint tree and inspect anchors, features and substitution rates."),
    rna:L("按同一对照分别比较盐、热或不同浓度等处理，保留各比较的检验范围。","Screen each treatment against a shared control with explicit test sets."),
    network:L("用表达矩阵建网，或导入 WGCNA 节点与 TOM 边，筛选候选并导出 Gephi 网络。","Fit WGCNA or import nodes and TOM edges, then filter and export to Gephi.")
  }[k]);
  const hints=(k)=>({
    assembly:[L("本机读取","Local input"),L("可批量读取未压缩 FASTA 或 .fai。文件名去扩展名后为 assembly。索引只有长度，GC 与 N 留空。","Select uncompressed FASTA or .fai files. File stems are assembly IDs. Index files have no GC or N counts."),
      L("长读长组装、Hi-C 挂载、重复序列与基因预测需另行评估峰值内存和临时磁盘，建议在服务器完成，带回结果表。这里不启动组装器。","Plan peak RAM and scratch storage for assembly, Hi-C and annotation on a server. Bring back summaries. No assembler is launched.")],
    pan:[L("材料与外类群","Materials & outgroups"),L("支持 OrthoFinder 的 Orthogroups.GeneCount.tsv。最后一列 Total 可选。缺测用 NA，0 表示已确认未检测到。","Use Orthogroups.GeneCount.tsv with optional final Total. Mark unknowns NA and observed zeroes 0."),
      L("仅对完整且在内群检出的行计算累积曲线。分类来自基因内容表，不等同于结构变异、图泛基因组构建或祖先得失推断。","Curves use complete rows present in the ingroup. This is gene content, not SV calling, graph assembly or ancestral inference.")],
    panfamily:[L("同源群归属","Group assignments"),L("上传拷贝表和两列映射表 family、group_id。每个同源群只分配一次。仅统计映射表列出的行。","Supply counts and a family, group_id map. Each group belongs to only one family. Unmapped rows are excluded."),
      L("分类仅用内群。任一位点阳性即可确认家族存在，全部观察为零才记缺失。若有缺测，总拷贝数未知。不同材料之间需统一注释和倍性口径。","Ingroup only for classification. One positive establishes presence. Absence requires all zeroes. Missing calls preclude a total dosage. Check ploidy and annotation consistency.")],
    family:[L("同一目标家族","One target family"),L("可合并多次家族任务，或提供 species、gene_id、length_aa。pi、mw_kda、chrom 可选。","Merge family jobs or supply species, gene_id and length_aa. Optional pi, mw_kda and chrom."),
      L("按物种或参考版本与基因 ID 组合分组，不同版本不代表独立物种。请统一筛选标准、家族和异构体口径。数量差异不能直接解释为扩张或收缩。","References need distinct labels and may represent the same species. Match domains and isoform policies. Counts alone cannot establish expansion or loss.")],
    rna:[L("独立样本","Independent samples"),L("上传整数基因计数和 sample、condition 分组表。支持 2–13 组。每组建议至少 3 个生物学重复。","Integer gene counts and a sample, condition design. Use 2–13 groups and preferably ≥3 biological replicates per group."),
      L("复用本地 M1 Python 调节 t 检验。各比较独立归一化，汇总采用全局 BH。任一侧不足 2 个重复仅描述。配对、批次、交互或时间趋势需另建模型。","Independent M1 Python moderated t fits, global BH summary. Fewer than two replicates on either side gives descriptive values only. No pairing, batch or time model.")],
    network:[L("外部结果","Imported results"),L("节点表需 gene_id、module、GS、MM，可附 log2FC、family。边表需 Source、Target、Weight，每对仅一条无向边。","Nodes require gene_id, module, GS and MM, optional log2FC and family. Use one undirected Source, Target, Weight edge per pair."),
      L("可使用上方建网结果或外部表格。GS 与 MM 需对应同一性状与所属模块。候选筛选不表示调控关系或统计显著。","Use the fitted network above or import external tables. Use matched trait and module statistics. Candidates do not imply regulation or significance.")]
  }[k]);
  const defaults=()=>({primary:"",secondary:"",exclude:"",subset:"",control:"",source:"reference",matrix_type:"copies",soft:0.95,weight:0.1,hub:0.8,groups:"",module:"",alpha:0.05,effect:1});
  let kind="quality", current="home", networkMode="fit";
  const history=[], drafts=new Map();
  const draft=()=>drafts.get(kind);
  const fresh=(k,requested)=>({data:defaults(),demo:false,real:false,caseKey:k,requested,rev:0,mode:{},error:"",progress:"",result:null});
  const studyDraft=d=>d.demo||d.real;
  async function loadStudy(k,d){
    d.loadingStudy=true;d.busy=true;d.requested=false;d.progress=L("读取本机公开案例…","Loading the local study…");
    try{
      const tables=await PlantStudies.table(d.caseKey);
      if(drafts.get(k)!==d)return;
      d.data={...defaults(),...tables};d.real=true;
      if(k==="pan")d.mode={chart:"pav",pav:true};
    }catch(e){d.error=e.message;d.started=true;}
    finally{d.loadingStudy=false;d.busy=false;d.progress="";if(visible(d))show();}
  }
  const key=()=>current==="research" ? title(kind) : Workspace.label(current);
  const inEditor=()=>current==="studio"&&state.studioTab==="gallery"&&$("bc-workbench-screen").style.display==="block";
  function trail(){
    const back=$("pf-back"), prev=history.at(-1);
    back.disabled=!prev&&!inEditor();
    const dest=inEditor()?L("图表目录","Chart gallery"):prev?.name==="research"?title(prev.tab):
      prev&&document.querySelector('.nav-btn[data-view="'+prev.name+'"]')?.title;
    back.title=dest?t("back")+" · "+dest+" (Alt+←)":L("尚无上一个页面","No previous page");
    const k=current==="research"?kind:current;
    const rootName=Workspace.groupLabel(k);
    const route=[rootName,key()];
    if(inEditor()&&window.BioCharts?.chartTitle?.())route.push(window.BioCharts.chartTitle());
    $("pf-route").textContent=[...new Set(route)].join("   /   ");
    $("pf-route").title=$("pf-route").textContent;
  }
  function navigate(name,options){
    const tab=name==="research"?options.study||"quality":kind;
    if(!options.pop&&(current!==name||tab!==kind)){
      history.push({name:current,tab:kind,scroll:window.scrollY});
      if(history.length>60)history.shift();
    }
    current=name; kind=tab; trail();
  }
  function goBack(){
    if(inEditor()) { $("bc-btn-back").click();return; }
    const prev=history.pop();
    if(!prev)return;
    switchView(prev.name,{pop:true,study:prev.tab});
    requestAnimationFrame(()=>window.scrollTo(0,prev.scroll));
  }
  $("pf-back").onclick=goBack;
  window.addEventListener("keydown",e=>{
    if(!e.defaultPrevented&&e.altKey&&!e.ctrlKey&&!e.metaKey&&e.key==="ArrowLeft"&&!$("pf-back").disabled&&
       !document.querySelector(".ex-expanded,dialog[open],.lightbox[aria-hidden=false]")){
      e.preventDefault();goBack();
    }
  });
  new MutationObserver(trail).observe($("bc-workbench-screen"),{attributes:true,attributeFilter:["style"]});
  new MutationObserver(trail).observe($("studio-panel-gallery"),{attributes:true,attributeFilter:["class"]});
  const go=k=>switchView("research",{study:k});

  const button=(id,text,style="secondary")=>`<button id="rs-${id}" class="btn ${style} small" type="button">${text}</button>`;
  const fileBtn=(target,txt,accept=".txt,.tsv,.csv",many=false)=>`<label class="rs-file">${txt}<input type="file" data-import="${target}" accept="${accept}" ${many?"multiple":""}></label>`;
  function field(id,text,type="text",extra=""){
    const v=esc(draft().data[id]);
    return `<label class="rs-field"><span>${text}</span><input data-field="${id}" id="rs-${id}" type="${type}" value="${v}" ${extra}></label>`;
  }
  function area(id,text,placeholder="",file=true){
    const value=draft().data[id], large=value.length>200000;
    const preview=large?value.split("\n",5).join("\n"):value;
    return `<div class="rs-area"><div><label for="rs-${id}">${text}</label>${file?fileBtn(id,L("导入表格","Import table")):""}</div>
      <textarea spellcheck="false" data-field="${id}" id="rs-${id}" placeholder="${esc(placeholder)}" rows="${id==="primary"?5:2}" wrap="off" ${large?"readonly":""}>${esc(preview)}</textarea>${large?`<small>${L("大表只读预览前 5 行，计算使用全表。可重新导入替换。","First 5 lines only. Analysis uses all rows. Import to replace.")}</small>`:""}</div>`;
  }
  function inputs(){
    const outgroups=area("exclude",L("外类群 · 每行一个","Outgroups · one per line"),L("留空则全部纳入","Leave blank to include all"),false);
    const primary=name=>area("primary",name);
    if(kind==="assembly")return `<div class="rs-inline">${fileBtn("sequence",L("选择 FASTA 或 .fai","Choose FASTA or .fai"),".fasta,.fa,.fna,.fas,.fai",true)}
       <small>${L("支持多选","Multiple files")}</small></div>`+
       primary(L("组装长度表","Assembly lengths"))+area("secondary",L("评估表 · 可选","Optional QC"),"assembly   genes   annotated   BUSCO_C   BUSCO_D   QV   LAI");
    if(kind==="pan")return button("evo",L("读取当前进化项目的拷贝表与外类群","Load counts and outgroups from evolution"))+
       button("sv",L("结构变异 × 基因与表达 →","Structural variants × genes & expression →"))+
       `<label class="rs-field"><span>${L("矩阵含义","Matrix values")}</span>
       <select data-field="matrix_type" id="rs-matrix_type"><option value="copies">${L("拷贝数","Copy counts")}</option>
       <option value="presence" ${draft().data.matrix_type==="presence"?"selected":""}>${L("存在／缺失（1、0 或 NA）","Presence / absence (1, 0 or NA)")}</option></select></label>`+
       primary(L("同源群 × 材料","Groups × materials"))+outgroups+
       field("soft",L("软核心最低覆盖比例","Soft-core prevalence"),"number",'min="0.501" max="1" step="any"')+
       area("subset",L("目标家族的同源群 ID · 可选","Target group IDs · optional"),L("每行一个 ID，留空分析全表","One per line, blank for all"),false)+
       PanWorkbench.controls(draft().data);
    if(kind==="panfamily")return button("from-pan",L("带入泛基因组中的拷贝表","Use pan-genome counts"))+
       primary(L("同源群或位点 × 材料","Groups or loci × materials"))+
       area("secondary",L("家族映射表","Family map"),"family    group_id")+
       outgroups+field("soft",L("软核心最低覆盖比例","Soft-core prevalence"),"number",'min="0.501" max="1" step="any"');
    if(kind==="family")return batchForm()+primary(L("跨物种成员表","Family members"))+outgroups+
       area("secondary",L("已完成且零命中的物种 · 可选","Confirmed zero-hit species"),L("每行一个，未分析的物种不要填","One per line, completed searches only"),false);
    if(kind==="rna")return `<details class="rs-batch"><summary>${L("从已完成的双组任务读取","Load completed two-group counts")}</summary>${button("m1",L("查找任务","Find jobs"))}<div id="rs-counts" class="rs-ties"></div></details><label class="rs-field"><span>${L("定量来源","Quantification source")}</span>
      <select data-field="source" id="rs-source"><option value="reference">${L("有参 · 基因计数","Reference gene counts")}</option>
      <option value="denovo" ${draft().data.source==="denovo"?"selected":""}>${L("无参 · 已聚合到基因","De novo, aggregated to genes")}</option></select></label>
      <small id="rs-denovo" ${draft().data.source==="denovo"?"":"hidden"}>${L("请在外部完成无参组装与转录本归类，保留映射表。仅接受整数基因计数，请勿将 TPM 或期望值四舍五入。","Assemble and group transcripts externally. Retain mappings. Do not round TPM or estimated counts.")}</small>`+
      primary(L("原始基因计数","Raw gene counts"))+area("secondary",L("分组表","Design"),"sample   condition")+
      field("control",L("共同对照组","Shared control"))+
      `<div class="rs-split">${field("alpha","BH <","number",'min="0.00000001" max="1" step="any"')}${field("effect","|log₂FC| ≥","number",'min="0" max="30" step="any"')}</div>`;
    return primary(L("WGCNA 节点表","WGCNA nodes"))+area("secondary",L("TOM 无向边表","TOM edges"))+
      `<div class="rs-split">${field("groups",L("各组样本数","Group sizes"),"text",'placeholder="8, 8, 8"')}${field("module",L("指定模块","Module"),"text",'placeholder="'+L("全部","All")+'"')}</div>
      <div class="rs-split">${field("weight","TOM ≥","number",'min="0" max="1" step="any"')}${field("hub","|GS|, |MM| >","number",'min="0" max="1" step="any"')}</div>`;
  }

  let localCapacity;
  function hostForm(){
    const resource=Capacity.draft(kind);
    return `<details id="rs-host" class="rs-host" ${resource.open?"open":""}><summary><strong>${L("本机资源检查","Local resources")}</strong>
      <span id="rs-snapshot"></span></summary>
      <div><div><b>${L("已有峰值估计时，可核对本机余量","Compare estimated peaks with local capacity")}</b>
      <small>${L("按试跑记录或工具说明填写。仅检查此刻的本机余量，工作目录与临时盘可能不同，不反映 SSH 服务器或集群限额。","Enter estimates from a pilot or tool documentation. Host snapshot only. Scratch and job disks may differ. SSH and scheduler limits are separate.")}</small></div>
      <label>${L("峰值内存","Peak RAM")} (GiB)<input type="number" min="0" step="any" id="rs-ram" value="${esc(resource.ram)}"></label>
      <label>${L("工作盘需求","Job disk")} (GiB)<input type="number" min="0" step="any" id="rs-disk" value="${esc(resource.disk)}"></label>
      ${button("refresh",L("刷新","Refresh"))}</div>
      <div class="rs-inline"><span id="rs-advice" role="status"></span>${button("compare-host",L("与 SSH 服务器比较","Compare with SSH"))}</div></details>`;
  }
  function assess(){
    const info=localCapacity, status=$("rs-advice");
    if(!status||!info)return;
    $("rs-snapshot").textContent=Capacity.resources(info);
    const {kind:grade,msg}=Capacity.score(kind,info);
    status.classList.toggle("rs-error",grade==="short"||grade==="tight");
    status.textContent=msg+(grade==="short"||grade==="tight"?
      L("。请释放资源或对比服务器。",". Free resources or compare a server."):"");
    if(kind==="family"&&!info.hmmsearch)status.textContent+=" "+L("本机未找到 hmmsearch，仍可合并已有结果。","hmmsearch unavailable. Existing jobs can still be merged.");
  }
  async function refreshHost(){
    try{localCapacity=await api("/api/research/resources");assess();}
    catch{if($("rs-snapshot"))$("rs-snapshot").textContent=L("暂时无法读取","Unavailable");}
  }
  function bindHost(){
    const resource=Capacity.draft(kind);
    $("rs-host").ontoggle=e=>{if(e.target.isConnected)resource.open=e.target.open;};
    $("rs-compare-host").onclick=Capacity.show;
    for(const key of ["ram","disk"])$("rs-"+key).oninput=e=>{resource[key]=e.target.value;assess();};
    $("rs-refresh").onclick=refreshHost;
    refreshHost();
  }

  function switchNetwork(mode){
    networkMode=mode;
    if(kind!=="network"||!$("wc"))return;
    $("wc").hidden=mode!=="fit";
    root.querySelector(".rs-grid").hidden=mode==="fit";
    for(const b of root.querySelectorAll("[data-network]")){
      b.setAttribute("aria-pressed",String(b.dataset.network===mode));
      b.onclick=()=>switchNetwork(b.dataset.network);
    }
    if(mode==="fit")$("wc-panel").open=true;
    else if(draft().requested&&!draft().busy){loadStudy(kind,draft());paint();}
    else if(studyDraft(draft())&&!draft().started&&!draft().busy)run();
  }
  // Keep the two upload forms alive without mixing their handles or files.
  const preparationHosts=new Map();
  function showPreparation(){
    const isPan=kind==="pan_prep",screen=isPan?PanPrep:SyriPair;
    let host=preparationHosts.get(kind);
    if(!host){host=document.createElement("div");preparationHosts.set(kind,host);}
    const description=isPan?L("先核对每份注释的可用代表，再选择拷贝计数或独立的存在与缺失矩阵。",
      "Review eligible representatives before choosing copy counts or the separate presence matrix."):
      L("核对染色体的对应关系与方向，再检查结构变异候选和过滤证据。",
        "Check chromosome pairs and orientation, then review candidate events and filter evidence.");
    root.dataset.currentTool=kind+":"+state.lang;
    root.innerHTML=`<header class="view-header"><div><h1>${Workspace.section("pan")}<small>${Workspace.short(kind)}</small></h1>
      <p>${description}</p></div></header>${Workspace.tabBar(kind)}`;
    root.appendChild(host);
    screen.mount(host).catch(e=>{if(host.isConnected)toast(e.message);});
  }
  async function fromPanPrep({inputs,provenance,warnings}){
    if(inputs?.analysis!=="pan"||!["copies","presence"].includes(inputs.matrix_type)||
        inputs.matrix_type!==provenance?.matrix_type||!["strict","eligible_only"].includes(provenance.scope)||
        !/^[a-f0-9]{64}$/.test(provenance.matrix_sha256)||!Array.isArray(warnings))
      throw Error(L("请重新核对矩阵来源","Recheck the matrix source"));
    if(window.crypto?.subtle){
      const bytes=await crypto.subtle.digest("SHA-256",new TextEncoder().encode(inputs.primary));
      if(Array.from(new Uint8Array(bytes),x=>x.toString(16).padStart(2,"0")).join("")!==provenance.matrix_sha256)
        throw Error(L("矩阵摘要不符，请重新预览","Matrix fingerprint changed. Preview it again."));
    }
    if(!replaceOK("pan"))return;
    const d=fresh("pan",false);
    d.preparation={provenance,warnings};d.started=true;
    for(const k of ["primary","matrix_type","subset","exclude","soft"])d.data[k]=inputs[k];
    if(inputs.matrix_type==="presence")d.mode={chart:"pav",pav:true};
    drafts.set("pan",d);go("pan");
  }
  function showOrigin(d){
    const {provenance:p,warnings}=d.preparation,limited=p.scope==="eligible_only";
    const note=document.createElement("section");
    note.className="rs-pan-source";note.id="rs-pan-source";
    const scope=limited?L("探索性 · 仅合格且入组的代表","Exploratory · eligible assigned representatives"):L("严格矩阵","Strict matrix");
    note.innerHTML=`<strong>${scope}</strong><small>${esc(p.cluster_engine)} · ${esc(p.selector)} · ${esc(p.job_key)}</small>
      ${warnings.map(w=>`<p>${esc(w.split(" / ")[zh()?1:0]||w)}</p>`).join("")}
      <details ${limited?"open":""}><summary>${L("分母与来源","Denominators & provenance")}</summary>
      <table><thead><tr><th>${L("材料","Material")}</th><th>${L("候选","Candidates")}</th><th>${L("入组","Assigned")}</th>
      <th>${L("排除率","Excluded")}</th></tr></thead><tbody>${p.columns.map(k=>{
        const r=p.denominators[k];return `<tr><th>${esc(k)}</th><td>${+r.candidates}</td><td>${+r.assigned}</td><td>${(100*r.exclusion_fraction).toFixed(2)}%</td></tr>`;
      }).join("")}</tbody></table><small>SHA-256 · ${L("矩阵","Matrix")}<br>${esc(p.matrix_sha256)}<br>${L("清单","Manifest")}<br>${esc(p.manifest_sha256)}</small></details>
      <small>${L("本页锁定原表。来源记录须随结果 ZIP 单独保留。","The matrix is locked. Keep the source receipt alongside the results ZIP.")}</small>
      <div class="rs-actions">${button("save-source",L("另存来源记录","Save source receipt"))}${button("clear-source",L("新建空白表","Start empty"))}</div>`;
    $("rs-form").before(note);
    $("rs-primary").readOnly=true;
    $("rs-primary").closest(".rs-area").querySelector(".rs-file").hidden=true;
    $("rs-save-source").onclick=()=>saveBlob(new Blob([JSON.stringify(d.preparation,null,2)+"\n"],{type:"application/json"}),p.job_key+"-"+p.scope+"-"+p.matrix_type+"-source.json");
    $("rs-clear-source").onclick=()=>{if(!d.busy&&replaceOK("pan")){drafts.set("pan",fresh("pan",false));show();}};
  }
  function show(){
    if(kind==="pan_prep"||kind==="syri_pair"){showPreparation();return;}
    if(kind==="quality"){GenomeQC.show(root);return;}
    if(kind==="rna_analysis"){
      const source=drafts.get("rna");
      RnaAnalysis.show(root,source&&!source.demo&&!source.formatOnly?source.data.primary:"");
      return;
    }
    if(!draft())drafts.set(kind,fresh(kind,PlantStudies.available));
    const d=draft(), [tag,desc,limit]=hints(kind);
    const keep=root.dataset.currentTool===kind+":"+state.lang;
    const formats=keep&&$("rs-formats"),comparative=keep&&$("rs-comparative");
    root.dataset.currentTool=kind+":"+state.lang;
    if(d.requested&&!d.busy&&kind!=="network")loadStudy(kind,d);
    const parent=Workspace.parent(kind);
    root.innerHTML=`<header class="view-header"><div><h1>${Workspace.section(parent)}<small>${Workspace.short(kind)}</small></h1><p>${summary(kind)}</p></div>
      <div class="rs-ties">${Workspace.helpButton(kind)}</div></header>
      ${Workspace.tabBar(kind)}
      <div id="rs-formats"></div><div id="rs-comparative"></div>
      ${hostForm()}${kind==="network"?`<div class="rs-inline ws-modes">
        <button type="button" data-network="fit" aria-controls="wc">${L("表达建网与结果回看","Fit or review WGCNA")}</button>
        <button type="button" data-network="filter" aria-controls="rs-form">${L("节点与边筛选","Filter nodes & edges")}</button>
        <small>${L("切换会保留两边的草稿。","Switch without losing either draft.")}</small></div><div id="wc"></div>`:""}<div class="rs-grid"><article class="rs-card rs-input"><header><h2>${L("分析数据","Inputs")}</h2>
      ${button("reset",studyDraft(d)?L("用我的数据","Use my data"):L("载入真实案例","Load public data"))}</header>
      ${d.real?PlantStudies.citation(d.caseKey,true):""}
      ${kind==="rna"?button("other-study",d.real&&d.caseKey==="rna_seed"?L("切换至拟南芥叶片 · 10 个样本","Arabidopsis leaves · 10 libraries"):L("切换至油菜萌发 · 4 个比较","Rapeseed germination · 4 contrasts")):""}
      <p class="rs-desc"><strong>${tag} · </strong>${desc}</p>
      <form id="rs-form"><fieldset id="rs-fields">${inputs()}</fieldset>
      <div class="rs-actions"><button type="submit" class="btn primary" id="rs-run">${L("计算并预览","Run analysis")}</button>
      ${button("template",L("下载示例","Example files"))}</div></form>
      <div class="rs-status" id="rs-status" role="status"></div>
      <small>${L("在本机处理 · 支持 TSV / CSV，合计请求上限 24 MiB","Processed locally · TSV / CSV, combined request ≤24 MiB")}</small>
      <details class="rs-replay"><summary>${L("恢复上次输入","Restore inputs")}</summary>
      ${fileBtn("restore",L("导入结果 ZIP 或 inputs.json","Open results ZIP or inputs.json"),".json,.zip")}</details></article>
      <article class="rs-card rs-main"><header><h2>${title(kind)}</h2><span class="rs-tag" id="rs-badge"></span></header>
      <div id="rs-output"></div>
      <div class="rs-limit"><strong>${L("解读与算力","Scope & resources")}</strong>${limit}</div>
      </article></div>`;
    if(d.preparation)showOrigin(d);
    if(d.formatOnly){
      const note=document.createElement("div");
      note.className="cv";
      note.innerHTML=`<div class="cv-feedback cv-warn">${L("格式示例片段，未进行全量分析。载入完整输入后方可计算。","Format excerpt. Load complete inputs to run an analysis.")}</div>
        ${button("clear-excerpt",L("改用完整输入","Use complete inputs"))}`;
      $("rs-form").before(note);
      $("rs-clear-excerpt").onclick=()=>{drafts.set(kind,fresh(kind,false));show();};
    }
    $("rs-form").onsubmit=e=>{e.preventDefault();run();};
    for(const id of ["rs-template","rs-other-study","rs-reset"]){
      const button=$(id);
      if(button)button.hidden=!PlantStudies.available&&!(id==="rs-reset"&&studyDraft(d));
    }
    $("rs-reset").onclick=()=>{
      if(d.busy||(!studyDraft(d)&&d.data.primary&&!confirm(L("用公开案例替换当前页输入？","Replace this draft with public data?"))))return;
      drafts.set(kind,fresh(kind,!studyDraft(d)));show();
    };
    if($("rs-other-study"))$("rs-other-study").onclick=()=>{
      if(!replaceOK(kind))return;
      const other=fresh(kind,true);
      other.caseKey=d.real&&d.caseKey==="rna_seed"?"rna":"rna_seed";
      drafts.set(kind,other);show();
    };
    $("rs-template").onclick=()=>download(kind,null,true);
    root.querySelectorAll("[data-field]").forEach(el=>el.addEventListener("input",()=>{
      const key=el.dataset.field;
      if(key==="primary"||key==="secondary"){
        delete d.data.fit_origin;
        if(d.real){d.real=false;root.querySelector(".rs-input .study-source")?.remove();$("rs-reset").textContent=L("载入真实案例","Load public data");}
      }
      d.data[key]=el.type==="number"?el.valueAsNumber:el.value;
      if(key==="source")$("rs-denovo").hidden=el.value!=="denovo";
      dirty(d);
    }));
    // A pasted table must never be silently paired with a demo design or edge list.
    root.querySelectorAll("#rs-primary,#rs-secondary").forEach(el=>el.addEventListener("paste",e=>{
      const text=e.clipboardData?.getData("text/plain");
      if(!studyDraft(d)||!text||!/[\t\n,]/.test(text))return;
      e.preventDefault();
      const id=el.dataset.field;
      d.data={...defaults(),[id]:text};d.demo=d.real=false;dirty(d);show();
      $("rs-"+id).focus({preventScroll:true});
    }));
    root.querySelectorAll("[data-import]").forEach(el=>el.onchange=()=>{
      const files=Array.from(el.files);el.value="";
      if(files.length)importFiles(kind,d,el.dataset.import,files);
    });
    bindHost();
    if(kind==="pan")PanWorkbench.bind(root,d,()=>dirty(d),()=>{if(visible(d))paint();});
    if(kind==="network")window.Coexpression.mount(fromFit,saveBlob);
    if(kind==="rna")$("rs-m1").onclick=()=>loadCounts(d);
    if(kind==="pan")$("rs-evo").onclick=async()=>{
      const key=window.Evolution?.inputs.E.result?.id;
      if(!key){d.error=L("请先打开含家族表的基因组进化项目","Open an evolution project with copy counts first");paint();return;}
      if(!studyDraft(d)&&d.data.primary&&!confirm(L("替换当前同源群表和外类群？","Replace current groups and outgroups?")))return;
      d.busy=true;d.error="";paint();
      try{
        const {primary,exclude,demo}=await api("/api/evolution/"+encodeURIComponent(key)+"/pan");
        delete d.preparation;
        d.data={...defaults(),primary,exclude};d.demo=demo;d.real=d.formatOnly=false;dirty(d);
        d.progress=L("已带入全表和外类群，请核对内群范围后计算。","Full table loaded. Verify ingroup and outgroups before running.");
      }catch(e){d.error=e.message;}
      finally{d.busy=false;if(visible(d))show();}
    };
    if(kind==="pan")$("rs-sv").onclick=()=>Comparative.open("sv");
    if(kind==="panfamily")$("rs-from-pan").onclick=()=>{
      try{usePan();}catch(e){d.error=e.message;paint();}
    };
    if(formats)$("rs-formats").replaceWith(formats);
    else window.InputFormats?.mount($("rs-formats"),({family:"M3",panfamily:"M3",rna:"M4",network:"M4"})[kind]||"M1");
    if(kind==="family")bindBatch();
    if(comparative)$("rs-comparative").replaceWith(comparative);
    else if(kind==="family")Comparative.mount($("rs-comparative"));
    else if(kind==="panfamily")Loci.mount($("rs-comparative"));
    paint();
    if(kind==="network")switchNetwork(networkMode);
    else if(!d.started&&studyDraft(d)&&!d.busy)run();
  }
  function replaceOK(k) {
    const old=drafts.get(k);
    if(old?.busy)throw Error(L("该工具仍在计算或读表，请稍后导入。","Tool busy. Wait for the active request."));
    return !old||studyDraft(old)||![old.data.primary,old.data.secondary,old.data.exclude,old.data.subset].some(Boolean)||
      confirm(L("替换「"+title(k)+"」中已有的输入？","Replace the draft in "+title(k)+"?"));
  }
  function usePan(){
    const src=drafts.get("pan");
    if(!src?.result||src.busy)throw Error(L("请先完成泛基因组计算。","Run the pan-genome comparison first."));
    if(src.preparation)throw Error(L("请单独核对全局基因与家族映射，准备矩阵仅供泛基因组复核。","Review global gene and family mappings separately. Prepared matrices stay in the pan-genome view."));
    if(src.result.plot.binary_only)throw Error(L("输入仅含二元值或缺测。请导入实测拷贝表，或使用泛基因家族页的公开案例。","Binary-only data. Import measured copy counts or use the pan-family study."));
    if(!replaceOK("panfamily"))return;
    const d=fresh("panfamily",false),{primary,exclude,soft,subset}=src.data;
    Object.assign(d.data,{primary,exclude,soft,secondary:""});
    d.demo=src.demo;
    if(!src.demo)d.progress=subset.trim()?L("已带入全表。原筛选不再生效，请在映射表列出指定同源群。","Full table imported. Specify groups in the map to apply a selection."):
      L("已带入拷贝表和外类群。请补充家族映射表。","Counts and outgroups loaded. Add the family map.");
    drafts.set("panfamily",d);go("panfamily");
  }
  const visible=d=>draft()===d&&current==="research";
  function dirty(d){
    d.rev++; d.started=true; d.result=null; d.error=""; d.mode=kind==="pan"&&d.data.matrix_type==="presence"?{chart:"pav",pav:true}:{};
    if(kind==="family")d.reference="";
    if(visible(d))paint();
  }
  function paint(){
    const d=draft(), res=d.result;
    $("rs-badge").textContent=d.real?L("公开数据","Public data"):d.demo?L("合成示例","Synthetic demo"):L("本机数据","Local data");
    $("rs-run").disabled=$("rs-reset").disabled=$("rs-template").disabled=!!d.busy;
    if(d.formatOnly){$("rs-run").disabled=true;$("rs-badge").textContent=L("格式片段","Format excerpt");}
    $("rs-fields").disabled=!!d.busy||!!d.formatOnly;
    if($("rs-matrix_type"))$("rs-matrix_type").disabled=!!d.real||!!d.preparation;
    if($("rs-other-study")){
      $("rs-other-study").disabled=!!d.busy;
      if(!d.real)$("rs-other-study").textContent=L("载入油菜萌发 · 4 个比较","Rapeseed germination · 4 contrasts");
    }
    root.querySelectorAll("[data-import]").forEach(el=>el.disabled=!!d.busy);
    const status=$("rs-status");
    status.classList.toggle("rs-error",!!d.error);
    status.textContent=d.error||d.progress||"";
    if(d.worker){
      status.insertAdjacentHTML("beforeend",button("stop",L("停止读取","Stop")));
      $("rs-stop").onclick=()=>d.stop?.();
    }
    const box=$("rs-output");
    if(!res){
      box.innerHTML=`<div class="rs-empty"><b>${d.error?L("请检查输入","Check inputs"):d.busy?L("数据处理中…","Processing…"):L("准备输入数据","Ready for input")}</b>
      <span>${d.error?esc(d.error):L("填写左侧数据后计算。结果仅在当前会话中保留。","Enter data and run. Results are held in this session only.")}</span></div>`;
      return;
    }
    const p=res.plot;
    if(kind==="pan"&&p.analyses&&!d.mode.overview){
      PanWorkbench.render(box,d,saveBlob,()=>download("pan",d.data,false),()=>{d.mode.overview=true;paint();});
      return;
    }
    let filter="", note="";
    if(kind==="pan"){
      filter=`<div class="rs-inline">${["","pav","curve","set","spectrum"].map((v,i)=>`<button data-mode="${v}" ${p.binary&&!v?"hidden":""} aria-pressed="${(d.mode.chart||"")===v}">${[L("拷贝数","Copies"),"PAV",L("累积曲线","Pan/core"),L("材料汇总","Per material"),L("出现频谱","Frequency spectrum")][i]}</button>`).join("")}</div>
        <div class="rs-classes">${Object.entries(p.classes).map(([k,v])=>`<button data-filter="${k}" aria-pressed="${d.mode.filter===k}" ${v?"":"disabled"}>${local(k)} <b>${v}</b></button>`).join("")}</div>`;
      note=d.mode.chart==="spectrum"?L("横轴为有记录的内群材料数，纵轴为位点数（log₁₀ 计数加一）。剔除全零与有缺测的行，原始计数见 spectrum.tsv。","Presence among ingroup materials vs number of groups on a log₁₀(count + 1) scale. All-zero and incomplete rows excluded. See spectrum.tsv."):
        d.mode.chart==="set"&&p.binary?L("显示各材料在所选位点中的检出数。该表只有存在和缺失记录，不能推断拷贝数。","Number of selected loci detected per accession. Presence alone cannot establish dosage."):
        d.mode.chart==="set"?L("按选中同源群合计。任一行缺测则总拷贝数未知，任一行检出即可确认存在。","Totals for selected groups. Any missing call makes total copies unknown. A positive call confirms presence."):L("点击类别筛选矩阵，再点一次恢复。软核心不含核心，特有仅出现于一个内群材料。","Select a class to filter the matrix. Click again to reset. Private means present in one ingroup sample.");
    }else if(kind==="panfamily"){
      const f=d.mode, page=20, focus=p.loci[f.focus], nPage=Math.ceil((focus||p.heat).length/page), nCol=Math.ceil(p.materials.length/page);
      const pager=(key,total,what)=>total<2?"":`<div class="rs-inline">${what} <button data-dir="-1" data-axis="${key}" ${f[key]?"":"disabled"}>←</button>${(f[key]||0)+1} / ${total}<button data-dir="1" data-axis="${key}" ${(f[key]||0)+1<total?"":"disabled"}>→</button></div>`;
      filter=`<div class="rs-split pf-focus"><label class="rs-field"><span>${L("查看家族内的位点","Inspect family loci")}</span>
        <select id="rs-focus"><option value="">${L("全部家族汇总","All families")}</option>
        ${p.stats.map(([name],i)=>`<option value="${i}" ${f.focus===i?"selected":""}>${esc(name)}</option>`).join("")}</select></label>
        <div class="rs-inline"><button data-mode="" aria-pressed="${!f.pav}">${L("总拷贝数","Total copies")}</button>
        <button data-mode="pav" aria-pressed="${!!f.pav}">${L("家族存在与缺失","Family presence")}</button>
        </div></div><div class="rs-inline">${pager("row",nPage,focus?L("位点","Loci"):L("家族","Sets"))} ${pager("col",nCol,L("材料","Samples"))}</div>`;
      note=L("问号表示无法判断。家族确认存在时，总拷贝数仍可能因缺测而未知。图形导出当前页，ZIP 含全表和位点分类。","? means unknown. Presence can be known even if dosage is missing. The vector shows this page. ZIP includes all families and group classes.");
      if(focus)note=L("首行为家族汇总，下方为成员位点，按输入顺序保留 "+focus.length+" / "+p.stats[f.focus][1]+" 行。","Family total first, then "+focus.length+" / "+p.stats[f.focus][1]+" loci in input order. ")+note;
    }else if(kind==="rna"){
      filter=`<div class="rs-inline"><button data-mode="" aria-pressed="${!d.mode.chart}">${L("上下调","Up / down")}</button>
      <button data-mode="heat" aria-pressed="${d.mode.chart==="heat"}">${L("响应热图","Response map")}</button></div>`;
      const small=p.lines.some(r=>Math.min(r[2],r[3])<3);
      note=(small?L("部分组不足 3 个重复，请谨慎解释。","Some groups have fewer than three replicates. "):"")+
        L("处理 / 对照 · 每个基因的效应量、原始 P 和两套 BH 结果见 effects.tsv。","Treatment / control · effects.tsv includes raw P and both BH adjustments.");
    }else if(kind==="network"){
      note=p.exploratory?L("探索性结果。请确认总样本数至少 15 且每组至少 8，并复核模块稳定性。这是本项目的提醒条件。","Exploratory. Check sample counts and stability. This project flags totals below 15 or groups below 8."):
        L("达到本项目的样本量提醒线。仍需独立复核模块稳定性，孤立节点已保留。","Sample count check passed. Validate stability independently. Isolates are kept.");
    }else if(kind==="assembly"){
      note=L("以输入序列为统计单位。GC 分母仅含 A、C、G、T。BUSCO 完整比例 C 已含重复部分 D。","By input sequence. GC uses A, C, G and T. Complete BUSCO C includes D.");
    }
    const counts=Object.entries(res.metrics).map(([k,v])=>`<div><strong>${v.toLocaleString()}</strong><span>${local(k)}</span></div>`).join("");
    box.innerHTML=`<div class="rs-kpi">${counts}</div>${filter}
      ${kind==="assembly"&&res.selection?.sources?`<details class="study-source"><summary>${L("评估来源与组装指纹","Assessment sources and hashes")} · ${Object.keys(res.selection.sources).length}</summary>
        ${Object.entries(res.selection.sources).map(([name,v])=>`<p><b>${esc(name)}</b> · ${esc(v.source||L("未注明","Unspecified"))}
          ${v.BUSCO_n?` · BUSCO ${esc(v.BUSCO_lineage||"—")} · n=${esc(v.BUSCO_n)}`:""}</p>${v.assembly_sha256?`<code>SHA-256 · ${esc(v.assembly_sha256)}</code>`:""}`).join("")}
        <small>${L("导入值由原报告提供，比较前请核对版本、测量范围与谱系。","Check versions, measurement scope and lineage in the source reports before comparing.")}</small></details>`:""}
      <figure class="rs-chart">${window.ResearchPlots(kind,p,d.mode)}</figure>
      <p class="rs-caption ${p.exploratory?"rs-caution":""}">${note}</p>
      <div class="rs-actions">${button("zip",L("导出完整结果 ZIP","Export results ZIP"),"primary")}${button("svg",L("保存图形 SVG","Save plot SVG"))}${button("add",t("add_story"))}</div>
      <small>${L("ZIP 含本次输入表与参数，外发前请核对数据权限。","ZIP includes input tables and parameters. Check permissions before sharing.")}</small>
      <details class="rs-data" ${d.open?"open":""}><summary>${L("结果表预览","Result preview")} · ${res.rows.length} / ${res.count}</summary>
      <div class="rs-scroll"><table><thead><tr>${res.columns.map(c=>`<th>${esc(c)}</th>`).join("")}</tr></thead>
      <tbody>${res.rows.map(r=>`<tr>${r.map(v=>`<td>${esc(v??"—")}</td>`).join("")}</tr>`).join("")}</tbody></table></div></details>`;
    if($("rs-focus"))$("rs-focus").onchange=e=>{
      d.mode.focus=e.target.value===""?null:+e.target.value;d.mode.row=0;paint();
      $("rs-focus").focus({preventScroll:true});
    };
    if(kind==="pan"&&p.analyses){
      box.querySelector(".rs-kpi").insertAdjacentHTML("afterend",button("advanced",L("查看进阶分析","Open advanced results"),"primary"));
      $("rs-advanced").onclick=()=>{d.mode.overview=false;paint();};
    }
    if(kind==="panfamily")bindCalls(box,p,d.mode);
    flows(d,box);
    box.querySelector(".rs-data").ontoggle=e=>d.open=e.target.open;
    box.querySelectorAll("[data-filter]").forEach(b=>b.onclick=()=>{
      if(["curve","set","spectrum"].includes(d.mode.chart)){d.mode.chart=p.binary?"pav":"";d.mode.pav=!!p.binary;}
      d.mode.filter=d.mode.filter===b.dataset.filter?"":b.dataset.filter; paint();
    });
    box.querySelectorAll("[data-mode]").forEach(b=>b.onclick=()=>{
      d.mode.chart=b.dataset.mode;d.mode.pav=b.dataset.mode==="pav";if(["curve","set","spectrum"].includes(b.dataset.mode))d.mode.filter="";paint();
    });
    box.querySelectorAll("[data-axis]").forEach(b=>b.onclick=()=>{
      const key=b.dataset.axis;d.mode[key]=(d.mode[key]||0)+Number(b.dataset.dir);paint();
    });
    $("rs-zip").disabled=!!d.busy;
    $("rs-zip").onclick=()=>download(kind,d.data,false);
    $("rs-add").onclick=()=>Story.research(kind,d,plotSnapshot(box),note);
    $("rs-svg").onclick=()=>saveBlob(new Blob([plotSnapshot(box).outerHTML],{type:"image/svg+xml"}),"PhytoFlow_"+kind+(d.demo?"_demo":"")+".svg");
  }
  function plotSnapshot(box){
    const chart=box.querySelector("svg").cloneNode(true);
    if(kind==="panfamily"){
      chart.setAttribute("role","img");
      // Keyboard state and table identifiers belong to the live view, never to a portable plot.
      for(const cell of chart.querySelectorAll("[data-pf-cell]"))cell.replaceWith(...cell.childNodes);
    }
    return chart;
  }
  function bindCalls(box,p,mode){
    const graph=box.querySelector(".rs-chart svg"),cards=document.createElement("div");
    graph.setAttribute("role","group");
    cards.className="pf-call";cards.setAttribute("aria-live","polite");
    graph.closest("figure").after(cards);
    const help=()=>cards.innerHTML=`<small>${L("点选单元格检查判定依据。可用方向键移动。","Select a cell to inspect the call. Move with the arrow keys.")}</small>`;
    help();
    const cells=[...graph.querySelectorAll("[data-pf-cell]")];
    for(const [i,cell] of cells.entries()){
      cell.setAttribute("role","button");cell.setAttribute("tabindex",i?"-1":"0");
      cell.setAttribute("aria-label",cell.querySelector("title").textContent);
    }
    function choose(cell,move){
      if(!cell)return;
      const [row,col]=cell.dataset.pfCell.split(":").map(Number);
      const focus=mode.focus!=null,ix=focus?mode.focus:20*(mode.row||0)+row,j=20*(mode.col||0)+col;
      const [name,,copies,calls]=p.heat[ix], loci=p.loci[ix],total=p.stats[ix][1];
      const [detected,missing,lower]=p.evidence[ix][j],absent=total-detected-missing;
      const locus=focus&&row>0?loci[20*(mode.row||0)+row-1]:null;
      const yes=calls[j]===1, known=calls[j]!==null, count=copies[j];
      const headline=yes?L("家族存在","Family present"):known?L("未检出家族","Family absent"):L("存在状态未知","Presence unknown");
      const reason=yes&&missing?L("已有阳性位点。因其余位点有缺测，剂量只能给出下界。","At least one call is positive. Missing loci leave only a lower bound for dosage."):
        !known?L("未见阳性，但仍有缺测，不能记为缺失。","No positive call yet. Missing calls prevent a claim of absence."):
        yes?L("所有位点均有数值，总数为各位点之和。","Complete calls. The total sums all mapped loci."):
        L("所选位点均观测为零。","All mapped loci were observed as zero.");
      for(const entry of cells){
        entry.setAttribute("tabindex",entry===cell?"0":"-1");
        entry.setAttribute("aria-pressed",String(entry===cell));
      }
      const role=j<p.n?L("内群","Ingroup"):L("外类群，不参与分类","Outgroup, not used for classification");
      const showValue=v=>v==null?L("未知","Unknown"):v;
      cards.innerHTML=`<header><strong>${esc(name)}　/　${esc(p.materials[j])}</strong><span>${role}</span></header>
        <div class="pf-call-stats">
          <strong>${headline}</strong>
          <span>${L("总拷贝数","Copies")} <b>${showValue(count)}</b></span>
          ${count==null?`<span>${L("已观测下界","Lower bound")} <b>${lower}</b></span>`:""}
          <span>${L("阳性位点","Positive")} <b>${detected}</b></span>
          <span>${L("零拷贝","Zero")} <b>${absent}</b></span>
          <span>${L("缺测","Unknown")} <b>${missing}</b></span>
        </div>
        <small>${reason}</small>
        ${locus?`<p>${L("所选位点","Selected locus")} <b>${esc(locus[0])}</b> · ${L("拷贝数","Copies")} ${showValue(locus[2][j])} · ${L("内群分类","Ingroup class")} ${esc(local(locus[1]))}</p>`:""}
        ${!focus?button("trace",L("展开此家族","Inspect loci")):""}`;
      if($("rs-trace"))$("rs-trace").onclick=()=>{
        mode.focus=ix;mode.row=0;paint();
        const ref=box.querySelector('[data-pf-cell="0:'+col+'"]');
        ref?.dispatchEvent(new MouseEvent("click",{bubbles:true}));ref?.focus({preventScroll:true});
      };
      if(move)cell.focus({preventScroll:true});
    }
    graph.onclick=e=>choose(e.target.closest("[data-pf-cell]"),false);
    graph.onkeydown=e=>{
      const current=e.target.closest("[data-pf-cell]");if(!current)return;
      const [r,c]=current.dataset.pfCell.split(":").map(Number);
      const shift={ArrowLeft:[0,-1],ArrowRight:[0,1],ArrowUp:[-1,0],ArrowDown:[1,0],Enter:[0,0]," ":[0,0]}[e.key];
      if(!shift)return;
      e.preventDefault();e.stopPropagation();
      choose(graph.querySelector('[data-pf-cell="'+(r+shift[0])+':'+(c+shift[1])+'"]'),true);
    };
  }
  function saveBlob(blob,name){
    return Story.download(blob,name);
  }
  const repaint=d=>{if(visible(d))paint();};
  // The desktop allows one table analysis at a time. Serialize rapid tab changes
  // and drop pending work when its draft was replaced by a file or format preview.
  let pendingAnalysis=Promise.resolve();
  function enqueueAnalysis(task){
    const next=pendingAnalysis.then(task);
    pendingAnalysis=next.catch(()=>{});
    return next;
  }
  const analysisBody=(k,data)=>JSON.stringify({...data,analysis:k,...(k==="rna"?{unit:"counts"}:{})});
  function payload(k,d,data,template=false){
    if(!template&&d.preparation){
      const {primary,matrix_type,exclude,subset,soft,pan_options}=data;
      return analysisBody(k,{primary,matrix_type,exclude,subset,soft,pan_options});
    }
    return analysisBody(k,{...data,synthetic:template?false:d.demo,public_case:(template||d.real)?(d.real?d.caseKey:k):""});
  }
  async function download(k,data,template){
    const d=draft(); if(d.busy)return;
    d.busy=true; d.error="";d.progress=L("正在生成 ZIP…","Building ZIP…");repaint(d);
    try {
      const study=d.real?d.caseKey:k;
      if(template)data={...defaults(),...await PlantStudies.table(study)};
      const native=Story.native();
      const res=await enqueueAnalysis(()=>fetch("/api/research/"+k+"?export=true"+(native?"&native=true":""),{method:"POST",headers:{"Content-Type":"application/json","X-PhytoFlow-Token":API_TOKEN},body:payload(k,d,data,template)}));
      if(!res.ok)throw Error((await res.json()).detail||res.status);
      if(native){await Story.save(await res.json());return;}
      saveBlob(await res.blob(),"PhytoFlow_"+k+(template?"_example":d.demo?"_demo":"")+".zip");
    }catch(e){d.error=e.message;}
    finally{d.busy=false;d.progress="";repaint(d);}
  }
  async function run(){
    const k=kind,d=draft(); if(d.busy||d.formatOnly)return;
    const rev=d.rev;
    d.started=true; d.busy=true; d.error=""; d.progress=L("正在计算…","Computing…");repaint(d);
    try{
      const res=await enqueueAnalysis(()=>drafts.get(k)===d&&d.rev===rev?
        api("/api/research/"+k,{method:"POST",body:payload(k,d,d.data)}):null);
      if(res&&rev===d.rev){
        d.result=res;
        if(k==="pan"&&res.plot.binary&&!d.mode.chart)d.mode={chart:"pav",pav:true};
      }
    }catch(e){d.error=e.message;}
    finally{d.busy=false;d.progress="";repaint(d);}
  }
  async function loadCounts(d){
    if(d.busy)return;
    const list=$("rs-counts");list.replaceChildren();
    try{
      const jobs=(await api("/api/jobs")).filter(j=>j.status==="completed"&&j.config.plugin_id==="plant-rnaseq");
      if(!jobs.length)list.textContent=L("暂无已完成的双组任务","No completed two-group jobs");
      for(const job of jobs){
        const link=document.createElement("button");
        link.type="button";link.textContent=job.config.job_name+" · "+job.job_id;list.append(link);
        link.onclick=async()=>{
          if(d.busy||(!studyDraft(d)&&d.data.primary&&!confirm(L("替换当前计数与分组？","Replace counts and design?"))))return;
          d.busy=true;d.error="";d.progress=L("正在读取任务…","Loading job…");repaint(d);
          try{
            const {primary,secondary,control,demo}=await api("/api/research/rna/"+encodeURIComponent(job.job_id));
            d.data={...defaults(),primary,secondary,control};
            d.demo=demo;d.real=false;dirty(d);
          }catch(e){d.error=e.message;}
          finally{d.busy=false;d.progress="";if(visible(d))show();}
        };
      }
    }catch(e){list.textContent=e.message;}
  }
  async function fromFit(fit,module="",review=null,plotIfCurrent=null){
    if(!plotIfCurrent&&!replaceOK("network"))return;
    const m=fit.meta;
    const data={primary:review?.primary||fit.primary,secondary:fit.secondary,module,groups:Object.values(m.groups).join(", "),
      hub:m.settings.hub,weight:m.settings.weight,fit_origin:{rule:fit.summary.rule,trait:review?.trait||m.settings.target,original_trait:m.settings.target,
        power:fit.summary.power,policy:m.settings.edge_policy,passing:fit.summary.passing_edges,exported:fit.summary.exported_edges,min_weight:m.settings.weight}};
    if(plotIfCurrent){
      // Reuse the filter without replacing the user's network draft.
      const res=await enqueueAnalysis(()=>api("/api/research/network",{method:"POST",body:analysisBody("network",{...data,synthetic:m.synthetic})}));
      if(plotIfCurrent()&&current==="research"&&networkMode==="fit")return plotNetwork(data,res.plot.strongest.slice(0,60),false,m.synthetic);
      return;
    }
    const d=fresh("network",false);d.demo=m.synthetic;
    Object.assign(d.data,data);
    networkMode="filter";d.started=true;drafts.set("network",d);show();
    $("rs-form").scrollIntoView({block:"center"});
    await run();
  }
  function plotNetwork(data,edges,visible,demo){
    if(!edges.length)throw Error(L("当前筛选没有可绘制的 TOM 边。","No TOM edges passed this filter."));
    const origin=data.fit_origin, module=data.module.trim()||"All modules", trait=origin?.trait||"unspecified";
    const revised=origin?.original_trait&&origin.trait!==origin.original_trait;
    const rule=origin?" · β "+origin.power+" "+({manual:"manual",first_eligible:"first eligible",exploratory_fallback:"exploratory fallback"})[origin.rule]:"";
    const strategy=(visible?"Visible ":"Top ")+edges.length;
    const fit=(revised?" (recalc.)":"")+rule;
    const suffix=fit+" · TOM ≥ "+data.weight+" · "+strategy+(visible?" (candidate + degree)":" by weight");
    // Keep the exact threshold and the GS source within Studio's 120-character limit.
    const limit=120-(demo?"Synthetic · ".length:0);
    let title="WGCNA · "+module+" · GS "+trait+suffix;
    if(Array.from(title).length>limit){
      const short=fit+" · TOM≥"+data.weight+" · "+strategy;
      const room=limit-"WGCNA ·  · GS ".length-short.length;
      const clip=(value,other)=>FitPlots.vector.clip(value,Math.max(Math.floor(room/2),room-Array.from(other).length));
      title="WGCNA · "+clip(module,trait)+" · GS "+clip(trait,module)+short;
    }
    const rows=[["source","target","weight"],...edges.map(r=>r.slice(0,3))];
    const labels=Math.min(40,new Set(edges.flatMap(([a,b])=>[a,b])).size);
    return window.BioCharts.openResearch("interaction_network",rows,{directed:false,wgcna:true,labels,title},demo);
  }
  function networkActions(d,p){
    const cap=p.strongest.length, n=Math.min(d.mode.top||60,cap);
    const choices=[...new Set([30,60,100,150,200,cap].filter(v=>v<=cap))];
    const module=d.data.module.trim()||L("全部模块","All modules");
    return `<small>${esc(module)} · TOM ≥ ${d.data.weight} · ${L("可见子网按候选、度数优先，含 ","Visible subgraph prioritizes candidates and degree, with ")}${p.edges.length}
      ${L(" 条边。最强边按筛选后全部导出边的权重降序选取。工坊只绘制所选边及其端点。无向共表达不代表调控方向。"," edges. Top N ranks all filtered export edges by descending weight. Studio plots only these edges and their endpoints. Undirected co-expression does not imply regulatory direction.")}</small>
      <div class="rs-actions">
        ${p.edges.length?button("studio-visible",L("将当前可见子网送入绘图工坊","Visible subgraph → Studio"),"primary"):""}
        ${cap?`<label class="rs-inline">${L("边数","Edges")} <select id="rs-top-edges">${choices.map(v=>`<option ${v===n?"selected":""}>${v}</option>`).join("")}</select></label>
          ${button("studio",L("最强 TOM 边 → 绘图工坊","Top N TOM edges → Studio"))}`:L("没有符合条件的边。","No edges passed the filter.")}
      </div>`;
  }
  // The ordinary summary plots stay available. These links pass complete
  // measurements, sufficient counts or the explicitly selected matrix page.
  function plantPlot(k,d,p){
    const metrics=d.result.metrics;
    if(k==="assembly" && metrics.assemblies<=10 && metrics.sequences<=160000){
      return {id:"assembly_nx",label:L("全量片段 · Nx 与 Lx","All sequences · Nx and Lx"),
        data:()=>d.data.primary,options:{title:"Assembly continuity from sequence lengths"}};
    }
    if(k==="family" && metrics.members>0 && metrics.members<=80000 && p.species.filter(s=>s[2]>0).length<=10){
      return {id:"ecdf",label:L("全表成员 · 蛋白长度累积分布","All members · protein length ECDF"),
        data:()=>d.data.primary,options:{xlabel:"Protein length (aa)",title:"Member lengths by reference · all observed proteins"}};
    }
    if(k==="pan" && p.occupancy?.some(n=>n>0)){
      return {id:"pan_core_curve",label:L("完整内群记录 · 泛与核心期望","Complete ingroup records · pan/core expectation"),
        data:()=>[["occupancy","families","genomes"],...p.occupancy.map((n,i)=>[i+1,n,p.n])],
        options:{title:"Pan and core · complete groups detected in the ingroup"}};
    }
    if(k==="panfamily"){
      const start=20*(d.mode.row||0), first=20*(d.mode.col||0), focus=p.loci[d.mode.focus];
      const materials=p.materials.slice(first,first+20);
      const page=(focus||p.heat).slice(start,start+20);
      if(!page.some(r=>r[2].slice(first,first+20).some(v=>v!=null)))return null;
      return {id:"annotated_matrix",label:focus?L("本页位点 · 拷贝数注释矩阵","Loci on this page · annotated copies"):
        L("本页家族 · 拷贝数注释矩阵","Families on this page · annotated copies"),
        data:()=>[["row","column","value","row_group","col_group"],
          ...page.flatMap(r=>materials.map((s,j)=>[r[0],s,r[2][first+j]??"",r[1],first+j<p.n?"Ingroup":"Outgroup"]))],
        options:{row_z:false,title:focus?"Locus copy number · displayed loci and materials":"Family copy number · displayed families and materials"}};
    }
    if(k==="rna" && p.lines.some(r=>r[5]||r[6])){
      return {id:"categorical_chord",label:L("非零上下调计数 · 弦图","Nonzero DE counts · chord diagram"),
        data:()=>[["source","target","weight"],...p.lines.flatMap(r=>[[r[0],"Up",r[5]],[r[0],"Down",r[6]]]).filter(r=>r[2]>0)],
        options:{ribbon_color:"target",title:"DE memberships vs "+p.lines[0][1].slice(0,32)+" · global BH < "+d.data.alpha+" · |log2FC| ≥ "+d.data.effect}};
    }
    return null;
  }
  function flows(d,box){
    const k=kind, p=d.result.plot, f=drafts.get("family");
    const refs=k==="rna"&&f?.result&&f.demo===d.demo&&!f.busy?f.result.plot.species.filter(r=>r[2]>0):[];
    const options=v=>v.map(s=>`<option value="${esc(s)}">${esc(s)}</option>`).join("");
    const b=button;
    const chart={
      assembly:L("Nx 曲线","Nx curves"),pan:L("泛与核心累积曲线","Pan/core curves"),family:L("成员数","Member counts"),
      panfamily:d.mode.focus!=null?L("当前页位点的内群检出状态","Ingroup calls for displayed loci"):L("本页家族的内群检出状态","Ingroup calls for displayed families"),
      rna:L("差异基因数","DE counts")
    }[k];
    const plant=plantPlot(k,d,p);
    const note=d.data.fit_origin;
    const el=document.createElement("section");el.className="rs-flow";
    el.innerHTML=`<strong>${L("继续分析","Continue with results")}</strong>
      ${note?`<p class="rs-caption rs-caution">WGCNA · ${esc(note.trait)}${note.original_trait&&note.trait!==note.original_trait?L("（重算 GS，原始目标 "," (GS recalculated, fitted target ")+esc(note.original_trait)+")":""} · β ${+note.power} · ${esc(FitPlots.rule(note.rule))} · ${esc(note.policy)} · TOM ≥ ${note.min_weight} · ${note.exported} / ${note.passing}
      ${L("条边已转入。度数及孤立节点仅代表导出子图。","edges transferred. Degree and isolates describe this subgraph only.")}</p>`:""}
      ${k==="network"?networkActions(d,p):`<div class="rs-actions">${b("studio",L("送入绘图工坊 · ","Studio · ")+chart)}
      ${plant?b("plant-plot",L("绘图工坊 · ","Studio · ")+plant.label):""}
      ${k==="pan"&&!d.preparation&&!p.binary_only?b("to-evolution",L("拷贝数 → 比较进化","Copy counts → Evolution"))+b("to-pf",L("拷贝表与外类群 → 泛基因家族","Counts & outgroups → Pan-families")):""}
      ${k==="family"?b("go-rna",L("与同版转录组联查","Join with matching RNA")):""}
      ${k==="rna"?b("wgcna",L("计数与分组 → WGCNA","Counts and design → WGCNA")):""}</div>`}
      ${k==="panfamily"?`<small>${L("按本页各行汇总全部内群，区分检出、未检出和未知。外类群不计入。","All ingroup materials per displayed row. Present, absent and unknown are kept separate. Outgroups excluded.")}</small>`:""}
      ${k==="pan"?`<small>${d.preparation?L("本次按材料比较。计数不自动转入物种进化或剂量分析。","These materials stay separate from species phylogeny and dosage analysis."):p.binary_only?L("存在／缺失记录不能推断拷贝数。仅含二元值的输入不转入进化或家族分析。","Presence alone cannot establish copy number. Binary-only tables cannot be transferred."):
        L("比较进化沿用目标同源群和外类群，传入完整行列。图中高亮类别只用于预览。","Evolution uses target group IDs and outgroups, with all columns. Class highlighting is for preview only.")}</small>`:""}
      ${k==="family"?`<label class="rs-field"><span>${L("联查物种 · 按同版基因 ID 匹配","Reference for matching gene IDs")}</span>
        <select id="rs-family-ref"><option value="">${L("稍后选择参考","Choose later")}</option>${options(p.species.filter(r=>r[2]>0).map(r=>r[0]))}</select></label>
        <small>${L("保留成员及参考选择，在多处理比较中核对物种、注释版本和未匹配项。","Keep members and reference. Check the species, annotation release and unmatched genes in Multiple treatments.")}</small>`:""}
      ${k==="rna"?`<div class="rs-split">
        <label class="rs-field"><span>${L("比较 · 全局 BH","Contrast · global BH")}</span><select id="rs-contrast">${options(p.groups)}</select></label>
        <label class="rs-field"><span>${L("家族参考 · 可选","Family reference · optional")}</span><select id="rs-ref"><option value="">${L("仅差异结果","Fit only")}</option>${options(refs.map(r=>r[0]))}</select></label></div>
        <small>${refs.length?L("请确认物种、注释版本及 ID 一致，同名不能证明是同一基因。","Verify reference and IDs. Reused labels cannot establish gene identity."):L("先在多物种家族中计算同类型数据，便可附带一份参考。","Compute the matching family table first to include one reference.")}</small>
        <div class="rs-actions">${b("evidence",L("全量基因 → 基因证据","All genes → Gene evidence"))}</div>`:""}
      <small class="rs-error" role="status"></small>`;
    box.querySelector(".rs-data").before(el);
    const bind=(id,fn)=>{
      const btn=$("rs-"+id);if(!btn)return;
      btn.disabled=!!d.busy;
      btn.onclick=async()=>{
        const msg=el.querySelector("[role=status]");
        btn.disabled=true;msg.textContent="";
        try{await fn();}
        catch(e){msg.textContent=e.message;}
        finally{btn.disabled=false;}
      };
    };
    if(plant)bind("plant-plot",()=>window.BioCharts.openResearch(plant.id,plant.data(),plant.options,d.demo));
    bind("to-pf",usePan);
    bind("to-evolution",async()=>{
      const columns=p.totals.map(t=>t[0]);
      const preview=columns.slice(0,8).join(", ")+(columns.length>8?" …":"");
      const rows=Object.values(p.classes).reduce((s,n)=>s+n,0);
      const ask=L("请确认每列代表一个不同物种，数值为实测基因拷贝数。同种材料请留在泛基因组工作台。","Confirm one distinct species per column and measured gene copies. Keep accessions of one species in Pan-genome.");
      const replace=window.Evolution.inputs.E.result?L("将替换当前进化视图，未保存的改动会丢失。","This replaces the current evolution view, including unsaved edits."):"";
      if(!confirm([ask,rows+" × "+columns.length+" · "+preview,replace].filter(Boolean).join("\n\n")))return;
      d.busy=true;
      try{
        const {pan_options,...matrix}=d.data;
        await window.Evolution.fromPan({...matrix,synthetic:d.demo,analysis:"pan",public_case:d.real?d.caseKey:""},()=>visible(d));
      }finally{d.busy=false;}
    });
    if(k==="family"){
      $("rs-family-ref").value=d.reference||"";
      $("rs-family-ref").onchange=e=>{d.reference=e.target.value;};
    }
    if(k==="rna"){
      const ref=$("rs-ref"),contrast=$("rs-contrast");
      if(refs.some(r=>r[0]===f.reference))ref.value=f.reference;
      const clearMessage=()=>{el.querySelector("[role=status]").textContent="";};
      ref.disabled=contrast.disabled=!!d.busy;
      ref.onchange=()=>{clearMessage();if(f&&refs.length)f.reference=ref.value;};
      if(p.groups.includes(d.mode.contrast))contrast.value=d.mode.contrast;
      contrast.onchange=()=>{clearMessage();d.mode.contrast=contrast.value;};
    }
    bind("go-rna",()=>go("rna"));
    bind("wgcna",()=>{
      if(window.Coexpression.take(d.data,d.demo)){networkMode="fit";go("network");$("wc-panel").scrollIntoView({block:"start"});}
    });
    bind("evidence",async()=>{
      const condition=$("rs-contrast").value,reference=$("rs-ref").value;
      const payload={rna:{...d.data,synthetic:d.demo},condition,species:reference};
      if(reference)payload.family={...f.data,synthetic:f.demo};
      const cfg={condition,reference,control:d.data.control,alpha:d.data.alpha,effect:d.data.effect,demo:d.demo};
      // A family draft or reference can change in another workspace while the request runs.
      const revision=f?.rev;
      const currentSelection=()=>visible(d)&&(!reference||
        (drafts.get("family")===f&&f.rev===revision&&f.reference===reference));
      let failure="";
      d.busy=true;d.error="";d.progress=L("按全部比较重算 BH 并核对基因…","Recomputing all comparisons and checking IDs…");repaint(d);
      try{
        const data=await api("/api/research-transfer/evidence",{method:"POST",body:JSON.stringify(payload)});
        if(!currentSelection())return;
        if(data.family&&data.total!==data.matched&&!confirm(L("只匹配到 ","Matched ")+data.matched+" / "+data.total+L(" 个成员，仍按精确 ID 继续？"," members. Continue with exact IDs?")))return;
        await window.Evidence.openResearch(data,cfg);
      }catch(e){failure=e.message;}
      finally{
        d.busy=false;d.progress="";repaint(d);
        // Repaint replaces the action row. Keep this diagnostic next to the relevant controls.
        if(failure&&currentSelection())$("rs-output").querySelector(".rs-flow [role=status]").textContent=failure;
      }
    });
    if(k==="network"){
      const count=$("rs-top-edges");
      if(count)count.onchange=()=>{d.mode.top=+count.value;};
      bind("studio-visible",()=>plotNetwork(d.data,p.edges,true,d.demo));
      bind("studio",()=>plotNetwork(d.data,p.strongest.slice(0,+count.value),false,d.demo));
      return;
    }
    bind("studio",async()=>{
      const bar={show_points:false,show_sig:false,err_type:"none"};
      let id="grouped_bar",settings=bar,rows;
      if(k==="panfamily"){
        const focus=p.loci[d.mode.focus],start=20*(d.mode.row||0);
        const view=(focus||p.heat).slice(start,start+20);
        rows=[["x","y","group"]];
        for(const row of view){
          const values=row[focus?2:3].slice(0,p.n);
          const yes=values.filter(v=>v>0).length,unknown=values.filter(v=>v===null).length;
          rows.push([row[0],yes,"Present"],[row[0],p.n-yes-unknown,"Absent"],[row[0],unknown,"Unknown"]);
        }
        settings={...bar,ylabel:"Ingroup materials",title:(focus?"Locus":"Family")+" calls · n = "+p.n};
      }else if(k==="family"){
        rows=[["x","y"],...p.species.map(r=>[r[0],r[2]])];settings={...bar,ylabel:"Members"};
      }else if(k==="rna"){
        rows=[["x","y","group"],...p.lines.flatMap(r=>[[r[0],r[5],"Up"],[r[0],r[6],"Down"]])];settings={...bar,ylabel:"Genes",title:"vs "+d.data.control+" · global BH"};
      }else{
        id="line_area";settings={area_fill:false,markers:false};
        if(k==="assembly"){
          rows=[["x","y","group"],...p.curves.flatMap(([name,curve])=>curve.map((y,i)=>[i+1,y/1e6,name]))];
          settings={...settings,step:true,n50:true,title:"Assembly continuity",xlabel:"Cumulative assembly length (%)",ylabel:"Nx (Mb)"};
        }else{
          rows=[["x","y","group"],...p.curve.flatMap(([x,a,c])=>[[x,a,"Pan"],[x,c,"Core"]])];
          settings={...settings,xlabel:"Materials",ylabel:"Expected groups"};
        }
      }
      await window.BioCharts.openResearch(id,rows,settings,d.demo);
    });
  }
  function readSequences(files,d){
    return new Promise((resolve,reject)=>{
      const worker=d.worker=new Worker("/static/research_fasta.js");
      d.stop=()=>reject(Error(L("读取已停止","Read cancelled")));
      worker.onerror=()=>reject(Error(L("无法启动读取线程","Worker unavailable")));
      worker.onmessage=({data})=>{
        if(data.error)reject(Error(data.error));
        else if(data.progress){d.progress=data.progress;repaint(d);}
        else resolve(data.text);
      };
      worker.postMessage(files);
    });
  }
  async function readDraft(file){
    if(file.size>64*1024**2)throw Error("Maximum 64 MiB");
    return api("/api/research-transfer/restore",{method:"POST",headers:{"Content-Type":"application/octet-stream"},body:file});
  }
  async function importFiles(k,d,target,files){
    d.busy=true;d.error="";d.progress=L("正在读取…","Reading…");repaint(d);
    try{
      const f=files[0];
      if(target==="restore"){
        const data=await readDraft(f);
        if(data.analysis!==k)throw Error(L("请在对应分析页恢复此文件，或在研究首页打开。","Restore in the matching tool or use Research home."));
        d.data=Object.fromEntries(Object.keys(defaults()).map(key=>[key,data[key]]));
        if(k==="pan"&&data.pan_options)d.data.pan_options=data.pan_options;
        if(k==="network"&&data.fit_origin)d.data.fit_origin=data.fit_origin;
        d.demo=data.synthetic;d.real=!!data.public_case;d.caseKey=data.public_case||k;
      }else{
        if(target!=="sequence"&&f.size>24*1024**2)throw Error("Maximum 24 MiB");
        const text=target==="sequence"?await readSequences(files,d):new TextDecoder("utf-8",{fatal:true}).decode(await f.arrayBuffer());
        if(studyDraft(d))d.data=defaults();
        d.real=false;
        d.data[target==="sequence"?"primary":target]=text;
        delete d.data.fit_origin;
        d.demo=false;
      }
      if(target==="primary"||target==="restore")delete d.preparation;
      dirty(d);
    }catch(e){d.error=e.message;}
    finally{
      d.worker?.terminate();d.worker=null;d.stop=null;d.busy=false;d.progress="";
      if(visible(d))show();
    }
  }

  // A foreground queue submits one explicit, real M2 job at a time. It never
  // retains credentials or proceeds to a new species after failure or reload.
  const batch={plan:"",hmm:"",members:"",progress:"",running:false,stop:false,open:false};
  function batchForm(){
    return `<details class="rs-batch" ${batch.open?"open":""}><summary>${L("批量鉴定与已有任务","Batch identification & jobs")}</summary>
    <small>${L("按物种串行提交到本机，需 hmmsearch。沿用单物种页高级参数，使用下面的共同 HMM，不关联表达任务。大基因组建议逐个用 SSH 运行后合并。","Local queue requires hmmsearch. Uses family advanced settings and a shared HMM, without expression links. For large genomes, run SSH jobs separately and merge.")}</small>
    <label class="rs-field"><span>${L("共同 HMM 路径","Shared HMM path")}</span>
    <input id="rs-hmm" value="${esc(batch.hmm)}" placeholder="PF03106.hmm"></label>
    <label class="rs-field"><span>${L("每行 物种、FASTA 路径、GFF 路径，Tab 分隔","Species, FASTA path, GFF path · tab separated")}</span>
    <textarea id="rs-plan" rows="3" placeholder="SpA&#9;A.fa&#9;A.gff3&#10;SpB&#9;B.fa&#9;B.gff3" wrap="off">${esc(batch.plan)}</textarea></label>
    <div class="rs-actions">${button("queue",L("开始本机队列","Start local queue"))}${button("halt",L("停止后续提交","Stop queue"))}</div>
    <div id="rs-queue-info" role="status"></div>
    <small>${L("关闭窗口后不再提交后续物种。已提交任务在「任务与结果」中管理。","Keep this window open. Submitted jobs are managed in Jobs & results.")}</small>
    <label class="rs-field"><span>${L("合并已完成任务 · 物种与任务 ID","Join completed jobs · species and job ID")}</span>
    <textarea id="rs-pairs" rows="3" placeholder="SpA   pf_…&#10;SpB   pf_…" wrap="off">${esc(batch.members)}</textarea></label>
    <div class="rs-actions">${button("recent",L("选择任务","Choose jobs"))}${button("merge",L("填入成员表","Load members"))}</div><div id="rs-jobs"></div></details>`;
  }
  function statusBatch(){
    if(current!=="research"||kind!=="family")return;
    $("rs-queue-info").textContent=batch.progress;
    for(const key of ["hmm","plan","queue","pairs","merge","recent"])$("rs-"+key).disabled=batch.running;
    $("rs-halt").disabled=!batch.running||batch.stop;
    $("rs-pairs").value=batch.members;
  }
  function pairs(text,columns){
    const lines=keyList(text).map(s=>s.split(columns===3?/\t/:/\s+/).map(v=>v.trim()));
    if(lines.length<2||lines.length>32||lines.some(r=>r.length!==columns||r.some(x=>!x)||!/^[\p{L}\p{N}_.-]{1,48}$/u.test(r[0]))||
      new Set(lines.map(r=>r[0])).size!==lines.length||new Set(lines.map(r=>r.slice(1).join("\t"))).size!==lines.length)
      throw Error(L("需要 2–32 个不同物种和独立输入，物种名请勿含空格。","Provide 2–32 distinct species and unique inputs. No spaces in species names."));
    return lines;
  }
  async function queue(){
    if(batch.running)return;
    batch.running=true;statusBatch();
    try{
      const plan=pairs(batch.plan,3);
      if(!batch.hmm.trim())throw Error(L("请填写 HMM 路径","Provide an HMM path"));
      const info=await api("/api/research/resources");
      if(!info.hmmsearch)throw Error(L("本机未找到 hmmsearch。请配置 HMMER，或在服务器完成鉴定后合并。","hmmsearch missing. Install HMMER or merge existing SSH results."));
      const cfg=collectGeneFamilyConfig();
      if(!confirm(L("将串行启动本机家族鉴定，物种数为 ","Start serial local identification for this many species · ")+plan.length+"?"))return;
      batch.running=true;batch.stop=false;batch.members="";
      for(const [sp,fa,gff] of plan){
        if(batch.stop)break;
        batch.progress=sp+" · "+L("提交中","Submitting"); statusBatch();
        const jobConfig={...cfg,input_type:"fastq",execution_mode:"local",server_profile_id:null,
          job_name:sp+"_"+cfg.family_prefix,genome_fasta:fa,annotation_gff:gff,hmm_profile:batch.hmm.trim(),
          linked_rnaseq_job_id:"",linked_tpm_matrix:"",seed_protein_fasta:"",upload_local_inputs:false,tree_method:"upgma_local"};
        let job=await api("/api/jobs",{method:"POST",body:JSON.stringify(jobConfig)});
        while(["running","queued"].includes(job.status)){
          batch.progress=sp+" · "+job.job_id+" · "+job.status;statusBatch();
          await new Promise(resolve=>setTimeout(resolve,2000));
          job=await api("/api/jobs/"+encodeURIComponent(job.job_id));
        }
        if(job.status!=="completed")throw Error(sp+" · "+job.status+" · "+(job.error||job.job_id));
        batch.members+=(batch.members?"\n":"")+sp+"\t"+job.job_id;
      }
      batch.progress=batch.stop?L("已停止后续提交","Queue stopped"):L("已完成，可填入成员表","Completed. Load members to compare.");
    }catch(e){batch.progress=e.message;}
    finally{batch.running=false; statusBatch();}
  }
  async function mergeJobs(){
    const d=draft(); if(d.busy||batch.running)return;
    if(!studyDraft(d)&&d.data.primary&&!confirm(L("用所选任务替换成员表并清空旧的外类群设置？","Replace members and clear old outgroup settings?")))return;
    d.busy=true;d.error="";d.progress=L("正在读取成员表…","Reading jobs…");paint();
    try{
      const jobs=pairs(batch.members,2);
      let text="species\tgene_id\tlength_aa\tpi\tmw_kda\tchrom\n";
      const zero=[], origins=new Set();
      for(const [sp,id] of jobs){
        const r=await api("/api/research/family/"+encodeURIComponent(id)+"?species="+encodeURIComponent(sp));
        origins.add(r.demo);if(r.rows)text+=r.rows;else zero.push(sp);
        if(text.length>20000000)throw Error("Table too large");
      }
      if(origins.size>1)throw Error(L("不能混合演示和实际任务","Cannot mix demo and custom jobs"));
      if(zero.length===jobs.length)throw Error(L("所有物种均无命中","No species have hits"));
      d.data={...defaults(),primary:text,secondary:zero.join("\n")};
      d.demo=origins.has(true);d.real=false;dirty(d);batch.open=false;
    }catch(e){d.error=e.message;}
    finally{d.busy=false;d.progress="";if(visible(d))show();}
  }
  function bindBatch(){
    root.querySelector(".rs-batch").ontoggle=e=>batch.open=e.target.open;
    $("rs-hmm").oninput=e=>batch.hmm=e.target.value;
    $("rs-plan").oninput=e=>batch.plan=e.target.value;
    $("rs-pairs").oninput=e=>batch.members=e.target.value;
    $("rs-queue").onclick=queue;
    $("rs-halt").onclick=()=>{batch.stop=true;statusBatch();};
    $("rs-merge").onclick=mergeJobs;
    $("rs-recent").onclick=async()=>{
      const box=$("rs-jobs");
      try{
        const jobs=(await api("/api/jobs")).filter(j=>j.status==="completed"&&j.config.plugin_id==="plant-gene-family");
        box.replaceChildren();
        if(!jobs.length)box.textContent=L("暂无已完成的家族任务","No completed family jobs");
        for(const j of jobs){
          const b=document.createElement("button");b.type="button";b.textContent=j.config.job_name+" · "+j.job_id;
          b.onclick=()=>{
            if(batch.running||batch.members.includes(j.job_id))return;
            batch.members+=(batch.members.trim()?"\n":"")+"Sp"+(keyList(batch.members).length+1)+"\t"+j.job_id;
            statusBatch();
          };
          box.append(b);
        }
      }catch(e){box.textContent=e.message;}
    };
    statusBatch();
  }
  root.addEventListener("click",e=>{
    const b=e.target.closest("button");if(!b)return;
    if(b.dataset.target)switchView(b.dataset.target);
    if(b.dataset.tab&&kind!==b.dataset.tab)go(b.dataset.tab);
  });
  function languageChanged(){trail();if(current==="research")show();}
  // A toolbar route never combines a previous demo table with incoming user data.
  async function accept(k,data={},sequences=null){
    if(k==="fit"){
      if(Coexpression.take(data,false)){networkMode="fit";go("network");}
      return;
    }
    if(k==="restore-fit"){
      networkMode="fit";go("network");
      await FitLocation.restore(data);
      return;
    }
    if(data instanceof File){
      data=await readDraft(data);
      if(k!=="restore"&&data.analysis!==k)throw Error("Analysis mismatch");
      k=data.analysis;
    }
    if(!["assembly","pan","panfamily","rna","family","network"].includes(k))throw Error("Unknown analysis");
    const previous=drafts.get(k);
    const autoStudy=data.format_only&&(previous?.loadingStudy||previous?.real);
    if(!autoStudy&&!replaceOK(k))return;
    const d=fresh(k,false);
    d.started=true;d.demo=data.synthetic===true;d.real=!!data.public_case;d.caseKey=data.public_case||k;
    d.formatOnly=data.format_only===true;
    for(const key of Object.keys(defaults()))if(Object.hasOwn(data,key))d.data[key]=data[key];
    if(k==="pan"&&data.pan_options)d.data.pan_options=data.pan_options;
    if(k==="pan"&&d.data.matrix_type==="presence")d.mode={chart:"pav",pav:true};
    if(k==="network"){
      if(data.fit_origin)d.data.fit_origin=data.fit_origin;
      networkMode="filter";
    }
    drafts.set(k,d);go(k);
    if(sequences)await importFiles(k,d,"sequence",sequences);
  }
  async function preview(k){
    if(k==="quality"){go(k);return GenomeQC.reference();}
    if(k==="network"){
      networkMode="fit";go(k);await Coexpression.example();return;
    }
    if(!replaceOK(k))return;
    drafts.set(k,fresh(k,true));go(k);
  }
  return {show,languageChanged,navigate,accept,fromPanPrep,preview,updateCapacity:assess,get kind(){return kind;}};
})();
