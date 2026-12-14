/* Local, per-session research drafts. No automatic job submission or persistent input storage. */
window.Research = (() => {
  "use strict";
  const root = $("view-research");
  const zh = () => state.lang==="zh";
  const L = (a,b) => zh()?a:b;
  const kinds=["assembly","pan","family","rna","network"];
  const title=k=>({
    assembly:L("组装与注释","Assembly & annotation"),
    pan:L("泛基因组与泛家族","Pan-genome & family"),
    family:L("多物种家族","Multi-species family"),
    rna:L("多处理比较","Multiple treatments"),
    network:L("共表达网络","Co-expression")
  }[k]);
  const fieldNames=()=>({
    assemblies:"组装数",sequences:"序列数",with_QC:"附评估表",ingroup:"内群",outgroup:"外类群",groups:"所选同源群",uncertain:"待核查",
    species:"物种 / 参考份数",members:"成员数",samples:"样本数",genes:"基因数",comparisons:"处理对照比较",tested_pairs:"已检验项",nodes:"节点",
    edges:"边",candidates:"候选节点",isolates:"孤立点",core:"核心",soft:"软核心",shared:"其他共有",private:"特有",absent:"内群全零"
  });
  const local=k=>zh()?fieldNames()[k]||k:k==="species"?"References":k.replaceAll("_"," ");
  const keyList=(value)=>value.split(/\r?\n/).map(x=>x.trim()).filter(Boolean);
  const summary=(k)=>({
    assembly:L("比较每一份组装的连续性，再对照完整度和功能注释覆盖率。","Compare assembly continuity, completeness and annotation coverage."),
    pan:L("从同源群拷贝数表查看 PAV、核心集和指定家族的材料分布。","Explore presence, copy number, core sets and selected groups across materials."),
    family:L("同一目标家族按物种比较成员数量、蛋白长度和定位情况。","Compare membership, protein length and location in one target family."),
    rna:L("按同一对照分别比较盐、热或不同浓度等处理，保留各比较的检验范围。","Screen each treatment against a shared control with explicit test sets."),
    network:L("用表达矩阵建网，或导入 WGCNA 节点与 TOM 边，筛选候选并导出 Gephi 网络。","Fit WGCNA or import nodes and TOM edges, then filter and export to Gephi.")
  }[k]);
  const hints=(k)=>({
    assembly:[L("本机读取","Local input"),L("可批量读取未压缩 FASTA 或 .fai。文件名去扩展名后为 assembly。索引只有长度，GC 与 N 留空。","Select uncompressed FASTA or .fai files. File stems are assembly IDs. Index files have no GC or N counts."),
      L("长读长组装、Hi-C 挂载、重复序列与基因预测需另行评估峰值内存和临时磁盘，建议在服务器完成，带回结果表。这里不启动组装器。","Plan peak RAM and scratch storage for assembly, Hi-C and annotation on a server. Bring back summaries. No assembler is launched.")],
    pan:[L("材料与外类群","Materials & outgroups"),L("支持 OrthoFinder 的 Orthogroups.GeneCount.tsv。最后一列 Total 可选。缺测用 NA，0 表示已确认未检测到。","Use Orthogroups.GeneCount.tsv with optional final Total. Mark unknowns NA and observed zeroes 0."),
      L("仅对完整且在内群检出的行计算累积曲线。分类来自基因内容表，不等同于结构变异、图泛基因组构建或祖先得失推断。","Curves use complete rows present in the ingroup. This is gene content, not SV calling, graph assembly or ancestral inference.")],
    family:[L("同一目标家族","One target family"),L("可合并多次家族任务，或提供 species、gene_id、length_aa。pi、mw_kda、chrom 可选。","Merge family jobs or supply species, gene_id and length_aa. Optional pi, mw_kda and chrom."),
      L("按物种或参考版本与基因 ID 组合分组，不同版本不代表独立物种。请统一筛选标准、家族和异构体口径。数量差异不能直接解释为扩张或收缩。","References need distinct labels and may represent the same species. Match domains and isoform policies. Counts alone cannot establish expansion or loss.")],
    rna:[L("独立样本","Independent samples"),L("上传整数基因计数和 sample、condition 分组表。支持 2–13 组。每组建议至少 3 个生物学重复。","Integer gene counts and a sample, condition design. Use 2–13 groups and preferably ≥3 biological replicates per group."),
      L("复用本地 M1 Python 调节 t 检验。各比较独立归一化，汇总采用全局 BH。任一侧不足 2 个重复仅描述。配对、批次、交互或时间趋势需另建模型。","Independent M1 Python moderated t fits, global BH summary. Fewer than two replicates on either side gives descriptive values only. No pairing, batch or time model.")],
    network:[L("外部结果","Imported results"),L("节点表需 gene_id、module、GS、MM，可附 log2FC、family。边表需 Source、Target、Weight，每对仅一条无向边。","Nodes require gene_id, module, GS and MM, optional log2FC and family. Use one undirected Source, Target, Weight edge per pair."),
      L("可使用上方建网结果或外部表格。GS 与 MM 需对应同一性状与所属模块。候选筛选不表示调控关系或统计显著。","Use the fitted network above or import external tables. Use matched trait and module statistics. Candidates do not imply regulation or significance.")]
  }[k]);
  const defaults=()=>({primary:"",secondary:"",exclude:"",subset:"",control:"",source:"reference",soft:0.95,weight:0.1,hub:0.8,groups:"",module:"",alpha:0.05,effect:1});
  function example(k){
    const data=defaults();
    const rows=arr=>arr.map(r=>r.join("\t")).join("\n");
    const materials=["A01","A02","A03","B01","B02","B03","C01","C02","C03","C04","Out"];
    if(k==="assembly"){
      data.primary=rows([["assembly","sequence","length","GC_bp","ACGT_bp","N_bp"],
        ...["A01","A02","B01"].flatMap((a,j)=>Array.from({length:14+j*3},(_,i)=>{
          const n=2050000*(16-j*2)-i*900000+(j+1)*16000;
          return [a,"scf"+(i+1),n,Math.floor((n-200)*(.358+j*.003)),n-200,200];
        }))]);
      data.secondary="assembly\tgenes\tannotated\tBUSCO_C\tBUSCO_D\tQV\tLAI\nA01\t36800\t32400\t98.5\t20.2\t49\t15\nA02\t35800\t31080\t96\t20\t45\t13\nB01\t35200\t31160\t94.2\t18\t38\t12";
    }else if(k==="pan"){
      const patterns=["11112111111","21121213110","11111111100","01010110101","11000001110","01112210001","10000000000","00000020000","00000000001","010?1000000"];
      data.primary=rows([["Orthogroup",...materials],...patterns.map((p,i)=>["OG"+String(i+1).padStart(5,"0"),...p])]);
      data.exclude="Out"; data.soft=0.9;
    }else if(k==="family"){
      data.primary=rows([["species","gene_id","length_aa","pi","mw_kda","chrom"],
        ...["SpA","SpB","SpC","SpD","Out"].flatMap((a,j)=>Array.from({length:[18,14,21,9,7][j]},(_,i)=>
          [a,"G"+(i+1),210+(i*17+j*41)%176,(5+i*0.21).toFixed(2),28+i,"Chr"+(i%5+1)]))]);
      data.exclude="Out";
    }else if(k==="rna"){
      const samples=["CK","Salt","Heat","Cold"].flatMap(g=>[1,2,3].map(i=>[g+i,g]));
      data.control="CK";data.secondary=rows([["sample","condition"],...samples]);
      data.primary=rows([["gene_id",...samples.map(s=>s[0])],...Array.from({length:72},(_,i)=>["Gene"+(i+1),
        ...samples.map((_,j)=>{const g=Math.floor(j/3);return (i<36&&g===1+i%3?(i%2?480:3):52+i)+(j+i*3)%5;})])]);
    }else{
      const genes=Array.from({length:18},(_,i)=>"Gene"+(i+1));
      data.groups="8, 8, 8";data.weight=0.45;
      data.primary=rows([["gene_id","module","GS","MM","log2FC","family"],
        ...genes.map((g,i)=>[g,["turquoise","blue","brown"][Math.floor(i/6)],i%4?0.6:-0.91,i%3?0.87:0.79,i%2?1:-2,i%2?"WRKY":"MYB"])]);
      data.secondary=rows([["Source","Target","Weight"],...genes.flatMap((v,i)=>[[v,genes[(i+1)%18],0.8],[v,genes[(i+2)%18],i%2?0.27:0.62]])]);
    }
    return data;
  }

  let kind="assembly", current="rnaseq";
  const history=[], drafts=new Map();
  const draft=()=>drafts.get(kind);
  const fresh=(k,demo)=>({data:demo?example(k):defaults(),demo,rev:0,mode:{},error:"",progress:"",result:null});
  const key=()=>current==="research" ? title(kind) : document.querySelector('.nav-btn[data-view="'+current+'"]')?.title;
  const inEditor=()=>current==="studio"&&state.studioTab==="gallery"&&$("bc-workbench-screen").style.display==="block";
  function trail(){
    const back=$("pf-back"), prev=history.at(-1);
    back.disabled=!prev&&!inEditor();
    const dest=inEditor()?L("图表目录","Chart gallery"):prev?.name==="research"?title(prev.tab):
      prev&&document.querySelector('.nav-btn[data-view="'+prev.name+'"]')?.title;
    back.title=dest?t("back")+" · "+dest+" (Alt+←)":L("尚无上一个页面","No previous page");
    $("pf-route").textContent=(current==="research"?t("nav_research"):"PhytoFlow")+"   /   "+key();
  }
  function navigate(name,options){
    const tab=name==="research"?options.study||kind:kind;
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
  document.querySelectorAll("[data-study]").forEach(b=>b.onclick=()=>go(b.dataset.study));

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
    if(kind==="pan")return button("evo",L("读取当前进化项目的拷贝表与外类群","Load counts and outgroups from evolution"))+primary(L("同源群 × 材料","Groups × materials"))+outgroups+
       field("soft",L("软核心最低覆盖比例","Soft-core prevalence"),"number",'min="0.501" max="1" step="any"')+
       area("subset",L("目标家族的同源群 ID · 可选","Target group IDs · optional"),L("每行一个 ID，留空分析全表","One per line, blank for all"),false);
    if(kind==="family")return batchForm()+primary(L("跨物种成员表","Family members"))+outgroups+
       area("secondary",L("已完成且零命中的物种 · 可选","Confirmed zero-hit species"),L("每行一个，未分析的物种不要填","One per line, completed searches only"),false);
    if(kind==="rna")return `<details class="rs-batch"><summary>${L("从已完成的 M1 任务读取","Load completed M1 counts")}</summary>${button("m1",L("查找任务","Find jobs"))}<div id="rs-counts" class="rs-ties"></div></details><label class="rs-field"><span>${L("定量来源","Quantification source")}</span>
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

  const resource={open:false,ram:"",disk:"",host:null};
  function hostForm(){
    return `<details id="rs-host" class="rs-host" ${resource.open?"open":""}><summary><strong>${L("本机资源检查","Local resources")}</strong>
      <span id="rs-snapshot"></span></summary>
      <div><div><b>${L("已有峰值估计时，可核对本机余量","Compare estimated peaks with local capacity")}</b>
      <small>${L("按试跑记录或工具说明填写。仅检查此刻的本机余量，工作目录与临时盘可能不同，不反映 SSH 服务器或集群限额。","Enter estimates from a pilot or tool documentation. Host snapshot only. Scratch and job disks may differ. SSH and scheduler limits are separate.")}</small></div>
      <label>${L("峰值内存","Peak RAM")} (GiB)<input type="number" min="0" step="any" id="rs-ram" value="${esc(resource.ram)}"></label>
      <label>${L("工作盘需求","Job disk")} (GiB)<input type="number" min="0" step="any" id="rs-disk" value="${esc(resource.disk)}"></label>
      ${button("refresh",L("刷新","Refresh"))}</div>
      <div id="rs-advice" role="status"></div></details>`;
  }
  function assess(){
    const info=resource.host, status=$("rs-advice");
    if(!status||!info)return;
    const GiB=1024**3, size=n=>n==null?"—":(Math.floor(n/GiB*10)/10)+" GiB";
    $("rs-snapshot").textContent=L("可用内存 ","Available RAM ")+size(info.available)+" / "+size(info.total)+" · "+
      L("工作盘可用 ","Job disk free ")+size(info.disk)+" · "+(info.cpus||"—")+" CPU";
    const shortage=[], unspecified=[];
    for(const [name,key,value] of [[L("内存","RAM"),"ram",info.available],[L("磁盘","Disk"),"disk",info.disk]]){
      const input=Number(resource[key]);
      if(!(input>0)||value==null)unspecified.push(name);
      else if(input*GiB>=value)shortage.push(name);
    }
    status.classList.toggle("rs-error",shortage.length>0);
    status.textContent=shortage.length?shortage.join(" / ")+L(" 余量不足，建议缩小任务或改用服务器。"," insufficient. Reduce the job or switch to a server."):
      unspecified.length?unspecified.join(" / ")+L(" 缺少需求或可用值，暂不判断。"," unknown capacity or demand."):
      L("当前余量高于填写的峰值。请预留系统和其他任务开销。","Currently above both estimates. Leave headroom for other processes.");
    if(kind==="family"&&!info.hmmsearch)status.textContent+=" "+L("本机未找到 hmmsearch，仍可合并已有结果。","hmmsearch unavailable. Existing jobs can still be merged.");
  }
  async function refreshHost(){
    try{resource.host=await api("/api/research/resources");assess();}
    catch{if($("rs-snapshot"))$("rs-snapshot").textContent=L("暂时无法读取","Unavailable");}
  }
  function bindHost(){
    $("rs-host").ontoggle=e=>resource.open=e.target.open;
    for(const key of ["ram","disk"])$("rs-"+key).oninput=e=>{resource[key]=e.target.value;assess();};
    $("rs-refresh").onclick=refreshHost;
    refreshHost();
  }

  function show(){
    if(!draft())drafts.set(kind,fresh(kind,true));
    const d=draft(), [tag,desc,limit]=hints(kind);
    root.innerHTML=`<header class="view-header"><div><h1>${t("nav_research")}</h1><p>${summary(kind)}</p></div>
      <div class="rs-ties"><button data-target="evolution">${L("WGDI 与比较进化","WGDI & evolution")} ↗</button>
      <button data-target="servers">${L("服务器","Servers")} ↗</button></div></header>
      <nav class="rs-tabs" aria-label="${t("nav_research")}">${kinds.map((k,i)=>`<button data-tab="${k}" aria-pressed="${kind===k}"><b>0${i+1}</b>${title(k)}</button>`).join("")}</nav>
      ${hostForm()}${kind==="network"?`<div id="wc"></div>`:""}<div class="rs-grid"><article class="rs-card rs-input"><header><h2>${L("分析数据","Inputs")}</h2>
      ${button("reset",d.demo?L("用我的数据","Use my data"):L("载入示例","Load demo"))}</header>
      <p class="rs-desc"><strong>${tag} · </strong>${desc}</p>
      <form id="rs-form"><fieldset id="rs-fields">${inputs()}</fieldset>
      <div class="rs-actions"><button type="submit" class="btn primary" id="rs-run">${L("计算并预览","Run analysis")}</button>
      ${button("template",L("下载示例","Example files"))}</div></form>
      <div class="rs-status" id="rs-status" role="status"></div>
      <small>${L("在本机处理 · 支持 TSV / CSV，合计请求上限 24 MiB","Processed locally · TSV / CSV, combined request ≤24 MiB")}</small>
      <details class="rs-replay"><summary>${L("恢复上次输入","Restore inputs")}</summary>
      ${fileBtn("restore",L("导入解压出的 inputs.json","Import extracted inputs.json"),".json")}</details></article>
      <article class="rs-card rs-main"><header><h2>${title(kind)}</h2><span class="rs-tag" id="rs-badge"></span></header>
      <div id="rs-output"></div>
      <div class="rs-limit"><strong>${L("解读与算力","Scope & resources")}</strong>${limit}</div>
      <div class="rs-ties">${(kind==="rna"||kind==="network")?`<button data-target="rnaseq">${L("双组与 FASTQ 流程","Two groups & FASTQ")} ↗</button>`:
        `<button data-target="genefamily">${L("单物种家族鉴定","Family identification")} ↗</button>`}
      <button data-target="studio">${L("绘图工坊","Plot studio")} ↗</button>
      <button data-target="evidence">${L("基因证据","Gene evidence")} ↗</button></div></article></div>`;
    $("rs-form").onsubmit=e=>{e.preventDefault();run();};
    $("rs-reset").onclick=()=>{
      if(d.busy||(!d.demo&&d.data.primary&&!confirm(L("用合成示例替换当前页输入？","Replace this draft with synthetic data?"))))return;
      drafts.set(kind,fresh(kind,!d.demo));show();
    };
    $("rs-template").onclick=()=>download(kind,example(kind),true);
    root.querySelectorAll("[data-field]").forEach(el=>el.addEventListener("input",()=>{
      const key=el.dataset.field;
      if(key==="primary"||key==="secondary")delete d.data.fit_origin;
      d.data[key]=el.type==="number"?el.valueAsNumber:el.value;
      if(key==="source")$("rs-denovo").hidden=el.value!=="denovo";
      dirty(d);
    }));
    // A pasted table must never be silently paired with a demo design or edge list.
    root.querySelectorAll("#rs-primary,#rs-secondary").forEach(el=>el.addEventListener("paste",e=>{
      const text=e.clipboardData?.getData("text/plain");
      if(!d.demo||!text||!/[\t\n,]/.test(text))return;
      e.preventDefault();
      const id=el.dataset.field;
      d.data={...defaults(),[id]:text};d.demo=false;dirty(d);show();
      $("rs-"+id).focus({preventScroll:true});
    }));
    root.querySelectorAll("[data-import]").forEach(el=>el.onchange=()=>{
      const files=Array.from(el.files);el.value="";
      if(files.length)importFiles(kind,d,el.dataset.import,files);
    });
    bindHost();
    if(kind==="network")window.Coexpression.mount(fromFit,saveBlob);
    if(kind==="rna")$("rs-m1").onclick=()=>loadCounts(d);
    if(kind==="pan")$("rs-evo").onclick=async()=>{
      const key=window.Evolution?.inputs.E.result?.id;
      if(!key){d.error=L("请先打开含家族表的基因组进化项目","Open an evolution project with copy counts first");paint();return;}
      if(!d.demo&&d.data.primary&&!confirm(L("替换当前同源群表和外类群？","Replace current groups and outgroups?")))return;
      d.busy=true;d.error="";paint();
      try{
        const {primary,exclude,demo}=await api("/api/evolution/"+encodeURIComponent(key)+"/pan");
        d.data={...defaults(),primary,exclude};d.demo=demo;dirty(d);
        d.progress=L("已带入全表和外类群，请核对内群范围后计算。","Full table loaded. Verify ingroup and outgroups before running.");
      }catch(e){d.error=e.message;}
      finally{d.busy=false;if(visible(d))show();}
    };
    if(kind==="family")bindBatch();
    paint();
    if(!d.started&&d.demo&&!d.busy)run();
  }
  const visible=d=>draft()===d&&current==="research";
  function dirty(d){
    d.rev++; d.started=true; d.result=null; d.error=""; d.mode={};
    if(visible(d))paint();
  }
  function paint(){
    const d=draft(), res=d.result;
    $("rs-badge").textContent=d.demo?L("合成示例","Synthetic demo"):L("本机数据","Local data");
    $("rs-run").disabled=$("rs-reset").disabled=$("rs-template").disabled=!!d.busy;
    $("rs-fields").disabled=!!d.busy;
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
    let filter="", note="";
    if(kind==="pan"){
      filter=`<div class="rs-inline">${["","pav","curve","set"].map((v,i)=>`<button data-mode="${v}" aria-pressed="${(d.mode.chart||"")===v}">${[L("拷贝数","Copies"),"PAV",L("累积曲线","Pan/core"),L("材料汇总","Per material")][i]}</button>`).join("")}</div>
        <div class="rs-classes">${Object.entries(p.classes).map(([k,v])=>`<button data-filter="${k}" aria-pressed="${d.mode.filter===k}" ${v?"":"disabled"}>${local(k)} <b>${v}</b></button>`).join("")}</div>`;
      note=d.mode.chart==="set"?L("按选中同源群合计。任一行缺测则总拷贝数未知，任一行检出即可确认存在。","Totals for selected groups. Any missing call makes total copies unknown. A positive call confirms presence."):L("点击类别筛选矩阵，再点一次恢复。软核心不含核心，特有仅出现于一个内群材料。","Select a class to filter the matrix. Click again to reset. Private means present in one ingroup sample.");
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
      <figure class="rs-chart">${window.ResearchPlots(kind,p,d.mode)}</figure>
      <p class="rs-caption ${p.exploratory?"rs-caution":""}">${note}</p>
      <div class="rs-actions">${button("zip",L("导出完整结果 ZIP","Export results ZIP"),"primary")}${button("svg",L("保存图形 SVG","Save plot SVG"))}</div>
      <small>${L("ZIP 含本次输入表与参数，外发前请核对数据权限。","ZIP includes input tables and parameters. Check permissions before sharing.")}</small>
      <details class="rs-data" ${d.open?"open":""}><summary>${L("结果表预览","Result preview")} · ${res.rows.length} / ${res.count}</summary>
      <div class="rs-scroll"><table><thead><tr>${res.columns.map(c=>`<th>${esc(c)}</th>`).join("")}</tr></thead>
      <tbody>${res.rows.map(r=>`<tr>${r.map(v=>`<td>${esc(v??"—")}</td>`).join("")}</tr>`).join("")}</tbody></table></div></details>`;
    flows(d,box);
    box.querySelector(".rs-data").ontoggle=e=>d.open=e.target.open;
    box.querySelectorAll("[data-filter]").forEach(b=>b.onclick=()=>{
      if(["curve","set"].includes(d.mode.chart))d.mode.chart="";
      d.mode.filter=d.mode.filter===b.dataset.filter?"":b.dataset.filter; paint();
    });
    box.querySelectorAll("[data-mode]").forEach(b=>b.onclick=()=>{
      d.mode.chart=b.dataset.mode;d.mode.pav=b.dataset.mode==="pav";if(["curve","set"].includes(b.dataset.mode))d.mode.filter="";paint();
    });
    $("rs-zip").disabled=!!d.busy;
    $("rs-zip").onclick=()=>download(kind,d.data,false);
    $("rs-svg").onclick=()=>saveBlob(new Blob([box.querySelector("svg").outerHTML],{type:"image/svg+xml"}),"PhytoFlow_"+kind+(d.demo?"_demo":"")+".svg");
  }
  function saveBlob(blob,name){
    const a=document.createElement("a"); a.href=URL.createObjectURL(blob);
    a.download=name;document.body.append(a);a.click();a.remove();
    setTimeout(()=>URL.revokeObjectURL(a.href),60000);
  }
  const repaint=d=>{if(visible(d))paint();};
  async function download(k,data,template){
    const d=draft(); if(d.busy)return;
    d.busy=true; d.error="";d.progress=L("正在生成 ZIP…","Building ZIP…");repaint(d);
    try {
      const res=await fetch("/api/research/"+k+"?export=true",{method:"POST",headers:{"Content-Type":"application/json","X-PhytoFlow-Token":API_TOKEN},body:JSON.stringify({...data,analysis:k,synthetic:template||d.demo})});
      if(!res.ok)throw Error((await res.json()).detail||res.status);
      saveBlob(await res.blob(),"PhytoFlow_"+k+(template?"_example":d.demo?"_demo":"")+".zip");
    }catch(e){d.error=e.message;}
    finally{d.busy=false;d.progress="";repaint(d);}
  }
  async function run(){
    const k=kind,d=draft(); if(d.busy)return;
    const rev=d.rev;
    d.started=true; d.busy=true; d.error=""; d.progress=L("正在计算…","Computing…");repaint(d);
    try{
      const res=await api("/api/research/"+k,{method:"POST",body:JSON.stringify({...d.data,analysis:k,synthetic:d.demo})});
      if(rev===d.rev)d.result=res;
    }catch(e){d.error=e.message;}
    finally{d.busy=false;d.progress="";repaint(d);}
  }
  async function loadCounts(d){
    if(d.busy)return;
    const list=$("rs-counts");list.replaceChildren();
    try{
      const jobs=(await api("/api/jobs")).filter(j=>j.status==="completed"&&j.config.plugin_id==="plant-rnaseq");
      if(!jobs.length)list.textContent=L("暂无已完成的 M1 任务","No completed M1 jobs");
      for(const job of jobs){
        const link=document.createElement("button");
        link.type="button";link.textContent=job.config.job_name+" · "+job.job_id;list.append(link);
        link.onclick=async()=>{
          if(d.busy||(!d.demo&&d.data.primary&&!confirm(L("替换当前计数与分组？","Replace counts and design?"))))return;
          d.busy=true;d.error="";d.progress=L("正在读取任务…","Loading job…");repaint(d);
          try{
            const {primary,secondary,control,demo}=await api("/api/research/rna/"+encodeURIComponent(job.job_id));
            d.data={...defaults(),primary,secondary,control};
            d.demo=demo;dirty(d);
          }catch(e){d.error=e.message;}
          finally{d.busy=false;d.progress="";if(visible(d))show();}
        };
      }
    }catch(e){list.textContent=e.message;}
  }
  async function fromFit(fit){
    const previous=draft();
    if(previous.busy||(!previous.demo&&previous.data.primary&&!confirm(L("以拟合结果替换下方节点与边？","Replace current nodes and edges with this fit?"))))return;
    const d=fresh("network",fit.meta.synthetic),m=fit.meta;
    Object.assign(d.data,{primary:fit.primary,secondary:fit.secondary,groups:Object.values(m.groups).join(", "),
      hub:m.settings.hub,weight:m.settings.weight,fit_origin:{rule:fit.summary.rule,trait:m.settings.target,
        power:fit.summary.power,policy:m.settings.edge_policy,passing:fit.summary.passing_edges,exported:fit.summary.exported_edges,min_weight:m.settings.weight}});
    d.started=true;drafts.set("network",d);show();
    $("rs-form").scrollIntoView({block:"center"});
    await run();
  }
  function flows(d,box){
    const k=kind, p=d.result.plot, f=drafts.get("family");
    const refs=k==="rna"&&f?.result&&f.demo===d.demo&&!f.busy?f.result.plot.species.filter(r=>r[2]>0):[];
    const options=v=>v.map(s=>`<option value="${esc(s)}">${esc(s)}</option>`).join("");
    const b=button;
    const chart={
      assembly:L("Nx 曲线","Nx curves"),pan:L("泛与核心累积曲线","Pan/core curves"),family:L("成员数","Member counts"),
      rna:L("差异基因数","DE counts"),network:L("最强边 · 最多 60 条","Strongest edges · up to 60")
    }[k];
    const hasChart=k!=="network"||p.strongest.length;
    const note=d.data.fit_origin;
    const el=document.createElement("section");el.className="rs-flow";
    el.innerHTML=`<strong>${L("继续分析","Continue with results")}</strong>
      ${note?`<p class="rs-caption rs-caution">WGCNA · ${esc(note.trait)} · β ${note.power} · ${esc(note.rule)} · ${esc(note.policy)} · TOM ≥ ${note.min_weight} · ${note.exported} / ${note.passing}
      ${L("条边已转入。度数及孤立节点仅代表导出子图。","edges transferred. Degree and isolates describe this subgraph only.")}</p>`:""}
      <div class="rs-actions">${hasChart?b("studio",L("送入绘图工坊 · ","Studio · ")+chart):""}
      ${k==="family"?b("go-rna",L("与同版转录组联查","Join with matching RNA")):""}
      ${k==="rna"?b("wgcna",L("计数与分组 → WGCNA","Counts and design → WGCNA")):""}</div>
      ${k==="family"?`<small>${L("进入多处理比较后选择一份参考，按基因 ID 精确联查。","In Multiple treatments, select one reference to match exact gene IDs.")}</small>`:""}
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
    bind("go-rna",()=>go("rna"));
    bind("wgcna",()=>{
      if(window.Coexpression.take(d.data,d.demo)){go("network");$("wc-panel").scrollIntoView({block:"start"});}
    });
    bind("evidence",async()=>{
      const condition=$("rs-contrast").value,reference=$("rs-ref").value;
      const payload={rna:{...d.data,synthetic:d.demo},condition,species:reference};
      if(reference)payload.family={...f.data,synthetic:f.demo};
      const cfg={condition,reference,control:d.data.control,alpha:d.data.alpha,effect:d.data.effect,demo:d.demo};
      d.busy=true;d.progress=L("按全部比较重算 BH 并核对基因…","Recomputing all comparisons and checking IDs…");repaint(d);
      try{
        const data=await api("/api/research-transfer/evidence",{method:"POST",body:JSON.stringify(payload)});
        if(!visible(d))return;
        if(data.family&&data.total!==data.matched&&!confirm(L("只匹配到 ","Matched ")+data.matched+" / "+data.total+L(" 个成员，仍按精确 ID 继续？"," members. Continue with exact IDs?")))return;
        await window.Evidence.openResearch(data,cfg);
      }catch(e){d.error=e.message;}
      finally{d.busy=false;d.progress="";repaint(d);}
    });
    bind("studio",async()=>{
      const bar={show_points:false,show_sig:false,err_type:"none"};
      let id="grouped_bar",settings=bar,rows;
      if(k==="network"){
        id="interaction_network";settings={directed:false,title:"TOM · top "+p.strongest.length};
        rows=[["source","target","weight"],...p.strongest.map(r=>r.slice(0,3))];
      }else if(k==="family"){
        rows=[["x","y"],...p.species.map(r=>[r[0],r[2]])];settings={...bar,ylabel:"Members"};
      }else if(k==="rna"){
        rows=[["x","y","group"],...p.lines.flatMap(r=>[[r[0],r[5],"Up"],[r[0],r[6],"Down"]])];settings={...bar,ylabel:"Genes",title:"vs "+d.data.control+" · global BH"};
      }else{
        id="line_area";settings={area_fill:false,markers:false};
        if(k==="assembly"){
          rows=[["x","y","group"],...p.curves.flatMap(([name,curve])=>curve.map((y,i)=>[i+1,y/1e6,name]))];
          settings={...settings,xlabel:"x (%)",ylabel:"Nx (Mb)"};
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
  async function importFiles(k,d,target,files){
    d.busy=true;d.error="";d.progress=L("正在读取…","Reading…");repaint(d);
    try{
      const f=files[0];
      if(target!=="sequence"&&f.size>24*1024**2)throw Error("Maximum 24 MiB");
      const text=target==="sequence"?await readSequences(files,d):new TextDecoder("utf-8",{fatal:true}).decode(await f.arrayBuffer());
      if(target==="restore"){
        const data=JSON.parse(text);
        if(!data||data.analysis!==k||!Object.keys(defaults()).every(key=>typeof data[key]===typeof defaults()[key]))throw Error("Invalid inputs.json");
        d.data=Object.fromEntries(Object.keys(defaults()).map(key=>[key,data[key]]));
      }else{
        if(d.demo)d.data=defaults();
        d.data[target==="sequence"?"primary":target]=text;
      }
      if(target==="restore"&&k==="network"&&JSON.parse(text).fit_origin)d.data.fit_origin=JSON.parse(text).fit_origin;
      else delete d.data.fit_origin;
      d.demo=target==="restore"&&JSON.parse(text).synthetic===true;dirty(d);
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
    if(!d.demo&&d.data.primary&&!confirm(L("用所选任务替换成员表并清空旧的外类群设置？","Replace members and clear old outgroup settings?")))return;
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
      d.demo=origins.has(true);dirty(d);batch.open=false;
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
  return {show,languageChanged,navigate};
})();
