/* Local assembly and annotation assessment. File handles and draft options stay in this tab.
   Results, pending selections and reopened snapshots have distinct identities. */
window.GenomeQC=(()=>{
  "use strict";
  const L=(zh,en)=>state.lang==="zh"?zh:en;
  const encode=encodeURIComponent;
  const fmt=v=>v==null?"—":typeof v==="number"?v.toLocaleString("en-US",{maximumFractionDigits:4}):String(v);
  const size=v=>v<1024?v+" B":v<1048576?fmt(Math.ceil(v/1024))+" KiB":(v/1048576).toFixed(1)+" MiB";
  const pct=v=>v==null?"—":fmt(v)+"%";
  const token=()=>({"X-PhytoFlow-Token":API_TOKEN});
  const paths=id=>"/api/genome-qc/"+encode(id);
  const files=new Map();
  const defaults=()=>({boundaries:true,label:"",source:"",window_bp:100000,gap_min:10,expected_bp:"",motif:"TTTAGGG",end_bp:50000,min_units:5});
  let form=defaults(), task=null, record=null, notice="", objectURL="", root, editing=true;
  let tab="summary", figure="", table="", term="", offset=0, selected=0, pageRequest=0;
  const el=id=>document.getElementById("qc-"+id);
  const btn=(id,text,primary=false,extra="")=>`<button type="button" class="btn small ${primary?"primary":"secondary"}" id="qc-${id}" ${extra}>${text}</button>`;
  const dropImage=()=>{if(objectURL)URL.revokeObjectURL(objectURL);objectURL="";};
  const names=()=>({
    assembly:[L("组装序列","Assembly"),"FASTA / .fai",L("连续性、碱基组成与缺口，索引仅含长度。","Continuity, composition and gaps. FAI supplies lengths only.")],
    annotation:[L("结构注释","Gene models"),"GFF3 / GTF",L("基因、转录本、外显子、内含子、CDS 与非编码 RNA。","Genes, isoforms, exons, introns, CDS and noncoding RNA.")],
    functions:[L("功能注释","Functional hits"),"TSV / eggNOG",L("需结构注释。列名 ID、database、term，或 ID × 数据库宽表。","Needs models. ID, database, term or ID × database columns.")],
    repeats:[L("重复序列","Repeat intervals"),"BED4",L("第 4 列为类别，重叠区域按并集统计。","Class in column 4. Overlaps are merged.")],
    centromeres:[L("候选着丝粒","Centromere candidates"),"BED3+",L("只标记已有区间，保留来源坐标。","Show supplied intervals as candidates.")],
    depth:[L("测序深度","Read depth"),"bedGraph",L("同一序列升序、不重叠。未测位置留空。","Sorted, non-overlapping. Omitted bases are unknown.")],
    sequence_report:[L("参考序列归属","Sequence roles"),"NCBI",L("assembly_report.txt，按标识和长度复核序列分组。","assembly_report.txt with matching identifiers and lengths.")],
    assembly_stats:[L("参考统计","Reference statistics"),"NCBI",L("assembly_stats.txt，与本机计算结果逐项比对。","assembly_stats.txt for comparison with local measurements.")],
    agp:[L("组件与缺口","Components"),"AGP",L("9 列，坐标从 1 开始。所列对象应全长连续。","Nine columns, 1-based. Cover the entire length of each listed object.")],
    busco_genome_table:[L("组装标记全表","Genome marker table"),"BUSCO",L("带坐标和原始表头的 full_table.tsv。","Genome full_table.tsv with coordinates and original header.")],
    busco_genes_table:[L("蛋白标记全表","Protein marker table"),"BUSCO",L("蛋白模式的 full_table.tsv。配对全表可对照逐标记结果。","Protein full_table.tsv. Pair full tables for marker review.")],
    busco_genome:[L("组装完整度","Genome BUSCO"),"BUSCO",L("基因组模式的 short_summary.txt 或 JSON，保留内部终止信息。","Genome summary TXT or JSON, including internal stops if present.")],
    busco_genes:[L("注释完整度","Gene BUSCO"),"BUSCO",L("蛋白或转录本模式的 short_summary.txt 或 JSON。","Protein or transcript summary TXT or JSON.")],
    quast:["QUAST","report.tsv",L("汇总外部计算的统计量，保留组装名。","Retain named assemblies and reported values.")],
    merqury:["Merqury",".qv",L("5 列 QV 与错误率摘要。","Five-column QV and error summary.")],
    lai:["LTR_retriever",".LAI",L("7 列，含 whole_genome 汇总。","Seven columns including whole_genome.")]
  });
  function picker(key){
    const [title,ext,hint]=names()[key], f=files.get(key);
    return `<div class="qc-slot${f?" is-set":""}" data-slot="${key}">
      <label for="qc-file-${key}"><b>${title}</b><span>${ext}</span>
        <small>${hint}</small><strong>${f?esc(f.name)+" · "+size(f.size):"＋ "+L("选择或拖入文件","Choose or drop a file")}</strong>
        <input type="file" id="qc-file-${key}" data-file="${key}" aria-label="${title}"></label>
      ${f?`<button type="button" data-remove="${key}" aria-label="${L("移除","Remove")} ${title}">×</button>`:""}</div>`;
  }
  function field(k,title,min,max){
    const attr=typeof min==="number"?`type="number" min="${min}" max="${max}" step="1" ${k==="expected_bp"?"":"required"}`:min;
    return `<label>${title}<input data-setting="${k}" ${attr} value="${esc(form[k])}"></label>`;
  }
  function settings(){
    return `<details class="qc-options"><summary>${L("计算参数","Settings")} <small>${L("窗口、缺口、NGx 与末端基序","Windows, gaps, NGx and end motifs")}</small></summary>
      <div class="qc-triple">
        ${field("window_bp",L("窗口长度 · bp","Window · bp"),100,100000000)}
        ${field("gap_min",L("缺口最短连续 N 数","Gap threshold · Ns"),1,1000000)}
        ${field("expected_bp",L("预期基因组大小 · bp（选填）","Expected size · bp (optional)"),1,1000000000000)}
        ${field("motif",L("末端基序","Terminal motif"),'required maxlength="24" pattern="[ACGTacgt]{2,24}"')}
        ${field("end_bp",L("每端检查范围 · bp","Window at each end · bp"),20,1000000)}
        ${field("min_units",L("最短串联重复次数","Min. tandem units"),2,1000)}
      </div>
      <label class="qc-boundary-check"><input type="checkbox" data-setting="boundaries" ${form.boundaries?"checked":""}>
        ${L("FASTA 与注释配套时核对剪接位点与 CDS 首尾三联体。临时磁盘约需每碱基 1 字节。","For paired FASTA and annotation, inspect splice sites and CDS ends. Allow one temporary byte per base.")}</label>
      <small>${L("两条链均检测精确串联重复。末端信号只用于复查，不能据此判定 T2T。","Exact arrays on either strand are screening signals only. They cannot confirm T2T status.")}</small>
      </details>`;
  }
  function inputs(){
    const group=(keys,title,hint)=>`<details data-group="${keys[0]}" ${keys.some(k=>files.has(k))?"open":""}><summary>${title} <small>${L("可选","Optional")}</small></summary>
      <p>${hint}</p><div class="qc-grid">${keys.map(picker).join("")}</div></details>`;
    return `<form id="qc-form" class="qc-card"><fieldset ${task?"disabled":""}>
      <div class="qc-row"><h2>${L("评估我的数据","Assess my data")}</h2><small>${L("本机处理 · 支持 gzip 压缩","Local processing · gzip supported")}</small></div>
      <p>${L("组装与结构注释至少选一份。联合评估时，两者要来自同一参考版本，序列名需完全一致。","Supply an assembly, an annotation or both. Use identical sequence IDs and matching reference versions.")}</p>
      <div class="qc-grid">${["assembly","annotation","functions"].map(picker).join("")}</div>
      ${group(["sequence_report","assembly_stats","agp"],L("对照参考组装记录","Check reference assembly records"),L("需 FASTA 或索引。请只使用同一版本的参考记录。AGP 中声明的组件与按 N 串切分的片段分别统计。","Requires an assembly or index from the matching release. AGP components and N-split pieces are counted separately."))}
      ${group(["repeats","centromeres","depth"],L("补充基因组轨迹","Add genome tracks"),L("需要组装序列或索引。BED 和 bedGraph 使用 0 起点、左闭右开坐标。","Requires sequence lengths. BED and bedGraph are 0-based, half-open."))}
      ${group(["busco_genome","busco_genes","busco_genome_table","busco_genes_table","quast","merqury","lai"],L("导入外部评估报告","Import QC reports"),L("汇总已计算的结果。请核对样本、版本和参数。软件不会在后台启动外部工具。","Summarize existing results. Verify the sample, version and settings. No external tool will be run."))}
      ${settings()}
      <div class="qc-id">
        ${field("label",L("评估名称","Study label"),'maxlength="100" placeholder="'+L("默认使用文件名","Defaults to file name")+'"')}
        ${field("source",L("数据来源与版本","Data source and version"),'maxlength="1024" placeholder="'+L("如物种、登录号、版本、注释来源，随结果保存","Species, accession, release and provider, saved in the report")+'"')}
      </div>
      <div class="qc-row qc-submit"><div><button type="submit" id="qc-run" class="btn primary">${L("开始评估","Run assessment")}</button>
        ${btn("clear",L("重置输入","Reset inputs"))}</div>
        <small>${L("输出离线 HTML、矢量图、TSV 明细与校验清单。","Outputs include offline HTML, SVG figures, TSV tables and checksums.")}</small></div>
    </fieldset></form>`;
  }
  function caseStudy(){
    return `<div class="qc-case">
      <div><span class="qc-kicker">ARABIDOPSIS THALIANA　/　TAIR10.1</span>
      <h2>${L("从拟南芥参考基因组开始","Explore a reference genome")}</h2>
      <p>${L("使用 5 条核染色体、2 条细胞器序列及配套注释，在本机从头计算评估结果。","Recompute the assessment locally from five nuclear chromosomes, two organelles and matched annotations.")}</p>
      <div class="qc-row">${btn("reference",L("运行拟南芥真实案例","Run Arabidopsis study"),true,task?"disabled":"")}<small>GCF_000001735.4 · 119.67 Mb</small></div>
      ${PlantStudies.citation("quality")}</div>
      <div class="qc-karyotype" aria-label="TAIR10.1 · Mb">
        ${[30427671,19698289,23459830,18585056,26975502].map((v,i)=>`<div><span>Chr ${i+1}</span><i style="width:${v*100/30427671}%"></i><b>${(v/1e6).toFixed(2)}</b></div>`).join("")}
        <small>${L("核染色体长度","Nuclear chromosome lengths")} · Mb</small>
      </div></div>`;
  }
  // Draft controls

  function attach(){
    const f=el("form");
    if(!f)return;
    function set(k,file){
      if(task)return;
      if(file)files.set(k,file);else files.delete(k);
      f.querySelector('[data-slot="'+k+'"]').outerHTML=picker(k);
    }
    f.oninput=e=>{if(e.target.dataset.setting)form[e.target.dataset.setting]=e.target.type==="checkbox"?e.target.checked:e.target.value;};
    f.onchange=e=>{if(e.target.dataset.file&&e.target.files[0])set(e.target.dataset.file,e.target.files[0]);};
    f.onclick=e=>{const k=e.target.dataset.remove;if(k)set(k,null);};
    f.ondragover=e=>{
      const slot=e.target.closest("[data-slot]");if(!slot)return;
      e.preventDefault();if(!task)slot.classList.add("over");
    };
    f.ondragleave=e=>{const slot=e.target.closest("[data-slot]");if(!slot?.contains(e.relatedTarget))slot?.classList.remove("over");};
    f.ondrop=e=>{
      e.preventDefault();
      const slot=e.target.closest("[data-slot]");if(!slot||task)return;
      slot.classList.remove("over");
      if(e.dataTransfer.files.length!==1){toast(L("每项请选择一个文件","Choose one file per slot"));return;}
      set(slot.dataset.slot,e.dataTransfer.files[0]);
    };
    f.onsubmit=e=>{
      e.preventDefault();
      if(task)return;
      if(!(files.has("assembly")||files.has("annotation"))){fail(L("请选择组装或结构注释文件。","Select an assembly or annotation."));return;}
      const options={...form};
      for(const k of ["window_bp","gap_min","expected_bp","end_bp","min_units"])options[k]=form[k]===""?null:Number(form[k]);
      if(!options.label.trim())options.label=Array.from((files.get("assembly")||files.get("annotation")).name).slice(0,100).join("");
      calculate("custom",Array.from(files),options);
    };
    f.addEventListener("invalid",e=>{const section=e.target.closest("details");if(section)section.open=true;},true);
    el("clear").onclick=()=>{files.clear();form=defaults();notice="";show(root);};
  }
  function fail(message){
    notice=message;
    if(el("error")){
      el("error").textContent=message;
      el("error").hidden=!message;
      if(message)el("error").scrollIntoView({block:"nearest"});
    }
  }
  function progress(){
    const box=el("progress");
    if(!box||!task)return;
    const {stage,amount,stopping}=task;
    const stages={upload:L("读取本机文件","Reading local files"),hash:L("校验文件","Hashing inputs"),assembly:L("扫描序列","Reading sequences"),
      annotation:L("读取结构注释","Reading gene models"),boundaries:L("核对剪接与 CDS 边界","Checking splice sites and CDS ends"),hierarchy:L("核对基因与转录本的对应关系","Checking transcript hierarchy"),
      functions:L("匹配功能注释","Matching functional hits"),export:L("写入明细表","Writing tables"),tables:L("汇总序列窗口","Summarizing windows"),
      figures:L("绘制评估图","Drawing figures"),package:L("打包结果","Packaging results"),verify:L("核验结果包","Verifying report"),
      ready:L("正在打开结果","Opening results")};
    const unit=["upload","hash","assembly"].includes(stage)?size(amount):fmt(amount);
    box.textContent=stopping?L("正在取消…","Cancelling…"):(stages[stage]||names()[stage]?.[0]||L("准备数据","Preparing inputs"))+(amount?" · "+unit:"")+" · "+Math.floor((Date.now()-task.start)/1000)+" s";
  }
  const release=id=>api(paths(id),{method:"DELETE"}).catch(()=>{});
  async function poll(job){
    if(job!==task)return;
    try{
      if(job.stopping)await release(job.id);
      else Object.assign(job,await api(paths(job.id)+"/status"));
    }catch{/* The POST can still be registering. */}
    if(job===task){progress();job.timer=setTimeout(()=>poll(job),900);}
  }
  async function calculate(mode,items=[],options={}){
    if(task)return;
    notice="";
    const id=Array.from(crypto.getRandomValues(new Uint8Array(16)),b=>b.toString(16).padStart(2,"0")).join("");
    const job=task={id,start:Date.now(),mode,stage:"",amount:0};
    if(el("home")){show(root);el("status").scrollIntoView({block:"nearest"});}
    job.timer=setTimeout(()=>poll(job),500);
    const url=paths(id);
    try{
      let payload;
      if(mode==="reference")payload=await api(url+"/reference",{method:"POST"});
      else if(mode==="pipeline")payload=await api("/api/assembly-pipe/jobs/"+encode(options.key)+"/import-m1?run_id="+id,{method:"POST"});
      else{
        const descriptor={options,files:items.map(([role,f])=>({role,name:f.name,size:f.size}))};
        const prefix=new Blob([JSON.stringify(descriptor)]);
        const body=new Blob([prefix,...items.map(([,file])=>file)]);
        payload=await api(url+"?header="+prefix.size,{method:"POST",headers:{"Content-Type":"application/octet-stream"},body});
      }
      if(job.stopping){release(id);return;}
      if(!payload.result?.tables||!payload.result?.options)throw Error(L("结果不完整","Incomplete assessment"));
      const previous=record;
      record={...payload,id,mode};
      if(previous)release(previous.id);
      tab="summary";interval=null;figure=payload.result.figures.includes("genome")?"genome":payload.result.figures[0];
      table=Object.hasOwn(payload.result.tables,"sequences")?"sequences":Object.keys(payload.result.tables)[0];
      term="";offset=selected=0;editing=false;
    }catch(e){
      if(!job.stopping)notice=e.message;
    }finally{
      clearTimeout(job.timer);task=null;
      if(job.stopping)notice=L("已取消。未替换上一次的结果。","Cancelled. Any previous result is unchanged.");
      if(el("home")){
        show(root);
        if(root.classList.contains("active")){
          if(!notice)window.scrollTo(0,0);
          else el("error").scrollIntoView({block:"nearest"});
        }
      }
      else toast(notice||L("基因组评估已完成","Genome assessment complete"));
    }
  }
  const reference=()=>calculate("reference");
  async function binary(url){
    const r=await fetch(url,{headers:token()});
    if(!r.ok)throw Error((await r.json().catch(()=>({}))).detail||"HTTP "+r.status);
    return r;
  }
  const asset=(item,name)=>paths(item.id)+"/asset/"+encode(name);
  async function download(name){
    const url=asset(record,name);
    try{
      if(Story.native())await Story.save(await api(url+"?native=true"));
      else await Story.download(await (await binary(url)).blob(),name);
    }catch(e){toast(e.message);}
  }
  const comparison=new Map();
  let collecting=false;
  const compareNames=["comparison_lengths","comparison_qc"];
  const maxDraft=24*1024**2;
  async function collect(){
    if(collecting||task)return;
    const current=record,d=current.result, title=d.options.label;
    if(comparison.has(title)){
      toast(L("评估名称重复，请移除旧记录或换一个名称。","That label is in use. Remove it or change the study label."));return;
    }
    const rows=d.tables.comparison_lengths.rows;
    if(comparison.size>=100||rows+Array.from(comparison.values()).reduce((s,r)=>s+r.rows,0)>300000||d.comparison_bytes>maxDraft){
      toast(L("合计上限为 100 份、30 万行、24 MiB，请拆分比较。","Split into batches of up to 100 assemblies, 300,000 rows and 24 MiB."));return;
    }
    collecting=true;refreshComparison();
    try{
      const tables=await Promise.all(compareNames.map(async key=>{
        const res=await binary(asset(current,key+".tsv"));
        if(!res.headers.has("content-length")||Number(res.headers.get("content-length"))>maxDraft)throw Error("Maximum 24 MiB");
        const text=await res.text();
        const sep=text.indexOf("\n");
        if(sep<0||!text.endsWith("\n"))throw Error(L("比较表不完整","Incomplete comparison table"));
        return [text.slice(0,sep+1),text.slice(sep+1)];
      }));
      if(current!==record)return;
      const cost=new Blob([JSON.stringify(tables)]).size;
      if(cost+Array.from(comparison.values()).reduce((s,r)=>s+r.cost,0)>maxDraft-8192)throw Error(L("超过比较页 24 MiB 上限，请减少所选记录。","Comparison limit is 24 MiB. Select fewer assemblies."));
      comparison.set(title,{tables,cost,rows,hash:d.inputs.assembly.sha256});
    }catch(e){toast(e.message);}
    finally{collecting=false;refreshComparison();}
  }
  async function openComparison(){
    const chosen=Array.from(comparison.values());
    const join=i=>{
      const head=chosen[0].tables[i][0];
      if(chosen.some(entry=>entry.tables[i][0]!==head))throw Error(L("表头不一致，请用相同版本评估。","Inconsistent headers. Recalculate with the same version."));
      return head+chosen.map(r=>r.tables[i][1]).join("");
    };
    try{
      if(chosen.length)await Research.accept("assembly",{primary:join(0),secondary:join(1)});
    }catch(e){toast(e.message);}
  }
  function refreshComparison(){
    const box=el("compare"), add=el("collect");
    if(!box)return;
    const locked=task||collecting?"disabled":"";
    if(add){
      add.disabled=!!locked||comparison.has(record.result.options.label);
      add.textContent=comparison.has(record.result.options.label)?L("已加入比较","In comparison"):L("加入多组装比较","Add to comparison");
    }
    box.hidden=!comparison.size;
    if(box.hidden){box.replaceChildren();return;}
    const names=Array.from(comparison.keys());
    box.innerHTML=`<header class="qc-row"><b>${L("比较列表","Comparison")} · ${names.length}</b>
      ${btn("compare-open",L("带入多组装比较 →","Open comparison →"),false,locked)}</header>
      <div class="qc-choices">${names.map((k,i)=>`<button type="button" ${locked} data-rm="${i}" title="SHA-256 · ${esc(comparison.get(k).hash)}" aria-label="${L("移除","Remove")} ${esc(k)}">${esc(k)} ×</button>`).join("")}</div>
      <small>${L("继续评估或重开其他 ZIP 可追加。列表在本次会话中保留。带入前请确认组装版本、BUSCO 谱系与外部报告匹配。","Assess or reopen another ZIP to add records. Session only. Verify assembly versions, BUSCO lineage and external reports.")}</small>`;
    el("compare-open").onclick=openComparison;
    for(const b of box.querySelectorAll("[data-rm]"))b.onclick=()=>{comparison.delete(names[Number(b.dataset.rm)]);refreshComparison();};
  }
  const figureLabel=k=>({
    busco:L("BUSCO 完整度","BUSCO completeness"),repeats:L("重复区间","Repeat classes"),continuity:L("连续性","Continuity"),genome:L("环形轨迹","Circular map"),sequences:L("序列与缺口","Sequence map"),
    intersections:L("功能交集","Exact intersections"),boundaries:L("剪接与 CDS 边界","Splice and CDS ends"),gc_depth:L("GC 与深度","GC and depth"),functions:L("功能命中","Functional hits"),lengths:L("结构分布","Gene structure")
  })[k]||k;
  const tableLabel=k=>({
    busco_stops:"内部终止密码子",busco:"完整度百分比",busco_counts:"完整度标记计数",busco_hits:"BUSCO 命中明细",busco_transitions:"BUSCO 状态对照",busco_markers:"逐标记状态",busco_changes:"状态不同的标记",
    split_sensitivity:"片段切分口径",phase_summary:"CDS 相位复核",phase_sources:"按来源核对相位",repeat_groups:"分组重复覆盖",repeat_intervals:"重复区间位置",
    go_roots:"GO 根术语与具体命中",functional_intersections:"互斥功能交集",functional_types:"分类型覆盖率",junctions:"去重剪接位点",cds_boundaries:"CDS 边界",boundary_summary:"剪接与 CDS 边界汇总",
    comparison_lengths:"比较用长度表",comparison_qc:"比较用评估表",sequence_roles:"序列归属",role_summary:"分组汇总",agp_parts:"组件位置",agp_objects:"组件与缺口",assembly_comparison:"参考统计对照",
    sequences:"逐序列统计",windows:"分窗统计",gaps:"缺口坐标",fragments:"切分片段",ends:"末端基序",continuity:"连续性概览",nx:"Nx / Lx",
    features:"特征类型",genes:"基因",transcripts:"转录本",discontinuous_genes:"多段基因",ncrna:"非编码 RNA",gene_types:"基因类型",
    annotation_sequences:"注释序列匹配",lengths:"结构长度",functional_coverage:"功能覆盖率",gene_hits:"逐基因命中",repeat_classes:"重复序列分类",
    candidate_centromeres:"候选着丝粒",depth:"测序深度",flags:"复查统计",flag_examples:"复查示例"
  })[k]||"";
  const chips=(items,key,label=String)=>`<div class="qc-choices">${items.map(k=>`<button type="button" aria-pressed="${k===key}" data-choice="${esc(k)}">${esc(label(k))}</button>`).join("")}</div>`;
  // Assessment review

  function overview(d){
    const a=d.assembly, n=d.annotation, h=d.functions, r=a?.records, opt=d.options, ex=d.external;
    const block=(title,rows,link,note="")=>`<section class="qc-metrics"><div class="qc-row"><h3>${esc(title)}</h3>
      <button type="button" data-jump="${link}">${L("明细","Details")} ↗</button></div>
      <dl>${rows.filter(Boolean).map(([k,v])=>`<div><dt>${esc(k)}</dt><dd>${esc(fmt(v))}</dd></div>`).join("")}</dl>
      ${note?`<small>${esc(note)}</small>`:""}</section>`;
    const groupName=k=>L(({chromosome:"核染色体",non_nuclear:"非核序列",unplaced_scaffold:"未放置",unlocalized_scaffold:"未定位",other:"其他",unmatched:"未匹配"})[k]||k,k);
    const sections=[];
    if(a){
      sections.push(block(L("组装序列","Assembly records")+" · "+a.format,[
        [L("序列数","Sequences"),r.count],[L("总长度 · bp","Total · bp"),r.span_bp],
        ["N50 · bp",r.N50],["L50",r.L50],["N90 · bp",r.N90],["L90",r.L90],["auN · bp",r.auN_bp],
        opt.expected_bp&&["NG50 · bp",r.NG50],opt.expected_bp&&["LG50",r.LG50]
      ],"continuity",a.format==="FAI"?L("索引不含碱基，无法统计 GC、缺口或末端。","Length-only index. No GC, gaps or ends."):
        L("统计全部输入序列，包括未定位序列与细胞器。","Includes all input records, including organelles if supplied.")));
      if(a.fragments)sections.push(block(L("碱基与缺口","Bases and gaps"),[
        ["GC / ACGT",pct(a.GC_pct)],["N · bp",a.N_bp],[L("其他模糊碱基 · bp","Other IUPAC · bp"),a.other_IUPAC_bp],
        ["N ≥ "+fmt(opt.gap_min)+" bp",a.gap_count],[L("缺口长度 · bp","Gap bases"),a.gap_bp],
        [L("非空片段数","Nonempty pieces"),a.fragments.count],[L("片段 N50 · bp","Piece N50 · bp"),a.fragments.N50],
        [L("片段 L50","Piece L50"),a.fragments.L50]
      ],"gaps",L("切掉达到阈值的连续 N，保留较短的 N 串。片段数可能与 AGP 的组件数不同。","Pieces omit N runs at the cutoff. Counts may differ from AGP components.")));
    }
    if(a?.pieces_excluding_n){
      const alt=a.pieces_excluding_n;
      sections.push(block(L("片段内的短 N","Short N runs inside pieces"),[
        [L("短 N · bp","Short N · bp"),a.fragments.span_bp-alt.span_bp],
        [L("保留短 N · N50","N50 including short N"),a.fragments.N50],
        [L("扣除短 N · N50","N50 excluding short N"),alt.N50],
        [L("扣除后总长 · bp","Adjusted span · bp"),alt.span_bp]
      ],"fragments",L("主统计保留短 N。此对照保持切分位置，逐段扣除短 N 后去零、重新排序。","Main results retain short N runs. The alternative subtracts them within each piece, omits zero lengths and reranks.")));
    }
    if(a?.fragments&&d.tables.split_sensitivity){
      const variants=d.tables.split_sensitivity.preview.filter(row=>row[1]===opt.gap_min);
      const raw=variants.find(row=>row[0]==="N"),wide=variants.find(row=>row[0]==="non_ACGT");
      if(raw&&wide)sections.push(block(L("切分口径","Splitting rules")+" · ≥"+fmt(opt.gap_min)+" bp",[
        [L("只切 N · 非空","N only · nonempty"),raw[7]],
        [L("只切 N · 含端部空段","N only · incl. empty ends"),raw[6]],
        [L("非 ACGT · 非空","Non-ACGT · nonempty"),wide[7]],
        [L("非 ACGT · 含端部空段","Non-ACGT · incl. empty ends"),wide[6]],
        [L("非 ACGT · 切去 bp","Non-ACGT · bp removed"),wide[3]]
      ],"split_sensitivity",L("主结果只按 N 切分并移除空段。明细比较不同门槛，计数相同也需核对外部算法。","Primary counts omit empty ends and split only at N runs. Check threshold and source conventions.")));
    }
    if(n)sections.push(block(L("结构注释","Annotation")+" · "+n.format,[
      [L("基因（含假基因）","Genes incl. pseudogenes"),n.genes],
      n.gene_types?.protein_coding!=null&&[L("标为蛋白编码","Protein-coding label"),n.gene_types.protein_coding],
      [L("线性转录本","Linear transcripts"),n.transcripts],[L("带 CDS 的转录本","With CDS"),n.coding_transcripts],
      [L("多转录本基因","Multi-isoform genes"),n.multi_isoform_genes],
      [L("从子级推断的基因","Inferred genes"),n.inferred?.genes],
      a&&[L("基因跨度并集","Gene spans"),pct(n.gene_span_pct)],a&&[L("CDS 并集","CDS union"),pct(n.CDS_pct)],
      [L("未纳入的注释行","Rows excluded"),n.excluded_rows]
    ],"genes",L("代表转录本优先选择 CDS 并集最长者。模型来源、层级和相位可逐项复查。","Representatives maximize CDS union length. Inspect parentage, phase and inferred models.")));
    if(n?.phase_checks&&d.tables.phase_summary){
      const byStrand=sign=>d.tables.phase_summary.preview.filter(row=>row[0]===sign).reduce((sum,row)=>sum+row[6],0);
      sections.push(block(L("CDS 相位复核","CDS phase review"),[
        [L("下游 CDS 核对次数","Downstream parts checked"),n.phase_checks],
        [L("正链待复核片段","Plus-strand conflicts"),byStrand("+")],
        [L("负链待复核片段","Minus-strand conflicts"),byStrand("-")],
        [L("涉及转录本","Affected transcripts"),n.phase_affected_transcripts]
      ],"phase_summary",L("从首段相位起逐段累计。一个转录本可能有多处差异，需回查原始约定。","Phase follows the transcript from its first CDS. One model can contribute several flags. Check source conventions.")));
    }
    if(n?.phase_patterns&&d.tables.phase_sources){
      const p=n.phase_patterns;
      const checked=(p.phase_only||0)+(p.remainder_only||0)+(p.all_zero||0)+(p.neither||0);
      sections.push(block(L("相位记录方式 · 按来源","Phase patterns by source"),[
        [L("可比较的转录本","Compared transcripts"),checked],
        [L("仅符合相位","Phase only"),p.phase_only||0],
        [L("仅符合累计长度余数","Remainder only"),p.remainder_only||0],
        [L("全为 0，无法区分","All zero, ambiguous"),p.all_zero||0],
        [L("两者均不符","Neither"),p.neither||0],
        [L("未参加比较","Excluded"),n.coding_transcripts-checked]
      ],"phase_sources",L("仅比较首段相位为 0 的合格多段模型。点击明细按注释来源查看转录本。保留原始相位和复核提示。","Eligible multi-part models start at phase 0. Open details for transcripts by source. No phase values or flags are changed.")));
    }
    if(d.boundaries){
      const b=d.boundaries, total=c=>Object.values(c).reduce((sum,x)=>sum+x,0);
      const calls=total(b.CDS_status), junctions=total(b.junction);
      sections.push(block(L("剪接与 CDS 边界","Splice sites and CDS ends"),[
        junctions&&[L("去重内含子","Unique introns"),junctions],
        junctions&&["GT–AG",b.junction["GT-AG"]||0],
        junctions&&["GC–AG / AT–AC",fmt(b.junction["GC-AG"]||0)+" / "+fmt(b.junction["AT-AC"]||0)],
        calls&&[L("可核对 / 带 CDS","Checked / with CDS"),fmt(b.CDS_status.checked||0)+" / "+fmt(calls)],
        b.CDS_status.checked&&[L("首三联体 ATG","First triplet ATG"),b.initial.ATG||0],
        b.CDS_status.checked&&[L("末三联体 TAA / TAG / TGA","Last triplet TAA / TAG / TGA"),b.terminal.standard_stop||0]
      ],"boundary_summary",L("按转录方向核对。剪接位点按序列、链与坐标去重。少见位点需结合转录证据，GTF 的终止密码子可能另行标注。","Checked in transcript order. Unique introns by sequence and strand. Rare motifs need supportive evidence. GTF stops may lie outside CDS.")));
    }
    if(h)sections.push(block(L("功能注释覆盖率","Functional coverage"),[
      [L("至少一次命中","Genes with ≥1 hit"),fmt(h.union[1])+" / "+fmt(h.union[2])],
      [L("去重总覆盖率","Union of sources"),pct(h.union[3])],
      h.go_root_cells&&[L("仅关联 GO 根术语的基因","Genes with root terms only"),h.go_root_only_genes],
      h.protein_coding&&[L("蛋白编码基因覆盖率","Protein-coding coverage"),pct(h.protein_coding[3])],
      h.combinations!=null&&[L("精确组合数（含观察到的未命中）","Observed combinations, incl. no hits"),h.combinations],
      ...h.sources.slice(0,6).map(row=>[row[0],pct(row[3])]),
      [L("ID 未匹配的行","Unmatched ID rows"),h.unmatched_rows]
    ],"functional_coverage",L("分母为全部纳入的基因。来源可重叠，仅有 GO 根术语不计入命中。基因命中不向下推给转录本。","All accepted genes are counted. Sources can overlap. GO roots alone are excluded. Gene hits do not imply transcript hits.")));
    if(a?.fragments)sections.push(block(L("序列末端","Sequence ends"),[
      [L("基序与最少重复次数","Motif and minimum units"),opt.motif+" × "+opt.min_units],
      [L("每端范围上限 · bp","Max. span per end · bp"),opt.end_bp],
      [L("有信号的末端数","Ends with a signal"),a.terminal_hits],
      [L("两端均有信号的序列","Both ends positive"),a.both_ends],
      [L("接触边界的缺口","Terminal gaps"),a.terminal_gaps]
    ],"ends",L("末端精确重复是候选信号。需结合测序支持复核染色体完整性。","End repeats are candidates. Chromosome completeness requires independent evidence.")));
    if(d.sequence_roles)sections.push(block(L("序列归属","Sequence roles"),[
      [L("匹配的序列","Matched records"),d.sequence_roles.matched],
      ...d.sequence_roles.groups.map(([k,n,bp])=>[groupName(k),fmt(n)+" · "+fmt(bp)+" bp"])
    ],"sequence_roles",L("按 NCBI 序列表及长度归类，各组的 N50 见 role_summary。","From NCBI sequence roles and lengths. See role_summary for N50 by group.")));
    if(d.agp)sections.push(block(L("组装组件","Assembly components")+" · AGP",[
      [L("对象数","Objects"),d.agp.objects],[L("使用的组件","Distinct components"),d.agp.components],
      [L("组件放置次数","Placements"),d.agp.placements],[L("声明的缺口","Declared gaps"),d.agp.gap_count],
      [L("组件内达到阈值的 N 串 · bp","N runs inside components · bp"),d.agp.within_component_N_run_bp]
    ],"agp_parts",L("组件内部仍可含连续 N。AGP 与序列检查的缺口定义可能不同。","Components can contain N runs. Declared gaps and sequence runs can differ.")));
    if(d.assembly_comparison){
      const stats=d.assembly_comparison;
      sections.push(block(L("参考统计对照","Reference check")+" · NCBI",[
        [L("一致项 / 可比项","Matched / compared"),fmt(stats.matched)+" / "+fmt(stats.checked)],
        ...stats.review.map(([k,reported,actual])=>[k,fmt(reported)+" → "+fmt(actual)])
      ],"assembly_comparison",L("差异按官方值 → 本机值列出。contig 按至少 10 个 N 切分，仅统计非空片段。","Reported → computed. Compare contigs only with nonempty pieces split on 10 or more Ns.")));
    }
    if(d.repeats)sections.push(block(L("已提供的重复区间","Supplied repeat intervals"),[
      [L("区间数量","Intervals"),d.repeats.intervals],[L("并集 · bp","Union · bp"),d.repeats.bp],
      [L("占组装比例","Share of span"),pct(d.repeats.pct)],...d.repeats.top.slice(0,5).map(row=>[row[0],pct(row[3])])
    ],"repeat_classes",L("范围取决于输入注释。类别间可以重叠，各类比例不能直接相加。","Scope depends on the supplied annotations. Do not sum overlapping classes.")));
    if(d.tables.repeat_groups)sections.push(block(L("分组重复覆盖","Repeat intervals by group"),
      d.tables.repeat_groups.preview.map(([group,total,withHits,span,bp,percent])=>[
        groupName(group)+" · "+withHits+" / "+total,percent==null?"—":pct(percent)
      ]),"repeat_groups",L("按序列归属分组，展示有记录的序列数及总条数。没有提供区间的组保留空白。","Record counts with intervals / all records. No percentage when a group has no intervals.")));
    if(d.depth)sections.push(block(L("测序深度","Depth"),[
      [L("有记录的碱基比例","Measured span"),pct(d.depth.observed_pct)],[L("平均深度 · ×","Mean depth · ×"),d.depth.mean_x],
      ...[1,4,10,20].map(k=>["≥ "+k+"×",pct(d.depth["ge"+k+"x_pct"])])
    ],"depth",L("深度分母仅含记录覆盖的碱基，显式的零深度仍纳入。","Values use explicitly measured bases including measured zeroes.")));
    if(d.centromeres)sections.push(block(L("候选着丝粒","Centromere candidates"),[[L("导入区间","Intervals"),d.centromeres.intervals]],"candidate_centromeres"));
    if(ex?.busco)sections.push(block(L("导入的完整度","Imported completeness")+" · BUSCO",
      [...ex.busco.flatMap(b=>[[(b.scope==="genome"?L("组装","Genome"):L("注释","Gene set"))+" · "+(b.lineage||L("未指定谱系","Unspecified lineage")), "n = "+b.n],
         ["C · "+pct(b.C),"S "+pct(b.S)+" / D "+pct(b.D)],["F · "+pct(b.F),"M "+pct(b.M)]]),
       ex.gene_minus_genome_pp!=null&&[L("注释减组装 · 百分点","Gene set − genome · pp"),ex.gene_minus_genome_pp]],"busco",
       L("C 完整 = S 单拷贝 + D 重复。F 片段化，M 未检出。仅汇总导入结果。","C = S (single) + D (duplicated). F = fragmented, M = missing. Imported results.")));
    if(ex?.busco_stops)sections.push(block(L("完整匹配中的内部终止","Stops in complete matches"),
      ex.busco_stops.map(([scope,n,complete,p])=>[scope==="genome"?L("组装预测","Genome predictions"):L("注释","Gene set"),
        (n??"—")+" / "+(complete??"—")+(p==null?"":" · "+pct(p))]),"busco_stops",L("按导入摘要列出，分母为完整匹配数。需复核预测与原始序列。","As reported, out of complete matches. Review predictions and input sequences.")));
    if(ex?.busco_comparison){
      const b=ex.busco_comparison;
      sections.push(block(L("逐标记复核","Marker comparison")+" · BUSCO",[
        [L("标记总数","Total markers"),b.total],[L("状态不同","Different status"),b.changed],
        [L("仅组装侧完整","Complete only in genome"),b.complete_genome_only],
        [L("仅蛋白侧完整","Complete only in proteins"),b.complete_genes_only]
      ],"busco_changes",L("比较两份全表的同一批标记。可从差异行查看两侧命中。检测模式也会造成差异。","Same marker IDs in both full tables. Select a difference to review hits. Detection modes can differ.")));
    }
    for(const k of ["quast","merqury","lai"]){
      if(!ex?.[k])continue;
      const rows=k==="lai"?[["Raw LAI",ex.lai[5]],["LAI",ex.lai[6]]]:
        k==="merqury"?ex[k].slice(0,5).map(r=>[r[0]+" · QV",r[3]??(r[4]===0?"∞":"—")]):
        ex[k].slice().sort((a,b)=>{
          const rank=key=>({"# contigs":1,"Total length":2,N50:3,L50:4,"GC (%)":5})[key]??6;
          return rank(a[1])-rank(b[1]);
        }).slice(0,6).map(r=>[r[0]+" · "+r[1],r[2]]);
      sections.push(block(L("已导入","Imported")+" · "+names()[k][0],rows,k,
        L("请核对外部工具使用的参考版本、样本与阈值。","Check the original sample, reference and thresholds.")));
    }
    return `<div class="qc-pairs">${sections.join("")}</div>`;
  }
  function review(d){
    return `<h3>${L("需要复查的记录","Records to review")}</h3><p>${L("各项可能重叠。记录数不等于错误数。点击查看原文件行号与示例。","Flags may overlap. Counts do not imply errors. Click for original line numbers and examples.")}</p>
      <div class="qc-checks">${Object.entries(d.flags).map(([code,count])=>{
        const label=d.flag_labels?.[code]||code;
        const [zh,en]=label.split(" / ");
        return `<button type="button" data-jump="flag_examples" data-term="${esc(code)}"><span>${esc(L(zh,en||label))}<small>${esc(code)}</small></span><b>${esc(fmt(count))} ↗</b></button>`;
      }).join("")||`<p>${L("当前检查没有发现需要复查的记录。","No records flagged by the current checks.")}</p>`}</div>`;
  }
  // Live track inspector

  let interval=null;
  function tracks(box,d){
    const rows=d.tracks;
    const s=rows[selected], seq=s.row, bands=s.bands;
    const specs=[["GC",2,"#117966"],[L("基因","Genes"),3,"#266abe"],["CDS",4,"#a4651c"],[L("重复","Repeats"),5,"#8057a7"],[L("深度","Depth"),6,"#bc526b"]]
      .filter(([,i])=>bands.some(b=>b[i]!=null));
    const bars=specs.map(([name,i,color])=>{
      const max=i===6?Math.max(1,...bands.map(b=>b[i]||0)):100;
      return `<div class="qc-lane"><b>${name}</b><div style="color:${color}">${bands.map((b,j)=>{
        const width=(b[1]-b[0])/s.length*100;
        const value=b[i]==null?L("无数据","Unmeasured"):fmt(b[i])+(i===6?"×":"%");
        return `<i data-band="${j}" style="width:${width}%;--amount:${100*(b[i]||0)/max}%;opacity:${b[i]==null?0.15:1}" title="${fmt(b[0]+1)}–${fmt(b[1])} · ${value}"></i>`;
      }).join("")}</div><small>${fmt(max)}${i===6?"×":"%"}</small></div>`;
    }).join("");
    box.innerHTML=`<div class="qc-row"><label>${L("序列","Sequence")} <select id="qc-sequence">${rows.map((t,i)=>`<option value="${i}" ${i===selected?"selected":""}>${esc(t.sequence)}</option>`).join("")}</select></label><b>${fmt(s.length)} bp</b></div>
      <p>${L("最多预览 24 条最长序列，每个色条最多合并","Up to 24 longest records. Each bar pools up to")} ${fmt(s.stride)} ${L("个窗口。拖动滑块或点选色条，查看区间统计。","windows. Pick a bar or move the slider to inspect a region.")}</p>
      <div class="qc-row qc-facts">${[[L("缺口","Gaps"),seq[7]],["GC",seq[2],"%"],[L("基因","Genes"),seq[12]],["CDS",seq[15],"%"],[L("左端重复","Left units"),seq[10]],[L("右端重复","Right units"),seq[11]]].filter(r=>r[1]!=null).map(([k,v,u])=>`<span>${k} <b>${fmt(v)}${u||""}</b></span>`).join("")}</div>
      <div id="qc-lanes">${bars}</div>
      <input aria-label="${L("选择区间","Select interval")}" id="qc-position" type="range" min="0" max="${bands.length-1}" value="0" step="1">
      <div id="qc-range"></div><div id="qc-interval-actions" class="qc-row"></div>`;
    el("sequence").onchange=e=>{selected=Number(e.target.value);tracks(box,d);};
    const choose=i=>{
      const b=bands[i];
      el("position").value=i;
      el("lanes").querySelectorAll("[data-band]").forEach(node=>node.classList.toggle("chosen",Number(node.dataset.band)===i));
      el("range").innerHTML=`<h3>${esc(s.sequence)}　${fmt(b[0]+1)} – ${fmt(b[1])} bp</h3><p>${specs.map(([n,k])=>n+" "+(b[k]==null?"—":fmt(b[k])+(k===6?"×":"%"))).join("　·　")}</p>`;
      const host=el("interval-actions");
      host.replaceChildren();
      for(const key of ["windows","gaps","genes","transcripts","junctions","cds_boundaries","repeat_intervals","candidate_centromeres","agp_parts"]){
        if(!Object.hasOwn(d.tables,key))continue;
        const link=document.createElement("button");
        link.type="button";link.className="btn small secondary";
        link.textContent=L(tableLabel(key),key.replaceAll("_"," "))+" ↗";
        link.onclick=()=>openTable(key,"",{sequence:s.sequence,start:b[0]+1,end:b[1]});
        host.appendChild(link);
      }
    };
    el("position").oninput=e=>choose(Number(e.target.value));
    el("lanes").onclick=e=>{const k=e.target.dataset.band;if(k!=null)choose(Number(k));};
    choose(0);
  }
  function openTable(name,text="",coords=null){
    tab="tables";table=name;term=text;offset=0;interval=coords;
    panel();
    el("panel").scrollIntoView({block:"nearest"});
  }
  function details(box,d){
    const labels=Object.entries(d.tables).map(([k,v])=>{
      const title=L(tableLabel(k),"");
      return `<option value="${esc(k)}" ${k===table?"selected":""}>${title?esc(title)+" · ":""}${esc(k)}　(${fmt(v.rows)})</option>`;
    }).join("");
    box.innerHTML=`<form id="qc-search" class="qc-row">
        <select aria-label="${L("结果表","Table")}" id="qc-table">${labels}</select>
        <div class="qc-row"><input id="qc-query" value="${esc(term)}" maxlength="180" placeholder="${L("在全表中搜索 ID 或关键词","Search IDs or text in full table")}"><button class="btn small primary">${L("搜索","Search")}</button></div>
        ${btn("tsv",L("下载整表 TSV","Full TSV"))}</form>
        ${interval?.exact_id&&table==="transcripts"?`<div class="qc-row"><p>${L("来源分组与相位模式","Source group and phase pattern")} · ${esc(interval.exact_id)}</p>${btn("all",L("全部转录本","All transcripts"))}${btn("phase-back",L("返回来源分组","Back to groups"))}</div>`:interval?.exact_id?`<div class="qc-row"><p>${table==="busco_hits"?L("精确标记","Exact marker"):L("精确功能交集","Exact combination")} · ${esc(interval.exact_id)}</p>${btn("all",table==="busco_hits"?L("全部命中","All hits"):L("查看全部基因","All genes"))}</div>`:interval?`<div class="qc-row"><p>${L("与所选区间相交","Overlaps")} · ${esc(interval.sequence)}　${fmt(interval.start)} – ${fmt(interval.end)} bp</p>${btn("all",L("清除范围","Clear region"))}</div>`:""}
        <p>${table.startsWith("busco")?L("S 完整单拷贝，D 完整重复，F 片段化，M 未检出。点击差异标记可查命中，坐标列按 BUSCO 原表保留。","S single, D duplicated, F fragmented, M missing. Select a changed marker to review hits. Positions as reported by BUSCO."):L("坐标从 1 开始，两端均包含。空白表示不适用或没有数据。","Coordinates are 1-based inclusive. Empty cells are unavailable or inapplicable.")}</p>
        ${table==="functional_intersections"?`<p>${L("点击组合编号查看基因。S 后各位按以下顺序排列，1 表示命中。","Select an ID for member genes. Each 1 after S marks a hit, in this order.")} ${esc((d.functions?.sources||[]).map(r=>r[0]).join(" · "))}</p>`:""}
        ${table==="phase_sources"?`<p>${L("点击模式计数查看转录本。按 CDS 第 2 列分组，点号表示未注明，空白表示混合来源。L 为此前累计 CDS 长度，phase_only 仅符合 (−L) mod 3，remainder_only 仅符合 L mod 3，all_zero 全为 0，neither 两者均不符。excluded 含单段、首段非零、信息不全或区间冲突的模型。","Select a category count for transcripts. A dot means unspecified and a blank means mixed CDS sources. For previous length L, phase_only follows (−L) mod 3, remainder_only follows L mod 3, all_zero fits both. The neither column counts models where both rules fail. Excluded includes single parts, nonzero first phase, missing values and interval conflicts.")}</p>`:""
        }<div id="qc-data" tabindex="0"></div>
        <div class="qc-row qc-pages">${btn("previous",L("上一页","Previous"))}<small id="qc-count" role="status"></small>${btn("next",L("下一页","Next"))}</div>`;
    el("table").onchange=e=>openTable(e.target.value);
    el("search").onsubmit=e=>{e.preventDefault();term=el("query").value;offset=0;rows();};
    el("tsv").onclick=()=>download(table+".tsv");
    if(el("phase-back"))el("phase-back").onclick=()=>openTable("phase_sources");
    if(el("all"))el("all").onclick=()=>openTable(table,term);
    el("next").onclick=()=>{offset+=100;rows();};
    el("previous").onclick=()=>{offset=Math.max(0,offset-100);rows();};
    rows();
  }
  async function rows(){
    const version=++pageRequest;
    const host=el("data");
    el("count").textContent=L("读取中…","Loading…");
    el("previous").disabled=el("next").disabled=true;
    host.replaceChildren();
    try{
      const params=new URLSearchParams({q:term,offset,...interval});
      const res=await api(paths(record.id)+"/table/"+encode(table)+"?"+params);
      if(version!==pageRequest||!host.isConnected)return;
      const head=res.columns.map(c=>`<th scope="col">${esc(c)}</th>`).join("");
      const phaseColumns=new Set(["phase_only","remainder_only","all_zero","neither","excluded"]);
      const body=res.rows.map(row=>`<tr>${row.map((c,i)=>table==="phase_sources"&&phaseColumns.has(res.columns[i])&&Number(c)>0?
        `<td><button type="button" class="qc-link" data-exact="${esc(row[0])}.${esc(res.columns[i])}">${esc(c)} ↗</button></td>`:(table==="functional_intersections"&&res.columns[i]==="exact_id")||(table==="busco_changes"&&res.columns[i]==="marker")?
        `<td><button type="button" class="qc-link" data-exact="${esc(c)}">${esc(c)} ↗</button></td>`:`<td>${esc(c)}</td>`).join("")}</tr>`).join("");
      host.innerHTML=`<table><thead><tr>${head}</tr></thead><tbody>${body}</tbody></table>`;
      host.onclick=e=>{const id=e.target.dataset.exact;if(id)openTable(table==="phase_sources"?"transcripts":table==="busco_changes"?"busco_hits":"gene_hits","",{exact_id:id});};
      host.scrollTop=host.scrollLeft=0;
      el("count").textContent=res.rows.length?fmt(offset+1)+" – "+fmt(offset+res.rows.length)+(term||interval?"":" / "+fmt(record.result.tables[table].rows)):L("没有匹配记录","No matching rows");
      el("next").disabled=!res.more;
      el("previous").disabled=!offset;
    }catch(e){if(host.isConnected&&version===pageRequest)el("count").textContent=e.message;}
  }
  // Export and provenance

  function provenance(d){
    return `<h3>${L("本次评估的输入","Inputs for this assessment")}</h3>
      <p>${esc(d.options.source||L("没有提供来源说明。请保留原始输入，以便复算。","Source not supplied. Keep the originals for recomputation."))}</p>
      <div class="qc-origin">${Object.entries(d.inputs).map(([key,f])=>`<div>
        <b>${esc(names()[key]?.[0]||key)} · ${esc(f.name)}</b>　${size(f.bytes)}
        <code>SHA-256　${esc(f.sha256)}</code></div>`).join("")}</div>
      <h3>PhytoFlow ${esc(d.version)}　·　${L("参数记录","Run options")}</h3>
      <pre>${esc(JSON.stringify(d.options,null,2))}</pre>
      <p>${L("ZIP 记录文件名、参数、来源说明与原始字节的 SHA-256，未打包原文件。重开仅查看快照。重新计算需使用原始输入。","The ZIP records filenames, options, source and SHA-256 hashes. Reopening inspects a snapshot. Keep the original files to recalculate.")}</p>`;
  }
  async function plot(box,d){
    const key=figure, item=record;
    box.innerHTML=`<div class="qc-row">${chips(d.figures,key,figureLabel)}
      <div>${btn("svg",L("下载 SVG","Save SVG"))} ${btn("book",L("加入研究报告","Add to report"))}</div></div>
      <div id="qc-image"><small>${L("读取中…","Loading…")}</small></div>`;
    box.querySelector(".qc-choices").onclick=e=>{if(e.target.dataset.choice){figure=e.target.dataset.choice;panel();}};
    el("svg").onclick=()=>download(key+".svg");
    el("book").disabled=true;
    const target=el("image");
    try{
      const blob=await (await binary(asset(item,key+".svg"))).blob();
      if(!target.isConnected)return;
      dropImage();
      objectURL=URL.createObjectURL(blob);
      const img=document.createElement("img");img.src=objectURL;img.alt=figureLabel(key);target.replaceChildren(img);
      el("book").disabled=false;
      el("book").onclick=async()=>Story.add({svg:await blob.text(),source:Workspace.label("quality"),
        name:d.options.label+" · "+figureLabel(key),caption:d.options.source,
        method:"PhytoFlow "+d.version+" · "+JSON.stringify(d.options),demo:false});
    }catch(e){target.textContent=e.message;}
  }
  function panel(){
    const d=record.result;
    dropImage();pageRequest++;
    const tabs={summary:L("总览","Overview")};
    if(d.figures.length)tabs.figures=L("评估图","Figures")+" "+d.figures.length;
    if(d.tracks?.length)tabs.tracks=L("区间查询","Explore regions");
    tabs.tables=L("数据表","Tables")+" "+Object.keys(d.tables).length;
    tabs.review=L("复查项","Flags")+" "+Object.keys(d.flags).length;
    tabs.provenance=L("来源与参数","Sources");
    const nav=el("switch");
    nav.innerHTML=chips(Object.keys(tabs),tab,k=>tabs[k]);
    nav.onclick=e=>{if(e.target.dataset.choice){tab=e.target.dataset.choice;panel();}};
    const box=el("panel");
    box.replaceChildren();
    box.onclick=e=>{const b=e.target.closest("[data-jump]");if(b)openTable(b.dataset.jump,b.dataset.term);};
    if(tab==="summary")box.innerHTML=overview(d);
    if(tab==="figures")plot(box,d);
    if(tab==="tracks")tracks(box,d);
    if(tab==="tables")details(box,d);
    if(tab==="review")box.innerHTML=review(d);
    if(tab==="provenance")box.innerHTML=provenance(d);
  }
  function resultView(){
    const d=record.result;
    const badge=record.snapshot?L("已核验快照","Verified snapshot"):record.mode==="pipeline"?L("组装任务 · 已核验回导","Verified assembly job"):record.mode==="reference"?L("公开数据 · 本地重算","Public data · recomputed"):L("本机计算","Computed locally");
    return `<article class="qc-card qc-output">
      <header class="qc-row">
        <div><span class="qc-kicker">${badge}</span><h2>${esc(d.options.label)}</h2></div>
        <div>${d.assembly&&compareNames.every(k=>Object.hasOwn(d.tables,k))?btn("collect",L("加入多组装比较","Add to comparison")):""} ${record.snapshot?"":btn("zip",L("完整结果 ZIP","Results ZIP"),true)+" "+btn("html",L("离线报告 HTML","Offline HTML"))}</div>
      </header>
      ${record.snapshot?`<p>${L("已核对 ZIP 内各文件的摘要值。来源由提供者声明，快照不会重新执行分析。","File hashes match this archive's manifest. Source is user-supplied. No analysis was rerun.")}</p>`:""}
      ${record.mode==="reference"?PlantStudies.citation("quality",true):d.options.source?.length>200?`<details class="study-source"><summary>${L("查看来源说明","Data source notes")}</summary><p>${esc(d.options.source)}</p></details>`:d.options.source?`<p>${esc(d.options.source)}</p>`:""}
      ${Object.keys(d.flags).length?`<button type="button" id="qc-review">${L("有","Review")} ${Object.keys(d.flags).length} ${L("类记录可复查，查看行号与说明","categories of flags with line references")} →</button>`:""}
      <div id="qc-switch"></div><div id="qc-panel"></div></article>`;
  }
  function show(container){
    root=container;
    dropImage();
    const locked=task?"disabled":"";
    root.innerHTML=`<header class="view-header"><div><h1>${Workspace.section("research")}<small>Genome QC</small></h1>
      <p>${L("从已有的组装或注释出发，检查连续性、基因结构与功能覆盖率。","Evaluate continuity, gene models and functional coverage from existing assemblies or annotations.")}</p></div>
      <div class="rs-ties">${Workspace.helpButton("quality")}</div></header>
      ${Workspace.tabBar("quality")}
      <div id="gq-formats"></div>
      <section id="qc-home">
        <div id="qc-assembly-pipe"></div>
        <div class="qc-row qc-top"><div>
          ${record?btn("toggle",editing?L("返回结果","Show results"):L("评估其他数据","New assessment"),false,locked):""}
          ${record?btn("reference",L("运行拟南芥案例","Run Arabidopsis"),false,locked):""}
          ${PlantStudies.available?btn("example-files",L("下载拟南芥输入 · ZIP","Arabidopsis inputs · ZIP"),false,locked):""}</div>
          <button type="button" class="qc-link" id="qc-open" ${locked}>↥　${L("重开评估 ZIP","Reopen assessment ZIP")}</button>
          <input type="file" id="qc-snapshot" accept=".zip" hidden>
        </div>
        <div id="qc-error" role="alert" ${notice?"":"hidden"}>${esc(notice)}</div>
        ${task?`<div id="qc-status" class="qc-row"><div><progress></progress><b id="qc-progress" role="status"></b></div>
          ${btn("cancel",L("取消本次评估","Cancel run"),false,task.stopping?"disabled":"")}</div>`:""}
        <div id="qc-compare" class="qc-card" hidden></div>
        ${!record?caseStudy():""}
        ${editing?inputs():""}
        ${record?resultView():""}
        <footer>${L("已有组装评估在本机运行。外部程序仅在组装任务中单独提交。退出前请保存 ZIP。","Assessment runs locally. External tools require a separate assembly job submission. Save a ZIP before closing.")}</footer>
      </section>`;
    attach();
    window.AssemblyPipe?.mount(el("assembly-pipe"),key=>{
      if(task)throw Error(L("请等待当前评估结束","Wait for the current assessment"));
      return calculate("pipeline",[],{key});
    });
    window.InputFormats?.mount($("gq-formats"),"M1");
    if(el("toggle"))el("toggle").onclick=()=>{editing=!editing;notice="";show(root);};
    el("open").onclick=()=>el("snapshot").click();
    el("snapshot").onchange=e=>{
      const file=e.target.files[0];if(file)calculate("snapshot",[["snapshot",file]]);
    };
    el("reference").onclick=reference;
    if(el("example-files"))el("example-files").onclick=async e=>{
      const button=e.currentTarget, label=button.textContent;
      button.disabled=true;button.textContent=L("正在打包…","Preparing…");
      try{
        await Story.save(await api("/api/plant-studies/assembly-inputs",{method:"POST"}));
      }catch(error){toast(error.message);}
      finally{button.disabled=false;button.textContent=label;}
    };
    if(!PlantStudies.available)(root.querySelector(".qc-case")||el("reference")).hidden=true;
    if(task){
      progress();
      el("cancel").onclick=()=>{task.stopping=true;el("cancel").disabled=true;release(task.id);progress();};
    }
    refreshComparison();
    if(record){
      if(el("collect"))el("collect").onclick=collect;
      if(el("zip"))el("zip").onclick=()=>download("PhytoFlow_Genome_QC.zip");
      if(el("html"))el("html").onclick=()=>download("report.html");
      if(el("review"))el("review").onclick=()=>{tab="review";panel();};
      panel();
    }
  }
  function accept(tool,items,excerpt=""){
    if(task)throw Error(L("请先等本次评估结束。","Wait for the current assessment."));
    if(tool==="genomeZip"){
      Workspace.open("quality");
      return calculate("snapshot",[["snapshot",items[0]]]);
    }
    if((files.size||JSON.stringify(form)!==JSON.stringify(defaults()))&&!confirm(L("替换上次的评估输入和参数？","Replace the assessment draft and options?")))return;
    files.clear();form=defaults();notice=excerpt;editing=true;
    items.forEach((f,i)=>{if(f)files.set(["assembly","annotation","functions"][i],f);});
    Workspace.open("quality");
    el("form").scrollIntoView({block:"nearest"});
  }
  return {show,reference,accept};
})();
