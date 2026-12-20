/* Inspect small slices only. A suggested destination does not imply validated data.
   A tool may receive the selected files only after an explicit import action. */
window.Intake=(()=>{
  "use strict";
  const L=(zh,en)=>state.lang==="zh"?zh:en, MiB=1024**2;
  let generation=0, current=null;
  const fmt=f=>f.size>=MiB?(f.size/MiB).toFixed(1)+" MiB":Math.ceil(f.size/1024)+" KiB";
  const has=(r,...fields)=>fields.every(f=>r.columns?.includes(f));
  function header(line){
    // Single header record only. Analysis tools perform their own full parsing.
    const sep=line.includes("\t")?"\t":",", parts=[];
    let word="",quoted=false;
    for(let i=0;i<line.length;i++){
      const c=line[i];
      if(quoted&&c==='"'&&line[i+1]==='"'){i++;word+=c;}
      else if(c==='"')quoted=!quoted;
      else if(c===sep&&!quoted){parts.push(word.trim());word="";if(parts.length>512)return [];}
      else word+=c;
    }
    return quoted?[]:parts.concat(word.trim());
  }
  async function identify(file){
    const sample=new Uint8Array(await file.slice(0,65536).arrayBuffer());
    const ends=re=>re.test(file.name);
    const item=(type,columns=[])=>({file,type,columns});
    if(!sample.length)return item("empty");
    if(sample[0]===80&&sample[1]===75){
      const tail=await file.slice(-131072).text();
      // File names are hints only. The matching data reader checks the archive.
      if(tail.includes("figure_book.json")&&tail.includes("manifest.json"))return item("book");
      if(tail.includes("summary.json")&&tail.includes("manifest.json")&&tail.includes("options.json")&&tail.includes("flags.tsv"))return item("genomeZip");
      if(tail.includes("project.sha256")&&tail.includes("project.json"))return item("evolutionZip");
      if(tail.includes("workspace.json")&&tail.includes("project.json"))return item("evidenceZip");
      if(tail.includes("recipe.json")&&tail.includes("input_data.tsv"))return item("chartZip");
      if(tail.includes("manifest.json")&&tail.includes("inputs.json"))return item("analysisZip");
      if(tail.includes("fit/nodes.tsv")&&tail.includes("fit/edges.tsv"))return item("fitZip");
      if(tail.includes("settings.tsv")&&tail.includes("fit.R"))return item("kit");
      return item(ends(/\.xlsx$/i)?"sheet":"zip");
    }
    if(sample[0]===31&&sample[1]===139){
      if(ends(/\.(gff3?|gtf)\.gz$/i))return item("gffGz");
      if(ends(/\.(fa|fas|fna|fasta|fai)\.gz$/i))return item("sequenceGz");
      return item(ends(/\.f(ast)?q\.gz$/i)?"reads":"gzip");
    }
    if(sample.includes(0))return item("unknown");
    let text;
    try{text=new TextDecoder("utf-8",{fatal:true}).decode(sample,{stream:file.size>sample.length}).trimStart();}
    catch{return item("encoding");}
    if(!text)return item("empty");
    const lines=text.split(/\r?\n/,5);
    if(text.startsWith(">")){
      const seq=lines.slice(1).filter(line=>!line.startsWith(">")).join("").replace(/\s/g,"").slice(0,1000);
      return item(ends(/\.faa$|\.pep(\.fa(sta)?)?$/i)||/[EFILPQZ*]/i.test(seq)?"protein":"sequence");
    }
    if(ends(/\.f(ast)?q$/i)||text[0]==="@"&&lines[2]?.startsWith("+"))return item("reads");
    if(ends(/\.fai$/i)&&/^[^\t]+\t\d+/.test(lines[0]))return item("index");
    if(text[0]==="{"&&(/"analysis"\s*:/.test(text)||ends(/inputs\.json$/i)))return item("analysisJson");
    if(ends(/\.gff3?$|\.gtf$/i)||text.startsWith("##gff"))return item("gff");
    if(text.startsWith("HMMER")||ends(/\.hmm$/i))return item("hmm");
    if(text[0]==="("&&/[(),:;]/.test(text))return item("tree");
    const h=header(lines[0]),r=item("table",h);
    if(!h.length||h.length<2)return item("unknown");
    if(has(r,"family","group_id"))return item("map",h);
    if(has(r,"assembly","sequence","length"))return item("lengths",h);
    if(/^(id|gene_id|transcript_id|protein_id|#?query)$/i.test(h[0])&&/^(database|db|source|seed_ortholog)$/i.test(h[1]))return item("functions",h);
    if(has(r,"assembly")&&h.some(x=>["genes","BUSCO_C","BUSCO_D","annotated","QV","LAI"].includes(x)))return item("qc",h);
    if(has(r,"gene_id","species","length_aa"))return item("family",h);
    if(has(r,"gene_id","module","GS","MM"))return item("nodes",h);
    if(has(r,"Source","Target","Weight"))return item("edges",h);
    if(has(r,"sample"))return item("design",h);
    if(/^(orthogroup|group_id|og)$/i.test(h[0])||ends(/Orthogroups\.GeneCount/i))return item("copies",h);
    if(h.some(x=>/^(log2(foldchange|fc)|padj|pvalue|fdr)$/i.test(x)))return item("differential",h);
    const values=header(lines[1]||"").slice(1);
    if(h.length>=3&&values.length>1&&values.every(v=>v!==""&&Number.isFinite(Number(v)))){
      return item(/^(gene_id|geneid|gene|id)$/i.test(h[0])?"expression":"matrix",h);
    }
    return r;
  }
  function describe(type){
    return ({
      book:L("研究图册","Figure book"),empty:L("空文件","Empty file"),unknown:L("待核对","Unrecognized"),encoding:L("请转换为 UTF-8","Convert to UTF-8"),
      sequence:"FASTA",index:"FAI",reads:"FASTQ",protein:L("蛋白 FASTA","Protein FASTA"),tree:"Newick",gff:"GFF / GTF",hmm:"HMM",
      gffGz:"GFF / GTF · gzip",sequenceGz:"FASTA / FAI · gzip",functions:L("功能注释","Functional hits"),genomeZip:L("组装与注释评估包","Genome assessment ZIP"),
      lengths:L("组装长度表","Sequence lengths"),qc:L("评估表","Assembly QC"),map:L("家族映射表","Family map"),
      family:L("家族成员","Family members"),copies:L("拷贝数表","Copy counts"),design:L("样本信息","Sample design"),
      nodes:L("节点表","Nodes"),edges:L("边表","Edges"),expression:L("候选表达矩阵","Possible expression matrix"),
      differential:L("差异结果","DE results"),matrix:L("数值矩阵","Numeric matrix"),table:L("数据表","Table"),sheet:"Excel",
      analysisZip:L("研究结果包","Analysis ZIP"),analysisJson:L("分析输入","Analysis inputs"),chartZip:L("绘图包","Plot ZIP"),
      evidenceZip:L("证据项目","Evidence project"),evolutionZip:L("进化项目","Evolution project"),
      fitZip:L("WGCNA 结果","WGCNA fit"),kit:L("WGCNA 计算包","WGCNA kit"),gzip:"GZIP",zip:"ZIP"
    })[type];
  }
  function suggest(items){
    const choices=[],n=items.length,first=items[0];
    const get=(...types)=>items.find(x=>types.includes(x.type));
    const add=(tool,title,reason,files=[],guideOnly=false)=>choices.push({tool,title,reason,files,guideOnly});
    const jump=(k,r)=>add(k,Workspace.section(Workspace.parent(k)),r,[],true);
    if(n===1){
      const z=first.type;
      if(z==="book")add("story",L("打开研究图册","Open figure book"),L("核对图形和图注后继续编辑。","Verify figure data and captions."),[first]);
      if(z==="genomeZip")add("genomeZip",L("重开基因组评估","Reopen genome assessment"),L("核对摘要后查看明细与图形。","Check hashes and inspect the tables and figures."),[first]);
      if(z==="analysisZip"||z==="analysisJson")add("restore",L("恢复分析草稿","Restore analysis inputs"),L("只恢复输入和参数，预览需重新计算。","Inputs and settings only. Run again to see results."),[first]);
      if(z==="fitZip")add("restore-fit",L("查看 WGCNA 结果","Review WGCNA"),L("在本机验证已有结果，无需 R。","Verify saved results locally, without R."),[first]);
      if(z==="evolutionZip"||z==="evidenceZip")add(z.slice(0,-3),Workspace.label(z.slice(0,-3)),L("核对项目并在本机重算。","Check and recalculate the saved project locally."),[first]);
      if(z==="chartZip")add("chart",L("恢复绘图工坊图稿","Reopen plot"),L("核验数据及配方并重绘。","Validate data and recipe, then render."),[first]);
      if(z==="kit")jump("network",L("计算包还没有拟合结果。完成 R 计算后再查看结果。","No fit yet. First run the R kit."));
      if(z==="tree")jump("evolution",L("在项目中补充物种表、树与外类群。","Start a project with species, tree and outgroup roles."));
      if(z==="differential")jump("evidence",L("核对差异列和参考版本，可在基因证据中加载。","Check the contrast and reference before evidence import."));
      if(z==="table"||z==="sheet"||z==="differential")jump("studio",L("选择合适图表并映射列名。","Choose a chart and map your columns."));
      if(z==="family")add("family",Workspace.label("family"),L("按物种与基因 ID 核对成员。","Compare members by species and gene ID."),[first]);
    }
    const assembly=get("sequence","sequenceGz","index"), annotation=get("gff","gffGz"), functions=get("functions");
    if([assembly,annotation,functions].filter(Boolean).length===n&&(assembly||annotation)&&(!functions||annotation)){
      add("quality",Workspace.label("quality"),L("核对文件分配后再运行评估。可继续添加功能表、重复序列或外部报告。","Review files before running. Add tracks, functional hits or QC reports."),[assembly,annotation,functions]);
    }
    if(items.every(x=>["sequence","index"].includes(x.type))){
      add("sequences",Workspace.label("assembly"),L("分块读取长度。索引不含碱基组成，请勿同时选同一组装的两种格式。","Read in chunks. FAI lacks base content. Supply only one format per assembly."),items);
    }
    if(items.every(x=>x.type==="reads"))jump("rnaseq",L("原始读段使用路径模式。大型比对建议选服务器，须先配置参考与样本。","Set paths for reads, reference and samples. Consider SSH for large alignments."));
    if(items.every(x=>["protein","hmm","gff","sequence"].includes(x.type))&&get("protein","hmm","gff"))
      jump("genefamily",L("在鉴定页指定蛋白或基因组、结构注释及查询路径。","Specify sequence, annotation and query paths in the family tool."));
    const pair=(a,b)=>a&&((n===1&&!b)||(n===2&&b));
    const sizes=get("lengths"),qc=get("qc"),copies=get("copies","matrix"),map=get("map");
    if(pair(sizes,qc))add("assembly",Workspace.label("assembly"),L("按 assembly 列对齐评估信息。","Link QC by assembly name."),[sizes,qc]);
    if(copies&&n===1)add("pan",Workspace.label("pan"),L("需为每个材料的非负整数拷贝数。请核对外类群。","Check for non-negative copy counts and select outgroups."),[copies]);
    if(pair(copies,map))add("panfamily",Workspace.label("panfamily"),map?L("按 group_id 一一匹配每行。","Check group IDs before running."):
      L("还需 family 和 group_id 映射表。","Add a family and group_id mapping table."),[copies,map]);
    const expr=get("expression","matrix"),design=get("design");
    if(pair(expr,design)){
      if(!design||has(design,"condition"))add("rna",Workspace.label("rna"),
        L("仅接受整数基因计数。请核对分组并指定共同对照。","Integer gene counts only. Check groups and choose a control."),[expr,design]);
      add("fit",L("WGCNA 建网","Fit WGCNA"),
        (expr.columns.length-1)+L(" 个候选样本列。需 15–200 个独立样本，请确认计数或对数尺度。"," possible samples. Requires 15–200 independent samples. Confirm counts or log scale."),[expr,design]);
    }
    const nodes=get("nodes"),edges=get("edges");
    if(pair(nodes,edges))add("network",L("筛选共表达网络","Filter a network"),L("核对 GS 性状、所属模块和边权重。","Check trait, module assignments and edge weights."),[nodes,edges]);
    return choices;
  }
  async function applyChoice(c){
    const {tool,files}=c;
    if(c.guideOnly){Workspace.open(tool);return;}
    const [a,b]=files.map(x=>x?.file);
    if(tool==="quality"||tool==="genomeZip")return GenomeQC.accept(tool,files.map(x=>x?.file));
    if(tool==="sequences")return Research.accept("assembly",{},files.map(x=>x.file));
    if(tool==="restore"||tool==="restore-fit")return Research.accept(tool,a);
    if(tool==="story")return Story.load(a);
    if(tool==="chart"){
      if(!BioCharts.canLeave())return;
      switchView("studio");switchStudioTab("gallery");
      return BioCharts.reopen(a);
    }
    if(tool==="evidence"||tool==="evolution")return switchView(tool,{projectFile:a});
    if(a.size+(b?.size||0)>24*MiB)throw Error(L("表格超过 24 MiB，建议拆分或在服务器预处理。","Tables exceed 24 MiB. Split them or summarize on a server."));
    const read=async f=>f?new TextDecoder("utf-8",{fatal:true}).decode(await f.arrayBuffer()):"";
    const [primary,secondary]=await Promise.all([read(a),read(b)]);
    if($("view-home").classList.contains("active"))await Research.accept(tool,{primary,secondary});
  }
  function reset(){
    ++generation;current=null;
    const box=$("ws-intake");
    box.hidden=true;box.replaceChildren();
  }
  function paint(){
    if(!current)return;
    const box=$("ws-intake");
    const {items,message,waiting}=current;
    const choices=items?suggest(items):[];
    const names=(items||[]).map(({file,type,columns})=>`<li>
      <span title="${esc(file.name)}">${esc(file.name)}</span><i>${fmt(file)}</i><b>${describe(type)}</b>
      ${columns.length?`<small>${esc(columns.slice(0,4).map(h=>h.slice(0,22)).join(" · "))}${columns.length>4?" …":""}</small>`:""}
    </li>`).join("");
    box.hidden=false;
    box.innerHTML=`<header><strong>${L("本机文件识别","Inspect local files")}</strong>
        <button type="button" class="btn secondary small" id="ws-clear">${L("清除选择","Clear files")}</button></header>
        <div class="ws-intake-grid"><div>${items?`<ul>${names}</ul><small>${L("根据文件头和包内目录推测。请在计算前核对单位、样本和外类群。","Inferred from headers and archive contents. Check units, samples and outgroups.")}</small>`:""}</div>
        <section>${choices.map((c,i)=>`<button type="button" data-import-choice="${i}" data-intake="${c.tool}">
          <span><strong>${esc(c.title)}</strong><small>${esc(c.reason)}</small></span>
          <b>${c.guideOnly?L("只打开工具","Open only"):L("导入","Import")} →</b></button>`).join("")}
          ${items&&!choices.length?`<p>${L("未找到可靠匹配。可尝试单独选择一个文件、配套的两张表，或批量选择 FASTA 和索引。","No reliable match. Try a single file, a pair of related tables, or a set of sequences.")}</p><button class="btn secondary" data-guide>${L("对照输入格式","Check input formats")}</button>`:""}</section></div>
        <div id="ws-load-note" class="${message?"rs-error":""}">${esc(waiting?L("正在读取文件头…","Reading headers…"):message||"")}</div>`;
    $("ws-clear").onclick=reset;
    for(const button of box.querySelectorAll("[data-import-choice]"))button.onclick=async()=>{
      const token=generation;
      const controls=[...box.querySelectorAll("button"),$("ws-choose")];
      controls.forEach(b=>b.disabled=true);
      try{
        await applyChoice(choices[Number(button.dataset.importChoice)]);
        if(generation===token&&!$("view-home").classList.contains("active"))reset();
      }catch(e){if(token===generation){current.message=e.message;paint();}}
      finally{controls.forEach(b=>b.disabled=false);}
    };
  }
  async function choose(files){
    if(!files.length||$("ws-choose").disabled)return;
    const token=++generation;
    current={waiting:true};paint();
    try{
      if(files.length>48)throw Error(L("请每次选择不超过 48 个文件。","Select up to 48 files."));
      const items=[];
      for(const f of files){
        items.push(await identify(f));
        if(generation!==token)return;
      }
      current={items};paint();
    }catch(e){
      if(generation===token){current={message:e.message};paint();}
    }
  }
  function mount(){
    const input=$("ws-files"),drop=$("ws-drop");
    $("ws-choose").onclick=()=>input.click();
    input.onchange=()=>{const files=[...input.files];input.value="";choose(files);};
    drop.ondragover=e=>{if(e.dataTransfer.types.includes("Files")){e.preventDefault();drop.classList.add("drag");}};
    drop.ondragleave=e=>{if(!drop.contains(e.relatedTarget))drop.classList.remove("drag");};
    drop.ondrop=e=>{e.preventDefault();drop.classList.remove("drag");choose([...e.dataTransfer.files]);};
    paint();
  }
  // Do not let a misplaced file drop navigate away and discard unsaved work.
  for(const name of ["dragover","drop"])window.addEventListener(name,e=>{
    if(e.dataTransfer?.types.includes("Files"))e.preventDefault();
  });
  return {mount};
})();
