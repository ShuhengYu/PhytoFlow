"use strict";
(function(){
  const {tr:L,option,field,get,post,read,exportPost,metrics,button:B,msg}=ComparativeUI;
  const model={choice:"wrky",result:null,request:null,inputs:{},draft:false,values:{alpha:.05,lfc:1,baseline:"",call_tolerance:.25,tandem_gap:10}};
  const choices=()=>({
    wrky:L("拟南芥 · WRKY","Arabidopsis · WRKY"),
    flc:L("8 份油菜 · FLC","8 rapeseed assemblies · FLC"),
    dosage:L("油菜 · 深度与表达","Rapeseed · dosage & expression"),
    upload:L("导入我的数据","My data")
  });
  const sources=()=>({
    wrky:`${L("拟南芥 Col-0 · Pfam PF03106.23 双阈值与 N0.HOG。叶片 WT 45 天对 25 天，三流程完整结果中按候选基因提取。","Arabidopsis Col-0 · Pfam PF03106.23 thresholds vs N0.HOG. WT leaves, day 45 vs 25. Candidate rows from three complete fits.")} <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289280" target="_blank" rel="noreferrer">GSE289280</a> · CPM`,
    flc:`${L("8 份 HZAU 注释与文献表 47、52 交叉核对。C02 的缺失与同源交换替换分列，Quinta 的 C08 命中保留为定位冲突。该案例未配 WGS 深度。","Eight HZAU annotations compared with Tables 47 and 52. C02 deletions and homoeologous replacements remain distinct. Quinta has a conflicting C08 hit. No paired WGS depth here.")} <a href="https://doi.org/10.1038/s41477-019-0577-7" target="_blank" rel="noreferrer">Song et al.</a>`,
    dosage:`${L("6 个再合成甘蓝型油菜系，S1、S5、S10 三代。按 WGS 变异预选 24 个同源位点对，16/18 份有配对叶片 RNA。C:A 为总剂量 4 假设下的相对剂量，深度比为滑窗占比的 2 倍。小样本探索。","Six resynthesized B. napus lines, S1/S5/S10. WGS variation selected 24 homoeolog pairs before matching 16/18 leaf RNA samples. C:A is relative to an assumed total of four, depth ratio is twice the window fraction. Exploratory small samples.")} <a href="https://doi.org/10.5281/zenodo.5348235" target="_blank" rel="noreferrer">Bird et al. · CC BY 4.0</a>`,
    upload:L("数据按 accession、locus_id 和 gene_id 对齐。分别保留注释拷贝、深度剂量与表达记录。","Join by accession, locus_id and gene_id. Annotation counts, depth calls and expression records remain distinct.")
  });
  let serial=0;
  async function mount(root){
    root.className="cv";
    const token=++serial,alive=()=>token===serial&&root.isConnected;
    const Q=s=>root.querySelector(s),q=k=>Q(`[data-cv="${k}"]`);
    const keys=["members","loci","depth","expression","deg"];
    let examples=false,formats,depthConfig;
    try{
      const [cfg,registry]=await Promise.all([get("/config"),InputFormats.catalog()]);
      depthConfig=cfg;
      examples=cfg.examples;
      formats=Object.fromEntries(registry.map(r=>[r.id,r]));
    }catch(e){root.textContent=e.message;return;}
    const required=k=>esc(formats[k].fields.join(", "));
    if(!alive())return;
    if(!examples)model.choice="upload";
    const names=LocusViews.names();
    const numeric=(k,label,min,max,step=1)=>field(label,`<input data-param="${k}" type="number" min="${min}" max="${max}" step="${step}" value="${esc(model.values[k])}" ${k==="baseline"?"":"required"}>`);
    root.innerHTML=`<section class="cv-panel">
      <div class="cv-head"><div>
        <div class="cv-kicker">Pan-gene family</div>
        <h2>${L("家族位点、拷贝数与表达","Loci, copy number & expression")}</h2>
        <p class="cv-note">${L("追踪材料 × 位点 × 成员。全基因组同源群频率和累积曲线请用泛基因组。","Track accessions × loci × members. Genome-wide group frequencies and accumulation curves are in Pan-genome.")}</p></div>
        ${B("genome",L("泛基因组 →","Pan-genome →"))}</div>
      <div class="cv-tabs">${Object.entries(choices()).filter(([k])=>examples||k==="upload").map(([k,v])=>`<button type="button" data-choice="${k}">${v}</button>`).join("")}</div>
      <div class="cv-bar">${B("review",L("缺失位点核查","Review absence"))}${B("micro",L("微共线性锚定","Micro-synteny"))}
        ${B("haplotype",L("单倍型与启动子","Haplotypes & promoters"))}${B("sv",L("SV 交叉解析","SV intersections"))}</div>
      <p class="cv-note" data-source></p>
      <div data-depth-panel></div>
      <div data-import-box>
        <div class="cv-fields">${keys.map(k=>field(names[k],`<input data-tsv="${k}" type="file" accept=".tsv,.txt"><small data-loaded="${k}"></small>`)).join("")}</div>
        ${B("clear",L("清空文件","Clear inputs"))}
        ${field(L("预期亚基因组与顺序 · 留空自动识别","Expected subgenomes in order · blank to detect"),`<input type="text" placeholder="A,B,D  /  At,Dt" data-param="subgenomes" value="${esc(model.values.subgenomes||"")}">`)}
        <p class="cv-caption">${L("按逗号分隔。若某一侧在全表都缺失，请明确列出预期标签。","Separate labels by commas. Declare a subgenome explicitly if it is missing from every row.")}</p>
        <details><summary>${L("必需字段与判定依据","Required fields and call criteria")}</summary>
          <dl class="cv-ledger">
            <dt>members</dt><dd>${required("members")} · ${L("无命中填 NA","Use NA for missing hits")}</dd>
            <dt>loci</dt><dd>${required("loci")} · present / reliable_absence / unknown / conflict
              <br>${L("缺失需 source 与 event 或 evidence。未知与冲突的 annotation_copy_count 填 NA。","Supported absence requires source plus event or evidence. Unknown or conflicting annotation counts must be NA.")}</dd>
            <dt>${L("重复类型","Duplicates")}</dt><dd>copy_id, allele_id, seqid, gene_order, synteny_block, synteny_screened · ${L("无共线性筛查时保留未定类型。","Without a synteny screen, dispersed calls remain unresolved.")}</dd>
            <dt>depth</dt><dd>${required("depth")} · ${L("剂量判定须注明 source","Dose calls require source")} · depth_ratio / log2_ratio / mean_depth + reference_depth · ${L("可选 copy_number。缺剂量时仅在显式设置基线后推定。","Optional copy_number. Inferring dosage requires an explicit baseline.")}</dd>
            <dt>expression</dt><dd>${required("expression")} · TPM / CPM · ${L("重复样本须有 sample_id，可加 line 与 generation。","Replicates require sample_id. Optional line and generation.")}</dd>
            <dt>deg</dt><dd>${required("linked_deg")} · ${L("可加 de_status，未检验保留 NA。","Optional de_status. Preserve NA for untested values.")}</dd>
          </dl>
        </details></div>
      <details data-settings><summary>${L("阈值和剂量判定","Thresholds and dosage calls")}</summary>
        <div class="cv-fields">${numeric("alpha","FDR <",1e-15,1,"any")}${numeric("lfc","|log₂ FC| ≥",0,100,"any")}${numeric("tandem_gap",L("串联间隔基因上限","Max tandem gap"),0,200)}
          ${numeric("baseline",L("基线拷贝数（可选）","Reference copies (optional)"),1,100)}${numeric("call_tolerance",L("最大取整误差","Max rounding error"),0,.49999,"any")}</div>
        <p class="cv-caption">${L("仅对有来源的独立深度比，在给定基线且原始剂量为空时按误差限推断剂量。","Only ratios with provenance can yield an inferred dose when a baseline is provided and the original dose is missing.")}</p>
      </details>
      <div class="cv-bar">${B("analyze",L("计算与核对","Analyze"),"primary")}${B("export",L("输入、结果与校验表 ZIP","Inputs, results & hashes · ZIP"))}
        <small data-pending></small></div>
      <div data-notice role="status" hidden></div><div data-report></div></section>
      <div class="cv-zone"><h3>${L("按同源群映射家族","Map families to orthogroups")}</h3>
        <p class="cv-caption">${L("下方为同源群映射汇总，未经深度核查。","These group summaries have not been verified by read depth.")}</p></div>`;
    const report=Q("[data-report]"),notice=Q("[data-notice]");
    const fail=e=>msg(notice,e.message,"error");
    const changed=()=>{
      model.result=model.request=null;report.replaceChildren();q("export").hidden=true;msg(notice,"");
      Q("[data-pending]").textContent=L("输入已变更，待计算。","Inputs changed. Run to update.");
    };
    function sync(){
      root.querySelectorAll("[data-choice]").forEach(b=>b.setAttribute("aria-pressed",b.dataset.choice===model.choice));
      Q("[data-source]").innerHTML=sources()[model.choice];
      Q("[data-import-box]").hidden=model.choice!=="upload";
      q("export").hidden=!model.result;
      for(const k of keys)Q(`[data-loaded="${k}"]`).textContent=model.inputs[k]?.name||"";
      if(model.choice==="upload"&&model.draft)msg(notice,L("格式片段，仅用于核对字段。请在载入完整原始表后进行研究分析。","Format excerpt. Load complete original tables for research analysis."),"warn");
    }
    function display(data){
      const s=data.summary,e=s.expression,t=s.inference;
      q("export").hidden=false;
      Q("[data-pending]").textContent="";
      report.innerHTML=`<div class="cv-zone" data-overview>
        ${e?metrics([[L("表达行","Rows"),e.records],[L("缺失表达","Missing"),e.missing],[L("实测为零","Measured zero"),e.measured_zero],
          [L("配对行","Paired"),e.paired],[L("可估相关","Correlations"),t?`${t.correlations}/${t.strata}`:null],[L("分组对比","Pairwise"),t?.pairwise]]):""}
        <div data-membership></div><div data-matrix></div><div data-bias></div><div data-plot></div></div>
        ${data.tables.expression||data.tables.deg?`<div class="cv-zone" data-links></div>`:""}
        <div class="cv-zone"><h3>${L("可追溯结果表","Traceable tables")}</h3><div data-grids></div></div>
        <details class="cv-zone"><summary>${L("输入 SHA-256 与参数","Input SHA-256 & parameters")}</summary><pre class="cv-wrap">${esc(JSON.stringify({parameters:data.parameters,sources:data.sources,summary:s},null,2))}</pre></details>`;
      for(const k of ["membership","matrix","bias","plot"])LocusViews[k](Q(`[data-${k}]`),data);
      if(Q("[data-links]"))LocusViews.links(Q("[data-links]"),data,fail);
      LocusViews.tabs(Q("[data-grids]"),data.tables);
    }
    function lock(isBusy){
      root.querySelectorAll("[data-choice], [data-tsv], [data-param], [data-cv=analyze], [data-cv=clear], [data-cv=export]").forEach(b=>b.disabled=isBusy);
    }
    async function run(){
      const req={};
      for(const c of root.querySelectorAll("[data-param]")){
        if(c.dataset.param==="subgenomes"){
          if(model.choice==="upload"&&c.value.trim())req.subgenomes=c.value.split(/[,，]/).map(x=>x.trim());
          continue;
        }
        if(!c.checkValidity()){Q("[data-settings]").open=true;c.reportValidity();return;}
        req[c.dataset.param]=c.value===""?null:c.valueAsNumber;
      }
      if(model.choice==="upload"){
        if(!Object.keys(model.inputs).length)throw Error(L("请至少载入一张 TSV","Load at least one TSV"));
        if(model.draft)throw Error(L("当前为格式片段。请清空并选择完整表格。","Format excerpt. Clear it and choose complete tables."));
        req.inputs=Object.fromEntries(Object.entries(model.inputs).map(([k,v])=>[k,v.text]));
      }else req.example=model.choice;
      changed();lock(true);msg(notice,L("核对身份、缺失值及分层检验…","Checking IDs, missing data and strata…"));
      try{
        const result=await post("/loci",req);
        if(!alive())return;
        model.request=req;model.result=result;msg(notice,"");display(result);
      }finally{lock(false);}
    }
    root.querySelectorAll("[data-choice]").forEach(b=>b.onclick=()=>{
      if(model.choice===b.dataset.choice&&model.result)return;
      model.choice=b.dataset.choice;changed();sync();if(model.choice!=="upload")run().catch(fail);
    });
    root.querySelectorAll("[data-tsv]").forEach(c=>c.onchange=async()=>{
      const k=c.dataset.tsv,f=c.files[0];if(!f)return;
      changed();lock(true);
      try{
        if(model.draft){model.inputs={};model.draft=false;}
        delete model.inputs[k];model.inputs[k]={name:f.name,text:await read(f)};
      }catch(e){fail(e);}finally{c.value="";lock(false);sync();}
    });
    root.querySelectorAll("[data-param]").forEach(c=>c.oninput=()=>{model.values[c.dataset.param]=c.value;changed();});
    q("analyze").onclick=()=>run().catch(fail);
    q("genome").onclick=()=>Workspace.open("pan");
    q("review").onclick=()=>Comparative.open("absence");
    q("micro").onclick=()=>Comparative.open("micro");
    q("haplotype").onclick=()=>Comparative.open("haplotype");
    q("sv").onclick=()=>Comparative.open("sv");
    DepthExtract.mount(Q("[data-depth-panel]"),depthConfig,(text,key)=>{
      if(!alive())return;
      if(q("analyze").disabled)throw Error(L("请等待当前表格操作结束","Wait for the current table operation"));
      if(model.draft&&!confirm(L("清除格式片段并导入深度表？","Clear format excerpts and import depth?")))return;
      if(!model.draft&&model.inputs.depth&&!confirm(L("替换当前深度表？其他表格保留。","Replace the current depth table? Other tables will be kept.")))return;
      if(model.draft){model.inputs={};model.draft=false;}
      model.inputs.depth={text,name:key+" · depth.tsv"};model.choice="upload";changed();sync();
      return true;
    });
    q("clear").onclick=()=>{model.inputs={};model.draft=false;model.values.subgenomes=Q('[data-param="subgenomes"]').value="";changed();sync();};
    q("export").onclick=async()=>{
      if(!model.request)return;
      lock(true);try{await exportPost("/loci?download=true",model.request,"PhytoFlow_loci_"+model.choice+".zip");}catch(e){fail(e);}finally{lock(false);}
    };
    sync();
    if(model.result)display(model.result);
    else if(model.choice!=="upload")run().catch(fail);
  }
  function loadDraft(inputs){
    if(Object.keys(model.inputs).length&&!confirm(L("替换位点工作台中的现有输入？","Replace existing locus drafts?")))return;
    Object.assign(model,{inputs,choice:"upload",draft:true,result:null,request:null});
    $("view-research").dataset.currentTool="";
    Workspace.open("panfamily");
  }
  function loadReview(text,key){
    if(Object.keys(model.inputs).length&&!confirm(L("用核查结果替换位点工作台的现有输入？","Replace the current locus draft with reviewed calls?")))return;
    Object.assign(model,{inputs:{loci:{name:key+" · loci.tsv",text}},choice:"upload",draft:false,result:null,request:null});
    model.values.subgenomes="";
    $("view-research").dataset.currentTool="";
    Workspace.open("panfamily");
  }
  window.Loci={mount,loadDraft,loadReview};
})();
