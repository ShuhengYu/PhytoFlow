"use strict";
(function(){
  const {tr:L,get,post,file,option,field,button:B,msg}=ComparativeUI;
  const model={task:"family",backend:"native",source:"example",dirs:{},values:{},key:"",file:null};
  const tasks=()=>({
    family:L("联合家族鉴定、建树、共线性与 Ka/Ks","Joint family, trees, synteny & Ka/Ks"),
    family_tree:L("联合家族与树 · 互为最佳命中 Ka/Ks","Joint family & trees · reciprocal Ka/Ks"),
    absence:L("缺失位点核查 · tblastn / miniprot","Locus review · tblastn / miniprot"),
    micro:L("多材料微共线性 · 侧翼锚定","Multi-accession micro-synteny"),
    haplotype:L("编码单倍型与启动子变异","Coding haplotypes & promoter variation"),
    sv:L("结构变异 × 基因与表达","Structural variants × genes & expression"),
    species:L("同源分群、分歧时间与家族变化","Orthology, dates & family changes"),
    orthology:L("同源分群 · OrthoFinder","Orthogroups · OrthoFinder"),
    dating:L("分歧时间 · MCMCTree","Divergence dating · MCMCTree"),
    expansion:L("扩张与收缩 · CAFE5","Family change · CAFE5")
  });
  const labels=()=>({
    native:L("本机 · PATH","Native · PATH"),wsl:"WSL · Ubuntu-22.04",ssh:L("SSH · 已保存节点","SSH · saved node")
  });
  const projectKind=task=>task.startsWith("family")?"family":["micro","absence","haplotype","sv"].includes(task)?task:"species";
  function setProject(file){
    if(model.task==="sv"&&model.file&&model.file!==file){
      model.values.sv_independent_targets=false;
      model.values.sv_allow_unfiltered=false;
    }
    model.file=file;
    model.fromWizard=false;
  }
  let handoffKey="";
  function open(task="species",key=""){
    if(key){
      if(task!=="sv"||!/^cmp_\d{8}_\d{6}_[a-f0-9]{12}$/.test(key))throw Error(L("无效的结构变异任务","Invalid SV job"));
      setProject(null);
      model.values.sv_allow_unfiltered=false;
      model.values.sv_independent_targets=false;
      Object.assign(model,{key,backend:"native",source:"upload"});
    }else if(projectKind(model.task)!==projectKind(task))setProject(null);
    handoffKey=key;
    model.task=task;$("view-research").dataset.currentTool="";Workspace.open("family");
  }
  let mountNo=0;
  async function mount(root){
    if(model.fromWizard)setProject(null);
    const mountID=++mountNo,alive=()=>mountID===mountNo&&root.isConnected;
    root.className="cv";
    root.innerHTML=`<div class="cv-panel" role="status">${L("读取执行设置…","Reading execution settings…")}</div>`;
    let cfg;
    try{cfg=await get("/config");}catch(e){msg(root.firstChild,e.message,"error");return;}
    if(!alive())return;
    if(!cfg.examples)model.source="upload";
    const defaults={...cfg.defaults,review_e:cfg.defaults.evalue,...model.values};
    const Q=sel=>root.querySelector(sel),input=k=>Q(`[data-param="${k}"]`),q=k=>Q(`[data-cv="${k}"]`);
    const choices=(o,chosen)=>Object.entries(o).map(([k,v])=>option(k,v,chosen)).join("");
    const number=(name,label,lo,hi,step=1)=>field(label,`<input type="number" data-param="${name}" min="${lo}" max="${hi}" step="${step}" value="${esc(defaults[name])}" required>`);
    const tick=(name,label)=>`<label><input type="checkbox" data-param="${name}" ${defaults[name]?"checked":""}> ${label}</label>`;
    const profiles=cfg.profiles.map(p=>option(p.id,p.name+" · ≤"+p.max_threads,defaults.profile_id)).join("");
    root.innerHTML=`<section class="cv-panel">
      <header class="cv-head"><div><div class="cv-kicker">Comparative genomics</div>
        <h2>${L("物种与材料联合分析","Joint species & accession analyses")}</h2>
        <p class="cv-note">${L("统一身份键，联合比对和建树。每次运行保存输入、命令、工具版本、日志与校验值。","Stable member IDs and joint alignment. Inputs, commands, tools, logs and checksums accompany each run.")}</p></div>
        ${B("loci",L("位点与剂量分析 →","Locus & dosage →"))}</header>
      <div class="cv-fields">
        ${field(L("分析流程","Workflow"),`<select data-task>${choices(tasks(),model.task)}</select>`)}
        ${field(L("执行环境","Backend"),`<select data-backend>${choices(labels(),model.backend)}</select>`)}
        ${field(L("输入","Inputs"),`<select data-source>${cfg.examples?option("example",L("真实公开案例","Public study"),model.source):""}${option("upload",L("本地项目 ZIP","Input ZIP"),model.source)}</select>`)}
      </div>
      <div class="cv-light" data-study></div>
      <div data-scope>
        ${field(L("联合鉴定范围","Family scope"),`<select data-param="family_mode">${choices({cross_species:L("种间 · 两个以上物种","Across species"),within_species:L("种内 · 同一物种不同材料","Within species · distinct accessions")},defaults.family_mode)}</select>`)}
        <p class="cv-caption" data-scope-note></p></div>
      <div data-flanks><div class="cv-fields">
        ${number("flank_genes",L("每侧提取基因数","Flank size per side"),2,25)}
        ${number("flank_support",L("每侧最少有序同源对","Min ordered pairs per side"),1,25)}
      </div><p class="cv-caption">${L("按基因顺序比较，单独标出缺失的同源标签和序列边界。","Comparison uses gene order. Unmapped genes and contig edges remain distinct.")}</p></div>
      <div data-search><div class="cv-fields">
        ${field(L("核查方式","Review mode"),`<select data-param="absence_backend">${choices({tblastn:"tblastn",miniprot:L("miniprot · 剪接感知","miniprot · splice aware"),both:L("双后端 · 逐位点并列","Both · compare by locus")},defaults.absence_backend)}</select>`)}
        ${number("min_coverage",L("最低查询覆盖比例","Min query coverage"),.5,1,"any")}
        ${number("min_identity",L("最低一致性比例","Min identity fraction"),.3,1,"any")}
        ${number("review_e","tblastn · E",1e-100,1,"any")}
      </div><p class="cv-caption">${L("双后端保留两份独立结果，逐位点核对冲突。未命中记为未知。可靠缺失需要有明确来源的独立事件。","Dual mode retains both reviews and compares each locus. A miss stays unknown. Supported absence requires an independently sourced event.")}</p></div>
      <div data-project-wizard></div>
      <div data-variant>
        <div class="cv-fields">${number("promoter_bp",L("上游启动子长度 · bp","Promoter span · bp"),1000,2000)}</div>
        <div data-sv-options><div class="cv-fields">
          ${number("sv_flank_bp",L("启动子外上游及下游各 · bp","Each outer flank · bp"),0,100000)}
          ${number("sv_min_size",L("最短事件 · bp（易位除外）","Min length · bp, except TRA"),1,1e9)}
          ${number("sv_min_gq",L("VCF 最低 GQ","Minimum VCF GQ"),0,100000)}
          ${number("sv_min_dp",L("VCF 最低 DP","Minimum VCF DP"),0,100000)}
        </div><div class="cv-bar">${tick("sv_allow_unfiltered",L("允许 VCF 中未评估过滤状态的记录（FILTER 为点号）","Allow unevaluated VCF records (FILTER is a dot)"))}</div>
        <div class="cv-bar">${tick("sv_independent_targets",L("计算区域富集。已确认变异和目标基因都未按彼此重叠筛选，且 GFF3 声明完整染色体范围。","Test enrichment. Calls and target genes were selected independently of their overlap and GFF3 declares full chromosome bounds."))}</div>
        <p class="cv-caption">${L("未确认时只统计区域命中数。富集使用 999 次染色体循环平移，默认种子为 731。","Without confirmation only region hits are counted. Enrichment uses 999 circular shifts per chromosome with default seed 731.")}</p>
        <p class="cv-caption">${L("GQ、DP 设为 0 可不要求该字段。已知零深度、未通过样本过滤和缺失 GT 均保留未知。","Set GQ and DP to 0 to allow absent fields. Zero depth, failed sample filters and missing GT stay unknown.")}</p></div>
        <div data-assemble></div>
      </div>
      <div data-upload><div class="cv-bar"><input type="file" data-zip accept=".zip" aria-label="ZIP"><small data-current></small></div>
      <details><summary>${L("项目格式与输入限制","Input format and limits")}</summary><div data-how></div></details></div>
      <div data-remote class="cv-light"><div class="cv-fields">
        ${field(L("已保存 SSH 配置","Saved SSH profile"),`<select data-param="profile_id">${option("",L("选择节点","Choose node"),defaults.profile_id)}${profiles}</select>`)}
        ${field("Python ≥ 3.10",`<input data-param="python" value="${esc(defaults.python)}" required>`)}
        ${B("servers",L("节点设置","Manage nodes"))}</div>
        <p class="cv-caption">${L("预检仅传递执行程序。正式运行还将传送分析输入，请核实节点权限和数据使用范围。","Preflight sends program files only. An analysis also transfers inputs. Verify permission to use this node.")}</p></div>
      <details data-binaries>
        <summary>${L("工具目录与环境诊断","Binary directories & diagnostics")}</summary>
        ${field(L("优先搜索的可信工具目录，每行一个。留空使用后端 PATH。","Trusted directories in priority order, one per line. Blank uses the backend PATH."),`<textarea rows="2" data-dirs spellcheck="false"></textarea>`)}
        <div data-wsl><p class="cv-caption">${L("在 Windows 终端中核对发行版，再在 Ubuntu 中安装依赖。使用隔离环境时请填入 bin 路径。","Check the distribution in Windows, then install in Ubuntu. Specify bin paths for isolated environments.")}</p>
        <pre>wsl.exe --list --verbose\nwsl.exe -d Ubuntu-22.04 --exec python3 --version</pre>
        ${B("managed",L("填入本地验证环境目录","Fill local validation directories"))}</div>
        <p class="cv-caption">${L("Linux 安装参考。解析包和版本取决于平台，请先核实依赖，安装后重新预检。无版本横幅的工具需要包管理器记录。","Linux installation recipe. Package resolution varies by platform. Check dependencies, install, then recheck. Bannerless tools require package metadata.")}</p>
        <pre class="cv-wrap">${esc(cfg.install)}\nmicromamba run -n phytoflow-evolution which hmmsearch</pre>
      </details>
      <details data-settings><summary>${L("线程、随机种子和分析参数","Threads, seeds & analysis settings")}</summary>
        <div class="cv-fields"><div data-threads>${number("threads",L("线程上限","Thread cap"),1,32)}</div>${number("seed",L("随机种子","Seed"),1,1e8)}</div>
        <div data-family>
          <div class="cv-fields">${number("evalue","E · i-E",1e-100,1,"any")}${number("trim_occupancy",L("最小非空比例","Min occupancy"),.05,1,"any")}${number("max_pairs",L("YN00 配对上限","YN00 pair cap"),1,10000)}</div>
          <div class="cv-bar">${tick("automatic",L("trimAl 自动模式","trimAl automatic"))}${tick("fast_tree_search","IQ-TREE · -fast")}</div>
          <p class="cv-caption">${L("为便于逐字节复核，MAFFT 固定单线程。超限配对按种子抽样。","MAFFT is single-threaded for reproducibility. Excess pairs are sampled with the supplied seed.")}</p></div>
        <div data-date>
          <div class="cv-fields">${number("burnin","Burn-in",100,1e8)}${number("samples",L("每链样本","Samples per chain"),200,500000)}${number("thin",L("抽稀间隔","Thinning"),1,10000)}</div>
          ${tick("prior_check",L("另跑两条先验链","Two additional prior-only chains"))}</div>
      </details>
      <div class="cv-bar">${B("probe",L("工具预检","Tool Preflight"),"secondary")}${B("submit",L("运行分析","Run analysis"),"primary")}<small data-deps></small></div>
      <div data-notice role="alert" hidden></div>
      <div class="cv-zone" data-run-history><div class="cv-bar"><h3>${L("任务与结果","Runs & results")}</h3><select aria-label="${L("任务历史","Run history")}" data-history></select>${B("refresh",L("刷新","Refresh"))}</div>
        <div data-results aria-live="polite"></div></div>
      </section>
      <div class="cv-zone"><h3>${L("已有家族表的比较","Compare existing family tables")}</h3><p class="cv-caption">${L("下方按已鉴定成员汇总，独立于上方的联合鉴定与建树。","The summaries below use previously identified members, separately from joint reconstruction.")}</p></div>`;
    const result=Q("[data-results]"),notice=Q("[data-notice]"),history=Q("[data-history]");
    const dirs=Q("[data-dirs]"),zip=Q("[data-zip]");
    function chooseProject(file){
      const reset=model.task==="sv"&&model.file&&model.file!==file;
      setProject(file);
      if(reset){
        input("sv_independent_targets").checked=false;
        input("sv_allow_unfiltered").checked=false;
        msg(notice,L("已更换项目，请重新确认过滤条件与富集前提。","Project changed. Recheck the filter and enrichment assumptions."));
      }
      Q("[data-current]").textContent=file?.name||"";
    }
    const builder=VariantProject.mount(Q("[data-assemble]"),blob=>{
      wizard.invalidate();zip.value="";chooseProject(blob);
    });
    const wizard=ProjectBuilder.mount(Q("[data-project-wizard]"),{
      startEdit:()=>{
        if(model.file&&!model.fromWizard){
          zip.value="";builder.reset();builder.setTask(model.task);chooseProject(null);
        }
      },
      config:()=>{
        const names=model.task==="sv"?["promoter_bp","sv_flank_bp","sv_min_dp","sv_min_gq"]:model.task==="haplotype"?["promoter_bp"]:[];
        return Object.fromEntries(names.map(k=>[k,input(k).value]));
      },
      clear:(file,settingsOnly)=>{
        if(file&&file!==model.file)return;
        if(!file){builder.reset();builder.setTask(model.task);}
        if(settingsOnly){model.file=null;model.fromWizard=false;Q("[data-current]").textContent="";return;}
        zip.value="";chooseProject(null);
      },
      selectProject:file=>{chooseProject(file);model.fromWizard=true;},
      run:()=>q("submit").click()
    });
    function sync(){
      const family=model.task.startsWith("family"),study=family?"family":"species";
      const sv=model.task==="sv",hap=model.task==="haplotype",local=model.task==="micro"||sv,search=model.task==="absence",locus=local||search||hap;
      const custom=locus||model.source==="upload";
      Q("[data-source]").disabled=locus;
      Q('[data-source] option[value="upload"]').textContent=locus?
        L("向导或已有 ZIP","Wizard or existing ZIP"):L("本地项目 ZIP","Input ZIP");
      Q("[data-source]").value=custom?"upload":model.source;
      Q("[data-backend]").disabled=local;
      Q("[data-backend]").value=local?"native":model.backend;
      Q("[data-scope]").hidden=!family||!custom;
      Q("[data-scope-note]").textContent=input("family_mode").value==="within_species"?
        L("至少两份同种材料。互惠命中或共线支持等位或复制候选，不能单独定性。","At least two accessions of one species. Reciprocal hits and synteny suggest candidate allelic or copy relationships."):
        L("至少两个物种。区分直系与旁系同源需进一步核对树与共线性。","At least two species. Review trees and synteny for ortholog and paralog assignments.");
      Q("[data-flanks]").hidden=model.task!=="micro";
      Q("[data-variant]").hidden=!sv&&!hap;
      Q("[data-sv-options]").hidden=!sv;
      builder.setTask(model.task);
      wizard.setTask(model.task);
      Q("[data-search]").hidden=!search;
      const mode=input("absence_backend").value;
      input("review_e").closest("label").hidden=mode==="miniprot";
      Q("[data-binaries]").hidden=Q("[data-settings]").hidden=q("probe").hidden=local;
      Q("[data-settings]").hidden=model.task==="micro"||hap;
      Q("[data-threads]").hidden=sv;
      Q("[data-upload]").hidden=!custom;
      Q("[data-remote]").hidden=local||model.backend!=="ssh";
      Q("[data-wsl]").hidden=local||model.backend!=="wsl";
      Q("[data-family]").hidden=!family;
      Q("[data-date]").hidden=!["species","dating"].includes(model.task);
      Q("[data-current]").textContent=model.file?.name||"";
      dirs.value=model.dirs[model.backend]||"";
      const group=search&&mode!=="tblastn"?"absence_"+mode:model.task;
      Q("[data-deps]").textContent=local?L("本机计算 · 无外部依赖","Local · no external tools"):cfg.tasks[group].join(" · ");
      input("threads").max=model.backend==="ssh"?Math.min(8,cfg.profiles.find(p=>p.id===input("profile_id").value)?.max_threads||8):32;
      input("trim_occupancy").disabled=input("automatic").checked;
      if(hap||sv){
        Q("[data-study]").textContent=VariantProject.summary(model.task);
        Q("[data-how]").innerHTML=VariantProject.help(model.task);
        return;
      }
      if(locus){
        Q("[data-study]").textContent=L("可在材料与文件向导中建立项目，或选用已有 ZIP。上限 512 MiB。","Use the project wizard or choose an existing ZIP, up to 512 MiB.");
        Q("[data-how]").innerHTML=`<p>${L("在根目录放置 project.json、targets.tsv、各材料的 code.gff.gz。","At ZIP root include project.json, targets.tsv and code.gff.gz per accession.")}
          ${local?L("另需 homology.tsv，至少两份材料。","Add homology.tsv for two or more materials."):L("另需 queries.faa 与每份材料的 code.fna.gz。","Add queries.faa and code.fna.gz per material.")}</p>
          <code>phytoflow.${model.task}/1 · species[] · code, species, accession, assembly_version, annotation_version</code>
          <pre class="cv-wrap">${local?"targets.tsv → code  gene_id  family\nhomology.tsv → code  gene_id  group_id":"targets.tsv → code  locus_id  subgenome  query_id  seqid  start  end  [gene_id  source  event  evidence]"}</pre>
          <small>${local?L("GFF3 gene 的 ID 必须与同源表一致。只用唯一、顺序一致、双侧支持的锚点。","Match GFF3 gene IDs to the map. Anchors require unique ordered matches on each side."):
            L("坐标采用从 1 开始的闭区间，三项均为 NA 时搜索全组装。区间事件需注明来源和证据。","Use 1-based inclusive coordinates or three NA fields for the whole assembly. Source and evidence required for interval events.")+" independent_deletion / assay_absence / syntenic_deletion"}</small>`;
        return;
      }
      const about=family?L("WRKY · 拟南芥 Col-0 × 白菜 Chiifu · PF03106.23 · 完整蛋白集","WRKY · Arabidopsis Col-0 × B. rapa Chiifu · PF03106.23 · whole proteomes"):
        L("十字花目五物种 · 24 个定年位点 · 独立的全量家族表与时间树","Five Brassicales · 24 dating loci · separate full counts & time tree");
      Q("[data-study]").innerHTML=`${custom?L("仅接受数据文件，解压前检查路径，ZIP ≤512 MiB。","Data-only ZIP ≤512 MiB. Paths checked before extraction."):about}
        ${cfg.examples?` <a href="${file("example/"+study+".zip")}" download>${L("下载完整案例输入","Download complete example")}</a>`:`<p class="cv-caption">${L("未安装可选案例包。请使用自己的项目。","Optional study pack unavailable. Supply your own project.")}</p>`}`;
      Q("[data-how]").innerHTML=family?
        `<p>${L("ZIP 根目录放入 project.json、family.hmm，以及每份材料的 code.fna.gz、code.gff.gz 或标准化的 code.jsonl.gz。种内需不同材料，种间需不同物种。","At ZIP root use project.json, family.hmm and code.fna.gz + code.gff.gz or code.jsonl.gz per assembly. Select distinct accessions or distinct species as appropriate.")}</p><code>phytoflow.family/1 · family_mode · species[] · code, species, accession, assembly_version, annotation_version</code>`:
        `<p>${L("ZIP 根目录放入 project.json，至少三个物种。独立同源分群可每物种放一份 code.faa.gz。若未提供蛋白 FASTA，则从 orthologs.tsv 读取标记蛋白。定年需 orthologs.tsv、有根树、校准和时间单位。CAFE5 需 counts.tsv、时间树及来源。","Place project.json at ZIP root. Use at least three taxa. For OrthoFinder provide code.faa.gz per taxon or use the marker proteins in orthologs.tsv. Dating requires orthologs.tsv, a rooted tree, calibrations and time units. CAFE5 requires counts.tsv and a sourced dated tree.")}</p><code>phytoflow.orthology/1 · taxa, calibrations, time_unit_ma, count_tree, dated_source</code>`;
    }
    dirs.oninput=()=>{wizard.invalidate(true);model.dirs[model.backend]=dirs.value;};
    for(const k of ["task","backend","source"])Q(`[data-${k}]`).onchange=e=>{
      wizard.invalidate();
      if(k==="task"&&projectKind(model.task)!==projectKind(e.target.value)){
        chooseProject(null);zip.value="";
      }
      model[k]=e.target.value;if(k==="backend")Q("[data-binaries]").open=model.backend==="wsl";sync();
    };
    zip.onchange=()=>{const chosen=zip.files[0];wizard.invalidate();builder.reset();chooseProject(chosen||null);sync();};
    q("managed").onclick=()=>{wizard.invalidate();model.dirs.wsl="~/.local/share/phytoflow/v091-diamond2/bin\n~/.local/share/phytoflow/v091-tools/bin";sync();};
    q("loci").onclick=()=>Workspace.open("panfamily");
    q("servers").onclick=()=>switchView("servers");
    root.querySelectorAll("[data-param]").forEach(c=>c.oninput=()=>{
      wizard.invalidate(true);
      model.values[c.dataset.param]=c.type==="checkbox"?c.checked:c.value;
      if(["automatic","family_mode","absence_backend","profile_id"].includes(c.dataset.param))sync();
      if(c===input("absence_backend")&&model.key)watch(model.key);
    });
    sync();
    let seq=0;
    async function watch(key,wait=false){
      const stamp=++seq;model.key=key;
      if(!key){result.innerHTML=`<small>${L("暂无运行记录","No runs yet")}</small>`;return;}
      try{
        const s=await get("/jobs/"+key+(wait?"?wait_seconds=60":""));
        if(!alive()||stamp!==seq)return;
        const mode=input("absence_backend").value;
        const task=model.task==="absence"&&mode!=="tblastn"?"absence_"+mode:model.task;
        ComparativeResults.display(result,s,task);
        const current=[...history.options].find(el=>el.value===key);
        if(current)current.textContent=title(s);
        if(["queued","running"].includes(s.status)&&alive())watch(key,true);
      }catch(e){if(stamp===seq)msg(notice,e.message,"error");}
    }
    const title=s=>`${new Date(s.started*1000).toLocaleString()} · ${s.task} · ${s.backend} · ${s.status}`;
    async function reload(key){
      const data=await get("/jobs");if(!alive())return;
      const id=data.some(d=>d.key===key)?key:(data[0]?.key||"");
      history.innerHTML=data.map(d=>option(d.key,title(d),id)).join("");history.hidden=!data.length;
      await watch(id);
    }
    history.onchange=()=>watch(history.value);
    function settings(probe){
      const task=probe?"preflight":model.task,local=["micro","sv"].includes(task),backend=local?"native":model.backend;
      const req={backend,task,source:probe?"example":Q("[data-source]").value,bin_dirs:local?[]:dirs.value.split(/\r?\n/).map(d=>d.trim()).filter(Boolean)};
      for(const el of root.querySelectorAll("[data-param]")){
        if(el.closest("[hidden]")||el.disabled||probe&&!["profile_id","python","threads"].includes(el.dataset.param))continue;
        if(!el.checkValidity()){el.closest("details")?.setAttribute("open","");el.reportValidity();throw Error(L("请检查参数","Check parameters"));}
        if(el.dataset.param!=="automatic")req[el.dataset.param]=el.type==="checkbox"?el.checked:el.type==="number"?el.valueAsNumber:el.value;
      }
      if(task.startsWith("family")&&input("automatic").checked)req.trim_occupancy=null;
      if(task==="absence"){req.evalue=req.review_e;delete req.review_e;}
      if(backend==="ssh"&&!req.profile_id)throw Error(L("请先选择已保存的 SSH 节点","Choose a saved SSH node"));
      return req;
    }
    let sending=false;
    async function submit(probe){
      if(sending)return;
      const req=settings(probe);
      if(req.source==="upload"&&(!model.file||model.file.size>512*1024**2))throw Error(L("请选择项目 ZIP，最大 512 MiB","Choose an input ZIP, up to 512 MiB"));
      if(req.backend==="ssh"&&!probe&&!confirm(L("将把本次输入和分析程序传至所选节点。确认执行？","Transfer these inputs and analysis code to the selected node and run?")))return;
      sending=true;q("submit").disabled=q("probe").disabled=true;
      msg(notice,L("正在提交…","Submitting…"));
      try{
        const digest=wizard.digestFor(model.file);
        const headers={"Content-Type":"application/octet-stream","X-PhytoFlow-Settings":encodeURIComponent(JSON.stringify(req))};
        if(digest)headers["X-PhytoFlow-Preview"]=digest;
        const job=req.source==="upload"?await get("/upload",{method:"POST",headers,body:model.file}):await post("/jobs",req);
        model.key=job.key;msg(notice,"");
        await reload(job.key);
      }finally{sending=false;q("submit").disabled=q("probe").disabled=false;}
    }
    root.addEventListener("click",async e=>{
      const action=e.target.closest("[data-cv]")?.dataset.cv;
      if(!action)return;
      try{
        if(["probe","submit"].includes(action))await submit(action==="probe");
        if(action==="refresh")await reload(model.key);
        if(action==="cancel"&&model.key){await post("/jobs/"+model.key+"/cancel",{});await watch(model.key);}
      }catch(e){msg(notice,e.message,"error");}
    });
    const incoming=handoffKey;
    try{
      await reload(model.key);
      if(incoming&&alive()&&incoming===handoffKey){
        handoffKey="";
        if(model.key===incoming)history.closest(".cv-zone").scrollIntoView({block:"start"});
        else msg(notice,L("未找到刚提交的任务，请刷新任务历史。","Submitted run missing. Refresh the run history."),"error");
      }
    }catch(e){msg(notice,e.message,"error");}
  }
  window.Comparative={mount,open};
})();
