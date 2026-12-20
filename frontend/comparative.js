"use strict";
(function(){
  const {tr:L,get,post,file,option,field,button:B,msg}=ComparativeUI;
  const model={task:"family",backend:"native",source:"example",dirs:{},values:{},key:"",file:null};
  const tasks=()=>({
    family:L("联合家族鉴定、建树、共线性与 Ka/Ks","Joint family, trees, synteny & Ka/Ks"),
    family_tree:L("联合家族与树 · 互为最佳命中 Ka/Ks","Joint family & trees · reciprocal Ka/Ks"),
    species:L("同源分群、分歧时间与家族变化","Orthology, dates & family changes"),
    orthology:L("同源分群 · OrthoFinder","Orthogroups · OrthoFinder"),
    dating:L("分歧时间 · MCMCTree","Divergence dating · MCMCTree"),
    expansion:L("扩张与收缩 · CAFE5","Family change · CAFE5")
  });
  const labels=()=>({
    native:L("本机 · PATH","Native · PATH"),wsl:"WSL · Ubuntu-22.04",ssh:L("SSH · 已保存节点","SSH · saved node")
  });
  function open(task="species"){
    model.task=task;$("view-research").dataset.currentTool="";Workspace.open("family");
  }
  let mountNo=0;
  async function mount(root){
    const mountID=++mountNo,alive=()=>mountID===mountNo&&root.isConnected;
    root.className="cv";
    root.innerHTML=`<div class="cv-panel" role="status">${L("读取执行设置…","Reading execution settings…")}</div>`;
    let cfg;
    try{cfg=await get("/config");}catch(e){msg(root.firstChild,e.message,"error");return;}
    if(!alive())return;
    if(!cfg.examples)model.source="upload";
    const defaults={...cfg.defaults,...model.values};
    const Q=sel=>root.querySelector(sel),input=k=>Q(`[data-param="${k}"]`),q=k=>Q(`[data-cv="${k}"]`);
    const choices=(o,chosen)=>Object.entries(o).map(([k,v])=>option(k,v,chosen)).join("");
    const number=(name,label,lo,hi,step=1)=>field(label,`<input type="number" data-param="${name}" min="${lo}" max="${hi}" step="${step}" value="${esc(defaults[name])}" required>`);
    const tick=(name,label)=>`<label><input type="checkbox" data-param="${name}" ${defaults[name]?"checked":""}> ${label}</label>`;
    const profiles=cfg.profiles.map(p=>option(p.id,p.name+" · ≤"+p.max_threads,defaults.profile_id)).join("");
    root.innerHTML=`<section class="cv-panel">
      <header class="cv-head"><div><div class="cv-kicker">Comparative genomics</div>
        <h2>${L("多物种联合分析","Multi-species analysis")}</h2>
        <p class="cv-note">${L("统一身份键，联合比对和建树。每次运行保存输入、命令、工具版本、日志与校验值。","Stable member IDs and joint alignment. Inputs, commands, tools, logs and checksums accompany each run.")}</p></div>
        ${B("loci",L("位点与剂量分析 →","Locus & dosage →"))}</header>
      <div class="cv-fields">
        ${field(L("分析流程","Workflow"),`<select data-task>${choices(tasks(),model.task)}</select>`)}
        ${field(L("执行环境","Backend"),`<select data-backend>${choices(labels(),model.backend)}</select>`)}
        ${field(L("输入","Inputs"),`<select data-source>${cfg.examples?option("example",L("真实公开案例","Public study"),model.source):""}${option("upload",L("本地项目 ZIP","Input ZIP"),model.source)}</select>`)}
      </div>
      <div class="cv-light" data-study></div>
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
        <div class="cv-fields">${number("threads",L("线程上限","Thread cap"),1,32)}${number("seed",L("随机种子","Seed"),1,1e8)}</div>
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
      <div class="cv-zone"><div class="cv-bar"><h3>${L("任务与结果","Runs & results")}</h3><select aria-label="${L("任务历史","Run history")}" data-history></select>${B("refresh",L("刷新","Refresh"))}</div>
        <div data-results aria-live="polite"></div></div>
      </section>
      <div class="cv-zone"><h3>${L("已有家族表的比较","Compare existing family tables")}</h3><p class="cv-caption">${L("下方按已鉴定成员汇总，独立于上方的联合鉴定与建树。","The summaries below use previously identified members, separately from joint reconstruction.")}</p></div>`;
    const result=Q("[data-results]"),notice=Q("[data-notice]"),history=Q("[data-history]");
    const dirs=Q("[data-dirs]"),zip=Q("[data-zip]");
    function sync(){
      const family=model.task.startsWith("family"),study=family?"family":"species",custom=model.source==="upload";
      Q("[data-upload]").hidden=!custom;
      Q("[data-remote]").hidden=model.backend!=="ssh";
      Q("[data-wsl]").hidden=model.backend!=="wsl";
      Q("[data-family]").hidden=!family;
      Q("[data-date]").hidden=!["species","dating"].includes(model.task);
      Q("[data-current]").textContent=model.file?.name||"";
      dirs.value=model.dirs[model.backend]||"";
      Q("[data-deps]").textContent=cfg.tasks[model.task].join(" · ");
      input("trim_occupancy").disabled=input("automatic").checked;
      const about=family?L("WRKY · 拟南芥 Col-0 × 白菜 Chiifu · PF03106.23 · 完整蛋白集","WRKY · Arabidopsis Col-0 × B. rapa Chiifu · PF03106.23 · whole proteomes"):
        L("十字花目五物种 · 24 个定年位点 · 独立的全量家族表与时间树","Five Brassicales · 24 dating loci · separate full counts & time tree");
      Q("[data-study]").innerHTML=`${custom?L("仅接受数据文件，解压前检查路径，ZIP ≤512 MiB。","Data-only ZIP ≤512 MiB. Paths checked before extraction."):about}
        ${cfg.examples?` <a href="${file("example/"+study+".zip")}" download>${L("下载完整案例输入","Download complete example")}</a>`:`<p class="cv-caption">${L("未安装可选案例包。请使用自己的项目。","Optional study pack unavailable. Supply your own project.")}</p>`}`;
      Q("[data-how]").innerHTML=family?
        `<p>${L("ZIP 根目录放入 project.json、family.hmm，以及每个物种的一对 code.fna.gz、code.gff.gz，或标准化的 code.jsonl.gz。至少两个物种。","Place project.json, family.hmm and one code.fna.gz + code.gff.gz pair or normalized code.jsonl.gz per species at ZIP root. Two or more species.")}</p><code>phytoflow.family/1 · species[] · code, species, accession, assembly_version, annotation_version</code>`:
        `<p>${L("ZIP 根目录放入 project.json，至少三个物种。独立同源分群可每物种放一份 code.faa.gz。若未提供蛋白 FASTA，则从 orthologs.tsv 读取标记蛋白。定年需 orthologs.tsv、有根树、校准和时间单位。CAFE5 需 counts.tsv、时间树及来源。","Place project.json at ZIP root. Use at least three taxa. For OrthoFinder provide code.faa.gz per taxon or use the marker proteins in orthologs.tsv. Dating requires orthologs.tsv, a rooted tree, calibrations and time units. CAFE5 requires counts.tsv and a sourced dated tree.")}</p><code>phytoflow.orthology/1 · taxa, calibrations, time_unit_ma, count_tree, dated_source</code>`;
    }
    dirs.oninput=()=>model.dirs[model.backend]=dirs.value;
    for(const k of ["task","backend","source"])Q(`[data-${k}]`).onchange=e=>{
      model[k]=e.target.value;if(k==="backend")Q("[data-binaries]").open=model.backend==="wsl";sync();
    };
    zip.onchange=()=>{model.file=zip.files[0]||null;sync();};
    q("managed").onclick=()=>{model.dirs.wsl="~/.local/share/phytoflow/v091-diamond2/bin\n~/.local/share/phytoflow/v091-tools/bin";sync();};
    q("loci").onclick=()=>Workspace.open("panfamily");
    q("servers").onclick=()=>switchView("servers");
    root.querySelectorAll("[data-param]").forEach(c=>c.oninput=()=>{
      model.values[c.dataset.param]=c.type==="checkbox"?c.checked:c.value;
      if(c===input("automatic"))sync();
    });
    sync();
    let timer,seq=0;
    async function watch(key){
      const stamp=++seq;clearTimeout(timer);model.key=key;
      if(!key){result.innerHTML=`<small>${L("暂无运行记录","No runs yet")}</small>`;return;}
      try{
        const s=await get("/jobs/"+key);
        if(!alive()||stamp!==seq)return;
        ComparativeResults.display(result,s,model.task);
        const current=[...history.options].find(el=>el.value===key);
        if(current)current.textContent=title(s);
        if(["queued","running"].includes(s.status))timer=setTimeout(()=>{if(alive())watch(key);},2200);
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
      const backend=model.backend,task=probe?"preflight":model.task;
      const req={backend,task,source:probe?"example":model.source,bin_dirs:dirs.value.split(/\r?\n/).map(d=>d.trim()).filter(Boolean)};
      for(const el of root.querySelectorAll("[data-param]")){
        if(el.closest("[hidden]")||el.disabled||probe&&!["profile_id","python","threads"].includes(el.dataset.param))continue;
        if(!el.checkValidity()){el.closest("details")?.setAttribute("open","");el.reportValidity();throw Error(L("请检查参数","Check parameters"));}
        if(el.dataset.param!=="automatic")req[el.dataset.param]=el.type==="checkbox"?el.checked:el.type==="number"?el.valueAsNumber:el.value;
      }
      if(task.startsWith("family")&&input("automatic").checked)req.trim_occupancy=null;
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
        const job=req.source==="upload"?await get("/upload",{method:"POST",headers:{"Content-Type":"application/octet-stream","X-PhytoFlow-Settings":encodeURIComponent(JSON.stringify(req))},body:model.file}):await post("/jobs",req);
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
    try{await reload(model.key);}catch(e){msg(notice,e.message,"error");}
  }
  window.Comparative={mount,open};
})();
