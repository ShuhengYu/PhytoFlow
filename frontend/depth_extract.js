"use strict";
window.DepthExtract=(()=>{
  const {tr:L,option,field,msg,metrics,post,get,table}=ComparativeUI;
  const btn=(k,s,style="secondary small")=>`<button type="button" data-dp="${k}" class="btn ${style}">${s}</button>`;
  const pick=(k,s,types,extra="")=>field(s,`<input data-dp="${k}" type="file" accept="${types}" ${extra}>`);
  const text=(k,s)=>field(s,`<input type="text" data-dp="${k}" maxlength="256" required>`);
  const select=(k,s,data)=>field(s,`<select data-dp="${k}">${Object.entries(data).map(([v,l])=>option(v,l,"")).join("")}</select>`);
  function size(n){
    const step=n<1024?0:n<1024**2?1:n<1024**3?2:3;
    return (n/(1024**step)).toFixed(step?1:0)+" "+["B","KiB","MiB","GiB"][step];
  }
  const active=s=>["queued","running"].includes(s.status);
  const cell=(root,key)=>root.querySelector(`[data-dp="${key}"]`);
  let latest="";
  function mount(root,cfg,transfer){
    const el=k=>cell(root,k),rows=()=>[...root.querySelectorAll("[data-bam-row]")];
    const profiles=Object.fromEntries(cfg.profiles.map(p=>[p.id,p.name+" · ≤"+p.max_threads]));
    root.innerHTML=`<details class="pb-wizard" data-dp="panel">
      <summary>${L("从比对文件提取目标读深 · BAM → depth.tsv","Measure target depth · BAM → depth.tsv")}</summary>
      <p class="cv-note">${L("使用同一参考组装上的坐标排序 BAM，逐材料匹配 BAI 或 CSI。单次最多 200 份，BAM 与索引合计不超过 16 GiB。","Use coordinate-sorted BAMs on one assembly, each with its matching BAI or CSI. Up to 200 samples and 16 GiB of BAMs and indexes combined.")}</p>
      <fieldset data-dp="form">
        <h3>1 · ${L("组装与区间","Assembly and intervals")}</h3>
        <div class="cv-fields">${text("assembly_id",L("共同组装版本","Shared assembly ID"))}
          ${pick("targets",L("目标区间 · 6 列","Targets · 6 columns"),".bed,.tsv,.txt")}
          ${pick("reference",L("参考基线 · 3 列","Reference baseline · 3 columns"),".bed,.tsv,.txt")}</div>
        <p class="cv-caption">${L("制表符分隔，均为 0 基半开区间。表头可省略。目标末三列依次为位点、基因和亚基因组。基线与目标须分离。","Tab-separated, 0-based half-open intervals with optional headers. Target columns 4–6 identify locus, gene and subgenome. Keep the baseline disjoint from targets.")}</p>
        <pre class="cv-wrap">chrom  start  end  locus_id  gene_id  subgenome\nchrom  start  end</pre>
        <h3>2 · ${L("材料与比对文件","Samples and alignments")}</h3>
        <div data-dp="samples"></div>
        <div class="cv-bar">${btn("add",L("＋ 添加材料","＋ Add sample"))}
          ${pick("batch",L("批量添加 · 同名 BAM 和索引","Add matching BAMs and indexes"),".bam,.bai,.csi","multiple")}</div>
        <p class="cv-caption">${L("批量配对按文件名匹配 x.bam 与 x.bam.bai、x.bai 或对应 CSI。请核对自动填写的材料名并明确每份来源。","Pair x.bam with x.bam.bai, x.bai or equivalent CSI. Check suggested sample names and supply each source.")}</p>
        <h3>3 · ${L("计算环境与方法","Execution and method")}</h3>
        <div class="cv-fields">${select("backend",L("执行环境","Backend"),{native:L("本机","Native"),wsl:"WSL · Ubuntu-22.04",ssh:L("SSH · 已保存节点","SSH · saved node")})}
          ${select("depth_engine",L("深度引擎","Depth engine"),{samtools:"samtools bedcov",bedtools:"bedtools coverage",mosdepth:"mosdepth"})}
          ${field(L("线程上限","Thread cap"),'<input type="number" data-dp="threads" min="1" max="8" value="2" required>')}</div>
        <p data-dp="policy" class="cv-caption"></p>
        <div data-dp="remote" hidden><div class="cv-fields">
          ${select("profile_id",L("SSH 配置","SSH profile"),{"":L("选择节点","Select node"),...profiles})}
          ${field("Python ≥ 3.10",'<input data-dp="python" type="text" value="python3" maxlength="500" required>')}</div>
          <p class="cv-note">${L("预检只发送程序。正式运行会传输 BAM、索引、区间和材料信息。请先确认节点使用权限。","Preflight transfers program files only. Submission transfers BAMs, indexes, intervals and sample information. Check permission to use this node.")}</p></div>
        <details><summary>${L("工具目录与参数","Binary directories and parameters")}</summary>
          ${field(L("可信工具目录，每行一个。留空使用 PATH","Trusted binary directories, one per line. Leave blank for PATH"),'<textarea rows="2" spellcheck="false" data-dp="dirs"></textarea>')}
          ${field(L("记录种子 · 计算无随机抽样","Recorded seed · no random sampling"),'<input data-dp="seed" type="number" min="1" max="100000000" value="731" required>')}</details>
      </fieldset>
      <div class="cv-bar">${btn("check",L("校验输入与环境","Check inputs and tools"))}
        ${btn("submit",L("开始提取","Extract depth"),"primary")}</div>
      <div data-dp="notice" role="status" hidden></div><div data-dp="plan"></div>
      <div class="cv-bar">${field(L("读深记录","Depth runs"),'<select data-dp="history"></select>')}
        ${btn("refresh",L("刷新","Refresh"))}</div>
      <div data-dp="result" aria-live="polite"></div>
    </details>`;
    const uploaded=new WeakMap(),dirs={};
    let backend="native",pending=null,busy=false,working=false,timer,serial=0,opened=false;
    function update(){
      const engine=el("depth_engine").value,ssh=el("backend").value==="ssh";
      el("remote").hidden=!ssh;
      el("threads").max=ssh?Math.min(8,cfg.profiles.find(p=>p.id===el("profile_id").value)?.max_threads||8):8;
      const details={
        samtools:L("跳过 CIGAR 的 D 和 N。重叠双端分别计数。","Excludes CIGAR D and N. Overlapping mates count separately."),
        bedtools:L("计入 CIGAR 的 D，跳过 N。重叠双端分别计数。","Counts CIGAR D and excludes N. Overlapping mates count separately."),
        mosdepth:L("跳过 CIGAR 的 D 和 N，校正双端重叠。","Excludes CIGAR D and N with mate-overlap correction.")
      };
      el("policy").textContent=cfg.tasks["depth_"+engine].join(" + ")+" · "+details[engine]+" "+
        L("合并同目标的重叠窗口后按碱基数加权，输出比值。拷贝数须另行判读。","Length-weighted ratios use merged windows per target. Interpret copy number separately.");
      el("check").disabled=busy||working;el("submit").disabled=busy||working||!pending;
      el("form").disabled=busy||working;
      el("history").disabled=busy||working;
      for(const row of rows())cell(row,"remove").disabled=rows().length===1;
    }
    function changed(){
      pending=null;el("plan").replaceChildren();msg(el("notice"),"");update();
    }
    function append(pair){
      if(rows().length>=200)throw Error(L("最多 200 份材料","Up to 200 samples"));
      el("samples").insertAdjacentHTML("beforeend",`<div class="pb-row" data-bam-row>
        <div class="cv-fields">${text("accession",L("材料名称","Accession"))}${text("source",L("来源","Source"))}
        ${pick("bam","BAM",".bam")}${pick("index",L("匹配索引","Matching index"),".bai,.csi")}</div>
        ${btn("remove",L("移除此材料","Remove sample"),"plain small")}</div>`);
      if(pair){
        const r=rows().at(-1);
        cell(r,"accession").value=pair.name;
        for(const k of ["bam","index"]){
          const dt=new DataTransfer();dt.items.add(pair[k]);cell(r,k).files=dt.files;
        }
      }
    }
    function batch(files){
      if(!files.length)return;
      const names=new Map(files.map(f=>[f.name.toLowerCase(),f]));
      const bams=files.filter(f=>/\.bam$/i.test(f.name)),used=new Set();
      if(names.size!==files.length||2*bams.length!==files.length)throw Error(L("请成对选择 BAM 与索引，文件名须唯一","Select one index per BAM and unique filenames"));
      const pairs=bams.map(bam=>{
        const name=bam.name.slice(0,-4);
        const hits=[".bam.bai",".bam.csi",".bai",".csi"].map(ext=>names.get(name.toLowerCase()+ext)).filter(Boolean);
        if(hits.length!==1||used.has(hits[0]))throw Error(L("索引缺失或重复","Missing or ambiguous index")+" · "+name);
        used.add(hits[0]);return {name,bam,index:hits[0]};
      });
      const empty=rows().filter(r=>[...r.querySelectorAll("input")].every(i=>!i.value));
      if(rows().length-empty.length+pairs.length>200)throw Error(L("最多 200 份材料","Up to 200 samples"));
      empty.forEach(r=>r.remove());pairs.forEach(append);
    }
    function required(r,k){
      const input=cell(r,k),v=input.type==="file"?input.files[0]:input.value.trim();
      if(!v||!input.checkValidity()){
        input.closest("details")?.setAttribute("open","");input.focus();
        throw Error(L("请核对","Check")+" · "+input.closest("label").querySelector("span").textContent);
      }
      return v;
    }
    function request(){
      const req={task:"depth_extract",backend,depth_engine:el("depth_engine").value,threads:Number(required(root,"threads")),seed:Number(required(root,"seed")),
        bin_dirs:el("dirs").value.split(/\r?\n/).map(s=>s.trim()).filter(Boolean),samples:[]};
      if(backend==="ssh"){req.profile_id=required(root,"profile_id");req.python=required(root,"python");}
      const assembly_id=required(root,"assembly_id"),inputs=[];
      inputs.push([req,"targets_id","targets",required(root,"targets")],[req,"reference_id","reference",required(root,"reference")]);
      const accessions=new Set();
      let total=0;
      for(const row of rows()){
        const sample={assembly_id,accession:required(row,"accession"),source:required(row,"source")};
        const bam=required(row,"bam"),idx=required(row,"index"),role=idx.name.split(".").pop().toLowerCase();
        if(!/\.bam$/i.test(bam.name)||!["bai","csi"].includes(role))throw Error(L("需要 BAM 和 BAI / CSI 文件","Select BAM and BAI / CSI files"));
        total+=bam.size+idx.size;
        const key=sample.accession.toLowerCase();
        if(accessions.has(key))throw Error(L("材料名称重复","Duplicate accession")+" · "+key);
        accessions.add(key);req.samples.push(sample);
        inputs.push([sample,"bam_id","bam",bam],[sample,"index_id",role,idx]);
      }
      if(total>16*1024**3)throw Error(L("BAM 与索引超过 16 GiB","BAMs and indexes exceed 16 GiB"));
      return {req,inputs};
    }
    async function check(){
      changed();const {req,inputs}=request();
      busy=true;update();
      try{
        for(const [n,[record,k,role,f]] of inputs.entries()){
          if(!root.isConnected)return;
          let info=uploaded.get(f);
          if(!info||info.role!==role||Date.now()-info.staged>5*3600*1000){
            msg(el("notice"),`${L("本机暂存","Staging locally")} · ${n+1}/${inputs.length} · ${f.name} (${size(f.size)})`);
            info=await get("/depth/inputs?role="+role,{method:"POST",headers:{"Content-Type":"application/octet-stream"},body:f});
            uploaded.set(f,{...info,staged:Date.now()});
          }
          record[k]=info.file_id;
        }
        msg(el("notice"),L("检查 BAM 头、区间、资源与工具…","Checking BAM headers, intervals, resources and tools…"));
        const p=await post("/depth/preflight",req);
        const a=p.plan;
        el("plan").innerHTML=metrics([[L("组装","Assembly"),a.assembly_id],[L("材料","Samples"),a.accessions],
          [L("窗口","Windows"),a.windows],[L("合并区间","Merged"),a.merged_intervals],["BAM + BAI/CSI",size(a.bam_bytes)],
          [L("预计需磁盘","Estimated disk"),size(a.required_free_bytes)],[L("预计需内存","Estimated RAM"),size(a.required_ram_bytes)]])+
          `<details><summary>${L("材料表与工具","Sample table and tools")}</summary>${table(req.samples)}
          <pre class="cv-wrap">${esc(JSON.stringify(p.tools,null,2))}</pre></details>`;
        if(!p.ready)throw Error([...p.missing,...p.errors].join(" · "));
        pending=req;
        msg(el("notice"),L("预检通过。提交后重新核对坐标排序和索引。","Preflight passed. Sorting and index agreement will be verified during execution."));
      }finally{busy=false;update();}
    }
    async function submit(){
      if(!pending)return;
      if(backend==="ssh"&&!confirm(L("确认将本次 BAM、索引、材料和区间传至所选节点运行？","Transfer BAMs, indexes, sample information and intervals to this node and run?")))return;
      busy=true;update();
      try{
        const state=await post("/depth/jobs",pending);latest=state.key;
        for(const input of root.querySelectorAll("input[type=file]"))for(const file of input.files)uploaded.delete(file);
        pending=null;msg(el("notice"),"");working=true;
        await history();
      }finally{busy=false;update();}
    }
    function receipt(s){
      const a=s.stats||{},ok=s.status==="complete";
      const title={running:L("运行中","Running"),queued:L("已排队","Queued"),failed:L("失败","Failed"),complete:L("完成","Complete"),
        cancelled:L("已取消","Cancelled"),interrupted:L("已中断","Interrupted")};
      const url="/api/comparative/depth/file/"+encodeURIComponent(s.key)+"/results.zip?token="+encodeURIComponent(FILE_TOKEN);
      el("result").innerHTML=`<p>${esc(title[s.status]||s.status)} · ${esc(s.depth_engine)} · ${esc(s.stage)}</p>
        ${s.error?`<p class="cv-error">${esc(s.error)}</p>`:""}
        ${ok?metrics([[L("材料","Samples"),a.accessions],[L("目标","Targets"),a.targets],[L("行","Rows"),a.records],[L("零深度","Measured zero"),a.zero_mean]])+
        `<p class="cv-note">${L("实测零深度的比值为 0，log₂ 比值记为 NA。导入后请核对材料、基因和亚基因组，再运行剂量分析。","Measured zero gives a ratio of 0 and NA for log₂ ratio. After import, check sample, gene and subgenome identities before dosage analysis.")}</p>`:""}
        <div class="cv-bar">${ok?btn("import",L("导入下方剂量表","Use in dosage analysis"),"primary")+btn("peek",L("预览前 10 行","Preview first 10"))+btn("save","depth.tsv ↓"):""}
          ${s.archive_sha256?`<a href="${esc(url)}" download>${L("下载记录包","Download run ZIP")}</a>`:""}
          ${active(s)&&s.stage!=="archiving"?btn("cancel",L("取消任务","Cancel run")):""}</div><div data-dp="measured"></div>`;
    }
    const error=e=>msg(el("notice"),e.message,"error");
    async function watch(key){
      const stamp=++serial;clearTimeout(timer);
      if(!key){el("result").replaceChildren();return;}
      const s=await get("/depth/jobs/"+key);
      if(!root.isConnected||stamp!==serial)return;
      latest=key;working=active(s);receipt(s);update();
      if(working)timer=setTimeout(()=>{if(root.isConnected)watch(key).catch(error);},2000);
    }
    async function history(){
      const data=await get("/depth/jobs");
      const key=data.find(active)?.key||data.find(r=>r.key===latest)?.key||data[0]?.key;
      el("history").innerHTML=data.map(s=>option(s.key,`${new Date(s.started*1000).toLocaleString()} · ${s.backend} · ${s.depth_engine}`,key)).join("");
      el("history").closest("label").hidden=!key;
      await watch(key);
    }
    el("panel").ontoggle=()=>{if(!opened&&el("panel").open){opened=true;history().catch(error);}};
    el("history").onchange=()=>watch(el("history").value).catch(error);
    el("form").oninput=changed;
    el("form").onchange=e=>{
      try{
        if(e.target===el("backend")){dirs[backend]=el("dirs").value;backend=e.target.value;el("dirs").value=dirs[backend]||"";}
        if(e.target===el("batch")){batch([...e.target.files]);e.target.value="";}
        changed();
      }catch(err){error(err);}
    };
    root.onclick=async e=>{
      const b=e.target.closest("button[data-dp]");if(!b||b.disabled)return;
      try{
        const id=b.dataset.dp;
        if(id==="add"){append();changed();}
        if(id==="remove"){b.closest("[data-bam-row]").remove();changed();}
        if(id==="check"&&!busy&&!working)await check();
        if(id==="submit"&&!busy&&!working)await submit();
        if(id==="refresh")await history();
        if(id==="cancel"){b.disabled=true;await post("/depth/jobs/"+latest+"/cancel",{});await watch(latest);}
        if(["save","import","peek"].includes(id)){
          const key=latest;b.disabled=true;
          const res=await get("/depth/jobs/"+key+"/depth-input");
          if(key!==latest||!root.isConnected)return;
          if(id==="save")await Story.download(new Blob([res.text],{type:"text/tab-separated-values"}),"depth.tsv");
          else if(id==="peek"){
            const [header,...lines]=res.text.split("\n",11),keys=header.split("\t");
            const data=lines.filter(Boolean).map(line=>{
              const fields=line.split("\t").map(v=>v.startsWith('"')&&v.endsWith('"')?v.slice(1,-1).replaceAll('""','"'):v);
              return Object.fromEntries(keys.map((k,i)=>[k,fields[i]]));
            });
            el("measured").innerHTML=table(data,{label:"depth.tsv"});
          }
          else if(transfer(res.text,key))msg(el("notice"),L("已导入。请核对下方输入后运行。","Imported. Check the inputs below before running.")+" · SHA-256 "+res.sha256);
        }
      }catch(err){error(err);}
      finally{if(b.isConnected&&!["check","submit"].includes(b.dataset.dp))b.disabled=false;}
    };
    append();update();
  }
  return {mount};
})();
