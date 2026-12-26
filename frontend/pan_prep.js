/* Explicit, session-bound comparative jobs. A GET never starts a calculation. */
window.B4Workbench = (() => {
  "use strict";
  const L = (zh,en) => state.lang === "zh" ? zh : en;
  const text = value => esc(String(value ?? "—"));
  const button = (action,label,primary=false,disabled=false) =>
    `<button type="button" class="btn small ${primary?"primary":"secondary"}" data-b4-action="${action}" ${disabled?"disabled":""}>${text(label)}</button>`;
  const field = (label,name,control) => `<label class="b4-field"><span>${text(label)}</span>${control.replace(" data-field",` data-name="${name}"`)}</label>`;
  const input = (label,name,value,extra="") =>
    field(label,name,`<input data-field value="${text(value)}" ${extra} required>`);
  const select = (label,name,choices,value) =>
    field(label,name,`<select data-field>${choices.map(([k,v])=>`<option value="${text(k)}" ${value===k?"selected":""}>${text(v)}</option>`).join("")}</select>`);
  const file = (label,key,role,required=true) => {
    const accept = role==="pairs"||role==="sv_targets"?".tsv,.txt":role==="annotation"||role.includes("gff3")?".gff,.gff3,.gz":".fa,.fna,.fas,.fasta,.gz";
    return `<label class="b4-field b4-file"><span>${text(label)}</span>
      <input type="file" accept="${accept}" data-slot="${key}" data-role="${role}" ${required?"required":""}>
      <small data-nameplate="${key}"></small></label>`;
  };
  const size = n => n===undefined||n===null?"—":n<1048576?`${n.toLocaleString()} B`:n<1073741824?
    `${(n/1048576).toFixed(2)} MiB`:`${(n/1073741824).toFixed(2)} GiB`;
  const grid = (keys, rows) => `<div class="b4-scroll" tabindex="0"><table><thead><tr>${keys.map(k=>`<th>${text(k)}</th>`).join("")}</tr></thead>
    <tbody>${rows.map(row=>`<tr>${row.map(v=>`<td>${text(v)}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`;
  const stringify = data => JSON.stringify(data,null,2);
  const randomID = () => Array.from(crypto.getRandomValues(new Uint8Array(16)),v=>v.toString(16).padStart(2,"0")).join("");
  const reason = data => [data.code, data.role, data.row?L("行 ","row ")+data.row:"", data.reason, data.repair].filter(Boolean).join(" · ");
  const buttons = job => ["queued","running"].includes(job?.status);
  const labels = () => ({
    queued:L("排队中","Queued"),running:L("运行中","Running"),complete:L("已核验","Verified"),
    cancelled:L("已取消","Cancelled"),interrupted:L("中断，节点退出未确认","Disconnected, node exit unconfirmed"),
    failed:L("未通过","Failed"),validate:L("复验","Validating"),transfer:L("传输","Transfer"),extract:L("提取","Extraction"),
    align:L("全组装比对","Whole-assembly alignment"),cluster:L("分群","Clustering"),call:L("结构解析","Variant calling"),
    reconcile:L("逐项核对","Reconciliation"),seal:L("封包","Sealing")
  });

  async function request(url, data, raw=false, extra={}) {
    const headers = {...extra.headers};
    const token = document.querySelector('meta[name="phytoflow-token"]')?.content;
    if (token) headers["X-PhytoFlow-Token"]=token;
    const binary = data instanceof Blob;
    if(data!==undefined) headers["Content-Type"]=binary?"application/octet-stream":"application/json";
    const res=await fetch(url,{method:extra.method|| (data===undefined?"GET":"POST"),headers,
      cache:"no-store",body:data===undefined?undefined:binary?data:JSON.stringify(data)});
    if(!res.ok) {
      const error=await res.json().catch(()=>({}));
      throw new Error(typeof error.detail==="object"?reason(error.detail):error.detail||"HTTP "+res.status);
    }
    return raw?res:res.status===204?null:res.json();
  }
  function save(name, value) {
    const content=value instanceof Blob?value:new Blob([stringify(value)+"\n"],{type:"application/json"});
    const url=URL.createObjectURL(content), a=document.createElement("a");
    a.download=name;
    a.href=url;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(()=>URL.revokeObjectURL(url),30000);
  }

  function create(spec) {
    const base="/api/comparative/"+spec.prefix, call=(path,...args)=>request(base+path,...args);
    const defaults={backend:spec.native&&navigator.userAgent.includes("Linux")?"native":"wsl",threads:2,seed:731,profile_id:"",...spec.defaults};
    const model={...defaults, materials:[], files:new Map(), receipts:new Map()};
    let root, form, epoch=0, plan, frozen, submission, job, current, busy=false, page=0, kind="";
    let browser=null;
    const q = sel=>root.querySelector(sel), part = role=>q(`[data-b4="${role}"]`);
    const message = (msg,error=false) => {
      if(!root) return;
      part("message").textContent=msg;
      part("message").classList.toggle("b4-error",error);
    };
    const value = name=>q(`[data-name="${name}"]`)?.value;
    const invalidate = () => {
      plan=null;
      frozen=null;
      submission=null;
      part("plan").replaceChildren();
      part("start").disabled=true;
    };
    function fileInfo() {
      root.querySelectorAll("[data-nameplate]").forEach(node=>{
        const k=node.dataset.nameplate, local=model.files.get(k), receipt=model.receipts.get(k);
        node.textContent=local?local.name+" · "+size(local.size)+(receipt?" · SHA-256 "+receipt.sha256:""):"";
        const file=node.parentElement.querySelector("input");
        if(local) file.required=false;
      });
    }
    async function release(k) {
      const r=model.receipts.get(k);
      if(r) await call("/inputs/"+r.file_id,undefined,false,{method:"DELETE"});
      model.receipts.delete(k);
    }
    async function stage(k,role,required=true) {
      const local=model.files.get(k);
      if(!local && required) throw new Error(L("请补齐文件","Select the required files")+" · "+role);
      if(!local) return null;
      if(!model.receipts.has(k)) {
        message(L("暂存到当前桌面会话","Staging locally")+" · "+local.name);
        const item=await call("/inputs?role="+encodeURIComponent(role),local);
        model.receipts.set(k,item);
        fileInfo();
      }
      return model.receipts.get(k).file_id;
    }
    const ctx={model,stage,release,value,save,call,request,q,part,message,invalidate,fileInfo,getJob:()=>job};
    function formBody() {
      part("material").innerHTML=spec.form(ctx);
      fileInfo();
    }
    function capture() {
      form.querySelectorAll("[data-name]").forEach(el=>model[el.dataset.name]=el.value);
      part("profile").hidden=model.backend!=="ssh";
      spec.capture?.(ctx);
    }
    async function task(name, run) {
      if(busy) return;
      busy=true;
      const stamp=epoch;
      form.disabled=true;
      root.setAttribute("aria-busy","true");
      message(name);
      try {
        await run();
        if(stamp===epoch) message("");
      } catch(error) {
        if(stamp===epoch) message(error.message,true);
      } finally {
        busy=false;
        if(stamp===epoch){
          root.removeAttribute("aria-busy");
          form.disabled=false;
        }
      }
    }
    function displayPlan() {
      const p=plan.plan||{}, cap=p.capacity||{};
      const rows=Object.entries(plan.tools).map(([k,v])=>[k,v.version||"—",v.state,v.sha256?.slice(0,16)]);
      part("plan").innerHTML=`<div class="b4-strip ${plan.ready?"":"b4-invalid"}">
        <b>${plan.ready?L("可提交","Ready"):L("预检未通过","Blocked")}</b>
        <span>${L("磁盘需求 / 可用","Storage required / free")} ${size(p.required_free_bytes)} / ${size(cap.disk)}</span>
        <span>${L("内存需求 / 可用","RAM required / free")} ${size(p.required_ram_bytes)} / ${size(cap.available)}</span>
        <span>${text(cap.cpus)} CPU · ${text(cap.basis)}</span></div>
        ${plan.errors.map(e=>`<p class="b4-error">${text(reason(e))}</p>`).join("")}
        ${plan.missing.length?`<p>${L("缺少或不兼容","Missing or unsupported")} · ${text(plan.missing.join(", "))}</p>`:""}
        ${p.details?spec.details(p.details):""}
        ${rows.length?grid([L("工具","Tool"),L("版本","Version"),L("状态","Status"),"SHA-256…"],rows):""}
        ${plan.warnings.map(w=>`<label class="b4-check"><input type="checkbox" data-warning="${text(w.id)}"> ${text(reason(w))}</label>`).join("")}
        <details><summary>${L("复核资源与摘要","Resources and digests")}</summary><pre>${text(stringify(p))}</pre></details>`;
      part("start").disabled=!plan.ready||plan.warnings.length>0;
    }
    async function preflight(){
      invalidate();
      capture();
      for(const input of form.querySelectorAll("input,select")) {
        if(input.required && !input.value) throw new Error(L("请填写全部必填项","Complete all required fields"));
        if(!input.validity.valid) throw new Error(L("字段超出允许范围","Check field limits"));
      }
      const obj={task:spec.task,backend:model.backend,threads:Number(model.threads),seed:Number(model.seed)};
      if(obj.backend==="ssh") obj.profile_id=model.profile_id;
      Object.assign(obj,await spec.prepare(ctx));
      frozen=obj;
      message(L("核对输入与工具，请保持窗口打开","Checking inputs and tools"));
      plan=await call("/preflight",obj);
      displayPlan();
    }
    async function start() {
      const ack=Array.from(root.querySelectorAll("[data-warning]:checked"),n=>n.dataset.warning);
      if(!plan?.ready||ack.length!==plan.warnings.length) throw new Error(L("请先复检并确认告警","Recheck and confirm warnings"));
      if(frozen.backend==="ssh"&&!confirm(L("确认将计算原件发至所选已保存节点？","Send compute inputs to the selected saved node?"))) return;
      submission ||= randomID();
      const res=await call("/jobs",{...frozen,plan_sha256:plan.plan_sha256,acknowledged:ack,submission_id:submission});
      invalidate();
      await refresh(res.key);
    }
    async function refresh(key) {
      const list=await call("/jobs");
      part("history").innerHTML=`<option value="">${L("当前会话的作业","Session jobs")}</option>`+list.map(j=>
        `<option value="${text(j.key)}">${text(j.key)} · ${text(labels()[j.status]||j.status)}</option>`).join("");
      const previous=job?.key;
      current=key||current||list[0]?.key;
      if(!current) return;
      job=await call("/jobs/"+current);
      part("history").value=current;
      if(previous!==job.key){kind="";page=0;browser=null;spec.reset?.();}
      renderJob();
    }
    function renderJob() {
      const running=buttons(job);
      const names=Object.keys(spec.tables).filter(k=>job.files?.["outputs/"+spec.tables[k]]);
      part("result").innerHTML=`<section class="cv-panel">
        <header class="cv-head"><div><div class="cv-kicker">${text(job.key)}</div>
        <h3>${text(labels()[job.status])} · ${text(labels()[job.stage]||job.stage)}</h3></div>
        <div class="b4-actions">${running?button("cancel",job.cancel_requested?L("等待退出","Waiting for exit"):L("停止作业","Cancel job"),false,job.cancel_requested):""}
        ${job.archive_sha256?button("download",job.importable?L("下载核验包","Download results"):L("下载诊断包","Download diagnostics")):""}</div></header>
        <p>${text(job.backend)} · ${L("跨端传输","Transfer")} ${size(job.transferred_bytes)} / ${size(job.total_bytes)}
        ${running?" · "+L("点击刷新查看最新状态","Use Refresh to check progress"):""}</p>
        ${job.errors.map(e=>`<p class="b4-error">${text(reason(e))}</p>`).join("")}
        ${job.manifest_sha256?`<small class="b4-hash">SHA-256 · ${text(job.manifest_sha256)}</small>`:""}
        ${job.summary?spec.summary(job):""}
        ${names.length?`<div class="b4-actions"><label>${L("检查数据表","Inspect table")}
          <select data-b4="kind"><option value="">—</option>${names.map(k=>`<option value="${k}" ${kind===k?"selected":""}>${spec.tables[k]}</option>`).join("")}</select></label>
          ${button("show",L("查看","Show"))}</div><div data-b4="page"></div>`:""}
        <div data-b4="handoff">${job.importable?spec.handoff(job):""}</div></section>`;
      if(kind&&browser) renderTable();
      if(job.importable) spec.bind?.(ctx);
    }
    async function inspect(offset) {
      kind=part("kind").value;
      if(!kind) return;
      page=Math.max(0,offset);
      browser=await call(`/jobs/${job.key}/table/${kind}?offset=${page}&limit=100`);
      renderTable();
    }
    function renderTable() {
      const p=browser;
      part("page").innerHTML=grid(p.header,p.rows)+`<div class="b4-actions">${button("prev",L("上一页","Back"),false,!page)}
        ${text(p.rows.length?page+1:0)}–${text(page+p.rows.length)} / ${text(p.total)}
        ${button("next",L("下一页","Next"),false,page+p.rows.length>=p.total)}</div>`;
    }
    async function act(action) {
      if(action==="preflight") return preflight();
      if(action==="start") return start();
      if(action==="refresh") return refresh(part("history").value);
      if(action==="cancel"){
        await call("/jobs/"+job.key+"/cancel",{});
        return refresh(job.key);
      }
      if(action==="download"){
        const anchor=document.createElement("a");
        const credential=document.querySelector('meta[name="phytoflow-file-token"]')?.content;
        anchor.href=base+"/file/"+job.key+"/results.zip"+(credential?"?token="+encodeURIComponent(credential):"");
        anchor.download=job.key+".zip";
        document.body.appendChild(anchor);
        anchor.click();
        anchor.remove();
        return;
      }
      if(action==="show") return inspect(0);
      if(action==="prev"||action==="next") return inspect(page+(action==="next"?100:-100));
      if(action==="clear") {
        if(!confirm(L("释放暂存后，已有作业仍可下载，重新交接需再次运行。继续释放？","Downloads remain available. A fresh run will be required to transfer results. Release files?"))) return;
        for(const key of model.receipts.keys()) await release(key);
        model.files.clear();
        invalidate();
        formBody();
        return refresh(current);
      }
      if(action==="add"||action.startsWith("remove-")){
        capture();
        await spec.modify(action,ctx);
        invalidate();
        formBody();
        return;
      }
      return spec.act(action,ctx);
    }
    async function mount(element) {
      if(root===element&&root.dataset.b4Owner===spec.prefix&&root.querySelector("[data-b4]")&&root.dataset.language===state.lang) return;
      root=element;
      const stamp=++epoch;
      root.classList.remove("pan-prep","syri-pair");
      root.classList.add("cv","b4",spec.prefix);
      root.dataset.b4Owner=spec.prefix;
      root.dataset.language=state.lang;
      root.innerHTML=`<section class="cv-panel"><header class="cv-head"><div><div class="cv-kicker">${spec.label}</div>
        <h2>${text(spec.title())}</h2><p class="cv-note">${text(spec.note())}</p></div></header>
        <fieldset data-b4="form">
          <div data-b4="material"></div>
          <div class="b4-fields">
          ${select(L("执行环境","Backend"),"backend",[...(spec.native?[["native","Linux · native"]]:[]),["wsl","WSL · Ubuntu-22.04"],["ssh",L("SSH · 已保存配置","SSH · saved profile")]],model.backend)}
          <div data-b4="profile" hidden></div>
          ${input(L("总线程","Threads"),"threads",model.threads,`type="number" min="${spec.native?1:2}" max="8" step="1"`)}
          ${input(L("请求种子","Requested seed"),"seed",model.seed,'type="number" min="1" max="100000000" step="1"')}</div>
          <p class="cv-note">${L("预检仅在本机扫描文件，并探测所选环境。确认提交后才传送计算原件，未用到的种子不计入命令。","Preflight inspects files locally and probes the selected environment. Compute inputs transfer only after submission. Only used seeds appear in commands.")}</p>
          <div class="b4-actions">${button("preflight",L("预检输入与环境","Preflight"),true)}
          ${button("clear",L("释放所选暂存","Release staged files"))}</div>
          <div data-b4="plan"></div>
          <button type="button" data-b4="start" data-b4-action="start" class="btn primary" disabled>${L("确认并提交","Confirm and submit")}</button>
        </fieldset><p role="status" aria-live="polite" data-b4="message"></p></section>
        <section class="b4-actions"><select aria-label="${L("作业记录","Job history")}" data-b4="history"></select>${button("refresh",L("刷新作业","Refresh"))}</section>
        <div data-b4="result"></div>`;
      form=part("form");
      formBody();
      root.onclick=e=>{
        const el=e.target.closest("[data-b4-action]");
        if(el&&!el.disabled) task(L("处理中…","Working…"),()=>act(el.dataset.b4Action));
      };
      root.oninput=e=>{
        if(form.contains(e.target)&&e.target.matches("[data-name]")) {capture();invalidate();}
        if(part("result").contains(e.target)) spec.changed?.(ctx,e.target);
      };
      root.onchange=e=>{
        const el=e.target,k=el.dataset.slot;
        if(el.matches("[data-warning]")) {
          part("start").disabled=!plan?.ready||!!root.querySelector("[data-warning]:not(:checked)");
        } else if(k) {
          if(form.contains(el)) invalidate();
          else spec.changed?.(ctx,el);
          const local=el.files[0];
          task(L("更新选择","Updating files"),async()=>{
            try { await release(k); }
            catch(error) {
              el.value="";
              fileInfo();
              throw error;
            }
            if(local) model.files.set(k,local);
            else model.files.delete(k);
            fileInfo();
          });
        } else if(el===part("history")) {
          if(el.value) task(L("读取记录","Opening job"),()=>refresh(el.value));
        } else if(el.matches("[data-name]")&&form.contains(el)) {
          capture();
          invalidate();
        }
      };
      try {
        const cfg=await request("/api/comparative/config");
        if(stamp!==epoch)return;
        part("profile").innerHTML=select(L("已保存节点","Saved node"),"profile_id",
          [["",L("选择节点","Select a profile")],...cfg.profiles.map(p=>[p.id,p.name+" · ≤"+p.max_threads])],model.profile_id);
        part("profile").hidden=model.backend!=="ssh";
        if(plan) displayPlan();
        await refresh();
      } catch(error){ if(stamp===epoch) message(error.message,true); }
    }
    return {mount};
  }
  return {create,L,text,button,input,select,file,size,grid,save,request};
})();


window.PanPrep = (() => {
  "use strict";
  const {create,L,text,button,input,select,file,grid}=window.B4Workbench;
  let serial=0;
  function add(model){
    if(model.materials.length>=128) throw new Error(L("每批最多 128 份材料","At most 128 materials per batch"));
    const id=++serial, code=id<=26?String.fromCharCode(64+id):"M"+id;
    model.materials.push({id,code,accession:"",assembly_id:"",annotation_id:""});
  }
  const slot=(row,k)=>"mat-"+row.id+"-"+k;
  const fields=()=>({code:L("代码","Code"),accession:L("材料名","Accession"),assembly_id:L("组装版本","Assembly ID"),annotation_id:L("注释版本","Annotation ID")});
  return create({
    native:true,prefix:"pan-prep",task:"pan_prepare",label:"B4.1 · Pan-genome preparation",
    defaults:{species:"",ploidy:2,assembly_mode:"primary",selector:"longest_cds",cluster_engine:"orthofinder"},
    tables:{materials:"materials.tsv",isoforms:"isoform_audit.tsv",assignments:"assignments.tsv",
      counts:"GeneCount.tsv",pav:"PAV.tsv",pan_map:"pan_map.tsv",cell_audit:"cell_audit.tsv"},
    title:()=>L("从注释准备泛基因组矩阵","Prepare a pan-genome matrix"),
    note:()=>L("按同种材料的核基因模型选择代表，核对群成员，再交给 T1。代表数不能用于推断染色体剂量。",
      "Select nuclear coding representatives from one species, audit assignments and pass a matrix to T1. Annotation counts do not establish chromosome dosage."),
    form({model:m}){
      while(m.materials.length<3)add(m);
      return `<div class="b4-fields">
        ${input(L("同一物种","Species"),"species",m.species,'placeholder="Arabidopsis thaliana" maxlength="256"')}
        ${input(L("生物学倍性","Ploidy"),"ploidy",m.ploidy,'type="number" step="1" min="1"')}
        ${select(L("组装表示方式","Assembly mode"),"assembly_mode",[["primary",L("主组装","Primary")],["single_haplotype",L("单套单倍型","Single haplotype")]],m.assembly_mode)}</div>
        <div class="b4-rows">${m.materials.map((r,i)=>`<article>
        <div class="b4-actions"><b>${L("材料","Material")} ${i+1}</b>
        ${button("remove-"+r.id,L("移除","Remove"),false,m.materials.length===3)}</div>
        <div class="b4-fields">${Object.entries(fields()).map(([k,label])=>input(label,slot(r,k),r[k],k==="code"?'maxlength="12" pattern="[A-Za-z][A-Za-z0-9_]{0,11}"':'maxlength="256"')).join("")}</div>
        <div class="b4-files">${file("DNA FASTA",slot(r,"genome"),"genome")}${file("GFF3",slot(r,"annotation"),"annotation")}</div>
        </article>`).join("")}</div>
        ${button("add",L("+ 添加材料","+ Add material"),false,m.materials.length>=128)}
        <p class="cv-note">${L("3–128 份，支持 gzip。材料代码以英文字母开头，最多 12 位。仅对同版本 GFF3 做手选全检，不能把已被 M1 扣留的注释作为合格输入。",
        "3–128 materials. Gzip accepted. Codes start with a letter and have up to 12 characters. Choose matching annotations, excluding files quarantined by M1.")}</p>
        <p class="cv-feedback cv-warn" role="note"><strong>WSL · MMseqs2</strong> ${L(
          "工作目录必须支持符号链接。请使用 Linux 原生文件系统，避免将工作目录设在 /mnt/ 下的 Windows 挂载盘。",
          "Use a native Linux working directory with symbolic link support. Avoid Windows volumes mounted under /mnt/.")}</p>
        <p class="cv-note">OrthoFinder 2.5.5 · NumPy 2.3.5 · SciPy 1.17.1 · DIAMOND 2.1.11 · MCL 22-282 · FastME 2.1.6.3 / MMseqs2 20.ae60e</p>
        <div class="b4-fields">
        ${select(L("代表选择","Representative"),"selector",[["longest_cds",L("最长可翻译 CDS","Longest coding CDS")],["longest_protein",L("最长蛋白","Longest protein")]],m.selector)}
        ${select(L("分群依据","Grouping"),"cluster_engine",[["orthofinder",L("OrthoFinder · 同源群","OrthoFinder · orthogroups")],["mmseqs2",L("MMseqs2 · 序列簇","MMseqs2 · sequence clusters")]],m.cluster_engine)}</div>`;
    },
    capture({model:m,value}){
      for(const row of m.materials) for(const key of Object.keys(fields())) row[key]=value(slot(row,key));
    },
    async modify(action,{model:m,release}){
      if(action==="add") return add(m);
      const i=m.materials.findIndex(row=>action==="remove-"+row.id);
      if(i<0||m.materials.length<=3) return;
      for(const role of ["genome","annotation"]){
        const key=slot(m.materials[i],role);
        await release(key);
        m.files.delete(key);
      }
      m.materials.splice(i,1);
    },
    async prepare({model:m,stage}){
      const materials=[];
      for(const row of m.materials){
        const {code,accession,assembly_id,annotation_id}=row;
        materials.push({code,accession,assembly_id,annotation_id,species:m.species,ploidy:Number(m.ploidy),
          assembly_mode:m.assembly_mode,fasta_id:await stage(slot(row,"genome"),"genome"),
          gff3_id:await stage(slot(row,"annotation"),"annotation")});
      }
      return {materials,selector:m.selector,cluster_engine:m.cluster_engine};
    },
    details(rows){
      return grid([L("材料","Material"),"bp",L("基因","Genes"),L("转录本","Transcripts"),L("坐标待查","Coordinates to review")],
        rows.map(d=>[d.code,d.bp,d.genes,d.candidates,d.coordinate_conflicts]));
    },
    summary(job){
      const d=job.summary;
      return `<h3>${text(d.cluster_engine)} · ${text(d.group_method)} · ${text(d.groups)} ${L("群","groups")}</h3>
        <p>${L("严格视图可用完整行","Complete strict rows")} · GeneCount ${d.strict_complete.copies} · PAV ${d.strict_complete.presence}</p>
        ${grid([L("材料","Material"),L("候选","Candidates"),L("合格","Eligible"),L("代表","Selected"),L("入组","Assigned"),L("排除","Excluded"),L("未分配","Unassigned"),L("未解决","Unresolved"),L("排除率","Excluded %")],
          d.columns.map(c=>{const r=d.materials[c];return [c,r.candidates,r.eligible,r.selected,r.assigned,r.excluded,r.unassigned,r.unresolved,(100*r.exclusion_fraction).toFixed(2)+"%"];}))}
        <p class="cv-note">${L("未解决的编码基因使严格计数整列缺测。已经检出的成员在独立 PAV 仍为 1。0 只表示当前集合未检出。",
        "An unresolved coding gene makes its whole strict count column missing. Confirmed presence remains 1 in the independent PAV. Zero means undetected in this set.")}</p>`;
    },
    handoff(job){
      return `<h3>${L("送往 T1 预览","Preview in T1")}</h3>
        <label class="b4-check"><input type="checkbox" data-limited> ${L("我已复核以上排除清单，仅统计合格且已归组的代表（探索性）","I reviewed exclusions. Count only eligible assigned representatives (exploratory).")}</label>
        <div class="b4-actions">${button("copies",L("代表计数 → T1","Counts → T1"),true,!job.handoff.strict.copies.ready)}
        ${button("presence","PAV → T1",false,!job.handoff.strict.presence.ready)}</div>
        <p data-b4="limits" class="cv-note"></p>`;
    },
    bind(ctx){this.changed(ctx);},
    changed({q,part,getJob}){
      const control=q("[data-limited]");
      if(!control) return;
      const h=getJob().handoff[control.checked?"eligible_only":"strict"];
      for(const type of ["copies","presence"]) q(`[data-b4-action="${type}"]`).disabled=!h[type].ready;
      part("limits").textContent=[h.copies.reason,h.presence.reason].filter(Boolean).join(" · ");
    },
    async act(action,{q,call,save,getJob}){
      if(!["copies","presence"].includes(action)) return;
      const j=getJob(), limited=q("[data-limited]").checked;
      const data=await call("/jobs/"+j.key+"/pan-input",{matrix_type:action,manifest_sha256:j.manifest_sha256,
        scope:limited?"eligible_only":"strict",acknowledge_exclusions:limited});
      if(getJob()!==j || q("[data-limited]").checked!==limited) throw new Error(L("范围已改变，请重新预览","Scope changed. Preview again."));
      save(j.key+"-"+data.provenance.scope+"-"+action+"-source.json",{provenance:data.provenance,warnings:data.warnings});
      await window.Research.fromPanPrep(data);
    }
  });
})();
