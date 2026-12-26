/* M1 assembly operations. File handles are session-only. Only Submit sends sequence data. */
window.AssemblyPipe = (() => {
  "use strict";
  const L = (zh, en) => state.lang === "zh" ? zh : en;
  const prefix = "/api/assembly-pipe";
  const post = (path, data) => api(prefix + path, {method:"POST", body:JSON.stringify(data)});
  const fmt = value => value == null ? "—" : Number(value).toLocaleString("en-US", {maximumFractionDigits:2});
  const size = value => value < 1024 ? value + " B" : value < 1048576 ? fmt(value/1024) + " KiB" :
    value < 1073741824 ? fmt(value/1048576) + " MiB" : fmt(value/1073741824) + " GiB";
  const status = key => ({
    queued:L("已排队","Queued"), running:L("运行中","Running"), cancelled:L("已取消","Cancelled"),
    failed:L("未通过","Failed"), interrupted:L("连接中断","Disconnected"), complete:L("已核验","Verified"),
    preflight:L("复检","Preflight"), transferring:L("传输输入","Sending inputs"), starting:L("启动","Starting"),
    receiving:L("接收归档","Receiving archive"), verifying:L("核对回执","Verifying receipts"),
    cancelling:L("等待取消确认","Waiting for cancellation"), archiving:L("封存结果","Sealing"),
    reconnecting:L("正在重连","Reconnecting"), gfa_to_fasta:"GFA → FASTA",
    disconnected:L("连接中断","Disconnected"), archive_failed:L("归档失败","Archive failed")
  })[key] || key;
  const params = {backend:navigator.userAgent.includes("Linux")?"native":"wsl", profile_id:"", bin_dirs:"",
    lineage:"embryophyta_odb10", threads:"2", liftoff:false, min_coverage:"0.5", min_identity:"0.5",
    expected_bp:"", ploidy:"2", purge_level:"3", seed:"731"};
  const recipes = {yahs:"Hi-C · YaHS", edta:"EDTA", braker3:"BRAKER3", eggnog_mapper:"eggNOG-mapper"};
  const bundle = {scheduler:"bash", threads:"8", memory_gib:"32", ...Object.fromEntries(Object.keys(recipes).map(k=>[k,true]))};
  const selected = new Map();
  let root, importM1, open=false, tab="asm_qc", check=null, job=null, history=null;
  let task="", issue="", ticket=0, timer;
  const running = () => job && ["queued","running"].includes(job.status);
  const locked = () => !!task || !!running();
  const modeName = mode => mode === "asm_hifi" ? L("HiFi 组装","HiFi assembly") : L("已有组装","Assembly QC");
  const button = (action,title,primary=false,disabled=false,extra="") =>
    `<button type="button" data-ap="${action}" class="btn small ${primary?"primary":"secondary"}" ${disabled?"disabled":""} ${extra}>${esc(title)}</button>`;
  const fileTypes = role => ({assembly:"FASTA",reads:"FASTQ / FASTA",reference:"FASTA",annotation:"GFF3"})[role];
  const roles = () => [tab==="asm_hifi"?"reads":"assembly", ...(params.liftoff?["reference","annotation"]:[])];
  const get = key => root?.querySelector("[data-ap="+key+"]");
  const fileLabel = role => ({
    assembly:L("目标组装","Target assembly"), reads:L("HiFi 读段 · 1–16 份","HiFi reads · 1–16 files"),
    reference:L("参考组装","Reference assembly"), annotation:L("参考注释","Reference models")
  })[role];
  function fileBox(role) {
    const items = selected.get(role) || [];
    const fasta = ".fa,.fas,.fasta,.fna";
    const accept = role==="annotation"?".gff,.gff3":role==="reads"?fasta+",.fq,.fastq":fasta;
    return `<div class="ap-source">
      <div class="ap-inline"><b>${fileLabel(role)}</b><small>${fileTypes(role)} · .gz</small></div>
      <label class="ap-pick">${items.length ? L("重新选择","Replace") : L("选择文件","Choose files")}
        <input type="file" aria-label="${fileLabel(role)}" data-ap-role="${role}" accept="${accept},.gz"
          ${role==="reads"?"multiple":""} ${locked()?"disabled":""}></label>
      ${items.length?button("clear",L("释放","Release"),false,locked(),`data-role-id="${role}"`):""}
      ${items.map(({file, receipt})=>`<div class="ap-digest"><strong>${esc(file.name)}</strong>
        · ${size(file.size)} ${receipt?`· ${fmt(receipt.records)} ${L("条","records")}
        ${receipt.bases?` · ${fmt(receipt.bases)} bp`:""}
        <code title="SHA-256">${esc(receipt.sha256)}</code>`:""}</div>`).join("")}
      </div>`;
  }
  function field(obj, key, title, type="text", options=[], extra="") {
    const attr = `data-ap-field="${key}" ${task || (obj===params && running())?"disabled":""} ${extra}`;
    if(type==="check") return `<label class="ap-tick"><input type="checkbox" ${attr} ${obj[key]?"checked":""}>${title}</label>`;
    const input = type==="select" ?
      `<select ${attr}>${options.map(([v,label])=>`<option value="${esc(v)}" ${v===obj[key]?"selected":""}>${esc(label)}</option>`).join("")}</select>` :
      `<input type="${type}" ${attr} value="${esc(obj[key])}" autocomplete="off" spellcheck="false">`;
    return `<label class="ap-field"><span>${title}</span>${input}</label>`;
  }
  const numeric = (obj, key, title, min, max, step=1) =>
    field(obj,key,title,"number",[],`min="${min}" max="${max}" step="${step}" required`);
  function settings() {
    const ssh = params.backend === "ssh", hifi = tab === "asm_hifi";
    const profiles = (state.profiles||[]).map(p=>[String(p.id),p.name+" · ≤ "+Math.min(8,p.max_threads||8)]);
    return `<div class="ap-section">
      <h3>1　${L("选择植物数据","Choose plant inputs")}</h3>
      <p>${hifi?L("仅接收 HiFi 读段。hifiasm 主组装转换为 FASTA 后继续评估，保留原始主组装图。","Supply HiFi reads only. The primary hifiasm graph is retained and converted to FASTA for QC."):
       L("核对 FASTA 与 QUAST 统计，配对核验 BUSCO 摘要和全表。","Cross-check FASTA against QUAST and verify paired BUSCO summary and full table.")}</p>
      ${fileBox(hifi?"reads":"assembly")}
      ${hifi?`<div class="ap-grid">
        ${numeric(params,"expected_bp",L("预计单倍体大小（bp）","Expected haploid size (bp)"),1,1e12)}
        ${numeric(params,"ploidy",L("倍性","Ploidy"),1,64)}
        ${field(params,"purge_level",L("重复清理等级 · -l","Purge level · -l"),"select",[
          ["0",L("0 · 关闭","0 · Off")],["1","1"],["2","2"],["3",L("3 · 默认","3 · Default")]])}
        </div><small>${L("单倍体的重复清理等级（-l）请设为 0。预计大小用于资源估计和 NGx，片段数据不能代表整个基因组。","Set purge level (-l) to 0 for haploids. Estimated size informs resources and NGx. A subset cannot represent the entire genome.")}</small>`:""}
      ${field(params,"liftoff",L("用 Liftoff 迁移参考注释","Transfer reference models with Liftoff"),"check")}
      ${params.liftoff?`<div class="ap-grid">${fileBox("reference")}${fileBox("annotation")}</div>
        <div class="ap-grid">${numeric(params,"min_coverage",L("最低覆盖率 · -a","Min. coverage · -a"),0,1,0.01)}
        ${numeric(params,"min_identity",L("最低一致性 · -s","Min. identity · -s"),0,1,0.01)}</div>
        <small>${L("GFF3 须有带 ID 的 gene 行，坐标与参考组装一致。低支持映射、未映射及未报告基因分别列出。","Use gene IDs and coordinates matching the reference. Weak, unmapped and unreported genes are listed separately.")}</small>
        <p class="ap-warn" role="note"><strong>${L("迁移后请复核","Check the transfer")}</strong> · ${L(
          "缺失的 CDS 相位会标记警告。若同一基因的映射记录冲突，注释保留在结果 ZIP，暂停自动回导。请核对 gene_audit.tsv 和 low_support.tsv。",
          "Missing CDS phases are flagged. If a gene has conflicting mapping records, annotation stays in the result ZIP and automatic import is withheld. Review gene_audit.tsv and low_support.tsv.")}</p>`:""}
      </div>
      <div class="ap-section">
      <h3>2　${L("选择计算环境","Choose the compute environment")}</h3>
      <div class="ap-grid">
        ${field(params,"backend",L("执行位置","Backend"),"select",[
          ["wsl","WSL · Ubuntu-22.04"],["native",L("本机 Linux","Native Linux")],["ssh",L("SSH · 已保存的服务器","SSH · Saved server")]])}
        ${ssh?field(params,"profile_id",L("服务器配置","Server profile"),"select",[
          ["",profiles.length?L("选择已保存配置","Choose a profile"):L("先在设置中添加服务器","Add a server in Settings")],...profiles],"required"):""}
        ${numeric(params,"threads",L("线程上限","Thread limit"),1,8)}
        ${field(params,"lineage",L("BUSCO 离线谱系","Offline BUSCO lineage"),"text",[],"required")}
      </div>
      ${field(params,"bin_dirs",L("可信 Linux 工具目录 · 多个 bin 路径用逗号隔开","Trusted Linux bin directories · comma-separated"),"text",[],ssh?'placeholder="/work/envs/phytoflow_asm/bin"':'placeholder="/opt/phytoflow_asm/bin"')}
      <p>${L("工作根目录或工具环境目录下需已有 busco_downloads/lineages/谱系名。预检只检测工具和资源，不安装依赖。","Stage busco_downloads/lineages/LINEAGE under the job root or environment prefix. Preflight checks tools and resources without installing them.")}</p>
      <small>${ssh?L("SSH 预检传输检测程序和输入摘要。提交后传输所选序列及注释，在配置目录保留作业。工具目录限工作根目录或同级 envs。","SSH preflight sends the probe and input digests. Submission sends selected sequences and annotations. Jobs persist under the configured root. Use its bin directories or its sibling envs."):
       L("本地预检暂存文件并核对格式。提交后，计算端会保留输入、日志和结果。","Preflight stages and validates files locally. The compute environment retains inputs, logs and results after submission.")}</small>
      </div>
      <div class="ap-section">
        <h3>3　${L("核对后提交","Review and submit")}</h3>
        <p>${L("单文件和单次提交合计均限 16 GiB，会话暂存限 24 GiB。提交时分块传输并逐文件核对 SHA-256。直接运行限单倍体或二倍体且不超过 500 Mb，内存和磁盘为估值。大任务请在集群另行规划。","Up to 16 GiB per file and per submission, 24 GiB staged per session. Files stream in chunks with SHA-256 verification. Direct runs are limited to haploid or diploid plants up to 500 Mb. RAM and storage figures are estimates. Plan larger runs on a cluster.")}</p>
        <div id="ap-check">${preflightResult()}</div>
        <div class="ap-inline">
        ${button("probe",L("预检文件与环境","Check files and tools"),!check?.ready,locked())}
        ${button("launch",params.backend==="ssh"?L("发送所选数据并提交","Send selected data and submit"):L("提交计算","Submit job"),true,locked()||!check?.ready)}
        </div>
      </div>`;
  }
  function preflightResult() {
    if(!check) return "";
    const budget = check.resources, cap = check.capacity;
    const metrics = [
      [L("输入体积","Input size"),size(budget.upload_bytes)],
      [L("组装规模","Assembly size"),fmt(budget.assembly_bp)+" bp"],
      [L("估算内存","Estimated RAM"),size(budget.memory_bytes)],
      [L("估算磁盘","Estimated disk"),size(budget.disk_bytes)]
    ];
    if(budget.input_coverage!=null)metrics.push([L("读段深度估计","Input depth"),
      budget.input_coverage>0 && budget.input_coverage<0.01?"<0.01×":fmt(budget.input_coverage)+"×"]);
    if(cap?.cpus)metrics.push([L("预检可用逻辑核","Visible CPUs at preflight"),fmt(cap.cpus)]);
    if(check.cpu_affinity)metrics.push([L("计算调度","CPU policy"),check.cpu_affinity.mode==="scheduler"?L("系统调度","System scheduler"):"PF_PIN_CPUS · "+check.cpu_affinity.requested.join(",")]);
    if(cap?.available)metrics.push([L("可用内存","Available RAM"),size(cap.available)]);
    if(cap?.disk)metrics.push([L("可用磁盘","Free disk"),size(cap.disk)]);
    return `<div class="ap-review">
      <b class="${check.ready?"ap-ok":"ap-warn"}">${check.ready?L("可以提交","Ready to submit"):L("预检未通过","Preflight blocked")}</b>
      ${facts(metrics)}
      <div class="ap-inline">${Object.entries(check.tools).map(([key,tool])=>
        `<span class="ap-tool ${tool.state!=="ready"?"ap-warn":""}">${esc(key)} · ${esc(tool.version||tool.state)}</span>`).join("")}</div>
      ${check.blockers.map(s=>`<p class="ap-warn">${esc(s)}</p>`).join("")}
      ${check.install && !check.ready?`<small>${esc(check.install)}</small>`:""}
      ${check.advice?`<p>${esc(check.advice)} · ${L("可在“离线脚本”准备后续步骤。","See Offline scripts for downstream steps.")}</p>`:""}
      </div>`;
  }
  const facts = pairs => `<dl class="ap-facts">${pairs.map(([label,val])=>
    `<div><dt>${esc(label)}</dt><dd>${esc(val)}</dd></div>`).join("")}</dl>`;
  function scripts() {
    return `<div class="ap-section">
      <h3>${L("离线脚本包","Offline script bundle")}</h3>
      <p class="ap-warn">${L("生成可审计脚本包，不代表软件内置运行。请在集群核对输入、数据库、依赖和资源后自行执行。","Generates auditable scripts only. No built-in execution or submission. Review inputs, databases, dependencies and resources on the cluster before running.")}</p>
      <div class="ap-grid">${Object.entries(recipes).map(([key,name])=>field(bundle,key,name,"check")).join("")}</div>
      <div class="ap-grid">
        ${field(bundle,"scheduler",L("脚本类型","Script format"),"select",[["bash","Bash"],["slurm","Slurm"]])}
        ${numeric(bundle,"threads",L("离线线程 · 1–256","Offline threads · 1–256"),1,256)}
        ${numeric(bundle,"memory_gib",L("内存（GiB）","Memory (GiB)"),1,4096)}
      </div>
      <small>${L("默认全量校验且禁用输入软链。共享 eggNOG 库、只读输入链接和大文件抽查的设置见包内 README。抽查可能漏掉文件中部的变更。","Full verification and no input links by default. See README for a shared eggNOG directory, input links and quick checks. Sampling can miss changes in the middle.")}</small>
      <p>${L("仅在本机生成，不包含所选样本。ZIP 附执行说明、依赖版本提示、续跑和校验脚本、清单及 M1 文件映射表。","Generated locally without your samples. Includes instructions, dependency hints, resume and verification hooks, a manifest and M1 input mapping.")}</p>
      ${button("bundle",L("生成脚本 ZIP","Generate scripts ZIP"),true,!!task)}
    </div>`;
  }

  function evidence(stats) {
    const a = stats.assembly, b = stats.busco, tr = stats.liftoff;
    const metrics = [
      [L("序列","Contigs"),fmt(a.contigs)],[L("总长","Total length"),fmt(a.length)+" bp"],
      ["N50",fmt(a.n50)+" bp"],["BUSCO · C",fmt(b.C)+"%"],["BUSCO · n",fmt(b.n)]
    ];
    if(a.links!=null) metrics.push(["GFA · L",fmt(a.links)]);
    return `${facts(metrics)}
      <p>QUAST · ${L("独立复核通过","Independent counts agree")} · ${esc(b.lineage)} · BUSCO S ${fmt(b.S)}%
        / D ${fmt(b.D)}% / F ${fmt(b.F)}% / M ${fmt(b.M)}%</p>
      ${b.internal_stops!=null || b.stop_pct!=null?`<p class="${b.internal_stops || b.stop_pct?"ap-warn":""}">
        ${L("含内部终止密码子的完整标记","Complete BUSCOs with internal stops")} · ${fmt(b.internal_stops)} / ${fmt(b.complete)}
        ${b.stop_pct!=null?" ("+fmt(b.stop_pct)+"%)":""}</p>`:""}
      ${tr?`<h3>Liftoff</h3>${facts([[L("参考基因","Reference genes"),fmt(tr.reference_genes)],
        [L("映射通过","Mapped"),fmt(tr.mapped)],[L("低支持或缺指标","Review"),fmt(tr.review)],
        [L("未映射","Unmapped"),fmt(tr.unmapped)],[L("未报告","Unreported"),fmt(tr.unreported)],
        [L("冲突 (Conflict)","Conflict"),fmt(tr.conflict)]])}
        ${tr.conflict>0?`<p class="ap-warn" role="alert"><strong>${L("注释已保留在结果 ZIP 中，但未自动导入 M1，请先复核冲突清单。","Annotation remains in the result ZIP and is withheld from M1. Review conflicts first.")}</strong> gene_audit.tsv · low_support.tsv</p>`:tr.annotation_importable===false?`<p class="ap-warn">${L("未报告基因。回导仅包含组装和质控。","No genes reported. Only assembly and QC will be imported.")}</p>`:""}
        ${tr.target_cds!=null?`<p>${L("CDS 缺失相位（行）","CDS rows missing phase")} · ${L("参考","Reference")} ${fmt(tr.reference_missing_phase)} / ${fmt(tr.reference_cds)}
          · ${L("迁移","Target")} ${fmt(tr.target_missing_phase)} / ${fmt(tr.target_cds)}</p>`:""}
        ${tr.target_missing_phase || tr.reference_missing_phase?`<p class="ap-warn">${L("保留了原始相位缺失值。请先核实阅读框，勿直接翻译这些 CDS。","Missing phases are preserved. Verify reading frames before translating these CDS features.")}</p>`:""}
        ${tr.boundary_changes?`<p class="ap-warn">${L("同组装迁移后基因坐标或链发生变化","Gene coordinates or strands changed on self-transfer")} · ${fmt(tr.boundary_changes)}</p>`:""}
        <small>${L("逐基因坐标及异常清单见","See per-gene coordinates and flags in")} gene_audit.tsv · low_support.tsv · unmapped_features.txt</small>`:""}
      <small>${Object.entries(stats.versions).map(([k,v])=>esc(k)+" "+esc(v)).join(" · ")}</small>`;
  }
  function jobPanel() {
    if(!job) return "";
    const active = running(), complete = job.status==="complete";
    const label = status(job.status);
    return `<article class="ap-job" aria-live="polite">
      <div class="ap-inline"><h3>${modeName(job.task)} · ${esc(job.backend.toUpperCase())}</h3>
      <strong class="${complete?"ap-ok":active?"":"ap-warn"}">${esc(label)}</strong>
      ${active?`<progress></progress>${esc(status(job.stage))}`:""}</div>
      <code>${esc(job.key)}</code>
      ${job.error?`<p class="ap-warn">${esc(job.error)}</p>`:""}
      ${job.status==="interrupted"?`<p>${L("连接中断后计算可能继续。重连只恢复监控，不会重新提交。","The job may still be running. Reconnect resumes monitoring without submitting again.")}</p>`:""}
      ${complete?evidence(job.stats):""}
      ${job.archive_sha256?`<p>${L("归档含输出、命令和日志，可能含路径与序列，共享前请审阅。","The archive includes outputs, commands and logs. Review paths and sequences before sharing.")}</p>
       <code>ZIP · SHA-256 ${esc(job.archive_sha256)}</code>`:""}
      <div class="ap-inline">
      ${active?button("cancel",L("取消作业","Cancel job"),false,!!task||job.stage==="cancelling"):""}
      ${job.status==="interrupted" && job.attempted?button("reattach",L("重连监控","Reconnect"),true,!!task):""}
      ${job.archive_sha256?button("download",complete?L("保存结果 ZIP","Save results ZIP"):L("保存诊断 ZIP","Save diagnostic ZIP"),false,!!task):""}
      ${complete?button("import",job.stats.liftoff?.annotation_importable===false?L("仅回导组装与质控至 M1","Import assembly & QC only"):L("回导至 M1 评估","Import into M1"),true,!!task):""}
      </div>
    </article>`;
  }
  function jobsList() {
    return `<div class="ap-section"><div class="ap-inline"><h3>${L("本机最近 30 个任务","Last 30 local jobs")}</h3>
      ${button("history",L("刷新","Refresh"),false,!!task)}</div>
      ${history?.length===0?`<p>${L("暂无记录","No jobs yet")}</p>`:""}
      ${(history||[]).map(item=>`<div class="ap-history"><span>${esc(new Date(item.started*1000).toLocaleString())} ·
        ${modeName(item.task)} · ${esc(item.backend.toUpperCase())} · ${esc(status(item.status))}</span>
        <code>${esc(item.key.slice(-10))}</code>
        ${button("view",L("查看","View"),false,locked(),`data-key="${esc(item.key)}"`)}</div>`).join("")}
    </div>`;
  }
  function draw() {
    if(!root?.isConnected) return;
    const tabs = [["asm_qc",modeName("asm_qc")],["asm_hifi",modeName("asm_hifi")],
      ["scripts",L("离线脚本","Offline scripts")],["history",L("作业记录","Job history")]];
    root.innerHTML = `<details class="ap-shell" ${open?"open":""}>
      <summary><b>${L("组装、质量检查与注释迁移","Assembly, QC & annotation transfer")}</b>
        <small>hifiasm → QUAST + BUSCO · Liftoff · Bash / Slurm</small>
        <span id="ap-indicator">${job?esc(status(job.status)):""}</span>
      </summary>
      <div class="ap-body">
        <nav class="ap-inline">${tabs.map(([mode,label])=>button("tab",label,tab===mode,!!task,
          `data-ap-tab="${mode}" aria-pressed="${tab===mode}"`)).join("")}</nav>
        <div id="ap-current">${jobPanel()}</div>
        <div id="ap-issue" role="alert" ${issue?"":"hidden"}>${esc(issue)}</div>
        ${task?`<div class="ap-inline" role="status"><progress></progress>${esc(task)}</div>`:""}
        <form id="ap-form">${tab==="scripts"?scripts():tab==="history"?jobsList():settings()}</form>
      </div>
    </details>`;
    const details = root.querySelector("details");
    details.ontoggle = () => { if(details.isConnected)open = details.open; };
    root.querySelector("form").onsubmit = event => event.preventDefault();
  }
  function invalidate() {
    check = null;
    if(root?.isConnected){
      const place = root.querySelector("#ap-check");
      if(place) place.textContent="";
      if(get("launch"))get("launch").disabled=true;
    }
  }
  async function replaceFiles(role, files) {
    const old = selected.get(role) || [];
    for(const row of old){
      if(row.receipt){
        await api(prefix+"/inputs/"+encodeURIComponent(row.receipt.file_id),{method:"DELETE"});
        row.receipt=null;
      }
    }
    selected.set(role,files.map(file=>({file, receipt:null})));
    invalidate();
  }
  async function probe() {
    invalidate();
    const refs = [];
    for(const role of roles()){
      const items = selected.get(role);
      if(!items?.length)throw Error(L("请先选择文件","Choose files first")+" · "+fileLabel(role));
      if(items.length > (role==="reads"?16:1))throw Error(L("文件数量超限","Too many files")+" · "+fileLabel(role));
      for(const row of items){
        if(!row.receipt){
          const query = new URLSearchParams({role, name:row.file.name});
          row.receipt=await api(prefix+"/inputs?"+query,{method:"POST",headers:{"Content-Type":"application/octet-stream"},body:row.file});
        }
        refs.push(row.receipt.file_id);
      }
    }
    const request={task:tab, files:refs, backend:params.backend, threads:+params.threads, seed:+params.seed,
      profile_id:params.backend==="ssh"?params.profile_id:"", lineage:params.lineage.trim(),
      bin_dirs:params.bin_dirs.split(/[,，]/).map(s=>s.trim()).filter(Boolean), liftoff:params.liftoff};
    if(tab==="asm_hifi")Object.assign(request,{expected_bp:+params.expected_bp,ploidy:+params.ploidy,purge_level:+params.purge_level});
    if(params.liftoff)Object.assign(request,{min_coverage:+params.min_coverage,min_identity:+params.min_identity});
    check = {...await post("/preflight",request), request};
  }
  function track(data) {
    clearTimeout(timer);
    job = data;
    const serial = ++ticket;
    if(!running()) return;
    async function poll(){
      try{
        const current=await api(prefix+"/jobs/"+encodeURIComponent(data.key));
        if(serial!==ticket)return;
        job=current;
        if(!running()){
          if(history)history=[current,...history.filter(i=>i.key!==job.key)].slice(0,30);
          draw();
          return;
        }
        if(root?.isConnected){
          root.querySelector("#ap-current").innerHTML=jobPanel();
          root.querySelector("#ap-indicator").textContent=status(job.status);
        }
      }catch(err){
        if(serial!==ticket)return;
        issue=err.message;
        draw();
      }
      if(serial===ticket)timer=setTimeout(poll,2200);
    }
    timer=setTimeout(poll,800);
  }
  async function saveBundle() {
    const steps=Object.keys(recipes).filter(k=>bundle[k]);
    if(!steps.length)throw Error(L("请至少勾选一项","Choose at least one step"));
    const payload = {scheduler:bundle.scheduler, steps, threads:+bundle.threads, memory_gib:+bundle.memory_gib};
    if(Story.native())return Story.save(await post("/bundles?native=true",payload));
    const res=await fetch(prefix+"/bundles",{method:"POST",body:JSON.stringify(payload),
      headers:{"Content-Type":"application/json","X-PhytoFlow-Token":API_TOKEN}});
    if(!res.ok)throw Error(L("脚本生成失败","Script generation failed")+" · HTTP "+res.status);
    return Story.download(await res.blob(),"PhytoFlow_"+payload.scheduler+"_scripts.zip");
  }
  async function run(label, action, focus) {
    if(task)return;
    issue="";task=label;draw();
    try{await action();}
    catch(err){issue=err.message;}
    finally{
      task="";draw();
      if(root?.isConnected && open && (focus||issue)){
        root.querySelector(issue?"#ap-issue":focus)?.scrollIntoView({block:"nearest"});
      }
    }
  }
  function click(event) {
    const node=event.target.closest("button[data-ap]");
    if(!node || node.disabled || task)return;
    const action=node.dataset.ap;
    open=true;
    if(action==="tab"){
      const next=node.dataset.apTab;
      if(tab!==next){invalidate();issue="";tab=next;}
      if(tab!=="history"){draw();return;}
    }
    if(["probe","bundle"].includes(action) && !root.querySelector("form").reportValidity())return;
    const jobUrl=job?"/jobs/"+encodeURIComponent(job.key):"";
    const request = check?.request;
    switch(action){
      case "clear":
        return run(L("释放暂存文件","Releasing files"),()=>replaceFiles(node.dataset.roleId,[]));
      case "probe":
        return run(L("核对文件、工具与资源","Checking files, tools and resources"),probe,"#ap-check");
      case "launch":
        if(!check?.ready || !request || running())return;
        invalidate();
        return run(L("提交任务","Submitting"),async()=>track(await post("/jobs",request)),"#ap-current");
      case "tab": case "history":
        return run(L("读取本机作业","Reading local jobs"),async()=>{history=await api(prefix+"/jobs");});
      case "view":
        return run(L("读取任务","Reading job"),async()=>track(await api(prefix+"/jobs/"+encodeURIComponent(node.dataset.key))),"#ap-current");
      case "cancel": case "reattach":
        return run(L("更新监控","Updating monitor"),async()=>track(await post(jobUrl+"/"+action)),"#ap-current");
      case "download":
        return run(L("核对归档","Checking archive"),async()=>{
          const url=prefix+"/file/"+encodeURIComponent(job.key)+"/results.zip";
          return Story.save(Story.native()?await post(jobUrl+"/export-native"):{file:url,name:job.key+".zip"});
        });
      case "import":
        open=false;
        return run(L("回导至 M1","Importing into M1"),()=>importM1(job.key));
      case "bundle":
        return run(L("生成脚本","Generating scripts"),saveBundle);
    }
  }
  function mount(container, callback) {
    root=container;importM1=callback;
    root.onclick=click;
    root.oninput=event=>{
      const input=event.target, key=input.dataset.apField;
      if(!key || task)return;
      const obj=tab==="scripts"?bundle:params;
      obj[key]=input.type==="checkbox"?input.checked:input.value;
      if(obj===params)invalidate();
      if(key==="backend"||key==="liftoff"){open=true;draw();}
    };
    root.onchange=event=>{
      const input=event.target, role=input.dataset.apRole;
      if(!role || !input.files?.length || locked())return;
      const files=Array.from(input.files);open=true;
      return run(L("更新选择","Updating files"),()=>replaceFiles(role,files));
    };
    draw();
  }
  return {mount};
})();
