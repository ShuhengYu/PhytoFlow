/* Placement is always selected by the user. A saved host is never contacted on page load. */
window.FitLocation=(()=>{
  "use strict";
  const L=(cn,en)=>state.lang==="zh"?cn:en;
  const base="/api/coexpression/";
  const post=(url,data)=>api(base+url,{method:"POST",body:data===undefined?undefined:JSON.stringify(data)});
  const action=(id,label)=>`<button type="button" class="btn small secondary" id="wc-${id}">${label}</button>`;
  const fmt=n=>n==null?"—":n>=1024**3?(n/1024**3).toFixed(2)+" GiB":(n/1024**2).toFixed(2)+" MiB";
  let bridge,review=null,server="",environment="path",records=[],expanded=false,revision=0,tick=0;
  const profiles=()=>state.profiles||[];
  const isSsh=()=>bridge.form().engine==="ssh";
  const request=()=>({fit:bridge.parameters(),location:bridge.form().engine,profile_id:isSsh()?server:"",
                       environment:isSsh()?environment:"path"});
  const reason=k=>({
    read_only:L("工作目录不可写","Workspace is read-only"),missing_r:L("未找到 Rscript","Rscript missing"),
    missing_packages:L("部分 R 包未能加载","R packages unavailable"),r_unavailable:L("R 启动失败或超时","R startup failed or timed out"),
    disk_short:L("磁盘无法容纳输入","Insufficient disk for inputs"),
    ram_pressure:L("规划值超过当前可用内存的 75%","Plan exceeds 75% of current free RAM"),
    disk_pressure:L("规划值超过可用磁盘的 85%","Plan exceeds 85% of free disk"),
    unknown_capacity:L("缺少部分资源读数","Some resource readings unavailable"),
    input_mismatch:L("远端输入校验失败","Input checksum mismatch"),bad_output:L("远端输出不完整","Incomplete output"),
    staging:L("传输失败，未发送启动指令","Upload failed before launch"),worker_error:L("远程计算异常，请检查任务目录","Check remote working directory"),
    r_error:L("运行 R 失败，请检查任务目录中的 engine.log","R failed. See engine.log in the run directory."),
    too_large:L("结果超出下载上限，请在服务器查看","Archive too large. Review on the server."),
    timeout:L("超出远端 60 分钟时限","60-minute timeout")
  }[k]||k);
  function preflightPanel(r){
    const h=r.host, b=r.budget, remote=r.location==="ssh";
    const problems=[...b.errors,...b.warnings];
    const capNote=b.warnings.includes("ram_pressure")?(b.cap_at_headroom?
      L("按当前读数，最多 "+b.cap_at_headroom+" 个基因可满足内存预留目标。改变上限会改变入网基因和结果，建议优先比较其他节点。",
        "Up to "+b.cap_at_headroom+" genes fit this headroom target. Changing the cap changes the analysis. Consider another host first."):
      L("仅调低基因上限无法满足当前内存预留目标。请释放内存或考虑其他计算位置。",
        "Lowering the gene cap alone cannot meet this target. Free memory or consider another host.")):"";
    const title=b.errors.length?L("暂不可运行","Not ready"):b.warnings.length?L("先核对余量","Review capacity"):L("环境已就绪","Environment ready");
    const cell=(key,value,subtitle)=>`<div><span>${key}</span><b>${value}</b><small>${subtitle}</small></div>`;
    const host=remote?esc(r.server):r.location==="wsl"?"WSL":L("本机","Local");
    const missing=Object.keys(h.packages).filter(k=>!h.packages[k]);
    const foot=h.basis==="free"?L("内核仅报告空闲内存，未计入可回收缓存。","Kernel reports free RAM only, excluding caches."):
      h.basis==="reclaimable"?L("基于 macOS 空闲和可回收页估算。","macOS estimate includes inactive pages."):"";
    return `<section class="cp-plan" data-verdict="${b.verdict}" aria-live="polite">
      <header><strong>${host} · ${title}</strong><span>${r.synthetic?L("合成示例 · ","Synthetic · "):""}${b.genes.toLocaleString()} × ${b.samples} · ${L("目标","Target")} ${esc(r.target)}</span></header>
      <div class="cp-metrics">
        ${cell(L("最多入网基因","Gene cap"),b.cap.toLocaleString(),b.pairs.toLocaleString()+L(" 对"," pairs"))}
        ${cell(L("单张 TOM","One TOM"),fmt(b.one_matrix),L("双精度方阵","Dense double precision"))}
        ${cell(L("内存规划","RAM plan"),fmt(b.ram_plan),L("当前可用 ","Available ")+fmt(h.available))}
        ${cell(L("工作盘规划","Disk plan"),fmt(b.disk_plan),L("当前可用 ","Available ")+fmt(h.disk))}
      </div>
      <p class="cp-software">R ${esc(h.r||"—")} · ${Object.entries(h.packages).map(([k,v])=>esc(k)+" "+esc(v||"—")).join(" · ")}</p>
      ${problems.length?`<p class="cp-warn">${problems.map(k=>esc(reason(k))).join(" · ")} ${missing.length&&h.r?esc(missing.join(", ")):""}</p>`:""}
      ${capNote?`<small>${capNote}</small>`:""}
      ${b.errors.length?`<small>${L("可切换执行位置或导出 R 计算包。","Switch location or export the R kit.")}</small>`:""}
      <details class="cp-assumptions"><summary>${L("规划依据与限制","Assumptions and limits")}</summary>
      <p>${foot} ${L("按基因上限计算，含 1 GiB 运行余量、6 份输入数值矩阵、10 份网络方阵及每对基因 72 字节排序空间。磁盘含 128 MiB 余量、3 份输入与表格估计。规划值不代表实测峰值，队列和其他进程仍会影响可用资源。不会自动改变基因上限或切换服务器。",
        "Budget assumes 1 GiB overhead, six expression arrays, ten square matrices and 72 bytes per pair for sorting. Disk includes 128 MiB overhead, three input copies and output estimates. This is not measured peak usage. Check scheduler limits. The cap and host never change automatically.")}</p></details>
      ${remote&&r.ticket?`<div class="cp-consent">
       <strong>${L("核对本次传输","Review transfer")} · ${esc(r.destination)}</strong>
       <small>${Object.keys(r.files).map(esc).join(" · ")} · node.py（${fmt(b.input_bytes+r.worker_bytes)}）</small>
       <small>${L("仅发送表达表、编码后的性状、参数和随程序提供的计算脚本。完整输入包留在本机工作区，远端任务目录保留传入文件和结果。服务器使用单线程，最长运行 60 分钟。","Only expression, encoded traits, settings and shipped scripts are sent. The local workspace stores the input kit. Remote files stay in a private task directory. One thread, 60-minute limit.")}</small>
       <label><input type="checkbox" id="wc-ack">${L("我已核对目标服务器，并允许传输以上数据。","I verified the destination and authorize this data transfer.")}</label></div>`:""}
    </section>`;
  }
  function syncRun(){
    if(!$("wc-run"))return;
    $("wc-run").disabled=isSsh()?!review?.ticket||!$("wc-ack")?.checked:!!review?.budget.errors.length;
    $("wc-run").textContent=isSsh()?L("上传并建网","Upload and fit"):L("开始建网","Fit network");
  }
  let checkedAt=0;
  function invalidate(){
    review=null;revision++;
    if($("wc-review"))$("wc-review").replaceChildren();
    syncRun();
  }
  function draw(){
    if(!$("wc-place"))return;
    const ssh=isSsh();
    $("wc-place").innerHTML=`${ssh?`<div class="cp-host">
       <label class="rs-field"><span>SSH · ${L("选择目标","Destination")}</span><select id="wc-server"><option value="">${L("选择已配置的服务器","Choose a saved server")}</option>${profiles().map(p=>`<option value="${esc(p.id)}">${esc(p.name)} · ${esc(p.ssh_alias||p.host)}</option>`).join("")}</select></label>
       <label class="rs-field"><span>Rscript</span><select id="wc-environment"><option value="path">PATH</option><option value="conda">${L("配置中的 R 环境","Profile R environment")} · Conda</option></select></label>
       ${action("configure",L("管理服务器","Manage servers"))}</div>
       <small>${L("检查只在服务器上读取环境信息，不发送样本、基因或矩阵。需 Linux、Python 3.10+ 和已验证主机密钥的 SSH 连接。","The environment check sends no sample IDs, genes or matrix. Requires Linux, Python 3.10+ and SSH with a verified host key.")}</small>`:""}
       <div class="cp-bar">${action("inspect",ssh?L("检查 SSH 环境与用量","Check SSH and resources"):L("检查环境与用量","Check environment and resources"))}
       <span>${L("先在本机核对输入，再读取所选环境。","Validate inputs locally before checking the selected host.")}</span></div>
       <div id="wc-review">${review?preflightPanel(review):""}</div>`;
    if(ssh){
      if(!profiles().some(p=>p.id===server))server="";
      $("wc-server").value=server;$("wc-environment").value=environment;
      $("wc-server").onchange=e=>{server=e.target.value;invalidate();};
      $("wc-environment").onchange=e=>{environment=e.target.value;invalidate();};
      $("wc-configure").onclick=()=>switchView("servers");
    }
    $("wc-inspect").onclick=()=>bridge.withLock(async message=>{
      if(ssh&&!server)throw Error(L("请先选择服务器","Choose a server first"));
      invalidate();const stamp=revision;
      message(L("正在核对输入、R 依赖与当前资源…","Checking input, R packages and resources…"));
      const r=await post("plan",request());
      if(stamp===revision){review=r;checkedAt=Date.now();draw();}
      message("");
    });
    if($("wc-ack"))$("wc-ack").onchange=syncRun;
    syncRun();
  }

  async function beforeLocalFit(){
    if(isSsh())return false;
    // A changed form invalidates the plan. Refresh stale readings before starting R.
    if(!review||review.location!==bridge.form().engine||Date.now()-checkedAt>120000){
      const stamp=revision;
      const r=await post("plan",request());
      if(stamp!==revision)return false;
      review=r;checkedAt=Date.now();draw();
    }
    const b=review.budget;
    if(b.errors.length)throw Error(b.errors.map(reason).join(" · "));
    if(!b.warnings.length)return true;
    $("wc-review")?.scrollIntoView({block:"nearest"});
    const h=review.host;
    return confirm(b.warnings.map(reason).join(" · ")+"\n"+
      L("内存规划 / 可用 ","RAM plan / available ")+fmt(b.ram_plan)+" / "+fmt(h.available)+"\n"+
      L("磁盘规划 / 可用 ","Disk plan / available ")+fmt(b.disk_plan)+" / "+fmt(h.disk)+"\n"+
      L("这是规划估算。可取消并选择服务器。仍按当前参数建网？",
        "These are planning estimates. Cancel to choose a server. Fit with the current settings?"));
  }
  function label(s){
    return ({running:L("运行中","Running"),completed:L("可取回","Completed"),failed:L("失败","Failed"),
      staging:L("准备中","Staging"),cancelling:L("正在取消","Cancelling"),cancelled:L("已取消","Cancelled"),
      unknown:L("状态待核实","Unknown")})[s]||s;
  }
  function drawHistory(){
    if(!$("wc-history"))return;
    const row=r=>{
      const active=["running","unknown","staging","cancelling"].includes(r.state);
      const key=esc(r.id);
      const operation=(op,name)=>`<button type="button" class="btn secondary small" data-rid="${key}" data-rop="${op}">${name}</button>`;
      return `<li><div><strong>${esc(r.server)} · ${esc(r.target)} · ${r.genes.toLocaleString()} × ${r.samples}</strong>
        <span>${r.synthetic?L("合成示例 · ","Synthetic · "):""}${esc(r.cached?L("已缓存","Cached"):label(r.state))} · ${new Date(r.created*1000).toLocaleString()} · ${r.elapsed} s</span>
        <small>${esc(r.folder)}</small>${r.error?`<small class="rs-error">${esc(reason(r.error))}</small>`:""}
        ${r.state==="unknown"?`<small>${L("未能确认运行状态。请联网后查询，避免重复提交。","Outcome unknown. Recheck the original job before resubmitting.")}</small>`:""}</div>
        <div>${active?operation("refresh",L("查询","Refresh")):""}
        ${active&&r.state!=="cancelling"?operation("cancel",L("停止","Stop")):""}
        ${r.state==="completed"?operation("open",r.cached?L("打开","Open"):L("取回并打开","Fetch and open")):""}</div></li>`;
    };
    const container=$("wc-history");
    container.innerHTML=records.length?`<details class="cp-list" ${expanded?"open":""}><summary>${L("SSH 建网记录","SSH fits")} · ${records.length}</summary>
      <small>${L("记录保存在本机。查询、停止或首次取回时才连接服务器。","Local receipts. Only refresh, stop and first retrieval use SSH.")}</small>
      <ul>${records.map(row).join("")}</ul></details>`:"";
    if(records.length)container.firstElementChild.ontoggle=e=>{if(e.target.isConnected)expanded=e.target.open;};
    container.querySelectorAll("[data-rop]").forEach(el=>el.onclick=()=>operate(el.dataset.rid,el.dataset.rop));
  }
  async function history(){
    const step=++tick;
    try{
      const list=await api(base+"history");
      if(step===tick){records=list;drawHistory();}
    }catch(e){if(step===tick&&$("wc-history"))$("wc-history").textContent=e.message;}
  }
  function operate(id,op){
    if(op==="cancel"&&!confirm(L("停止这个远程建网任务？","Request cancellation of this remote fit?")))return;
    if(op==="open"&&!bridge.replace())return;
    bridge.withLock(async message=>{
      message(op==="open"?L("正在取回并校验输出…","Retrieving and verifying results…"):L("正在查询任务…","Checking the job…"));
      const reply=await post("ssh/"+encodeURIComponent(id)+"/"+op);
      if(op==="open"){invalidate();bridge.restored(reply);}
      message(op==="open"?L("已打开远端结果","Remote results opened"):label(reply.state));
      await history();
    });
  }
  function send(){
    if(!isSsh()||!review?.ticket||!$("wc-ack")?.checked)return;
    const payload={...request(),ticket:review.ticket,acknowledged:true};
    invalidate();
    bridge.withLock(async message=>{
      message(L("正在上传到已确认的计算节点…","Transferring to the confirmed node…"));
      expanded=true;
      try{
        const r=await post("ssh/start",payload);
        message(label(r.state)+" · "+L("从 SSH 建网记录查询进度与取回结果。","Use SSH fits to check progress and fetch results."));
      }finally{await history();}
      $("wc-history")?.scrollIntoView({block:"nearest"});
    });
  }
  function mount(adapter){
    bridge=adapter;
    draw();drawHistory();history();
    $("wc-restore").onchange=e=>{
      const file=e.target.files[0];e.target.value="";
      restore(file);
    };
  }
  async function restore(file){
    if(file&&bridge.replace())await bridge.withLock(async message=>{
        if(file.size>64*1024**2)throw Error("Maximum 64 MiB");
        message(L("正在本机校验建网包，不执行包内脚本…","Checking the archive locally without executing its scripts…"));
        const reply=await api(base+"restore",{method:"POST",headers:{"Content-Type":"application/zip"},body:file});
        invalidate();bridge.restored(reply);message(L("已从完整结果包恢复","Restored from results ZIP"));
      });
  }
  return {mount,draw,invalidate,send,history,restore,beforeLocalFit};
})();
