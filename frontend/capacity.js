/* Compare available resources, not benchmark scores. SSH is opt-in for each comparison.
   The user's estimates stay here. No file paths, model inputs or IDs are sent to a host. */
window.Capacity=(()=>{
  "use strict";
  const L=(zh,en)=>state.lang==="zh"?zh:en;
  const GiB=1024**3;
  const drafts=new Map();
  const labels=()=>[L("峰值内存","Peak RAM"),L("工作盘需求","Job disk"),L("线程数","Threads")];
  const axes=["ram","disk","threads"];
  const budget=key=>{
    if(!drafts.has(key))drafts.set(key,{ram:"",disk:"",threads:"",open:false});
    return drafts.get(key);
  };
  const available=h=>[h.available!=null?h.available/GiB:null,h.disk!=null?h.disk/GiB:null,
       h.cpus?Math.min(h.cpus,h.limit||h.cpus):null];
  const fmt=(n,i)=>n==null?"—":i===2?n.toString():(n&&n<.1?"< 0.1":(Math.floor(n*10)/10).toLocaleString())+" GiB";
  const resources=(h)=>L("可用内存 ","Available RAM ")+(h.approximate?"≈ ":"")+fmt(available(h)[0],0)+" / "+fmt(h.total? h.total/GiB:null,0)+
     L(" · 工作盘可用 "," · Free disk ")+fmt(available(h)[1],1)+" · "+(h.cpus||"—")+" CPU";
  function score(key,h){
    const need=budget(key);
    const required=axes.map(a=>Number(need[a]));
    const room=available(h);
    const scores=required.map((n,i)=>{
      if(!Number.isFinite(n)||n<=0||i===2&&!Number.isInteger(n)||room[i]==null)return "unknown";
      if(i===2)return n>room[i]?"short":"ok";
      return n>=room[i]?"short":n>room[i]*(i===0 ? .75 : .85)?"tight":"ok";
    });
    const items=(code)=>scores.map((s,i)=>s===code?labels()[i]:"").filter(Boolean).join(" / ");
    const short=items("short"),tight=items("tight");
    const kind=h.writable===false||short?"short":tight?"tight":
      scores.slice(0,2).includes("unknown")||h.writable==null||need.threads!==""&&scores[2]==="unknown"?"unknown":"ok";
    const msg=h.writable===false?L("工作目录不可写","Workspace is read-only"):
      short?short+L(" 超出当前余量"," exceeds available capacity"):
      tight?tight+L(" 余量偏紧"," has little headroom"):
      kind==="ok"?L("按所填需求，当前有余量","Headroom at the given estimates"):
      L("缺少需求或读数，暂不判断","Missing estimates or capacity");
    return {scores,room,required,kind,msg};
  }
  function page(key){
    // These are routes, not estimates. No automatic transfer or choice of model.
    return ({
      assembly:[L("基因组组装与注释","Assembly and annotation"),L("外部计算","External"),
        L("在外部运行组装、Hi-C 和基因预测。带回 FASTA 或 .fai 与 BUSCO 等评估表，在本机比较连续性与完整度。","Run assembly, Hi-C and gene prediction externally. Bring FASTA or .fai and QC summaries back for comparison."),"assembly"],
      pan:[L("泛基因组与泛家族","Pangenomes and pan-families"),L("外部计算","External"),
        L("同源聚类在外部完成。把拷贝数表带回本机，先核对未知值与外类群，再按家族汇总。","Run clustering externally. Bring back a copy table and review missing calls and outgroups before family aggregation."),"pan"],
      rnaseq:[L("转录组 · 双组比较","RNA-seq · two groups"),L("本机或 SSH","Local / SSH"),
        L("大批 FASTQ 建议优先核对服务器。两种位置的定量与差异分析方法不同，切换后请复查样本表、路径和方法。","Check a server for large FASTQ batches. Review paths, design, quantification and DE methods when switching locations."),"rnaseq"],
      rna:[L("转录组 · 多处理","RNA-seq · multi-treatment"),L("本机汇总","Local"),
        L("本机分析已获得的计数表。需先从 FASTQ 定量时，按对应方案在服务器完成并核验样本。","This workspace uses an existing count table. If quantification is needed first, run it separately and verify the samples."),"rna"],
      network:[L("WGCNA 共表达","WGCNA"),L("本机、WSL 或 SSH","Local / WSL / SSH"),
        L("已有表达表时，请到建网页检查环境与用量。程序按矩阵大小和实际参数估算 TOM 内存，核对 R 包后再由你决定是否运行。","With a matrix, use the fit preflight. It estimates TOM memory from dimensions and settings and checks R packages before you decide."),"network"],
      genefamily:[L("基因家族鉴定","Gene-family discovery"),L("本机或 SSH","Local / SSH"),
        L("先用少量参考确认输入格式。批量时考虑服务器，注意本机和远程支持的树方法不同。","Check a small reference first. Consider a server for larger jobs. Tree methods vary with execution mode."),"genefamily"],
      evolution:[L("比较进化","Comparative evolution"),L("按步骤选择","Per step"),
        L("先确认当前步骤所需工具和外类群。耗时计算可在进化工作台核对 SSH 环境，结果按物种映射回看。","Check outgroups and prerequisites for the specific step. Review SSH tools in the evolution workspace, then inspect results by species."),"evolution"],
      local:[L("绘图、证据与报告","Charts, evidence & reports"),L("本机","Local"),
        L("从结果表或项目包开始即可。大规模原始运算先在分析环境完成，绘图、组图和讲解都在本机进行。","Start with a result table or project. Compute upstream in an analysis environment. Charting, composition and narration stay local."),"studio"]
    })[key];
  }
  const options=["assembly","pan","rnaseq","rna","network","genefamily","evolution","local"];
  const mapped=k=>({panfamily:"pan",family:"genefamily",studio:"local",story:"local",evidence:"local"})[k]||k;
  function current(){
    const v=document.querySelector(".view.active")?.id.slice(5);
    const k=mapped(v==="research"?Research.kind:v);
    return options.includes(k)?k:"assembly";
  }
  const marker={ok:"✓",unknown:"·",tight:"!",short:"!"};
  function card(h,result){
    if(!h)return "";
    const {scores:s,required,room,msg,kind}=result;
    return `<div class="hp-marks">${s.map((r,i)=>{
      const fraction=r==="unknown"?0:room[i]?Math.min(1,required[i]/room[i]):1;
      return `<div data-grade="${r}"><div>${[L("可用内存","Available RAM"),L("可用磁盘","Free disk"),L("线程上限","Thread ceiling")][i]}
       <b>${fmt(room[i],i)}${i===0&&h.approximate?" ≈":""}</b></div>
       <div class="hp-bar"><i style="width:${fraction*100}%"></i></div></div>`;}).join("")}</div>
       <div class="hp-verdict" data-grade="${kind}"><b>${marker[kind]}</b>${esc(msg)}</div>
       <small>${esc(h.time)} · ${fmt(h.total?h.total/GiB:null,0)} ${L("总内存","total RAM")}
       ${h.approximate?" · "+L("内存为近似读数","RAM is approximate"):""}</small>`;
  }
  function show(){
    let key=current(),desktop=null,node=null,busy=false;
    const input=(t,i)=>`<label>${t} ${i!==2?" · GiB":""}
      <input type="number" id="hp-${axes[i]}" min="${i===2?1:0}" step="${i===2?1:"any"}" placeholder="—"></label>`;
    const d=Workspace.dialog("hp",L("运行位置与算力","Where to run"),`
      <div class="hp-draft"><label>${L("研究任务","Task")}
      <select id="hp-task">${options.map(k=>`<option value="${k}">${page(k)[0]}</option>`).join("")}</select></label>
      ${labels().map(input).join("")}</div>
      <div class="hp-guide"></div>
      <div class="hp-cards">
        <section><header><strong>${L("本机","This computer")}</strong><button id="hp-refresh">${L("刷新","Refresh")}</button></header>
        <div class="hp-pick hp-local">${L("当前工作目录 · 进程可见资源","Workspace · process-visible resources")}</div>
        <div id="hp-this"></div></section>
        <section><header><strong>SSH</strong><button data-go="servers">${L("管理服务器","Manage servers")}</button></header>
          <div class="hp-pick"><select id="hp-node" aria-label="SSH"><option value="">${L("选择已有服务器","Choose a server")}</option>
            ${(state.profiles||[]).map(p=>`<option value="${esc(p.id)}">${esc(p.name)} · ${esc(p.ssh_alias||p.host)}</option>`).join("")}</select>
            <button id="hp-read" disabled>${L("检查","Check")}</button></div>
          <div id="hp-there"></div></section>
      </div>
      <div id="hp-next" role="status"></div>
      <details><summary>${L("如何解读这些读数","How to read the estimates")}</summary>
       <p>${L("按试运行或工具文档填峰值。线条显示需求占当前可用量的比例，内存超过 75% 或磁盘超过 85% 会提示偏紧。线程数可留空。","Use pilot or tool estimates. Bars show demand as a fraction of free resources. We flag RAM over 75% or disk over 85%. Threads are optional.")}</p>
       <p>${L("仅查看当前进程可见的资源。工作盘取 PhytoFlow 工作目录所在卷或最近的已有父目录。临时盘、集群配额、排队和其他用户的负载可能不同。未检查软件依赖。","This is a snapshot. Disk is measured at the workspace or an existing parent. Scratch space, quotas, scheduler limits and other users can differ. Tool dependencies are not checked here.")}</p>
      </details><footer></footer>`);
    const guide=d.querySelector(".hp-guide"),footer=d.querySelector("footer");
    const profiles=()=>$("hp-node").value;
    const clock=()=>new Date().toLocaleTimeString(state.lang==="zh"?"zh-CN":"en-US",{hour:"2-digit",minute:"2-digit",second:"2-digit"});
    const placeholder=txt=>`<p class="hp-wait">${esc(txt)}</p>`;
    function draw(){
      if(!d.isConnected)return;
      const a=desktop&&score(key,desktop),b=node&&score(key,node);
      if(a)$("hp-this").innerHTML=card(desktop,a);
      if(b)$("hp-there").innerHTML=card(node,b);
      const fit=key==="network", external=["assembly","pan"].includes(key), works=["rnaseq","genefamily"].includes(key);
      const pressure=x=>x&&["short","tight"].includes(x.kind);
      const ok=x=>x?.kind==="ok";
      let advice=fit?L("拟合前以建网页对实际矩阵的检查为准。","Use the fit-specific preflight before starting."):
        external?L("在外部完成上游计算，本机查看结果。","Compute upstream externally and inspect results here."):
        L("填写两项峰值后可比较位置。","Enter both estimates to compare hosts.");
      if(ok(a))advice=L("本机当前有余量，请再核对工具和实际工作盘。","Local headroom is available. Check tools and the actual job disk.");
      if(pressure(a))advice=L("本机余量紧张。先释放资源，或检查服务器。","Local headroom is limited. Free resources or check a server.");
      if(ok(b)&&pressure(a))advice=L("服务器当前余量更合适，请确认调度配额与所需环境。","The server has better headroom. Confirm scheduler quotas and tools.");
      if(pressure(a)&&pressure(b))advice=L("两端余量均偏紧，建议调整时段或申请更多资源。","Headroom is limited on both hosts. Wait or request more capacity.");
      $("hp-next").textContent=advice;
      const [,mode,txt,go]=page(key);
      guide.innerHTML=`<b>${mode}</b><span>${txt}</span>`;
      const canApply=works&&ok(b)&&profiles()&&$("view-"+key)?.classList.contains("active");
      footer.innerHTML=`<small>${canApply?L("切换后请复核方法与路径，上传选项将关闭。","Review methods and paths after switching. Upload will be off."):
        L("检查不会上传输入文件或启动计算。","Checks do not send inputs or start jobs.")}</small>
        ${canApply?`<button id="hp-use" class="hp-go">${L("选择此 SSH 节点","Select this SSH profile")}</button>`:
        `<button class="hp-go" data-go="${go}">${L("打开","Open")} · ${Workspace.label(go)} →</button>`}`;
      if(canApply)$("hp-use").onclick=()=>{
        const prefix=key==="rnaseq"?"inp":"gf";
        const host=$(prefix+"-server-profile");
        if(![...host.options].some(o=>o.value===profiles()))return;
        $(prefix+"-upload-local").checked=false;
        host.value=profiles();
        const mode=$(prefix+"-exec-mode");mode.value="remote_ssh";
        mode.dispatchEvent(new Event("change",{bubbles:true}));d.close();host.focus();
      };
    }
    function change(){
      const draft=budget(key);
      for(const a of axes){
        const el=$("hp-"+a);
        el.value=draft[a];
        el.oninput=()=>{
          draft[a]=el.value;
          draw();
          if(window.Research&&key===mapped(Research.kind)){
            if($("rs-"+a))$("rs-"+a).value=draft[a];
            Research.updateCapacity?.();
          }
        };
      }
      draw();
    }
    function idle(){
      node=null;
      $("hp-there").innerHTML=placeholder(L("只在点击检查后读取所选服务器的内存、磁盘和 CPU 信息。需要 SSH 与 Python 3.10+。","Check explicitly to read available RAM, disk and CPU over SSH. Requires Python 3.10+ on the server."));
      $("hp-read").disabled=!profiles()||busy;
      draw();
    }
    $("hp-node").onchange=idle;
    $("hp-read").onclick=async()=>{
      const id=profiles();if(!id||busy)return;
      busy=true;node=null;
      $("hp-node").disabled=$("hp-read").disabled=true;
      $("hp-there").innerHTML=placeholder(L("正在检查 SSH 节点…","Checking server…"));draw();
      try{
        const host=await api("/api/research-transfer/capacity",{method:"POST",body:JSON.stringify({profile_id:id})});
        if(!d.isConnected)return;
        node={...host,time:clock()};draw();
      }catch(e){if(d.isConnected)$("hp-there").innerHTML=placeholder(e.message);}
      finally{busy=false;if(d.isConnected)$("hp-node").disabled=$("hp-read").disabled=false;}
    };
    $("hp-refresh").onclick=async()=>{
      desktop=null;$("hp-refresh").disabled=true;
      $("hp-this").innerHTML=placeholder(L("正在检查本机…","Checking local workspace…"));draw();
      try{
        const host=await api("/api/research/resources");
        if(!d.isConnected)return;
        desktop={...host,time:clock()};draw();
      }catch(e){if(d.isConnected)$("hp-this").innerHTML=placeholder(e.message);}
      finally{if(d.isConnected)$("hp-refresh").disabled=false;}
    };
    $("hp-task").value=key;
    $("hp-task").onchange=e=>{key=e.target.value;change();};
    change();idle();$("hp-refresh").click();
  }
  $("pf-capacity").onclick=show;
  return {show,resources,score:(key,host)=>score(mapped(key),host),draft:key=>budget(mapped(key))};
})();
