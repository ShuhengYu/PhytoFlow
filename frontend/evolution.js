/* Genome evolution · same branch and block identities across all views. */
(() => {
  "use strict";
  const root=$("view-evolution");
  const L=(zh,en)=>state.lang==="en"?en:zh;
  const post=(path,data={})=>api("/api/evolution/"+path,{method:"POST",body:JSON.stringify(data)});
  const upload=(path,file)=>api("/api/evolution/"+path,{method:"POST",headers:{"Content-Type":"application/octet-stream"},body:file});
  const stateE={result:null,project:null,sources:new Map(),processing:false,focus:null,zoom:1,wide:false,job:null,history:[],future:[]};
  const E=stateE;
  const S=()=>E.result.summary, V=()=>S().view, active=()=>S().series.find(x=>x.name===V().comparison);
  const number=n=>n==null?"—":Number(n).toLocaleString("en-US");
  const val=n=>n==null?"—":Number(n.toPrecision(4)).toString();
  const attr=t=>esc(t);
  const icons={
    ancestry:'M3 4h18M5 4v5m7-5v5m7-5v5M3 10h4v10H3zM10 10h4v6h-4zM17 10h4v9h-4zM3 14h4m10 1h4',
    atlas:'M3 12h5M8 6v12h5M8 6h5M13 3v6m0-6h8m-8 6h8m-8 6v6m0-6h8m-8 6h8',
    families:'M7 20V4m-4 4 4-4 4 4M17 4v16m-4-4 4 4 4-4',
    refit:'M3 4h9v4H3zM14 4h7v4h-7zM3 11h4v4H3zM9 11h12v4H9zM3 19h18',
    locations:'M2 12h20M5 12V4h3v8M11 12v7h3v-7M17 12V7h3v5',
    topology:'M2 4v16h8M2 12h4V4h4M6 9h4M22 20V4h-8M22 12h-4v8h-4M18 15h-4',
    concordance:'M3 4h18v4H3zM3 11h18v4H3zM3 18h18M13 4v4M16 4v4M8 11v4M11 11v4M16 11v4M5 20v1m4-1v1m4-1v1m4-1v1',
    copies:'M3 4h4v4H3zM10 4h4v4h-4zM17 4h4v4h-4zM3 11h4v4H3zM10 11h4v4h-4zM17 11h4v4h-4zM3 19h4m3 0h4m3 0h4',
    karyotype:'M3 5h18M3 12h18M3 19h18M8 3v4M14 10v4M18 17v4',
    ks:'M3 19h18M3 16c5 0 3-12 8-12s1 12 10 12',
    dots:'M3 3v18h18M7 16h1m3-4h1m3-4h1m-1 9h1M8 8h1m10-4h1',
    circle:'M21 12a9 9 0 1 1-18 0 9 9 0 1 1 18 0M12 3q2 9 9 9M3 12q8-1 9 9M4 8q8 8 16 8',
    chromosomes:'M5 4v7m0 4v3m7-15v4m0 4v10m7-16v9m0 4v1',
    locus:'M3 5h18M3 19h18M6 3v4m6-4v4m6-4v4M5 17v4m8-4v4m6-4v4M6 7l-1 10m7-10 7 10m-1-10-5 10',
    retention:'M6 12a2 2 0 1 1-4 0 2 2 0 1 1 4 0Zm12-7a2 2 0 1 1-4 0 2 2 0 1 1 4 0Zm0 14a2 2 0 1 1-4 0 2 2 0 1 1 4 0ZM6 11l8-5m-8 7 8 5m4-12c5 2 5 10 0 12',
    rates:'M4 6h9m-4-3v6m2 9h10m-5-3v6M9 9l7 6',
    depth:'m3 7 9-4 9 4-9 4-9-4m0 5 9 4 9-4m-18 5 9 4 9-4',
    projection:'M3 4h7v6H3zM14 4h7v6h-7zM3 15h11v5H3zM18 15h3v5h-3zM6 10l4 5m7-5-5 5',
    outgroups:'M4 3v18m0-15h5v4H4m0 4h12v4H4m9-12h7m0 0v4m0 4v4',
    chains:'M2 8h4l2-5 4 9 3-6 3 2h4M2 17h3l2-4 3 7 4-5 2 3h6',
    ages:'M4 4v16m16-16v16M4 8h16M4 16h16M9 5v6m6 2v6',
    paralogs:'M3 4h6v6H3zM15 14h6v6h-6zM3 17h6M15 7h6M9 7l6 10',
    copytree:'M2 12h3m0-8v16M5 4h4m-4 16h4M22 12h-3m0-8v16m0-16h-4m4 16h-4M8 8l8 8M8 16l8-8',
    contrast:'M3 6h4m-4 6h4m-4 6h4M10 6h11m-11 6h8m-8 6h5M14 3v6m3 0v6m-5 0v6',
    add:'M12 5v14M5 12h14', open:'M3 19V5h7l2 3h9v3M3 19l3-8h16l-3 8H3',
    export:'M12 3v12m-5-5 5 5 5-5M4 16v4h16v-4',run:'M6 4v16l14-8L6 4',
    minus:'M5 12h14',wide:'M3 9V3h6M15 3h6v6M3 15v6h6M15 21h6v-6',
    fit:'M3 4h18v16H3zM7 13l3 3 6-8',
    settings:'M3 6h6M14 6h7M3 17h10M18 17h3M9 3v6m9 5v6',
    filter:'M3 4h18l-7 8v6l-4 2v-8z',
    undo:'M9 5 4 10l5 5M5 10h10a5 5 0 0 1 0 10h-4',
    redo:'M15 5l5 5-5 5m4-5H9a5 5 0 0 0 0 10h4',
    close:'M5 5l14 14M5 19 19 5',info:'M12 11v6m0-10v.2M21 12a9 9 0 1 1-18 0 9 9 0 1 1 18 0',
    next:'m9 5 7 7-7 7',edit:'m4 16 12-12 4 4L8 20H4v-4m10-10 4 4',
  };
  const icon=k=>`<svg class="ex-i" aria-hidden="true" viewBox="0 0 24 24"><path d="${icons[k]||icons.info}"/></svg>`;
  const btn=(action,title="",symbol="",style="",attrs="")=>`<button type="button" data-ex="${action}" class="ex-btn ${style}" ${attrs}>${symbol?icon(symbol):""}${esc(title)}</button>`;
  const ib=(key,title,iconKey=key,extra="")=>btn(key,"",iconKey,"ex-icon",`title="${attr(title)}" aria-label="${attr(title)}" ${extra}`);
  const tag=(label,kind="")=>`<span class="ex-tag ${kind}">${esc(label)}</span>`;
  const options=(items,selected)=>items.map(item=>{
    const [key,name]=Array.isArray(item)?item:[item,item];
    return `<option value="${attr(key)}" ${key===selected?"selected":""}>${esc(name)}</option>`;
  }).join("");
  const field=(title,html)=>`<label class="ex-field"><span>${esc(title)}</span>${html}</label>`;
  const select=(id,opts,selected,title)=>`<select id="${id}" aria-label="${attr(title)}">${options(opts,selected)}</select>`;
  const input=(id,value="",type="text",attrs="")=>`<input id="${id}" type="${type}" value="${attr(value)}" ${attrs}>`;
  const names=()=>({atlas:L("综合树","Atlas"),families:L("扩张收缩","Families"),karyotype:L("核型树","Tree + karyotypes"),contrast:L("分支对照","Contrasts"),rates:L("速率校正","Relative rates"),
    topology:L("双树对照","Tree comparison"),
    ages:L("年代对照","Dating sensitivity"),
    refit:L("家族重拟合","CAFE5 refit"),
    ancestry:L("祖先核型","Ancestral order"),
    locations:L("家族定位","Family locations"),
    paralogs:L("家族锚点","Within-family pairs"),
    copytree:L("拷贝树","Gene copies"),
    retention:L("锚点回查","Anchor links"),
    concordance:L("基因树一致性","Gene concordance"),
    copies:L("家族拷贝","Copy numbers"),ks:L("Ks 峰","Ks modes"),dots:L("点图","Dots"),circle:L("圈图","Circos"),chromosomes:L("核型","Karyotype"),locus:L("局部共线","Local synteny"),
    depth:L("参考深度","Depth"),projection:L("参考投影","Painting"),outgroups:L("外群对照","Outgroups"),chains:L("双链诊断","Chains")});
  function viewGroups(){
    return [
      [L("物种与定年","Phylogeny"),["atlas","karyotype","topology","concordance","chains","ages"]],
      [L("家族与分支","Families"),["families","refit","copies","locations","paralogs","copytree"]],
      [L("加倍与对照","Duplication"),["ks","retention","contrast","rates","outgroups","depth","projection"]],
      [L("基因组结构","Structure"),["dots","circle","locus","chromosomes","ancestry"]]
    ];
  }
  function figureMenus(s,v){
    const groups=viewGroups();
    const available=groups.map(([label,list])=>[label,list.filter(k=>s.charts.includes(k))]).filter(g=>g[1].length);
    const compact=s.charts.length<=7;
    if(compact)return `<div class="ex-tabs" role="group" aria-label="${L("切换图形","Choose figure")}">${available.flatMap(a=>a[1]).map(button).join("")}</div>`;
    const mobile=`<label class="ex-menu-compact"><span>${L("切换视图","Figure")} · ${s.charts.length}</span>
      <select id="ex-menu-compact">${available.map(([label,list])=>
        `<optgroup label="${esc(label)}">${options(list.map(k=>[k,names()[k]]),v.chart)}</optgroup>`).join("")}</select></label>`;
    const rows=s.atlas?groups:available;
    const requirements=s.atlas?guideIndex():null;
    return `<div class="ex-map">${mobile}${rows.map(([label,list])=>
      `<div class="ex-menu" role="group" aria-label="${label}"><span>${label}</span><div class="ex-tabs">${list.map(button).join("")}</div></div>`).join("")}</div>`;
    function button(k){
      if(!s.charts.includes(k)){
        const why=L("查看所需输入","Check inputs")+" · "+requirements.get(k).input;
        return btn("view-info",names()[k],k,"ex-needs",`data-key="${k}" title="${attr(why)}" aria-label="${attr(names()[k]+" · "+why)}"`);
      }
      return btn("chart",names()[k],k,v.chart===k?"is-on":"",`data-chart="${k}" aria-pressed="${v.chart===k}"`);
    }
  }
  const isTree=()=>["atlas","families","karyotype"].includes(V().chart);
  const isBlock=()=>["dots","circle"].includes(V().chart);
  const muted=t=>`<p class="ex-hint">${esc(t)}</p>`;
  const notice=t=>`<p class="ex-callout">${esc(t)}</p>`;
  const subhead=(title,action="")=>`<div class="ex-line"><h3>${esc(title)}</h3>${action}</div>`;
  const warnings=()=>({
    location_unmatched:L("部分物种的坐标或基因 ID 不符，已跳过其成员定位。","Some taxa lack consistent coordinates or matching IDs. Those taxa are omitted from the map."),
    clock_b_review:L("时间树 B 的链诊断有异常，须先核对。","Review the chain diagnostics for clock B."),
    clock_b_interval:L("时间树 B 有估计值位于所给区间外。","A clock B estimate lies outside its interval."),
    clock_b_ingroup:L("内群在时间树 B 上不构成单系。","The ingroup is not monophyletic on time tree B."),
    clock_b_events:L("部分事件在时间树 B 上需要重新核对。","Recheck one or more events on time tree B."),
    ks_sampled:L("Ks 仅取预先抽中的整区块。结构与覆盖仍包含所有保留区块。","Ks is sampled by whole blocks. Structural coverage retains all filtered blocks."),
    rate_invalid:L("速率表含负分支或分解不一致的记录，已标记，请复核直系同源峰和外类群。","Flagged negative or inconsistent branches. Check ortholog estimates and outgroups."),
    inferred_extent:L("未提供完整 lens，坐标轴仅覆盖已观测范围。","Extent inferred from observed ranks. Add lens for chromosome lengths."),
    interval_only:L("部分区块只有端点，用虚线代替锚点。","Dashed spans have endpoints only."),
    rounded_tree:L("树枝有微小舍入差异，叶端对齐到现在。","Small tree rounding differences. Tips aligned."),
    age_outside_interval:L("节点均值在区间外，请复核输入。","Node mean outside interval. Review the input."),
    unscaled:L("时间单位未指定，原树单位不等于 Ma。","Time units not specified. No Ma conversion."),
    rooted_topology:L("已按指定外类群生成定根拓扑。未沿用原树枝长、内部标签或支持度。","Rooted on the chosen outgroup split. Original lengths, support and internal labels omitted."),
    comparison_ingroup:L("对照树中的内群不是单系。切到仅看内群可能掩盖这个差异。","The comparison tree lacks a monophyletic ingroup. Pruning can hide this discrepancy."),
    unresolved_edges:L("物种树有多分叉，只统计两端均已解析的内部边。","Some species tree edges lack four resolved groups and are excluded."),
    ks_unestimated:L("部分共线基因对未返回有效 Ks。保留结构坐标，计算时排除缺值。请核对序列与运行日志。","Some collinear pairs lack usable Ks. Coordinates retained, missing values excluded. Check the sequences and logs."),
    self_diagonal:L("自比中存在同位点自身匹配。保留结构坐标，Ks 只从不同位点重算，无法重算时记为缺失。","Identical self positions retained structurally. Ks summaries exclude them and are missing if no other measurements are available."),
    outgroup_unspecified:L("尚未标记外类群，保留输入树根。","No outgroup assigned. Input root preserved."),
    hidden_events:L("内群视图隐藏部分分支和事件，未合并计数。","Hidden branches and events are not merged."),
    partial_counts:L("未覆盖的分支显示为缺失，不记为零。","Unmatched branches are blank, not zero."),
    cafe_unchecked:L("CAFE5 只核对了分支身份，未提供可核验的配套树长。","Branch identity only. Matched CAFE5 fitted branch lengths unavailable."),
    cafe_rescaled:L("CAFE5 相对枝长吻合，但时间尺度有差异。请核实 λ 的时间单位。","CAFE5 relative lengths agree at a different time scale. Check lambda units."),
    cafe_boundary:L("CAFE5 的 λ 接近上界，请检查矩阵和模型。","CAFE5 lambda near its upper bound. Review counts and model fit."),
    refit_boundary:L("B 的 λ 接近上界，需检查拟合质量。","Fit B lambda near its upper bound. Check convergence."),
    refit_source:L("未能对照两个原始家族表摘要。请核对 A、B 使用的家族定义相同。","Original table hashes unavailable. Confirm that A and B used the same family definitions."),
    refit_rescaled:L("B 相对枝长吻合，绝对时间单位有差异。请核对 λ 的单位。","Fit B has a different time scale. Check lambda units."),
    cafe_p_zero:L("CAFE5 有报告为零的家族 P 值。检查模拟精度和复跑稳定性，不能按精确零解释。","Some family P values are reported as zero. Check simulation resolution and repeatability."),
    cafe_zeroes:L("已用逐家族变化表核验汇总表中省略的零变化分支。","Omitted zero-change branches verified from the full family change table."),
    mcmc_review:L("定年链的诊断有异常，请检查 R̂、ESS 和轨迹后再解释年代。","Dating diagnostics flagged. Inspect R-hat, ESS and traces before interpreting dates."),
    prior_review:L("先验链有诊断异常。请在双链诊断中核查。","Prior-only chains need review. Inspect the traces."),
    prior_omitted:L("未载入先验对照，原始采样见任务包。","Prior draws were not attached. Check the job archive."),
    traces_omitted:L("未附双链原始样本。请在任务包中核对采样轨迹与有效样本量。","Original chains not attached. Review trajectories and effective sample sizes in the job folder."),
    yn00_cap:L("Ks 表有 YN00 = 99 的记录，可能达到估计上限。原值已保留，请核对比对与换列结果。","The input contains YN00 = 99, a possible distance ceiling. Raw values are retained. Check alignments and compare estimators."),
    mixed_methods:L("各比较的 Ks 来源列不同，请确认可比性。","Different Ks estimators or sources. Check comparability."),
    mixed_units:L("单独 Ks 表与区块的统计单位不同。","Pair and block counts have different units."),
    empty_evidence:L("有事件在当前筛选下没有匹配观测，请复核。","An event has no matching observations at these settings."),
    unreported_p:L("缺少区块 P 值时，不能通过 P 值筛选。","Unreported block P-values excluded by the active filter."),
    mirror_p:L("镜像区块的 P 值不同。筛选要求各方向均通过，原值见项目中的 reciprocals.tsv。","Reciprocal P-values differ. All directions must pass the filter. See reciprocals.tsv in the project."),
    reference_conflict:L("参考长度冲突，请核对基因组版本和 lens。","Check reference lengths and genome versions."),
    shared_reference:L("有比较缺少 lens，沿用了同参考其他比较的长度。请核对组装和注释版本。","Some runs borrow a reference lens from another comparison. Check assembly and annotation versions."),
    dense_tracks:L("染色体较多，可放大图形或导出 SVG。","Many chromosomes. Use zoom or SVG export."),
  });
  function message(msg="",error=false) {
    const host=$("ex-dialog")?.open?$("ex-dialog-notice"):$("ex-message");
    if(!host) return;
    host.hidden=!msg;
    host.textContent=msg;
    host.classList.toggle("is-error",error);
  }
  function readDetail(r){
    if(!r?.stage)return "";
    if(r.stopping)return L("已请求取消，将在当前步骤结束后停止。","Stopping at the next checkpoint.");
    const titles={
      queued:L("等待前一项操作完成","Waiting for the previous operation"),
      archive:L("检查项目清单","Checking the project manifest"),
      inputs:L("核对输入文件摘要","Checking input digests"),
      metadata:L("核对物种和任务记录","Checking taxa and run records"),
      trees:L("读取树与校准","Reading trees and calibrations"),
      clock_b:L("核对对照定年","Checking alternative dating"),
      posterior:L("诊断后验链","Checking posterior chains"),
      prior:L("诊断先验链","Checking prior chains"),
      families:L("核对分支计数","Checking family changes"),
      pairs:L("读取比较","Reading comparison"),
      copies:L("核对家族成员","Checking family membership"),
      copy_trees:L("匹配多拷贝树叶与成员","Mapping copies to tree tips"),
      refit:L("核对家族重拟合","Checking the second family model"),
      locations:L("建立物种坐标索引","Indexing species coordinates"),
      rates:L("核对速率与局部外群","Checking rates and local outgroups"),
      derive:L("重算统计与筛选结果","Recomputing statistics"),
      draw:L("生成图形与详情","Drawing figure and details"),
      commit:L("准备显示结果","Preparing the display"),
    };
    return (titles[r.stage]||"")+(r.total?"　"+r.current+" / "+r.total:"");
  }
  // Short reads make no extra requests. A stop never terminates an external job.
  async function tracked(path,data={},send=post){
    if(!window.crypto?.getRandomValues)return send(path,data);
    const id=Array.from(window.crypto.getRandomValues(new Uint8Array(16)),n=>n.toString(16).padStart(2,"0")).join("");
    const task={status:null,stopping:false};
    E.read=task;
    const endpoint="reads/"+id+"/status";
    let polling=false;
    const poll=async()=>{
      if(polling||task.stopping)return;
      polling=true;
      try{
        const r=await post(endpoint);
        if(!task.stopping)task.status=r;
      }catch{/* A progress request must not fail the import. */}
      finally{polling=false}
    };
    task.stop=async()=>{
      if(task.stopping)return;
      task.stopping=true;
      try{
        task.status=await post(endpoint+"?stop=true");
        task.stopping=!!task.status.stopping;
      }catch{task.stopping=false}
    };
    const timer=setInterval(poll,620);
    try{return await send(path+"?read_id="+id,data)}
    finally{clearInterval(timer);if(E.read===task)E.read=null}
  }
  function waitLabel(){
    let box=null,started=performance.now();
    const tick=()=>{
      const elapsed=(performance.now()-started)/1000;
      if(elapsed<.85)return;
      const popup=$("ex-dialog")?.open;
      const host=popup?$("ex-dialog"):root;
      if(!box){
        box=document.createElement("div");
        box.className="ex-wait";
        box.innerHTML=`<div role="status"><strong></strong><small></small></div><span aria-hidden="true"></span><button class="ex-btn" type="button" hidden></button>`;
        box.querySelector("button").onclick=()=>E.read?.stop();
      }
      if(box.parentNode!==host)host.append(box);
      const title=E.waitTitle||L("正在处理","Working");
      if(box.querySelector("strong").textContent!==title)box.querySelector("strong").textContent=title;
      const detail=readDetail(E.read?.status)||E.waitDetail||"";
      if(box.querySelector("small").textContent!==detail)box.querySelector("small").textContent=detail;
      const stop=box.querySelector("button");
      stop.hidden=!E.read?.status?.stage||E.read.status.stage==="commit";
      stop.disabled=!!E.read?.stopping;
      stop.textContent=L("取消读取","Cancel read");
      box.querySelector("span").textContent=Math.round(elapsed)+L(" 秒"," s");
    };
    const timer=setInterval(tick,450);
    return ()=>{clearInterval(timer);box?.remove()};
  }
  async function busy(fn,title="",detail="") {
    if(E.processing) return;
    E.processing=true;
    E.waitTitle=title;
    E.waitDetail=detail;
    const finish=waitLabel();
    root.setAttribute("aria-busy","true");
    message();
    root.querySelectorAll("button").forEach(n=>{if(!n.disabled){n.disabled=true;n.dataset.locked="1"}});
    try{await fn()}catch(err){
      const cancelled=err.message?.includes("Read cancelled. Previous study retained.");
      message(err.message||String(err),!cancelled);
    }
    finally{
      finish();
      root.querySelectorAll("[data-locked]").forEach(n=>{n.disabled=false;delete n.dataset.locked});
      E.processing=false;
      root.setAttribute("aria-busy","false");
    }
  }
  function closeDialog(){
    if($("ex-dialog")?.open)$("ex-dialog").close();
  }
  function dialog(title,body,foot="",size=""){
    const d=$("ex-dialog");
    d.className="ex-dialog "+size;
    d.innerHTML=`<div class="ex-modal-head"><h2 id="ex-dialog-title">${esc(title)}</h2>${ib("close",L("关闭","Close"))}</div>
      <div class="ex-modal-body">${body}</div><div id="ex-dialog-notice" class="ex-message" role="alert" hidden></div>${foot?`<footer>${foot}</footer>`:""}`;
    if(!d.open)d.showModal();
  }
  function mount() {
    root.innerHTML=`<div class="ex-top"><div><h1>${L("比较进化","Comparative evolution")}</h1></div><div class="ex-actions">
      ${btn("catalog",L("全部视图","All views"),"copies","","id=ex-catalog")}
      ${btn("tools",L("运行工具","Run tools"),"run","",`id="ex-tools"`)}
      ${btn("load",L("打开项目","Open project"),"open")}
      ${btn("volumes",L("分卷索引","Volumes"),"copies","ex-volumes")}
      ${btn("new",L("导入数据","Import"),"add","ex-primary")}
      ${btn("help",L("分析向导","Guide"),"info","ex-quiet")}</div></div>
      <div id="ex-formats"></div>
      <input type="file" id="ex-open" accept=".zip,.tsv" hidden>
      <input type="file" id="ex-extend" accept=".zip" hidden>
      <div id="ex-message" class="ex-message" role="alert" hidden></div>
      <div id="ex-task"></div><div id="ex-content"></div>
      <dialog id="ex-dialog" aria-labelledby="ex-dialog-title"></dialog>
      <div id="ex-tip" role="tooltip" hidden></div>`;
    window.InputFormats?.mount($("ex-formats"),"M2");
    $("ex-dialog").addEventListener("cancel",ev=>{if(E.processing)ev.preventDefault()});
    $("ex-open").onchange=()=>{
      const f=$("ex-open").files[0];
      if(!f)return;
      $("ex-open").value="";
      if(/\.tsv$/i.test(f.name))return busy(()=>window.EvolutionVolumes.read([f]));
      busy(async()=>adopt(await tracked("open",f,upload)),L("正在核对并打开项目","Verifying project")+" · "+(f.size/1048576).toFixed(1)+" MiB",
        L("在本机核对文件摘要，重新计算统计并绘图。","Checking file digests and recomputing results on this device."));
    };
    $("ex-extend").onchange=()=>{
      const f=$("ex-extend").files[0];
      if(!f)return;
      $("ex-extend").value="";
      busy(async()=>previewExtension(await tracked(E.result.id+"/extend",f,upload)),L("正在核对补算记录","Verifying Ks extension"),
           L("核对原任务摘要、物种方向、区块、长度表和已有 Ks。","Checking runs, orientations, blocks, lens files and existing Ks."));
    };
    window.EvolutionInputs?.taskStatus();
  }
  function previewExtension(r){
    const lines=r.updates.map(q=>`<div class="ex-group">${subhead(q.name)}
      ${dataRow(L("送算区块 / 结构区块","Selected / structural blocks"),number(q.before)+" → "+number(q.after)+" / "+number(q.blocks))}
      ${dataRow(q.method+L(" 有效对数"," valid pairs"),number(q.valid)+" / "+number(q.targets))}</div>`).join("");
    const hits=t=>number(t.hits)+" / "+number(t.total);
    dialog(L("合并补算 · 核对变化","Review additional Ks estimates"),
      muted(L("只追加通过核验的 Ks 和选区记录。保留当前树、定年、家族、外群和事件标注。合并后请另存项目。","Adds only verified Ks data and selection records. Retains current trees, dating, families, outgroups and events. Save as a new project."))+
      lines+(r.unchanged.length?muted(L("已覆盖的比较","Already covered")+" · "+r.unchanged.join(", ")):"")+
      (r.events.length?subhead(L("当前筛选下的事件命中","Event hits under current filters"))+
        r.events.map(e=>dataRow(e.name+" / "+e.source,hits(e.old)+" → "+hits(e.new))).join("")+
        notice(L("请重新评估事件证据。假说状态和标注分支不会自动改变。","Reassess the evidence. Status and branch assignments stay unchanged.")):"")+
      muted("SHA-256 · "+r.sha256),btn("close",L("取消","Cancel"))+
      btn("extend-apply",L("合并到当前项目","Apply to study"),"add","ex-primary",`data-key="${attr(r.ticket)}"`));
  }
  function adopt(result) {
    const previous={...E};
    try{adoptVerified(result)}
    catch(error){
      Object.assign(E,previous);
      if(previous.result)render();else emptyWorkspace();
      throw error;
    }
  }
  function adoptVerified(result) {
    closeDialog();
    E.project=result.project;
    E.sources=new Map((result.sources||[]).map(f=>[f.token,f]));
    E.result=result;
    E.focus=null; E.history=[];E.future=[];
    E.zoom=1; E.wide=false; E.side=false;
    render();
  }
  async function change(patch,mode="push",focus=null) {
    const current=V();
    const next={...current,...patch};
    E.waitTitle=L("正在更新","Updating")+" · "+names()[next.chart];
    const result=await post(E.result.id+"/view",next);
    const switched=result.summary.view.chart!==current.chart||!!result.summary.view.member_grid!==!!current.member_grid;
    if(switched) E.zoom=1;
    if(mode==="push"){
      E.history.push(current);E.history=E.history.slice(-32);E.future=[];
    }else if(mode==="undo"){E.history.pop();E.future.push(current)}
    else if(mode==="redo"){E.future.pop();E.history.push(current)}
    const oldTable=isBlock()&&current.comparison===result.summary.view.comparison&&$("ex-query")?
      [$("ex-query").value,$("ex-sort").value,$("ex-only")?.checked,E.page]:null;
    const scroll=$("ex-viewport");
    // Detached scroll containers lose their offsets in WebKit and Chromium.
    const position=scroll?[scroll.scrollLeft,scroll.scrollTop]:null;
    E.focus=focus; E.result=result;closeDialog();
    if(focus&&E.wide)E.side=true;
    render();
    if(!switched&&position)$("ex-viewport").scrollTo(...position);
    else if(E.wide)root.scrollTop=0;
    if(oldTable&&isBlock()){
      const [q,sort,only,page]=oldTable;
      $("ex-query").value=q; $("ex-sort").value=sort;
      if($("ex-only"))$("ex-only").checked=!!only;
      if(q||sort!=="length"||only||page>1)await search(page);
    }
  }
  async function saveFile(res) {
    const bridge=window.pywebview?.api;
    if(bridge?.save_chart){if(await bridge.save_chart(res.render_id,res.format))toast(t("bc_saved"));return}
    const a=document.createElement("a"), query=new URLSearchParams({download:"1"});
    if(FILE_TOKEN)query.set("token",FILE_TOKEN);
    a.href=res.file+"?"+query;a.download=res.name;document.body.append(a);a.click();a.remove();
  }
  function toolbar(){
    const s=S(),v=V(), plot=names()[v.chart];
    let first="";
    if(isTree()||v.chart==="topology"){
      first=`<span class="ex-tiny">${icon(v.chart)}${plot}</span>${btn("out",L("外类群","Outgroups")+" · "+v.outgroups.length,"","ex-quiet")}
        ${v.outgroups.length?btn("toggle-in",v.ingroup_only?L("显示全树","Full tree"):L("仅看内群","Ingroup only"),"","ex-quiet"):""}`;
      if(["atlas","karyotype"].includes(v.chart)&&(s.tracks||s.depth)){
        const layers=v.chart==="atlas"?[["none",L("隐藏色带","Hide tracks")]]:[];
        if(s.tracks)layers.push(["auto",s.atlas?L("标记序位 · At1–5","Marker order · At1–5"):L("导入的核型","Input karyotype")]);
        if(s.depth)layers.push(...s.references.map((t,i)=>["ref:"+i,L("投影 · ","Paint · ")+t]));
        const drawing=s.tree_paint==="reference"?"ref:"+s.references.indexOf(v.reference):s.tree_paint==="segments"?"auto":"none";
        if(layers.length>1)first+=select("ex-tree-paint",layers,drawing,L("树旁色带","Tree tracks"));
      }
      if(v.chart==="atlas"&&s.contrast)first+=select("ex-tree-window",[["",L("加入 Ks","Add Ks")],
        ...s.events.filter(e=>e.visible&&e.interval).map(e=>[e.name,"Ks · "+e.name])],v.tree_ks,L("按假说显示 Ks","Plot Ks by hypothesis"));
      if(isTree())first+=btn("tree-details",v.tree_details?L("紧凑树","Compact"):L("逐枝展开","Expand branches"),
        "",v.tree_details?"ex-quiet":"ex-soft",`aria-pressed="${v.tree_details}"`);
    }else if(v.chart==="ancestry"){
      first=window.EvolutionOrder.toolbar();
    }else if(v.chart==="retention"){
      const r=s.retention;
      first=select("ex-ret-own",Object.keys(s.retention_pairs),r.own,L("目标自比","Self comparison"))+
        select("ex-ret-cross",s.retention_pairs[r.own].map(i=>[i.name,L("参考 · ","Reference · ")+i.reference+" / "+i.name]),r.cross,L("种间比较","Cross comparison"));
      if(v.window)first+=btn("clear-window",`Ks ${val(v.window[0])}–${val(v.window[1])} ×`,"","ex-band");
    }else if(v.chart==="locations"){
      first=locationControls(s,v.locations);
    }else if(v.chart==="refit"){
      const r=s.refit;
      first=select("ex-refit-edge",r.branches.map(k=>[k,branchName({tips:k.split("|")})]),v.refit.branch,L("配对分支","Paired branches"))+
        btn("refit-find",v.refit.query?L("修改检索","Edit search"):L("检索家族","Find family"),"settings","ex-quiet")+
        btn("branch-link",L("树上定位","On tree"),"atlas","ex-quiet",`data-key="${attr(r.edge.branch)}"`);
    }else if(v.chart==="ages"){
      const c=s.ages;
      first=select("ex-age-focus",c.rows.map(r=>[r.clade,r.id+" · "+branchName({tips:r.clade.split("|")})]),v.age_focus,L("分化节点","Divergence node"));
      if(c.pages>1)first+=select("ex-age-page",Array.from({length:c.pages},(_,i)=>[String(i),(i+1)+" / "+c.pages]),String(c.page),L("页","Page"));
    }else if(v.chart==="concordance"){
      const c=s.concordance;
      first=select("ex-gcf-edge",c.available.map((keys,i)=>[keys[0],"E"+(i+1)+" · "+branchName({tips:keys[0].split("|")})]),c.row.branches[0],L("无根分支","Unrooted split"))+
        (c.pages>1?copyPager("gcf-page",c.page,c.pages):"")+
        `<input type="number" id="ex-gcf-index" min="1" max="${c.n}" value="${v.gene_index}" aria-label="${L("基因树编号","Gene tree number")}">`+
        btn("gcf-go",L("定位树","Find tree"),"","ex-quiet");
    }else if(v.chart==="copies"){
      const q=v.copies,c=s.copies;
      first=s.member_grid?gridTools(c,q):select("ex-copy-subset",copyFilters(c),q.subset,L("筛选家族","Filter families"))+
        btn("copy-filter",q.query?L("修改检索","Edit search"):L("检索与排序","Find & sort"),"settings","ex-quiet")+
        btn("ct-profile",L("拷贝组合","Copy profile")+(c.criteria?" · "+Object.keys(q.limits).length:""),"copies",c.criteria?"ex-soft":"ex-quiet")+
        (c.pages>1?copyPager("copy-page",q.page,c.pages):"");
    }else if(v.chart==="rates"){
      first=select("ex-rate-focal",s.rates.focal.map(t=>[t,L("目标 · ","Focal · ")+t]),v.rate_focal,L("目标物种","Focal species"))+
        (s.rates.series.length?btn("rate-overlay",v.rate_series?L("叠加中 · ","Overlay · ")+v.rate_series:L("叠加自比对","Overlay self Ks"),"ks","ex-quiet"):"")+
        (!v.rate_probe&&s.rates.pages>1?select("ex-rate-page",Array.from({length:s.rates.pages},(_,i)=>[String(i+1),(i+1)+" / "+s.rates.pages]),String(v.rate_page),L("页","Page")):"")+
        (s.rates.probe?btn("rate-probe",v.rate_probe?L("返回分化峰","Divergence modes"):L("外群敏感性","Outgroup sensitivity"),"outgroups","ex-quiet"):"");
    }else if(v.chart==="locus"){
      const n=s.locus;
      first=btn("locus-select",L("定位基因","Locate gene"),"locus","ex-quiet")+
        select("ex-radius",[...new Set([6,12,18,30,50,100,n.radius])].sort((a,b)=>a-b).map(r=>[String(r),"± "+r+L(" 个序号"," ranks")]),String(n.radius),L("两侧范围","Flank"))+
        (n.pages>1?select("ex-link-page",Array.from({length:n.pages},(_,i)=>[String(i+1),(i+1)+" / "+n.pages]),String(n.page),L("页","Page")):"");
    }else if(v.chart==="chromosomes"){
      first=select("ex-focus",s.tips.filter(i=>i.chromosomes).map(i=>[i.id,i.label]),v.focus,L("物种","Species"));
    }else if(v.chart==="chains"){
      const d=v.prior_clock?s.prior:s.diagnostics;
      first=(s.prior?select("ex-clock-kind",[["posterior",L("后验","Posterior")],["prior",L("仅先验","Prior only")]],
        v.prior_clock?"prior":"posterior",L("链类型","Run type")):"")+
        select("ex-parameter",d.rows.map(i=>[i.name,i.name+(i.review?L(" · 待核验"," · review"):"")]),v.parameter,L("时间参数","Time parameter"));
    }else if(v.chart==="copytree"){
      first=window.EvolutionCopies.toolbar();
    }else if(v.chart==="paralogs"){
      first=select("ex-pal-hyp",s.events.filter(e=>e.visible&&e.interval&&s.series.some(k=>k.name===e.source&&k.raw&&k.source!=="BlockInfo")).map(e=>[e.name,e.name+" · "+e.kind]),v.hypothesis,L("假说","Hypothesis"))+
        btn("pal-search",L("筛选家族","Filter families"),"filter","ex-quiet")+
        btn("pal-inputs",L("核对来源","Sources"),"settings","ex-quiet");
    }else if(v.chart==="contrast"){
      first=select("ex-hypothesis",s.events.filter(e=>e.visible&&e.interval).map(e=>[e.name,e.name+" · "+e.kind]),v.hypothesis,L("假说","Hypothesis"));
      if(s.references.length)first+=select("ex-reference",s.references.map(k=>[k,L("参考 · ","Ref · ")+k]),v.reference,L("参考物种","Reference"));
    }else if(v.chart==="outgroups"){
      first=btn("out",L("外类群","Outgroups")+" · "+v.outgroups.length,"outgroups","ex-quiet")+
        `<span class="ex-tiny">${s.controls.observed} ${L("组比较","runs")}</span>`;
    }else if(v.chart==="depth"||v.chart==="projection"){
      first=`<span class="ex-tiny">${L("参考","Reference")}</span>`+
        select("ex-reference",s.references.map(k=>[k,s.tips.find(i=>i.id===k).label]),v.reference,L("参考物种","Reference"));
      if(s.projection?.junctions){
        const m=s.projection.junctions;
        first+=btn("toggle-boundary",v.paint_detail?L("全基因组投影","Overview"):L("核查区块边界","Boundary support"),"","ex-soft");
        if(v.paint_detail)first+=select("ex-boundary",m.edges.map(r=>[String(r.id),r.chrom+" · "+r.left+" / "+r.right+"  ("+number(r.count)+")"]),
          String(m.selected.id),L("参考上的相邻区块","Reference neighbors"));
      }
      if(s.projection&&!v.paint_detail)first+=select("ex-paint-chr",[["",s.projection.named?L("全部区块组","All groups"):s.atlas?L("全部序列组","All sequences"):L("全部染色体","All chromosomes")],
        ...s.projection.keys],v.paint_chr,s.projection.named?L("参考区块组","Reference group"):s.atlas?L("参考序列组","Reference sequence"):L("参考染色体","Reference chromosome"));
    }else{
      first=select("ex-compare",s.series.filter(p=>v.chart==="ks"?p.n:p.raw).map(p=>p.name),v.comparison,L("比较","Comparison"));
      if(s.block_selection){
        first+=btn("prefix-toggle",L("返回分布","Back to curves"),"ks","ex-quiet")+
          tag(L("取前 ","First ")+number(s.block_selection.k)+" / "+number(s.block_selection.n));
      }else if(s.omission){
        first+=btn("omit-toggle",L("返回分布","Back to curves"),"ks","ex-quiet");
        if(s.omission.pages>1)first+=select("ex-omit-page",Array.from({length:s.omission.pages},(_,i)=>[String(i+1),(i+1)+" / "+s.omission.pages]),String(v.ks_omit_page),L("页码","Page"));
      }else if(v.chart==="ks"){
        if(canRank())first+=btn("prefix-toggle",L("长区块偏差","Block selection"),"ks","ex-quiet");
        if(canOmit())first+=btn("omit-toggle",L("逐条剔除","Omit one"),"ks","ex-quiet");
        if(s.series.length>1)first+=btn("overlays",L("叠加","Curves")+" · "+s.ks_series.length+"/"+s.series.filter(p=>p.n).length,"ks","ex-quiet");
      }
      if(v.window)first+=btn("clear-window",`Ks ${val(v.window[0])}–${val(v.window[1])} ×`,"","ex-band");
    }
    return `<div class="ex-bar"><div>${first}</div><div>
      ${ib("settings",L("图形与过滤","Figure & filters"))}
      ${ib("minus",L("缩小","Zoom out"))}${btn("reset-zoom",Math.round(E.zoom*100)+"%","","ex-small",
        `title="${L("适应宽度","Fit width")}" aria-label="${L("适应宽度","Fit width")}"`)}
      ${ib("zoom",L("放大","Zoom in"),"add")}
      ${ib("fit",L("看整图 · F","Fit entire figure · F"))}
      ${btn("native-size","1:1","","ex-small",`title="${L("按图形原宽查看","Original figure width")}"`)}
      ${ib("wide",E.wide?L("退出大图","Exit"):L("大图","Expand"))}
      </div></div>`;
  }
  function render(){
    const s=S(),v=V(), warning=warnings();
    const nRuns=s.receipts.length+(E.project?.time_reference?.receipt?1:0)+(E.project?.family_reference?.receipt?1:0);
    root.classList.toggle("ex-expanded",E.wide);
    root.classList.toggle("ex-side-open",!!E.side);
    $("ex-tip").hidden=true;
    $("ex-content").innerHTML=`<div class="ex-project">
      <div class="ex-wide-nav">
        ${select("ex-wide-view",s.charts.map(k=>[k,names()[k]]),v.chart,L("切换视图","Change figure"))}
        ${btn("side",L("详情","Details"),"info",E.side?"ex-quiet":"",`aria-pressed="${!!E.side}" aria-controls="ex-inspector"`)}
        <small>${L("拖动平移 · Ctrl + 滚轮缩放","Drag to pan · Ctrl + wheel to zoom")}</small>
      </div>
      <div class="ex-project-title">${s.atlas?btn("sources",L("真实示例 · 来源","Real data · Sources"),"info","ex-quiet ex-small"):s.public_study?tag(L("公开数据","Public data")):s.demo?tag(L("模拟","Demo"),"ex-warm"):""}
      <strong title="${attr([s.name,E.project?.scope].filter(Boolean).join(" · "))}">${esc(s.name)}</strong>
      ${!s.demo?ib("edit",L("追加或修改输入","Edit data")):""}</div>
      <div class="ex-summary">${[[s.tips.length,L("物种","taxa")],[s.series.length,L("比较","pairs")],[s.nodes_with_counts,L("分支计数","counts")],[s.tracks,s.atlas?L("标记轨道","tracks"):L("核型","tracks")]].filter(([n])=>n).map(([n,t])=>`<span><b>${n}</b> ${t}</span>`).join("")}</div>
      <div class="ex-actions">
      ${!s.demo&&s.receipts.some(r=>r.engine==="wgdi"&&!r.outputs.ks)?btn("extend",L("合并补算","Add Ks"),"ks","ex-quiet"):""}
      ${nRuns?btn("receipts",L("分析记录","Runs")+" · "+nRuns,"info",s.warnings.some(k=>["mcmc_review","clock_b_review","cafe_boundary","refit_boundary"].includes(k))?"ex-band":"ex-quiet"):""}
      ${ib("undo",L("撤销操作","Undo"),"undo",E.history.length?"":"disabled")}
      ${ib("redo",L("恢复操作","Redo"),"redo",E.future.length?"":"disabled")}
      ${btn("story-add",L("加入报告","Add to report"),"add","ex-quiet",`id="ex-story"`)}
      ${btn("exports",L("导出","Export"),"export","ex-primary",`id="ex-exports"`)}</div></div>
      ${s.public_study?PlantStudies.citation("evolution"):""}
      ${figureMenus(s,v)}
      <div class="ex-work">
        <div class="ex-main"><div class="ex-paper">${toolbar()}
          <div id="ex-viewport" tabindex="0" role="region" aria-label="${L("图形，按加减键缩放，0 适应宽度，方向键平移","Use + or − to zoom, 0 to fit, arrow keys to pan")}"><div id="ex-picture" role="img" aria-label="${names()[v.chart]}" style="width:${E.zoom*100}%"></div></div>
          <div class="ex-caption" id="ex-hint">${icon("info")}<span>${esc(hint())}</span></div></div>
          ${s.warnings.length?`<div class="ex-notes">${s.warnings.map(k=>`<p>${esc(warning[k]||k)}</p>`).join("")}</div>`:""}</div>
        <aside id="ex-inspector" aria-live="polite"></aside>
      </div>
      <div id="ex-data"></div>`;
    // All SVG tags and attributes come from the fixed native renderer. Uploaded labels
    // are XML text only. Imported ZIPs never supply a displayed SVG.
    const svg=new DOMParser().parseFromString(E.result.svg,"image/svg+xml").documentElement;
    if(svg.localName!=="svg")throw Error("Invalid SVG");
    $("ex-picture").append(document.importNode(svg,true));
    inspect();
    table();
    bindChart();
    accentBranch();
  }
  function accentBranch(){
    if(!isTree())return;
    for(const node of $("ex-picture").querySelectorAll(".ex-branch-hit")){
      const selected=E.focus===E.result.targets[node.dataset.target][1];
      node.classList.toggle("is-active",selected);
      node.setAttribute("aria-pressed",String(selected));
    }
  }
  function hint(){
    const s=S();
    if(V().chart==="copytree")return L("点基因定位成员，点编号核对跨物种锚点。折叠只影响显示，始终在完整输入树上核对。","Pick a tip for its gene or a group number to inspect anchors. Folding changes only the display.");
    if(V().chart==="ancestry")return L("点数字核对序列与区段，点编辑查看原模型。矩阵始终保留外群。","Inspect a cell or edit the proposed model. All outgroups are retained.");
    if(V().chart==="locations")return L("点柱子查该区间，点序列名查看整条。每个 ID 只计一次，颜色按家族在指定分支的变化方向。","Select a bin or sequence label to inspect members. Each ID counts once. Color refers to the whole family on the chosen edge.");
    if(S().member_grid)return L("点格子回查直接锚点、区块与 Ks。OUT 标记项目外群，行列按 N0 文件顺序编号。","Select a pair for anchors, blocks and Ks. OUT marks outgroups. Both axes follow N0 order.");
    if(V().chart==="copies")return L("点格子查看成员。筛选与表格导出始终使用所有物种，零拷贝需结合注释质量解释。","Select a cell to view members. Filters and TSV retain all taxa. Review zeros against annotation quality.");
    if(V().chart==="rates"&&V().rate_probe)return L("上图点分支，下图逐个停用局部外群。点下图任一行核对共同有效次数和状态变化。","Pick an edge above. Open any omission row below to inspect transitions among paired draws.");
    if(V().chart==="rates")return L("点分化行回到物种树，点曲线看自比对。局部外类群只须位于该分化节点之外。","Select a split on the tree or open the self Ks curve. A local outgroup must lie outside the indicated divergence.");
    if(V().chart==="retention")return L("点统计卡或染色体筛选。点右图的基因查看局部共线，点连线回到原始区块。","Filter by a total or chromosome. Select a gene to inspect its neighborhood or a link to see its original block.");
    if(V().chart==="locus")return L("点锚点换中心，点连线回到原始区块。深色为中心，右侧标明区块方向。","Click an anchor to recenter or a link for its original block. Dark marks show the center. The direction is given for each block.");
    if(V().chart==="atlas"&&V().tree_ks)return L("点小直方图看该物种自比，点染色体查投影或核型。各行峰高独立缩放，横轴一致。","Open a self run or inspect a chromosome. Histograms share a horizontal scale. Heights are normalized within rows.");
    if(s.atlas&&V().chart==="chromosomes")return L("点色带锁定序位，点灰底查看整条序列。可用方向键切换标记。","Select a band to inspect its ranks, or the gray track for a whole sequence. Use arrow keys to move between markers.");
    if(V().chart==="chromosomes")return L("点色带查看输入区间与分组，点染色体编号核对末段终点。用方向键切换。","Select a band for its input interval and group, or a chromosome label for its last annotated end. Move with the arrow keys.");
    if(S().tree_paint==="reference")return L("树旁颜色来自现生参考染色体。点色带查看支持区块，点参考染色体单独追踪。","Colors show extant chromosome projections. Select a band to inspect blocks or a reference chromosome to highlight it.");
    if(s.atlas&&isTree())return L("选择分支核对增减方向，点色带查看标记序位。颜色来自拟南芥的单拷贝成员。","Select a branch to inspect directional changes or a track for marker ranks colored by Arabidopsis chromosome.");
    if(isTree())return L("点分支查看家族变化，点色带查加倍假说，点核型放大染色体。","Select a branch, an event band or a painted chromosome to inspect it.");
    if(V().chart==="topology")return L("点击任一树的内部分支，可同时高亮两边对应的物种。","Select an internal edge to highlight its taxa across both trees.");
    if(V().chart==="ages")return L("点选一行核对两树的节点年龄与区间。使用全树，保留所有外类群。","Select a row to compare both time estimates. All outgroups are retained.");
    if(V().chart==="refit")return L("点行查看同一分支的逐家族差异。圆点是 A，方块是 B。图中仅统计两次都重建的家族。","Select an edge to inspect changes. Circles are A, squares are B. Counts use paired families only.");
    if(V().chart==="concordance")return L("点条形查看分支周围的四组物种，点方块检查该位点的基因树。","Select a bar to inspect its four groups, or a cell to inspect one locus.");
    if(S().block_selection)return L("点曲线上的圆点改变区块数。横轴为对数刻度。切换比较时保留窗口。","Pick a point to change the number of blocks on the log scale. Switching series keeps the window.");
    if(S().omission)return L("点任一行查看剔除前后的观测。各行使用相同的横轴和密度刻度。","Select a row to inspect counts. All rows share the same Ks and density scales.");
    if(V().chart==="ks")return L("拖动选择 Ks 区间，或点峰顶查看对应的共线性区块。","Drag over the plot to select a Ks interval, or click a mode to trace its blocks.");
    if(V().chart==="paralogs")return L("点单元格看具体基因对。数字表示命中区间的基因对数 / 有效 Ks 对数。加号表示另有缺值。","Select a cell for member IDs. Counts are in-window pairs / scored pairs. A plus indicates missing estimates.");
    if(V().chart==="contrast")return L("点小直方图看自比对，点右侧覆盖率查种间区块，点物种名回到树。各行独立缩放。","Click a histogram for self Ks, coverage for cross-species blocks or a tip to return to the tree. Rows have separate vertical scales.");
    if(V().chart==="depth")return L("点任一物种行查看对应点图。相同染色体重叠只计一次。","Click a row for its dot plot. Overlaps on one target chromosome count once.");
    if(V().chart==="chains")return L("点参数行切换轨迹。每个时间段显示均值与极差，诊断使用完整采样。","Select a row for traces. Plots summarize ranges and means. Diagnostics use the full retained grid.");
    if(V().chart==="outgroups")return L("点参考名看染色体投影，点色带查共线点图。空白表示缺少比较或参考不兼容。","Select a reference for its painting or a bar for the dot plot. Blanks indicate missing or incompatible runs.");
    if(V().chart==="projection"&&V().paint_detail)return L("点行内锚点定位到共线点图。方向以参考为准，点击上方色块可回到全基因组投影。","Click a row for its dot plot. Select a reference label to return to the overview.");
    if(V().chart==="projection")return L("点参考色带单独追踪，点目标色带查看区块与锚点。","Select a reference band or click a target interval to inspect its supporting blocks.");
    if(isBlock())return L("点序列名按长度依次查看区块。也可直接点锚点或连线，切换点图和圈图时保留选择。","Select a sequence label to cycle through blocks by length. A selected point or link stays active across views.");
    return L("选择物种查看已有分段。未覆盖位置留灰。","Switch species to review supplied segments. Uncovered positions are gray.");
  }

  function dataRow(label,value){
    return `<div class="ex-fact"><span>${esc(label)}</span><b>${esc(value)}</b></div>`;
  }
  function stepCard(title,subtitle,action,k,cls=""){
    return `<button type="button" class="ex-step ${cls}" data-ex="${action}" data-key="${attr(k)}"><span>
      <b>${esc(title)}</b><small>${esc(subtitle)}</small></span>${icon("next")}</button>`;
  }

  const panel=content=>`<div class="ex-panel">${content}</div>`;
  const probability=p=>{
    if(p==null)return "—";
    // A displayed 0.05 should never include a result on the other side of the cutoff.
    const r=Number(p.toPrecision(4));
    return r===.05&&p!==r?(p>r?">0.05":"<0.05"):r.toString();
  };
  const branchName=b=>b.tips.length===1?b.tips[0]:(b.tips.length<5?b.tips.join(" + "):
    b.tips.slice(0,2).join(" + ")+L(" 等 "+b.tips.length+" 种"," + "+(b.tips.length-2)+" more"));
  const seriesName=a=>a.mode==="blocks"?L("区块中位数","Block medians"):a.mode==="pairs"?L("基因对","Gene pairs"):L("锚点对","Anchor pairs");
  function retentionChange(patch){
    const r=S().retention;
    return change({retention:{...V().retention,own:r.own,cross:r.cross,subset:r.subset,chromosome:r.chromosome,cursor:1,...patch}});
  }
  function retentionPanel(r,v){
    if(r.problem){
      const issue={coordinates:L("基因 ID 和序号对应不唯一。","Gene IDs and positions conflict."),
        disjoint:L("两组比较没有共同的目标锚点。","No shared focal anchors."),
        lengths:L("两份目标坐标表不一致。","Focal lengths differ."),
        dense:L("连接过密。请增加最小锚点数，或拆分比较后再试。","Dense links. Tighten filters or split the input."),
        ambiguous:L("同一基因对的 Ks 冲突。","Conflicting estimates for a gene pair.")};
      return panel(notice(issue[r.problem]||r.problem)+muted(L("请核对参考版本或选择其他比较。","Check assembly versions or choose different comparisons.")));
    }
    const sets=[["all",L("全部有锚点的位置","All anchored")],["multi",L("至少两个对应位置","At least two partners")],
      ["linked",L("有直接自比锚点","Direct self link")],["estimated",L("自比有有效 Ks","Valid self Ks")],
      ["triangle",L("三点两两互连","Three mutual links")]];
    if(v.window)sets.push(["hit",L("有自比对命中区间","In Ks window")],["tri_hit",L("三条边全部命中","All three in window")]);
    const name=k=>k.gene||k.chromosome+":"+k.rank, d=r.detail;
    let out=panel(subhead(r.reference+" → "+r.target,tag(r.rank_only?L("仅序号","Rank only"):"ID + "+L("序号","rank")))+
      (r.rank_only?notice(L("需使用相同版本和基因排序。此处缺少基因 ID。","Check identical annotation and order. Gene identifiers are absent.")):"")+
      dataRow(L("三点互连","Three mutual links"),number(r.total.triangle||0))+
      (v.window?dataRow(L("三条边均在区间内","All three edges in range"),number(r.total.tri_hit||0)):"")+
      (r.sampled?notice(L("自比 Ks 只覆盖抽中区块，缺测不能计作区间外。","Only a subset has self Ks. Missing values are unclassified.")):"")+
      muted(L("分母为存在种间锚点的参考位置。按单对自比锚点的 Ks 核对，不使用区块中位数。两两相连也不能单独确定倍性。","Totals count anchored reference positions. Window tests use individual self Ks. Mutual links alone cannot establish ploidy.")));
    out+=panel(subhead(L("参考位点","Reference position"),btn("ret-find",L("查找","Find"),"locus","ex-small"))+
      field(L("证据","Evidence"),select("ex-ret-subset",sets.map(([k,t])=>[k,t+" · "+number(r.total[k]||0)]),r.subset,"Evidence"))+
      field(L("染色体","Sequence"),select("ex-ret-seq",[["",L("全部","All")],...r.chromosomes],r.chromosome,"Sequence"))+
      (v.retention.query?btn("ret-reset",v.retention.query+" ×","","ex-band"):"")+
      (d?`<div class="ex-line">${btn("ret-prev","‹","","ex-small",r.cursor>1?"":"disabled")}<span>${number(r.cursor)} / ${number(r.count)}</span>${btn("ret-next","›","","ex-small",r.cursor<r.count?"":"disabled")}</div>`+
        stepCard(name(d),L("查看局部共线","Local synteny")+" · "+d.chromosome+":"+d.rank,"ret-locus","")+
        dataRow(L("不同对应位置","Distinct partners"),number(d.count))+
        dataRow(L("自比连接 / 有效 Ks","Self links / valid Ks"),number(d.linked)+" / "+number(d.estimated)):
        muted(L("没有符合条件的参考位点，试试切换证据或染色体。","No matches. Change evidence or sequence."))));
    if(d?.edges.length)out+=panel(subhead(L("自比连接","Self links"))+
      d.edges.map((e,i)=>stepCard(name(d.loci[e.a])+" ↔ "+name(d.loci[e.b]),
        "#"+e.block+" · Ks "+val(e.ks)+(e.hit?L(" · 区间内"," · in range"):""),"ret-edge",i)).join("")+
      (d.count>d.loci.length?muted(L("图中最多显示 8 个位置，完整记录见 TSV。","Up to 8 loci shown. The TSV retains all links.")):""));
    return out;
  }
  function locusDialog(){
    const n=S().locus;
    dialog(L("定位共线锚点","Locate a syntenic anchor"),
      field(L("参考物种","Focal species"),select("ex-locus-taxon",S().locus_taxa.map(t=>[t,t+" · "+S().tips.find(a=>a.id===t).label]),n.species,L("物种","Species")))+
      field(L("基因 ID · 精确匹配","Exact gene ID"),input("ex-locus-gene",n.gene,"text",'maxlength="200" autocomplete="off"'))+
      muted(L("如果文件只有序号，请清空基因 ID，填写染色体名称和基因序号。","With rank-only input, clear the ID and supply the chromosome and gene order."))+
      `<div class="ex-grid">${field(L("染色体","Chromosome"),input("ex-locus-chr",n.chromosome,"text",'maxlength="64"'))}
        ${field(L("基因序号 · 从 1 开始","Gene order · one-based"),input("ex-locus-rank",n.rank||"","number",'min="1" step="1"'))}</div>`+
      notice(L("须为相同版本注释。BlockInfo 只能按序号查找，建议用原始共线性文件交叉核对 ID。","Use matching annotations. BlockInfo supports only ranks. Original collinearity files enable ID checks.")),
      btn("locus-auto",L("自动选点","Choose example"))+btn("locus-apply",L("定位","Locate"),"locus","ex-primary"));
    $("ex-locus-taxon").onchange=()=>{for(const k of ["gene","chr","rank"])$("ex-locus-"+k).value=""};
    for(const k of ["chr","rank"])$("ex-locus-"+k).oninput=()=>{$("ex-locus-gene").value=""};
    $("ex-locus-gene").oninput=()=>{$("ex-locus-chr").value=$("ex-locus-rank").value=""};
  }
  function locusPanel(n){
    const notes={
      conflict:L("同一参考位置有不同 ID、不同染色体长度，或同一 ID 有多个位置。请核对组装版本。","Conflicting gene IDs, positions or lengths. Review assemblies."),
      unverified:L("多组按序号关联的比较需要完整 lens，缺少长度时暂停拼接。","Multiple rank-based sources require explicit lengths."),
      no_taxon:L("物种缺少锚点数据。","No positional data for the taxon."),
      unknown_gene:L("没有匹配的锚点 ID。BlockInfo 请用序号。","No matching anchor. Use ranks for BlockInfo."),
      empty:L("该位置没有可用的锚点。","No observed anchor here."),
      too_many:L("单一位置命中过多，请检查输入。","Too many matches at this position.")};
    const state={no_anchor:L("无对应锚点","No match"),no_data:L("无锚点数据","No data"),filtered:L("已滤除","Filtered")};
    return panel(subhead(n.gene||n.species,ib("locus-select",L("修改位置","Relocate"),"edit"))+
      (n.rank?dataRow(n.species+" · "+n.chromosome,number(n.rank)):"")+
      (n.problem?notice(notes[n.problem]):dataRow(L("去重连线 / 记录","Links / records"),n.total+" / "+n.raw))+
      (n.automatic?muted(L("自动示例，优先所选区块中心或关联物种较多的位置。","Example from the selected block's center or a position linked to multiple taxa.")):"")+
      (n.rank_only?notice(L("含仅按序号关联的记录。请核对注释版本。","Rank-only links. Check annotation versions.")):""))+
      (n.status.length?panel(subhead(L("参考位置的对应关系","Partners at this locus"))+
        n.status.map(r=>dataRow(r.species+(r.outgroup?L(" · 外"," · out"):""),r.hits?String(r.hits):state[r.state])).join("")+
        muted(L("只计直接对应的锚点。无命中不证明缺失，多个位置不等于拷贝数。","Direct matches only. Missing links do not imply loss. Positions are not copy counts."))):"")+
      (n.rows.length?panel(subhead(L("原始区块","Source blocks"))+n.rows.map((r,i)=>stepCard(r.species+" · "+r.chromosome+" : "+r.rank,
        (r.gene?r.gene+" · ":"")+"#"+r.block+" · Ks "+val(r.ks),"locus-block",i)).join("")+
        muted(L("重复命中展示最长区块。导出表包含所有页面的逐区块记录。","The longest block represents each repeated link. The table retains all pages and blocks."))):"");
  }
  function copyFilters(c){
    const labels={
      all:L("全部家族","All families"),single:L("全部物种各一份","One per taxon"),
      single_in:L("内群物种各一份","One per ingroup taxon"),
      single_diff:L("内群各一份，外群有例外","Ingroup single, outgroup exceptions"),
      shared:L("所有物种均检出","In every taxon"),
      in_only:L("仅内群检出","Ingroup hits only"),out_only:L("仅外类群检出","Outgroup hits only"),
      multiple:L("有多拷贝物种","Multicopy in ≥1 taxon")
    };
    return Object.keys(labels).filter(k=>c.stats[k]!=null).map(k=>[k,labels[k]+" · "+number(c.stats[k])]);
  }
  function copyPager(action,page,total){
    return `<span class="ex-copy-pages">${ib(action,L("上一页","Previous"),"next",`data-key="${page-1}" ${page<=1?"disabled":""}`)}
      <span>${page} / ${total}</span>${ib(action,L("下一页","Next"),"next",`data-key="${page+1}" ${page>=total?"disabled":""}`)}</span>`;
  }
  function copyDialog(){
    const q=V().copies, c=S().copies;
    dialog(L("检索家族拷贝","Explore copy numbers"),
      field(c.members?L("家族、母组 OG 或成员 ID","Family, parent OG or member ID"):L("家族 ID","Family ID"),
        input("ex-copy-query",q.query,"text",'maxlength="160" autocomplete="off"'))+
      muted(L("按片段匹配，忽略大小写。图中拷贝数、CAFE5 与基因位置通过原始 ID 精确核对。","Search ignores case and matches substrings. CAFE5 and position links require exact IDs."))+
      field(L("筛选","Filter"),select("ex-copy-choice",copyFilters(c),q.subset,L("筛选","Filter")))+
      field(L("排序","Sort"),select("ex-copy-order",[
        ["file",L("原始表顺序","Original order")],["range",L("最大与最小拷贝数之差 ↓","Copy range ↓")],
        ["total",L("总拷贝数 ↓","Total copies ↓")],["coverage",L("检出物种数 ↓","Taxa with copies ↓")]],q.order,L("排序","Sort")))+
      field(L("页码 · 每页 12 个家族","Page · 12 families each"),input("ex-copy-jump",q.page,"number",'min="1" step="1" max="25000"'))+
      muted(L("「内群物种各一份」允许外类群为零份或多份。只在一侧检出要求该侧至少一个物种有记录，另一侧全为 0。","One per ingroup taxon leaves outgroups unrestricted. A side-only hit needs at least one copy on that side and none on the other.")),
      btn("copy-reset",L("重置","Reset"))+btn("copy-apply",L("查看家族","Show families"),"copies","ex-primary"));
    for(const id of ["ex-copy-query","ex-copy-choice","ex-copy-order"])$(id).oninput=()=>$("ex-copy-jump").value="1";
    $("ex-copy-query").focus();
  }
  function gridTools(c,q){
    return btn("grid-close",L("返回拷贝数","Copy numbers"),"copies","ex-quiet")+
      select("ex-copy-family",c.ids,q.family,L("本页家族","Family on page"))+
      btn("grid-jump",L("定位成员","Find members"),"locus","ex-quiet")+
      btn("grid-swap",L("交换行列","Swap axes"),"","ex-quiet");
  }
  const gridName=t=>number(t.index)+"  ·  "+t.taxon+"  "+t.gene;
  function assignmentsPanel(g){
    if(!g.matchings.length)return "";
    const pair=m=>subhead(m.comparison,tag(m.n+" × "+m.n))+
      (m.conflict?notice(L("成员坐标存在冲突，跳过配法核查。","Coordinates conflict. Assignment check unavailable.")):
      dataRow(L("保留连线","Direct pairs"),number(m.edges)+" / "+number(m.n*m.n))+
      dataRow(L("所有排列","All permutations"),number(m.possible))+
      dataRow(L("筛选前 → 后","Before → after"),number(m.before)+" → "+number(m.after))+
      (m.after>0?dataRow(L("所有可行配法共有的对数","Pairs required by all"),number(m.forced))+
        (m.through==null?"":dataRow(L("含选中对的配法","Using selected pair"),number(m.through)+" / "+number(m.after))):"")+
      (m.missing?notice(number(m.missing)+L(" 个成员未出现在比较的保留锚点中。"," members absent from retained anchors.")):"")+
      muted(m.after===0?L("直接连接不足以配全。请查覆盖、编号和区块筛选。","No complete assignment. Check coverage, IDs and filtering."):
            m.after===1?L("当前限制下只有一种配法。放宽区块筛选再比较。","Unique under these constraints. Compare less restrictive filters."):
            L("有多种配法。需另查基因树、局部共线及其他证据。","Multiple choices remain. Check gene trees and local synteny."))+
      (m.through===null?btn("grid-match",L("定位这组物种","Go to these taxa"),"copies","ex-quiet ex-stretch",`data-key="${g.matchings.indexOf(m)}"`):""));
    const priority=[...g.matchings].sort((a,b)=>Number(b.through!==null)-Number(a.through!==null));
    return panel(subhead(L("一一配对可有几种","One-to-one assignments"))+
      priority.map(pair).join("")+
      muted(L("两物种各有 2–12 个成员且数量相同。逐份输入检查完整家族，只允许直接锚点。筛选只用区块长度与 P 值。唯一配法也不能证明直系同源。",
        "Uses all copies in the HOG for equal counts of 2–12, one comparison at a time. Only direct anchors and block filters matter. A unique assignment cannot establish orthology.")));
  }
  function gridPanel(g){
    const states={
      direct:L("直接相连","Direct anchor"),apart:L("均有锚点，未直连","Anchored separately"),
      filtered:L("连接被筛掉","Link filtered"),context:L("锚点信息不足","Missing context"),
      conflict:L("坐标冲突","Conflicting positions"),unavailable:L("无可用比较","No ID data")};
    const notes={
      direct:L("核对区块及其估值来源。锚点还需结合同源关系解释。","Check source blocks and homology."),
      apart:L("两者均在同一比较的保留区块中出现，但没有直接配对。","Both appear in retained blocks of one comparison, without a direct link."),
      filtered:L("原始锚点包含这一对，当前长度或 P 值筛选未保留其区块。","Raw anchors include this pair. Size or P filters exclude the supporting blocks."),
      context:L("当前比较中至少一个成员未出现在保留锚点中，请核对取样范围和标识符。","At least one member is absent from retained anchors. Check sampling and IDs."),
      conflict:L("输入间的成员 ID 与序号映射有冲突。请先核对物种、组装与基因排序。","An ID or rank has conflicting assignments. Check assemblies, IDs and gene order."),
      unavailable:L("需要带基因标识符的 WGDI 或 MCScanX 锚点。区块摘要与单独 Ks 表不能确认连线。","Named WGDI or MCScanX anchors are required. Intervals and standalone Ks cannot establish a link.")};
    const reasons={discordant:L("同一输入估值不一致","Discordant Ks"),not_supplied:L("未提供 Ks 文件","No Ks file"),
      not_sampled:L("该对所在的保留区块未抽中","Retained block(s) outside Ks sample"),
      unscored:L("没有匹配的有效 Ks","No usable pair Ks")};
    const picked=g.selected, info=(t,title,axis)=>field(title,select("ex-grid-"+axis,g[axis+"s"].map(m=>[String(m.index),gridName(m)]),String(t.index),title))+
      (t.conflict?notice(states.conflict):
       t.rank&&S().charts.includes("locus")?btn("grid-locus",t.chromosome+" · "+number(t.rank)+L("   查看局部","   Neighborhood"),"locus","ex-quiet ex-stretch",`data-key="${axis}"`):"");
    const runs=picked.evidence.map((r,i)=>panel(subhead(r.comparison,tag(states[r.state]))+
      dataRow(L("保留区块 / 原始区块","Retained / original"),number(r.kept)+" / "+number(r.raw))+
      (r.block?dataRow(r.method,r.ks_status==="valid"?String(r.ks):reasons[r.ks_status])+
       stepCard(L("在点图查看区块 ","Locate block ")+r.block,number(r.n)+L(" 个锚点"," anchors")+" · P "+probability(r.p),"grid-block",i):
       muted(notes[r.state])))).join("");
    const species=new Map();
    for(const m of g.column_links){
      if(!species.has(m.taxon))species.set(m.taxon,{hits:0,total:0,out:m.outgroup});
      const x=species.get(m.taxon);
      if(m.state==="direct")x.hits++;
      x.total++;
    }
    return panel(subhead(V().copies.family,tag(states[picked.state]))+
       info(g.row,L("行 · 目标成员","Row · focal member"),"row")+
       info(g.column,L("列 · 比较成员","Column · reference"),"column")+
       (!picked.evidence.length?muted(notes.unavailable):"")+
       (picked.evidence.length>1?notice(L("有多份命名锚点输入。任一保留直接连接就记为相连，Ks 分开列出。","Multiple inputs. One retained direct link is sufficient. Ks estimates remain separate.")):"")+
       btn("settings",L("区块筛选","Block filters")+" · "+V().min_length+" / "+(V().max_p===1?"—":V().max_p),"settings","ex-quiet ex-stretch"))+
       runs+assignmentsPanel(g)+
       panel(subhead(L("与选中列直接相连","Links to this column"),tag(g.column.taxon))+
        [...species].map(([name,d])=>dataRow(name+(d.out?L(" · 外群"," · OUT"):""),d.hits+" / "+d.total)).join("")+
        muted(L("分母取本页的行成员，排除自身。缺比较或缺上下文也算入分母。没有锚点不能判断发生了丢失。","Denominator includes all row members on this page except the reference, even with missing inputs. Absence alone cannot establish loss.")))+
       panel(subhead(L("读图与导出","Scope & export"),tag(number(g.total)+L(" 个成员"," members")))+
        muted(L("全表按 N0 列与成员顺序编号，始终保留外群。单对 Ks 使用各输入所选方法，不做速率校正。区块 P 只用于结构筛选。","Stable N0 order, including outgroups. Unadjusted pair Ks uses each input's method. P filters apply at block level."))+
        muted(L("同一输入中优先展示有有效 Ks 的锚点，再考虑是否抽中、锚点数和区块编号。","The representative favors valid Ks, then sampling eligibility, more anchors and block ID."))+
        (g.pages>1?notice(L("只显示与导出当前两页的交叉格。请用「定位成员」切换行列页。","Display and TSV cover only the current two-axis tile. Use Find members to switch pages.")):"")+
        (S().tree_for_copy?btn("ct-from-copy",L("查看多拷贝基因树","Show gene tree"),"copytree","ex-quiet ex-stretch"):"")+
        btn("grid-close",L("返回家族筛选","Back to family filters"),"copies","ex-quiet ex-stretch"));
  }
  function gridJump(g){
    const idx=(k,title)=>field(title,input("ex-grid-jump-"+k,g[k].index,"number",`min="1" max="${g.total}" step="1" required`));
    dialog(L("按成员序号定位","Find members by index"),
      `<form id="ex-grid-jump" class="ex-grid">${idx("row",L("行序号","Row"))}${idx("column",L("列序号","Column"))}</form>`+
      muted(L("每页最多 12 个成员。指定两个不同序号，自动定位到对应页。","Choose two different indices. Up to 12 members per page."))+
      g.ranges.map(([name,a,b])=>dataRow(name,a===b?number(a):number(a)+" – "+number(b))).join(""),
      btn("grid-apply",L("定位","Find"),"locus","ex-primary"));
  }
  function choosePair(row,column){
    if(row===column)throw Error(L("请选择两个不同的成员。","Choose two distinct members."));
    if(E.wide)showSide(true);
    return change({member_grid:{family:V().copies.family,row,column}});
  }
  function copyPanel(q,c){
    if(S().member_grid)return gridPanel(S().member_grid);
    const which=c.taxa.indexOf(q.species);
    let text=panel(subhead(L("家族与物种","Families & taxa"),tag(c.kind))+
      dataRow(L("匹配 / 表中家族","Matches / table"),number(c.matched)+" / "+number(c.stats.all))+
      (c.criteria?stepCard(L("拷贝数条件 · ","Copy limits · ")+number(c.profile_size),c.criteria,"ct-profile","")+
        btn("ct-no-profile",L("清空拷贝数条件","Clear copy limits"),"close","ex-quiet ex-stretch"):"")+
      (q.subset==="single_diff"?muted(L("每个内群物种均为一份，至少一个外类群物种为零份或多份。请核对组装与注释。","Every ingroup count is one. At least one outgroup has zero or multiple copies. Check assembly and annotation."))+
        (V().ingroup_only?btn("toggle-in",L("显示外群，核对例外","Show outgroup counts"),"atlas","ex-quiet ex-stretch"):""):"")+
      (q.query?btn(c.criteria?"ct-no-query":"copy-reset",q.query+" ×","","ex-band ex-stretch"):"")+
      (c.kind==="CAFE5 counts"?notice(L("仅含 CAFE5 实际重建的家族。可另加原始家族表。","Only families reconstructed by CAFE5. Add the original table for full coverage.")):"")+
      (S().demo?muted(L("模拟的成员表和分支汇总独立生成。","Simulated membership and branch totals were generated independently.")):"")+
      (c.ids.length?field(L("本页家族","On this page"),select("ex-copy-family",c.ids,q.family,L("家族","Family")))+
        (c.parent?dataRow(L("母组","Parent OG"),c.parent):"")+
        (c.has_grid?btn("grid-open",L("家族锚点矩阵","Family anchor matrix"),"copies","ex-soft ex-stretch"):"")+
        field(L("物种与拷贝数","Taxon & copies"),select("ex-copy-taxon",c.taxa.map((t,i)=>[t,t+" · "+number(c.counts[i])]),q.species,L("物种","Taxon")))+
        (S().tree_for_copy?btn("ct-from-copy",L("查看多拷贝基因树","Show gene tree"),"copytree","ex-quiet ex-stretch"):"")+
        (c.members?window.EvolutionCopies.kitButton():"")+
        (c.ids.length>1?btn("copy-focus",q.focus?L("返回多家族热图","Show all columns"):L("单独绘制这个家族","Focus on this family"),"copies","ex-quiet ex-stretch"):"")+
        (c.trace?btn("copy-trace",L("追踪 CAFE5 分支变化","Trace CAFE5 changes"),"families","ex-quiet ex-stretch"):""):
        muted(L("未找到匹配家族，请更换条件。","No matching families. Try another filter."))));
    if(c.members&&which>=0){
      text+=panel(subhead(q.species+" · "+number(c.counts[which])+L(" 份",c.counts[which]===1?" copy":" copies"),c.member_pages>1?copyPager("copy-members",q.members_page,c.member_pages):"")+
        (c.genes.length?`<div class="ex-members">${c.genes.map((g,i)=>g.linked?
          btn("copy-link",g.id,"locus","ex-quiet",`data-key="${i}" title="${L("打开局部共线","Open local synteny")}"`):`<code>${esc(g.id)}</code>`).join("")}</div>`+
          muted(L("仅同物种、同 ID 的锚点可跳转。请核对注释版本。","Only exact anchor IDs in the same taxon are linked. Check the annotation version.")):
          muted(L("本表未检出成员。不能据此认定丢失。","No members recorded. Absence does not establish loss."))));
    }
    text+=panel(subhead(L("外类群","Outgroups"),ib("out",L("编辑外类群","Edit outgroups"),"edit"))+
      muted(V().outgroups.join(", ")||L("未设置","Unassigned"))+
      (S().tree_unit&&V().outgroups.length?btn("toggle-in",V().ingroup_only?L("显示全部物种","Show all"):L("仅看内群","Ingroup only"),"","ex-quiet ex-stretch"):"")+
      muted(L("筛选、排序及 TSV 均使用全表，隐藏物种不改变分母。","Filters, sorting and TSV use all taxa, including hidden rows.")));
    return text;
  }
  const copyChange=patch=>change({copies:{...V().copies,...patch}});
  function concordancePanel(c,v){
    const r=c.row,idx=number(v.gene_index),cats={AB:"AB | CD",AC:"AC | BD",AD:"AD | BC",other:L("其他或未解","Other or unresolved"),missing:L("缺组","Missing group")};
    return panel(subhead(r.id+" · "+L("无根分支","Unrooted split"))+
      dataRow("gCF",r.n?(r.gcf.toFixed(1)+"%  ·  "+number(r.counts[0])+" / "+number(r.n)):"—")+
      (r.support?dataRow("SH-aLRT / UFBoot",r.support):"")+
      Object.values(cats).map((label,i)=>dataRow(label,number(r.counts[i]))).join("")+
      muted(L("每组至少有一个物种才进入 gCF 分母。其他包括与三种分割均不一致的树和未解树。","The denominator requires all four groups. Other includes incompatible and unresolved trees."))+
      (r.branches.length>1?notice(L("根落在这条无根边上，两个子枝共用同一个分割。gCF 不评价根位置。","The root lies on this edge. Its children share one split. gCF cannot support a root position.")):"")+
      r.branches.map(k=>stepCard(branchName({tips:k.split("|")}),L("回到主树","Show on primary tree"),"branch-link",k)).join(""))+
      panel(subhead(L("当前基因树","Selected gene tree")+" · "+idx)+
        dataRow(c.name,cats[c.vote])+dataRow(L("物种数","Taxa"),number(c.taxa))+
        `<details><summary>Newick</summary><code class="ex-newick">${esc(c.tree)}</code></details>`+
        muted(L("未命名树按文件中的记录编号。请勿据此推断基因 ID。","Unnamed trees use file record numbers. Verify locus IDs separately.")))+
      panel(subhead(L("相邻四组物种","Incident groups"))+
        r.groups.map((k,i)=>dataRow("ABCD"[i],k.split("|").join(" · "))).join("")+
        muted(L("全树核查保留所有外类群。谱系分选、杂交、旁系同源和建树误差都可能影响结果。","All outgroups retained. Lineage sorting, hybridization, paralogy and gene tree error can all affect this measure.")));
  }
  function topologyPanel(t,v){
    const m=t.metrics,stats=m[t.scope],row=t.rows.find(r=>r.key===v.topology_focus);
    const dist=f=>f.total?f.rf+" / "+f.total:L("无可比分支","No informative edges");
    const labels={shared:L("共有","Shared"),unresolved:L("未解","Unresolved"),conflict:L("冲突","Conflict")};
    const fmt=r=>r.left===r.right?labels.shared:(r.left?L("主树 · ","Primary · "):L("对照树 · ","Comparison · "))+labels[r.left||r.right];
    let body=panel(subhead(t.scope==="full"?L("全树拓扑","All taxa"):L("内群诱导树","Induced ingroup"))+
      dataRow(L("有根 RF","Rooted RF"),dist(stats.rooted))+dataRow(L("无根 RF","Unrooted RF"),dist(stats.unrooted))+
      (m.ingroup?dataRow(L("全树中内群单系","Monophyletic ingroup"),m.alternative_monophyly?L("两树均是","Both"):L("仅主树","Primary only")):"")+
      (t.scope==="ingroup"?dataRow(L("保留外群时的有根 RF","Full rooted RF"),dist(m.full.rooted)):"")+
      (stats.root_only?notice(L("无根分割相同。请先核对定根位置和根部分叉。","Unrooted splits agree. Check root position and resolution.")):"")+
      muted(L("RF 统计只在一棵树出现的非平凡分支，分母为两树可比分支数之和。未解表示另一棵树可以在多分叉上补全该分支。","RF counts unshared nontrivial features, over the total from both trees. Unresolved clades are compatible with a polytomy.")));
    if(row)body+=panel(subhead(fmt(row),btn("topo-clear",L("清除","Clear"),"","ex-quiet"))+
      muted(row.key.split("|").join(" · "))+
      (row.left?btn("branch-link",L("在主树查看分支","Open on primary tree"),"atlas","ex-soft",`data-key="${attr(row.key)}"`):""));
    if(t.rows.length)body+=panel(subhead(L("分支核查","Clade audit"))+`<div class="ex-topo-rows">`+
      t.rows.map(r=>stepCard(branchName({tips:r.key.split("|")}),fmt(r),"topo-clade",r.key,r===row?"is-current":"")).join("")+"</div>");
    return body;
  }
  function agePanel(c){
    const r=c.rows[c.focus],q=x=>x?(x.identical?L("两链相同","Identical draws"):
      x.flags+" / "+x.count+L(" 待核验"," flagged")):L("无双链记录","No raw chains");
    const interval=p=>!p?L("无相同节点","Absent"):val(p.age)+" Ma"+(p.bounds?" · "+p.ci+" "+p.bounds.map(val).join("–"):"");
    const label={inside:L("仍在原枝内","On the same edge"),outside:L("超出对应枝","Outside edge"),
      different_edge:L("分支或父节点不同","Edge or parent differs"),branch_only:L("仅定位至枝","Branch only")};
    let out=panel(subhead(L("同一节点","Matched ages"))+muted(r.clade.split("|").join(" + "))+
      dataRow(L("主树 A","Primary A"),interval(r.left))+dataRow("B",interval(r.right))+
      dataRow("B − A",r.delta==null?"—":val(r.delta)+" Ma")+
      (r.overlap==null?"":dataRow(L("95% 区间","95% intervals"),r.overlap?L("有重叠","Overlap"):L("分离","Disjoint")))+
      (r.left&&r.right&&r.left.parent!==r.right.parent?notice(L("后代相同，父节点不同。","Same clade, different parent.")):"")+
      (r.left?btn("branch-link",L("在主树查看","Open on tree A"),"atlas","ex-soft",`data-key="${attr(r.clade)}"`):""));
    out+=panel(subhead(L("校准与时钟","Dating scenarios"))+
      muted("B · "+c.name)+dataRow(L("共有节点","Shared clades"),c.matched+" / "+c.rows.length)+
      dataRow(L("区间分离 / 可比较","Disjoint / comparable"),c.separate+" / "+c.testable)+
      dataRow(L("每单位 Ma · A / B","Ma per unit · A / B"),c.scales.map(val).join(" / "))+
      dataRow(L("后验 A","Posterior A"),q(c.quality[0]))+dataRow(L("后验 B","Posterior B"),q(c.quality[1]))+
      muted(L("仅按原树完整后代集合比较。区间重叠是描述性结果。B 不继承 A 的家族计数或事件。","Uses full clade membership. Overlap is descriptive. B inherits no family counts or events.")));
    if(c.events.length)out+=panel(subhead(L("事件跨方案核对","Event checks"))+c.events.map(e=>
      stepCard(e.name+(e.age==null?"":" · "+val(e.age)+" Ma"),label[e.state],"branch-link",e.clade)).join("")+
      muted(L("同时核对事件枝的起点和终点。","Both endpoints must match.")));
    return out;
  }
  function canOmit(){
    const a=active(),v=V();
    return a?.raw&&a.n&&a.left===a.right&&v.window&&v.window[1]<=v.x_max;
  }
  function canRank(){
    const a=active(),v=V();
    return a?.mode==="blocks"&&a.n&&a.n+a.missing>=2&&v.window&&v.window[1]<=v.x_max;
  }
  function selectionPanel(d){
    const t=d.ties;
    const pc=x=>x==null?"—":(x*100).toFixed(1)+"%";
    const names=[L("全部可比","All in pool"),L("锚点数优先","Most anchors"),L("哈希顺序","Hash order")];
    const marks=[...new Set([10,48,100,Math.ceil(d.n/2),d.n])].filter(n=>n<=d.n).sort((a,b)=>a-b);
    const summary=d.summary.map((r,i)=>dataRow(names[i],r.valid?
      number(r.hits)+" / "+number(r.valid)+" · "+pc(r.fraction):L("无有效值","None valid"))).join("");
    const limits=`min="1" max="${d.n}" step="1"`;
    return panel(subhead(L("长区块偏差","Block selection"))+
      muted(L("按锚点数从多到少取区块，与相同数量的固定哈希排序对照。两组可以重叠。","Compare large anchor counts with a deterministic hash prefix of the same size. The sets can overlap."))+
      (d.n<d.retained?notice(L("只比较抽中的 ","Limited to the ")+number(d.n)+L(" 个区块，另有 "," sampled blocks. Excludes ")+number(d.retained-d.n)+L(" 个未抽中。"," unsampled blocks.")):"")+
      field(L("取前几个区块","Number of blocks"),input("ex-prefix-num",d.k,"number","required "+limits))+
      input("ex-prefix-range",d.k,"range",limits+` aria-label="${L("区块数","Blocks")}"`)+
      `<div class="ex-actions ex-prefix-options">${marks.map(n=>btn("prefix-size",n===d.n?L("全部","All"):number(n),"",n===d.k?"is-on":"",`data-key="${n}"`)).join("")}</div>`+
      btn("prefix-apply",L("更新区块数","Apply count"),"","ex-stretch ex-primary"))+
      panel(subhead(L("命中 / 有效","Hits / valid"))+summary+
      dataRow(L("两组共有","Shared"),number(d.shared)+" / "+number(d.k))+
      muted(L("缺值占名额，不计入比例分母。轴外的有效值计入分母。","Missing values consume slots. Valid off-axis medians enter the denominator."))+
      (d.scheme==="verified sample"?muted(L("沿用抽样包核验过的哈希次序。","Uses the verified sampling order.")):
        muted(L("按物种、区块 ID 和坐标生成哈希顺序。重命名或调整方向后次序可能改变。","Uses a hash of taxa, block ID and coordinates. Renaming or reversing the comparison can change it."))))+
      panel(subhead(L("界线上的并列","Cutoff ties"))+
      dataRow(L("锚点数","Anchors"),number(t.anchors))+
      dataRow(L("选入 / 并列","Taken / tied"),number(t.take)+" / "+number(t.size))+
      dataRow(L("可能的命中比例","Possible hit fraction"),t.min===t.max?pc(t.min):pc(t.min)+" – "+pc(t.max))+
      (t.can_empty?notice(L("部分选法没有有效估值，不计入上面的范围。","Some choices have no valid values and do not enter the range.")):"")+
      (t.take<t.size?btn("prefix-size",L("纳入全部并列","Include all ties")+" · "+number(t.through),"","ex-stretch",`data-key="${t.through}"`):"")+
      muted(L("并列时用同一哈希顺序取舍。范围涵盖所有并列取法，与置信区间含义不同。","Ties use the same hash order. The range spans all valid tie choices. It is not a confidence interval."))+
      btn("prefix-boundary",L("在点图查看界线区块","View cutoff block"),"dots","ex-stretch")+
      btn("prefix-toggle",L("返回 Ks 分布","Back to curves"),"ks","ex-stretch"));
  }
  function markerProfile(c){
    if(!c.profile)return "";
    const y=a=>(50-a*.044).toFixed(2);
    const d=c.profile.map((v,i)=>"L"+(12.5+i)+","+y(v)).join(" ");
    const pos=k=>(12+256*k/3).toFixed(3);
    const title=L("各对单独归一化。实线为当前峰位，虚线为带宽 0.1 的对照。","Peak height scaled per pair. Solid line shows the selected mode. Dashed line shows the fixed-bandwidth check.");
    return `<svg width="100%" viewBox="0 0 280 69" role="img" aria-label="${attr(title)}">
      <title>${esc(title)}</title>
      <path d="M12,50 ${d} L268,50 Z" fill="#168576" fill-opacity=".19" stroke="#168576" stroke-width="1"/>
      <path d="M${pos(c.reference)},4v46" stroke="#b5542c" stroke-width="1.3" stroke-dasharray="3 2"/>
      <path d="M${pos(c.mode)},4v46" stroke="#167168" stroke-width="1.35"/>
      <g fill="currentColor" font-size="9" text-anchor="middle">
      ${[0,1,2,3].map(n=>`<text x="${pos(n)}" y="63">${n}</text>`).join("")}</g></svg>`;
  }
  function markerEstimate(r){
    const reason={
      boundary:L("峰贴近坐标边界","Mode near axis boundary"),
      bandwidth:L("调整带宽后峰位移动超过 0.1","Mode shifted by > 0.1 after changing bandwidth"),
      negative:L("三点分解出现负枝长","Negative three-point component"),
      sparse:L("轴内有效位点少于 8 个","Fewer than 8 in-range values"),
      constant:L("轴内距离无变异","No variation in range"),
      coverage:L("轴内有效覆盖不足一半","Less than half in range"),
      few_complete:L("三对距离均在轴内的位点少于 8 个","Fewer than 8 complete in-range triples"),
      empty_draw:L("部分重抽样没有轴内数据","Some draws lacked in-range values")
    };
    const comps=r.components.map((c,i)=>panel(
      subhead(["AB","AO","BO"][i]+" · "+[[r.focal,r.sister],[r.focal,r.outgroup],[r.sister,r.outgroup]][i].join(" × ")+
        (c.flags.length?"  !":""))+
      markerProfile(c)+
      dataRow(L("有效 / 轴内 / 全部","Valid / in range / all"),[c.valid,c.within,c.total].map(number).join(" / "))+
      (c.mode==null?"":dataRow(L("峰位 ± 标准差","Mode ± SD"),val(c.mode)+" ± "+val(c.sd))+
      dataRow(L("带宽 h / 中位数","Bandwidth h / median"),val(c.bandwidth)+" / "+val(c.median))+
      dataRow(L("峰位 · 0.75h / 1.25h","Modes · 0.75h / 1.25h"),val(c.narrower)+" / "+val(c.wider))+
      dataRow(L("峰位 · 固定 h = 0.1","Mode · fixed h = 0.1"),val(c.reference)))+
      (c.flags.length?muted(c.flags.map(k=>reason[k]).join(" · ")):"")
    )).join("");
    dialog(L("分化对照 · 位点明细","Divergence · Marker details"),
      subhead("A · "+r.focal+"　　 B · "+r.sister+"　　 O · "+r.outgroup)+
      dataRow("AB + AO − BO",r.adjusted==null?"—":val(r.adjusted)+" ± "+val(r.sd))+
      dataRow(L("完整 / 均在轴内 / 总数","Complete / all in range / total"),[r.complete,r.shared,r.markers].map(number).join(" / "))+
      dataRow(L("有效联合重抽样","Joint draws"),r.draws+" / 400")+
      (r.draw_low==null?"":dataRow(L("重抽样第 2.5 与 97.5 百分位","Draws · 2.5th and 97.5th percentiles"),val(r.draw_low)+" / "+val(r.draw_high))+
      dataRow(L("出现负枝长的次数","Draws with a negative component"),r.negative_draws+" / "+r.draws))+
      (r.flags.length?notice(L("不参与次序判断 · ","Excluded from ordering · ")+r.flags.map(k=>reason[k]).join(" · ")):"")+
      muted(L("在 Ks 0–3 内按物种对选择带宽并寻找最高峰。各对单独排除缺失，重抽同一批位点时固定各自带宽。每张小图单独缩放高度，实线为当前峰，虚线为固定带宽 0.1 的对照。","Search Ks 0–3. Mask missing data and choose h per pair, holding h fixed over shared draws. Heights scale separately. Solid lines mark selected modes and dashed lines mark the h = 0.1 comparison."))+
      `<div class="ex-marker-profiles">${comps}</div>`+muted(L("共线性和单拷贝筛选可能带来偏倚。相邻基因可能连锁，请结合比对质量判断。","Synteny and single-copy selection can bias this panel. Check linkage and alignment quality.")),
      btn("branch-link",L("在树上查看分化节点","Show split on tree"),"atlas","ex-primary",`data-key="${attr(r.clade)}"`),"ex-markers");
  }
  function modeName(r){
    if(r.state==="mode")return val(r.position)+(r.persistent?L(" · 三档检出"," · 3 bandwidths"):L(" · 带宽敏感"," · sensitive"));
    if(r.state==="absent")return L("区间内无峰","No mode in range");
    if(r.state==="insufficient")return L("样本或变异不足","Too few or no variation");
    return L("无有效值可剔除","No valid values removed");
  }
  function omissionDetails(i){
    const d=S().omission,r=i?d.rows[i-1]:d.baseline,unit=V().mode==="blocks"?L("区块中位数","Block medians"):L("去重锚点","Unique anchors");
    dialog(i?L("剔除","Omit")+" · "+r.chromosome:L("未剔除","Full sample"),
      dataRow(L("统计单位","Unit"),unit)+dataRow(L("原始有效 / 缺失","Original valid / missing"),number(d.baseline.valid)+" / "+number(d.baseline.missing))+
      dataRow(L("剔除有效 / 缺失","Removed valid / missing"),number(r.removed)+" / "+number(r.removed_missing))+
      dataRow(L("保留有效 / 缺失","Kept valid / missing"),number(r.valid)+" / "+number(r.missing))+
      dataRow(L("横轴内有效值","Within axis"),number(r.axis))+
      dataRow("Ks "+V().window.map(val).join(" – "),number(r.hits)+" / "+number(r.valid)+(r.fraction!==null?" · "+(100*r.fraction).toFixed(2)+"%":""))+
      dataRow(L("检出情况","Detection"),modeName(r))+
      muted(L("分母是保留的全部有效值，含横轴右侧的值。比较只影响此页，未改动项目中的区块和假说。","Shares use all retained valid values, including those beyond the axis. Blocks and hypotheses remain unchanged.")));
  }
  function omissionPanel(d,v,a){
    return panel(subhead(L("逐条剔除染色体","Leave one sequence out"),ib("settings",L("调节带宽","Filters")))+
      `<h4>${esc(a.name)}</h4>`+tag(seriesName(a))+
      dataRow("Ks",v.window.map(val).join(" – "))+dataRow(L("原始峰位","Original mode"),modeName(d.baseline))+
      dataRow(L("检出峰 / 可评估","Mode / evaluable"),d.detected+" / "+d.evaluated)+
      dataRow(L("其中对带宽敏感","Of these, sensitive"),number(d.sensitive))+
      dataRow(L("样本或变异不足","Too few or no variation"),number(d.insufficient))+
      dataRow(L("无有效值可剔除","No valid values removed"),number(d.unrepresented))+
      (a.ks_subset?notice(L("只对已抽中的区块做检查。","Uses sampled blocks only.")):"")+
      btn("omit-toggle",L("返回原分布","Back to curves"),"ks","ex-stretch ex-primary"))+
      panel(subhead(L("怎么读","Interpretation"))+
      muted(L("每次剔除任一端涉及该染色体的全部观测。轴内至少 8 个有效值且有变异才参与统计。金色区域固定，只标出区间内最高的可报告峰。","Drop every observation touching one sequence. At least eight varying observations on axis are required. The tallest reported mode in the gold interval is marked."))+
      muted(L("三档检出表示两档相邻带宽在原峰附近一个带宽内也检出峰。各次剔除有大量重叠，检出比例不能当作置信度。","Both adjacent bandwidths must find a mode within one original bandwidth for the three-bandwidth label. The subsets overlap. Detection frequency is not a confidence level.")));
  }
  function locationChange(patch){
    return change({chart:"locations",locations:{...V().locations,page:1,...patch}});
  }
  function locationControls(s,q){
    const d=s.locations;
    return select("ex-loc-edge",s.location_branches.map(k=>[k,branchName({tips:k.split("|")})]),q.branch,L("变化分支","Branch"))+
      select("ex-loc-species",d.taxa.filter(t=>!t.problem).map(t=>[t.taxon,t.taxon+(t.out?L(" · 外群"," · OUT"):"")]),q.species,L("查看物种","Extant taxon"))+
      select("ex-loc-chr",[["",L("全部序列","All sequences")],...d.chromosomes],q.chromosome,L("按序列选成员","Filter members by sequence"))+
      btn("loc-options",q.separate?L("分开刻度","Split scales"):L("统一刻度","Shared scale"),"settings","ex-quiet")+
      btn("branch-link",L("树上定位","On tree"),"atlas","ex-quiet",`data-key="${attr(q.branch)}"`);
  }
  function locationPanel(s,q){
    const d=s.locations,t=d.taxa.find(x=>x.taxon===q.species);
    const gates=[["all",L("全部已核对家族","All matched families")]];
    if(s.has_tests)gates.push(["bh",L("家族 BH ≤ 0.05","Family BH ≤ 0.05")]);
    if(d.paired)gates.push(["paired",L("A、B 共同重建","In both fits")]);
    const roles={descendant:L("分支后代","Descendant"),sister:L("姐妹支系","Sister lineage"),other:L("分支之外","Other lineage")};
    const sign={both:L("扩张与收缩","Changed"),gain:L("仅扩张","Expansion"),loss:L("仅收缩","Contraction"),all:L("含不变家族","Include unchanged")};
    const where=q.chromosome+(q.start?" · "+number(q.start)+"–"+number(d.end):"");
    return panel(subhead(q.species+" · "+roles[t.scope],btn("loc-coverage",L("全表","Taxa"),"","ex-quiet"))+
      (t.out?tag(L("项目外类群","Study outgroup")):"")+
      (t.fitted?"":muted(L("未纳入 A 的拟合，仅作成员对照。","Outside fit A. Members are shown for comparison.")))+
      dataRow(L("定位 / 预期成员","Placed / expected"),number(t.placed)+" / "+number(t.expected))+
      dataRow(L("涉及家族","Families mapped"),number(t.families))+
      (t.origin==="marker_order"?muted(L("按样本内标记序位定位。无法确定次序的成员保留在分母中。序位不表示碱基距离。","Positions use marker order within this sample. The denominator includes unplaced members. Ranks do not measure physical distance.")):
        t.origin==="anchors"?notice(L("只有锚点位置。可在比较中补入规范坐标表。","Anchor positions only. Add a coordinate table to the comparison.")):
        muted(L("按物种和成员 ID 精确匹配。预期成员数取自通过筛选的 N0 家族。","Exact taxon and gene matches. The expected count comes from eligible N0 families.")))+
      field(L("图与成员共用的家族范围","Family set for map and list"),select("ex-loc-gate",gates,q.gate,L("家族筛选","Family set")))+
      (q.gate==="bh"?notice(L("BH 调整针对全家族，不表示特定分支显著。","BH applies to family-level tests across the full tree.")):"")+
      (q.gate==="paired"?muted(L("方向以 A 为准。点成员可核对 B。","Direction is from A. Open a member to see B.")):"")+
      (d.seq_pages>1?dataRow(L("图页","Page"),d.seq_page+" / "+d.seq_pages)+copyPager("loc-seq-page",d.seq_page,d.seq_pages):""))+
      panel(subhead(L("定位成员","Mapped members"),btn("loc-find",L("检索","Find"),"","ex-quiet"))+
      (where?btn("loc-clear",where+" ×","","ex-band"):"")+
      (q.query?btn("loc-reset",q.query+" ×","","ex-band"):"")+
      field(L("只筛下方名单","Filter list only"),select("ex-loc-sign",Object.entries(sign),q.direction,L("变化方向","Direction")))+
      dataRow(L("成员数","Members"),number(d.total))+
      d.rows.map((r,i)=>stepCard(r.gene,r.chromosome+" · "+number(r.rank)+"　"+r.family+"　"+(r.change>0?"+":"")+r.change,"loc-gene",i)).join("")+
      (d.pages>1?copyPager("loc-page",q.page,d.pages):"")+
      (d.total?"":muted(L("当前条件下无已定位成员。可放宽筛选。","No mapped members with these filters."))))+
      panel(subhead(L("怎样读图","Interpretation"))+
      muted(L("上方统计扩张家族成员，下方统计收缩家族成员。坐标按基因序号等宽分箱，未按 Ks 或区块筛选。没有定位的区域不代表丢失。","Bars count members of expanded families above and contracted families below. Bins use ranks, independent of Ks and block filters. A gap does not imply loss."))+
      (q.separate?notice(L("上下使用独立刻度，不宜直接比较高度。","Bar heights use separate scales.")):""));
  }
  function locationDialog(){
    const q=V().locations,d=S().locations;
    dialog(L("染色体分箱与刻度","Sequence bins and scales"),
      field(L("每个区间的基因序号数","Ranks per bin"),select("ex-loc-size",
        [["",L("自动 · ","Auto · ")+number(d.minimum)],...[10,20,50,100,200,500,1000,2000].filter(x=>x>=d.minimum).map(x=>[String(x),number(x)])],
        q.size>=d.minimum?String(q.size):"",L("区间宽度","Bin width")))+
      field(L("扩张与收缩","Expansions and contractions"),select("ex-loc-scale",[["0",L("共用刻度","Shared scale")],["1",L("各方向分别放大","Separate scales")]],
        q.separate?"1":"0",L("柱高","Bar scale")))+
      field(L("染色体顺序","Sequence order"),select("ex-loc-order",[["1",L("按编号排序","Natural sort")],["0",L("保留原顺序","Input order")]],
        q.natural?"1":"0",L("顺序","Order")))+
      muted(L("为保持可读性，宽度至少为 "+number(d.minimum)+"。换物种时按其最长序列重新检查。","Current minimum is "+number(d.minimum)+" ranks, recalculated for the longest sequence on switching taxa.")),
      btn("loc-style",L("应用","Apply"),"locations","ex-primary"));
  }
  function locationCoverage(){
    const d=S().locations;
    const labels={lens:L("长度表冲突","Lens mismatch"),collision:L("同序号多 ID","Duplicate rank"),
      anchor:L("锚点坐标冲突","Anchor conflict"),size:L("超出规模","Too large"),coordinates:L("坐标表不符","Coordinate mismatch"),
      missing:L("没有坐标","No coordinates"),unmatched:L("ID 未匹配","IDs unmatched")};
    dialog(L("各物种的成员覆盖","Placement by taxon"),
      muted(L("分母为各物种在当前家族集合中的全部成员。灰色行保留未能定位的原因。","Denominators include all observed members per taxon in the current family set. Unmapped taxa retain the reason."))+
      d.taxa.map(t=>t.problem?muted(t.taxon+" · "+labels[t.problem]+" · "+number(t.expected)):
        stepCard(t.taxon+(t.out?L(" · 外群"," · OUT"):"")+"　"+number(t.placed)+" / "+number(t.expected),
          (t.origin==="marker_order"?L("标记序位","Marker order"):t.origin==="anchors"?L("仅锚点","Anchors"):L("坐标表","Coordinates"))+"　"+L("扩张 ","Expanded ")+number(t.gain)+"　"+L("收缩 ","Contracted ")+number(t.loss),
          "loc-species",t.taxon)).join(""));
  }
  function locationGene(i){
    const d=S().locations,q=V().locations,r=d.rows[i];
    const id=`data-key="${i}"`;
    const delta=n=>n>0?"+"+n:String(n);
    dialog(r.gene,
      subhead(q.species+" · "+r.chromosome+" · "+L("序号 ","Rank ")+number(r.rank))+
      dataRow(L("家族","Family"),r.family)+dataRow(L("分支","Branch"),branchName({tips:q.branch.split("|")}))+
      dataRow(L("亲节点 → 子节点","Parent → child"),r.parent+" → "+r.child+"  ("+delta(r.change)+")")+
      (d.paired?dataRow(L("拟合 B 变化","Change in B"),r.secondary==null?L("未重建","Not reconstructed"):delta(r.secondary)):"")+
      (r.adjusted==null?"":dataRow(L("家族 BH 调整值","Family BH-adjusted P"),probability(r.adjusted)))+
      notice(L("拷贝数变化属于整个家族。这里定位的是该家族的现生成员，不能确定哪一份拷贝在当时发生变化。","Change belongs to the family. This position identifies an extant member. It cannot tell which particular copy changed on that branch.")),
      (r.anchored?btn("loc-locus",L("局部共线","Local synteny"),"locus","ex-quiet",id):"")+
      btn("loc-copies",L("查看成员","Members"),"copies","",id)+
      btn("loc-trace",L("树上追踪","Trace on tree"),"families","ex-primary",id));
  }
  function refitChange(set){
    return change({chart:"refit",refit:{...V().refit,page:1,...set}});
  }
  const refitLabels=()=>({
    different:L("变化值不同","Different changes"),switch:L("有变化 ↔ 无变化","On / off"),
    reverse:L("扩张 ↔ 收缩","Reversed"),magnitude:L("仅幅度不同","Size only"),
    equal:L("变化值相同","Same changes"),common:L("全部配对","All paired"),
    only_a:L("仅 A 重建","Fit A only"),only_b:L("仅 B 重建","Fit B only"),all:L("全部家族","All families")
  });
  function zeroCheck(d){
    if(!d?.reported_zero)return "";
    const n=d.bh_sensitivity;
    return notice(L("报告 P = 0 的家族有 ","Reported zero P values · ")+number(d.reported_zero)+
      (n==null?L("。无正值可供比较。"," · no positive value for comparison."):
      L("。若仅将零值改为最小正值 ",". Raising zeros to the smallest positive P (")+probability(d.positive_min)+
      L("，BH ≤ 0.05 的家族数从 ",") changes the BH ≤ 0.05 count from ")+number(d.bh_hits)+
      L(" 变为 "," to ")+number(n)+L("。仅作敏感性检查，原始筛选不变。",". Sensitivity only. Filters use original values.")));
  }
  function refitPanel(d,q){
    const r=d.edge,labels=refitLabels(),totals={"all":d.shared+d.only_a+d.only_b,"common":d.shared,"different":d.shared-r.equal,
      equal:r.equal,switch:r.switch,reverse:r.reverse,magnitude:r.magnitude,only_a:d.only_a,only_b:d.only_b};
    if(d.screen){
      labels.bh_switch=L("家族 BH 过线状态不同","BH status changed");
      totals.bh_switch=d.screen.bh_changed;
      labels.bh_both=L("BH · 两次均过线","BH · both");
      labels.bh_only_a=L("BH · 仅 A 过线","BH · A only");
      labels.bh_only_b=L("BH · 仅 B 过线","BH · B only");
      labels.bh_neither=L("BH · 两次均未过线","BH · neither");
      Object.assign(totals,{bh_both:d.screen.both,bh_only_a:d.screen.a_only,bh_only_b:d.screen.b_only,
                            bh_neither:d.shared-d.screen.both-d.screen.bh_changed});
    }
    const showTests=q.subset.startsWith("bh_");
    const counts=(a,b)=>"+"+number(a)+" / −"+number(b);
    const delta=m=>!m?"—":m.parent+" → "+m.child;
    return panel(subhead(L("两次拟合","Compare fits"))+
      dataRow("A · "+L("全树","Full tree"),number(d.families_a))+
      dataRow("B · "+d.name,number(d.families_b))+
      dataRow(L("B 配套时间树","Clock for fit B"),d.clock==="comparison"?L("B · 对照树","B · comparison"):L("A · 主树","A · primary"))+
      (d.clock==="comparison"?stepCard(L("两套定年","Clock sensitivity"),L("检查先验与节点年龄","Inspect priors and node ages"),"age-clade",r.parent):"")+
      (d.omitted.length?dataRow(L("B 未纳入","Omitted in B"),d.omitted.join(", ")):"")+
      dataRow(L("共同重建","Paired families"),number(d.shared))+
      (d.screen?dataRow(L("家族 BH 过线状态不同","BH status changed"),number(d.screen.bh_changed))+
        `<details class="ex-test-detail"><summary>${L("检查家族检验的稳定性","Check family tests")}</summary>`+
        dataRow(L("P 值不同","Different P values"),number(d.screen.changed))+
        dataRow(L("仅一侧报告为零","Zero in one fit"),number(d.screen.zero_changed))+
        dataRow(L("两侧 BH ≤ 0.05","Both BH ≤ 0.05"),number(d.screen.both))+
        dataRow(L("仅 A / 仅 B 过线","Only A / only B"),number(d.screen.a_only)+" / "+number(d.screen.b_only))+
        muted(L("上面只计配对家族。下方检查各次拟合的完整检验表。原始 P 值的模拟误差会影响筛选。",
          "Paired counts above. Each diagnostic below uses all tests in its own fit. Simulation noise may affect filters."))+
        (S().test_info?.reported_zero?tag("A")+zeroCheck(S().test_info):"")+
        (d.tests_b?.reported_zero?tag("B")+zeroCheck(d.tests_b):"")+"</details>":"")+
      muted(d.same_source?L("原始家族表摘要相同，配对家族在共同物种的末端计数一致。","Input digests and shared tip counts agree."):
        L("配对家族的末端计数一致，请另核对家族定义。","Shared tip counts agree. Verify the family definitions.")))+
      panel(subhead(branchName({tips:r.branch.split("|")}),ib("branch-link",L("树上定位","On tree"),"atlas",`data-key="${attr(r.branch)}"`))+
        dataRow(L("A 全部","A all"),counts(...r.all_a))+dataRow(L("B 全部","B all"),counts(...r.all_b))+
        dataRow(L("A 配对","A paired"),counts(r.a_up,r.a_down))+dataRow(L("B 配对","B paired"),counts(r.b_up,r.b_down))+
        (r.length_a_ma!=null&&d.clock==="comparison"?dataRow(L("参考枝长 A / B","Duration A / B"),val(r.length_a_ma)+" / "+val(r.length_b_ma)+" Ma"):"")+
        muted(L("上两行各用本次全部重建家族。下两行与图中配对分母一致。","The first two rows use all reconstructed families per fit. The final two match the paired counts plotted.")))+
      panel(subhead(L("追查家族","Inspect families"),ib("refit-find",L("检索家族","Find family"),"settings"))+
        select("ex-refit-filter",Object.entries(labels).map(([k,l])=>[k,l+" · "+number(totals[k])]),q.subset,L("筛选","Filter"))+
        (q.query?btn("refit-reset",q.query+" ×","","ex-band"):"")+
        muted(number(d.total)+(showTests?L(" 个配对家族 · BH 调整值"," paired families · BH-adjusted P"):
          L(" 条 · 亲节点 → 子节点"," · parent → child")))+
        d.family_rows.map((f,i)=>stepCard(f.family,showTests?
          "A  "+probability(f.a.adjusted)+"　 B  "+probability(f.b.adjusted):
          "A  "+delta(f.a)+"　 B  "+delta(f.b),"refit-family",i)).join("")+
        (d.family_pages>1?copyPager("refit-page",q.page,d.family_pages):"")+
        muted(L("空白表示本次未重建。导出的 TSV 为本分支两次重建家族的并集。背景、参数和取样均可能影响结果。","Blanks indicate missing estimates. TSV includes the union for this edge. Sampling, background and settings may all matter.")));
  }
  function refitFamily(i){
    const f=S().refit.family_rows[i];
    const details=(n,a)=>panel(subhead(n)+(a?
      dataRow(L("亲节点 → 子节点","Parent → child"),a.parent+" → "+a.child)+
      dataRow(L("拷贝变化","Copy change"),(a.change>0?"+":"")+a.change)+
      (a.p!=null?dataRow(L("家族 P / BH","Family P / BH"),probability(a.p)+" / "+probability(a.adjusted)):""):
      muted(L("该次未重建","Not reconstructed in this fit"))));
    dialog(f.family,muted(refitLabels()[f.kind]+" · "+S().refit.edge.branch)+details("A",f.a)+details("B",f.b)+
      muted(L("BH 校正在各自的全部已检验家族内进行。不能据此判断某个分支显著。","BH uses the full family test set in each fit. This is not a branch test.")),
      f.a?btn("refit-trace",L("在 A 树追踪","Trace on tree A"),"families","ex-primary",`data-key="${attr(f.family)}"`):"");
  }
  function paintMode(s,v){
    if(!s.paintable)return s.paint_issue==="no_track"?"":notice(L(
      "要按参考区块组上色，请使用同一注释版本的 lens 和从 1 开始的基因序号核型，核对染色体名称与区间。",
      "Group projection requires a matched lens and 1-based gene-order intervals. Check names and endpoints."));
    const mode=field(L("色带来源","Color by"),select("ex-paint-mode",[
      ["chromosomes",L("参考染色体","Reference chromosomes")],
      ["groups",L("参考区块组 · 锚点投射","Group labels via anchors")]
    ],v.paint_mode,L("色带来源","Color by")));
    if(v.paint_mode!=="groups")return mode;
    return mode+`<div class="ex-grid">${field(L("最少锚点","Min anchors"),input("ex-run-min",v.paint_min,"number","required min=2 max=1000 step=1"))}
      ${field(L("最大序号步长","Max step"),input("ex-run-gap",v.paint_gap,"number","required min=1 max=10000 step=1"))}</div>`+
      btn("apply-runs",L("重新投射","Reproject"),"","ex-stretch")+
      muted(L("仅连接同一区块内同向、同一注释区间的锚点。两侧均限步长，重复序号断开，不补齐空白。核对参考与核型的注释版本。",
        "Use monotone anchors in one block and interval. Both axes must pass. Ties break runs. No extrapolation. Check annotation versions."));
  }
  function boundaryPanel(j){
    const edge=j.selected;
    const nav=(kind,k,n)=>`<div class="ex-pager">${btn(kind,"‹","","",`data-key="${k-1}" ${k<=1?"disabled":""}`)}
      ${number(k)} / ${number(n)}${btn(kind,"›","","",`data-key="${k+1}" ${k>=n?"disabled":""}`)}</div>`;
    return panel(subhead(L("参考边界","Boundary"),tag(edge.chrom))+
      dataRow(edge.left+" / "+edge.right,number(edge.x)+" – "+number(edge.y))+
      nav("boundary-step",edge.id,j.total)+
      dataRow(L("连续跨界区块","Direct crossings"),number(edge.count))+
      (edge.gaps?dataRow(L("另有未注释锚点隔开","Separate gap cases"),number(edge.gaps))+
        notice(L("琥珀色锚点位于未注释的参考间隙，另表保留，不计入连续跨界。","Amber anchors fall in unlabeled reference gaps. These rows stay separate from direct counts.")):"")+
      (!edge.eligible?notice(L("参考区块间隔已超过最大序号步长。","The source gap exceeds the current step limit.")):"")+
      muted(L("同一区块内连续两个锚点段分别落在相邻区块组。两侧都必须达到最少锚点数。零支持也可能来自断裂、过滤或注释不全。",
        "Two consecutive runs in one block must pass on opposite sides. Gaps or filtering can also yield zero support."))+
      (j.pages>1?nav("boundary-page",j.page,j.pages):"")+
      j.rows.map((r,i)=>!["span","gap"].includes(r.state)?"":stepCard(r.target+" · "+r.chrom+"  #"+r.block+(r.gap?L(" · 间隙"," · gap"):""),
        r.before+" → "+r.after+"  ·  "+number(r.start)+" – "+number(r.end),"boundary-open",String(i))).join(""));
  }
  function palChange(patch){
    return change({chart:"paralogs",paralogs:{...V().paralogs,pair_page:1,...patch}});
  }
  function palSubsets(d){
    const list=[
      ["descendant",L("至少一个后代命中","Any descendant")],
      ["shared",L("至少两个后代命中","At least two descendants")],
      ["all_descendants",L("所有后代均命中","All descendants")],
      ["controls",L("分支外有命中","Outside clade")],
      ["paired",L("有同家族自比锚点","Any within-family pair")],
      ["all",L("全部根层家族","All root HOGs")]
    ];
    return list.map(([k,l])=>[k,l+" · "+number(d.sizes[k])]);
  }
  function palChanges(){
    return [["all",L("不限分支变化","Any change")],["gain",L("拷贝数增加","Increased")],["loss",L("拷贝数减少","Decreased")],
      ["flat",L("拷贝数不变","Unchanged")],["unlinked",L("无配套变化值","No matched estimate")]];
  }
  function palReason(code){
    return ({coordinates:L("基因 ID 与坐标存在冲突","Inconsistent gene coordinates"),
      method:L("与来源的 Ks 方法不同","Different Ks method"),
      choose:L("有多组自比对，请选一组","Choose one self-comparison"),
      missing:L("缺少含基因 ID 的自比区块","No self blocks with gene IDs")})[code]||"";
  }
  function palInputs(d){
    dialog(L("哪些自比对可以比较","Check self-comparisons"),
      muted(L("选定假说的自比对固定。每个物种使用一份同方法的原始自比锚点，先按区块长度与 P 值过滤，再按基因 ID 对去重。",
        "The event source is fixed. One self-comparison per species with the same Ks method. Block filters precede pair deduplication."))+
      d.taxa.map((r,i)=>panel(subhead(r.taxon,tag(r.source?L("区间来源","Source"):r.outgroup?L("外群","Outgroup"):r.role==="descendant"?L("分支内","Focal"):L("对照","Control")))+
        (r.options.length>1&&!r.source?select("ex-pal-source-"+i,[["",L("暂不纳入","Leave out")],...r.options],r.name,r.taxon):r.name?muted(r.name):"")+
        (r.reason?notice(palReason(r.reason)):
          dataRow(L("锚点 ID 与成员表匹配","Matched IDs"),number(r.matched)+" / "+number(r.members))+
          dataRow(L("自连 / 重复锚点行","Self / redundant rows"),number(r.diagonal)+" / "+number(r.duplicates))+
          dataRow(L("唯一无序对","Distinct pairs"),number(r.unique))+
          dataRow(L("成员缺失 / 分属不同家族","Unmatched / different HOGs"),number(r.unmatched)+" / "+number(r.different))+
          dataRow(L("同家族 · 命中 / 有值 / 全部","In HOG · hit / scored / all"),[r.hits,r.scored,r.within].map(number).join(" / "))+
          dataRow(L("未抽中 / 无有效值","Unsampled / unestimated"),number(r.unsampled)+" / "+number(r.unestimated))+
          (r.subset?notice(L("这组 Ks 经抽样。","Sampled Ks.")):"")))).join("")+
      muted(L("仅接受根层 N0.tsv 的精确成员 ID。若某条序列没有对应关系，请先核对基因注释版本和 OrthoFinder 的物种前缀。",
        "Exact member IDs from the root N0.tsv are required. Check annotations and species prefixes when links are missing.")),
      btn("pal-apply",L("应用来源","Apply"),"paralogs","ex-primary"));
  }
  function palCohorts(){
    return {outside:L("分支外全部物种","All non-descendants"),outgroups:L("分支外的项目外群","Outgroups outside clade"),
      sisters:L("姐妹类群","Sister taxa"),custom:L("自选对照","Custom controls")};
  }
  function palClasses(){
    return {all:L("不限对照结果","Any control result"),hit:L("至少一个对照命中","Any control hit"),
      complete:L("无命中 · 对照数据完整","No hit · complete scores"),
      incomplete:L("无命中 · 各对照可测，部分缺值","No hit · all taxa, some missing pairs"),
      some:L("无命中 · 部分对照可测","No hit · some taxa scored"),
      none:L("未测得 · 有多拷贝对照","No scores · multiple copies"),
      few:L("无法配对 · 各对照不足两份","No pairs · all below two copies"),
      unavailable:L("缺少对照","Controls unavailable")};
  }
  function palCohortDialog(d,q){
    const rows=d.taxa.filter(t=>t.role!=="descendant");
    dialog(L("核查分支外对照","Check controls outside the clade"),
      field(L("对照范围","Controls"),select("ex-pal-cohort",Object.entries(palCohorts()),q.controls,L("对照范围","Control set")))+
      muted(L("姐妹类群取自树上同一父节点的其余后代，也可能包含项目外群。单独勾选物种即可切换到自选。图中角色前的 + 表示选中。","Sisters are the other tips below the parent and may include project outgroups. Check individual taxa to customize. + before a role marks a control."))+
      `<div class="ex-grid ex-out" id="ex-pal-controls">${rows.map(t=>`<label class="ex-check">
        <input type="checkbox" value="${attr(t.taxon)}" ${t.control?"checked":""}><span>${esc(t.taxon)}
        <small>${esc([t.outgroup?L("外群","OUT"):"",t.sister?L("姐妹群","Sister"):"",t.reason?palReason(t.reason):t.subset?L("抽样","Sampled"):""].filter(Boolean).join(" · "))}</small></span></label>`).join("")}</div>`+
      notice(L("保留缺失来源的物种，以免把缺值当成区间外。更换对照范围会清除对照结果筛选，不会改动项目外群、树根或 CAFE5。","Keep taxa with missing runs to expose gaps. A new control set clears the control result filter and leaves the project outgroups, root and CAFE5 unchanged."))+
      subhead(L("如何读六类结果","Reading the six classes"))+
      muted(L("先看有无任何命中。其余家族按可测程度划分。一个对照至少有一对保留的同家族锚点具有有效 Ks，才算这个对照可测。数据完整要求每个选中对照都可测，且所有保留的同家族基因对都具备有效 Ks。","Hits take priority. A scored tip has at least one retained within-family pair with a valid Ks. Complete scores require a score in every control and no missing Ks among retained pairs."))+
      muted(L("不足两份与有多拷贝却无有效值分别记录。这里的完整性只涉及这些锚点。所有对照值都在区间外也不能排除经历过复制。","Low copy counts are distinct from multiple copies without estimates. Completeness refers only to retained pairs. Values outside a raw Ks window cannot exclude duplication.")),
      btn("pal-cohort-apply",L("应用对照","Apply controls"),"contrast","ex-primary"));
    const group=$("ex-pal-cohort"),boxes=[...$("ex-pal-controls").querySelectorAll("input")];
    boxes.forEach(box=>box.onchange=()=>{group.value="custom"});
    group.onchange=()=>{if(group.value!=="custom")boxes.forEach((box,i)=>{
      box.checked=group.value==="outside"||(group.value==="sisters"?rows[i].sister:rows[i].outgroup);
    })};
  }
  function palAudit(d,q){
    const a=d.audit,classes=palClasses();
    const choices=Object.entries(classes).filter(([code])=>code!=="unavailable")
      .map(([code,title])=>[code,title+" · "+number(code==="all"?a.before:a.counts[code])]);
    const label=a.invalid.length?L("对照物种已不在分支外，需重新选择","Review controls after a clade change"):
      a.controls.length?a.controls.length<4?a.controls.join(" · "):number(a.controls.length)+L(" 个对照"," controls"):
        L("该范围没有对照物种","No controls in this set");
    return panel(stepCard(L("核查对照 · ","Controls · ")+palCohorts()[q.controls],label,"pal-cohort","")+
      (a.controls.length?select("ex-pal-grade",choices,q.control_state,L("按对照结果筛选","Control result"))+
        dataRow(L("无命中且数据完整 / 无命中","Complete / no hits"),
          number(a.counts.complete)+" / "+number(a.before-a.counts.hit))+
        muted(L("分母取上方筛选后、对照筛选前的无命中家族。点击图中第二行可筛选，再点取消。","Among families without a control hit, before the control filter. Select a class in row two to toggle it.")):
        notice(L("请另选对照。无对照不能视为无命中。","Select other controls. Missing controls cannot count as no hits.")))+
      (q.subset!=="all_descendants"||q.query||q.change!=="all"?
        btn("pal-every",L("查看所有后代均命中的家族","Show all families hitting every descendant"),"contrast","ex-stretch"):""));
  }
  function palPanel(d,q){
    const r=d.selected,t=d.taxa.find(a=>a.taxon===q.species);
    const jump=d.taxa.map(a=>[a.taxon,a.taxon+(a.outgroup?L(" · 外群"," · OUT"):"")]);
    const note={no_pair:L("该家族有多个成员，过滤后未见同家族自比锚点。","Multiple members, no retained pair."),
      single:L("该物种在成员表中不足两个拷贝。","Fewer than two members recorded."),
      unsampled:L("这些锚点均未抽中。","No pair was sampled."),
      unestimated:L("抽中或提供的锚点没有有效 Ks。","No valid pairwise Ks."),
      partial:L("有未测定基因对。有效值均在区间外。","Incomplete. Scores lie outside the interval."),
      outside:L("有效值均在区间外。","All scores lie outside the interval.")};
    const x=d.taxa.filter(a=>a.reason);
    let out=panel(subhead(d.name+" · "+L("单对 Ks","Pairwise Ks"),
        ib("contrast",L("分支对照","Contrasts"),"contrast",`data-key="${attr(d.name)}"`))+
      dataRow(d.method,d.interval.map(val).join(" – "))+select("ex-pal-subset",palSubsets(d),q.subset,L("范围","Scope"))+
      (d.linked?select("ex-pal-change",palChanges(),q.change,L("目标分支","Focal branch")):"")+
      (q.query?btn("pal-clear",q.query+" ×","","ex-band"):"")+
      subhead(number(d.total)+L(" 个家族"," families"),d.pages>1?copyPager("pal-page",q.page,d.pages):"")+
      (d.seq_pages>1?subhead(L("物种列","Species"),copyPager("pal-seq-page",q.seq_page,d.seq_pages)):"")+
      select("ex-pal-species",jump,q.species,L("选择物种","Species"))+
      (x.length?btn("pal-inputs",L("有 ","Review ")+x.length+L(" 个物种待核对"," taxa"),"settings","ex-stretch"):""));
    out+=palAudit(d,q);
    if(r){
      const c=r.cell;
      const delta=f=>f?.child==null?String(f?.change??"—"):f.parent+" → "+f.child;
      const states={unsampled:L("未抽中","Not sampled"),unestimated:L("无有效值","Unestimated"),outside:L("区间外","Outside"),hit:L("命中","In window")};
      out+=panel(subhead(r.family,tag(q.species))+
        dataRow(L("当前物种拷贝","Copies here"),number(c.copies))+
        (t.reason?notice(palReason(t.reason)):
          dataRow(L("命中 / 有效 / 同家族","Hit / scored / within HOG"),[c.hits,c.scored,c.pairs].map(number).join(" / "))+
          (c.unsampled||c.unestimated?dataRow(L("未抽中 / 无有效值","Unsampled / unestimated"),c.unsampled+" / "+c.unestimated):"")+
          (note[c.state]?muted(note[c.state]):""))+
        r.details.map((a,i)=>stepCard(a.gene1+" ↔ "+a.gene2,"#"+a.block+" · Ks "+val(a.ks)+" · "+states[a.state],"pal-link",i)).join("")+
        (d.pair_pages>1?copyPager("pal-pair-page",q.pair_page,d.pair_pages):"")+
        btn("pal-copies",L("查看全部家族成员","All family members"),"copies","ex-stretch")+
        (r?.details?.length?btn("grid-from-pal",L("家族锚点矩阵","Family anchor matrix"),"copies","ex-quiet ex-stretch"):"")+
        (S().tree_for_anchor?btn("ct-from-anchor",L("在拷贝树上核对","Inspect on gene tree"),"copytree","ex-stretch"):"")+
        window.EvolutionCopies.kitButton());
      out+=panel(subhead(L("目标分支","Focal branch"),ib("branch-link",L("查看分支","On tree"),"atlas",`data-key="${attr(d.branch)}"`))+
        dataRow(L("后代命中物种","Descendants with hits"),r.descendants+" / "+d.descendants)+
        dataRow(L("分支外命中物种","Other taxa with hits"),number(r.controls))+
        dataRow(L("选中对照 · 有值 / 总数","Scored / selected controls"),r.control_scored+" / "+r.control_n)+
        muted(palClasses()[r.control_class])+
        (r.fit?stepCard(L("沿树追踪拷贝数","Trace changes"),"CAFE5 · "+delta(r.fit),"pal-fit",0):
          muted(L("此分支没有对应的家族重建值。","No matched branch estimate.")))+
        (r.refit?stepCard(L("核查第二次拟合","Inspect fit B"),"B · "+delta(r.refit),"pal-refit",0):""));
    }else out+=panel(muted(L("当前没有匹配家族。可以先查看所有家族和数据覆盖。","No matches. Try all families and check coverage.")));
    return out+panel(subhead(L("解读限制","Interpretation"))+
      muted(L("使用未校正速率的单对 Ks。多拷贝家族有更多配对机会。抽样、注释缺失和不同谱系的速率差异都会影响命中数。",
              "Raw pairwise Ks. Large families have more opportunities for pairs. Sampling, annotations and lineage rates matter."))+
      muted(L("这里能追查现生基因。不能据此认定某次加倍导致某个家族扩张。","Extant links alone cannot attribute a family change to a specific duplication.")));
  }
  function profileSources(){
    const t=S().tree_profiles;
    const states={choose:L("请选择一组","Choose a run"),incompatible:L("方法或单位不同","Other method or unit"),
      empty:L("无有效估值","No valid Ks"),absent:L("没有自比数据","No self run"),off_axis:L("全部在横轴外","Outside the axis")};
    dialog(L("综合树的自比来源","Self comparisons on the tree")+" · "+t.name,
      muted(L("锁定假说的原始来源。每个对照物种只显示一种相同估计列和统计单位的结果。多组可选时，不会自动挑选最高峰。","The original self run is pinned. Select at most one matching estimator and unit per control. Multiple runs are never ranked by peak height."))+
      `<div class="ex-grid">${t.rows.map((r,i)=>field((r.outgroup?"OUT · ":"")+r.taxon+(r.focal?L(" · 来源"," · Source"):""),
        !r.focal&&r.choices.length>1?select("ex-profile-"+i,[["",L("暂不显示","Leave blank")],...r.choices],r.series,r.taxon):
        muted([r.series,states[r.status]||(r.valid?number(r.hits)+" / "+number(r.valid):""),r.visible?"":L("已隐藏","Hidden")].filter(Boolean).join(" · ")))).join("")}</div>`,
      btn("tree-sources-set",L("应用","Apply"),"","ex-primary"),"ex-large");
  }
  function profilePanel(t){
    const valid=t.rows.filter(r=>r.visible&&r.valid).length,missing=t.rows.some(r=>r.visible&&r.status==="choose");
    return panel(subhead(L("树旁自比 Ks","Self Ks on tree"),ib("tree-sources",L("核对来源","Review sources"),"settings"))+
      dataRow(t.name,t.interval.map(val).join("–"))+
      dataRow(L("有值 / 已显示物种","Scored / shown taxa"),valid+" / "+t.rows.filter(r=>r.visible).length)+
      muted(t.method+" · "+t.unit+" · "+L("区间内 / 全部有效，含轴外值。星号为抽样。原始 Ks 未做速率校正。","Hits / all valid observations including off-axis values. * denotes sampling. Raw Ks is uncorrected."))+
      (missing?btn("tree-sources",L("选择有多组自比的物种","Choose between runs"),"settings","ex-quiet ex-stretch"):"")+
      btn("contrast",L("查看分支对照","Branch contrasts"),"contrast","ex-quiet ex-stretch",`data-key="${attr(t.name)}"`));
  }
  function probePanel(rs,v){
    const p=rs.probe,b=p.trials[0];
    return panel(subhead(L("局部外群敏感性","Local outgroup sensitivity"))+
      field(L("核查分支","Inspect edge"),select("ex-probe-edge",p.overview.map((r,i)=>[String(i),i+" · "+branchName({tips:r.name.split("|")})]),String(p.edge),L("分支","Branch")))+
      muted(v.rate_series+" · Ks "+v.window.map(val).join("–")+" · n = "+number(rs.window_hits))+
      dataRow(L("两端吻合","Between splits"),number(b.between))+
      dataRow(L("边界不完整","Open boundary"),number(b.open))+
      dataRow(L("存在反向次序","Opposite order"),number(b.conflict))+
      dataRow(L("不可用 / 全部重抽","Invalid / draws"),b.invalid+" / "+p.draws)+
      dataRow(L("预先排除的三元组","QC exclusions"),number(p.flagged))+
      stepCard(L("查看这条分支","See this branch"),branchName({tips:v.rate_edge.split("|")}),"branch-link",v.rate_edge))+
      panel(subhead(L("改变 / 共同有效","Changed / paired"))+
      (p.pages>1?field(L("外群页","Outgroup page"),select("ex-probe-page",Array.from({length:p.pages},(_,i)=>[String(i+1),(i+1)+" / "+p.pages]),String(v.rate_probe_page),L("页","Page"))):"")+
      p.trials.map((t,i)=>stepCard(t.omit?L("停用 ","Omit ")+t.omit:L("全部保留","All eligible trios"),
        (i?(t.paired?t.changed+" / "+t.paired:L("无共同有效重抽","No valid pairs")):b.trios+L(" 组三元组"," trios"))+
        (t.lost.length?L(" · 缺 "+t.lost.length+" 个节点"," · "+t.lost.length+" lost nodes"):""),"rate-trial",i)).join("")+
      muted(L("只移除该物种用作局部外群的记录。树、其他角色和自比区间不变。每次以同一组位点重抽后的分化峰核对次序。","Remove trios using this taxon as O only. Keep its other roles, the tree and the self window fixed. Compare point estimates per joint locus draw.")))+
      panel(subhead(L("如何解读","Interpretation"))+
      muted(L("两端吻合要求该枝所有子节点估值低于区间，所有父节点估值高于区间，且沿途无反向次序。区间重叠或缺少边界时保留未解。","A bracket requires every estimate at the child below the window and at the parent above it, with no contrary order on the path."))+
      notice(L("频数只描述给定位点下的敏感性，不代表加倍概率。","These frequencies describe sensitivity within the marker panel. They are not probabilities of duplication.")));
  }
  function probeDetails(key){
    const v=V(),p=S().rates.probe,t=p.trials[key],base=p.trials[0];
    const labels=[L("两端吻合","Between"),L("未解","Open"),L("冲突","Opposite")];
    const items=t.omit&&t.paired?`<div class="ex-scroll"><table><thead><tr>
      <th>${L("原始 ↓　停用后 →","All ↓　Omitted →")}</th>${labels.map(x=>`<th>${x}</th>`).join("")}</tr></thead>
      <tbody>${t.cross.map((a,i)=>`<tr><th>${labels[i]}</th>${a.map(x=>`<td>${number(x)}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`:"";
    dialog(t.omit?L("停用局部外群 · ","Omit local outgroup · ")+t.omit:L("全部有效三元组","All eligible trios"),
      muted(v.rate_series+" · Ks "+v.window.map(val).join("–")+" · "+branchName({tips:v.rate_edge.split("|")}))+
      dataRow(L("保留三元组 / 全部合格","Retained / eligible trios"),t.trios+" / "+base.trios)+
      dataRow(L("子 / 父节点三元组","Child / parent trios"),t.child+" / "+t.parent)+
      dataRow(L("重抽缺值 / 非缺失但有负分量","Missing / negative when complete"),t.empty+" / "+t.negative)+
      dataRow(L("两端吻合 / 未解 / 冲突 / 不可用","Between / open / opposite / invalid"),[t.between,t.open,t.conflict,t.invalid].join(" / "))+
      (t.lost.length?muted(L("失去全部三元组的节点　","Splits with no trios left  ")+t.lost.map(i=>branchName({tips:p.overview[i].name.split("|")})).join(" · ")):"")+
      (t.omit?dataRow(L("改变 / 共同有效","Changed / paired"),t.paired?t.changed+" / "+t.paired:"—"):"")+items+
      muted(L("若没有保留任何三元组，整组不可用。有保留记录时，任一三元组缺值或分解出负分量则该次不可用。只对双方均有效的相同轮次计改变。","A draw needs at least one trio and finite, nonnegative components for every retained trio. Changes use draws valid for both scenarios.")),
      btn("close",L("返回","Back"),"","ex-primary"));
  }
  function inspect(){
    const s=S(),v=V(),a=active();
    let out="";
    if(v.chart==="topology"){
      out+=topologyPanel(s.topology,v);
    }else if(v.chart==="locations"){
      out+=locationPanel(s,v.locations);
    }else if(v.chart==="copytree"){
      out+=window.EvolutionCopies.details();
    }else if(v.chart==="paralogs"){
      out+=palPanel(s.paralogs,v.paralogs);
    }else if(v.chart==="refit"){
      out+=refitPanel(s.refit,v.refit);
    }else if(v.chart==="ages"){
      out+=agePanel(s.ages);
    }else if(v.chart==="concordance"){
      out+=concordancePanel(s.concordance,v);
    }else if(v.chart==="copies"){
      out+=copyPanel(v.copies,s.copies);
    }else if(v.chart==="rates"&&v.rate_probe){
      out+=probePanel(s.rates,v);
    }else if(v.chart==="rates"){
      const rs=s.rates;
      out+=panel(subhead(rs.raw?L("各外类群的结果","By local outgroup"):L("共识表","Consensus estimates"))+
        dataRow(L("目标物种","Focal"),v.rate_focal)+dataRow(L("记录","Records"),number(rs.count))+
        dataRow(L("需复核","QC flags"),number(rs.flags))+
        muted(rs.markers?L(number(rs.markers)+" 个候选位点 · NG86。按位点联合重抽 400 次，保留三对距离的关联。点选记录检查各对的峰位及缺失。","NG86 over "+number(rs.markers)+" candidate loci. 400 shared locus draws preserve pair dependence. Open an estimate to check modes and missing data."):
          rs.manual?L("调整值 = AB + AO − BO。图示 SD 假定三项独立。表格也列出 ksrates 公式的 SD，为图示值的 1/√2。","Adjusted = AB + AO − BO. SD assumes three independent inputs. The table also gives the ksrates convention, smaller by a factor of √2."):
          L("读取 ksrates 的估计与标准差。Mean 和 Best 是汇总策略，不代表两个外类群。","Estimates and SD from ksrates. Mean and Best are summary strategies."))+
        notice(L("线段为 ±1 SD。峰的相对位置不等于发生时间，也不会自动生成加倍事件。","Intervals show ±1 SD. Peak positions do not establish ages or identify duplication events.")));
      if(rs.order.length){
        const verdict={between:L("两端次序吻合","Between splits"),conflict:L("存在反向次序","Opposite order"),open:L("边界尚不完整","Incomplete limits")};
        out+=panel(subhead(L("分支次序核查","Order along lineage"))+
          (rs.probe?btn("rate-probe",L("检查局部外群敏感性","Check local outgroups"),"outgroups","ex-quiet ex-stretch"):"")+
          muted(v.rate_series+" · Ks "+v.window.map(val).join("–")+" · n = "+number(rs.window_hits))+
          muted(L("在目标尺度上，区间应高于子节点、低于父节点的分化位置。比较所有调整值 ±1 SD，冲突数按节点去重。","On a comparable focal scale the window should lie above the child and below the parent. Opposite orders count distinct nodes across all adjusted estimates ±1 SD."))+
          `<div class="ex-topo-rows">`+rs.order.map(r=>stepCard(branchName({tips:r.branch.split("|")}),verdict[r.status]+(r.conflict.length?" · "+r.conflict.length:""),"branch-link",r.branch)).join("")+"</div>"+
          btn("rate-event",L("记录假说并自行选枝","Record a hypothesis"),"add","ex-quiet ex-stretch"));
      }else if(v.rate_series){
        out+=panel(stepCard(rs.window_hits===0?L("选区内无有效观测","No observations in range"):L("选定自比对区间","Choose a self Ks range"),
          L("进入 Ks 图拖选，检查沿祖先路径的次序","Select a window on the Ks chart to compare split order"),"rate-ks",v.rate_series));
      }
      out+=panel(subhead(L("原始 → 调整后","Raw → adjusted"))+rs.rows.map((r,i)=>stepCard(r.sister+" · "+(r.outgroup||r.mode)+(r.flags.length?"  !":""),
        val(r.original)+" → "+val(r.adjusted)+" ± "+val(r.sd)+(rs.markers?" · "+r.complete+"/"+r.markers:""),"rate-branch",i)).join(""));
    }else if(v.chart==="retention"){
      out+=retentionPanel(s.retention,v);
    }else if(v.chart==="ancestry"){
      out+=window.EvolutionOrder.details();
    }else if(v.chart==="locus"){
      if(s.anchor_family)out+=panel(stepCard(s.anchor_family.family,L("在家族拷贝图中查看成员","Show in copy numbers"),"copy-gene",""));
      out+=locusPanel(s.locus);
    }else if(isTree()){
      const item=s.branches.find(b=>b.key===E.focus);
      if(s.atlas&&!item)out+=panel(subhead(L("从一条分支开始","Inspect a branch"),ib("sources",L("数据来源","Sources"),"info"))+
        muted(L("选中树枝查看增减家族。8 个物种共用 1,500 个抽样家族，增减只表示方向。","Click a branch to inspect changes in 1,500 sampled families. Counts show directions only."))+
        muted(L("色带按标记序位排列。At1–5 表示拟南芥染色体，灰色表示该段没有过半的类别。点击色带看逐个标记。","Colors show the majority Arabidopsis chromosome per marker bin. Gray means no majority. Select a track to see each marker."))+
        btn("chart",L("查看家族拷贝","View family copies"),"copies","ex-quiet ex-stretch","data-key=copies"));
      if(v.chart!=="families"&&s.order_groups.length)out+=window.EvolutionOrder.treePanel(item);
      if(v.chart==="atlas"&&s.tree_profiles)out+=profilePanel(s.tree_profiles);
      if(s.ages)out+=panel(stepCard(L("比较定年方案","Compare two clocks"),"B · "+s.ages.name,"age-clade",
        item?.tips?.length>1?item.key:v.age_focus));
      if(s.tree_paint==="reference"){
        out+=panel(subhead(L("树旁参考投影","Projected chromosomes"),v.paint_chr?btn("paint-focus",L("清除","Clear"),"","ex-quiet",`data-key="${attr(v.paint_chr)}"`):"")+
          paintMode(s,v)+stepCard(v.reference+(v.paint_chr?" · "+v.paint_chr:""),L("查看全部染色体与来源比例","Inspect all segments and coverage"),"tree-strips","")+
          muted(L("色带只表示共线区块覆盖。参考序号和目标序号来自现生物种，不能直接推断祖先核型。","Colors indicate syntenic spans between extant genomes. Ancestral chromosome states require separate inference.")));
      }
      if(!s.demo&&s.tree_unit==="topology"&&s.tips.length>=3){
        out+=panel(subhead(L("从拓扑到年代","From topology to time"))+
          muted(L("保留所有外类群，用独立校准点和 DNA 比对运行 MCMCTree。","Retain all outgroups. Add independent calibrations and aligned DNA."))+
          btn("date-topology",L("设置时间校准","Set calibrations"),"chains","ex-quiet ex-stretch"));
      }
      if(s.diagnostics){
        const d=s.diagnostics;
        const linked=item&&d.rows.find(r=>r.clade===item.key);
        out+=panel(subhead(L("定年诊断","Dating checks"))+stepCard(
          d.identical?L("两条链的时间矩阵完全相同","Identical node-time matrices"):
          d.flagged+" / "+d.rows.length+L(" 个时间参数待核验"," time parameters flagged"),
          linked?linked.name+L(" · 核查选中节点的时间"," · Inspect selected age"):L("查看两条链与 ESS","View both traces & ESS"),"time-trace",linked?.name||v.parameter)+
          (s.prior?stepCard(L("对照有效先验","Compare effective prior"),L("不使用序列似然的两条链","Two chains without sequence likelihood"),"prior-trace",linked?.name||v.parameter):""));
      }
      if(s.refit)out+=panel(stepCard(L("对照另一次拟合","Compare CAFE5 fits"),
        number(s.refit.shared)+L(" 个共同重建家族"," paired families"),"refit-edge",s.refit.branches.includes(item?.key)?item.key:s.refit.edge.branch));
      if(s.families){
        out+=panel(subhead(L("追踪单一家族","Trace one family"),v.family?ib("family-reset",L("显示汇总","Show totals"),"close"):"")+
          (v.family?`<h4>${esc(v.family)}</h4>`+muted(L("树上为该家族的拷贝变化，正值为增加，负值为减少。","The tree shows copy changes in this family. Positive is gain, negative is loss.")):
          muted(number(s.families)+L(" 个家族已核对。点分支可查看它的扩张、收缩家族。"," reconciled families. Select a branch to inspect changes.")))+
          (s.has_tests?(s.family_test?
            dataRow(L("家族 P","Family P"),probability(s.family_test.p))+dataRow(L("BH 校正 P","BH-adjusted P"),probability(s.family_test.adjusted)):
            dataRow(L("家族 BH ≤ 0.05","Families at BH ≤ 0.05"),number(s.bh_families)+" / "+number(s.families)))+
            muted(L("检验针对整个家族。分支正负号只表示变化方向。","Tests apply to whole families. Signs on branches indicate direction only."))+zeroCheck(s.test_info):"")+
          (s.observed_page?btn("copy-return",L("查看该家族的末端拷贝","View tip copies"),"copies","ex-quiet ex-stretch"):"")+
          (s.tree_for_family?btn("ct-from-family",L("对照多拷贝基因树","Compare gene copies"),"copytree","ex-quiet ex-stretch"):"")+
          btn("families-list",L("检索家族","Find family"),"families","ex-quiet ex-stretch"));
      }
      if(item){
        const unit=s.tree_unit==="Ma"?" Ma":L(" 原单位"," units");
        const displayedRoot=item.key===s.display_root;
        const code=s.node_codes[item.key];
        out=panel(subhead((typeof code==="string"?code+" · ":"")+L("分支记录","Branch record"),ib("deselect",L("返回","Back"),"close"))+
          `<h4>${esc(branchName(item))}</h4>`+
          (item.age!==null?dataRow(L("节点年龄","Node age"),val(item.age)+unit):"")+
          (item.interval?dataRow("95% "+item.ci,item.interval.map(val).join(" – ")+unit):"")+
          (!displayedRoot&&item.parent_age!=null?dataRow(L("分支范围","Edge interval"),val(item.age)+" – "+val(item.parent_age)+unit):"")+
          (!displayedRoot&&item.change!=null?dataRow(L("该家族拷贝变化","Copy change"),(item.change>0?"+":"")+item.change):"")+
          (item.copies!=null?dataRow(L("节点拷贝数","Copies at node"),number(item.copies)):"")+
          (displayedRoot?muted(item.root?L("全树根节点没有传入分支。","No incoming edge at the full root."):L("当前显示的内群根上方分支已隐藏，切回全树可查原始计数。","The edge above this ingroup is hidden. Return to the full tree to inspect it.")):item.counts?`<div class="ex-counts"><b>+${number(item.counts[0])}</b><b>−${number(item.counts[1])}</b></div>`+
            muted(L("发生扩张 / 收缩的家族数，未限定显著性。","Families with changes. No significance filter.")):
            muted(item.root?L("根节点没有传入分支。","No parent branch at the root."):L("缺少这条分支的家族计数。","No family counts for this edge.")))+
          (item.verified_zero&&!displayedRoot?tag(L("逐家族核实为零","Zero verified")):"")+
          (item.tips.length>1&&(displayedRoot||item.visible)?btn("rotate-node",L("翻转子分支","Rotate children"),"topology","ex-quiet ex-stretch",`data-key="${attr(item.key)}"`):"")+
          (item.visible&&item.counts&&s.families?btn("families-branch",L("查看变化家族","View changed families"),"families","ex-stretch"):"")+
          (item.visible&&s.location_branches.includes(item.key)?btn("loc-edge",L("定位现生成员","Locate extant members"),"locations","ex-quiet ex-stretch",`data-key="${attr(item.key)}"`):"")+
          (s.concordance?.available.some(row=>row.includes(item.key))?btn("gcf-edge",L("核对单基因树","Inspect gene trees"),"concordance","ex-quiet ex-stretch",`data-key="${attr(item.key)}"`):"")+
          (item.visible?btn("add-event",L("在此标记事件","Annotate branch"),"add","ex-primary ex-stretch"):"")+
          (item.tips.length===1&&s.tips.some(i=>i.id===item.key&&i.chromosomes)?btn("paint",L("查看核型","Chromosomes"),"chromosomes","ex-stretch",`data-key="${attr(item.key)}"`):""))+out;
      }
      const items=s.events.filter(e=>e.visible);
      out+=panel(subhead(L("加倍假说","Polyploidy"),ib("add-event",L("添加事件","Add event"),"add"))+
        (items.length?items.map(ev=>{
          const k=esc(ev.name),stat=ev.evidence_stats;
          const branch=s.branches.find(b=>b.key===ev.branch);
          return `<div class="ex-event"><div class="ex-line"><b>${k} · ${esc(ev.kind)}</b>${tag(ev.status==="candidate"?L("待验证","Candidate"):L("有佐证","Supported"),ev.status==="candidate"?"ex-warm":"")}</div>
            <button class="ex-link" data-ex="branch" data-key="${attr(ev.branch)}">${esc(branchName(branch))}</button>
            ${ev.age==null?muted(L("只定位至分支","Branch only")):dataRow(L("独立定年","Dated"),val(ev.age)+" Ma")}
            ${stat?stepCard(ev.source+" · Ks "+ev.interval.map(val).join("–"),`${number(stat.hits)} / ${number(stat.total)} · ${L("查看峰与区块","View evidence")}`,"evidence",ev.name):""}
            <div class="ex-actions">${stat?btn("contrast",L("对照","Compare"),"contrast","ex-small",`data-key="${k}"`):""}
            ${btn("event",L("依据与编辑","Edit"),"edit","ex-small",`data-key="${k}"`)}
            ${btn("remove",L("移除","Remove"),"","ex-small",`data-key="${k}"`)}</div></div>`;
        }).join(""):muted(L("点树枝或按 + 记录一个假说。","Select an edge or use + to annotate a hypothesis.")))+
        muted(L("Ks 峰本身不能证明 WGD 或 WGT。","Ks peaks alone cannot establish WGD or WGT.")));
      if(v.outgroups.length)out+=panel(subhead(L("外类群","Outgroups"),ib("out",L("调整","Edit"),"settings"))+
        `<div class="ex-actions">${v.outgroups.map(k=>tag(k,"ex-violet")).join("")}</div>`+
        muted(L("仅切换视图，保留原始根和分支计数。","Display only. Root and edge counts are retained."))+
        (s.depth?btn("depth",L("对照共线性覆盖","Compare coverage"),"depth","ex-stretch"):""));
    }else if(v.chart==="contrast"){
      const c=s.contrast,ev=s.events.find(e=>e.name===c.name);
      out+=panel(subhead(ev.name+" · "+ev.kind,ib("event",L("编辑","Edit"),"edit",`data-key="${attr(ev.name)}"`))+
        dataRow("Ks",ev.interval.map(val).join(" – "))+dataRow(L("有自比对 Ks 的后代","Descendants with Ks"),c.measured+" / "+c.inside)+
        dataRow(L("有自比对的对照种","Controls with Ks"),c.controls)+
        (ev.evidence?muted(ev.evidence):"")+
        btn("tree-sheet",L("树、Ks 与核型合图","Build integrated tree"),"atlas","ex-primary ex-stretch",`data-key="${attr(ev.name)}"`)+
        (s.charts.includes("paralogs")?btn("pal-open",L("核对同家族锚点","Within-family pairs"),"paralogs","ex-quiet ex-stretch",`data-key="${attr(ev.name)}"`):"")+
        (s.rates?.compatible.includes(ev.source)&&ev.evidence_stats?.hits?
          btn("rate-check",L("用分化位置核对次序","Check divergence order"),"rates","ex-quiet ex-stretch",`data-key="${attr(ev.name)}"`):"")+
        btn("branch-link",L("回到目标分支","Locate on tree"),"atlas","ex-quiet ex-stretch",`data-key="${attr(ev.branch)}"`));
      out+=panel(subhead(L("对照范围","Controls"))+muted(L("按完整树划分后代、姐妹群、其他物种和外类群。空白表示未提供相应比较。","Descendants, sisters, other taxa and outgroups follow the full tree. Missing entries are not zeros."))+
        (c.reference?dataRow(L("参考物种","Reference"),c.reference):"")+
        (c.estimated?notice(L("参考范围由区块推测。","Observed reference extent only.")):"")+
        notice(L("同一 Ks 区间未经谱系速率校正。共同出现的峰只提示继续核查，不代表共享的加倍事件。","Ks is not rate-adjusted. Coincident modes do not imply a shared duplication.")));
      out+=panel(subhead(L("逐个查看自比对","Self-comparisons"))+
        c.rows.filter(r=>r.source&&r.n).map(r=>stepCard(r.source,r.hits+" / "+r.n+" · "+r.method,"self-link",r.source)).join(""));
    }else if(s.block_selection){
      out+=selectionPanel(s.block_selection);
    }else if(s.omission){
      out+=omissionPanel(s.omission,v,a);
    }else if(v.chart==="ks"){
      if(s.ks_series.length>8)out+=panel(notice(L("曲线较多。建议选同一物种的比较，或只看当前曲线。","Many curves overlap. Try one taxon or the active series."))+
        btn("overlays",L("选择叠加曲线","Select overlays"),"ks","ex-stretch"));
      if(a)out+=panel(subhead(L("当前比较","Selected series"),ib("settings",L("调节带宽","Filters")))+
        `<h4>${esc(a.name)}</h4>`+tag(seriesName(a))+
        (a.ks_subset?dataRow(L("抽样保留 / 原抽样","Retained / sampled"),number(a.in_sample)+" / "+number(a.sampled)):"")+
        (a.extension?dataRow((a.ks_subset?L("抽样补算","Sampled extension"):L("全区块补算","Full extension"))+" · "+a.extension.batches+L(" 批"," batches"),
          number(a.extension.valid)+" / "+number(a.extension.targets)+L(" 对"," pairs")):"")+
        dataRow(L("有效 / 缺失","Valid / missing"),number(a.n)+" / "+number(a.missing))+
        dataRow(L("高于横轴上限","Above axis"),number(a.over))+
        dataRow(L("Ks 中位数","Median Ks"),val(a.median))+
        dataRow(L("重复项已剔除","Duplicates removed"),number(a.duplicates+a.repeats))+
        dataRow(L("带宽","Bandwidth"),String(v.bandwidth))+
        (a.left!==a.right?notice(L("种间比较用作对照，不作为加倍事件来源。","Between-species contrast. Cannot be used as a duplication call.")):""));
      if(a?.dual_ks)out+=panel(subhead(L("换一种算法呢？","Change estimators"))+
        muted(L("固定同一批锚点，追查换列后进出窗口的区块。自比全量数据还可检查峰位。","Trace blocks entering or leaving the window on matched anchors. Test peak stability for full self comparisons."))+
        btn("ks-check",L("双列 Ks 对照","Compare NG86 & YN00"),"ks","ex-stretch"));
      if(a)out+=panel(subhead(L("候选峰","Local modes"))+
        (a.peaks.length?a.peaks.map((p,i)=>stepCard("Ks "+val(p.ks)+" · "+(p.persistent?L("三档均检出","3 bandwidths"):L("带宽敏感","Sensitive")),
          p.interval.map(val).join("–")+" · n = "+number(p.count),"peak",i)).join(""):muted(L("没有可报告的峰。轴内至少 8 个观测且需有变异。","No modes. At least 8 varying observations on axis required.")))+
        muted(L("在固定网格上检峰，对照 0.75、1、1.25 倍带宽。峰位 ± 带宽受显示范围裁切，不能当作置信区间。","Fixed detection grid. Compare 0.75, 1 and 1.25× bandwidths. Peak ± bandwidth is clipped to the axis and does not give a confidence interval.")));
      if(s.window&&a)out+=panel(subhead("Ks "+v.window.map(val).join("–"))+
        dataRow(L("区间内","In range"),number(s.window.hits)+" / "+number(s.window.total))+
        (canRank()?btn("prefix-toggle",L("只取长区块会怎样？","What if we keep long blocks?"),"ks","ex-stretch"):"")+
        (canOmit()?btn("omit-toggle",L("逐条剔除染色体","Leave one sequence out"),"ks","ex-stretch"):"")+
        (Object.hasOwn(s.retention_pairs,a.name)?btn("ret-open",L("回查单对自比锚点","Trace self-pair Ks"),"retention","ex-stretch"):"")+
        (s.window.hits&&s.rates?.compatible.includes(v.comparison)?btn("rate-check",L("用分化位置核对次序","Check divergence order"),"rates","ex-stretch"):"")+
        (a.raw?btn("see-dots",L("定位到区块","Locate blocks"),"dots","ex-stretch ex-primary"):"")+
        (a.left===a.right&&s.branches.length?btn("add-event",L("记录为假说","Add hypothesis"),"add","ex-stretch"):""));
    }else if(isBlock()){
      out+=panel(subhead(s.atlas?L("标记顺序区块","Marker runs"):L("共线性区块","Syntenic blocks"))+
        (s.atlas?muted(L("来自成对单拷贝标记。每段至少 5 对，邻近标记相隔最多 5 个序位。范围仅覆盖取样的家族。","Each run has at least five single-copy pairs with steps of at most five ranks. Coverage is limited to sampled families.")):tag(a.source))+
        dataRow(L("筛选后 / 原始","Filtered / total"),number(a.blocks)+" / "+number(a.raw))+
        (a.sampled?dataRow(L("其中参与 Ks 抽样","Sampled for Ks"),number(a.in_sample)):"")+
        dataRow(L("锚点行数","Anchor rows"),number(a.anchors))+
        dataRow(L("最短区块","Minimum length"),String(v.min_length))+
        (s.window?dataRow(L("命中区间的区块","In-window blocks"),number(a.hit)):"")+
        btn("switch-block",v.chart==="dots"?L("圈图中查看","See links"):L("点图中查看","See dots"),v.chart==="dots"?"circle":"dots","ex-stretch ex-primary")+
        (a.n?btn("ks",L("返回 Ks 分布","Ks distribution"),"ks","ex-stretch"):""));
      const b=s.selection;
      if(b)out+=panel(subhead("#"+b.id,ib("clear-block",L("取消选择","Deselect"),"close"))+
        dataRow(b.c1,number(b.a)+" – "+number(b.b))+dataRow(b.c2,number(b.c)+" – "+number(b.d))+
        dataRow(L("锚点","Anchors"),number(b.n))+dataRow(L("Ks 中位数","Median Ks"),b.sampled===false?L("未抽中","Unsampled"):val(b.ks))+
        dataRow(b.reciprocal_count?L("筛选 P 上限","Maximum P"):"P",val(b.p))+
        (b.reciprocal_count?muted([[b.id,b.raw_p],...b.reciprocals].map(([id,p])=>"#"+id+"  P = "+val(p)).join(" · ")+(b.reciprocal_count>12?" …":"")):"")+
        (b.points?.length?btn("detail",L("局部放大","Anchor detail"),"wide","ex-stretch"):""));
      else out+=panel(subhead(L("区块定位","Select a block"))+muted(L("点序列名，从该序列最长的区块开始查看。再次点击查看下一段。也可以点图中的连线、锚点或下方区块表。","Select a sequence name to see its longest block, then select it again for the next. You can also pick a link, an anchor or a row in the table.")));
    }else if(v.chart==="chains"){
      const d=v.prior_clock?s.prior:s.diagnostics,r=d.rows.find(i=>i.name===v.parameter);
      out+=panel(subhead(L("节点时间参数","Node time")+" · "+r.name)+
        (r.clade?stepCard(branchName({tips:r.clade.split("|")}),L("按 PAML 节点编号回查物种树","Find on species tree by PAML ID"),"branch-link",r.clade):"")+
        `<div class="ex-actions">${tag("R̂ · "+(r.rhat==null?"—":r.rhat.toFixed(4)))}${tag("Bulk · "+val(r.bulk))}${tag("Tail · "+val(r.tail))}</div>`+
        muted(L("每条链采样 ","Draws per chain · ")+number(d.samples)+L(" 次，抽样间隔 ","  /  spacing · ")+number(d.thin))+
        (d.identical?notice(L("两条链完全相同，检查随机种子和文件。","The chains are identical. Check seeds and files.")):"")+
        muted(L("参数编号沿用 PAML 采样表，不对应综合树显示序号。均值按模型原始单位显示。","PAML parameter names differ from the tree display index. Means use original model units.")));
      if(s.prior){
        const c=s.receipts.find(k=>k.engine==="dates")?.calibrations.find(x=>x.clade===r.clade);
        out+=panel(subhead(L("先验与后验","Prior and posterior"))+
          (c?dataRow(L("校准软界","Soft bounds"),val(c.lower)+"–"+val(c.upper)+" Ma")+muted(c.source):"")+
          muted(L("下方面板逐链显示中位数和等尾 95% 区间，保留原链。有效先验还受树结构、节点先后顺序和其他校准影响。","The lower panel shows medians and equal-tailed 95% intervals by chain. The effective prior reflects node order and all calibrations."))+
          btn("clock-kind",v.prior_clock?L("查看后验链","Show posterior"):L("查看先验链","Show prior"),"chains","ex-quiet ex-stretch",`data-key="${v.prior_clock?"posterior":"prior"}"`));
      }
      out+=panel(subhead(L("判断依据","Review rules"))+
        muted(L("折叠与秩标准化分链 R̂ 取较大值。超过 1.01、任一 ESS 低于 400 或诊断缺失时标记该参数。","Use the larger folded and rank-normalized split R-hat. Flag > 1.01, either ESS < 400 or unavailable diagnostics."))+
        notice(L("另请核验先验、校准、速率和似然。时间参数初筛通过不等于收敛。","Review priors, calibrations, rates and likelihood. A clear screen cannot certify convergence.")));
    }else if(v.chart==="outgroups"){
      const c=s.controls;
      out+=panel(subhead(L("多外类群对照","Reference sensitivity"))+
        tag(c.complete+" / "+c.targets+L(" 种具备全部对照"," taxa with every control"))+
        muted(L("分母为各外类群的参考基因序号总数。条带表示每个位置覆盖的不同目标染色体数。右侧为累计比例，包含未覆盖位置。","Each reference has its own total number of ranks. Bars count distinct target chromosomes. Cumulative shares include uncovered positions."))+
        notice(L("外类群本身的加倍、组装完整度、注释和取样范围都会影响结果。请勿据此直接判定倍性。","Reference duplications, assembly, annotation and sampling can alter the pattern. Do not infer ploidy from coverage.")));
      out+=panel(subhead(L("按参考查看投影","Paint by reference"))+
        c.references.map(r=>r.total?
          stepCard(r.reference,r.covered_targets+" / "+c.targets+L(" 种  ·  "," taxa  ·  ")+number(r.total)+L(" 个序号"," ranks")+
            (r.status==="observed"?L(" · 估算"," · inferred"):r.status==="shared"?L(" · 借用"," · shared"):""),"out-ref",r.reference):
          muted(r.reference+" · "+(r.status==="missing"?L("无比较","No data"):L("参考冲突","Conflict")))).join(""));
    }else if(v.chart==="projection"){
      const p=s.projection;
      if(v.paint_detail)out+=boundaryPanel(p.junctions);
      out+=panel(subhead(s.atlas?L("参考标记投影","Reference marker projection"):L("参考染色体投影","Reference painting"))+
        tag(v.reference+(v.paint_chr?" · "+v.paint_chr:""),v.outgroups.includes(v.reference)?"ex-violet":"")+
        paintMode(s,v)+(v.paint_detail?muted(L("锚点数含两段全长。P 值为原始区块值，未做多重校正。","Counts cover full runs. Block P values are unadjusted.")):
        (`<label class="ex-check"><input type="checkbox" id="ex-paint-natural" ${v.paint_natural?"checked":""}>${s.atlas?L("序列组按数字顺序","Natural sequence order"):L("染色体按数字顺序","Natural chromosome order")}</label>`+
        muted(s.atlas?L("每行按样本内标记数缩放。深灰表示多个来源重叠，浅灰表示缺少支持。","Rows scale by sampled marker count. Dark gray indicates overlapping sources and pale gray missing support."):L("每行按基因序号缩放。深灰表示多个来源重叠，浅灰表示缺少支持。保留全树对照，不按 Ks 区间筛选。","Rows scale by rank. Dark gray marks multiple sources, pale gray means no support. Includes all taxa without Ks selection."))))+
        ((p.estimated||p.rows.some(r=>r.estimated))?notice(L("星号标记由观测区块估算的范围。","Asterisks mark inferred extents.")):"")+
        notice(L("参考为现生物种。此图不能确定祖先核型或亚基因组归属。","The reference is extant. Ancestry and subgenome assignments are not inferred."))+
        btn("depth",L("切换到参考深度","See coverage depth"),"depth","ex-stretch"));
      if(!v.paint_detail)out+=panel(subhead(v.paint_chr?L("含所选来源的比例","Including selected source"):L("单一来源 / 多来源","Single / multiple"))+
        p.rows.map(r=>stepCard(r.name,(v.paint_chr?(r.highlight/r.total*100).toFixed(1)+"%":
          (r.single/r.total*100).toFixed(1)+"% / "+(r.ambiguous/r.total*100).toFixed(1)+"%")+
          " · "+number(r.total)+L(" 个序号"," ranks"),"cross-link",r.name)).join(""));
      if(p.named){
        const count=k=>number(p.rows.reduce((total,r)=>total+r.qc[k],0));
        out+=panel(subhead(L("锚点去向","Anchor audit"))+
          dataRow(L("成段 / 全部","In runs / total"),count("retained")+" / "+count("observed"))+
          dataRow(L("序号重复","Tied ranks"),count("collisions"))+
          dataRow(L("未注释","Unlabeled"),count("unmapped"))+
          dataRow(L("短于阈值","Short runs"),count("short"))+
          dataRow(L("保留区段数","Runs kept"),count("runs"))+
          dataRow(L("缺少锚点的区块","Blocks without anchors"),count("no_anchors"))+
          muted(L("按区块内的锚点行计。项目包保留每段来源、相对方向及区间。","Counts are per block. The project includes run sources, relative orientation and limits.")));
      }
    }else if(v.chart==="depth"){
      out+=panel(subhead(L("参考区间","Reference spans"))+
        tag(s.depth.reference,v.outgroups.includes(v.reference)?"ex-violet":"")+
        dataRow(s.atlas?L("参考标记数","Reference markers"):L("参考基因序号","Reference ranks"),number(s.depth.total))+
        (s.depth.estimated?notice(L("无完整 lens，分母仅为观察到的范围。","No complete lens. Denominator limited to observed spans.")):"")+
        muted(s.atlas?L("逐个参考标记统计配对序列组。同一序列组上的重叠区块只计一次，分母包含未覆盖标记。","Count distinct partner sequences per reference rank. Overlaps on one sequence count once. Uncovered markers stay in the denominator."):
          L("按区块跨度统计参考区间对应的不同目标染色体数。同一染色体上重叠的区块只计一次。仅应用长度和 P 值筛选。","Counts distinct partner chromosomes spanning each reference position. Length and P filters only."))+
        notice(L("不能将此图直接解释为拷贝数或多倍化次数。","This is not a copy number or ploidy estimate.")));
      out+=panel(subhead(L("覆盖比例 ≥ 3","Coverage ≥ 3"))+s.depth.rows.map(r=>
        stepCard(r.name,(r.triple/s.depth.total*100).toFixed(1)+"% · "+number(r.blocks)+L(" 个区块"," blocks"),"depth-pair",r.name)).join(""));
    }else{
      out+=panel(subhead(s.atlas?L("序列组数","Sequence groups"):L("染色体数","Chromosomes"))+
        s.tips.filter(i=>i.chromosomes).map(i=>stepCard(i.label,number(i.chromosomes)+(s.atlas?L(" 组"," groups"):" chr"),"paint",i.id,i.id===v.focus?"is-current":"")).join("")+
        muted(s.atlas?L("颜色对应拟南芥单拷贝成员所在的染色体。序列组包括连锁群与支架，纵轴按样本内编号排序。","Colors show the chromosome of a single Arabidopsis member. Groups include scaffolds and linkage groups. The vertical scale uses sampled marker ranks."):
          L("颜色来自输入的核型分段。未推断祖先染色体。","Uses the supplied segments. No ancestral reconstruction inferred.")));
    }
    $("ex-inspector").innerHTML=out;
  }
  function table(){
    const d=$("ex-data");
    if(isBlock()){
      d.innerHTML=`<section class="ex-panel"><div class="ex-line ex-wrap"><h3>${L("区块索引","Block index")}</h3>
        <div class="ex-actions"><input id="ex-query" type="search" maxlength="200" placeholder="${L("搜索区块、染色体、基因","Block, chromosome or gene")}">
        ${V().window?`<label class="ex-check"><input type="checkbox" id="ex-only">${L("仅命中区间","In window")}</label>`:""}
        ${select("ex-sort",[["length",L("按长度","Length")],["ks","Ks"],["input",L("文件顺序","File order")]],"length",L("排序","Sort"))}
        ${btn("search",L("查找","Search"),"","ex-quiet")}</div></div>
        <div id="ex-rows"></div></section>`;
      blockRows(S().blocks);
    }else if(isTree()){
      d.innerHTML=`<details class="ex-panel"><summary>${L("逐分支核查","Branch ledger")} · ${S().branches.filter(b=>b.visible).length}</summary>
        <div class="ex-scroll"><table><thead><tr>${[L("后代集合","Clade"),L("年龄","Age"),"95% CI / HPD","+","−",L("假说","Hypothesis")].map(t=>`<th>${t}</th>`).join("")}</tr></thead>
        <tbody>${S().branches.filter(b=>b.visible).map(b=>`<tr><td>${btn("branch",branchName(b),"","ex-quiet",`data-key="${attr(b.key)}"`)}</td><td>${val(b.age)}</td><td>${b.interval?b.interval.map(val).join("–"):"—"}</td>
        <td>${number(b.counts?.[0])}</td><td>${number(b.counts?.[1])}</td>
        <td>${S().events.filter(e=>e.branch===b.key).map(e=>esc(e.name)).join(", ")||"—"}</td></tr>`).join("")}</tbody></table></div></details>`;
    }
  }
  function blockRows(page){
    E.page=page.page;
    $("ex-rows").innerHTML=`<div class="ex-scroll"><table><thead><tr>${["ID",active().left,active().right,L("锚点","Anchors"),"Ks",L("筛选 P","Filter P"),L("区间","Range")].map(k=>`<th>${esc(k)}</th>`).join("")}</tr></thead><tbody>
      ${page.rows.map(b=>`<tr class="${V().block===b.id?"is-current":""}"><td>${btn("block","#"+b.id,"","ex-quiet",`data-key="${attr(b.id)}"`)}</td>
      <td>${esc(b.c1)} · ${b.a}–${b.b}</td><td>${esc(b.c2)} · ${b.c}–${b.d}</td><td>${b.n}</td>
      <td>${b.sampled===false?L("未抽中","Unsampled"):val(b.ks)}</td><td>${val(b.p)}</td><td>${!V().window?"—":b.match?"✓":"·"}</td></tr>`).join("")}
      </tbody></table></div><div class="ex-pager">${number(page.total)} ${L("条","records")}
      ${btn("page","‹","","",`data-key="${page.page-1}" ${page.page<=1?"disabled":""}`)}
      ${page.page} / ${Math.max(1,Math.ceil(page.total/20))}
      ${btn("page","›","","",`data-key="${page.page+1}" ${page.page*20>=page.total?"disabled":""}`)}</div>`;
  }
  async function search(page=1){
    const params=new URLSearchParams({page,sort:$("ex-sort").value,query:$("ex-query").value,only_window:!!$("ex-only")?.checked});
    blockRows(await post(E.result.id+"/blocks?"+params));
  }

  function overlays(){
    const v=V(),s=S();
    const ids=new Set(s.series.flatMap(p=>[p.left,p.right]));
    const items=[["only",L("只看当前比较","Active only")],["all",L("全部比较","All comparisons")],
      ["self",L("叠加种内比较","Add self comparisons")],["custom",L("自选比较","Custom selection")],
      ...s.tips.filter(t=>ids.has(t.id)).map(t=>["id:"+t.id,L("含 ","With ")+t.label+" · "+t.id])];
    const selected=v.ks_overlay==="species"?"id:"+v.ks_taxon:v.ks_overlay;
    const custom=v.ks_overlay==="custom"?v.ks_custom:s.ks_series;
    dialog(L("Ks 曲线叠加","Ks overlays"),
      field(L("显示范围","Scope"),select("ex-overlay-kind",items,selected,"Ks"))+
      `<label class="ex-check"><input id="ex-overlay-ref" type="checkbox" ${v.show_outgroups?"checked":""}>${L("含外类群对照","Include outgroup comparisons")}</label>`+
      muted(L("当前比较始终显示。只改变图形显示，所有比较仍参与统计，导出的数据表保留全部结果。","The active series stays visible. All comparisons remain in statistics and exported tables."))+
      `<div id="ex-overlay-list" ${selected==="custom"?"":"hidden"}><div class="ex-grid ex-out">${s.series.map(p=>
        `<label class="ex-check"><input type="checkbox" value="${attr(p.name)}" ${custom.includes(p.name)?"checked":""}>
        <span>${esc(p.name)} <small>n = ${number(p.n)}${p.role.startsWith("out")?L(" · 外群"," · outgroup"):""}</small></span></label>`).join("")}</div></div>`,
      btn("overlays-apply",L("更新曲线","Apply"),"","ex-primary"));
  }
  function applyOverlays(){
    const key=$("ex-overlay-kind").value,taxon=key.startsWith("id:")?key.slice(3):"";
    return change({ks_overlay:taxon?"species":key,ks_taxon:taxon,show_outgroups:$("ex-overlay-ref").checked,
      ks_custom:key==="custom"?[...$("ex-overlay-list").querySelectorAll("input:checked")].map(t=>t.value):[]});
  }
  function settings(){
    const v=V(),s=S();
    const num=(k,name,value,min,max,step="any")=>field(name,input(k,value,"number",`required min="${min}" max="${max}" step="${step}"`));
    const check=(k,name,b)=>`<label class="ex-check"><input type="checkbox" id="${k}" ${b?"checked":""}>${esc(name)}</label>`;
    dialog(L("图形与过滤","Figure & filters"),`<form id="ex-config" class="ex-grid">
      ${field(L("配色","Palette"),select("ex-color",[["coast",L("海岸","Coast")],["orchid",L("兰花","Orchid")],["accessible",L("色觉友好","Colorblind safe")]],v.palette,"Palette"))}
      ${s.branches.length?check("ex-ci",L("显示 95% 时间区间","Show age intervals"),v.show_ci):""}
      ${s.branches.length?field(L("树图叶序","Tree display order"),select("ex-tree-order",[
        ["input",L("按原树","Input order")],["outside_last",L("外群在下","Outgroups below")],
        ["outside_first",L("外群在上","Outgroups above")]],v.tree_order,L("树图叶序","Tree display order")))+
        check("ex-tree-ages",L("标出节点年龄和编号","Number nodes and list ages"),v.tree_ages)+
        check("ex-tree-details",L("内部节点独占一行，在树上标出数值","Show internal node details on the tree"),v.tree_details)+
        (v.tree_flips.length?check("ex-tree-clear",L("清除手动翻转","Clear rotations")+" · "+v.tree_flips.length,false):""):""}
      ${s.series.length?`${field(L("Ks 统计单位","Ks observation"),select("ex-unit",[["blocks",L("每区块一个中位数","Block medians")],["anchors",L("去重复锚点","Unique anchors")]],v.mode,"Ks"))}
      ${num("ex-min",L("最少锚点数","Minimum anchors"),v.min_length,1,10000,1)}
      ${num("ex-prob",L("区块 P 上限","Maximum block P"),v.max_p,1e-100,1)}
      ${num("ex-max",L("Ks 横轴上限","Ks axis limit"),v.x_max,.1,20)}
      ${num("ex-bw",L("平滑带宽（Ks）","Bandwidth (Ks)"),v.bandwidth,.003,1)}
      ${check("ex-ref-shown",L("叠加外类群 Ks 对照","Include outgroup Ks controls"),v.show_outgroups)}
      ${field(L("区间下限（可空）","Window lower (optional)"),input("ex-low",v.window?.[0]??"","number",'min="0" max="20" step="any"'))}
      ${field(L("区间上限（可空）","Window upper (optional)"),input("ex-high",v.window?.[1]??"","number",'min="0" max="20" step="any"'))}`:""}
      </form>${s.series.length?muted(L("区块筛选会同步更新候选事件的匹配数量。只含 Ks 表的比较始终按基因对统计。","Filtering updates hypothesis support counts. Standalone Ks tables always use gene pairs.")):""}`,
      btn("config-apply",L("更新图形","Apply"),"","ex-primary"));
  }
  function applyConfig(){
    if(!$("ex-config").reportValidity())return;
    const opts={palette:$("ex-color").value};
    if($("ex-ci"))opts.show_ci=$("ex-ci").checked;
    if($("ex-tree-order")){
      opts.tree_order=$("ex-tree-order").value;
      opts.tree_ages=$("ex-tree-ages").checked;
      opts.tree_details=$("ex-tree-details").checked;
      if($("ex-tree-clear")?.checked||opts.tree_order!==V().tree_order)opts.tree_flips=[];
    }
    if($("ex-unit")){
      const lo=$("ex-low").value,hi=$("ex-high").value;
      if((lo==="")!==(hi===""))throw Error(L("请同时填写区间的两个端点。","Supply both endpoints."));
      Object.assign(opts,{mode:$("ex-unit").value,min_length:+$("ex-min").value,max_p:+$("ex-prob").value,
        x_max:+$("ex-max").value,bandwidth:+$("ex-bw").value,show_outgroups:$("ex-ref-shown").checked,
        window:lo===""?null:[+lo,+hi]});
      const b=S().selection;
      if(b&&(b.n<opts.min_length||(opts.max_p<1&&(b.p===null||b.p>opts.max_p))))opts.block="";
    }
    return change(opts);
  }
  function outgroups(){
    const tree=S().charts.includes("atlas");
    dialog(L("标记外类群","Assign outgroups"),muted(tree?
      L("支持多选，可为连续分出的外类群。内群必须保留至少两个物种且构成一个完整分支。不会自动重定根。","Multiple successive outgroups allowed. The ingroup must be one clade with at least two tips. The root is fixed."):
      L("当前没有物种树，勾选仅指定比较角色。可以同时选近、远外群，保留目标物种以查看内外群对照。","No species tree. Assign comparison roles only. Select near and distant outgroups and keep a focal species for cross comparisons."))+
      `<div class="ex-grid ex-out">${S().tips.map(t=>{
        const fixed=E.project?.root_on?.includes(t.id);
        return `<label class="ex-check"><input type="checkbox" value="${attr(t.id)}" ${t.out?"checked":""} ${fixed?"disabled":""}><span>${esc(t.label)} <small>${esc(t.id)} ${fixed?L("· 定根","· root"):""}</small></span></label>`;
      }).join("")}</div>`,
      btn("out-apply",tree?L("核对树根并应用","Check & apply"):L("应用比较角色","Apply roles"),"","ex-primary"));
  }
  function eventDialog(key){
    const s=S(),v=V();
    const old=s.events.find(e=>e.name===key);
    E.editing=old?.name;
    const source=old?.source??(["ks","rates"].includes(v.chart)&&active()&&active().left===active().right?active().name:"");
    const src=s.series.filter(a=>a.left===a.right&&a.n);
    const branch=old?.branch||(v.chart==="rates"?"":E.focus)||"";
    const choices=s.branches.filter(n=>n.visible).map(n=>[n.key,branchName(n)+(n.parent_age!=null?` · ${val(n.age)}–${val(n.parent_age)} ${s.tree_unit}`:"")]);
    const window=old?.interval||(source?v.window:null);
    dialog(L("加倍事件 · 证据记录","Polyploidy hypothesis"),
      `<form class="ex-grid" id="ex-event-form">
      ${field(L("事件编号","Event label"),input("ex-tag",old?.name||"","text",'maxlength="36" required placeholder="H1"'))}
      ${field(L("假说类型","Hypothesis"),select("ex-kind",["WGD","WGT","WGM"],old?.kind||"WGD","Type"))}
      <div class="ex-full">${field(L("通向所选后代的分支","Edge to these descendants"),select("ex-edge",[["",L("选择一条分支","Choose a branch")],...choices],branch,"Branch"))}</div>
      ${field(L("证据状态","Status"),select("ex-status",[["candidate",L("候选","Candidate")],["supported",L("有独立佐证","Corroborated")]],old?.status||"candidate","Status"))}
      ${field(L("独立估计年代（可空）","Independent date (Ma, optional)"),input("ex-date",old?.age??"","number",'min="0" step="any" placeholder="Ma" '+(s.tree_unit==="Ma"?"":"disabled")))}
      <div class="ex-full">${field(L("后代自比对（可选）","Descendant self-comparison"),select("ex-source",[["",L("只记录外部依据","External evidence only")],...src.map(x=>x.name)],source,"Ks"))}</div>
      ${field(L("Ks 下限","Min Ks"),input("ex-k0",window?.[0]??"","number",'min="0" step="any"'))}
      ${field(L("Ks 上限","Max Ks"),input("ex-k1",window?.[1]??"","number",'min="0" step="any"'))}
      <label class="ex-field ex-full"><span>${L("证据、参考文献及定年来源","Evidence, reference and age source")}</span>
      <textarea rows="3" id="ex-note" maxlength="420" placeholder="${L("写明共线性深度、基因树或文献中的支持和冲突。","Record support and contradictions.")}">${esc(old?.evidence??"")}</textarea></label></form>`+
      notice(L("不填年代时仅标注分支。只有校准为 Ma 的时间树可标年代，需提供独立依据。Ks 不会自动换算成年代。","Omit date to mark the entire branch. Dates require a calibrated Ma tree and independent evidence.")),
      btn("event-save",L("保存到树上","Save to tree"),"","ex-primary"));
  }
  function saveEvent(){
    if(!$("ex-event-form").reportValidity())return;
    const source=$("ex-source").value;
    const evidence=$("ex-note").value.trim().replace(/\s+/g," ");
    if(source&&($("ex-k0").value===""||$("ex-k1").value==="")) throw Error(L("请填写同一自比对的 Ks 区间。","Supply a Ks interval."));
    const event={name:$("ex-tag").value.trim(),kind:$("ex-kind").value,branch:$("ex-edge").value,
      status:$("ex-status").value,source,interval:source?[+$("ex-k0").value,+$("ex-k1").value]:null,
      age:$("ex-date").value===""?null:+$("ex-date").value,evidence};
    if(!event.branch)throw Error(L("请先选择分支。","Choose a branch."));
    const events=V().events.slice();
    const i=events.findIndex(e=>e.name===E.editing);
    if(i<0)events.push(event);else events[i]=event;
    return change({events,chart:"atlas"},"push",event.branch);
  }
  function ksCheckOptions(){
    const series=S().series.filter(t=>t.dual_ks);
    const choices=[];
    if(series.some(t=>t.name===V().comparison))choices.push(["ks-compare",L("双列 Ks 对照 · 当前比较","NG86 vs YN00 · Active"),
      L("单文件交互网页，追踪两列的共同锚点和窗口变化","Offline HTML with paired anchors and changes in window membership")]);
    if(series.length>choices.length)choices.push(["ks-all",L("双列 Ks 对照 · 全部适用比较","NG86 vs YN00 · All eligible"),
      number(series.length)+L(" 组，共用一个窗口。完整自比含峰位检查"," comparisons with the same window. Full self comparisons include peak checks")]);
    return choices;
  }
  function ksCheckDialog(){
    dialog(L("对照 NG86 和 YN00","Compare NG86 and YN00"),
      muted(L("导出交互式独立网页。项目中的原始 Ks 列保持不变。结果含区块和基因 ID，分享前请核查权限。","Save a standalone interactive HTML page. Your project stays unchanged. Check sharing rights for block and gene identifiers."))+
      '<div class="ex-grid">'+ksCheckOptions().map(([k,t,h])=>stepCard(t,h,"save",k)).join("")+'</div>'+
      notice(L("沿用已核对的区块抽样。重新从未按长度或 P 值筛选的区块开始，标准峰位检查带宽为 0.1。","Keeps the verified sample. Restarts before length and P filters. The reference bandwidth is 0.1."))+
      muted(V().window?L("初始窗口随当前视图。","Starts with your current window."):L("未指定窗口，先用 0.24–0.45 演示，可在网页调整。","No window set. Starts at 0.24–0.45 for illustration. Adjust in the exported page.")));
  }
  function exportsDialog(){
    const v=V();
    const types=[["zip",L("可编辑项目","Editable project"),L("全部输入、表格、核查报告、复现脚本","Inputs, tables, review & replay")],
      ["html",L("离线核查报告 · HTML","Offline review · HTML"),L("单文件含当前图、证据和英文方法记录","Single file with figure, evidence and methods")],
      ["book",L("多页图册","Figure book"),L("所有可用视图，采用当前比较","All views, current selection")],
      ["svg","SVG",L("可编辑文字与矢量路径","Editable text and paths")],
      ["pdf","PDF",L("当前图，矢量输出","Current vector figure")],["png","PNG",L("当前图，300 dpi","Current figure at 300 dpi")],
      ["table","TSV",v.member_grid?L("当前矩阵页内的去重成员对，每份命名锚点输入单列一行","Distinct pairs on this tile, one row per named comparison"):
        v.chart==="rates"&&v.rate_probe?L("全部分支及逐个外群的敏感性和转换表","Order changes by edge and local outgroup"):
        v.chart==="paralogs"?L("筛选家族的全部同家族自比对，含未测定对","Within-HOG pairs for matched families, including unscored pairs"):
        v.chart==="locations"?L("当前物种的筛选结果，包含所有页","Filtered members of this taxon, across all pages"):
        L("当前主题的完整数据表","Data for this topic")]];
    types.push(...ksCheckOptions());
    dialog(L("导出","Export")+" · "+names()[v.chart],
      `<div class="ex-grid">${types.map(([k,title,hint])=>stepCard(title+(k==="zip"?" · ZIP":k==="book"?" · PDF":""),hint,"save",k)).join("")}</div>`+
      notice(L("项目含原始数据。离线报告保留图、标识符和研究记录。分享前请核对权限与隐私。重新打开项目时软件只读取数据并复算。","Projects include all inputs. Offline reviews retain figures, identifiers and study notes. Verify permissions and privacy before sharing. Reopening a project reads data only.")));
  }
  function detail(){
    const b=S().selection;
    if(!b?.points.length)return;
    const xs=b.points.map(p=>p[0]),ys=b.points.map(p=>p[1]);
    const low=Math.min(...xs),high=Math.max(...xs),bottom=Math.min(...ys),top=Math.max(...ys);
    const points=b.points.map(([x,y,ks,g,h])=>{
      const ok=ks!=null&&(!V().window||ks>=V().window[0]&&ks<=V().window[1]);
      return `<circle cx="${52+606*(x-low)/Math.max(1,high-low)}" cy="${248-213*(y-bottom)/Math.max(1,top-bottom)}" r="3" fill="${ok?"#117F79":ks==null?"#7994ad":"#d88050"}"><title>${esc(g)} · ${x} ↔ ${esc(h)} · ${y}　Ks ${val(ks)}</title></circle>`;
    }).join("");
    dialog("#"+b.id+" · "+b.c1+" × "+b.c2,
      `<svg class="ex-closeup" viewBox="0 0 710 300"><path d="M42 18V260H677" stroke="#728298" fill="none"/>
        <text x="52" y="285">${low}</text><text x="658" y="285" text-anchor="end">${high}</text>
        <text x="40" y="14">${top}</text><text x="40" y="248" text-anchor="end">${bottom}</text>${points}</svg>`+
      muted(L("横轴为第一侧的基因序号，纵轴为第二侧。青色为区间内，橙色为区间外，灰色为缺失。","Axes show gene order on side 1 and 2. Teal = included, orange = excluded, gray = missing."))+
      (b.stride>1?notice(L("图和表每隔 "+b.stride+" 行显示一条。","Plot and table stride "+b.stride)):"")+
      `<div class="ex-scroll ex-smalltable"><table><thead><tr><th>${esc(b.c1)}</th><th>${esc(b.c2)}</th><th>Ks</th></tr></thead>
       <tbody>${b.points.map((p,i)=>`<tr>${[0,1].map(j=>`<td>${btn("locus-point",(p[j+3]?p[j+3]+" · ":"")+p[j],"locus","ex-quiet",`data-key="${i}" data-side="${j}"`)}</td>`).join("")}<td>${val(p[2])}</td></tr>`).join("")}</tbody></table></div>`+
       muted(L("点任一端的基因或序号，查看其他物种中的对应区域。","Select either endpoint to explore matching neighborhoods.")));
  }

  async function paintedRegion(region,page=1){
    const [comparison,chrom,left,right]=region;
    const params=new URLSearchParams({comparison,chrom,left,right,page});
    const data=await post(E.result.id+"/projection?"+params);
    E.region=region;
    const rows=data.rows.map(r=>`<tr><td>${btn("paint-block","#"+r.id,"","ex-quiet",`data-key="${attr(r.id)}"`)}</td>
      <td>${esc(chrom)} · ${number(r.start)}–${number(r.end)}</td>
      <td>${data.named?tag(r.group)+" ":""}${esc(r.ref)} · ${number(r.x)}–${number(r.y)}</td>
      <td>${r.reverse?"−":"+"}</td><td>${number(r.overlap)}</td><td>${number(r.n)}</td><td>${val(r.ks)}</td></tr>`).join("");
    const headers=["ID",data.target,V().reference,L("方向","Direction"),L("覆盖序号","Overlap"),L("锚点","Anchors"),data.named?L("原区块 Ks","Block Ks"):"Ks"];
    dialog(L("区段证据","Supporting blocks")+" · "+data.target+" / "+chrom+"　"+number(left)+"–"+number(right),
      `<div class="ex-actions">${tag(comparison)}${data.refs.map(c=>tag(c,c===V().paint_chr?"ex-violet":"")).join("")}</div>`+
      muted(L("点区块编号可定位至对应点图。覆盖按目标序号计算，同一位置可能有多个区块。","Click an ID to locate a block in the dot plot. Overlaps count target ranks and may intersect."))+
      `<div class="ex-scroll"><table><thead><tr>${headers.map(x=>`<th>${esc(x)}</th>`).join("")}</tr></thead>
      <tbody>${rows}</tbody></table></div>
      <div class="ex-pager">${number(data.total)} ${data.named?L("个锚点段","runs"):L("个区块","blocks")}　${btn("paint-page","‹","","",`data-key="${data.page-1}" ${data.page<=1?"disabled":""}`)}
      ${data.page} / ${data.pages}${btn("paint-page","›","","",`data-key="${data.page+1}" ${data.page>=data.pages?"disabled":""}`)}</div>`,
      btn("close",L("返回投影","Back to painting")),"ex-large");
  }
  async function familyRows(page=1){
    const q=new URLSearchParams({branch:$("ex-f-branch").value,sign:$("ex-f-sign").value,
      query:$("ex-f-query").value,bh_only:!!$("ex-f-bh")?.checked,page});
    const p=await post(E.result.id+"/families?"+q);
    $("ex-f-rows").innerHTML=`<div class="ex-scroll"><table><thead><tr>
      <th>${L("家族 ID","Family")}</th><th>${L("拷贝变化","Δ copies")}</th>
      ${S().has_counts?`<th>${L("亲代 → 节点","Parent → Node")}</th>`:""}
      ${S().has_tests?`<th>${L("家族 P","Family P")}</th><th>${L("BH 校正 P","Adjusted P")}</th>`:""}
      <th>${L("跨物种追踪","Across taxa")}</th></tr></thead><tbody>
      ${p.rows.map(r=>`<tr><td>${esc(r.family)}</td><td>${r.change>0?"+":""}${r.change}</td>
      ${S().has_counts?`<td>${number(r.parent)} → ${number(r.child)}</td>`:""}
      ${S().has_tests?`<td>${probability(r.p)}</td><td>${probability(r.adjusted)}</td>`:""}
      <td>${btn("trace",L("在树上看","Show on tree"),"atlas","ex-quiet",`data-key="${attr(r.family)}"`)}</td></tr>`).join("")}
      ${p.total?"":`<tr><td colspan="6">${L("没有符合筛选条件的家族","No matching families")}</td></tr>`}
      </tbody></table></div><div class="ex-pager">${number(p.total)} ${L("条","rows")}
      ${btn("f-page","‹","","",`data-key="${p.page-1}" ${p.page<=1?"disabled":""}`)}
      ${p.page} / ${Math.max(1,Math.ceil(p.total/20))}
      ${btn("f-page","›","","",`data-key="${p.page+1}" ${p.page*20>=p.total?"disabled":""}`)}</div>`;
  }
  function familiesDialog(changed){
    const choices=S().branches.filter(b=>b.visible&&b.counts).map(b=>[b.key,branchName(b)]);
    if(!choices.length)throw Error(L("当前子树没有可用的家族数据。","No family data on the visible tree."));
    dialog(L("家族变化记录","Changes by family"),
      `<div class="ex-grid">
        ${field(L("分支","Branch"),select("ex-f-branch",choices,E.focus,"Branch"))}
        ${field(L("方向","Direction"),select("ex-f-sign",[["all",L("全部","All")],["changed",L("发生变化","Changed")],
          ["gain",L("扩张","Expanded")],["loss",L("收缩","Contracted")]],changed?"changed":"all","Sign"))}
      </div>${muted(L("结果按变化绝对值排序。","Ranked by absolute change."))}
      ${S().has_tests?`<label class="ex-check"><input id="ex-f-bh" type="checkbox">${L("只看家族 BH 校正 P ≤ 0.05","Only families with BH-adjusted P ≤ 0.05")}</label>`+
        muted(L("先在全部重建家族上校正，再筛选当前分支。家族 P 值不能说明该分支显著。","Adjustment precedes branch filtering. Family P does not test this specific edge."))+zeroCheck(S().test_info):""}
      <div class="ex-filebar">${input("ex-f-query","","text",`maxlength="160" placeholder="${L("输入家族 ID","Family ID")}"`)}
        ${btn("f-search",L("查找","Find"),"","ex-quiet")}</div><div id="ex-f-rows"></div>`);
    return familyRows();
  }
  function guideIndex(){
    const entries=new Map();
    for(const [route,,,,tip,task,action,items] of guideRoutes()){
      for(const [chart,purpose,input] of items)entries.set(chart,{purpose,input,route,tip,task,action});
    }
    return entries;
  }
  function allViews(){
    const s=E.result&&S(),entries=guideIndex(),titles=names();
    const nav=viewGroups().map(([group,keys])=>`<section><h3>${esc(group)}</h3><div class="ex-catalog-grid">`+
      keys.map(k=>{
        const {purpose,input}=entries.get(k),ready=s?.charts.includes(k);
        return `<button type="button" class="ex-catalog-item ${ready?"ex-ready":""}" data-ex="view-info" data-key="${k}">
          <strong>${icon(k)}${esc(titles[k])}<small>${ready?L("可用","Ready"):L("条件","Inputs")}</small></strong>
          <span>${esc(purpose)}</span><span>${esc(input)}</span></button>`;
      }).join("")+"</div></section>").join("");
    dialog(L("全部视图","All views")+"  ·  "+(s?.charts.length||0)+" / "+entries.size,
      `<div class="ex-catalog">${nav}</div>`,
      btn("atlas-check",L("打开真实示例","Open worked example"),"atlas")+
      btn("load",L("打开项目","Open project"),"open")+
      btn("new",L("导入我的数据","Import my data"),"add","ex-primary"),"ex-large");
  }
  function viewInfo(key){
    const row=guideIndex().get(key),ready=E.result&&S().charts.includes(key);
    dialog(names()[key],subhead(row.purpose)+
      (ready?tag(L("当前项目可用","Ready in this project")):tag(L("当前条件未满足","Check requirements"),"ex-warm"))+
      notice(row.input)+muted(row.tip),
      btn("catalog",L("全部视图","All views"))+
      btn("guide-step",L("分析向导","Guide"),"info","","data-key="+row.route)+
      (ready?btn("chart",L("查看图形","Open view"),key,"ex-primary","data-chart="+key):
       btn(E.result&&!S().demo?"edit":"new",L("补充输入","Add inputs"),"add","ex-primary")));
  }
  function sourcesDialog(){
    const a=S().atlas;
    if(!a)return;
    const names=[L("家族、物种树和蛋白","HOGs, species tree & proteins"),L("修订的节点年代","Corrected ages"),
      L("标记编号核查","Marker checks"),"CC BY 4.0"];
    dialog(L("数据来源与分析范围","Sources and scope"),subhead(a.name)+notice(state.lang==="en"?a.en:a.zh)+
      muted(L("同一棵物种树按公开年代换算枝长，双树对照只核对拓扑。1,500 个家族和其中的 1,175 个低拷贝家族分别拟合 CAFE5。MAFFT 与 IQ-TREE 2 生成 24 棵单拷贝树和 8 棵多拷贝树。",a.methods))+
      muted(L("9 组比较基于成对单拷贝标记，连续至少 5 对，每步最多 5 个序位。标记顺序只作参考，不代表物理坐标或全基因组共线。未提供 Ks、后验链或家族显著性。","The nine comparisons use single-copy marker order within the subset. Physical positions, genome-wide synteny, dating chains and family significance calls are unavailable."))+
      muted(a.credit)+a.links.map((url,i)=>`<p class="ex-origin"><b>${esc(names[i])}</b><br>${esc(url)}</p>`).join(""),
      btn("exports",L("导出含来源的项目","Export with sources"),"export","ex-primary"));
  }
  function emptyWorkspace(loading=false){
    $("ex-content").innerHTML=`<section class="ex-first" aria-live="polite">
      <h2>${loading?L("正在核对本机数据并绘制综合树…","Verifying local inputs and drawing the tree…"):L("选择数据，开始比较","Choose inputs to start")}</h2>
      <p>${L("可以单独导入物种树、家族计数表或共线区块。","Start with a tree, a family count matrix or a set of blocks.")}</p>
      ${loading?"":`<div class="ex-actions">${btn("atlas",L("打开八物种真实示例","Open eight-species example"),"atlas","ex-primary")}
      ${btn("new",L("导入我的数据","Import my data"),"add")}${btn("load",L("打开项目","Open project"),"open")}
      ${btn("catalog",L("浏览全部视图","Explore all views"),"info")}</div>`}
    </section>`;
  }
  async function openStart(path){
    if(!E.result)emptyWorkspace(true);
    try{
      const result=await post(path);
      if(!result?.svg||!result?.summary?.charts?.length)throw Error(L("示例缺少可用图形。","No valid figure found."));
      adopt(result);
    }finally{
      if(!E.result)emptyWorkspace();
    }
  }
  function showStart(){
    if(E.result||E.processing)return;
    busy(()=>openStart(window.PlantStudies?.available?"reference":"atlas"),
      L("正在核对公开数据","Verifying public inputs"),L("在本机生成可交互图形","Drawing the interactive figure locally"));
  }
  function guideRoutes(){
    return [
      ["pairs","dots",L("共线与邻域","Synteny"),L("这些染色体对应哪些区段？","Which chromosome segments correspond?"),
       L("先在点图选一段，切换到圈图，再检查具体基因。全局图可能抽稀，表格保留当前筛选的全部记录。","Pick a block on the dot plot. Follow it to Circos and inspect its genes. Overview images may sample links. Tables retain all filtered records."),
       "plan",L("规划多物种 WGDI","Plan multi-species WGDI"),[
        ["dots",L("区块位置、方向和跨度","Orientation and span"),L("导入 WGDI 共线文件、BlockInfo 或 MCScanX 结果","Supply WGDI collinearity, BlockInfo or MCScanX")],
        ["circle",L("查看跨染色体联系","Inspect interchromosomal links"),L("需至少一组包含区块的比较","Add at least one comparison with blocks")],
        ["locus",L("核对一对基因两侧的锚点","Check neighboring anchors"),L("需成对锚点，推荐含基因 ID 的共线文件","Supply paired anchors, preferably with gene IDs")],
        ["retention",L("参考基因命中的多个目标是否也彼此共线","Check self links between partners of a reference gene"),L("目标自比和目标与参考的比较都需成对锚点","Supply paired anchors in a self run and a matching cross")]]],
      ["structure","karyotype",L("外群与核型","Outgroups"),L("更换参考后，结构差异还在吗？","Does the pattern persist across references?"),
       L("物种树上把近、远外群都保留下来。分别检查覆盖率和深度，再对照核型。染色体上色本身不能确定祖先结构。","Keep near and distant outgroups on the tree. Compare coverage, then depth and karyotypes. Painting alone cannot establish ancestral states."),
       "wgdi",L("运行一组 WGDI","Set up WGDI"),[
        ["outgroups",L("逐个核对外群的参考分母","Audit each reference denominator"),L("指定至少两个外群，并提供内外群共线区块","Designate ≥2 outgroups and supply ingroup–outgroup blocks")],
        ["depth",L("按参考基因序号统计覆盖深度","Count distinct target chromosomes per rank"),L("需种间区块，检查参考序列长度","Supply cross-species blocks and check lengths")],
        ["projection",L("选择参考物种，沿目标染色体看投影","Paint targets from a selected reference"),L("需有一致参考长度的种间区块","Supply crosses with consistent reference lengths")],
        ["chromosomes",L("按输入分段查看核型","Show imported chromosome segments"),L("导入 WGDI 或多物种核型表","Load WGDI or multi-species karyotypes")],
        ["karyotype",L("在物种树旁对齐分段或参考色带","Align tracks or reference colors with tips"),L("需一棵树和核型分段或可投影的种间区块","Add a tree and karyotypes or paintable crosses")],
        ["ancestry",L("核对祖先核型假说中的相邻区块","Check neighbors in proposed ancestral orders"),L("在核型树中选择内部节点，填写假说与来源","Select an internal node in the karyotype tree and add a sourced model")]]],
      ["events","ks",L("加倍假说","Duplication"),L("哪些后代和对照支持同一假说？","Which descendants and controls fit the hypothesis?"),
       L("先框选自比 Ks 区间，比较不同带宽和去掉一条染色体的结果。再手动选分支，核对局部外群和家族。峰值不能直接换算成年代。","Brush a self Ks window. Vary bandwidth and omit one chromosome at a time. Nominate a branch and check local outgroups and families. A peak is not a date."),
       "event",L("记录分支假说","Record a hypothesis"),[
        ["ks",L("比较自比、种间和外群曲线","Compare self, cross and control curves"),L("需有效 Ks，检查筛选、来源列或补算","Check filters, column or add valid Ks estimates")],
        ["contrast",L("分支后代与外部对照并列","Compare descendants with controls"),L("为可见分支的假说指定自比来源与 Ks 区间","Link a visible branch to a self run and Ks window")],
        ["rates",L("比较不同局部外群的分化位置","Compare divergence modes across local outgroups"),L("导入有根树及 ortholog_ks.tsv 或 ksrates 结果","Supply a rooted tree and ortholog_ks.tsv or ksrates")],
        ["paralogs",L("核对同一 HOG 在各物种的自比基因对","Audit self pairs within the same HOG"),L("用 N0 成员表，在分支对照选择有基因 ID 的自比假说","Add N0 members and choose a self contrast with gene IDs")],
        ["copytree",L("核查每组拷贝的树拓扑和跨物种锚点","Compare gene trees and cross-species anchors"),L("导入 N0.tsv 和多拷贝基因树，按物种树选分支","Add N0.tsv and gene-copy trees, then select a species clade")]]],
      ["lineages","atlas",L("物种树与定根","Species tree"),L("物种树上的分支有多少位点支持？","How many loci support a branch?"),
       L("用最外侧分割确定根，再标记完整外群集合。先看根的位置是否一致，再检查无根内部分割。基因树一致性无法证实定根。","Use the outermost split to root the tree. Mark all outgroups separately. Compare rooted and unrooted splits. Gene concordance cannot confirm the root."),
       "ml",L("准备 IQ-TREE 2 任务","Set up IQ-TREE 2"),[
        ["atlas",L("对齐事件、家族变化和核型","Align events, changes and tracks"),L("导入 Newick 树，明确拓扑或时间单位","Load a Newick tree and specify topology or time units")],
        ["topology",L("分开看全树与内群冲突","Compare full tree and ingroup splits"),L("提供同一物种集合的两棵树","Add a second tree with the same tips")],
        ["concordance",L("检查可判定位点、冲突和缺失物种","Inspect decisive loci, conflicts and missing taxa"),L("提供物种树和单基因树集合","Supply species and gene trees")]]],
      ["clock","ages",L("时间与校准","Divergence times"),L("换一套校准，分支时间变化多少？","How sensitive is the time estimate to calibration?"),
       L("先看后验链和有效先验，再按完整后代集合对齐两棵树。节点可比不保证通向它的整条分支也可比。","Inspect posterior and effective prior chains first. Match clades on the full tree. Compare a branch only when its parent also matches."),
       "dates",L("准备 MCMCTree 任务","Set up MCMCTree"),[
        ["chains",L("核对轨迹、R̂、有效样本量和先验","Check traces, R̂, ESS and priors"),L("读入附带两条采样链的 MCMCTree 任务包","Load an MCMCTree result with two chains")],
        ["ages",L("比较节点年龄、区间与事件位置","Check age shifts, intervals and event placement"),L("导入时间树 A、B，分别给出每单位 Ma","Supply time trees A and B with individual Ma scales")]]],
      ["genes","families",L("扩张与收缩","Gene families"),L("外群和时间树如何影响家族变化？","Do outgroups or dates affect family changes?"),
       L("先确认末端拷贝，再看祖先估计。每次只改一个条件，比较重复、去掉外群或更换时间树的结果。家族级 P 值不能定位分支。","Check tip counts before ancestral estimates. Vary one factor per refit. Compare repeats, ingroup-only sampling or alternate dates. Family tests cannot localize a branch."),
       "cafe",L("准备 CAFE5 任务","Set up CAFE5"),[
        ["copies",L("家族成员和物种拷贝矩阵","Inspect members and copy numbers"),L("导入 N0.tsv、家族计数表或配套 count.tab","Add N0.tsv, a family count table or matched count.tab")],
        ["families",L("逐分支追踪增加与减少的家族","Trace increases and decreases on branches"),L("需有根树及分支汇总或匹配的 CAFE5 结果","Add a rooted tree and branch counts or CAFE5 outputs")],
        ["refit",L("核对配对家族与两侧独有的记录","Audit shared and unpaired reconstructions"),L("两套匹配的 CAFE5 重建均需变化表与拷贝数表","Supply matched CAFE5 changes and counts for two fits")],
        ["locations",L("在现生染色体上查找变化家族成员","Locate extant members of changing families"),L("需 N0 成员、配套的 CAFE5 结果和可定位的基因 ID","Add N0 members, matched CAFE5 outputs and gene positions")]]]
    ];
  }
  function guide(key=""){
    const s=E.result&&S(),v=s&&V(),n=names(),ok=chart=>s?.charts.includes(chart);
    const routes=guideRoutes();
    const selected=routes.find(r=>r[0]===key)||routes.find(r=>r.at(-1).some(([k])=>k===v?.chart))||routes[0];
    const [id,,label,question,tip,action,actionText,steps]=selected;
    const nav=routes.map(([k,symbol,title])=>btn("guide-step",title,symbol,k===id?"is-on":"",
        `data-key="${k}" aria-pressed="${k===id}"`)).join("");
    const items=steps.map(([k,usable,need])=>{
      const available=ok(k);
      return `<div class="ex-route-item ${available?"":"ex-route-wait"}">
        ${available?btn("chart",n[k],k,"ex-quiet",`data-chart="${k}"`):`<span>${icon(k)}${esc(n[k])}</span>`}
        <div>${esc(available?usable:need)}</div></div>`;
    }).join("");
    const jump=action==="event"?(
      s?.branches.some(r=>r.visible)&&s.series.some(r=>r.left===r.right&&r.n)?
      btn("add-event",actionText,"add"):muted(L("先准备物种树和有效自比 Ks。","Add a tree and self Ks to link an event."))):
      btn("guide-task",actionText,"run","",`data-key="${action}"`);
    dialog(L("分析向导","Analysis guide"),
      `<div class="ex-route-info">${s?tag(s.demo?L("模拟","Demo"):L("当前项目","Project"),s.demo?"ex-warm":""):""}
        <strong>${esc(s?.name||"PhytoFlow")}</strong>
        ${s?esc([s.tips.length+" "+L("物种","taxa"),v.outgroups.length+" "+L("外群","outgroups"),
        s.charts.length+" / "+routes.reduce((m,r)=>m+r.at(-1).length,0)+" "+L("视图可用","views available")].join(" · ")):""}</div>
      <div class="ex-route"><div class="ex-topics" role="group" aria-label="${L("研究问题","Research questions")}">${nav}</div>
      <section aria-label="${esc(label)}"><h3>${esc(question)}</h3>${muted(tip)}
      <div class="ex-route-steps">${items}</div>
      <div class="ex-actions">${jump}${s?.tips.length>1?btn("out",L("设置外群","Outgroups"),"outgroups","ex-small"):""}</div>
      </section></div>`+muted(L("点绿色图名进入当前项目。灰色行说明所需条件。关闭程序前请导出项目 ZIP 以保留设置。","Open available views in green. Gray rows show prerequisites. Export the project ZIP to keep your settings.")),
      btn("atlas-check",L("八物种真实示例","Eight-species example"),"atlas")+
      (PlantStudies.available?btn(s?"demo-check":"demo",L("五物种公开项目","Five-genome study"),"atlas"):"")+
      (s?btn("exports",L("导出","Export"),"export"):"")+
      btn(s&&!s.demo?"edit":"new",s&&!s.demo?L("追加或修改数据","Edit inputs"):L("导入自己的数据","Import my data"),"add","ex-primary"),"ex-large");
    if(key)$("ex-dialog").querySelector(".ex-topics .is-on")?.focus({preventScroll:true});
  }
  function setZoom(n,anchor){
    const viewport=$("ex-viewport"),paper=$("ex-picture");
    const area=viewport.getBoundingClientRect(),old=paper.getBoundingClientRect();
    if(!old.width||!old.height)return;
    const ax=anchor?.clientX??area.left+viewport.clientWidth/2;
    const ay=anchor?.clientY??area.top+viewport.clientHeight/2;
    const x=(ax-old.left)/old.width,y=(ay-old.top)/old.height;
    E.zoom=Math.max(.02,Math.min(6,n));
    paper.style.width=E.zoom*100+"%";
    root.querySelector('[data-ex="reset-zoom"]').textContent=Math.round(E.zoom*100)+"%";
    const rect=paper.getBoundingClientRect();
    viewport.scrollBy(rect.left+x*rect.width-ax,rect.top+y*rect.height-ay);
    $("ex-tip").hidden=true;
  }
  function originalSize(){
    const width=$("ex-picture").firstElementChild.viewBox.baseVal.width;
    setZoom(width/Math.max(1,$("ex-viewport").clientWidth));
  }
  function fitAll(){
    const vp=$("ex-viewport"),r=$("ex-picture").firstElementChild.viewBox.baseVal;
    const h=parseFloat(getComputedStyle(vp).maxHeight);
    setZoom(Math.min(1,Math.max(h-2,1)*r.width/(vp.offsetWidth*r.height)));
    vp.scrollTo(0,0);
    vp.scrollIntoView({block:"nearest"});
  }
  function showSide(enabled){
    E.side=enabled;
    root.classList.toggle("ex-side-open",enabled);
    const b=root.querySelector('[data-ex="side"]');
    b.classList.toggle("ex-quiet",enabled);
    b.setAttribute("aria-pressed",String(enabled));
  }
  function toggleWide(){
    E.wide=!E.wide;
    showSide(false);
    root.classList.toggle("ex-expanded",E.wide);
    const b=root.querySelector('[data-ex="wide"]');
    b.title=E.wide?L("退出大图","Exit"):L("大图","Expand");
    b.setAttribute("aria-label",b.title);
    if(E.wide)root.scrollTop=0;
    else b.scrollIntoView({block:"nearest"});
    $("ex-tip").hidden=true;
  }
  async function act(k,key="",el=null){
    if(k.startsWith("ct-"))return window.EvolutionCopies.handle(k,key);
    if(k.startsWith("model-")||k.startsWith("order-"))return window.EvolutionOrder.handle(k,key);
    switch(k){
    case "paralog-focus":return palChange({family:key[0],species:key[1]});
    case "pal-grade":return palChange({control_state:key===V().paralogs.control_state?"all":key,page:1,family:""});
    case "pal-every":return palChange({subset:"all_descendants",control_state:"all",change:"all",query:"",page:1,family:""});
    case "pal-cohort":return palCohortDialog(S().paralogs,V().paralogs);
    case "pal-cohort-apply":{
      const controls=$("ex-pal-cohort").value;
      const selected=[...$("ex-pal-controls").querySelectorAll("input:checked")].map(n=>n.value);
      if(!selected.length)throw new Error(L("请至少选择一个分支外的对照物种。","Select at least one non-descendant control."));
      return palChange({controls,selected_controls:controls==="custom"?selected:[],control_state:"all",page:1,family:""});
    }
    case "pal-page":return palChange({family:"",page:+key});
    case "pal-pair-page":return palChange({pair_page:+key});
    case "pal-seq-page":return palChange({seq_page:+key});
    case "pal-clear":return palChange({query:"",page:1,family:""});
    case "pal-search":return dialog(L("筛选根层家族","Filter root HOGs"),
      field(L("家族 ID 含有","Family ID contains"),input("ex-pal-query",V().paralogs.query,"text",'maxlength="160" autocomplete="off"'))+
      field(L("页码","Page"),input("ex-pal-page",V().paralogs.page,"number",`min="1" max="${S().paralogs.pages}"`))+
      muted(L("查找 ID 会在当前筛选范围内从第一页开始。","Changing the search starts at page one in the active filters.")),
      btn("pal-find",L("应用","Apply"),"paralogs","ex-primary"));
    case "pal-find":{
      const query=$("ex-pal-query").value.trim(),p=$("ex-pal-page").valueAsNumber;
      const page=query!==V().paralogs.query||!Number.isInteger(p)||p<1||p>S().paralogs.pages?1:p;
      return palChange({query,page,family:""});
    }
    case "pal-inputs":return palInputs(S().paralogs);
    case "pal-apply":{
      const choices=S().paralogs.taxa.map((t,i)=>[t.taxon,$("ex-pal-source-"+i)?.value]).filter(v=>v[1]);
      return palChange({sources:Object.fromEntries(choices),page:1,family:""});
    }
    case "pal-link":{
      const d=S().paralogs,t=d.taxa.find(a=>a.taxon===V().paralogs.species),r=d.selected.details[+key];
      return dialog(d.selected.family+" · "+t.taxon,muted(t.name)+
        panel([1,2].map(j=>stepCard(r["gene"+j],r["chr"+j]+" · "+number(r["rank"+j]),"pal-gene",r["gene"+j])).join(""))+
        dataRow(d.method,val(r.ks))+dataRow(L("涉及区块数","Contributing blocks"),number(r.blocks))+
        dataRow(L("代表区块筛选 P","Block filter P"),probability(r.block_p))+
        muted(L("重复出现的无序对只计一次。优先打开参与 Ks 计算的区块。点基因查看局部共线。","Each unordered pair is counted once. A sampled block takes precedence. Select a gene for local synteny.")),
        btn("pal-block",L("打开区块 #","Open block #")+r.block,"dots","ex-primary",`data-key="${attr(r.block)}"`));
    }
    case "pal-gene":return change({chart:"locus",locus:{gene:key,species:V().paralogs.species,radius:V().locus.radius}});
    case "pal-block":return change({chart:"dots",window:null,block:key,
      comparison:S().paralogs.taxa.find(a=>a.taxon===V().paralogs.species).name});
    case "pal-copies":return change({chart:"copies",ingroup_only:false,copies:{family:V().paralogs.family,
      species:V().paralogs.species,page:S().paralogs.selected.copies_page}});
    case "pal-fit":return change({chart:"families",family:V().paralogs.family,ingroup_only:false},"push",S().paralogs.branch);
    case "pal-refit":return change({chart:"refit",refit:{branch:S().paralogs.branch,query:V().paralogs.family,subset:"all"}});
    case "pal-open":return change({chart:"paralogs",hypothesis:key,paralogs:{}});
    case "topo-clade":return change({topology_focus:key===V().topology_focus?"":key});
    case "topo-clear":return change({topology_focus:""});
    case "age-clade":return change({chart:"ages",age_focus:key});
    case "loc-edge":return locationChange({branch:key,species:"",chromosome:"",query:"",start:0,gate:"all",direction:"both"});
    case "loc-chr":return locationChange({chromosome:S().locations.chromosomes[+key],start:0});
    case "loc-interval":{
      const [j,x]=key.split(":").map(Number);
      return locationChange({chromosome:S().locations.chromosomes[j],start:x,direction:"all",query:""});
    }
    case "marker-clear":{
      const node=$("ex-picture").querySelector(".ex-band-picked");
      clearMarker();
      node?.focus();
      return;
    }
    case "marker-locate":{
      const item=E.result.targets[key];
      if(V().chart!=="chromosomes"||!S().atlas||item?.[0]!=="marker-run")return;
      const [species,chromosome,start,,group]=item[1];
      return locationChange({species,chromosome,start:group?start:0,size:0,direction:"all",gate:"all",query:""});
    }
    case "loc-options":return locationDialog();
    case "loc-style":return locationChange({separate:$("ex-loc-scale").value==="1",natural:$("ex-loc-order").value==="1",size:+$("ex-loc-size").value,start:0});
    case "loc-find":return dialog(L("按基因或家族检索","Find a gene or family"),
      field(L("基因或家族 ID 含有","Gene or family ID contains"),input("ex-loc-query",V().locations.query,"text",'maxlength="200" autocomplete="off"'))+
      muted(L("检索当前物种的已定位成员，保留家族范围并清除区间与方向限制。","Search the mapped members of this taxon within the family set. Reset sequence and direction filters.")),
      btn("loc-apply",L("检索","Search"),"","ex-primary"));
    case "loc-apply":return locationChange({query:$("ex-loc-query").value.trim(),chromosome:"",start:0,direction:"all"});
    case "loc-reset":return locationChange({query:""});
    case "loc-clear":return locationChange({chromosome:"",start:0});
    case "loc-page":return locationChange({page:+key});
    case "loc-seq-page":return locationChange({chromosome:S().locations.sequence_pages[+key-1],start:0});
    case "loc-coverage":return locationCoverage();
    case "loc-species":return locationChange({species:key,chromosome:"",query:"",start:0});
    case "loc-gene":return locationGene(+key);
    case "loc-trace":return change({chart:"families",family:S().locations.rows[+key].family,ingroup_only:false},"push",V().locations.branch);
    case "loc-copies":return change({chart:"copies",copies:S().locations.rows[+key].copies,ingroup_only:false});
    case "loc-locus":return change({chart:"locus",locus:{species:V().locations.species,gene:S().locations.rows[+key].gene,radius:V().locus.radius}});
    case "refit-edge":return refitChange({branch:key});
    case "refit-screen":{
      await refitChange({subset:key,query:""});
      $("ex-refit-filter")?.scrollIntoView({block:"nearest"});
      return;
    }
    case "refit-page":return refitChange({page:+key});
    case "refit-reset":return refitChange({query:""});
    case "refit-find":return dialog(L("检索家族","Find a family"),field(L("家族 ID 含有","Family ID contains"),
      input("ex-refit-query",V().refit.query,"text",'maxlength="160" autocomplete="off"'))+
      muted(L("按 ID 片段检索两次拟合的全部家族。","Search the union of both fits by part of a family ID.")),
      btn("refit-apply",L("查找","Find"),"","ex-primary"));
    case "refit-apply":return refitChange({query:$("ex-refit-query").value.trim(),subset:"all"});
    case "refit-family":return refitFamily(+key);
    case "refit-trace":return change({chart:"families",family:key,ingroup_only:false},"push",S().refit.edge.branch);
    case "gcf-edge":return change({chart:"concordance",concordance_edge:key});
    case "gcf-cell":return change({concordance_edge:key[0],gene_index:key[1]});
    case "gcf-page":return change({gene_index:1+(+key-1)*S().concordance.size});
    case "gcf-go":{
      const i=$("ex-gcf-index");
      if(i.value&&i.reportValidity())return change({gene_index:+i.value});
      return;
    }
    case "copy-column":return copyChange({family:S().copies.ids[+key],members_page:1});
    case "copy-cell":return copyChange({family:S().copies.ids[key[0]],species:S().copies.taxa[key[1]],members_page:1});
    case "grid-open":return change({member_grid:{}});
    case "grid-from-pal":return change({chart:"copies",member_grid:{},copies:{family:V().paralogs.family}});
    case "grid-close":return change({member_grid:null});
    case "grid-jump":return gridJump(S().member_grid);
    case "grid-swap":return choosePair(V().member_grid.column,V().member_grid.row);
    case "grid-match":{
      const g=S().member_grid,m=g.matchings[+key],start=t=>g.ranges.find(row=>row[0]===t)[1];
      return choosePair(start(m.left),start(m.right));
    }
    case "grid-apply":
      if(!$("ex-grid-jump").reportValidity())return;
      return choosePair(+$("ex-grid-jump-row").value,+$("ex-grid-jump-column").value);
    case "grid-pair":return choosePair(key[0],key[1]);
    case "grid-locus":{
      const g=S().member_grid[key];
      return change({chart:"locus",locus:{species:g.taxon,gene:g.gene,radius:V().locus.radius}});
    }
    case "grid-block":{
      const d=S().member_grid.selected.evidence[+key];
      return change({chart:"dots",comparison:d.comparison,block:d.block,window:null});
    }
    case "copy-filter":return copyDialog();
    case "copy-focus":return copyChange({focus:!V().copies.focus});
    case "copy-reset":return change({copies:{}});
    case "copy-apply":{
      if(!$("ex-copy-jump").reportValidity())return;
      return change({copies:{limits:V().copies.limits,query:$("ex-copy-query").value.trim(),order:$("ex-copy-order").value,
        subset:$("ex-copy-choice").value,page:+$("ex-copy-jump").value||1}});
    }
    case "copy-page":return copyChange({page:+key,family:"",members_page:1});
    case "copy-members":return copyChange({members_page:+key});
    case "copy-link":return change({chart:"locus",locus:{species:V().copies.species,gene:S().copies.genes[+key].id,radius:V().locus.radius}});
    case "copy-gene":return change({chart:"copies",copies:S().anchor_family,ingroup_only:false});
    case "copy-trace":return change({chart:"families",family:V().copies.family});
    case "copy-return":return change({chart:"copies",copies:{family:V().family,page:S().observed_page}});
    case "close":return closeDialog();
    case "story-add":{
      const kind=V().chart,report=S(),warning=warnings();
      return Story.add({name:names()[kind]||kind,source:L("比较进化","Comparative evolution")+(report.atlas?" · Brassicaceae / Owoyemi et al. (2026)":report.public_study?" · Brassicales / RefSeq":""),svg:E.result.svg,demo:!!report.demo,
        method:[kind,...(report.atlas?[report.atlas.credit,report.atlas.license,...report.atlas.links,report.atlas.en]:[]),...report.warnings.map(w=>warning[w]||w)].join(" · ").slice(0,1500),
        caption:L("图形保留当前比较和显示范围。外类群与物种选择请在原项目中核对。","Snapshot of the current comparison and display. Verify species and outgroup roles in the original project.")});
    }
    case "help":return guide();
    case "sources":return sourcesDialog();
    case "catalog":return allViews();
    case "view-info":return viewInfo(key);
    case "atlas-check":
      if(!E.result)return openStart("atlas");
      return dialog(L("重新打开八物种真实示例","Open the eight-species example"),
        muted(L("切换项目会替换当前视图。需要保留修改时请先导出项目 ZIP。","This replaces the current view. Export a project ZIP first to keep changes.")),
        btn("atlas",L("切换项目","Switch project"),"atlas")+btn("exports",L("先导出","Export first"),"export","ex-primary"));
    case "atlas":return openStart("atlas");
    case "joint-evolution":closeDialog();return Comparative.open("species");
    case "guide-step":return guide(key);
    case "demo-check":return dialog(L("打开五物种公开项目","Open five-genome study"),
      muted(L("切换后将关闭当前交互视图。请先用项目 ZIP 保存自己的设置。","Opening the study will close your current view. Save a project ZIP first to keep your settings.")),
      btn("demo",L("打开五物种公开项目","Open five-genome study"),"atlas")+btn("exports",L("先导出","Export first"),"export","ex-primary"));
    case "demo":return adopt(await post("reference"));
    case "load":return $("ex-open").click();
    case "volumes":return window.EvolutionVolumes.show();
    case "vol-open":return window.EvolutionVolumes.open();
    case "vol-select":return $("ex-vol-select").click();
    case "vol-clear":return window.EvolutionVolumes.clear();
    case "extend":return $("ex-extend").click();
    case "extend-apply":{
      E.waitTitle=L("正在整合补算并重新统计","Merging Ks and recomputing statistics");
      adopt(await tracked(E.result.id+"/extend/"+key));
      return toast(L("已合并补算。请另存项目 ZIP。","Ks added. Save a new project ZIP."));
    }
    case "undo":if(E.history.length)return change(E.history[E.history.length-1],"undo");return;
    case "redo":if(E.future.length)return change(E.future[E.future.length-1],"redo");return;
    case "zoom":return setZoom(E.zoom+.25);
    case "minus":return setZoom(E.zoom-.25);
    case "reset-zoom":return setZoom(1);
    case "native-size":return originalSize();
    case "fit":return fitAll();
    case "side":return showSide(!E.side);
    case "wide":return toggleWide();
    case "rate-branch":{
      const r=S().rates.rows[+key];
      if(r.components)return markerEstimate(r);
      return change({chart:"atlas",ingroup_only:false},"push",r.clade);
    }
    case "rate-event":return eventDialog("");
    case "rate-probe":return change({rate_probe:!V().rate_probe,rate_probe_page:1});
    case "rate-trial":return probeDetails(+key);
    case "rate-edge":return change({rate_edge:S().rates.probe.overview[+key].name});
    case "rate-check":{
      const ev=key?S().events.find(e=>e.name===key):null;
      const rate_series=ev?.source||V().comparison;
      const rate_focal=S().series.find(x=>x.name===rate_series).left;
      const window=ev?.interval||V().window;
      return change({chart:"rates",comparison:rate_series,window,rate_series,rate_focal,rate_page:1,rate_edge:ev?.branch||"",rate_probe:false,rate_probe_page:1,block:"",x_max:Math.max(V().x_max,window[1])});
    }
    case "rate-overlay":return dialog(L("叠加目标物种的自比对","Overlay the focal self-comparison"),
      field(L("分布","Focal distribution"),select("ex-rate-source",[["",L("关闭叠加","No overlay")],...S().rates.series],V().rate_series,L("选择比较","Select series")))+
      notice(L("请先确认直系同源与旁系同源的 Ks 估计方法和序列筛选具有可比性。更换比较后会清除旧的 Ks 区间。","Verify comparable ortholog and paralog Ks estimators and sequence filters before combining. Switching comparisons clears the old interval.")),
      btn("rate-apply",L("确认设置","Apply"),"rates","ex-primary"));
    case "rate-apply":{
      const name=$("ex-rate-source").value;
      return change({rate_series:name,...(name&&name!==V().comparison?{comparison:name,window:null,block:""}:{})});
    }
    case "rate-ks":return change({chart:"ks",comparison:key,block:"",window:key===V().comparison?V().window:null});
    case "ret-open":return change({chart:"retention",retention:{own:V().comparison,subset:"hit"}});
    case "ret-find":{
      const r=S().retention;
      dialog(L("按参考位置查找","Find reference position"),
        field(L("基因 ID 或 染色体:序号","Gene ID or sequence:rank"),input("ex-ret-query",V().retention.query,"text",'maxlength="200"'))+
        field(L("结果序号","Match number"),input("ex-ret-index",r.cursor||1,"number",'min="1" max="1000000" step="1"'))+
        muted(L("按当前条件做部分匹配。更改检索词后，改为检索全部有锚点的位置。","Substring search. Changing the text searches all anchored positions.")),
        btn("ret-apply",L("查找","Find"),"locus","ex-primary"));
      $("ex-ret-query").oninput=()=>$("ex-ret-index").value="1";return;
    }
    case "ret-apply":{
      if(!$("ex-ret-index").reportValidity())return;
      const query=$("ex-ret-query").value.trim();
      return retentionChange({query,cursor:+$("ex-ret-index").value||1,...(query!==V().retention.query?{subset:"all",chromosome:""}:{})});
    }
    case "ret-reset":return retentionChange({query:""});
    case "ret-locus":{
      const {reference,detail:d}=S().retention;
      return act("locus-jump",[reference,d.chromosome,d.rank]);
    }
    case "ret-edge":return act("ret-block",[S().retention.own,S().retention.detail.edges[+key].block]);
    case "ret-block":return change({chart:"dots",comparison:key[0],block:key[1],window:key[0]===S().retention.own?V().window:null});
    case "ret-chr":return retentionChange({chromosome:S().retention.chromosome===key?"":key,query:""});
    case "ret-filter":return retentionChange({subset:key,query:"",chromosome:""});
    case "ret-next":case "ret-prev":return retentionChange({cursor:S().retention.cursor+(k==="ret-prev"?-1:1)});
    case "locus-select":return locusDialog();
    case "locus-block":{
      const r=S().locus.rows[+key];
      return change({chart:"dots",comparison:r.comparison,block:r.block,window:null});
    }
    case "locus-point":{
      const b=S().selection, side=+el.dataset.side;
      return act("locus-jump",[side?active().right:active().left,side?b.c2:b.c1,b.points[+key][side]]);
    }
    case "locus-jump":return change({chart:"locus",locus:{species:key[0],chromosome:key[1],rank:key[2],radius:V().locus.radius}});
    case "locus-auto":case "locus-apply":{
      const locus={species:$("ex-locus-taxon").value,radius:V().locus.radius};
      if(k==="locus-apply"){
        const gene=$("ex-locus-gene").value.trim();
        if(gene)locus.gene=gene;
        else{
          locus.chromosome=$("ex-locus-chr").value.trim();
          locus.rank=+$("ex-locus-rank").value;
          if(!locus.chromosome||!Number.isSafeInteger(locus.rank)||locus.rank<1)throw Error(L("填写基因 ID 或染色体及正整数序号。","Enter an ID or a chromosome and positive integer rank."));
        }
      }
      return change({chart:"locus",locus,block:""});
    }
    case "chart":{
      const chart=el?.dataset.chart||key;
      if(chart==="locations"&&isTree()&&S().location_branches.includes(E.focus))return act("loc-edge",E.focus);
      if(chart==="retention"&&V().chart==="ks"){
        const own=Object.hasOwn(S().retention_pairs,V().comparison)?V().comparison:"";
        return change({chart,retention:{own},window:own?V().window:null});
      }
      return change({chart});
    }
    case "omit-row":return omissionDetails(+key);
    case "prefix-toggle":{
      const a=active(),n=a.n+a.missing;
      return change({ks_prefix:V().ks_prefix?0:(n>48?48:Math.ceil(n/2)),ks_omit:false,block:""});
    }
    case "prefix-size":return change({ks_prefix:+key});
    case "prefix-apply":{
      const f=$("ex-prefix-num");
      if(f?.reportValidity())return change({ks_prefix:+f.value});
      return;
    }
    case "prefix-boundary":return change({chart:"dots",block:S().block_selection.cutoffs[0]});
    case "omit-toggle":return change({ks_omit:!V().ks_omit,ks_omit_page:1,ks_prefix:0});
    case "overlays":return overlays();
    case "overlays-apply":return applyOverlays();
    case "settings":return settings();
    case "config-apply":return applyConfig();
    case "out":return outgroups();
    case "out-apply":return change({outgroups:[...root.querySelectorAll(".ex-out input:checked")].map(n=>n.value),ingroup_only:false,reference:V().paint_mode==="groups"?V().reference:"",paint_chr:""});
    case "toggle-in":return change({ingroup_only:!V().ingroup_only});
    case "tree-details":return change({tree_details:!V().tree_details},"push",E.focus);
    case "rotate-node":{
      const flips=new Set(V().tree_flips);
      if(flips.has(key))flips.delete(key);else flips.add(key);
      return change({tree_flips:[...flips]},"push",key);
    }
    case "branch":case "deselect":{
      E.focus=k==="deselect"?null:key;
      if(E.wide&&E.focus)showSide(true);
      accentBranch();
      inspect();
      const box=$("ex-inspector");
      box.scrollTop=0;
      if(box.getBoundingClientRect().top>window.innerHeight-60||box.getBoundingClientRect().top<0)
        box.scrollIntoView({block:"nearest"});
      return;
    }
    case "event":case "add-event":return eventDialog(key);
    case "families-branch":case "families-list":return familiesDialog(k==="families-branch");
    case "trace":return change({family:key,chart:"families"},"push",$("ex-f-branch").value);
    case "family-reset":return change({family:""},"push",E.focus);
    case "f-search":return familyRows();
    case "f-page":return familyRows(+key);
    case "contrast":return change({chart:"contrast",hypothesis:key});
    case "tree-sheet":{
      const ev=S().events.find(e=>e.name===key);
      return change({chart:"atlas",tree_ks:key,tree_details:true,ingroup_only:false,
        tree_paint:V().tree_paint==="none"?"auto":V().tree_paint,
        tree_ks_sources:V().tree_ks===key?V().tree_ks_sources:{}},"push",ev.branch);
    }
    case "tree-sources":return profileSources();
    case "tree-sources-set":{
      const sources=S().tree_profiles.rows.map((r,i)=>[r.taxon,$("ex-profile-"+i)?.value]).filter(x=>x[1]);
      return change({tree_ks_sources:Object.fromEntries(sources)});
    }
    case "tree-profile":{
      const window=S().tree_profiles.interval;
      return change({chart:"ks",comparison:key,block:"",window,ks_overlay:"only",ks_omit:false,x_max:Math.max(V().x_max,window[1])});
    }
    case "branch-link":return change({chart:"atlas",ingroup_only:false},"push",key);
    case "self-link":{
      const ev=S().events.find(e=>e.name===V().hypothesis);
      return change({chart:"ks",comparison:key,window:ev.interval,block:"",x_max:Math.max(V().x_max,ev.interval[1])});
    }
    case "cross-link":return change({chart:"dots",comparison:key,window:null,block:""});
    case "out-ref":return change({chart:"projection",reference:key,paint_mode:key===V().reference?V().paint_mode:"chromosomes",paint_chr:"",block:""});
    case "time-trace":return change({chart:"chains",parameter:key,prior_clock:V().chart==="chains"&&V().prior_clock});
    case "prior-trace":return change({chart:"chains",parameter:key,prior_clock:true});
    case "clock-kind":return change({prior_clock:key==="prior"});
    case "apply-runs":{
      const m=$("ex-run-min"),g=$("ex-run-gap");
      if(m.reportValidity()&&g.reportValidity())return change({paint_min:+m.value,paint_gap:+g.value,paint_page:1});
      return;
    }
    case "toggle-boundary":return change({paint_detail:!V().paint_detail,paint_page:1,paint_chr:""});
    case "boundary-step":return change({paint_boundary:+key,paint_page:1});
    case "boundary-page":return change({paint_page:+key});
    case "boundary-group":return change({paint_detail:false,paint_chr:key});
    case "boundary-open":{
      const q=S().projection.junctions.rows[+key];
      return act("boundary-block",[q.name,q.block]);
    }
    case "boundary-block":return change({chart:"dots",comparison:key[0],block:key[1],window:null});
    case "paint-focus":return change({paint_chr:V().paint_chr===key?"":key});
    case "tree-strips":return change({chart:"projection"});
    case "paint-link":return paintedRegion(key);
    case "paint-page":return paintedRegion(E.region,+key);
    case "paint-block":return change({chart:"dots",comparison:E.region[0],window:null,block:key});
    case "event-save":return saveEvent();
    case "remove":return change({events:V().events.filter(e=>e.name!==key)});
    case "evidence":{
      const ev=S().events.find(e=>e.name===key);
      if(!ev?.source||!S().series.some(a=>a.name===ev.source&&a.n))return eventDialog(key);
      return change({chart:"ks",comparison:ev.source,window:ev.interval,x_max:Math.max(V().x_max,ev.interval[1]),block:""});
    }
    case "chromosome":case "paint":return change({chart:"chromosomes",focus:key});
    case "depth":case "ks":return change({chart:k});
    case "comparison":case "depth-pair":return change({chart:V().chart==="depth"?"dots":V().chart,comparison:key,window:V().ks_prefix?V().window:null,block:""});
    case "peak":return change({window:active().peaks[+key].interval,block:""});
    case "bin":return change({window:key,block:""});
    case "clear-window":return change({window:null});
    case "see-dots":return change({chart:"dots"});
    case "switch-block":return change({chart:V().chart==="dots"?"circle":"dots"});
    case "block":case "clear-block":return change({block:key});
    case "detail":return detail();
    case "search":return search();
    case "page":return search(+key);
    case "exports":return exportsDialog();
    case "ks-check":return ksCheckDialog();
    case "save":{
      E.waitTitle=L("正在导出","Exporting")+" · "+(key==="book"?L("多页图册","PDF atlas"):key.toUpperCase());
      E.waitDetail=key==="zip"?L("整理项目输入、统计表和独立复图脚本。","Collecting study inputs, result tables and replay scripts."):"";
      if(key==="ks-compare"||key==="ks-all"){
        E.waitTitle=L("比较 NG86 与 YN00","Comparing NG86 and YN00");
        E.waitDetail=L("核对共同锚点并计算峰位变化。较大的工程需要一些时间。","Checking common anchors and peak stability. Large studies can take a while.");
      }
      const result=await post(E.result.id+"/export",{fmt:key});
      E.waitTitle=L("正在保存","Saving");
      E.waitDetail="";
      await saveFile(result);
      closeDialog();return;
    }
    default:return window.EvolutionInputs?.handle(k,key,el);
    }
  }
  function clearMarker(){
    const picked=$("ex-picture").querySelector(".ex-band-picked");
    if(picked){
      picked.classList.remove("ex-band-picked");
      picked.setAttribute("aria-pressed","false");
    }
    $("ex-pin")?.remove();
  }
  function selectMarker(node){
    if(E.processing||!node?.classList.contains("ex-marker"))return;
    const key=node.dataset.target;
    const [type,[species,chrom,start,end,group,unit,category,order]]=E.result.targets[key];
    const atlas=!!S().atlas;
    if(type!==(atlas?"marker-run":"track-run")||species!==V().focus||V().chart!=="chromosomes")return;
    clearMarker();
    const first=$("ex-picture").querySelector('.ex-marker[tabindex="0"]');
    if(first)first.setAttribute("tabindex","-1");
    node.setAttribute("tabindex","0");
    node.setAttribute("aria-pressed","true");
    node.classList.add("ex-band-picked");
    if(E.wide)showSide(true);
    const box=$("ex-inspector"),card=document.createElement("div");
    card.id="ex-pin";
    const clear=btn("marker-clear",L("取消","Clear"),"","ex-quiet ex-small");
    const extent=start==null||start===end?number(end):number(start)+"–"+number(end);
    if(atlas){
      card.innerHTML=panel(subhead(group?L("选中色带","Selected band"):L("选中序列","Selected sequence"),clear)+
        muted(species+" · "+chrom)+dataRow(L("标记序位","Marker ranks"),extent)+
        (group?dataRow(L("拟南芥染色体","A. thaliana chromosome"),group):"")+
        btn("marker-locate",group?L("查看起点所在区间","Inspect start bin"):L("查看该序列成员","View sequence members"),"locations","ex-primary",`data-key="${attr(key)}"`));
    }else{
      const axis=unit==="bp"?L("位置 (bp)","Position (bp)"):L("基因序位","Gene order");
      card.innerHTML=panel(subhead(group?L("选中的核型分段","Selected segment"):L("染色体标注","Chromosome annotation"),clear)+
        dataRow(L("物种","Species"),species)+dataRow(L("染色体","Chromosome"),chrom)+
        dataRow(group?axis:L("末段终点","Last annotated end")+" · "+axis,extent)+
        (group?dataRow(L("分组","Group"),group):muted(L("末段终点取自输入标注，不代表染色体全长。","The last annotation may end before the chromosome does.")))+
        (category==null?"":dataRow(L("类别","Class"),number(category)))+
        (order==null?"":dataRow(L("次序","Order"),number(order))));
    }
    box.prepend(card);
    box.scrollTop=0;
    const rect=card.getBoundingClientRect();
    if(rect.top>window.innerHeight-60||rect.bottom<60)card.scrollIntoView({block:"nearest"});
  }
  function bindMarkers(svg,find){
    // The text drawn over a band shares the rectangle's target. Expose one focus stop per band.
    const kind=S().atlas?"marker-run":"track-run";
    const marks=[...svg.querySelectorAll("rect[data-target]")].filter(node=>find(node)?.[0]===kind);
    if(!marks.length)return;
    $("ex-picture").setAttribute("role","group");
    const first=Math.max(0,marks.findIndex(node=>find(node)[1][4]));
    for(const [i,node] of marks.entries()){
      node.classList.add("ex-marker");
      node.setAttribute("tabindex",i===first?"0":"-1");
      node.setAttribute("role","button");
      node.setAttribute("aria-pressed","false");
      node.setAttribute("aria-label",find(node)[2]);
    }
    svg.onkeydown=ev=>{
      if(E.processing||ev.altKey||ev.ctrlKey||ev.metaKey)return;
      const i=marks.indexOf(ev.target);
      if(i<0)return;
      let j=i;
      switch(ev.key){
      case "ArrowLeft":case "ArrowUp":j=Math.max(0,i-1);break;
      case "ArrowRight":case "ArrowDown":j=Math.min(marks.length-1,i+1);break;
      case "Home":j=0;break;
      case "End":j=marks.length-1;break;
      case "Enter":case " ":break;
      default:return;
      }
      ev.preventDefault();
      marks[j].focus();
      selectMarker(marks[j]);
    };
    return new Map(marks.map(node=>[node.dataset.target,node]));
  }
  function bindChart(){
    const svg=$("ex-picture").firstElementChild, tip=$("ex-tip");
    const find=el=>E.result.targets[el.closest("[data-target]")?.dataset.target];
    const bands=V().chart==="chromosomes"?bindMarkers(svg,find):null;
    if(isTree()||V().chart==="topology"){
      $("ex-picture").setAttribute("role","group");
      for(const node of svg.querySelectorAll('line[data-target][opacity="0.001"]')){
        const [type,key,label]=find(node);
        if(type!=="branch"&&type!=="topo-clade")continue;
        node.classList.add("ex-branch-hit");
        node.setAttribute("aria-label",label);
        node.setAttribute("role","button");
        node.setAttribute("tabindex","0");
        node.onkeydown=ev=>{
          if(ev.key==="Enter"||ev.key===" "){
            ev.preventDefault();
            busy(()=>act(type,key));
          }
        };
      }
    }
    const viewport=$("ex-viewport");
    const local=ev=>new DOMPoint(ev.clientX,ev.clientY).matrixTransform(svg.getScreenCTM().inverse());
    let drag=null, skipped=false;
    const ks=V().chart==="ks"&&!V().ks_omit&&!V().ks_prefix,bottom=svg.viewBox.baseVal.height-107-Number(svg.getAttribute("data-footer")||0);
    viewport.addEventListener("wheel",ev=>{
      if(!ev.ctrlKey&&!ev.metaKey)return;
      ev.preventDefault();
      if(E.processing||drag||!ev.deltaY)return;
      const delta=ev.deltaY*(ev.deltaMode===1?16:ev.deltaMode===2?320:1);
      setZoom(E.zoom*Math.exp(-Math.max(-.28,Math.min(.28,delta*.002))),ev);
    },{passive:false});
    viewport.onkeydown=ev=>{
      if(E.processing||drag||ev.metaKey||ev.ctrlKey||ev.altKey)return;
      if(ev.key==="+"||ev.key==="=")setZoom(E.zoom+.25);
      else if(ev.key==="-")setZoom(E.zoom-.25);
      else if(ev.key==="0")setZoom(1);
      else if(ev.key==="1")originalSize();
      else if(ev.key.toLowerCase()==="f")fitAll();
      else return;
      ev.preventDefault();
    };
    viewport.onscroll=()=>{if(!drag?.rect)tip.hidden=true};
    function tooltip(ev,label){
      if(!label){tip.hidden=true;return}
      tip.textContent=label;tip.hidden=false;
      tip.style.left=Math.max(4,Math.min(window.innerWidth-tip.offsetWidth-8,ev.clientX+14))+"px";
      tip.style.top=(ev.clientY+tip.offsetHeight+26>window.innerHeight?
        Math.max(5,ev.clientY-tip.offsetHeight-10):ev.clientY+14)+"px";
    }
    const toKs=x=>+((x-91)*V().x_max/757).toFixed(5);
    const limit=x=>Math.min(848,Math.max(91,x));
    svg.onpointerdown=ev=>{
      if(!ev.isPrimary||E.processing||drag||ev.button>1)return;
      skipped=false;
      const p=local(ev);
      const brush=ks&&ev.button===0&&!ev.shiftKey&&p.x>=91&&p.x<=848&&p.y>=147&&p.y<=bottom;
      if(brush){
        drag={start:p.x,client:ev.clientX,id:ev.pointerId};
      }else if(ev.pointerType!=="touch"&&(viewport.scrollWidth>viewport.clientWidth||viewport.scrollHeight>viewport.clientHeight)){
        if(ev.button===1)ev.preventDefault();
        drag={pan:true,id:ev.pointerId,x:ev.clientX,y:ev.clientY,left:viewport.scrollLeft,top:viewport.scrollTop};
      }
    };
    svg.onpointermove=ev=>{
      if(E.processing)return;
      if(!drag||drag.id!==ev.pointerId)return tooltip(ev,find(ev.target)?.[2]);
      if(drag.pan){
        const dx=ev.clientX-drag.x,dy=ev.clientY-drag.y;
        if(!drag.moving){
          if(Math.abs(dx)+Math.abs(dy)<5)return;
          svg.setPointerCapture(ev.pointerId);
          drag.moving=skipped=true;
          viewport.classList.add("ex-panning");
          tip.hidden=true;
        }
        viewport.scrollTo(drag.left-dx,drag.top-dy);
        return;
      }
      if(!drag.rect&&Math.abs(ev.clientX-drag.client)<5)return;
      if(!drag.rect){
        svg.setPointerCapture(ev.pointerId);
        const r=document.createElementNS(svg.namespaceURI,"rect");
        for(const [a,b] of Object.entries({y:147,height:bottom-147,fill:"#e7aa4e","fill-opacity":.24,stroke:"#bd7515","pointer-events":"none"}))r.setAttribute(a,b);
        drag.rect=r; svg.append(r);
      }
      const x=limit(local(ev).x),a=Math.min(drag.start,x),b=Math.max(drag.start,x);
      drag.rect.setAttribute("x",a);drag.rect.setAttribute("width",b-a);
      tooltip(ev,`Ks　${toKs(a)} – ${toKs(b)}`);
    };
    function reset(){
      viewport.classList.remove("ex-panning");
      drag?.rect?.remove();drag=null;tip.hidden=true;
    }
    svg.onpointerleave=()=>{if(!drag?.rect&&!drag?.moving)reset()};
    svg.onpointercancel=svg.onlostpointercapture=reset;
    svg.onpointerup=ev=>{
      if(drag?.id!==ev.pointerId)return;
      if(drag.rect){
        skipped=true;
        const x=limit(local(ev).x);
        const lo=toKs(Math.min(drag.start,x)),hi=toKs(Math.max(drag.start,x));
        if(hi>lo)busy(()=>change({window:[lo,hi],block:""}));
      }
      reset();
    };
    if(ks){svg.style.touchAction="pan-y";svg.style.cursor="crosshair"}
    else svg.style.cursor="grab";
    svg.onclick=ev=>{
      const item=find(ev.target);
      if(skipped||!item||item[0]==="group"||item[0]==="axis")return;
      tip.hidden=true;
      if(item[0]==="marker-run"||item[0]==="track-run"){
        return selectMarker(bands?.get(ev.target.closest("[data-target]").dataset.target));
      }
      busy(()=>act(item[0]==="event"?"evidence":item[0],item[1]));
    };
  }
  root.addEventListener("click",ev=>{
    const b=ev.target.closest("[data-ex]");
    if(b&&!b.disabled)busy(()=>act(b.dataset.ex,b.dataset.key,b));
  });
  root.addEventListener("change",ev=>{
    const k=ev.target.id,v=ev.target.value;
    if(k==="ex-wide-view")busy(()=>act("chart",v));
    if(k==="ex-overlay-kind")$("ex-overlay-list").hidden=v!=="custom";
    if(k==="ex-ret-own")busy(()=>change({retention:{own:v},comparison:v,block:"",window:null}));
    if(k==="ex-ret-cross")busy(()=>retentionChange({cross:v,query:"",chromosome:""}));
    if(k==="ex-ret-seq")busy(()=>retentionChange({chromosome:v,query:""}));
    if(k==="ex-ret-subset")busy(()=>retentionChange({subset:v}));
    if(k==="ex-copy-subset")busy(()=>copyChange({subset:v,page:1,family:"",members_page:1}));
    if(k==="ex-menu-compact")busy(()=>act("chart",v));
    if(k==="ex-loc-edge")busy(()=>locationChange({branch:v,query:""}));
    if(k==="ex-loc-species")busy(()=>act("loc-species",v));
    if(k==="ex-loc-chr")busy(()=>locationChange({chromosome:v,start:0}));
    if(k==="ex-loc-gate")busy(()=>locationChange({gate:v}));
    if(k==="ex-loc-sign")busy(()=>locationChange({direction:v}));
    if(k==="ex-refit-edge")busy(()=>refitChange({branch:v}));
    if(k==="ex-refit-filter")busy(()=>refitChange({subset:v}));
    if(k==="ex-copy-family")busy(()=>copyChange({family:v,members_page:1}));
    if(k==="ex-grid-row"||k==="ex-grid-column"){
      const {row,column}=V().member_grid;
      const i=k==="ex-grid-row"?+v:row,j=k==="ex-grid-row"?column:+v;
      busy(()=>i===j?choosePair(column,row):choosePair(i,j));
    }
    if(k==="ex-copy-taxon")busy(()=>copyChange({species:v,members_page:1}));
    if(k==="ex-focus")busy(()=>act("paint",v));
    if(k==="ex-reference")busy(()=>change({reference:v,paint_mode:"chromosomes",paint_chr:""}));
    if(k==="ex-paint-mode")busy(()=>change({paint_mode:v,paint_chr:""}));
    if(k==="ex-boundary")busy(()=>act("boundary-step",v));
    if(k==="ex-paint-natural")busy(()=>change({paint_natural:$("ex-paint-natural").checked}));
    if(k==="ex-tree-paint"){
      const ref=v.startsWith("ref:")?S().references[+v.slice(4)]:"";
      busy(()=>change(ref?{tree_paint:"reference",reference:ref,paint_mode:ref===V().reference?V().paint_mode:"chromosomes",paint_chr:""}:{tree_paint:v,paint_chr:""}));
    }
    if(k==="ex-parameter")busy(()=>change({parameter:v}));
    if(k==="ex-clock-kind")busy(()=>act("clock-kind",v));
    if(k==="ex-gcf-edge")busy(()=>change({concordance_edge:v}));
    if(k==="ex-age-focus")busy(()=>change({age_focus:v}));
    if(k==="ex-age-page")busy(()=>change({age_focus:S().ages.rows[+v*S().ages.page_size].clade}));
    if(k==="ex-paint-chr")busy(()=>change({paint_chr:v}));
    if(k==="ex-rate-focal")busy(()=>change({rate_focal:v,rate_series:"",rate_page:1,rate_probe:false,rate_edge:""}));
    if(k==="ex-probe-edge")busy(()=>act("rate-edge",v));
    if(k==="ex-probe-page")busy(()=>change({rate_probe_page:+v}));
    if(k==="ex-rate-page")busy(()=>change({rate_page:+v}));
    if(k==="ex-link-page"||k==="ex-radius"){
      const n=S().locus;
      const locus=n.rank?{species:n.species,chromosome:n.chromosome,rank:n.rank,radius:n.radius}:V().locus;
      busy(()=>change({locus:{...locus,...(k==="ex-radius"?{radius:+v}:{page:+v})}}));
    }
    if(k==="ex-hypothesis")busy(()=>act("contrast",v));
    if(k==="ex-tree-window")busy(()=>change({tree_ks:v,tree_ks_sources:{}}));
    if(k==="ex-pal-hyp")busy(()=>act("pal-open",v));
    if(k==="ex-pal-change")busy(()=>palChange({change:v,page:1,family:""}));
    if(k==="ex-pal-subset")busy(()=>palChange({subset:v,page:1,family:""}));
    if(k==="ex-pal-grade")busy(()=>palChange({control_state:v,page:1,family:""}));
    if(k==="ex-pal-species")busy(()=>palChange({species:v,seq_page:1+Math.floor(S().paralogs.taxa.findIndex(r=>r.taxon===v)/S().paralogs.page_size)}));
    if(k==="ex-compare")busy(()=>act("comparison",v));
    if(k==="ex-omit-page")busy(()=>change({ks_omit_page:+v}));
    if(k==="ex-sort"||k==="ex-only")busy(()=>search());
    if(k==="ex-f-branch"||k==="ex-f-sign"||k==="ex-f-bh")busy(()=>familyRows());
  });
  root.addEventListener("input",ev=>{
    if(ev.target.id==="ex-prefix-range")$("ex-prefix-num").value=ev.target.value;
    if(ev.target.id==="ex-prefix-num"&&ev.target.validity.valid)$("ex-prefix-range").value=ev.target.value;
  });
  root.addEventListener("submit",ev=>{ev.preventDefault()});
  document.addEventListener("keydown",ev=>{
    if(ev.key==="Enter"&&ev.target.id==="ex-prefix-num"){ev.preventDefault();busy(()=>act("prefix-apply"));return}
    if(ev.key==="Enter"&&["ex-copy-query","ex-copy-jump"].includes(ev.target.id)){ev.preventDefault();busy(()=>act("copy-apply"));return}
    if(ev.key==="Enter"&&ev.target.id==="ex-loc-query"){ev.preventDefault();busy(()=>act("loc-apply"));return}
    if(ev.key==="Enter"&&ev.target.id==="ex-refit-query"){ev.preventDefault();busy(()=>act("refit-apply"));return}
    if(ev.key==="Enter"&&["ex-pal-query","ex-pal-page"].includes(ev.target.id)){ev.preventDefault();busy(()=>act("pal-find"));return}
    if(ev.key==="Enter"&&["ex-ret-query","ex-ret-index"].includes(ev.target.id)){ev.preventDefault();busy(()=>act("ret-apply"));return}
    if(ev.key==="Enter"&&ev.target.id==="ex-f-query"){ev.preventDefault();busy(()=>familyRows());return}
    if(!root.classList.contains("active")||E.processing||!E.result||$("ex-dialog").open)return;
    if(ev.key==="Escape"&&E.wide)toggleWide();
    if(ev.key==="Enter"&&ev.target.id==="ex-query"){ev.preventDefault();busy(()=>search())}
    if((ev.metaKey||ev.ctrlKey)&&ev.key.toLowerCase()==="z"&&!ev.target.matches("input,select,textarea")){
      ev.preventDefault();busy(()=>act(ev.shiftKey?"redo":"undo"));
    }
  });
  window.Evolution={
    orderTools:{panel,dataRow,paintedRegion,showSide,copyPager},
    async fromPan(payload,stillHere){
      if(E.processing)throw Error(L("请等待进化工作台完成当前操作。","Wait for the active evolution job."));
      const active=E.result;
      const result=await post("from-pan",payload);
      if(!stillHere()||E.result!==active||E.processing)return;
      if(!$("ex-content"))mount();
      adopt(result);
      switchView("evolution");
    },
    show(projectFile){
      if(!$("ex-content"))mount();
      if(projectFile){
        if(E.processing)return toast(L("请等待当前操作完成。","Wait for the current operation."));
        if(!E.result||confirm(L("打开项目并替换当前进化视图？","Replace this evolution workspace?"))){
          busy(async()=>adopt(await tracked("open",projectFile,upload)),L("核对并重算进化项目","Verifying and recomputing the project"));
        }
      }else showStart();
    },
    languageChanged(){
      if(!$("ex-content"))return;
      mount();if(E.result)render();else if(E.processing)emptyWorkspace(true);else emptyWorkspace();
    },
    inputs:{E,S,V,L,post,upload,tracked,adopt,change,busy,dialog,btn,ib,stepCard,field,input,select,muted,notice,options,tag,saveFile,closeDialog,root,message,subhead,number},
  };
})();
