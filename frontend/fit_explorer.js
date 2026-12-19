/* Explore one fixed network. Switching a trait never silently relabels the original GS. */
window.FitExplorer=(()=>{
  "use strict";
  const L=(zh,en)=>state.lang==="zh"?zh:en;
  const {fmt,prob,corr}=FitPlots, sessions=new WeakMap();
  const strip=svg=>svg.replace(/ (?:tabindex|role|aria-pressed|data-fit-[a-z]+)="[^"]*"/g,"");
  const control=(id,value,style="secondary")=>`<button type="button" class="btn small ${style}" id="wf-${id}">${value}</button>`;
  const select=(id,prompt,items,current)=>`<label class="wf-select">${prompt}<select id="wf-${id}">${items.map((v,i)=>`<option value="${i}" ${i===current?"selected":""}>${esc(v)}</option>`).join("")}</select></label>`;
  function parse(text){
    const [header,...rows]=text.trimEnd().split(/\r?\n/),names=header.split("\t");
    return rows.map(r=>{
      const a=r.split("\t");
      return Object.fromEntries(names.map((v,i)=>[v,a[i]]));
    });
  }
  function mount(fit,id,transfer,save){
    const host=$("wf-explore"), modules=Object.keys(fit.scores.modules), traits=fit.meta.traits;
    const target=fit.meta.settings.target, all=fit.associations;
    const best=all.map((a,i)=>({a,i})).filter(v=>v.a.trait===target).sort((u,v)=>+u.a.padj-+v.a.padj||Math.abs(+v.a.r)-Math.abs(+u.a.r))[0];
    const s=sessions.get(fit)||{chart:"matrix",i:best.i,sample:-1,beta:fit.summary.power,x:0,y:0,gene:"",
      search:"",only:false,offset:0,trial:+fit.meta.settings.hub,review:null,original:parse(fit.primary),audit:"",busy:false,zoom:true,near:null};
    if(!sessions.has(fit)){s.y=14*Math.floor(modules.indexOf(best.a.module)/14);s.x=8*Math.floor(traits.indexOf(target)/8);}
    sessions.set(fit,s);
    const active=()=>all[s.i],original=()=>active().trait===target;
    const rows=()=>original()?s.original:s.review?.trait===active().trait?s.derived:null;
    const testing=()=>s.chart==="sensitivity";
    const needsRows=k=>k==="mm"||k==="sensitivity";
    const figure=(compact=false)=>testing()?FitSensitivity.plot(fit,s,rows(),compact):FitPlots.make(fit,s,rows());
    const summary=f=>L("模块 ","Module ")+f.module+" × "+f.trait;
    const chartNames={
      matrix:L("模块热图","Trait map"),scatter:L("样本散点","Samples"),mm:L("GS 与 MM","GS vs MM"),sensitivity:L("阈值试算","Test cutoffs"),power:L("软阈值","Power"),
      ...(fit.trees.samples?{samples:L("样本树","Sample tree"),genes:L("模块树","Gene tree")}:{})
    };
    host.innerHTML=`<div class="wf-nav rs-inline" role="group" aria-label="WGCNA">
        ${Object.entries(chartNames).map(([k,name])=>`<button type="button" data-wf="${k}">${name}</button>`).join("")}</div>
      <div class="wf-grid"><div class="wf-left">
        <div class="wf-figure" id="wf-figure"></div><div class="rs-actions">
          ${control("svg",L("保存本图 SVG","Save SVG"))}
          ${control("add",L("加入报告","Add to report"))}
          ${control("network",L("绘制当前模块共表达网络","Plot module co-expression network"))}
          <small>${L("取本模块已导出 TOM 边中权重最高的 60 条，少于 60 条时全部绘制。无向共表达不代表调控方向。","Plot up to 60 highest-weight exported TOM edges within this module. Undirected co-expression does not imply regulatory direction.")}</small>
          <small id="wf-caption"></small></div>
      </div><aside class="wf-side">
        <div id="wf-choice"></div>
        <div id="wf-stats"></div><div id="wf-detail"></div>
        <div id="wf-audit" aria-live="polite"></div>
      </aside></div>
      <details class="wf-drill"><summary>${L("逐基因查看表达、候选和邻居","Explore gene expression, candidates and neighbors")} <span id="wf-n"></span></summary><div id="wf-genes"></div></details>`;
    const valid=()=>host.isConnected&&$("wf-explore")===host;
    const reset=()=>{s.offset=0;s.gene="";s.search="";s.only=false;s.near=null;};
    function pick(i,focus=false){
      const before=active();s.i=i;
      const a=active();
      if(before.trait!==a.trait){s.sample=-1;s.audit="";}
      reset();
      s.x=8*Math.floor(traits.indexOf(a.trait)/8);s.y=14*Math.floor(modules.indexOf(a.module)/14);
      if(!rows()&&needsRows(s.chart))s.chart="matrix";
      paint();
      if(focus)host.querySelector('[data-fit-cell="'+i+'"]')?.focus({preventScroll:true});
    }
    const choose=(m,t,focus=false)=>pick(all.findIndex(a=>a.module===m&&a.trait===t),focus);
    function chartNote(){
      if(s.chart==="power")return L("点选曲线查看参数，不会改变原拟合。","Inspect a point without changing the fit.");
      if(s.chart==="matrix")return L("点选方格联查样本和基因。方向键可跨页选择。","Select a cell to inspect. Arrow keys cross pages.");
      if(testing())return L("点图选门槛，或用滑块精调。","Click the plot or use the slider.");
      if(s.chart==="mm")return L("点选基因在下方定位。","Select a gene to locate its row.");
      if(["samples","genes"].includes(s.chart))return L("分支高度直接来自 R 聚类。","Original R merge heights.");
      return L("点选样本查看原始坐标。","Select a sample for its coordinates.");
    }
    function draw(){
      if(!valid())return;
      const controls=host.querySelectorAll("[data-wf]");
      for(const b of controls)b.setAttribute("aria-pressed",String(b.dataset.wf===s.chart));
      const box=$("wf-figure");
      host.classList.toggle("wf-testing",testing());
      if(!testing())box.onclick=null;
      box.innerHTML=figure(testing()&&box.clientWidth<500);
      $("wf-caption").textContent=chartNote();
      const svg=$("wf-figure").firstElementChild;
      svg.style.minWidth=testing()?"0":(["samples","genes"].includes(s.chart)?Math.min(2000,+svg.getAttribute("width")):510)+"px";
    }
    function details(){
      const a=active(),mu=modules.indexOf(a.module),tr=traits.indexOf(a.trait);
      $("wf-choice").innerHTML=select("module",L("模块","Module"),modules,mu)+select("trait",L("性状","Trait"),traits,tr);
      $("wf-module").onchange=e=>{choose(modules[+e.target.value],a.trait);$("wf-module").focus({preventScroll:true});};
      $("wf-trait").onchange=e=>{choose(a.module,traits[+e.target.value]);$("wf-trait").focus({preventScroll:true});};
      $("wf-stats").innerHTML=`<div><b>${corr(a.r,4)}</b><span>Pearson r</span></div><div><b>${prob(a.padj)}</b><span>BH</span></div>
        <small>n = ${a.n} · P = ${prob(a.pvalue)} · ${fit.distribution[a.module]} ${L("个基因","genes")}</small>`;
      const extra=$("wf-detail");
      if(testing()){
        const redraw=()=>{s.offset=0;draw();candidates();};
        const showHits=()=>{
          reset();s.only=true;host.querySelector(".wf-drill").open=true;candidates();
          $("wf-only").focus({preventScroll:true});$("wf-genes").scrollIntoView({block:"nearest"});
        };
        FitSensitivity.controls(fit,s,rows(),id,redraw,showHits);
        return;
      }
      const list=[...fit.power].sort((a,b)=>a.power-b.power),sel=list.findIndex(b=>+b.power===s.beta);
      if(s.chart==="power"){
        const r=list[sel];
        extra.innerHTML=select("beta",L("查看 β","Inspect β"),list.map(p=>p.power+(+p.selected?" ✓":"")),sel)+
          `<p>R² = ${fmt(r.R2,4)} · ${L("斜率","slope")} ${fmt(r.slope,4)} · k = ${fmt(r.mean_k)}</p>`;
        $("wf-beta").onchange=e=>{s.beta=+list[+e.target.value].power;draw();details();$("wf-beta").focus({preventScroll:true});};
      }else if(s.chart==="mm"){
        extra.innerHTML=`<p>${L("点选密集处可查看邻近基因。","Select a cluster to see nearby genes.")}</p>${control("zoom",s.zoom?L("统一坐标 −1 到 1","Show full range"):L("放大本模块范围","Fit axes to module"))}`;
        $("wf-zoom").onclick=()=>{s.zoom=!s.zoom;draw();details();};
      }else if(s.chart==="scatter"){
        const scores=fit.scores;
        extra.innerHTML=select("sample",L("定位样本","Sample"),[L("全部","All"),...scores.samples],s.sample+1)+
          (s.sample>=0?`<p>x = ${fmt(scores.traits[a.trait][s.sample],6)} · ME = ${fmt(scores.modules[a.module][s.sample],6)}</p>`:"");
        $("wf-sample").onchange=e=>{s.sample=+e.target.value-1;draw();details();$("wf-sample").focus({preventScroll:true});};
      }else{
        extra.innerHTML=`<p>${L("建网性状","Fitted trait")} <b>${esc(target)}</b><br>β = ${fit.summary.power} · ${FitPlots.rule(fit.summary.rule)}</p>`;
      }
    }
    function auditPanel(){
      if(testing()){
        $("wf-audit").innerHTML=`<div class="wf-alert">${L("试算固定模块与 TOM。按表中精度比较 |GS| 和 |MM|，两者都要严格超过门槛。原结果与网络筛选保持不变。","Tests use fixed modules and TOM. Both |GS| and |MM| must strictly exceed the cutoff at table precision. Fit and network flags are unchanged.")}
          <small>${original()?L("建网性状","Fitted trait"):L("已按所选性状重算 GS","GS recalculated")} · ${esc(active().trait)} · β = ${fit.summary.power} · ${FitPlots.rule(fit.summary.rule)}</small></div>`;
        return;
      }
      const a=active(),recomputed=s.review?.trait===a.trait;
      const message=recomputed?L("已复核原拟合","Fit cross-checked")+" · max |Δ| = "+Math.max(...Object.values(s.review.max_absolute_error)).toExponential(2):"";
      const need=!original()&&!rows();
      $("wf-audit").innerHTML=`<div class="wf-alert ${need?"new":""}">${need?
        L("此性状与原 GS 不同。按当前性状重算后才显示候选。","This trait differs from the fit. Recalculate GS to view its candidates."):
        L("GS 对应 ","GS for ")+esc(a.trait)+(original()?"":L(" · 探索性重算"," · exploratory recalculation"))}
        ${message?`<small>${message}</small>`:""}</div>
        <div class="rs-actions">${!recomputed?control("check",need?L("复核并重算 GS","Check & recalculate GS"):L("独立复核相关性","Check correlations")):""}
        ${rows()?control("use",L("只筛选本模块","Filter this module"),"primary"):""}</div>
        <small>${L("复核 Pearson 相关、P 和 BH。重算时固定模块和 TOM，BH 覆盖当前性状的全部入网基因。","Checks Pearson correlations, P and BH. Modules and TOM stay fixed. Gene BH covers this trait across all retained genes.")}</small>
        <div role="status" class="rs-status ${s.audit&&!s.busy?"rs-error":""}">${esc(s.audit)}</div>`;
      if($("wf-check")){
        $("wf-check").disabled=s.busy;
        $("wf-check").onclick=async()=>{
          s.busy=true;s.audit=L("从表达矩阵复核中…","Rechecking the expression matrix…");auditPanel();
          try{
            const response=await api("/api/coexpression/review/"+id,{method:"POST",body:JSON.stringify({trait:a.trait})});
            s.review=response;s.derived=parse(response.primary);s.audit="";
          }catch(e){s.audit=e.message;}
          finally{s.busy=false;}
          if(valid())paint();
        };
      }
      if($("wf-use"))$("wf-use").onclick=async()=>{
        try{await transfer(fit,a.module,original()?null:s.review);}catch(e){toast(e.message);}
      };
    }
    function candidates(){
      const view=$("wf-genes"),data=rows(),a=active();
      if(!data){
        $("wf-n").textContent="";
        view.innerHTML=`<p>${L("先按所选性状重算 GS，或选回拟合时的性状。","Recalculate GS or return to the fitted trait.")}</p>`;
        return;
      }
      const inModule=data.filter(r=>r.module===a.module).sort((a,b)=>
        Math.min(Math.abs(+b.GS),Math.abs(+b.MM))-Math.min(Math.abs(+a.GS),Math.abs(+a.MM)));
      const preview=testing(),pass=r=>preview?FitSensitivity.passes(r,s.trial):!!+r.candidate;
      const label=preview?L(" · 试算 t = "," · Test t = ")+s.trial:"";
      $("wf-n").textContent=" · "+a.module+label+" · "+inModule.filter(pass).length+" / "+inModule.length;
      view.innerHTML=`${preview?`<p class="wfc-notice">${L("试算列使用当前门槛。候选列、单基因详情和结果包沿用建网时设定的门槛。","The test column uses the selected cutoff. Candidate flags, profiles and fit archives retain the original cutoff.")} <b>t = ${s.trial}</b></p>`:""}
        <div class="rs-inline"><input id="wf-search" type="search" placeholder="${L("搜索基因 ID","Search gene ID")}" aria-label="Gene ID" value="${esc(s.search)}">
        <label><input type="checkbox" id="wf-only" ${s.only?"checked":""}> ${preview?L("仅试算通过","Test hits only"):L("仅候选","Candidates only")}</label>
        ${s.near?control("release",L("清除邻近筛选","Clear region")+" ("+s.near.size+")"):""}
        ${control("previous","←")} <span id="wf-range"></span>${control("next","→")}${control("tsv",L("导出筛选表","Save filtered TSV"))}</div>
        <div class="rs-scroll"><table><thead><tr><th>Gene ID</th><th>${L("表达与邻居","Profile")}</th><th>GS</th><th>GS · BH</th><th>MM</th><th>${L("达标度数","Passing degree")}</th><th>${L("导出度数","Export degree")}</th><th>${L("候选","Candidate")}</th>${preview?`<th>${L("试算","Test")}</th>`:""}</tr></thead><tbody id="wf-rows"></tbody></table></div>
        <small>${L("依次按 min(|GS|, |MM|) 降序。度数来自建网结果的全部模块。候选标记只按阈值，未使用显著性筛选。","Sorted by min(|GS|, |MM|). Degrees cover the full fit across modules. Candidate calls use thresholds only.")}</small>`;
      const size=12;
      function list(){
        const hits=inModule.filter(r=>(!s.near||s.near.has(r.gene_id))&&(!s.only||pass(r))&&r.gene_id.toLowerCase().includes(s.search.trim().toLowerCase()));
        $("wf-previous").disabled=s.offset===0;$("wf-next").disabled=s.offset+size>=hits.length;
        $("wf-tsv").disabled=!hits.length;
        $("wf-range").textContent=hits.length?(s.offset+1)+"–"+Math.min(hits.length,s.offset+size)+" / "+hits.length:"0";
        $("wf-rows").innerHTML=hits.slice(s.offset,s.offset+size).map(r=>`<tr ${r.gene_id===s.gene?'class="wf-highlight"':""}>
          <td>${preview?esc(r.gene_id):`<button type="button" data-wf-mark="${esc(r.gene_id)}">${esc(r.gene_id)}</button>`}</td><td><button type="button" data-wf-gene="${esc(r.gene_id)}">${L("查看表达","Inspect")}</button></td><td>${corr(r.GS,5)}</td><td>${prob(r.GS_padj)}</td>
          <td>${corr(r.MM,5)}</td><td>${+r.passing_degree}</td><td>${+r.exported_degree}</td><td>${+r.candidate?"✓":"—"}</td>${preview?`<td>${pass(r)?"✓":"—"}</td>`:""}</tr>`).join("");
        $("wf-tsv").onclick=()=>{
          const fields=["gene_id","module","GS","GS_pvalue","GS_padj","MM","candidate","passing_degree","exported_degree"];
          const raw=[["trait","fit_trait","synthetic",...fields,...(preview?["reference_cutoff","test_cutoff","passes_test"]:[])],
            ...hits.map(r=>[a.trait,target,fit.meta.synthetic,...fields.map(k=>r[k]),...(preview?[fit.meta.settings.hub,s.trial,Number(pass(r))]:[])])];
          save(new Blob([raw.map(row=>row.join("\t")).join("\n")+"\n"],{type:"text/tab-separated-values;charset=utf-8"}),
            "PhytoFlow_"+a.module+(fit.meta.synthetic?"_demo":"")+(preview?"_test_"+s.trial:"")+"_genes.tsv");
        };
      }
      $("wf-search").oninput=e=>{s.search=e.target.value;s.offset=0;list();};
      if($("wf-release"))$("wf-release").onclick=()=>{reset();draw();candidates();};
      $("wf-only").onchange=e=>{s.only=e.target.checked;s.offset=0;list();};
      $("wf-previous").onclick=()=>{s.offset=Math.max(0,s.offset-size);list();};
      $("wf-next").onclick=()=>{s.offset+=size;list();};
      list();
    }
    function paint(){
      if(!valid())return;
      if(!rows()&&needsRows(s.chart))s.chart="matrix";
      draw();details();auditPanel();candidates();
    }
    function setChart(k){
      if(needsRows(k)&&!rows()){
        s.audit=L("请先按所选性状重算 GS。","First recalculate GS for this trait.");auditPanel();
        $("wf-check")?.focus();return;
      }
      if(testing()!==(k==="sensitivity"))reset();
      s.chart=k;paint();
    }
    host.onclick=e=>{
      const b=e.target.closest("[data-wf],[data-fit-cell],[data-fit-power],[data-fit-sample],[data-fit-gene],[data-wf-mark],[data-wf-gene]");
      if(!b)return;
      const d=b.dataset;
      if(d.wf)setChart(d.wf);
      else if(d.fitCell!=null)pick(+d.fitCell);
      else if(d.fitPower!=null){
        s.beta=+[...fit.power].sort((a,b)=>a.power-b.power)[+d.fitPower].power;draw();details();
      }else if(d.fitSample!=null){s.sample=+d.fitSample;draw();details();}
      else if(d.fitGene){
        s.gene=d.fitGene;s.search="";s.only=false;s.offset=0;
        const cx=+b.getAttribute("cx"),cy=+b.getAttribute("cy");
        s.near=new Set([...$("wf-figure").querySelectorAll("[data-fit-gene]")].filter(mark=>
          Math.hypot(+mark.getAttribute("cx")-cx,+mark.getAttribute("cy")-cy)<=9).map(mark=>mark.dataset.fitGene));
        host.querySelector("details").open=true;draw();candidates();
        $("wf-genes").scrollIntoView({block:"nearest"});
      }else if(d.wfGene){
        GeneProfile.open(id,fit,d.wfGene,active().trait,save);
      }else if(d.wfMark){
        s.gene=d.wfMark;setChart("mm");$("wf-figure").scrollIntoView({block:"center"});
      }
    };
    $("wf-figure").onkeydown=e=>{
      if(e.target.dataset.fitCell==null)return;
      const delta={ArrowLeft:[0,-1],ArrowRight:[0,1],ArrowUp:[-1,0],ArrowDown:[1,0]}[e.key];
      if(!delta)return;
      e.preventDefault();
      const m=modules[modules.indexOf(active().module)+delta[0]],t=traits[traits.indexOf(active().trait)+delta[1]];
      if(m&&t)choose(m,t,true);
    };
    // Keep both axes and the current cutoff in view on smaller screens.
    if(window.ResizeObserver){
      const resize=new ResizeObserver(()=>{
        if(!valid()){resize.disconnect();return;}
        const box=$("wf-figure");
        if(testing()&&box.firstElementChild&&
          (box.clientWidth<500)!==(box.firstElementChild.viewBox.baseVal.width<500))draw();
      });
      resize.observe($("wf-figure"));
    }
    const snapshot=()=>strip(figure());
    $("wf-network").onclick=async e=>{
      if(!rows()){
        s.audit=L("请先按所选性状重算 GS。","First recalculate GS for this trait.");auditPanel();
        $("wf-check")?.focus();return;
      }
      const button=e.currentTarget,a=active();
      button.disabled=true;
      try{
        await transfer(fit,a.module,original()?null:s.review,()=>valid()&&active()===a);
      }catch(err){if(valid())toast(err.message);}
      finally{button.disabled=false;}
    };
    $("wf-svg").onclick=()=>{
      const name="PhytoFlow_WGCNA_"+s.chart+(fit.meta.synthetic?"_demo":"");
      save(new Blob([snapshot()],{type:"image/svg+xml"}),name+".svg");
    };
    $("wf-add").onclick=()=>{
      const a=active(),parameters=fit.meta.settings;
      const note=["n = "+fit.summary.samples,fit.summary.retained+L(" 个入网基因"," retained genes"),
        "β = "+fit.summary.power+" ("+FitPlots.rule(fit.summary.rule)+")",
        "R "+fit.summary.R,"WGCNA "+fit.summary.engine];
      let caption=L("已保留原始聚类分支高度。","Original dendrogram merge heights.");
      if(testing()){
        caption=FitSensitivity.caption(fit,s,rows());
        note.push("GS · "+a.trait+" | "+L("原始目标","Fitted target")+" · "+target+" | "+L("试算门槛","Test cutoff")+" "+s.trial);
      }else if(["mm","matrix","scatter"].includes(s.chart)){
        caption=summary(a)+" · r = "+corr(a.r,5)+" · BH = "+prob(a.padj)+L("。关联不代表因果。",". Association does not imply causality.");
        if(s.chart==="mm")note.push("GS · "+a.trait+"  |  "+L("原始目标","Fitted target")+" · "+target+"  |  "+L("候选阈值","Candidate cutoff")+" "+parameters.hub);
      }else if(s.chart==="power")caption=L("自动达标需负斜率、平均连接度 ≥ 1 且 R² ≥ ","Automatic selection requires negative slope, mean connectivity ≥ 1 and R² ≥ ")+parameters.fit_cut;
      if(fit.summary.rule==="exploratory_fallback")caption+=" "+L("软阈值使用探索性回退。","Exploratory fallback power.");
      window.Story.add({source:"WGCNA",name:chartNames[s.chart],svg:snapshot(),caption,method:note.join(" · "),demo:fit.meta.synthetic});
    };
    paint();
  }
  return {mount};
})();
