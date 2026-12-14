/* Session-only WGCNA controls. Tables never become commands or project paths. */
window.Coexpression=(()=>{
  "use strict";
  const L=(cn,en)=>state.lang==="zh"?cn:en;
  const base="/api/coexpression/";
  const steps=["prepare","loading","read","power","tom","modules","traits","edges","complete"];
  const stage=s=>L(["校验输入","加载 R","表达过滤与样本质控","软阈值","拓扑重叠","切树与合并","性状与成员关系","提取边","完成"][steps.indexOf(s)]||s,s);
  const initial=()=>({expression:"",traits:"",scale:"counts",engine:"native",target:"",max_genes:1500,min_size:30,
    merge:.25,power:0,fit_cut:.8,weight:.1,hub:.8,edge_policy:"coverage",edge_limit:30000,synthetic:false});
  let kitBusy=false,form=initial(),open=false,job="",result=null,busy=false,progress="",error="",engineInfo,transfer,saveBlob,requestStop=false,loading=false;
  const btn=(id,label,primary=false)=>`<button type="button" class="btn ${primary?"primary":"secondary"} small" id="wc-${id}">${label}</button>`;
  const area=(id,title,hint)=>`<div class="rs-area"><div><label for="wc-${id}">${title}</label>
    <label class="rs-file">${L("导入表格","Import")}<input type="file" data-wfile="${id}" accept=".tsv,.txt,.csv"></label></div>
    <textarea data-w="${id}" id="wc-${id}" wrap="off" spellcheck="false" rows="4" placeholder="${hint}"></textarea></div>`;
  const num=(id,title,min,max,step=1)=>`<label class="rs-field"><span>${title}</span><input data-w="${id}" type="number" min="${min}" max="${max}" step="${step}" required></label>`;
  function mount(onResult,save){
    transfer=onResult;saveBlob=save;
    $("wc").innerHTML=`<details class="rs-card wc-shell" id="wc-panel" ${open?"open":""}>
      <summary><span class="wc-mark">W</span><strong>${L("从表达矩阵拟合 WGCNA","Fit WGCNA from expression")}</strong>
        <span class="wc-meta" id="wc-meta"></span></summary>
      <form id="wc-form"><fieldset id="wc-fields"><div class="rs-split">
      ${area("expression",L("基因 × 样本","Genes × samples"),"gene_id   S1   S2   …")}
      ${area("traits",L("样本 × 性状","Samples × traits"),"sample   condition   hours   …")}
      </div>
      <small>${L("15–200 个独立样本。sample 必填，condition 自动拆成指示变量，其他性状需数值且有变异。请先处理缺失、批次或异常样本。","15–200 independent samples. Supply sample, optional condition indicators and varying numeric traits. Address missing values, batch effects and outliers upstream.")}</small>
      <div class="wc-options">
      <label class="rs-field"><span>${L("输入尺度","Input scale")}</span><select data-w="scale">
        <option value="counts">${L("整数计数 → log₂(CPM+1)","Counts → log₂(CPM+1)")}</option>
        <option value="log">${L("已标准化的对数值","Normalized log values")}</option></select></label>
      <label class="rs-field"><span>${L("GS 目标性状或组名","GS trait or group")}</span><input data-w="target" maxlength="160" placeholder="${L("默认为第一个性状","First trait by default")}"></label>
      ${num("max_genes",L("高变基因上限","Top variable genes"),50,3500)}
      ${num("power",L("软阈值 β · 0 自动","Power β · 0 auto"),0,30)}
      <label class="rs-field"><span>${L("计算位置","Engine")}</span><select data-w="engine">
        <option value="native">${L("本机 Rscript","Local Rscript")}</option><option value="wsl">Windows · WSL</option>
      </select></label></div>
      <details class="wc-advanced"><summary>${L("模块、筛选和导出参数","Modules, filters and export limits")}</summary>
      <div class="wc-options">
        ${num("min_size",L("最小模块","Min. module"),5,200)}
        ${num("merge",L("合并高度","Merge height"),0,.75,"any")}
        ${num("fit_cut",L("拟合 R² 下限","Min. fit R²"),.5,1,"any")}
        ${num("weight","TOM ≥",0,1,"any")}
        ${num("hub","|GS|, |MM| >",0,1,"any")}
        <label class="rs-field"><span>${L("超限保留策略","Edge selection")}</span><select data-w="edge_policy">
          <option value="coverage">${L("优先每个基因最强边","Top per gene first")}</option>
          <option value="strongest">${L("全局最强边","Global strongest")}</option></select></label>
        ${num("edge_limit",L("导出边数上限","Export edge cap"),1,50000)}
      </div></details>
      <small id="wc-engine"></small>
      <div class="rs-actions"><button type="submit" class="btn primary small" id="wc-run">${L("开始建网","Fit network")}</button>
        ${btn("kit",L("导出 R 计算包","Export R kit"))}${btn("clear",L("清空","Clear"))}</div>
      <small>${L("需要 R、WGCNA、dynamicTreeCut 和 matrixStats。计算包含原始输入，可在装好依赖的服务器执行 Rscript --vanilla fit.R。单次限 15 分钟。","Requires R, WGCNA, dynamicTreeCut and matrixStats. The kit includes inputs. Run Rscript --vanilla fit.R on a configured server. Desktop timeout 15 minutes.")}</small>
      </fieldset></form>
      <div id="wc-track" role="status"></div><div id="wc-results"></div></details>`;
    $("wc-panel").ontoggle=e=>open=e.target.open;
    $("wc-form").onsubmit=e=>{e.preventDefault();launch(false);};
    $("wc-kit").onclick=()=>{if($("wc-form").reportValidity())launch(true);};
    $("wc-clear").onclick=()=>{
      if(!confirm(L("清空建网输入和本次拟合结果？","Clear WGCNA inputs and the current fit?")))return;
      form=initial();job=error=progress="";result=null;mount(transfer,saveBlob);
    };
    for(const el of $("wc").querySelectorAll("[data-w]")){
      const k=el.dataset.w;
      const value=form[k],large=typeof value==="string"&&value.length>200000;
      el.value=large?value.split("\n",5).join("\n"):value;
      if(large){
        el.readOnly=true;
        el.title=L("大表只读预览前 5 行，计算使用全表。重新导入可替换。","Read-only first 5 lines. Analysis uses all rows. Import to replace.");
        const label=document.createElement("small");label.textContent=el.title;el.after(label);
      }
      el.oninput=()=>{
        form[k]=el.type==="number"?el.valueAsNumber:el.value;
        if(k==="engine")engines();
        if(result){result=null;job="";render();}
        error=progress="";track();
      };
    }
    for(const el of $("wc").querySelectorAll("[data-wfile]"))el.onchange=async()=>{
      const file=el.files[0];el.value="";
      if(!file||busy||loading)return;
      loading=true;track();
      try{
        if(file.size>24*1024*1024)throw Error("Maximum 24 MiB");
        const raw=new TextDecoder("utf-8",{fatal:true}).decode(await file.arrayBuffer());
        if(form.synthetic)form=initial();
        form[el.dataset.wfile]=raw;job=error=progress="";result=null;
      }catch(e){error=e.message;}
      finally{loading=false;if($("wc"))mount(transfer,saveBlob);}
    };
    engines();render();track();
  }
  async function engines(){
    try{engineInfo??=await api(base+"engines");}catch{return;}
    if(!$("wc-engine"))return;
    const found=engineInfo[form.engine];
    $("wc-engine").textContent=(form.synthetic?L("合成示例 · ","Synthetic · "):"")+(found?
      L("已找到启动程序。运行时检查 R 包，使用有符号 Pearson 网络。","Launcher found. R packages checked at runtime. Signed Pearson network."):
      L("未找到所选启动程序，可切换环境或导出计算包。","Launcher missing. Switch environment or export a kit."));
  }
  function track(){
    if(!$("wc"))return;
    $("wc-fields").disabled=busy||loading;
    const label=error||(loading?L("读取中","Reading"):progress);
    $("wc-meta").textContent=error?L("请检查输入或环境","Check inputs or environment"):label||L("本机或导出 R 计算包","Local or portable R kit");
    $("wc-track").innerHTML=`<div class="rs-status ${error?"rs-error":""}">${esc(label)}</div>${busy&&!kitBusy&&job?btn("stop",L("停止建网","Stop fit")):""}`;
    if($("wc-stop")){
      $("wc-stop").disabled=requestStop;
      $("wc-stop").onclick=async()=>{
        requestStop=true;track();
        try{await api(base+"cancel/"+job,{method:"POST"});}
        catch(e){error=e.message;requestStop=false;track();}
      };
    }
  }
  async function zip(route,body){
    const res=await fetch(base+route,{method:body?"POST":"GET",headers:{"X-PhytoFlow-Token":API_TOKEN,"Content-Type":"application/json"},body});
    if(!res.ok)throw Error((await res.json()).detail||res.status);
    saveBlob(await res.blob(),body?"PhytoFlow_WGCNA_kit.zip":"PhytoFlow_WGCNA_results.zip");
  }
  async function launch(kit){
    if(busy||loading)return;
    busy=true;kitBusy=kit;requestStop=false;error="";
    progress=kit?L("生成计算包…","Building kit…"):L("正在准备…","Preparing…");
    if(!kit){result=null;job="";render();}
    track();
    try{
      const body=JSON.stringify(form);
      if(kit){await zip("kit",body);progress=L("计算包已生成","Kit ready");return;}
      job=(await api(base+"start",{method:"POST",body})).id;
      for(;;){
        const res=await api(base+"status/"+job);
        if(res.state==="failed")throw Error(res.error);
        if(res.state==="cancelled"){progress=L("已停止","Cancelled");return;}
        if(res.state==="complete"){
          result=res.result;progress=L("拟合完成","Fit complete");render();return;
        }
        progress=stage(res.stage)+" · "+(Math.max(0,steps.indexOf(res.stage))+1)+" / "+steps.length;track();
        await new Promise(resolve=>setTimeout(resolve,800));
      }
    }catch(e){error=e.message;progress="";}
    finally{busy=false;kitBusy=false;track();}
  }

  function curve(data,cut){
    const x=p=>36+(Number(p)-1)*12,y=r=>154-133*Number(r);
    const points=data.filter(p=>Number.isFinite(+p.R2));
    return `<svg viewBox="0 0 410 188" role="img" aria-label="Power β · R²">
      ${[0,.5,1].map(r=>`<path d="M36 ${y(r)}H390" stroke="#d6dfdf"/><text x="30" y="${y(r)+4}" text-anchor="end">${r}</text>`).join("")}
      <path d="M36 ${y(cut)}H390" stroke="#c48b36" stroke-dasharray="3 3"/>
      <polyline points="${points.map(p=>[x(p.power),y(p.R2)].join(",")).join(" ")}" fill="none" stroke="#16847b" stroke-width="2"/>
      ${points.map(p=>`<circle cx="${x(p.power)}" cy="${y(p.R2)}" fill="${+p.selected?"#ef7642":"#147b72"}" r="${+p.selected?5:3}"><title>β ${p.power} · R² ${(+p.R2).toFixed(3)} · k ${(+p.mean_k).toFixed(2)}</title></circle>`).join("")}
      ${[1,5,10,15,20,25,30].map(p=>`<text x="${x(p)}" y="173" text-anchor="middle">${p}</text>`).join("")}
      <text x="386" y="14" text-anchor="end">R² / β</text></svg>`;
  }
  function render(){
    if(!$("wc-results"))return;
    if(!result){$("wc-results").replaceChildren();return;}
    const {summary:s,meta:m,associations:a,power,distribution,images}=result;
    const low=s.rule==="exploratory_fallback";
    const warning=Object.values(m.groups).some(n=>n<8)||!Object.keys(m.groups).length;
    const selected=power.find(r=>+r.selected);
    const strongest=[...a].sort((x,y)=>+x.padj-+y.padj||Math.abs(y.r)-Math.abs(x.r));
    const metrics=[[s.samples,L("样本","Samples")],[s.usable,L("初筛通过","Eligible")],[s.retained,L("入网基因","Retained")],
      [s.modules,L("模块","Modules")],[s.candidates,L("候选基因","Candidates")],[s.exported_edges,L("已导出边","Exported edges")]];
    const qc=Object.keys(images);
    $("wc-results").innerHTML=`<div class="rs-kpi">${metrics.map(([n,k])=>`<div><strong>${n.toLocaleString()}</strong><span>${k}</span></div>`).join("")}</div>
      <div class="wc-fit"><div><strong>β = ${s.power} · R² = ${Number.isFinite(+selected?.R2)?(+selected.R2).toFixed(3):"NA"} · ${esc(s.rule)}</strong>
      ${curve(power,m.settings.fit_cut)}</div><div>
      <strong>${L("模块与性状","Module–trait associations")} · ${esc(m.settings.target)}</strong>
      <div class="rs-scroll"><table><thead><tr><th>${L("模块","Module")}</th><th>${L("性状","Trait")}</th><th>r</th><th>BH</th></tr></thead><tbody>
      ${strongest.map(r=>`<tr><td>${esc(r.module)} (${distribution[r.module]})</td><td>${esc(r.trait)}</td>
      <td style="background:rgba(${+r.r<0?"55,132,197":"223,112,82"},${Math.abs(+r.r)*.42})">${(+r.r).toFixed(3)}</td><td>${(+r.padj).toPrecision(3)}</td></tr>`).join("")}
      </tbody></table></div></div></div>
      ${low?`<p class="rs-caption rs-caution">${L("未选到达标 β，采用探索性回退值。请复核软阈值、样本聚类及模块稳定性。","No power met the criteria. Exploratory fallback. Review fit, sample clustering and module stability.")}</p>`:""}
      ${warning?`<p class="rs-caption rs-caution">${L("分组未提供或至少一组少于 8 个样本，关联结果仅作探索。","Groups unknown or at least one group below 8. Interpret as exploratory.")}</p>`:""}
      <small>${L("已导出 / 达标边","Exported / passing edges")} ${s.exported_edges.toLocaleString()} / ${s.passing_edges.toLocaleString()} · TOM ≥ ${m.settings.weight}.
      ${L("截断前 / 后孤立点","Isolates before / after cap")} ${s.passing_isolates} / ${s.exported_isolates} · ${m.settings.edge_policy}.
      ${L("后续筛选与度数仅基于导出的边。关联按全部模块与性状组合做 BH 校正，候选不等于因果。","Downstream degree and filters use only exported edges. BH covers all module–trait pairs. Candidates do not establish causality.")}</small>
      ${qc.length?`<details class="wc-advanced"><summary>${L("样本树与模块合并检查","Sample tree and merging")}</summary>${qc.map(k=>`<img alt="${k}" src="data:image/png;base64,${images[k]}">`).join("")}</details>`:""}
      <div class="rs-actions">${btn("use",L("送入下方网络筛选","Filter this network"),true)}
      ${a.length<=1200?btn("trait",L("绘图工坊 · 模块热图","Studio · trait heatmap")):""}
      ${btn("download",L("下载全套结果和输入","Download fit and inputs"))}</div>`;
    const handle=fn=>async()=>{try{await fn();}catch(e){error=e.message;track();}};
    $("wc-use").onclick=handle(()=>transfer(result));
    $("wc-download").onclick=handle(()=>zip("result/"+job));
    if($("wc-trait"))$("wc-trait").onclick=handle(()=>window.BioCharts.openResearch("module_trait",
      [["module","trait","r","padj"],...a.map(r=>[r.module,r.trait,r.r,r.padj])],{title:"WGCNA · "+m.settings.target},m.synthetic));
  }
  function take(data,demo){
    if(busy||loading)throw Error(L("建网任务正在运行","WGCNA is busy"));
    if(form.expression&&!confirm(L("替换建网输入和现有拟合结果？","Replace WGCNA inputs and results?")))return false;
    form={...initial(),expression:data.primary,traits:data.secondary,synthetic:demo};
    open=true;result=null;job=error=progress="";
    return true;
  }
  return {mount,take};
})();
