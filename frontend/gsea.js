/* Per-tool drafts stay in this window. Only explicit requests run a fit or prepare a plot. */
window.RnaAnalysis=(()=>{
  "use strict";
  const L=(zh,en)=>state.lang==="zh"?zh:en;
  const titles=()=>({
    gsea:L("排序富集","Ranked enrichment"),
    design:L("多因素比较","Batch-adjusted contrast"),
    trends:L("时间趋势","Time trends")
  });
  const specs=()=>({
    gsea:[
      ["ranks",L("基因排序","Gene ranking"),"gene_id\tmetric"],
      ["sets",L("基因集成员","Set membership"),"set_id\tgene_id"]
    ],
    design:[
      ["counts",L("原始基因计数","Raw counts"),"gene_id\ts1\ts2\t…"],
      ["design",L("样本与批次","Sample sheet"),"sample_id\tcondition\tbatch"]
    ],
    trends:[
      ["counts",L("原始基因计数","Raw counts"),"gene_id\ts1\ts2\t…"],
      ["design",L("样本与时间","Sample sheet"),"sample_id\tcondition\ttime"]
    ]
  });
  const defaults={
    gsea:{ranks:"",sets:"",weight:"abs",min_size:"10",max_size:"500",permutations:"1000",seed:"731"},
    design:{counts:"",design:"",control:"",contrast:"",method:"ols",engine:"native",rscript_path:""},
    trends:{counts:"",design:"",clusters:"4",seed:"731"}
  };
  const fresh=key=>({key,data:{...defaults[key]},files:{},busy:false,error:"",result:null,selected:0});
  const drafts=Object.fromEntries(Object.keys(defaults).map(k=>[k,fresh(k)]));
  let current=drafts.gsea,root,earlier="";
  const mounted=d=>d===current&&root?.querySelector("#ra-form")&&root.classList.contains("active");
  const click=(id,fn)=>{if($(id))$(id).onclick=fn;};
  const value=(v,digits=4)=>v==null?"NA":Number(v).toLocaleString("en-US",{maximumSignificantDigits:digits});
  const prob=v=>v==null?"NA":v===0?"<1e-300":v<.001?v.toExponential(2):value(v);
  const button=(id,label,cls="secondary")=>`<button type="button" class="btn small ${cls}" id="ra-${id}">${label}</button>`;
  const warning=text=>`<p class="ra-warning">${esc(text)}</p>`;
  const heading=()=>({
    gsea:L("每个基因一个有方向的分值，保留完整排序。集合大小按与排序表相交的基因数计算。",
           "Use a signed score for every ranked gene. Size limits apply after matching gene IDs."),
    design:L("比较两个条件，按分类批次校正。每个条件至少两个独立重复，每个批次至少两个样本。",
             "Compare two conditions across categorical batches. Use ≥2 independent replicates per condition and ≥2 samples per batch."),
    trends:L("一次输入一个条件，至少三个数值时间点。每个时间点至少两个独立重复。",
             "Supply one condition, at least three numeric times and at least two independent replicates per time.")
  });
  const guide=()=>({
    gsea:[
      [L("完整排序","Full ranking"),L("用带符号的 t 或 Wald 统计量。不要按显著性筛基因。同分按基因 ID 升序排列。",
        "Use signed t or Wald statistics without significance filtering. Ties use ascending gene IDs.")],
      [L("基因集置换","Gene-set permutations"),L("每个集合与排序表使用相同基因 ID。每行一对，允许一个基因属于多个集合。",
        "Use the same gene IDs in both tables. Supply one membership per row. A gene may belong to multiple sets.")],
      [L("结果复核","Review"),L("选择集合查看 ES、NES、同号置换次数、BH 校正值与核心基因。将完整曲线送入绘图工坊。",
        "Review ES, NES, null counts, BH adjustment and leading genes. Send the full curve to the chart studio.")]
    ],
    design:[
      [L("样本设计","Sample design"),L("样本 ID 须与计数列一一对应。用 batch 指定分类协变量。条件与批次完全混杂时无法估计条件效应。",
        "Match sample IDs to count columns. Supply one categorical covariate in batch. Perfect confounding prevents estimation.")],
      ["~ batch + condition",L("按批次校正处理减对照的效应。假定样本相互独立，未拟合交互或配对。仅对有效检验做 BH 校正。",
        "Estimate treatment minus control, adjusting for batch. Independent samples, no pairing or interactions. BH over valid tests.")],
      [L("选择方法","Choose a method"),L("探索性 OLS 使用 log₂(CPM + 0.5)。DESeq2 使用负二项模型和 Wald 检验。limma-voom 使用精度权重与调节 t 检验。R 选项需要已安装的对应包。",
        "Exploratory OLS uses log₂(CPM + 0.5). DESeq2 uses a negative binomial model and Wald test. limma-voom uses precision weights and moderated t tests. Install the requested R packages first.")]
    ],
    trends:[
      [L("时间顺序","Time order"),L("time 列使用同一单位的数值，如 0、8、36。先计算每个时点重复样本的平均 log2(CPM + 0.5)。",
        "Use the same numeric time unit throughout, e.g. 0, 8, 36. Average log2(CPM + 0.5) within each time.")],
      [L("轨迹聚类","Cluster trajectories"),L("按基因跨时间标准化，使用 k-means++ 等权聚类。时间点按升序排列，间隔长短不改变权重。",
        "Standardize each gene across times for k-means++. Points are ordered by time with equal weighting regardless of intervals.")],
      [L("描述性结果","Descriptive output"),L("查看中心轨迹、簇大小和代表基因。聚类描述表达形状，不提供时间效应显著性。",
        "Inspect centroids, cluster sizes and representative genes. Clusters describe shapes without testing a time effect.")]
    ]
  });
  function field(key,title,min,max){
    const numeric=min!==undefined;
    return `<label class="rs-field"><span>${title}</span><input required id="ra-${key}" data-ra-key="${key}"
      ${numeric?`type="number" min="${min}" max="${max}" step="1"`:'type="text" maxlength="160" list="ra-conditions" autocomplete="off"'}
      value="${esc(current.data[key])}"></label>`;
  }
  const seed=()=>field("seed",L("随机种子","Seed"),0,2147483647);
  function controls(d){
    if(d.key==="gsea")return `<label class="rs-field"><span>${L("命中权重","Hit weight")}</span>
      <select data-ra-key="weight" id="ra-weight"><option value="abs">${L("指标绝对值","Absolute metric")}</option>
      <option value="equal">${L("等权","Uniform")}</option></select></label>
      <div class="rs-split">${field("min_size",L("最少命中","Min hits"),1,5000)}
      ${field("max_size",L("最多命中","Max hits"),1,5000)}</div>
      <div class="rs-split">${field("permutations",L("置换次数","Permutations"),100,65536)}${seed()}</div>`;
    if(d.key==="design")return `<div id="ra-labels" class="ra-micro" role="status"></div><datalist id="ra-conditions"></datalist>
      <div class="rs-split">${field("control",L("对照组","Control"))}
      ${field("contrast",L("处理组","Treatment"))}</div>
      <label class="rs-field"><span>${L("统计方法","Statistical method")}</span>
        <select data-ra-key="method" id="ra-method">
          <option value="ols">${L("探索性 OLS · Python","Exploratory OLS · Python")}</option>
          <option value="deseq2">DESeq2 · Wald · R</option>
          <option value="limma_voom">limma-voom · ${L("调节 t","Moderated t")} · R</option>
        </select></label>
      <div id="ra-location"><label class="rs-field"><span>${L("本地 R 环境","Local R environment")}</span>
        <select data-ra-key="engine" id="ra-engine"><option value="native">${L("本机 Rscript","Native Rscript")}</option>
          <option value="wsl">Windows · WSL</option></select></label>
        <div id="ra-wsl-path"><label class="rs-field"><span>${L("WSL Rscript 路径（可选）","WSL Rscript path (optional)")}</span>
          <input id="ra-rscript" data-ra-key="rscript_path" type="text" maxlength="700" autocomplete="off" spellcheck="false"
            placeholder="/usr/bin/Rscript" value="${esc(d.data.rscript_path)}" aria-describedby="ra-path-note"></label>
          <small id="ra-path-note">${L("留空使用 /usr/bin/Rscript。仅填写可信环境中无空格的 Linux 绝对路径，如 /opt/envs/r/bin/Rscript。",
            "Leave blank for /usr/bin/Rscript. Use an absolute Linux path without spaces from a trusted environment, e.g. /opt/envs/r/bin/Rscript.")}</small>
        </div>
        <small>${L("需 DESeq2 或 limma 与 edgeR。依赖不可用时会停止。导出会重新拟合并附复算脚本。","Requires DESeq2 or limma with edgeR. Missing dependencies stop the fit. Export refits the model and includes the R script.")}</small></div>
      <small>${L("处理减对照","Treatment minus control")} · <code>~ batch + condition</code></small>`;
    return `<div class="rs-split">${field("clusters",L("簇数 k","Clusters k"),2,12)}${seed()}</div>`;
  }
  function area(d,[key,title,header]){
    const file=d.files[key];
    return `<div class="rs-area"><div><label for="ra-${key}">${title}</label>
      <label class="rs-file">${L("选择文件","Choose file")}<input type="file" accept=".tsv,.csv,.txt,.tab"
        data-ra-input="${key}" aria-label="${title}"></label></div>
      <textarea spellcheck="false" rows="3" id="ra-${key}" data-ra-key="${key}" required
        ${file?"readonly":""} placeholder="${header}"></textarea>
      ${file?`<div class="ra-file"><span title="${esc(file)}">${esc(file)}</span>
        <button type="button" data-ra-edit="${key}">${L("编辑全文","Edit full text")}</button></div>
        <span class="ra-micro">${L("仅预览开头，计算使用全文。","Preview only. The complete file will be used.")}</span>`:""}
      <code class="ra-micro">${header.replaceAll("\t"," · ")}</code></div>`;
  }
  function syncInterpreter(d){
    const useWsl=d.data.method!=="ols" && d.data.engine==="wsl";
    $("ra-location").hidden=d.data.method==="ols";
    $("ra-wsl-path").hidden=!useWsl;
    const field=$("ra-rscript");
    field.disabled=!useWsl;
    if(!useWsl)d.data.rscript_path=field.value="";
    const path=field.value;
    const valid=!path||(/^\/(?:[A-Za-z0-9_.+@-]+\/)*Rscript$/.test(path)&&!path.includes("..")&&!path.includes("/./"));
    field.setCustomValidity(valid?"":L("请填写以 /Rscript 结尾的 Linux 绝对路径，不含空格或相对路径。","Use an absolute Linux path ending in /Rscript without spaces or traversal."));
  }
  function show(host,source){
    root=host;earlier=source||"";root.dataset.currentTool="rna_analysis:"+state.lang;
    const d=current;
    root.innerHTML=`<header class="view-header"><div><h1>${Workspace.label("rna_analysis")}<small>RNA-seq</small></h1>
      <p>${L("从基因排序或原始计数开始，核对富集方向、条件效应和表达轨迹。",
              "Check enrichment, condition effects and time profiles using ranked genes or raw counts.")}</p></div>
      <div class="rs-ties">${Workspace.helpButton("rna_analysis")}</div></header>
      ${Workspace.tabBar("rna_analysis")}
      <div id="ra-formats"></div>
      <div class="rs-inline ws-modes" role="group" aria-label="${Workspace.label("rna_analysis")}">
        ${Object.entries(titles()).map(([k,v])=>`<button type="button" data-ra-mode="${k}" aria-pressed="${k===d.key}">${k==="gsea"?"GSEA · ":""}${v}</button>`).join("")}
        <small>${L("切换模式会保留当前窗口的草稿。","Drafts stay in this window when you switch.")}</small>
      </div>
      <div class="rs-grid ra-grid"><article class="rs-card rs-input"><header>
        <h2>${L("分析数据","Inputs")}</h2>${button("reset",L("清空本页","Clear tab"))}</header>
        <p class="rs-desc">${heading()[d.key]}</p>
        <form id="ra-form"><fieldset id="ra-fields">
          ${d.key!=="gsea"&&earlier?`<div class="rs-ties">${button("reuse",L("取多处理页计数草稿","Use multiple-treatment counts"))}</div>`:""}
          ${specs()[d.key].map(s=>area(d,s)).join("")}
          ${controls(d)}
          ${d.key!=="gsea"?`<label class="ra-check"><input type="checkbox" required id="ra-raw" ${d.raw?"checked":""}>
            ${L("确认输入为未归一化的非负整数计数","I supplied unnormalized integer counts")}</label>`:""}
          <div class="rs-actions"><button id="ra-run" type="submit" class="btn primary">${L("计算并预览","Run analysis")}</button></div>
        </fieldset></form>
        <div id="ra-status" class="rs-status" role="status"></div>
        <small>${L("仅本机处理 · UTF-8 TSV / CSV · 请求合计 ≤24 MiB",
                   "Local only · UTF-8 TSV / CSV · ≤24 MiB per request")}</small>
      </article><article class="rs-card ra-results">
        <header><h2>${titles()[d.key]}</h2>${button("export",L("导出 ZIP","Export ZIP"))}</header>
        <div id="ra-output"></div>
      </article></div>`;
    window.InputFormats?.mount($("ra-formats"),"M4");
    for(const [k] of specs()[d.key])$("ra-"+k).value=d.files[k]?d.data[k].slice(0,1000):d.data[k];
    if(d.key==="gsea")$("ra-weight").value=d.data.weight;
    if(d.key==="design"){
      $("ra-method").value=d.data.method;
      $("ra-engine").value=d.data.engine;
      syncInterpreter(d);
    }
    bind(d);
    paint(d);
    if(d.key==="design")sheetLabels(d);
  }
  function open(d){
    current=d;
    show(root,earlier);
  }
  function changed(d){
    d.result=null;d.error="";d.selected=0;
    if(mounted(d))paint(d);
  }
  const limit=24*1024*1024;
  function checkSize(bytes){
    if(bytes>limit)throw Error(L("请求超过 24 MiB，请缩小数据规模。","Request exceeds 24 MiB. Reduce the input size."));
  }
  async function sheetLabels(d){
    if(d.key!=="design"||!mounted(d))return;
    const box=$("ra-labels"),list=$("ra-conditions"),text=d.data.design;
    list.replaceChildren();box.textContent="";
    if(!text.trim())return;
    try{
      const body=JSON.stringify({text});checkSize(new Blob([body]).size);
      const sheet=await api("/api/comparative/formats/rna_design",{method:"POST",body});
      if(!mounted(d)||d.data.design!==text)return;
      for(const name of sheet.conditions)list.append(new Option(name,name));
      box.textContent=L("条件标签","Conditions")+" · "+sheet.conditions.join(" / ");
    }catch(e){if(mounted(d)&&d.data.design===text)box.textContent=e.message;}
  }
  function bind(d){
    root.querySelectorAll("[data-ra-mode]").forEach(b=>b.onclick=()=>{
      const next=drafts[b.dataset.raMode];
      if(next!==d)open(next);
    });
    click("ra-reset",()=>{
      if(!d.busy&&confirm(L("清空当前模式的输入与结果？","Clear inputs and results in this tab?")))open(drafts[d.key]=fresh(d.key));
    });
    click("ra-reuse",()=>{
      if(d.busy||!replace(d,"counts"))return;
      d.files.counts=L("多处理计数草稿","Counts from Multiple treatments");
      d.data.counts=earlier;d.raw=false;changed(d);open(d);
    });
    const form=$("ra-form");
    form.querySelectorAll("[data-ra-key]").forEach(control=>{
      const key=control.dataset.raKey;
      control.oninput=()=>{
        if(control.readOnly||d.busy)return;
        d.data[key]=control.value;
        if(key==="method"){
          if(control.value==="ols")d.data.engine=$("ra-engine").value="native";
        }
        if(["method","engine","rscript_path"].includes(key))syncInterpreter(d);
        if(key==="counts")d.raw=$("ra-raw").checked=false;
        if(key==="design"&&d.key==="design"){$("ra-labels").textContent="";$("ra-conditions").replaceChildren();}
        changed(d);
      };
      if(key==="design")control.onchange=()=>sheetLabels(d);
    });
    if($("ra-raw"))$("ra-raw").onchange=e=>{d.raw=e.target.checked;changed(d);};
    form.querySelectorAll("[data-ra-input]").forEach(b=>b.onchange=async()=>{
      const f=b.files[0],key=b.dataset.raInput;b.value="";
      if(!f||d.busy||!replace(d,key))return;
      d.busy=true;paint(d);
      try{
        checkSize(f.size);
        const text=new TextDecoder("utf-8",{fatal:true}).decode(await f.arrayBuffer());
        if(!text.trim())throw Error(L("输入文件为空","Empty input file"));
        d.files[key]=f.name;d.data[key]=text;
        if(key==="counts")d.raw=false;
        changed(d);
      }catch(e){d.error=e.message;}
      finally{d.busy=false;if(mounted(d))open(d);}
    });
    form.querySelectorAll("[data-ra-edit]").forEach(b=>b.onclick=()=>{
      const key=b.dataset.raEdit;delete d.files[key];
      open(d);$("ra-"+key).focus();
    });
    form.onsubmit=e=>{e.preventDefault();run(d,false);};
    click("ra-export",()=>run(d,true));
  }
  const replace=(d,key)=>!d.data[key]||confirm(L("替换本页的对应输入？","Replace the current input table?"));
  const numeric=new Set(["clusters","seed","permutations","min_size","max_size"]);
  function payload(d){
    const inputs={...d.data};
    for(const k of numeric)if(k in inputs)inputs[k]=Number(inputs[k]);
    if(d.key!=="gsea"){
      if(!d.raw)throw Error(L("请确认原始计数单位","Confirm raw counts first"));
      inputs.unit="counts";
    }
    if(d.key==="design"){
      if(inputs.engine!=="wsl"||!inputs.rscript_path)delete inputs.rscript_path;
      inputs.formula="~ batch + condition";
      inputs.control=inputs.control.trim();inputs.contrast=inputs.contrast.trim();
    }
    const body=JSON.stringify(inputs);checkSize(new Blob([body]).size);
    return body;
  }
  async function run(d,archive){
    if(d.busy||archive&&!d.result)return;
    d.busy=true;d.error="";
    if(!archive){d.result=null;d.selected=0;}
    paint(d);
    try{
      const url="/api/rna-analysis/"+d.key, body=payload(d);
      if(!archive)d.result=await api(url,{method:"POST",body});
      else{
        const native=Story.native();
        const r=await fetch(url+"?export=true"+(native?"&native=true":""),{method:"POST",
          headers:{"Content-Type":"application/json","X-PhytoFlow-Token":API_TOKEN},body});
        if(!r.ok)throw Error((await r.json()).detail||r.status);
        if(native)await Story.save(await r.json());
        else Story.download(await r.blob(),"PhytoFlow_"+d.key+".zip");
      }
    }catch(e){d.error=e.message;}
    finally{d.busy=false;if(mounted(d))paint(d);}
  }

  const width=(k,n)=>`<span><b>${esc(n.toLocaleString("en-US"))}</b>${k}</span>`;
  const summary=items=>`<div class="ra-counts">${items.map(pair=>width(...pair)).join("")}</div>`;
  const grid=(headers,rows,cls="")=>`<div class="ra-table ${cls}" tabindex="0"><table>
    <thead><tr>${headers.map(x=>`<th scope="col">${esc(x)}</th>`).join("")}</tr></thead><tbody>
    ${rows.map(row=>`<tr>${row.map(x=>`<td>${esc(x)}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`;
  const reasons=()=>({
    tested:L("已检验","Tested"),too_small:L("命中过少","Too small"),
    too_large:L("命中过多","Too large"),no_overlap:L("无匹配","No overlap"),
    all_hits:L("全表均命中","All hits"),zero_hit_weight:L("命中权重全零","Zero-weight hits"),
    no_same_sign_null:L("缺同号置换","No same-sign null"),
    all_zero:L("计数全零","All zero"),low_expression:L("低表达","Low expression"),
    zero_residual_variance:L("残差方差近零","Near-zero residual variance"),
    r_not_tested:L("R 无有效检验","No valid R test"),flat:L("平坦轨迹","Flat profile")
  });
  const exclusions=r=>Object.entries(r.statuses).filter(([k])=>k!=="ok").map(([k,n])=>
    `${reasons()[k]} ${n.toLocaleString("en-US")}`).join(" · ");
  function gsea(d){
    const m=d.result.metrics;
    return summary([[L("基因","Genes"),m.genes],[L("已检验","Tested sets"),m.tested],
      [L("排除","Excluded"),m.excluded],[L("同分项","Ties"),m.tied_scores]])+
      `<div class="ra-choice"><label for="ra-set">${L("查看基因集","Inspect set")}</label>
        <select id="ra-set">${d.result.rows.map((r,i)=>`<option value="${i}" ${i===d.selected?"selected":""}>${esc(r.set_id)} · ${reasons()[r.status]}</option>`).join("")}</select>
      </div><div id="ra-focus"></div>
      <h3>${L("全部集合","All sets")} · ${m.sets}</h3>
      <div class="ra-table ra-long" tabindex="0"><table><thead><tr>
        <th scope="col">${L("集合","Set")}</th><th scope="col">${L("命中","Hits")}</th><th scope="col">ES</th>
        <th scope="col">NES</th><th scope="col">P</th><th scope="col">BH FDR</th>
        <th scope="col">${L("状态","Status")}</th></tr></thead>
        <tbody>${d.result.rows.map((r,i)=>`<tr><td><button type="button" data-ra-row="${i}"
          aria-pressed="${d.selected===i}">${esc(r.set_id)}</button></td><td>${r.size}</td><td>${value(r.ES)}</td>
          <td>${value(r.NES)}</td><td>${prob(r.pvalue)}</td><td>${prob(r.padj)}</td>
          <td>${reasons()[r.status]}</td></tr>`).join("")}</tbody>
      </table></div>`;
  }
  function focusSet(d,index){
    const r=d.result, row=r.rows[index], panel=$("ra-focus");
    if(d.selected!==index){
      root.querySelector(`[data-ra-row="${d.selected}"]`)?.setAttribute("aria-pressed","false");
      d.selected=index;$("ra-set").value=String(index);
      root.querySelector(`[data-ra-row="${index}"]`)?.setAttribute("aria-pressed","true");
    }
    const members=r=>r.map(i=>d.result.ranking[i-1][0]).join("\n");
    panel.innerHTML=`<div class="ra-focus-top">
      <span>${L("命中 / 提交","Hits / submitted")} <strong>${row.size} / ${row.submitted}</strong></span>
      <span>${L("未匹配","Unmatched")} <strong>${row.unmatched}</strong></span>
      <span>${reasons()[row.status]}</span></div>
      ${row.opposite_peaks?warning(L("正负峰值并列，本集合按首峰判定方向。","Tied positive and negative peaks. Direction follows the first peak.")):""}
      ${row.ES===null?"":`
        <div class="ra-scores">
          ${[["ES",value(row.ES)],["NES",value(row.NES)],[L("名义 P","Nominal P"),prob(row.pvalue)],
             ["BH FDR",prob(row.padj)]].map(([k,v])=>`<span>${k} <b>${v}</b></span>`).join("")}
        </div>
        <p>${L("峰值位次","Peak rank")} ${row.peak_rank} · ${L("同号置换","Same-sign draws")} ${row.same_sign} / ${r.parameters.permutations}
          · ${L("尾数","Tail")} ${row.tail_count??"NA"} · ${L("无效抽样","Invalid")} ${row.invalid_draws}</p>
        <details><summary>${L("核心基因","Leading edge")} · ${row.leading_count}</summary>
          <pre tabindex="0">${esc(members(row.leading_ranks))}</pre></details>
        <div class="rs-actions">${button("chart",L("在绘图工坊打开曲线","Open ranked curve in Studio"),"primary")}
          <span>${r.parameters.weight==="abs"?L("绝对值权重","Absolute weights"):L("等权","Uniform weights")} · ${r.metrics.genes} ${L("个基因","genes")}</span></div>`}`;
    click("ra-chart",async()=>{
      if(d.busy||!BioCharts.canLeave())return;
      const inSet=new Set(row.hit_ranks);
      const table=[["gene_id","metric","hit"],...r.ranking.map(([gene,v],i)=>[gene,v,Number(inSet.has(i+1))])];
      const title=Array.from(row.set_id);
      const label=title.length>64?title.slice(0,63).join("")+"…":row.set_id;
      d.busy=true;lock(d);
      try{
        await BioCharts.openResearch("rank_enrichment",table,{weight:r.parameters.weight,peak_rule:"first",title:label});
      }catch(e){d.error=e.message;}
      finally{d.busy=false;if(mounted(d))paint(d);}
    });
  }
  const statisticLabel=r=>({deseq2:"Wald",limma_voom:L("调节 t","Moderated t")})[r.parameters.method]||"t";
  function design(d){
    const r=d.result,m=r.metrics,backend=r.r_backend;
    const model=backend?Object.entries(backend.versions).map(([k,v])=>k+" "+v).join(" · "):L("探索性 OLS · Python","Exploratory OLS · Python");
    return summary([[L("样本","Samples"),m.samples],[L("设计秩","Rank"),m.rank],
             [L("残差自由度","Residual df"),m.residual_df],[L("已检验基因","Tested genes"),m.tested]])+
      `<p class="ra-model"><strong>${esc(model)}</strong><br><code>${esc(r.formula)}</code> · ${esc(r.contrast)} − ${esc(r.control)}</p>
      <h3>${L("各批次重复数","Replicates by batch")}</h3>
      ${grid([L("批次","Batch"),r.control,r.contrast],r.replicates.map(x=>[x.batch,x.control,x.contrast]))}
      <p>${L("参考批次","Reference batch")} · ${esc(r.batch_reference)}</p>
      ${exclusions(r)?`<p>${L("未检验","Untested")} · ${exclusions(r)}</p>`:""}
      <h3>${L("条件效应","Condition effect")} · BH &lt; 0.05 · ${m.significant_bh_05}</h3>
      <p>${L("显示按 BH 和名义 P 排序的前","Showing the first")} ${r.rows.length}
        ${L("个已检验基因。完整结果含未检验行。","tested genes by BH then nominal P. ZIP includes untested genes.")}</p>
      ${r.rows.length?grid([L("基因","Gene"),backend?"log₂ FC":"Δ log₂(CPM + 0.5)",statisticLabel(r),"P","BH FDR","95% CI"],
        r.rows.map(([gene,,b,,t,p,q,lo,hi])=>[gene,value(b),value(t),prob(p),prob(q),value(lo)+" … "+value(hi)]),"ra-long"):""}
      ${r.ranking.length?`<div class="rs-actions">${button("to-gsea",
        L("将全部已检验基因的 "+statisticLabel(r)+" 值送入 GSEA","Send all tested "+statisticLabel(r)+" statistics to GSEA"))}</div>`:""}
      ${m.tested>50000?warning(L("超过 GSEA 的 50,000 基因上限，未截断排序。",
        "More than 50,000 tested genes. No truncated ranking will be transferred.")):""}`;
  }
  function transfer(d){
    const next=drafts.gsea;
    if(next.busy||next.data.ranks&&!confirm(L("替换 GSEA 的排序表并保留原有基因集？",
      "Replace the GSEA ranking and keep the existing gene sets?")))return;
    const r=d.result;
    next.data.ranks="gene_id\tmetric\n"+r.ranking.map(([g,t])=>'"'+g.replaceAll('"','""')+'"\t'+t).join("\n");
    next.files.ranks=`${statisticLabel(r)} · ${r.contrast} − ${r.control} · ${r.metrics.tested}`;
    changed(next);open(next);
  }
  function trends(d){
    const r=d.result,m=r.metrics;
    const range=Math.max(1,...r.centers.flatMap(c=>c.values.map(Math.abs)))*1.04;
    const x=i=>18+(i/(r.times.length-1))*244,y=v=>53-v/range*40;
    const card=c=>{
      const points=c.values.map((v,i)=>`${x(i)},${y(v)}`).join(" ");
      const name=`${L("簇","Cluster")} ${c.cluster}`;
      return `<section><div><strong>${name}</strong><span>${c.count} ${L("个基因","genes")}</span></div>
        <svg role="img" aria-label="${name}" viewBox="0 0 280 121">
          <path class="ra-axis" d="M18 53H262"/>
          <polyline class="ra-curve" points="${points}"/>
          ${c.values.map((v,i)=>`<circle cx="${x(i)}" cy="${y(v)}" r="${r.times.length>30?1.6:3}">
            <title>${r.times[i]} · z = ${value(v)}</title></circle>`).join("")}
          ${r.times.map((t,i)=>i===0||i===r.times.length-1||r.times.length<=5&&r.times.every(t=>String(t).length<=6)
            ?`<text x="${x(i)}" y="112" text-anchor="${i===0?"start":i===r.times.length-1?"end":"middle"}">${t}</text>`:"").join("")}
          <text x="7" y="57">0</text>
        </svg><details><summary>${L("最接近中心的基因","Nearest genes")}</summary>
          <p>${esc(c.representatives.join(", "))}</p></details>
      </section>`;
    };
    return summary([[L("样本","Samples"),m.samples],[L("时间点","Time points"),m.time_points],
      [L("入簇基因","Clustered"),m.clustered],[L("簇数","Clusters"),m.clusters]])+
      `<h3>${esc(r.condition)} · ${L("平均标准分轨迹","Mean z-score profiles")}</h3>
        <p>${L("各图使用相同纵轴，时间点等距显示。","Common vertical scale. Times are equally spaced.")} ±${value(range,3)}</p>
        <div class="ra-centers">${r.centers.map(card).join("")}</div>
        <h3>${L("各时点中心值","Centroids by time")}</h3>
        ${grid([L("时间","Time"),"n",...r.centers.map(c=>"C"+c.cluster)],
          r.times.map((t,i)=>[t,r.replicates[i],...r.centers.map(c=>value(c.values[i]))]))}
        <p>${L("簇内平方和","Within-cluster SS")} ${value(m.within_ss,6)} · ${L("收敛起点","Converged starts")} ${m.converged}/5</p>
        ${exclusions(r)?`<p>${L("未入簇","Excluded")} · ${exclusions(r)}</p>`:""}`;
  }
  function lock(d){
    $("ra-fields").disabled=$("ra-reset").disabled=d.busy;
    $("ra-export").disabled=d.busy||!d.result;
    root.querySelectorAll("#ra-chart,#ra-set,#ra-to-gsea,[data-ra-row]").forEach(el=>el.disabled=d.busy);
  }
  function paint(d){
    lock(d);
    const status=$("ra-status");
    status.classList.toggle("rs-error",!!d.error);
    status.textContent=d.busy?L("本机处理中…","Working locally…"):d.error;
    const out=$("ra-output"),r=d.result;
    if(!r){
      out.innerHTML=`<ol class="ra-guide">${guide()[d.key].map(([name,text])=>`<li><strong>${name}</strong><p>${text}</p></li>`).join("")}</ol>`;
      return;
    }
    out.innerHTML=`${r.warnings.map(w=>warning(L(...w))).join("")}
      ${({gsea,design,trends})[d.key](d)}
      <div class="rs-limit"><strong>${L("方法与限制","Method & scope")}</strong>${esc(L(r.method_zh,r.method))}</div>
      <details class="ra-provenance"><summary>${L("参数与输入摘要","Parameters & input hashes")}</summary>
        <pre tabindex="0">${esc(JSON.stringify({parameters:r.parameters,r_backend:r.r_backend,sha256:r.input_sha256},null,2))}</pre></details>
      <small>${L("ZIP 含完整输入、参数和结果表。分享前请检查数据权限。","ZIP includes original inputs, settings and full tables. Review permissions before sharing.")}</small>`;
    if(d.key==="gsea"){
      $("ra-set").onchange=e=>focusSet(d,Number(e.target.value));
      out.querySelectorAll("[data-ra-row]").forEach(b=>b.onclick=()=>focusSet(d,Number(b.dataset.raRow)));
      focusSet(d,d.selected);
    }
    if(d.key==="design")click("ra-to-gsea",()=>transfer(d));
    lock(d);
  }
  return {show};
})();
