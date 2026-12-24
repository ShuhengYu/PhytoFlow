"use strict";
window.VariationViews=(()=>{
  const {tr:L,get,table,field,option,metrics,msg}=ComparativeUI;
  const P=VariationPlots;
  const status=v=>({
    defined:L("可估计","Defined"),tested:L("已检验","Tested"),insufficient:L("样本量不足","Insufficient sample size"),
    constant:L("数值相同","Constant values"),too_few_samples:L("有效材料少于 4 份","Fewer than four accessions"),
    no_callable_sites:L("没有共同可比列","No shared callable columns"),monomorphic:L("没有分离位点","Monomorphic"),
    undefined_variance:L("方差不可用","Variance unavailable"),empty_region:L("范围为空","Empty region"),
    unassessed:L("缺少区域注释","Unassessed region"),no_events:L("无此类事件","No such events"),
    missing_bounds:L("缺少完整染色体范围","Missing complete chromosome bounds"),
    selection_unverified:L("未确认取样独立性，仅报告命中数","Selection unverified. Counts only."),
    too_many_contigs:L("序列数量超限","Too many contigs")
  })[v]||v;
  const note=t=>`<p class="cv-note">${esc(t)}</p>`;
  const btn=(k,text,disabled=false)=>`<button type="button" class="btn secondary small" data-va="${k}" ${disabled?"disabled":""}>${esc(text)}</button>`;
  const choose=(k,label,list,selected)=>field(label,`<select data-vsel="${k}">${list.map(([v,t])=>option(v,t,selected)).join("")}</select>`);
  function pages(name,label,start,length,step){
    if(length<=step)return "";
    const prev=name+"-prev",next=name+"-next";
    return `<span class="va-page">${btn(prev,"‹ "+label,start<=0)}<small>${start+1}–${Math.min(start+step,length)} / ${length}</small>${btn(next,label+" ›",start+step>=length)}</span>`;
  }
  const disclosure=(label,rows)=>`<details><summary>${esc(label)}</summary>${table(rows,{label})}</details>`;
  function quality(d,m=d.metric){
    return metrics([[L("可用材料","Called"),m.n+" / "+d.samples.length],[L("单倍型","Haplotypes"),m.haplotypes],
      [L("共同列","Callable bp"),m.callable_bp],[L("排除列","Excluded bp"),m.excluded_bp],[L("分离位点","Segregating sites"),P.val(m.segregating_sites)],
      ["π",P.val(m.pi)],["Tajima’s D",P.val(m.tajima_d)]])+
      note(`${L("参考","Reference")} ${m.reference??"NA"} · D ${status(m.tajima_status)} · ${L("π 至少需 2 份材料，D 至少需 4 份、有分离位点且方差大于零。只保留每份可用材料都是 A/C/G/T 的列。","π needs ≥2 accessions. D needs ≥4 with variation and positive variance. Only shared A/C/G/T columns are callable.")}`)+
      disclosure(L("逐材料质控与分型","Per-accession QC and calls"),d.samples);
  }
  async function mount(root,s){
    const hap=s.task==="haplotype",url="/jobs/"+s.key+"/variation";
    const actions=hap?{mosaic:L("编码变异","Coding variation"),upstream:L("上游变异","Promoter variation"),motifs:L("顺式元件","Cis elements"),traits:L("表型关联","Trait association")}:
      {totals:L("事件概览","Event totals"),size:L("长度分布","Size distribution"),enrichment:L("区域富集","Enrichment"),
       tracks:L("基因区域","Gene intervals"),expression:L("表达关联","Expression")};
    root.innerHTML=`<div class="cv-bar va-controls"></div><div data-vnote role="status"></div><div data-vout></div>`;
    const nav=root.querySelector(".va-controls"),state=root.querySelector("[data-vnote]"),out=root.querySelector("[data-vout]");
    let index,d,item,plot,key=hap?"mosaic":"totals",serial=0,offset=0,skip=0,choice="",nextStep=1,verticalStep=1;
    const error=e=>msg(state,e.message||String(e),"error");
    const detailed=()=>hap||key==="tracks"||key==="expression";
    const empty=t=>{out.innerHTML=note(t);plot=null;};
    function controls(){
      const list=Object.entries(actions).filter(([v])=>{
        if(v==="expression")return !!s.stats.compared;
        if(v==="motifs")return !!s.stats.motifs;
        if(v==="upstream")return !!s.stats.aligned_promoters;
        if(v==="traits")return !!s.stats.traits;
        if(v==="tracks")return !!index.items.length;
        if(v==="enrichment")return !!index.enrichment;
        if(v==="size")return !!index.bins;
        return true;
      });
      nav.innerHTML=choose("mode",L("图形","Plot"),list,key)+(detailed()?choose("item",hap?L("锚定位点","Anchored locus"):L("目标基因","Target gene"),
        index.items.map(r=>[r.id,r.label]),item):"");
    }
    async function refresh(){
      const ticket=++serial;
      plot=null;out.replaceChildren();controls();
      msg(state,L("读取已校验结果…","Reading verified results…"));
      if(detailed()&&d?.id!==item){
        try{
          const data=await get(url+"?item="+encodeURIComponent(item));
          if(ticket!==serial||!root.isConnected)return;
          d={...data,id:item};
        }catch(e){if(ticket===serial)error(e);return;}
      }
      if(ticket===serial){msg(state,"");render();}
    }
    function render(){
      let tools="",details="",limits="",missing="",p=null;
      const select=(label,list)=>{
        if(!list.some(([k])=>k===choice))choice=list[0][0];
        tools+=choose("category",label,list,choice);
      };
      const horizontal=(label,n,step)=>{nextStep=step;tools+=pages("x",label,offset,n,step);};
      const vertical=(label,n,step)=>{verticalStep=step;tools+=pages("y",label,skip,n,step);};
      if(key==="upstream"&&!d.promoter)return empty(L("该位点完整上游序列少于两份，无法比对。","Fewer than two complete promoters at this locus."));
      if(hap&&key!=="motifs")details+=quality(d,key==="upstream"?d.promoter.metric:d.metric);
      if(key==="mosaic"||key==="upstream"){
        const data=key==="mosaic"?d:{...d.promoter,isUpstream:true,samples:d.samples.map(r=>({...r,haplotype:r.promoter_haplotype}))};
        horizontal(L("列","Sites"),data.variables.length,22);
        vertical(L("材料","Rows"),data.order.length,18);
        if(data.variables.length)p=P.mosaic(data,offset,skip);
        else missing=L("可用序列没有变异列。","No variable columns among usable sequences.");
        limits=key==="upstream"?L("负数坐标从基因边界向上游计。窗口边缘的缺口可能与取样范围有关。参考缺测时只报告无方向的变异列。","Negative offsets are relative to the gene. Window-edge gaps may reflect clipping. Missing reference precludes directional calls."):
          L("按比对列排序，非染色体位置。选择色块可看参考坐标。","Ordered by alignment column. Select a tile for reference CDS coordinates.");
      }else if(key==="motifs"){
        const ids=[...new Set(d.upstream.map(r=>r.motif_id))];
        select(L("基序","Motif"),ids.map(id=>[id,id]));
        vertical(L("材料","Rows"),d.samples.length,15);
        p=P.promoters(d,choice,skip);
        const row=d.upstream.find(r=>r.motif_id===choice);
        limits=`${row.consensus} · ${row.source} · ${L("同一比对列组合和链向才算共有。","Sharing requires an identical alignment footprint and strand.")}`;
      }else if(key==="traits"){
        const ids=[...new Set(d.traits.map(r=>r.trait))];
        select(L("表型或表达量","Phenotype or expression"),ids.map(id=>[id,id]));
        const data=d.traits.filter(r=>r.trait===choice),unit=data[0].unit;
        const t=d.omnibus?.find(r=>r.trait===choice);
        const groups=[...new Set(data.map(r=>r.haplotype).filter(Boolean))].sort((a,b)=>Number(a.slice(3))-Number(b.slice(3)));
        horizontal(L("组","Groups"),groups.length,10);
        const pairs=data.filter(r=>r.status==="included").map(r=>[r.code,r.haplotype,r.value]);
        p=P.observations(d.metric.locus_id+" · "+choice,unit,groups.slice(offset,offset+10),pairs);
        if(t)details+=metrics([["KW",status(t.status)],["n",t.n],[L("排除","Excluded"),t.excluded],["H",P.val(t.H)],["p",P.val(t.p)],["BH q",P.val(t.q)]]);
        limits=`${data[0].source} · ${L("KW 需要每个单倍型至少 2 份材料，MW 需要所比较两组各至少 2 份。各检验族单独做 BH。未控制群体结构。","KW needs ≥2 per haplotype. MW needs ≥2 in each compared group. Separate BH families. No population adjustment.")}`;
        missing=L("当前页没有可配对的测量值。","No paired values on this page.");
      }else if(key==="totals"||key==="size"){
        p=P.totals(index,key==="size");
        limits=L("TRA 只记断点，长度留空。事件与基因对允许同一事件涉及多个基因。","TRA uses point loci with unknown length. An event can overlap several genes.");
      }else if(key==="enrichment"){
        const types=index.counts.filter(r=>r.events>0).map(r=>[r.svtype,r.svtype]);
        select(L("类型","Type"),types);
        p=P.enrichment(index,choice);
        const tests=index.enrichment.filter(r=>r.svtype===choice);
        const issues=[...new Set(tests.filter(r=>r.status!=="tested").map(r=>status(r.status)))];
        details+=note(`${L("随机种子","Seed")} ${s.stats.seed} · ${L("BH 校正涉及的检验数","BH family size")} ${s.stats.region_tests}${issues.length?" · "+issues.join(" / "):""}`);
        limits=L("前提是 GFF3 声明完整染色体范围。按染色体循环平移，单侧检验。随机均值为零时倍数为 NA。选择已知命中基因、缺口或检测偏倚都会影响富集。","One-sided circular shifts assume complete GFF3 chromosome bounds. Zero null mean gives NA fold. Prior hit selection, gaps and ascertainment can bias enrichment.");
      }else if(key==="tracks"){
        horizontal(L("事件","Events"),d.events.length,12);
        p=P.tracks(d,offset);
        limits=L("各区数字为本页独立命中数。菱形表示插入。边界单独记录。工坊接收本页逐区计数。","Region counts use distinct events on this page. Diamonds are cuts. Edge-only contacts are separate. Studio receives counts by region.");
      }else if(key==="expression"){
        if(!d.tests.length)return empty(d.test_count?L("配对超过预览容量，请查阅完整表。","Comparisons exceed preview capacity. See full tables."):L("该基因无表达配对。请选择其他基因。","No expression pairs for this gene. Select another gene."));
        select(L("比较","Comparison"),d.tests.map(({test:t})=>[t.test_id,[t.test_id,t.variant_id,t.tissue,t.condition].join(" · ")]));
        const {test:t,observations:obs}=d.tests.find(v=>v.test.test_id===choice);
        const names={carrier:L("携带","Carrier"),reference:L("参考","Reference")};
        p=P.observations(d.gene.gene_id+" · "+t.variant_id,t.unit,Object.values(names),obs.map(([a,k,v])=>[a,names[k],v]));
        details+=metrics([["MW",status(t.status)],[L("携带 / 参考","Carrier / reference"),t.n_left+" / "+t.n_right],
          [L("基因型未知","Unknown GT"),t.unknown_gt],[L("无测量","No value"),t.no_value_with_gt],["U",P.val(t.U)],["p",P.val(t.p)],["BH q",P.val(t.q)]]);
        limits=`${t.source} · ${t.method||"NA"} · ${L("每组至少 3 份材料。总数不超过 12 时穷举置换。全项目有效比较统一校正。关联不能证明因果。","At least 3 per group. Exact permutations through n = 12. BH across all defined comparisons. Associations do not establish causation.")}`;
        missing=L("没有同时具备可用基因型与测量值的材料。","No accessions with both called genotypes and measured expression.");
      }
      // Always disclose the graph's coverage separately from the complete tables.
      if(!hap&&detailed()){
        details=note(`${L("基因预览","Gene previews")} ${index.items.length} · ${L("当前基因事件","Gene events")} ${d.events.length} / ${d.total} · ${L("比较","Comparisons")} ${d.tests.length} / ${d.test_count} · ${L("完整结果见 TSV","Full results in TSV")}`)+details;
      }
      plot=p;
      out.innerHTML=`${details}<div class="cv-bar va-controls">${tools}${p?`<span class="cv-spacer"></span>${btn("svg",L("保存本图 SVG","Save SVG"))}${p.studio?btn("studio",L("本页数据到工坊","Page to Studio")):""}`:""}</div>
        ${p?`<figure class="pa-figure">${p.svg}</figure><div data-vdetail class="cv-note" role="status">${L("点击图中标记或聚焦后按回车查看明细。","Select a mark or focus it and press Enter for details.")}</div>`:note(missing)}
        ${note(limits)}`;
    }
    root.addEventListener("change",e=>{
      const k=e.target.dataset.vsel;
      if(!k)return;
      if(k==="item")item=e.target.value;
      if(k==="mode")key=e.target.value;
      choice=k==="category"?e.target.value:"";
      offset=skip=0;
      refresh().catch(error);
    });
    function pick(target){
      const hit=target.closest("[data-pick]");
      if(hit)out.querySelector("[data-vdetail]").textContent=hit.dataset.pick;
    }
    out.addEventListener("keydown",e=>{
      if(e.target.closest("[data-pick]")&&["Enter"," "].includes(e.key)){e.preventDefault();pick(e.target);}
    });
    out.addEventListener("click",async e=>{
      pick(e.target);
      const b=e.target.closest("button[data-va]");
      if(!b||b.disabled)return;
      const action=b.dataset.va;
      try{
        if(action==="svg"&&plot){
          const svg=out.querySelector("svg");
          await Story.download(new Blob([svg.outerHTML],{type:"image/svg+xml"}),`PhytoFlow_${detailed()?item:"SV"}_${key}_${offset+1}_${skip+1}.svg`);
        }else if(action==="studio"&&plot?.studio){
          if(!BioCharts.canLeave(plot.studio[0]))return;
          b.disabled=true;
          try{await BioCharts.openResearch(...plot.studio,false);}finally{b.disabled=false;}
        }else if(action.startsWith("x-")||action.startsWith("y-")){
          const delta=action.endsWith("prev")?-1:1;
          if(action.startsWith("x-"))offset+=nextStep*delta;else skip+=verticalStep*delta;
          render();
          const same=out.querySelector(`[data-va="${action}"]:enabled`);
          (same||out.querySelector(`[data-va^="${action[0]}-"]:enabled`))?.focus({preventScroll:true});
        }
      }catch(e){error(e);}
    });
    msg(state,L("读取图形索引…","Reading plot index…"));
    try{
      index=await get(url);
      if(!root.isConnected)return;
      item=index.items[0]?.id;
      await refresh();
    }catch(e){error(e);}
  }
  return {mount};
})();
