"use strict";
(function(){
  const {tr:L,table,metrics,num,option,button:B,paginate,field}=ComparativeUI;
  const truth=x=>x==null||x===""?"NA":x;
  const text=rows=>rows.map(r=>r.map(truth).join("\t")).join("\n")+"\n";
  const unique=a=>[...new Set(a)];
  const names=()=>({
    reference_pairs:L("参考基因组内的重复关系","Within-reference pairs"),
    members:L("成员与来源","Membership"),loci:L("坐标与邻域","Locus evidence"),annotation:L("注释拷贝数","Annotated copies"),
    duplications:L("重复类型","Duplication classes"),spectrum:L("检出分数","Detection"),depth:L("深度证据","Read depth"),
    expression:L("表达量","Expression"),tests:L("剂量检验","Dosage tests"),pairwise:"Mann–Whitney",
    deg:L("差异检验","DEG"),bias:L("亚基因组偏倚","Subgenome bias"),linkage:L("联动总表","Joined evidence"),
    unmatched_depth:L("未匹配深度","Unmatched depth")
  });
  function badge(r,k){
    if(k==="support"){
      const s={both:L("双重支持","Both"),direct:L("直接鉴定","Direct"),orthogroup:L("同源群推断","Group only"),review:L("待复核","Review")};
      return `<span class="cv-state ${r.review?"cv-alert":"cv-good"}">${esc(s[r[k]]||r[k])}${r.review&&r[k]!=="review"?" · "+s.review:""}</span>`;
    }
    if(k==="state"&&["present","reliable_absence","conflict","unknown"].includes(r[k]))return stateBadge(r);
    if(k==="evidence"||k==="depth_evidence"||k==="annotation_evidence")return `<span class="cv-state ${r[k]==="unverified"?"cv-none":"cv-good"}">${esc(r[k])}</span>`;
  }
  function stateBadge(r,idx){
    const key=r?.state||"unknown";
    const s={present:L("存在","Present"),reliable_absence:L("可靠缺失","Supported absence"),conflict:L("冲突","Conflict"),unknown:L("无法判定","Unknown")};
    const mismatch=key==="present"&&r.reported_copies!=null&&r.reported_copies!=="NA"&&r.annotation_copy_count!=null&&r.annotation_copy_count!==r.reported_copies;
    const label=(s[key]||key)+(mismatch?" *":key==="reliable_absence"&&r.event?" · "+r.event:"");
    const cls="cv-state "+(mismatch||key==="conflict"?"cv-alert":key==="present"?"cv-good":key==="unknown"?"cv-none":"");
    return idx!=null?`<button type="button" class="${cls}" data-locus="${idx}">${esc(label)}</button>`:`<span class="${cls}">${esc(label)}</span>`;
  }
  function membership(root,data){
    const d=data.summary.membership;
    if(!d)return;
    const extras=data.tables.members.filter(r=>r.support!=="both"||r.review);
    root.innerHTML=`<h3>${L("直接命中 D 与同源群关联 G","Direct hits D and orthogroup set G")}</h3>
      ${metrics([["D",d.direct],["G",d.orthogroup],["D ∩ G",d.both],["D ∖ G",d.direct_only.length],["G ∖ D",d.group_only.length]])}
      <p class="cv-caption">${L("同源群关联保留为推断。未报告的结构域命中标为 NA。","Group support is inferential. Unreported domain hits are NA.")}</p>
      ${table(extras,{keys:["gene_id","support","protein_D","protein_G","HOG","OG","pfam","threshold","reported_hits","best_i_evalue"],cell:badge,empty:L("无口径差异","Identical membership")})}`;
    const ctx=data.summary.paralog_context;
    if(!ctx)return;
    if(ctx.status!=="screened"){
      root.insertAdjacentHTML("beforeend",`<p class="cv-caption">${L("未安装五物种参考项目，未判定参考基因组内重复关系。","Install the five-species reference project to screen within-genome pairs.")}</p>`);
      return;
    }
    const pairs=Object.entries(ctx.species).map(([species,r])=>({species,...r}));
    root.insertAdjacentHTML("beforeend",`<h3>${L("同源群内的参考蛋白对","Within-reference protein pairs")} · ${ctx.groups} HOG</h3>
      <p class="cv-caption">${L(`先识别同染色体间隔 ≤ ${ctx.tandem_gap} 个基因的串联对，再核对种内区块的同一锚点对（P ≤ ${ctx.block_p_max}）。其余归入分散类。此分类不能推断重复机制或材料间 CNV。`,`Tandem pairs have ≤ ${ctx.tandem_gap} intervening genes. Other exact self-block anchors (P ≤ ${ctx.block_p_max}) are segmental. The residual class is dispersed. Mechanism and between-accession CNV remain undetermined.`)}</p>
      ${table(pairs,{keys:["species","proteins","pairs","tandem","segmental","dispersed"]})}`);
  }
  function matrix(root,data){
    const d=data.summary.detection;if(!d)return;
    const a=data.tables.annotation,raw=data.tables.loci;
    const ids=d.map(x=>x.locus_id),acc=unique(a.map(x=>x.accession));
    if(ids.length>30||acc.length>120){paginate(root,d);return;}
    const cols=ids.map((k,i)=>`${k} · ${d[i].fraction}`);
    const records=acc.map(ac=>Object.fromEntries([["accession",ac],...ids.map((k,i)=>[cols[i],a.findIndex(r=>r.accession===ac&&r.locus_id===k)])]));
    const hit=r=>raw.filter(x=>x.accession===r.accession&&x.locus_id===r.locus_id);
    root.innerHTML=`<h3>${L("材料 × 锚定位点","Accession × anchored locus")}</h3>
      <p class="cv-note">${L("列名为实际检出分数。选择单元格查看成员、邻域和文献证据。星号标记拷贝数不一致。","Headers show observed detection. Select a cell for neighborhood and original calls. An asterisk marks discordant copy counts.")}</p>
      ${table(records,{keys:["accession",...cols],cell:(r,k)=>{
        if(k==="accession")return null;
        const i=r[k];
        return i<0?stateBadge(null):stateBadge({...hit(a[i])[0],...a[i],reported_copies:hit(a[i])[0]?.reported_copies,
            annotation_copy_count:String(a[i].annotation_copy_count??"NA")},i);
      }})}<div class="cv-light" data-detail></div>`;
    function detail(i){
      const r=a[i];if(!r)return;
      const items=hit(r);
      const keys=["gene_id","subgenome","seqid","start","end","strand","left_flanks","right_flanks","neighborhood","annotation_copy_count","reported_copies","event","review","source"];
      const v=items[0];
      root.querySelector("[data-detail]").innerHTML=`<h4>${esc(r.accession+" · "+r.locus_id)} ${stateBadge(v)}</h4>
        <p class="cv-caption">${L("注释拷贝","Annotation")} ${esc(truth(r.annotation_copy_count))} · ${L("文献报告","Published")} ${esc(truth(v.reported_copies))} · ${esc(v.review||r.evidence)}</p>
        ${table(items,{keys:keys.filter(k=>items.some(row=>Object.hasOwn(row,k)))})}`;
    }
    root.onclick=e=>{const b=e.target.closest("[data-locus]");if(b)detail(+b.dataset.locus);};
    detail(Math.max(0,a.findIndex(r=>r.state==="conflict")));
  }
  const strata=["locus_id","subgenome","generation","tissue","condition","unit"];
  const belongs=(r,t)=>strata.every(k=>(r[k]??"")===(t[k]??""));
  const show=x=>x==null?"NA":num(x);
  function dotplot(rows,t){
    const points=rows.filter(r=>r.paired);
    if(!points.length)return "";
    const doses=unique(points.map(p=>p.copy_number)).sort((a,b)=>a-b);
    const xmax=Math.max(3,...doses),ymax=Math.max(1,...points.map(p=>p.expression))*1.08;
    const x=d=>62+d/xmax*360,y=v=>187-151*v/ymax;
    const lines=[0,0.5,1].map(f=>`<path d="M52 ${y(f*ymax)}H438" stroke="currentColor" opacity=".15"/>
      <text x="45" y="${y(f*ymax)+4}" text-anchor="end">${Number((f*ymax).toPrecision(3))}</text>`).join("");
    const ticks=unique([0,...doses]).map(k=>`<text x="${x(k)}" y="206" text-anchor="middle">${k}</text>`).join("");
    const dots=points.map((r,i)=>{
      const overlap=points.filter(p=>p.copy_number===r.copy_number&&p.expression===r.expression);
      const shift=(overlap.indexOf(r)-(overlap.length-1)/2)*5;
      return `<circle cx="${x(r.copy_number)+shift}" cy="${y(r.expression)}" r="4.4" fill="var(--cv-a)" fill-opacity=".8" stroke="var(--surface)">
        <title>${esc([r.accession,r.sample_id||r.line,r.gene_id,r.copy_number,r.expression,r.unit].join(" · "))}</title></circle>`;
    }).join("");
    return `<svg class="cv-svg" viewBox="0 0 458 238" role="img" aria-label="${L("剂量与表达量","Dose and expression")}">
      <g font-size="11" fill="currentColor"><text x="52" y="18">${esc(t.unit)}</text>${lines}${ticks}<text x="243" y="227" text-anchor="middle">${L("深度支持的剂量","Depth-supported dosage")}</text></g>${dots}</svg>`;
  }
  function plot(root,data){
    const stats=data.tables.tests;if(!stats?.length)return;
    const selected=Math.max(0,stats.findIndex(t=>t.spearman!=null));
    const labels=stats.map((r,i)=>option(i,[i+1,...strata.map(k=>r[k]).filter(Boolean)].join(" · "),selected)).join("");
    root.innerHTML=`<h3>${L("按位点、世代和条件检验","Tests by locus, generation and condition")}</h3>
      <div class="cv-bar"><select aria-label="${L("检验分层","Stratum")}">${labels}</select></div>
      <div data-chart></div>`;
    function update(){
      const t=stats[+root.querySelector("select").value],raw=data.tables.expression.filter(r=>belongs(r,t));
      const pairwise=(data.tables.pairwise||[]).filter(r=>belongs(r,t));
      root.querySelector("[data-chart]").innerHTML=`<div class="cv-pair"><div class="cv-light">
          <strong>${esc(unique(raw.map(v=>v.gene_id)).join(", "))}</strong>${dotplot(raw,t)}
          <p class="cv-caption">${L("点为实测配对行，重合点水平错开。检验按独立系汇总，缺值排除。","Points show observed pairs. Coincident points are offset horizontally. Inference uses line means and excludes missing pairs.")}</p></div>
        <div>${metrics([["n",t.n],["Spearman ρ",show(t.spearman)],["Pearson r",show(t.pearson)],["Kruskal–Wallis H",show(t.kruskal)]])}
        ${table(["spearman","pearson","kruskal"].map(test=>({test,p:t[test+"_p"],q:t[test+"_q"]})))}
        <p class="cv-caption">${esc(t.inference)} · ${L("按检验类型分别做 BH 校正。","BH within each test type.")}</p>
        <p>${L("加性 / 恒量模型 RMSE","Additive / constant RMSE")} · <strong>${show(t.rmse_additive)} / ${show(t.rmse_constant)}</strong></p>
        <p class="cv-caption">${esc(t.scaling)} · ${L("仅比较正剂量下的描述性拟合，不能据此认定补偿机制。","Descriptive fit at positive doses. Compensation requires independent evidence.")}</p></div></div>
        ${table(raw,{keys:["accession","gene_id","copy_number","depth_ratio","expression","unit","paired","evidence"],cell:badge})}
        ${pairwise.length?`<details><summary>Mann–Whitney · 0 / 1 / 2 / 3+</summary>${table(pairwise,{keys:["low","high","n_low","n_high","U","mann_whitney_p","mann_whitney_q","method"]})}</details>`:""}`;
    }
    root.querySelector("select").onchange=update;update();
  }
  function tabs(root,tables){
    const titles=names(),keys=Object.keys(tables);
    root.innerHTML=`<div class="cv-tabs">${keys.map(k=>`<button type="button" data-dt="${esc(k)}">${esc(titles[k]||k)} · ${tables[k].length}</button>`).join("")}</div><div data-grid></div>`;
    function go(k){
      root.querySelectorAll("[data-dt]").forEach(b=>b.setAttribute("aria-pressed",k===b.dataset.dt));
      paginate(root.querySelector("[data-grid]"),tables[k],{label:titles[k],cell:badge});
    }
    root.querySelectorAll("[data-dt]").forEach(b=>b.onclick=()=>go(b.dataset.dt));
    go(keys[0]);
  }
  function links(root,data,onError){
    const rows=data.tables.expression||[],deg=data.tables.deg||[],members=data.tables.members||[];
    if(!rows.length&&!deg.length)return;
    const conditions=unique(rows.map(r=>JSON.stringify([r.locus_id,r.tissue,r.unit])));
    const contrasts=unique(deg.map(r=>JSON.stringify([r.accession,r.contrast])));
    root.innerHTML=`<h3>${L("跨模块核对","Compare across modules")}</h3>
      ${rows.length?field(L("表达位点 · 组织 · 单位","Expression locus · tissue · unit"),`<select data-choice>${conditions.map((c,i)=>option(i,JSON.parse(c).join(" · "),0)).join("")}</select>`):""}
      ${contrasts.length?field(L("差异比较 · 同一方向","Differential contrast · same direction"),`<select data-contrast>${contrasts.map((c,i)=>option(i,JSON.parse(c).join(" · "),0)).join("")}</select>`):""}
      <div class="cv-bar">${rows.length?B("bio","BioChart Studio"):""}${B("ev","Gene Evidence")}
      <small>${deg.length?L("发送所选比较的全部基因与同单位完整表达行。","All genes in the selected contrast, with complete profiles of the chosen unit."):L("只有表达矩阵，未提供 DEG。可带入后另加同一比较的差异表。","Expression only. Bring the matrix and add matching DEG results separately.")}</small></div>
      <div data-deck></div>`;
    const select=root.querySelector("[data-choice]");
    const chosen=()=>rows.length?JSON.parse(conditions[+select.value]):[];
    function subset(){
      const [loc,tissue,unit]=chosen();
      return rows.filter(r=>r.locus_id===loc&&r.unit===unit&&r.tissue===tissue);
    }
    function review(){
      if(!rows.length)return;
      const detail=subset();
      root.querySelector("[data-deck]").innerHTML=table(detail.slice(0,15),{keys:["accession","sample_id","gene_id","subgenome","condition","expression","unit","copy_number"],label:"Expression"})+
        `<small>${L("预览行","Preview")} · ${Math.min(15,detail.length)} / ${detail.length}</small>`;
    }
    review();if(select)select.onchange=review;
    const sample=r=>r.sample_id||r.accession;
    async function chart(){
      const raw=subset().filter(r=>r.expression!=null);
      if(!raw.length)throw Error(L("所选位点无实测表达量","No measured expression at this locus"));
      if(unique(raw.map(sample)).length>25||unique(raw.map(r=>r.gene_id)).length>10)throw Error(L("分组柱图最多显示 25 个样本、10 个成员。请先筛选或下载完整表。","Select up to 25 samples and 10 genes for this chart, or download the full table."));
      const [loc,,unit]=chosen(),body=[["x","y","group"],...raw.map(r=>[sample(r),r.expression,r.gene_id])];
      if(!window.BioCharts?.canLeave?.("grouped_bar"))return;
      await BioCharts.openResearch("grouped_bar",body,{title:loc.slice(0,95),xlabel:L("样本","Sample"),ylabel:unit,show_sig:false},false);
    }
    async function evidence(){
      const [acc,contrast]=deg.length?JSON.parse(contrasts[+root.querySelector("[data-contrast]").value]):[];
      const dt=deg.filter(r=>r.accession===acc&&r.contrast===contrast);
      const fits=unique(dt.map(r=>r.workflow)).map(workflow=>{
        const d=dt.filter(r=>r.workflow===workflow);
        if(unique(d.map(r=>r.gene_id)).length!==d.length)throw Error(L("同名基因跨位点重复，请先拆分。","Split repeated gene identifiers across loci first."));
        return {label:workflow,text:text([["gene_id","log2FoldChange","padj","de_status"],...d.map(r=>[r.gene_id,r.log2FoldChange,r.padj,r.state==="untested"?(r.de_status||"untested"):"ok"])])};
      });
      const [loc,tissue,unit]=chosen();
      const pool=deg.length?rows.filter(r=>r.accession===acc&&r.tissue===tissue&&r.unit===unit&&dt.some(z=>z.locus_id===r.locus_id&&z.gene_id===r.gene_id)):subset();
      const keys=new Map(),locs=new Map(),samples=unique(pool.filter(r=>r.expression!=null).map(sample));
      for(const r of pool){
        const id=r.gene_id;
        if(!keys.has(id)){keys.set(id,new Map());locs.set(id,r.locus_id);}
        if(locs.get(id)!==r.locus_id||keys.get(id).has(sample(r)))throw Error(L("存在同名样本或跨位点同名成员。请提供唯一 ID。","Provide unique sample and member IDs before transfer."));
        keys.get(id).set(sample(r),r.expression);
      }
      const complete=[...keys.entries()].filter(([,m])=>samples.every(s=>m.get(s)!=null));
      const matrix=samples.length>=2&&samples.length<=32&&complete.length?
        {unit,text:text([["gene_id",...samples],...complete.map(([id,m])=>[id,...samples.map(s=>m.get(s))])])}:null;
      if(!fits.length&&!matrix)throw Error(L("请提供 2–32 个有实测值的样本和至少一行完整表达量。","Provide 2–32 measured samples and at least one complete profile."));
      const family=members.length?text([["gene_id","family_name"],...members.map(r=>[r.gene_id,r.support])]):null;
      const note=[data.parameters.example,contrast||loc,unit,matrix?
        `${complete.length}/${keys.size} ${L("完整行","complete rows")} · ${samples.length}/${unique(pool.map(sample)).length} ${L("样本","samples")}`:L("无可联动的完整矩阵","No complete profile matrix"),
        !fits.length?L("缺 DEG，未执行差异核对。","No DEG supplied. Comparison pending."):""].filter(Boolean).join(" · ");
      await Evidence.openLinked({fits,family,matrix,note,calculate:!!fits.length,parameters:data.parameters});
    }
    const bio=root.querySelector('[data-cv="bio"]');if(bio)bio.onclick=()=>chart().catch(onError);
    root.querySelector('[data-cv="ev"]').onclick=()=>evidence().catch(onError);
  }
  function bias(root,data){
    const s=data.summary.bias,rows=data.tables.bias;
    if(!s)return;
    if(!rows?.length||s.labels.length<2){
      root.innerHTML=`<p class="cv-caption">${L("不足两个亚基因组，份额比较不可用。","Fewer than two subgenomes. No share comparison.")}</p>`;
      return;
    }
    const title=L("亚基因组份额","Subgenome shares");
    const total=rows.length;
    root.innerHTML=`<h3>${title} · ${esc(s.labels.join(" / "))}</h3>
      ${metrics([[L("分层","Strata"),total],[L("表达可计算","Expression"),s.expression.measured||0],
        [L("剂量可计算","Dose"),s.dose.measured||0],[L("标签缺失行","Unlabelled rows"),s.unlabelled]])}
      <p class="cv-caption">${s.declared?L("按声明顺序。","Declared order. "):L("按已观测标签排序。","Observed labels in sorted order. ")}
      ${L("在同一样本和单位内比较。各侧需唯一且分母为正。份额差为表达份额减剂量份额，零值不加伪计数。","Matched samples and units only. Each side must be unique with positive totals. Difference is expression share minus dose share. No pseudocounts.")}</p>
      <div class="cv-bar">${field(L("分层序号","Stratum"),`<input type="number" data-stratum min="1" max="${total}" step="1" value="1">`)}
        ${B("earlier","←")}${B("later","→")}<input type="search" data-query placeholder="${L("位点或样本 ID","Locus or sample ID")}">
        ${B("locate",L("定位","Find"))}</div>
      <div data-share></div><div role="alert" hidden></div>`;
    const select=root.querySelector("[data-stratum]"),err=root.querySelector('[role=alert]'),q=k=>root.querySelector(`[data-cv="${k}"]`);
    const fail=e=>ComparativeUI.msg(err,e.message,"error");
    function draw(idx){
      if(idx<0||idx>=total||!Number.isInteger(idx)){fail(Error(L("未找到该分层","Stratum unavailable")));return;}
      ComparativeUI.msg(err,"");select.value=idx+1;
      q("earlier").disabled=!idx;q("later").disabled=idx===total-1;
      const r=rows[idx],items=s.labels.map((name,j)=>({subgenome:name,expression:r["expression_"+(j+1)],
        expression_share:r["expression_share_"+(j+1)],dose:r["dose_"+(j+1)],dose_share:r["dose_share_"+(j+1)],
        difference:r["share_difference_"+(j+1)]}));
      const cap=[r.accession,r.locus_id,r.sample_id,r.generation,r.line,r.tissue,r.condition,r.unit].filter(Boolean).join(" · ");
      const series=[[L("表达","Expression"),"expression_share","#16796e"],[L("剂量","Dose"),"dose_share","#d18744"]];
      const ready=series.filter(([,key])=>items.every(g=>g[key]!=null));
      const h=130+items.length*50;
      const svg=ready.length?`<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-label="${esc(title)}" width="820" height="${h}" viewBox="0 0 820 ${h}" font-family="Arial,sans-serif">
        <rect width="820" height="${h}" fill="white"/><text x="25" y="30" font-size="16" font-weight="bold" fill="#163c34">${esc(title)} · ${idx+1} / ${total}</text>
        <text x="25" y="52" font-size="12" fill="#375950">${esc(cap.length>93?cap.slice(0,92)+"…":cap)}</text>
        ${series.map(([n,k,c],j)=>`<rect x="${30+j*165}" y="65" width="14" height="10" fill="${c}"/><text x="${50+j*165}" y="75" fill="#203d38" font-size="12">${n}</text>`).join("")}
        ${items.map((g,j)=>`<text x="24" y="${110+50*j}" fill="#183833" font-size="13">${esc(g.subgenome.slice(0,12))}</text>${series.map(([,k,c],i)=>{
          const v=g[k],y=91+50*j+i*17;
          return (v==null?"":`<rect x="145" y="${y}" width="580" height="12" fill="#edf4f2"/><rect x="145" y="${y}" width="${v*580}" height="12" fill="${c}"/>`)+
            `<text x="740" y="${y+11}" fill="#203d38" font-size="12">${v==null?"NA":(100*v).toFixed(2)+"%"}</text>`;
        }).join("")}`).join("")}</svg>`:"";
      root.querySelector("[data-share]").innerHTML=`<div class="cv-caption">${esc(cap)}</div>
        ${metrics([[L("表达状态","Expression status"),r.status],[L("剂量状态","Dose status"),r.dose_status],
          ...(s.labels.length===2?[["log₂("+s.labels.join("/")+")",show(r.log2_sub1_sub2)]]:[])])}
        ${svg?`<figure class="pa-figure">${svg}</figure><div class="cv-bar">${B("share-svg",L("保存 SVG","Save SVG"))}${B("share-studio",L("工坊 · 可用份额","Studio · Available shares"))}</div>`:
          `<p class="cv-caption">${L("所选分层缺测、重复或分母为零，无法绘图。","Missing, ambiguous or zero totals. No share plot available.")}</p>`}
        ${table(items)}`;
      if(svg){
        q("share-svg").onclick=async()=>{try{await Story.download(new Blob([root.querySelector("svg").outerHTML],{type:"image/svg+xml"}),"PhytoFlow_shares_"+(idx+1)+".svg");}catch(e){fail(e);}};
        q("share-studio").onclick=async()=>{
          try{
            if(!BioCharts.canLeave("grouped_bar"))return;
            await BioCharts.openResearch("grouped_bar",[["x","y","group"],...items.flatMap(g=>ready.map(([n,k])=>[g.subgenome,g[k],n]))],
              {title:title+" · "+r.locus_id.slice(0,42),ylabel:L("份额","Share")});
          }catch(e){fail(e);}
        };
      }
    }
    select.onchange=()=>draw(select.valueAsNumber-1);
    q("earlier").onclick=()=>draw(+select.value-2);
    q("later").onclick=()=>draw(+select.value);
    q("locate").onclick=()=>{
      const key=root.querySelector("[data-query]").value.trim();
      draw(rows.findIndex(r=>[r.locus_id,r.sample_id,r.accession].includes(key)));
    };
    draw(Math.max(0,rows.findIndex(r=>r.status==="measured")));
  }
  window.LocusViews={membership,matrix,plot,bias,tabs,links,names};
})();
