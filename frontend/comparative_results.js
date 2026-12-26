"use strict";
(function(){
  const {tr:L,get,file,table,button:B,metrics,num,msg,option}=ComparativeUI;
  const reviewTerm=k=>({
    concordant:L("一致","Agreement"),conflicting_evidence:L("证据冲突","Evidence conflict"),
    different_locations:L("位置不同","Location mismatch"),different_support:L("支持程度不同","Different support"),
    independent_absence_both_missed:L("独立缺失证据且均未命中","Independent deletion · neither hit"),
    annotated_present:L("已注释且命中","Annotated hit"),unannotated_intact:L("完整未注释候选","Intact candidate"),
    partial_hit:L("部分命中","Partial hit"),pseudogene:L("假基因候选","Pseudogene candidate"),
    ambiguous_hit:L("需复核","Ambiguous"),not_detected:L("未命中","No hit"),true_absence:L("有证据的缺失","Supported absence"),
    unknown:L("未知","Unknown"),conflict:L("冲突","Conflict"),present:L("存在","Present"),
    reliable_absence:L("可靠缺失","Supported absence")
  })[k]||k;
  const reviewCounts=data=>Object.entries(data).map(([k,v])=>[reviewTerm(k),v]);
  function name(id){
    return ({
      hap_members:L("单倍型成员","Alleles"),hap_diversity:L("多样性","Diversity"),hap_frequencies:L("单倍型频率","Haplotype frequencies"),
      coding_changes:L("编码差异","Coding differences"),hap_markers:L("变异列","Variable columns"),
      motif_comparison:L("元件变化","Motif changes"),motif_sites:L("候选元件","Motif sites"),
      hap_phenotypes:L("表型配对","Phenotypes"),hap_kw:"Kruskal–Wallis",hap_mw:"Mann–Whitney",
      promoter_markers:L("上游变异列","Promoter markers"),promoter_diversity:L("上游多样性","Promoter diversity"),
      promoter_changes:L("上游差异","Promoter differences"),promoter_frequencies:L("上游单倍型","Promoter haplotypes"),
      sv_variants:L("变异与基因型","Variants & calls"),sv_hits:L("区域重叠","Regional overlaps"),sv_genes:L("逐基因计数","Gene counts"),
      sv_features:L("注释区间","Regions"),sv_counts:L("事件长度","Event sizes"),sv_excluded:L("过滤记录","Exclusions"),
      sv_tests:L("表达比较","Expression comparisons"),sv_samples:L("表达配对","Expression pairs"),
      sv_families:L("逐家族汇总","Family totals"),
      sv_enrichment:L("区域富集","Region enrichment"),sv_lengths:L("长度分布","Size bins"),sv_shifts:L("平移记录","Shift offsets"),
      scope:L("材料与范围","Assembly scope"),locus_review:L("核查证据","Review"),locus_calls:L("位点状态","Locus states"),locus_hits:L("回比片段","HSPs"),
      miniprot_hits:L("剪接比对","Spliced alignments"),absence_comparison:L("双后端比对","Backend comparison"),
      tblastn_review:L("tblastn 原判","tblastn calls"),miniprot_review:L("miniprot 原判","miniprot calls"),
      micro_sites:L("锚定位点","Anchors"),micro_flanks:L("侧翼基因","Flanks"),micro_pairs:L("候选配对","Candidate pairs"),micro_links:L("有序连线","Ordered links"),
      members:L("成员与来源","Members"),properties:L("理化性质","Properties"),features:L("外显子与内含子","Exons & introns"),
      domains:L("结构域","Domains"),motifs:"Motif",cis:L("顺式元件","Cis elements"),ML:"IQ-TREE",FastTree:"FastTree",
      anchors:L("家族锚点","Family anchors"),reciprocal:"BLASTP",pairs:L("配对与排除","Pair scope"),rates:"YN00",
      assignments:L("归组与未归组","Protein assignments"),orthology:"OrthoFinder",dates:"MCMCTree · R̂",families:"CAFE5",family_audit:L("家族去向","Family audit")
    })[id]||id;
  }
  function preflight(pf,task,expand){
    if(!pf)return "";
    const rows=Object.values(pf.tools),ready=rows.filter(r=>r.state==="ready").length;
    const missing=[...(pf.missing[task]||[])];
    if(pf.admission_error)missing.push(pf.admission_error);
    const required=!missing.length;
    const status=required?L("所选流程依赖齐全","Selected dependencies found"):L("补齐后复检","Repair and recheck");
    return `<details class="cv-zone" ${expand?"open":""}>
      <summary>Tool Preflight · ${esc(pf.backend)} · ${ready}/${rows.length} · ${status}</summary>
      <p class="cv-note">${esc(pf.platform+" "+pf.release)} · Python ${esc(pf.python)} · ${L("已检测版本，实际运行另行记录。","Version checks only. Execution is recorded separately.")}</p>
      ${required?"":`<div class="cv-feedback cv-warn">${esc(missing.join(", "))}</div>`}
      ${table(rows,{keys:["tool","backend","version","path","repair"],label:"Tool Preflight",cell:(r,k)=>{
        if(k==="backend")return `<span class="cv-state ${r.state==="ready"?"cv-good":"cv-alert"}">${esc(r.state==="ready"?r.backend:r.state)}</span>`;
        if(k==="version")return r.version?`<span title="${esc([r.version_source,r.sha256||r.binary_sha256].filter(Boolean).join(" · "))}">${esc(r.version)}</span>`:"—";
        if(["path","repair"].includes(k))return r[k]?`<span class="cv-wide">${esc(r[k])}</span>`:"—";
      }})}
      <div class="cv-bar">${B("probe",L("按当前设置复检","Recheck current configuration"))}</div>
    </details>`;
  }
  function summary(s){
    const x=s.stats||{},o=x.orthology,d=x.dating,c=x.expansion;
    if(s.task==="haplotype"&&x.loci)return metrics([[L("材料","Accessions"),x.materials],[L("位点","Loci"),x.loci],
      [L("可用 CDS","Usable CDS"),x.coding_states.eligible],[L("Tajima’s D 可估","D defined"),x.defined_d],
      [L("基序命中","Motif hits"),x.motifs?x.sites:"NA"],["KW / MW",x.traits?x.kw_tested+" / "+x.mw_tested:"NA"]])+
      `<p class="cv-note">${L("编码单倍型按可用 CDS 分组，单列末端终止子。π 与 Tajima’s D 只用共同可比列。多碱基密码子的效应按完整密码子解释。","Haplotypes use eligible CDS, excluding the recorded terminal stop. Diversity uses shared callable columns. Interpret multiple substitutions together within each codon.")}</p>`;
    if(s.task==="sv"&&x.included)return metrics([[L("输入事件","Input events"),x.events],[L("通过筛选","Included"),x.included],
      [L("命中基因","Genes hit"),x.hit_genes],[L("事件与基因对","Event–gene pairs"),x.event_gene_pairs],
      [L("家族","Families"),x.families],
      [L("仅边界","Edges only"),x.boundary_only],[L("已检验 / 比较","Tested / comparisons"),x.expression_rows?x.tested+" / "+x.compared:"NA"]])+
      (x.source_format==="sv_vcf"&&typeof x.allow_unfiltered==="boolean"?
        `<p class="cv-feedback ${x.unassessed_included?"cv-warn":""}" role="note"><strong>${L("本次运行","This run")} · FILTER=.</strong> ${x.allow_unfiltered?
          L("允许未评估事件","Unassessed events permitted") : L("排除未评估事件","Unassessed events excluded")} · ${L("实际纳入","Included")} ${esc(x.unassessed_included)} · ${L("上方表单仅用于新任务。","The form above is for new runs.")}</p>`:"")+
      `<p class="cv-note">${L("结构变异来自输入文件。区域可重叠，插入仅触及边界时不检验。表达比较左组为携带，右组为明确参考型。关联不代表因果。","Events are supplied. Regions can overlap. Boundary-only insertions are not tested. Left is carrier, right is called reference. Associations cannot establish causation.")}</p>`;
    if(s.task==="micro"&&x.windows)return metrics([[L("目标","Targets"),x.sites],[L("锚定组","Anchored groups"),x.anchored],[L("未定位","Unresolved"),x.unresolved],[L("连线","Links"),x.links]]);
    if(s.task==="absence"&&x.states)return metrics([[L("核查方式","Review mode"),x.absence_backend||"tblastn"],
      [L("目标","Targets"),x.targets],["HSP",x.alignments],[L("CDS 支持","CDS support"),x.cds_supported],
      ["miniprot",x.miniprot_alignments],[L("多外显子比对","Multi-exon alignments"),x.spliced],...reviewCounts(x.states)])+
      (x.comparisons?`<h4>${L("双后端一致性","Agreement between backends")}</h4>${metrics(reviewCounts(x.comparisons))}<p class="cv-note">${L("请在双后端比对与各自原判中核对证据。判定分歧时保留未知或冲突。","Review both calls and the comparison table. Discordant evidence stays unknown or conflicting.")}</p>`:"")+
      `<p class="cv-note">${L("基因组命中和 CDS 回比分开记录。内含子也会产生换框或终止。漏标和假基因仅作候选，不能推断剂量。","Genome and CDS alignments are separate. Introns can cause frame changes and stops. Unannotated ORFs and pseudogenes are candidates. Dosage remains unknown.")}</p>`+
      table(reviewCounts(x.classifications).map(([classification,count])=>({classification,count})));
    if(x.taxa)return `<p class="cv-note">${x.family_mode==="within_species"?
      L("种内 · 同源命中与共线性提示等位或拷贝候选，需进一步验证。","Within species · Candidate alleles or copies require confirmation."):
      L("种间 · 直系和旁系同源关系需结合树与共线性核对。","Across species · Check trees and synteny for orthology and paralogy.")}</p>`+
      metrics([[L("成员","Members"),x.members],[L("结构域","Domains"),x.domains],
      [L("联合比对列","Aligned sites"),x.aligned_sites],[L("保留列","Retained sites"),x.retained_sites],
      [L("家族锚点对","Family pairs"),x.family_anchor_pairs],["YN00",x.yn00_pairs],[L("可汇总","Included"),x.finite_pairs],
      [L("中位 Ka/Ks","Median Ka/Ks"),x.median_ratio!=null?num(x.median_ratio):"NA"]])+
      table(Object.entries(x.taxa).map(([code,z])=>({code,...z})),{label:"HMM"})+
      `<p class="cv-note">${esc(x.source||"HMM")} · E ≤ ${esc(x.threshold)} · ${esc(x.yn00_basis)} · ${esc(x.iqtree_search)} · ${L("共享密码子 ≥30，汇总限于 0<Ks<3 且 Ka 有限的配对。启动子基序和顺式元件为预测。","At least 30 shared codons. Summaries require finite Ka and 0<Ks<3. Motifs and cis sites are predictions.")}</p>`;
    if(o||d||c)return metrics([[L("同源群","Orthogroups"),o?.groups],[L("单拷贝","Single copy"),o?.single_copy],
      [L("输入蛋白","Proteins"),o?.proteins],[L("已归组","Assigned"),o?.assigned],[L("未归组","Unassigned"),o?.unassigned],
      [L("定年位点集","Dating loci"),d?.loci],[L("碱基","Sites"),d?.sites],[L("每链样本","Samples / chain"),d?.samples_per_chain],
      [L("R̂ 待查","R̂ flags"),d?.rhat_flagged],[L("家族总数","Families"),c?.input_families],[L("重建家族","Reconstructed"),c?.reconstructed_families],
      ["λ",c?.lambda?num(c.lambda):null]])+
      `<div class="cv-feedback ${d?.rhat_flagged||d?.prior_rhat_flagged?"cv-warn":""}">
        ${L("同源群仅代表输入蛋白集。定年使用独立给定的直系同源位点和校准，CAFE5 使用另行提供的时间树与全量计数。","Orthogroups refer to the protein panel. Dating uses supplied loci and calibrations. CAFE5 uses a separately supplied dated tree and counts.")}
        ${d?L("须复核两链轨迹、有效样本量和先验。流程完成不保证收敛。","Review both traces, ESS and priors. Completion alone does not establish convergence."):""}</div>`;
    return "";
  }
  function display(root,s,task){
    const live=["queued","running"].includes(s.status),ok=s.status==="complete";
    const mode=s.absence_backend||s.stats?.absence_backend||"tblastn";
    const group=s.task==="absence"&&mode!=="tblastn"?"absence_"+mode:s.task;
    const labels={complete:L("已完成","Complete"),running:L("运行中","Running"),queued:L("等待中","Queued"),failed:L("失败","Failed"),
      interrupted:L("中断","Interrupted"),cancelled:L("已取消","Cancelled")};
    const tabs=[...(s.tables||[])];
    if(tabs.includes("absence_comparison"))tabs.unshift(...tabs.splice(tabs.indexOf("absence_comparison"),1));
    if(tabs.includes("members")){
      tabs.splice(tabs.indexOf("members"),1);tabs.unshift("members","ML","FastTree");
    }
    root.innerHTML=`<div class="cv-bar"><span class="cv-state ${ok?"cv-good":live?"":"cv-alert"}">${esc(labels[s.status]||s.status)}</span>
      <strong>${esc(s.task)} · ${esc(s.backend)}</strong><small>${esc(s.key)} ${live?" · "+esc(s.stage):""}</small>
      <span class="cv-spacer"></span>
      ${live?B("cancel",L("停止任务","Cancel job")):""}
      ${s.archive_sha256?`<a class="btn secondary small" href="${file(s.key+"/results.zip")}" download>${ok?L("完整结果","Results"):L("诊断包","Diagnostics")} ZIP · ${s.archive_bytes<1048576?Math.ceil(s.archive_bytes/1024)+" KiB":(s.archive_bytes/1048576).toFixed(1)+" MiB"}</a>`:""}</div>
      ${s.error?`<div class="cv-feedback cv-error" role="alert">${esc(s.error)}</div>`:""}
      ${summary(s)}
      ${ok&&["micro","absence"].includes(s.task)?'<div class="cv-zone" data-neighborhood></div>':""}
      ${ok&&["haplotype","sv"].includes(s.task)?'<div class="cv-zone" data-variation></div>':""}
      ${s.archive_sha256?`<details><summary>${L("运行记录与校验值","Run record & checksums")} · ${s.files} ${L("文件","files")}</summary><pre class="cv-wrap">${esc(JSON.stringify({...s,preflight:undefined},null,2))}</pre></details>`:""}
      ${preflight(s.preflight,s.task==="preflight"?task:group,!ok||s.task==="preflight")}
      ${tabs.length?`<div class="cv-zone" data-cvt>
        <div class="cv-tabs">${tabs.map(t=>`<button type="button" data-table="${t}">${name(t)}</button>`).join("")}</div>
        ${tabs.includes("members")?`<div class="cv-bar"><input type="search" data-focus aria-label="${L("成员筛选","Member filter")}" placeholder="${L("成员或基因 ID","Member or gene ID")}">
          ${B("find-member",L("锁定成员","Focus member"))}${B("unfocus",L("全部成员","All members"))}<small data-current></small></div>`:""}
        <div data-panel></div></div>`:""}`;
    if(root.querySelector("[data-neighborhood]"))LocusReview.mount(root.querySelector("[data-neighborhood]"),s);
    if(root.querySelector("[data-variation]"))VariationViews.mount(root.querySelector("[data-variation]"),s);
    if(!tabs.length)return;
    const view=root.querySelector("[data-cvt]"),panel=view.querySelector("[data-panel]"),input=view.querySelector("[data-focus]");
    let focus="",selected=tabs[0],ticket=0;
    const change=id=>{input.value=focus=id;show("members",0);};
    async function show(tab,skip){
      const turn=++ticket,limit=50;
      selected=tab;
      const q=new URLSearchParams({skip,take:limit,focus});
      view.querySelectorAll("[data-table]").forEach(b=>b.setAttribute("aria-pressed",b.dataset.table===tab));
      if(input)view.querySelector("[data-current]").textContent=focus;
      panel.textContent=L("读取表格…","Reading…");
      try{
        const data=await get(`/jobs/${s.key}/table/${tab}?${q}`);
        if(turn!==ticket||!view.isConnected)return;
        if(data.tree){ComparativeTree.render(panel,data,change);return;}
        const {rows,total}=data;
        panel.innerHTML=`<div class="cv-bar"><small>${total?skip+1:0}–${Math.min(total,skip+limit)} / ${total}</small>
          <span class="cv-spacer"></span>${B("previous",L("上一页","Previous"),"secondary small",skip?"":"disabled")}
          ${B("next",L("下一页","Next"),"secondary small",skip+limit<total?"":"disabled")}</div>`+
          table(rows,{label:name(tab),cell:(r,k)=>{
            if(tab==="absence_comparison"&&/(^|_)(comparison|classification|state)$/.test(k)){
              const tone=k==="comparison"?(r[k]==="concordant"?"cv-good":"cv-alert"):"";
              return `<span class="cv-state ${tone}" title="${esc(r[k])}">${esc(reviewTerm(r[k]))}</span>`;
            }
            if(input&&["member_id","left","right"].includes(k)&&r[k])
              return `<button type="button" class="cv-link" data-member="${esc(r[k])}">${esc(r[k])}</button>`;
          }});
        panel.querySelector('[data-cv="previous"]').onclick=()=>show(tab,Math.max(0,skip-limit));
        panel.querySelector('[data-cv="next"]').onclick=()=>show(tab,skip+limit);
        if(focus&&tab==="members"&&rows.length===1)focus=rows[0].member_id;
      }catch(err){if(turn===ticket)panel.innerHTML=`<div class="cv-feedback cv-error">${esc(err.message)}</div>`;}
    }
    view.onclick=e=>{
      const b=e.target.closest("button");if(!b)return;
      if(b.dataset.table)show(b.dataset.table,0);
      if(b.dataset.member)change(b.dataset.member);
      if(b.dataset.cv==="find-member")change(input.value.trim());
      if(b.dataset.cv==="unfocus"){input.value=focus="";show(selected,0);}
    };
    if(input)input.onkeydown=e=>{if(e.key==="Enter")change(e.target.value.trim());};
    show(selected,0);
  }
  window.ComparativeResults={display};
})();
