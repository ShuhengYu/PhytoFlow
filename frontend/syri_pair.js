window.SyriPair = (() => {
  "use strict";
  const {create,L,text,button,input,select,file,grid}=window.B4Workbench;
  const labels = () => [["reference","ref",L("参考组装","Reference assembly")],["query","qry",L("查询组装","Query assembly")]];
  const fixed={sv_min_dp:0,sv_min_gq:0,sv_independent_targets:false};
  let prepared,revision=0;
  const clear=()=>{prepared=null;revision+=1;};
  async function hash(bytes) {
    const digest=await crypto.subtle.digest("SHA-256",bytes);
    return Array.from(new Uint8Array(digest),v=>v.toString(16).padStart(2,"0")).join("");
  }
  function controls(ctx) {
    const {value,q}=ctx;
    const options={promoter_bp:Number(value("promoter_bp")),sv_flank_bp:Number(value("sv_flank_bp")),
      sv_min_size:Number(value("sv_min_size")),sv_allow_unfiltered:q("[data-unfiltered]").checked};
    return {format:value("sv_format"),sv_options:options};
  }
  async function generate(ctx) {
    const {call,stage,getJob,part,request,message}=ctx;
    clear();
    const saved=revision, job=getJob(), key=job.key;
    part("review").replaceChildren();
    const params=controls(ctx);
    const data={...params,manifest_sha256:job.manifest_sha256};
    const ref=await stage(key+"-annotation","ref_gff3",false);
    const targets=await stage(key+"-targets","sv_targets",false);
    if(ref) data.reference_gff3_id=ref;
    if(targets) data.targets_id=targets;
    const res=await call("/jobs/"+key+"/sv-project",data,true);
    const sha=res.headers.get("X-PhytoFlow-Project-SHA256");
    const review=JSON.parse(res.headers.get("X-PhytoFlow-SV-Review"));
    const blob=await res.blob();
    const options={...params.sv_options,...fixed}, ordered={};
    for(const k of Object.keys(options).sort()) ordered[k]=options[k];
    const stamp=await hash(new TextEncoder().encode(JSON.stringify({options:ordered,zip_sha256:sha})));
    if(!sha || stamp!==review.settings_sha256 || (await hash(await blob.arrayBuffer()))!==sha ||
       review.total!==review.eligible+Object.values(review.excluded_by_reason).reduce((a,b)=>a+b,0))
      throw new Error(L("项目或筛选回执摘要异常","Project or review digest mismatch"));
    message(L("用现有 T2.4 向导核验同一 ZIP","Validating the same ZIP with T2.4"));
    const query=new URLSearchParams({task:"sv",promoter_bp:options.promoter_bp,sv_flank_bp:options.sv_flank_bp,
      sv_min_dp:0,sv_min_gq:0});
    const preview=await request("/api/comparative/project-builder/preview?"+query,blob);
    if(saved!==revision||getJob()!==job) throw new Error(L("资料已变化，请重新预览","Inputs changed. Preview again."));
    if(!preview.ready||preview.sha256!==sha) throw new Error(L("结构预览摘要不一致","Preview digest mismatch"));
    prepared={key,blob,review,sha,preview,options,params:JSON.stringify(params),saved};
    part("review").innerHTML=`<div class="b4-strip"><b>${L("结构已核验","Structure verified")}</b>
      <span>${L("筛选可纳入","Eligible")} ${review.eligible} / ${review.total}</span></div>
      <small class="b4-hash">ZIP SHA-256 · ${text(sha)}</small>
      ${grid([L("首个排除原因","First exclusion reason"),L("条数","Records")],Object.entries(review.excluded_by_reason))}
      ${review.eligible?"":`<p class="b4-error">${L("当前筛选不含可分析事件，仍可下载审计。","No events eligible for analysis. Review files remain available.")}</p>`}
      <div class="b4-actions">${button("project",L("保存项目 ZIP","Save project ZIP"))}
      ${button("receipt",L("保存筛选回执","Save review"))}
      ${button("sv-submit",L("确认在本机提交 T2.4","Confirm local T2.4 submission"),true,!review.eligible)}</div>`;
  }
  return create({
    native:false,prefix:"syri-pair",task:"syri_pair",label:"B4.2 · SyRI",
    defaults:{ref_code:"Ref",qry_code:"Qry",ref_assembly:"",qry_assembly:""},
    tables:{pairs:"pairs.tsv",blocks:"blocks.tsv",events:"event_map.tsv",unmapped:"unmapped.tsv",excluded:"excluded.tsv"},
    title:()=>L("双材料染色体比较","Compare two chromosome assemblies"),
    note:()=>L("查询相对参考。适用于近缘单套全局一对一组装，每侧最多 5 亿 bp，最多 32 对。只在工作副本中反向互补指定的查询染色体。",
      "Query relative to reference. Use closely related single-set assemblies, complete one-to-one pairs, up to 500 Mb per side and 32 pairs. Only designated query copies are reverse complemented."),
    form({model:m}){
      return `<div class="b4-sides">${labels().map(([side,key,label])=>`<article><h3>${label}</h3>
        <div class="b4-fields">${input(L("代码","Code"),key+"_code",m[key+"_code"],'maxlength="12"')}
          ${input(L("组装版本","Assembly ID"),key+"_assembly",m[key+"_assembly"],'maxlength="80"')}</div>
        ${file("DNA FASTA",key+"_fasta",key+"_fasta")}
        ${file(L("可选 GFF3，仅本机","Optional GFF3, local only"),key+"_gff3",key+"_gff3",false)}
        </article>`).join("")}</div>
        ${file(L("完整配对表 TSV","Complete pairing TSV"),"pairs","pairs")}
        <details><summary>${L("配对表格式与方向","Pair table format and orientation")}</summary>
        <pre>pair_id\tref_seqid\tqry_seqid\tref_bp\tqry_bp\torientation\nP1\tChr1\tA01\t140000\t140050\t+\nP2\tChr2\tA02\t120000\t120000\t-</pre>
        <p>${L("首行为列名，制表符分隔。名称和长度需逐条与 FASTA 一致，负号仅改变工作方向，不算生物学倒位。",
        "Use tab-separated columns including the header. Match every FASTA name and length. The minus sign reorients a working copy and does not imply a biological inversion.")}</p></details>
        <p class="cv-note">minimap2 2.31-r1302 · samtools 1.25 · SyRI 1.8.2 · NumPy 2.3.5 · pandas 3.1.2 · pysam 0.24.1</p>`;
    },
    async prepare({model:m,stage}){
      const params={};
      for(const [side,k] of labels()){
        const row={code:m[k+"_code"],assembly_id:m[k+"_assembly"],fasta_id:await stage(k+"_fasta",k+"_fasta")};
        const annotation=await stage(k+"_gff3",k+"_gff3",false);
        if(annotation) row.gff3_id=annotation;
        params[side]=row;
      }
      params.pairs_id=await stage("pairs","pairs");
      return params;
    },
    details(info){
      if(!info.pairs) return `<pre>${text(JSON.stringify(info,null,2))}</pre>`;
      return `<h4>${L("查询相对参考","Query relative to reference")}</h4>`+grid(["ID",L("参考","Ref"),L("查询","Query"),"Ref bp","Query bp",L("方向","Strand"),L("长度比","Ratio")],
        info.pairs.map(r=>[r.pair_id,r.ref_seqid,r.qry_seqid,r.ref_bp,r.qry_bp,r.orientation,r.ratio.toFixed(4)]));
    },
    summary(job){
      const d=job.summary;
      return `<div class="b4-strip"><b>${L("共线块","Syntenic blocks")} ${d.synteny}</b>
        <span>INV ${d.inversions} · TRA ${d.translocations}</span>
        <span>BED ${d.bed} · VCF ${d.vcf} · ${L("默认排除的未评估事件","Unassessed, excluded by default")} ${d.unassessed}</span></div>
        ${grid([L("侧别","Side"),"bp",L("对齐并集","Aligned union"),L("未覆盖","Uncovered"),L("未覆盖率","Uncovered %"),L("未知碱基","Unknown bp"),"SyRI NOTAL"],
          labels().map(([,side,label])=>{const r=d.coverage[side];return [label,r.bp,r.aligned,r.unmapped,(r.unmapped_fraction*100).toFixed(3)+"%",r.unknown,r.syri_notal];}))}
        <p class="cv-note">${L("未覆盖区段和 SyRI 未比对记录分别统计，不能相加或据此认定缺失。SyRI 1.8.2 自动写出的 PASS 不提供独立过滤证据。未评估事件保留在 FILTER=. 的 VCF，BED 会为空。",
        "Coverage gaps and SyRI NOTAL are separate overlapping measures. Neither proves a deletion. SyRI 1.8.2 automatically writes PASS. Without independent filter evidence, VCF uses FILTER=. and BED can be empty.")}</p>`;
    },
    handoff(job){
      const candidates=["vcf","bed"].filter(k=>job.handoff[k].records);
      if(!candidates.length)return `<p>${L("没有可交接事件，可下载审计与区块。","No transferable events. Download the audit and blocks.")}</p>`;
      return `<h3>${L("本机复核与 T2.4 交接","Local review and T2.4 handoff")}</h3>
        <p>${L("参考注释需与组装版本完全一致。仅提交无样本事件，不推断携带者、频率和表达效应。",
          "Use the same reference annotation version. Sample-free events cannot establish carriers, allele frequencies or expression effects.")}</p>
        <div class="b4-files">
        ${job.handoff[candidates[0]].ready?"":file(L("补齐参考 GFF3","Supply reference GFF3"),job.key+"-annotation","ref_gff3")}
        ${file(L("可选目标基因 TSV","Optional targets TSV"),job.key+"-targets","sv_targets",false)}</div>
        <div class="b4-fields">
        ${select(L("事件文件","Events"),"sv_format",candidates.map(k=>[k,k.toUpperCase()]),candidates[0])}
        ${input(L("启动子 bp","Promoter bp"),"promoter_bp",1000,'type="number" min="1000" max="2000" step="1"')}
        ${input(L("侧翼 bp","Flank bp"),"sv_flank_bp",2000,'type="number" min="0" max="100000" step="1"')}
        ${input(L("最小变异 bp","Minimum bp"),"sv_min_size",50,'type="number" min="1" max="1000000000" step="1"')}
        </div><label class="b4-check"><input type="checkbox" data-unfiltered>
        ${L("明确纳入未评估过滤状态的事件（重新生成回执）","Include unassessed events and regenerate the review")}</label>
        ${button("preview",L("生成项目并复核同一 ZIP","Build project and preview the same ZIP"))}
        <div data-b4="review"></div>`;
    },
    reset:clear,
    bind(ctx){clear();ctx.fileInfo();},
    changed({part}){
      clear();
      part("review")?.replaceChildren();
    },
    async act(action,ctx){
      if(action==="preview") return generate(ctx);
      const p=prepared;
      if(!p||p.saved!==revision||p.key!==ctx.getJob().key||p.params!==JSON.stringify(controls(ctx)))
        throw new Error(L("请按当前参数重新预览","Preview again with the current settings"));
      if(action==="project") return ctx.save(p.key+"-sv.zip",p.blob);
      if(action==="receipt") return ctx.save(p.key+"-review.json",{review:p.review,settings:p.options,project_sha256:p.sha});
      if(action!=="sv-submit"||!p.review.eligible||!p.preview.ready||p.preview.sha256!==p.sha) return;
      if(!confirm(L("确认按已复核参数在本机提交该项目？","Submit this reviewed project locally?"))) return;
      const cfg={task:"sv",source:"upload",backend:"native",...p.options};
      const result=await ctx.request("/api/comparative/upload",p.blob,false,{headers:{
        "X-PhytoFlow-Preview":p.preview.sha256,"X-PhytoFlow-Settings":encodeURIComponent(JSON.stringify(cfg))}});
      clear();
      window.Comparative.open("sv",result.key);
    }
  });
})();
