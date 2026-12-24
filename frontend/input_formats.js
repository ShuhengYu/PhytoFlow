"use strict";
(function(){
  const {tr:L,get,post,file,option,button:B,field,msg,read}=ComparativeUI;
  const drafts=new Map(),selected=new Map();
  let registry;
  const catalog=()=>registry||(registry=get("/formats").catch(e=>{registry=null;throw e;}));
  const title=r=>r[state.lang==="zh"?0:1];
  const notice=()=>L("真实数据片段，仅演示文件格式。完整研究结果需从原始全量输入重算。","Real excerpts for format demonstration. Use full original inputs for research results.");
  const demo=id=>get("/formats/"+id+"?full=true");
  const targets={
    genome:"quality",annotation:"quality",assembly:"assembly",pan:"pan",tree:"evolution",families:"evolution",
    family:"family",members:"panfamily",linked_deg:"panfamily",loci:"panfamily",depth:"panfamily",expression:"panfamily",counts:"rna",design:"rna",
    module:"network",edges:"network",cpm:"evidence",tpm:"evidence",deg:"evidence",deseq2:"evidence",edger:"evidence",moderated:"evidence"
  };
  async function sendDemo(id){
    const fetchAll=async ids=>Object.fromEntries(await Promise.all(ids.map(async k=>[k,(await demo(k)).text])));
    if(["genome","annotation"].includes(id)){
      const d=await fetchAll(["genome","annotation"]);
      return GenomeQC.accept("genome",[new File([d.genome],"NC_037304.1.fa"),new File([d.annotation],"NC_037304.1.gff3")],notice());
    }
    if(["tree","families"].includes(id)){
      const d=await fetchAll(["tree","families"]);
      return EvolutionInputs.loadFormat(d.tree,d.families,notice());
    }
    if(["loci","members","depth","expression","linked_deg"].includes(id)){
      const d=await fetchAll(["depth","expression"].includes(id)?["depth","expression"]:[id]);
      return Loci.loadDraft(Object.fromEntries(Object.entries(d).map(([k,v])=>[k==="linked_deg"?"deg":k,{name:`${k}.tsv`,text:v}])));
    }
    if(["counts","design"].includes(id)){
      const d=await fetchAll(["counts","design"]);
      await post("/formats/counts",{text:d.counts,design:d.design,unit:"counts"});
      return Research.accept("rna",{primary:d.counts,secondary:d.design,format_only:true});
    }
    if(["assembly","family","pan"].includes(id))return Research.accept(id,{primary:(await demo(id)).text,
      ...(id==="pan"?{matrix_type:"presence"}:{}),format_only:true});
    if(["module","edges"].includes(id)){
      const d=await fetchAll(["module","edges"]);
      return Research.accept("network",{primary:d.module,secondary:d.edges,format_only:true});
    }
    if(id==="tpm"){
      const rows=(await demo(id)).text.trim().split(/\r?\n/).map(r=>r.split("\t"));
      const missing=rows[0].slice(1).filter((_,i)=>rows.slice(1).some(r=>!/^\d/.test(r[i+1])));
      const body=rows.map(r=>r.filter((_,j)=>!j||!missing.includes(rows[0][j])).join("\t")).join("\n");
      return Evidence.openLinked({matrix:{text:body,unit:"TPM"},calculate:false,
        note:[notice(),L("缺值样本已排除","Samples with missing values excluded"),missing.join(", "),"TPM"].join(" · ")});
    }
    if(targets[id]==="evidence"){
      const d=await fetchAll(["deseq2","edger","moderated","cpm"]);
      const fits=[{label:"DESeq2",text:d.deseq2},{label:"edgeR",text:d.edger},{label:"moderated",text:d.moderated}];
      return Evidence.openLinked({fits,matrix:{unit:"CPM",text:d.cpm},note:notice()+" · GSE289280 · WT 45 d / 25 d · CPM",calculate:false});
    }
  }
  function mount(root,module){
    if(!root)return;
    root.className="cv";
    root.dataset.lang=state.lang;
    // File and draft inputs are local to this inspector, not the enclosing module.
    root.onchange=root.oninput=e=>e.stopPropagation();
    root.innerHTML=`<details class="cv-formats" data-module-id="${esc(module)}"><summary>${L("输入格式与 Demo","Input formats & demos")}<span>${L("字段 · 预览 · 下载 · 载入 · 校验","Fields · preview · download · load · validate")}</span></summary>
      <div data-ui></div></details>`;
    const details=root.querySelector("details"),ui=root.querySelector("[data-ui]");
    let ready=false;
    details.ontoggle=async()=>{
      if(!details.open||ready)return;
      ready=true;ui.textContent=L("读取格式…","Reading formats…");
      try{
        const all=await catalog(),entries=all.filter(spec=>spec.module===module||
          (module==="Evidence"&&["cpm","tpm","deg"].includes(spec.id)));
        setup(ui,module,entries);
      }catch(e){ready=false;ui.textContent=e.message;}
    };
  }
  function setup(ui,module,entries){
    let current,epoch=0;
    const Q=s=>ui.querySelector(s),q=k=>Q(`[data-cv="${k}"]`);
    ui.innerHTML=`<div class="cv-bar"><select aria-label="${L("输入类型","Input type")}" data-format>${entries.map(r=>option(r.id,title(r.title),selected.get(module))).join("")}</select>
      ${B("preview",L("预览","Preview"))}
      <a class="btn secondary small" data-download download>${L("下载样例","Download sample")}</a>
      ${B("load",L("载入示例","Load example"))}
      ${B("use",L("带入工作区","Open in workspace"))}</div>
      <div data-desc></div><div data-state role="status" hidden></div><div data-preview></div>
      <details data-draft><summary>${L("输入草稿与格式校验","Draft & format checks")}</summary>
        <p class="cv-caption" data-origin></p>
        <div class="cv-bar"><input type="file" data-user-file aria-label="${L("选择 UTF-8 文件","Select UTF-8 file")}"><small>UTF-8 · ≤48 MiB</small></div>
        <textarea data-edit rows="7" aria-label="${L("输入草稿","Draft text")}" spellcheck="false"></textarea>
        <div data-paired>${field(L("可选样本设计 TSV，与原始计数列逐一匹配","Optional design TSV, matched to count columns"),`<textarea data-design rows="3"></textarea>`)}</div>
        <div class="cv-bar"><select data-unit aria-label="${L("输入单位","Input unit")}">${["counts","TPM","CPM"].map(unit=>option(unit,unit)).join("")}</select>
        ${B("validate",L("校验草稿","Validate draft"),"primary small")}${B("clear",L("清空","Clear"))}</div>
      </details>`;
    const draft=Q("[data-draft]"),edit=Q("[data-edit]"),design=Q("[data-design]"),unit=Q("[data-unit]");
    const feedback=Q("[data-state]"),preview=Q("[data-preview]"),sel=Q("[data-format]");
    function save(origin){
      drafts.set(current.id,{text:edit.value,design:design.value,unit:unit.value,origin:origin??Q("[data-origin]").textContent});
      Q("[data-origin]").textContent=drafts.get(current.id).origin;
    }
    function reset(){
      ++epoch;current=entries.find(r=>r.id===sel.value);
      if(!current)return;
      selected.set(module,current.id);
      const {id,fields,source,selection,meaning,key,file:available}=current;
      const saved=drafts.get(id);
      edit.value=saved?.text||"";design.value=saved?.design||"";draft.open=!!saved?.text;
      unit.hidden=!["counts","TPM","CPM"].includes(current.unit);
      unit.value=saved?.unit||current.unit;Q("[data-paired]").hidden=id!=="counts";
      Q("[data-origin]").textContent=saved?.origin||"";
      Q("[data-user-file]").value="";
      Q("[data-desc]").innerHTML=`<p class="cv-note">${esc(title(meaning))} ${current.unit?`<strong>· ${esc(current.unit)}</strong>`:""}</p>
        ${current.id_fields?`<div class="cv-mono">${esc(current.id_fields.join(" / "))} · ${fields.length?esc(fields.join(" · ")):L("数值特征列","Numeric features")}</div>`:
          fields.length?`<div class="cv-mono">${esc(fields.join(" · "))}</div>`:""}
        ${current.optional?.length?`<p class="cv-caption">${L("可选或条件字段","Optional or conditional")} · ${esc(current.optional.join(" · "))}</p>`:""}
        ${key.length?`<p class="cv-caption">${L("唯一键","Unique key")} · ${esc(key.join(" + "))}${current.repeat_key?" · "+L("重复记录另加 ","Repeated rows also require ")+esc(current.repeat_key):""}</p>`:""}
        ${available?`<p class="cv-caption">${esc(source)} · ${esc(selection)}</p><div class="cv-feedback cv-warn">${notice()}</div>`:
          `<p class="cv-caption">${L("此格式暂无本机案例，可校验自己的输入。","No local example for this format. Validate your own inputs below.")}</p>`}
        ${["counts","design","tpm","cpm","deg"].includes(id)?`<p class="cv-caption">${L("差异拟合只接受非负整数原始计数及匹配的样本设计。TPM 与 CPM 仅用于表达展示，不可相互替代。","Fit only nonnegative integer raw counts with a matched design. TPM and CPM are distinct display units.")}</p>`:""}
        ${["proteins","profile","orthologs"].includes(id)?`<p class="cv-caption">${L("这是联合项目的单项格式。完整分析还需物种标识和配套序列，见联合分析中的完整案例 ZIP。","One project component. Full analysis requires taxon identities and matching sequences. See the comparative workflow example ZIP.")}</p>`:""}`;
      Q("[data-download]").href=file("format/"+id);Q("[data-download]").hidden=!available;
      q("preview").hidden=q("load").hidden=!available;q("use").hidden=!available||!targets[id];
      msg(feedback,"");preview.replaceChildren();
    }
    function render(info){
      preview.innerHTML=`<p class="cv-caption">${Number(info.records)} ${L("条记录","records")} · ${esc(info.unit||current.kind)} · ${info.warning_count} ${L("条提示","warnings")}</p>
        <pre tabindex="0">${esc(info.preview.join("\n"))}</pre>
        ${info.warnings.length?`<div class="cv-feedback cv-warn">${esc(info.warnings.join("\n"))}</div>`:""}`;
    }
    async function act(action){
      const id=current.id,stamp=++epoch;msg(feedback,"");preview.replaceChildren();
      if(action==="clear"){drafts.delete(id);reset();return;}
      if(action==="use"){await sendDemo(id);return;}
      if(action==="load"&&edit.value&&!confirm(L("替换当前格式草稿？","Replace this format draft?")))return;
      const local=action==="validate";
      const info=local?await post("/formats/"+id,{text:edit.value,unit:unit.hidden?current.unit:unit.value,design:id==="counts"?design.value:""}):
        await get("/formats/"+id+(action==="load"?"?full=true":""));
      if(stamp!==epoch)return;
      if(action==="load"){
        const designText=id==="counts"?(await demo("design")).text:"";
        if(stamp!==epoch)return;
        edit.value=info.text;design.value=designText;unit.value=current.unit;draft.open=true;
        save(current.file+" · "+notice());
      }
      render(info);
      msg(feedback,local?L("结构校验通过，未执行拟合。","Format validated. No fit run."):action==="load"?L("已载入输入草稿。","Loaded into the input draft."):"","ok");
    }
    sel.onchange=reset;
    Q("[data-user-file]").onchange=async e=>{
      const file=e.target.files[0];if(!file)return;
      const stamp=++epoch;
      try{
        const text=await read(file);if(stamp!==epoch)return;
        edit.value=text;design.value="";save(file.name);preview.replaceChildren();msg(feedback,"");
      }catch(err){msg(feedback,err.message,"error");}
    };
    for(const el of [edit,design,unit])el.oninput=()=>{++epoch;save(L("已编辑","Edited"));msg(feedback,"");preview.replaceChildren();};
    ui.addEventListener("click",e=>{
      const b=e.target.closest("[data-cv]");if(!b)return;
      b.disabled=true;
      act(b.dataset.cv).catch(err=>msg(feedback,err.message,"error")).finally(()=>b.disabled=false);
    });
    reset();
  }
  window.InputFormats={mount,catalog};
})();
