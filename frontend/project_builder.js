"use strict";
// Build one data-only File and keep that exact blob selected until an input changes.
window.ProjectBuilder=(()=>{
  const {tr:L,get,msg,field,option,metrics,read}=ComparativeUI;
  const node=(root,key)=>root.querySelector(`[data-pb="${key}"]`);
  const all=(root,selector)=>[...root.querySelectorAll(selector)];
  const action=(key,text,extra="secondary small")=>`<button type="button" class="btn ${extra}" data-pb="${key}">${text}</button>`;
  const text=(key,label,attrs="")=>field(label,`<input type="text" data-pb="${key}" maxlength="256" autocomplete="off" ${attrs}>`);
  const pick=(key,label,accept=".tsv,.txt")=>field(label,`<input type="file" data-pb="${key}" accept="${accept}">`);
  const select=(key,label,items)=>field(label,`<select data-pb="${key}">${items.map(([k,v])=>option(k,v,"")).join("")}</select>`);
  const value=(root,k,optional=false)=>{
    const input=node(root,k),s=input.value.trim();
    if(!s&&!optional){
      input.closest("details")?.setAttribute("open","");input.focus();
      throw Error(L("请填写或选择","Complete")+" · "+input.closest("label").querySelector("span").textContent);
    }
    if(/[\t\r\n\0]/.test(s))throw Error(L("每格只填一个值","Enter a single value per field")+" · "+k);
    return s;
  };
  function chosen(root,k){
    const f=node(root,k).files[0];
    if(!f)throw Error(L("尚未选择文件","Missing file")+" · "+node(root,k).closest("label").querySelector("span").textContent);
    if(f.size===0||f.size>2*1024**3)throw Error(L("空文件或超过 2 GiB","Empty or larger than 2 GiB")+" · "+f.name);
    return f;
  }
  async function gzip(file){
    const [a,b]=new Uint8Array(await file.slice(0,2).arrayBuffer());
    if(a===31&&b===139)return file;
    if(!window.CompressionStream)throw Error(L("当前浏览器需要先将 FASTA / GFF3 压成 .gz","Supply gzipped FASTA / GFF3 on this browser"));
    const result=await new Response(file.stream().pipeThrough(new CompressionStream("gzip"))).blob();
    if(result.size>512*1024**2)throw Error(L("压缩后的单个文件超过 512 MiB","One compressed file exceeds 512 MiB"));
    return result;
  }
  const labels=()=>({
    code:L("材料代码","Material code"),accession:L("材料名称","Accession"),species:L("物种","Species"),
    assembly_version:L("组装版本","Assembly version"),annotation_version:L("注释版本","Annotation version"),
    gene_id:L("基因 ID","Gene ID"),transcript_id:L("转录本 ID","Transcript ID"),family:L("家族","Family"),
    group_id:L("同源群","Homology group"),locus_id:L("位点 ID","Locus ID"),subgenome:L("亚基因组","Subgenome"),
    query_id:L("蛋白 ID","Protein ID"),seqid:L("参考序列名","Sequence ID"),start:L("起点","Start"),end:L("终点","End"),
    source:L("证据来源","Evidence source"),event:L("独立事件","Independent event"),evidence:L("证据说明","Evidence"),
    cds:"CDS",protein:L("蛋白序列","Protein"),promoter:L("启动子序列","Promoter")
  });
  const sections={
    absence:["code","locus_id","subgenome","query_id","seqid","start","end"],
    haplotype:["code","locus_id","gene_id","transcript_id"],sv:["gene_id"],
    micro:["code","gene_id","family"],homology:["code","gene_id","group_id"]
  };
  const extras={absence:["gene_id","event","source","evidence"],haplotype:["cds","protein","promoter"],sv:["family"]};
  function showTable(t){
    const row=(values,tag)=>`<tr>${values.map(v=>`<${tag}>${esc(String(v??"NA"))}</${tag}>`).join("")}</tr>`;
    return `<h4>${esc(t.name)} · ${t.rows} ${L("行","rows")}</h4><div class="pb-table"><table class="cv-table"><thead>${row(t.columns,"th")}</thead>
      <tbody>${t.values.map(v=>row(v,"td")).join("")}</tbody></table></div>`;
  }
  function render(data){
    const names={materials:L("材料","Materials"),targets:L("目标","Targets"),queries:L("查询蛋白","Proteins"),pairs:L("候选对","Candidate pairs"),
      variants:L("变异","Variants"),samples:L("样本","Samples")};
    return metrics(Object.entries(data.counts).map(([k,v])=>[names[k]||k,v]))+
      data.warnings.map(w=>`<p class="cv-note">${esc(w)}</p>`).join("")+
      `<details open><summary>project.json</summary><pre class="cv-wrap">${esc(JSON.stringify(data.project,null,2))}</pre></details>
      <p class="cv-caption">${L("每表最多预览前 10 行，长字段截断显示。下载可保留全部输入。","Up to 10 rows per table. Long fields are shortened here. Save the ZIP for full inputs.")}</p>
      ${data.tables.map(showTable).join("")}<p class="cv-caption pb-hash">SHA-256 · ${esc(data.sha256)}</p>`;
  }
  function mount(root,{config,clear,startEdit,selectProject,run}){
    const el=k=>node(root,k),names=labels();
    const minimum=()=>task==="absence"?1:2;
    const materials=()=>all(root,"[data-material]");
    const direct=()=>task==="haplotype"&&el("mode").value==="direct";
    const rows=k=>all(root,`[data-row="${k}"]`);
    let task="",serial=0,materialId=0,file=null,digest="",querySerial=0;
    function invalidate(settingsOnly=false){
      ++serial;
      if(!el("preview"))return;
      const wasReady=Boolean(file)||el("preview").disabled;
      el("preview").disabled=false;
      el("output").replaceChildren();el("actions").hidden=true;
      if(file)clear(file,settingsOnly);
      file=null;digest="";
      msg(el("status"),wasReady?L("输入已变更，请重新校验。","Inputs changed. Preview again."):"");
    }
    function refresh(){
      const choices=materials().map(m=>[m.dataset.material,value(m,"code",true)||"—"]);
      for(const control of all(root,"select[data-material-ref]")){
        const old=control.value||control.dataset.selected;
        control.innerHTML=option("",L("选择材料","Choose material"),"")+choices.map(([key,s])=>option(key,s,old)).join("");
        delete control.dataset.selected;
      }
      for(const m of materials())node(m,"remove").disabled=materials().length<=minimum();
      for(const n of all(root,"[data-genomic]"))n.hidden=direct();
      for(const n of all(root,"[data-direct]"))n.hidden=!direct();
      for(const s of all(root,"[data-editor]")){
        const mode=node(s,"input").value;
        node(s,"inline").hidden=mode!=="manual";
        node(s,"import").hidden=mode!=="file";
      }
    }
    const reference=(k,label,key="")=>field(label,`<select data-pb="${k}" data-material-ref data-selected="${key}"></select>`);
    function cell(k,key=""){
      if(k==="code")return reference("code",names.code,key);
      if(k==="event")return select(k,names.event,[["",L("无","None")],["independent_deletion",L("独立缺失变异","Independent deletion")],
        ["assay_absence",L("实验核实缺失","Assay absence")],["syntenic_deletion",L("共线缺失","Syntenic deletion")]]);
      if(["cds","protein","promoter"].includes(k))return field(names[k],`<textarea data-pb="${k}" rows="2" spellcheck="false" maxlength="30003"></textarea>`);
      return text(k,names[k],k==="query_id"?'list="pb-proteins"':["start","end"].includes(k)?'inputmode="numeric"':"");
    }
    function appendRow(k,key){
      const section=root.querySelector(`[data-editor="${k}"]`);
      const chosenKey=key||materials()[rows(k).length]?.dataset.material||"";
      const extra=(extras[k]||[]).map(c=>cell(c)).join("");
      const optional=extra?`<details><summary>${L("可选字段","Optional fields")}</summary><div class="cv-fields">${extra}</div></details>`:"";
      node(section,"body").insertAdjacentHTML("beforeend",`<div class="pb-row" data-row="${k}">
        <div class="cv-fields">${sections[k].map(c=>cell(c,chosenKey)).join("")}</div>
        ${k==="haplotype"?`<div data-direct class="cv-fields">${extra}</div>`:optional}
        ${action("remove",L("移除此行","Remove row"),"plain small")}</div>`);
    }
    function appendMaterial(){
      if(materials().length>=(task==="haplotype"?128:26))throw Error(L("已达材料上限","Material limit reached"));
      const key=String(++materialId),code=materialId<=26?String.fromCharCode(64+materialId):"M"+key;
      el("materials").insertAdjacentHTML("beforeend",`<div class="pb-row" data-material="${key}">
        <div class="cv-fields">${text("code",names.code,`value="${code}"`)}
        ${["accession","species","assembly_version","annotation_version"].map(c=>text(c,names[c])).join("")}</div>
        <div data-genomic class="cv-fields">${pick("gff",L("注释 · GFF3","Annotation · GFF3"),".gff,.gff3,.gz")}
        ${task==="micro"?"":pick("fna",L("组装 · FASTA","Genome · FASTA"),".fna,.fa,.fasta,.gz")}</div>
        ${action("remove",L("移除此材料","Remove material"),"plain small")}</div>`);
      appendRow(task,key);
      if(task==="micro")appendRow("homology",key);
      refresh();
    }
    function editor(k,title){
      const options=[["manual",L("在线填写","Enter rows")],["file",L("选择 TSV","Select TSV")]];
      if(k==="sv")options.unshift(["all",L("全部注释基因","All annotated genes")]);
      return `<section data-editor="${k}">${select("input",title,options)}
        <div data-pb="inline"><div data-pb="body"></div>${action("add-row",L("＋ 添加一行","＋ Add row"))}</div>
        <div data-pb="import">${pick("tsv",title)}<p class="cv-caption">${sections[k].join(" · ")}
        ${k==="haplotype"?'<span data-direct> · cds [protein · promoter]</span>':extras[k]?" ["+extras[k].join(" · ")+"]":""}</p></div></section>`;
    }
    function setTask(next){
      if(task===next)return;
      invalidate();task=next;materialId=0;querySerial++;
      root.replaceChildren();root.hidden=!["sv","absence","haplotype","micro"].includes(task);
      if(root.hidden)return;
      const sv=task==="sv",hap=task==="haplotype",missing=task==="absence",micro=task==="micro";
      const source=text("source",L("数据来源","Data source"));
      const info=sv?L("使用同一组装的注释和已检出的变异。VCF 的 ##reference 须与组装版本一致。","Use matching annotation and existing variant calls. Match the VCF ##reference exactly."):
        L("代码用字母开头，最多 12 个英文字母、数字或下划线。可选原始或 gzip 压缩的组装与注释。","Start each code with a letter, using up to 12 ASCII letters, digits or underscores. Raw or gzipped genomes and annotations are accepted.");
      root.innerHTML=`<details class="pb-wizard"><summary>${L("材料与文件向导 · 本机建立项目","Project wizard · start with local files")}</summary>
        <p class="cv-note">${L("本机校验通过后才可从向导提交。已有 ZIP 也可直接在下方选择。","Preview locally before submitting from this wizard. Existing ZIPs can be selected below.")}</p>
        <h3>1 · ${sv?L("参考与事件","Reference and calls"):L("材料与文件","Materials and files")}</h3>
        <p class="cv-caption">${info}</p>
        ${sv?`<div class="cv-fields">${text("assembly",L("参考组装版本","Assembly version"))}${source}
          ${pick("annotation",L("注释 · GFF3","Annotation · GFF3"),".gff,.gff3,.gz")}${pick("variants",L("变异 · VCF / BED","Variants · VCF / BED"),".vcf,.bed,.gz")}</div>`:
          `${hap?`<div class="cv-fields">${select("mode",L("序列来源","Sequence input"),[["direct",L("已有 CDS","Direct CDS")],["genomic",L("按基因与转录本提取","Extract genomic CDS")]])}
            ${source}${reference("reference",L("参考材料","Reference"),"1")}</div>`:""}
          <div data-pb="materials"></div><div class="cv-bar">${action("add-material",L("＋ 添加材料","＋ Add material"))}
          ${action("copy",L("用首份物种与版本填补空格","Fill empty species and versions from first"))}</div>
          ${missing?pick("queries",L("参考蛋白 FASTA · 至少 15 aa","Protein FASTA · ≥15 aa"),".faa,.fa,.fasta,.txt")+'<datalist id="pb-proteins"></datalist>':""}`}
        <h3>2 · ${L("目标与配套表","Targets and supporting tables")}</h3>
        <p class="cv-caption">${missing?L("坐标从 1 开始，两端都计入。序列名、起点和终点同时留空会检索整个组装。仅在已获独立证据时填写缺失事件、来源和说明。","Use 1-based closed intervals. Omit sequence, start and end together for a whole-genome search. Enter absence events only with independent evidence and its source."):
          micro?L("每个目标均须在同源表中。为侧翼基因提供同源标签以比较顺序。","Map all targets in the homology table. Include neighboring genes to compare order."):
          hap?L("同一物种，每位点每材料一行。缺测基因与转录本填 NA。CDS 请包括起止密码子，蛋白和启动子可留空。","Use one species and one row per accession per locus. Use NA for missing gene/transcript pairs. Include start and stop codons in CDS. Protein and promoter are optional."):
          L("BED 用 0 基半开区间。VCF 有样本列时不要另传基因型表。","Use 0-based half-open BED. Omit a separate genotype table if VCF has samples.")}</p>
        ${editor(task,L("目标表","Target table"))}
        ${micro?editor("homology",L("同源表","Homology map")):""}
        ${sv||hap?`<div class="cv-fields">${sv?pick("genotypes",L("基因型 · 可选","Genotypes · optional"))+pick("expression",L("表达 · 可选","Expression · optional")):
          pick("traits",L("表型 · 可选","Traits · optional"))+pick("motifs",L("基序 · 可选","Motifs · optional"))}</div>`:""}
        <h3>3 · ${L("检查并提交","Check and submit")}</h3>
        <div class="cv-bar">${action("preview",L("生成项目并在本机校验","Build and check locally"))}<small>ZIP ≤ 512 MiB</small></div>
        <div data-pb="status" role="status" hidden></div><div data-pb="output"></div>
        <div data-pb="actions" class="cv-bar" hidden>${action("run",L("提交已校验项目","Submit checked project"),"primary")}
        ${action("save",L("保存输入 ZIP","Save input ZIP"))}</div></details>`;
      if(sv){appendRow(task);refresh();}
      else for(let i=0;i<minimum();i++)appendMaterial();
    }
    function table(k,taxa){
      const section=root.querySelector(`[data-editor="${k}"]`);
      const mode=node(section,"input").value;
      if(mode==="file")return chosen(section,"tsv");
      if(mode==="all")return;
      if(!rows(k).length)throw Error(L("至少需要一行","Supply at least one row")+" · "+k);
      const fields=[...sections[k]];
      if(k==="haplotype"&&direct())fields.push("cds");
      for(const c of extras[k]||[]){
        if(k==="haplotype"&&(!direct()||c==="cds"))continue;
        if(rows(k).some(r=>value(r,c,true)))fields.push(c);
      }
      const lines=rows(k).map(r=>fields.map(c=>{
        if(c==="code"){
          const code=taxa.get(value(r,c));
          if(!code)throw Error(L("请重新选择材料","Reselect material"));
          return code;
        }
        const opt=k==="absence"&&["seqid","start","end",...extras.absence].includes(c)||
          k==="haplotype"&&(["promoter","protein"].includes(c)||c==="cds"&&value(r,"gene_id")==="NA");
        return value(r,c,opt)||"NA";
      }).join("\t"));
      return new Blob([[fields.join("\t"),...lines,""].join("\n")]);
    }
    async function build(stamp){
      const meta={format:"phytoflow."+task+"/1"},files={},taxa=new Map(),pairs=[];
      if(task==="sv"){
        meta.assembly=value(root,"assembly");meta.source=value(root,"source");
        const v=chosen(root,"variants"),a=chosen(root,"annotation"),match=v.name.match(/\.(vcf|bed)(\.gz)?$/i);
        if(!match)throw Error(L("选择 VCF 或 BED（可压缩为 .gz）","Choose VCF or BED, optionally .gz"));
        files["variants"+match[0].toLowerCase()]=v;
        files["annotation.gff3"+(/\.gz$/i.test(a.name)?".gz":"")]=a;
      }else{
        meta.species=materials().map(m=>{
          const t=Object.fromEntries(["code","accession","species","assembly_version","annotation_version"].map(k=>[k,value(m,k)]));
          if(!/^[a-zA-Z][a-zA-Z0-9_]{0,11}$/.test(t.code)||[...taxa.values()].some(c=>c.toLowerCase()===t.code.toLowerCase()))
            throw Error(L("代码不合法或重复","Invalid or duplicate code")+" · "+t.code);
          taxa.set(m.dataset.material,t.code);
          if(!direct()){
            pairs.push([t.code+".gff.gz",chosen(m,"gff")]);
            if(task!=="micro")pairs.push([t.code+".fna.gz",chosen(m,"fna")]);
          }
          return t;
        });
        if(task==="haplotype"){meta.source=value(root,"source");meta.reference=taxa.get(value(root,"reference"));}
        if(task==="absence")files["queries.faa"]=chosen(root,"queries");
        if(task==="micro")files["homology.tsv"]=table("homology",taxa);
      }
      const t=table(task,taxa);
      if(t)files[direct()?"sequences.tsv":"targets.tsv"]=t;
      for(const k of ["motifs","traits","genotypes","expression"]){
        if(el(k)?.files[0])files[k+".tsv"]=chosen(root,k);
      }
      files["project.json"]=new Blob([JSON.stringify(meta,null,2)+"\n"]);
      for(const [name,raw] of pairs){
        if(stamp!==serial)return;
        files[name]=await gzip(raw);
      }
      if(stamp===serial)return VariantProject.archive(files,task);
    }
    async function preview(){
      invalidate();clear();
      const stamp=serial,url="/project-builder/preview?"+new URLSearchParams({task,...config()});
      el("preview").disabled=true;
      msg(el("status"),L("正在本机整理和核对文件…","Preparing and checking local files…"));
      try{
        const blob=await build(stamp);
        if(stamp!==serial)return;
        const data=await get(url,{method:"POST",headers:{"Content-Type":"application/octet-stream"},body:blob});
        if(stamp!==serial||!root.isConnected)return;
        if(!data.ready||data.bytes!==blob.size||data.task!==task)throw Error(L("预览与输入不符","Preview does not match inputs"));
        el("output").innerHTML=render(data);
        file=blob;digest=data.sha256;selectProject(file);el("actions").hidden=false;
        msg(el("status"),L("检查通过。请复核材料与目标，确认后提交。","Checks passed. Review the materials and targets, then submit."));
      }catch(e){if(stamp===serial)msg(el("status"),e.message,"error");}
      finally{if(stamp===serial)el("preview").disabled=false;}
    }
    root.addEventListener("click",async e=>{
      const btn=e.target.closest("button[data-pb]");if(!btn)return;
      try{
        const key=btn.dataset.pb;
        if(key==="preview")return await preview();
        if(key==="save"){if(file)await Story.download(file,file.name);return;}
        if(key==="run"){if(file)run();return;}
        startEdit();invalidate();
        if(key==="add-material")appendMaterial();
        if(key==="add-row")appendRow(btn.closest("[data-editor]").dataset.editor);
        if(key==="copy"){
          const [first,...rest]=materials();
          for(const m of rest)for(const k of ["species","assembly_version","annotation_version"]){
            if(!node(m,k).value.trim())node(m,k).value=node(first,k).value;
          }
        }
        if(key==="remove")btn.closest(".pb-row").remove();
        refresh();
      }catch(e){msg(el("status"),e.message,"error");}
    });
    root.addEventListener("input",e=>{
      startEdit();invalidate();
      if(e.target.matches("[data-material] [data-pb='code'],[data-pb='input'],[data-pb='mode']"))refresh();
    });
    root.addEventListener("change",async e=>{
      startEdit();invalidate();
      if(e.target!==el("queries"))return;
      const list=root.querySelector("datalist"),stamp=++querySerial;
      list.replaceChildren();
      if(!e.target.files[0])return;
      try{
        const fasta=await read(e.target.files[0],8);
        if(stamp===querySerial)for(const m of fasta.matchAll(/^>([^\s]+)/gm)){
          list.append(new Option(m[1],m[1]));if(list.options.length>=1000)break;
        }
      }catch(err){if(stamp===querySerial)msg(el("status"),err.message,"error");}
    });
    return {setTask,invalidate,digestFor:blob=>file&&file===blob?digest:""};
  }
  return {mount};
})();
