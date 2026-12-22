/* Local files, tool jobs and data-only imports for genome evolution. */
(() => {
  "use strict";
  const {E,S,V,L,post,upload,tracked,adopt,busy,dialog,btn,ib,field,input,select,options,muted,notice,tag,
    saveFile,closeDialog,root,message,subhead,number}=window.Evolution.inputs;
  const engines={wgdi:"WGDI",ml:"IQ-TREE 2",dates:"MCMCTree",cafe:"CAFE5"};
  let draft=new Map(), editing=false, serial=0, jobData=null, receipts=[], coordinateFile=null, tracePair=null, clockB=null, fitB=null;
  const fitFiles=["cafe","report","changes","counts","tests"];
  const roundId=()=>`ex-auto-${++serial}`;
  const attached=new WeakMap(),uploaded=new WeakMap();
  const mib=1024*1024;
  const size=n=>n>=mib?(n/mib).toFixed(1)+" MiB":Math.ceil(n/1024)+" KiB";
  function slot(key,title,orig="",hint=""){
    const file=draft.get(orig);
    return `<div class="ex-slot" data-slot="${esc(key)}" data-token="${esc(orig)}">
      <div class="ex-slot-title">${esc(title)}</div>
      <div class="ex-filebar"><label class="ex-choose ${file?"has-file":""}">
        <input type="file" aria-label="${esc(title)}"><span title="${esc(file?.name||hint)}">${esc(file?.name||hint||L("选择文件或拖到这里","Choose or drop a file"))}</span>
      </label>${ib("clear-file",L("移除文件","Remove file"),"close",file?"":"hidden")}</div></div>`;
  }
  function mark(box,f){
    clearCoordinates(box);
    attached.delete(box);
    const label=box.querySelector("span");
    const choice=box.querySelector("label");
    const x=box.querySelector("button");
    box.dataset.token="";
    label.textContent=f?f.name:L("选择文件或拖到这里","Choose or drop a file");
    label.title=f?f.name+" · "+size(f.size):"";
    choice.classList.toggle("has-file",!!f);x.hidden=!f;
  }
  root.addEventListener("change",ev=>{
    const b=ev.target.closest(".ex-slot");
    if(b&&ev.target.files?.length)mark(b,ev.target.files[0]);
    if(ev.target.id==="ex-self"){
      root.querySelectorAll(".ex-task-inputs [data-slot^='b.'],#ex-format-b").forEach(x=>x.hidden=ev.target.checked);
      clearCoordinates(ev.target);
    }
    if(ev.target.matches("[data-field^=format_]"))clearCoordinates(ev.target);
    if(ev.target.id==="ex-destination"){
      const remote=!!ev.target.value;
      $("ex-remote-options").hidden=!remote;
      $("ex-local-run").hidden=remote;
      $("ex-remote-run").hidden=!remote;
      probe=null;$("ex-env").innerHTML="";
    }
    if(ev.target.id==="ex-bin-dir"){probe=null;$("ex-env").innerHTML=""}
  });
  const dropped=ev=>ev.target.closest(".ex-slot");
  root.addEventListener("dragover",ev=>{
    if(!dropped(ev))return;
    ev.preventDefault();dropped(ev).classList.add("is-drop");
  });
  root.addEventListener("dragleave",ev=>dropped(ev)?.classList.remove("is-drop"));
  root.addEventListener("drop",ev=>{
    ev.preventDefault();
    const box=dropped(ev);
    if(!box||E.processing)return;
    box.classList.remove("is-drop");
    if(ev.dataTransfer.files.length!==1)return message(L("请每次选择一个文件。","Drop a single file."),true);
    const i=box.querySelector("input");
    i.files=ev.dataTransfer.files;mark(box,i.files[0]);
  });
  const copyBatchFiles=side=>Array.from($("ex-gene-"+side)?.files||[]);
  function copyBatchPlan(){
    const first=copyBatchFiles("a"),second=copyBatchFiles("b");
    if(!first.length)throw Error(L("先选择 A 组基因树。","Choose the trees for A first."));
    if(first.length+second.length>1024||[...first,...second].reduce((n,f)=>n+f.size,0)>12*mib)
      throw Error(L("请分批处理。每批总计最多 1,024 棵树和 12 MiB。","Use up to 1,024 trees and 12 MiB per panel."));
    function index(files,side){
      const out=new Map();
      for(const f of files){
        const id=f.name.match(/^(OG\d+)(?:_tree)?\.(?:txt|tre|nwk|newick|treefile)$/i)?.[1];
        if(!id)throw Error(f.name+L(" · 无法识别 OG 文件名。请改用 TSV。"," · Cannot identify the OG. Use TSV instead."));
        if(out.has(id))throw Error(side+" · "+id+L(" · 同一个 OG 有多个文件。"," · More than one file for this OG."));
        out.set(id,f);
      }
      return out;
    }
    const a=index(first,"A"),b=index(second,"B");
    if(b.size){
      const missing=Array.from(a.keys()).filter(k=>!b.has(k)),extra=Array.from(b.keys()).filter(k=>!a.has(k));
      if(missing.length||extra.length)throw Error(L("无法完整配对，请核对选择或用 TSV。","Unmatched OGs. Review selections or use TSV.")+
        " A only · "+missing.length+"  "+missing.slice(0,3).join(" ")+" / B only · "+extra.length+"  "+extra.slice(0,3).join(" "));
    }
    const labels=["a","b"].map(side=>$("ex-gene-name-"+side).value.trim());
    if(!labels[0]||(b.size&&(!labels[1]||labels[0]===labels[1]))||labels.some(k=>/[\r\n\t]/.test(k)||k.startsWith("#")))
      throw Error(L("请使用不同的有效方法名。","Specify distinct method names."));
    return {a,b,labels};
  }
  function previewCopyBatch(){
    const status=$("ex-gene-status"),button=$("ex-merge-trees");
    // This control owns its validity, including after an asynchronous merge.
    delete button.dataset.locked;
    status.textContent="";button.disabled=true;
    if(!(copyBatchFiles("a").length+copyBatchFiles("b").length))return;
    try{
      const {a,b}=copyBatchPlan();
      status.textContent="A · "+a.size+"   B · "+b.size+"   "+(b.size?L("文件名全部匹配，绘图前还会核对每个基因。","All file IDs match. Tips will be checked before plotting."):L("只使用 A 组。","Using A only."));
      button.disabled=false;
    }catch(error){status.textContent=error.message}
  }
  async function mergeCopyBatch(){
    const {a,b,labels}=copyBatchPlan(),lines=["method\tOG\tnewick"];
    const box=$("ex-tree-in").querySelector('[data-slot="copy_trees"]');
    const selected=()=>attached.get(box)||box.querySelector("input").files[0]||box.dataset.token;
    const previous=selected();
    const decoder=new TextDecoder("utf-8",{fatal:true});
    for(const [i,rows] of [a,b].entries()){
      for(const id of Array.from(rows.keys()).sort()){
        const file=rows.get(id);
        const nwk=decoder.decode(await file.arrayBuffer()).trim().replace(/[\r\n\t]+/g," ");
        if(!nwk.endsWith(";")||!nwk.includes("(")||nwk.includes("\0"))throw Error(file.name+L(" · 请核对 Newick。"," · Check Newick syntax."));
        lines.push([labels[i],id,nwk].join("\t"));
      }
    }
    const f=new File([lines.join("\n")+"\n"],"copy_trees.tsv",{type:"text/tab-separated-values"});
    if(f.size>12*mib)throw Error(L("合并结果超过 12 MiB，请缩小选择。","Merged input exceeds 12 MiB. Select fewer trees."));
    if(!box.isConnected||!$("ex-dialog").open)return;
    const now=copyBatchPlan();
    if(selected()!==previous||[a,b].some((old,j)=>{
      const files=j?now.b:now.a;
      return labels[j]!==now.labels[j]||old.size!==files.size||Array.from(old).some(([id,f])=>files.get(id)!==f);
    }))throw Error(L("选择已改变，请重新合并。","Selection changed. Merge again."));
    box.querySelector("input").value="";
    mark(box,f);attached.set(box,f);
    $("ex-gene-a").value=$("ex-gene-b").value="";
    previewCopyBatch();
    $("ex-gene-status").textContent=L("已填入 ","Attached ")+f.name+" · "+(lines.length-1)+L(" 棵树"," trees");
  }
  async function collect(parent,only=null){
    const result={};
    for(const box of parent.querySelectorAll(".ex-slot")){
      if(box.hidden||only&&!only.has(box.dataset.slot))continue;
      const f=attached.get(box)||box.querySelector("input").files[0];
      if(f&&!box.dataset.token){
        if(f.size>48*mib)throw Error(f.name+L(" 超过 48 MiB。大文件请使用服务器任务模板。"," exceeds 48 MiB. Use a server template for larger inputs."));
        message(L("正在读取 ","Reading ")+f.name+" · "+size(f.size));
        const annotation=/^(?:[ab]\.gff|(?:all|b)\.(?:pep|cds))$/.test(box.dataset.slot);
        const record=uploaded.get(f)||await upload("source?name="+encodeURIComponent(f.name)+(annotation?"&annotation=true":""),f);
        uploaded.set(f,record);
        draft.set(record.token,record);
        box.dataset.token=record.token;
      }
      if(box.dataset.token)result[box.dataset.slot]=box.dataset.token;
    }
    return result;
  }
  // A batch fills editable inputs only. Never derive tree roots, dates or outgroup roles from names.
  function matchBatch(files){
    if(!files.length)return;
    if(files.length>180)throw Error(L("每批最多选 180 个文件。","Select at most 180 files per batch."));
    const byName=new Map(files.map(f=>[f.name,f]));
    if(byName.size!==files.length)throw Error(L("存在同名文件，请分批添加。","Duplicate filenames. Add in separate batches."));
    const used=new Set(),pairs=new Map(),tracks=[],other=new Map();
    const remember=(k,v)=>{
      if(!other.has(k))other.set(k,[]);
      other.get(k).push(v);
    };
    const bind=(row,key,f)=>{
      if(!f)return;
      const box=row.querySelector(`[data-slot="${key}"]`);
      if(!box||box.dataset.token||attached.has(box)||box.querySelector("input").files.length)return;
      mark(box,f);attached.set(box,f);used.add(f);
    };
    const match=(id,suffixes)=>suffixes.map(s=>byName.get(id+s)).find(Boolean);
    for(const f of files){
      const name=f.name;
      if(/\.(nw|nwk|newick|tre)$/i.test(name)){remember("tree",f);continue}
      if(/^(N0|Orthogroups\.GeneCount|families)\.tsv$/i.test(name)){remember("orthogroups",f);continue}
      if(/^adjustment_table_.*\.tsv$/i.test(name)){remember("rates",f);continue}
      if(/^species\.tsv$/i.test(name)){remember("species",f);continue}
      if(/^segments\.tsv$/i.test(name)){tracks.push(["",f]);continue}
      const cafe=name.match(/^(?:Base|Gamma)_(report\.cafe|clade_results\.txt|change\.tab|count\.tab|family_results\.txt)$/i);
      if(cafe){
        const aliases={"report.cafe":"report","clade_results.txt":"cafe","change.tab":"changes","count.tab":"counts","family_results.txt":"tests"};
        remember(aliases[cafe[1].toLowerCase()],f);continue
      }
      const track=name.match(/^(.+?)\.(?:ancestor\.txt|chr\.col\.txt|segments\.tsv)$/i);
      if(track){tracks.push([track[1],f]);continue}
      const part=name.match(/^(.+?)\.(blockinfo\.csv|collinearity\.ks|collinearity|ks)$/i);
      if(!part)continue;
      const prefix=part[1],ids=prefix.split(prefix.includes("__")?"__":"_");
      if(ids.length!==2||!ids.every(x=>/^[A-Za-z0-9][A-Za-z0-9_.-]{0,71}$/.test(x)))continue;
      if(!pairs.has(prefix))pairs.set(prefix,{ids,items:new Map()});
      pairs.get(prefix).items.set(part[2].toLowerCase(),f);
    }
    const container=$("ex-pairs");
    if($("ex-tracks").children.length+tracks.length>128)throw Error(L("每个项目至多 128 组核型，请分批核对。","At most 128 karyotype inputs per study."));
    if(container.children.length+pairs.size>48)throw Error(L("每个项目最多 48 组比较，请缩小本批范围。","Up to 48 comparisons per project."));
    const nameList=new Set([...root.querySelectorAll('.ex-pair [data-field="name"]')].map(el=>el.value));
    for(const {ids:[left,right],items} of pairs.values()){
      const col=items.get("collinearity"),csv=items.get("blockinfo.csv");
      const ks=items.get("collinearity.ks")||items.get("ks");
      const primary=(col&&ks?col:csv||col);
      const name=(left+" × "+right).slice(0,60);
      let unique=name,idx=1;
      while(nameList.has(unique))unique=name+" "+(++idx);
      nameList.add(unique);
      container.insertAdjacentHTML("beforeend",pairRow({left,right,name:unique}));
      const row=container.lastElementChild;
      bind(row,"blocks",primary);
      if(!csv||primary!==csv)bind(row,"ks",ks);
      if(primary){
        for(const [j,id] of [left,right].entries()){
          if(j&&right===left)break;
          bind(row,"lens"+(j+1),match(id,[".lens",".sort.lens"]));
          if(primary===col)bind(row,"gff"+(j+1),match(id,[".bed",".gff"]));
        }
        if(row.querySelector("details .has-file"))row.querySelector("details").open=true;
      }
    }
    for(const [species,f] of tracks){
      const box=$("ex-tracks");
      box.insertAdjacentHTML("beforeend",trackRow({species}));
      bind(box.lastElementChild,"file",f);
    }
    const cafeModes=new Set(files.map(f=>f.name.match(/^(Base|Gamma)_(?:report\.cafe|clade_results\.txt|change\.tab|count\.tab|family_results\.txt)$/i)?.[1]?.toLowerCase()).filter(Boolean));
    for(const [k,list] of other){
      if(list.length!==1||cafeModes.size>1&&["report","cafe","changes","counts","tests"].includes(k))continue;
      bind($("ex-tree-in"),k,list[0]);
    }
    if($("ex-tree-in").querySelector(".has-file"))$("ex-tree-in").parentElement.open=true;
    const missed=files.filter(f=>!used.has(f)).map(f=>f.name);
    $("ex-batch-summary").innerHTML=notice(L("已填入","Matched")+" "+used.size+" / "+files.length+"　·　"+
      L("请逐组核对物种顺序、Ks 列、外类群与时间单位。","Check orientation, Ks columns, outgroups and time units."))+
      (missed.length?muted(L("未使用（冲突、重复或文件名无法识别）","Unused (conflict, duplicate or unrecognized)")+"　"+missed.join(" · ")):"");
    const ids=tracks.map(t=>t[0]).filter(Boolean);
    if(ids.length>1){
      const control=$("ex-track-tail");
      const tail=ids[0].match(/[_.-][a-zA-Z0-9]+$/)?.[0];
      if(tail&&ids.every(id=>id.endsWith(tail)&&id!==tail))control.value=tail;
      control.closest("details").open=true;
      trackPreview(false);
    }
  }
  // A reference suffix can be part of a real species ID. Never change one silently.
  function trackPreview(apply){
    const tail=$("ex-track-tail").value.trim();
    const fields=[...root.querySelectorAll('.ex-track [data-field="species"]')].filter(f=>f.value.trim());
    const ids=fields.map(f=>f.value.trim());
    const next=ids.map(x=>tail&&x.endsWith(tail)?x.slice(0,-tail.length).trim():x);
    const changed=ids.filter((x,i)=>x!==next[i]);
    const bad=next.some(x=>!x)||new Set(next).size!==next.length;
    const line=$("ex-track-preview");
    line.textContent=!changed.length?L("例　Arabidopsis_thaliana_ACBK 去掉 _ACBK 后保留完整物种 ID。","Example: remove _ACBK from Arabidopsis_thaliana_ACBK."):
      bad?L("会产生空 ID 或重复 ID，未更改。","An empty or duplicate ID would result. No changes."):
      changed[0]+" → "+next[ids.indexOf(changed[0])]+" · "+changed.length+" / "+fields.length;
    if(!apply||bad||!changed.length)return;
    fields.forEach((field,i)=>{field.value=next[i]});
    $("ex-track-tail").value="";
    line.textContent=L("已更新 ","Updated ")+changed.length+L(" 个核型 ID。请核对树叶名称与色码。"," track IDs. Check tip names and color keys.");
  }
  function pairRow(data={}){
    const text=(k,label,hint)=>field(label,input(roundId(),data[k],"text",`data-field="${k}" required maxlength="64" placeholder="${hint}"`));
    const methods=["ks_NG86","ks_YN00","ks","Ks",["blockinfo",L("BlockInfo 内置值","BlockInfo values")]];
    return `<div class="ex-group ex-pair">
      <div class="ex-line"><h4>${L("物种比较","Comparison")}</h4>${ib("remove-row",L("移除比较","Remove comparison"),"close")}</div>
      <div class="ex-grid ex-four">
      ${text("name",L("比较名称","Series"),"Bra × Bol")}${text("left",L("第一侧 ID","Side 1"),"Bra")}${text("right",L("第二侧 ID","Side 2"),"Bol")}
      ${field(L("Ks 列","Ks column"),`<select data-field="method">${options(methods,data.method||"ks_NG86")}</select>`)}</div>
      <div class="ex-grid">${slot("blocks",L("共线性文件","Blocks"),data.blocks,".collinearity / BlockInfo.csv")}
      ${slot("ks",L("可选 · 基因对 Ks 表","Optional · Ks table"),data.ks,"id1　id2　ks_NG86 …")}</div>
      <details ${data.ks_sample?"open":""}><summary>${L("按区块抽样的 Ks","Block-sampled Ks")}</summary>
      ${slot("ks_sample",L("仅用于 PhytoFlow 抽样任务","Only for PhytoFlow samples"),data.ks_sample,"sample.json")}
      ${muted(L("请使用相同任务的完整 .collinearity、pairs.ks 和 sample.json。未抽中区块仍参与结构分析。","Use the matching full .collinearity, pairs.ks and sample.json. Unsampled blocks stay in structural analyses."))}</details>
      <details ${data.gff1||data.lens1?"open":""}><summary>${L("染色体长度与成员坐标","Chromosome lengths & member coordinates")}</summary>
      <div class="ex-grid">${slot("lens1","A · lens",data.lens1,"chr　bp　genes")}${slot("lens2","B · lens",data.lens2,"chr　bp　genes")}
      ${slot("gff1","A · WGDI / MCScanX",data.gff1,".bed / .gff")}${slot("gff2","B · WGDI / MCScanX",data.gff2,".bed / .gff")}</div>
      ${muted(L("MCScanX 需要坐标。WGDI 可选，补入后可定位未进入锚点的 N0 家族成员。请用规范的基因序号表，勿用原始 GFF3。","Required for MCScanX. Optional for WGDI to locate N0 members beyond anchors. Use normalized ranks, not raw GFF3."))}</details>
      </div>`;
  }
  function trackRow(data={}){
    return `<div class="ex-group ex-track"><div class="ex-line"><h4>${L("核型分段","Chromosome segments")}</h4>
      ${ib("remove-row",L("移除核型","Remove segments"),"close")}</div><div class="ex-grid ex-three">
      ${slot("file",L("分段表","Segments"),data.file,".tsv / .ancestral")}
      ${field(L("单物种 ID（合表留空）","Single ID (blank if combined)"),input(roundId(),data.species,"text",'data-field="species" maxlength="72" placeholder="Bra"'))}
      ${field(L("坐标单位","Coordinates"),`<select data-field="unit">${options([["order",L("基因序号","Gene order")],["bp","bp"]],data.unit||"order")}</select>`)}
      </div></div>`;
  }
  const scaleField=(value,id="ex-scale")=>field(L("每个树长单位对应多少 Ma","Ma per tree unit"),
    input(id,value??"","number",`min="0.000000000001" max="10000000" step="any" placeholder="${L("未知留空，Ma 填 1","Blank if unknown, 1 for Ma")}"`));
  function newData(edit=false,result=null,comparison=false){
    editing=!!(edit&&E.result&&!S().demo);
    const p=editing?JSON.parse(JSON.stringify(E.project)):{name:"",pairs:[],tracks:[]};
    draft=editing?new Map(E.sources):new Map();
    receipts=editing?[...S().receipts]:[];
    const out=!comparison&&result?.outgroups?.length?result.outgroups.join(", "):editing?V().outgroups.join(", "):"";
    let note="";
    if(result){
      if(!comparison)receipts.push(result.receipt);
      const refs={};
      for(const [k,v] of Object.entries(result.files)){draft.set(v.token,v);refs[k]=v.token}
      if(comparison&&result.engine==="cafe"){
        p.family_reference={receipt:result.receipt,label:L("重拟合 B","Fit B")};
        for(const k of fitFiles)p.family_reference[k]=refs[k]||"";
        note=L("已把这次 CAFE5 结果放入 B。A 须覆盖主树全部物种。B 可只保留单系内群，须使用相同的家族定义。","Added CAFE5 fit B. Fit A must cover the full primary tree. B may use a complete rooted subtree. Use the same family definitions.");
      }else if(comparison){
        p.time_reference={...refs,receipt:result.receipt,label:L("方案 B","Clock B"),scale:result.stats.ma_per_unit||null};
        note=L("已把本次时间树设为方案 B，保留主树 A 和原家族结果。请命名方案并分别核对两棵树的时间单位。","Added clock B. The primary tree and family changes are retained. Name this scenario and check both time scales.");
      }else if(result.engine==="wgdi"){
        p.pairs.push({...refs,method:result.parameters.method});
        note=result.parameters.self?
          L("本次运行是自比对。第一侧与第二侧使用相同的物种 ID。","Self-comparison. Use the same species ID on both sides."):
          L("本次运行是种间比较。请按运行时的 A、B 顺序填写不同的物种 ID。","Cross-species comparison. Enter distinct species IDs in A, B order.");
      }else if(result.engine==="ml"){
        p.tree=refs.tree;p.scale=null;
        if(refs.gene_trees)p.gene_trees=refs.gene_trees;
        p.chain1="";p.chain2="";
        note=L("IQ-TREE 2 输出无根树。请在下方指定定根物种。原始枝长和支持度保存在原树中。合并旧项目时须先移除不适用的家族变化表。","The ML tree is unrooted. Specify a rooting split below. The original file preserves lengths and support. Clear earlier CAFE5 inputs when merging.");
      }else if(result.engine==="dates"){
        const linked=editing&&p.tree&&p.root_on?.length&&!p.alt_tree;
        if(linked){p.alt_tree=p.tree;p.alt_root_on=p.root_on}
        p.tree=refs.tree;p.scale=result.calibrations?.length?result.stats.ma_per_unit:null;p.root_on=[];
        p.chain1=refs.chain1||"";p.chain2=refs.chain2||"";
        p.prior1=refs.prior1||"";p.prior2=refs.prior2||"";p.clock_nodes=refs.clock_nodes||"";
        note=L("请用校准点核对时间单位。两条链分别导入，不会混合。","Confirm scale against your calibrations. Chains are imported separately.");
        if(linked)note+=L(" 已保留之前的树与定根设置，可在双树对照中核查。"," Previous tree and rooting split retained for comparison.");
      }else{
        if(!p.tree){p.tree=refs.tree;p.scale=1}
        p.cafe=refs.cafe;p.report=refs.report;p.changes=refs.changes||"";
        p.counts=refs.counts||"";p.tests=refs.tests||"";
        if(!editing||(!p.orthogroups&&!result.stats.excluded_taxa))p.orthogroups=refs.orthogroups||"";
        note=L("将按后代集合绑定计数。保留已有树时，请确认物种、校准和分支长度属于同一次分析。","Counts bind by clade. When keeping your tree, verify taxa, calibration and branch lengths against this run.");
      }
    }
    clockB=p.time_reference||null;
    fitB=p.family_reference||null;
    tracePair=p.chain1&&p.chain2?{tree:p.tree,chain1:p.chain1,chain2:p.chain2,
      prior1:p.prior1||"",prior2:p.prior2||"",clock_nodes:p.clock_nodes||""}:null;
    const header=editing?L("编辑项目数据","Edit project data"):L("导入新项目","Import a project");
    dialog(header,`${note?notice(note):""}
      <form id="ex-project-form" data-compare="${comparison?result.engine:""}"><div class="ex-grid">
        ${field(L("项目名称","Project name"),input("ex-name",p.name||"","text",`maxlength="72" placeholder="${L("比较基因组学","Comparative genomics")}"`))}
        ${field(L("外类群 ID（可多选，逗号分隔）","Outgroup IDs, comma-separated"),input("ex-out-ids",out,"text",'placeholder="Cle, Cpa"'))}</div>
      ${field(L("取样范围或限制 · 随每张图导出","Scope or limitation · printed on every figure"),
        input("ex-scope",p.scope||"","text",`maxlength="126" placeholder="${L("可选，例如仅含最长的 25 条 scaffold","Optional, e.g. the 25 longest scaffolds only")}"`))}
      ${muted(L("至少提供树、比较或核型中的一项。所有文件用相同的物种 ID，UTF-8 文本，单文件 ≤ 48 MiB，项目 ≤ 96 MiB。","Supply a tree, comparison or karyotype. Reuse exact IDs. UTF-8 text only, 48 MiB per file and 96 MiB per study."))}
      <div class="ex-group ex-batch">
        <div class="ex-line">${btn("batch",L("批量匹配文件","Match multiple files"),"open","ex-quiet")}
        <input id="ex-batch-in" type="file" multiple hidden>
        <span>${L("按文件名配对，可逐项更改","Editable file matches")}</span></div>
        ${muted(L("例　Bra_Cle.collinearity、Bra_Cle.collinearity.ks、Bra.lens、Cle.lens、Bra_Bra.blockinfo.csv。物种 ID 含下划线时用双下划线分隔。","Try Bra_Cle.collinearity, Bra_Cle.collinearity.ks, Bra.lens, Cle.lens or Bra_Bra.blockinfo.csv. Use __ between IDs containing underscores."))}
        <div id="ex-batch-summary" role="status"></div>
      </div>
      <details class="ex-group ex-tree-files" ${p.tree||!p.pairs.length&&!p.tracks.length?"open":""}>
        <summary>${L("物种树、家族拷贝与分支变化","Tree, copy numbers & family changes")}</summary>
        <div id="ex-tree-in" class="ex-grid">
        ${slot("tree",L("物种树","Species tree"),p.tree,"Newick / FigTree.tre")}
        ${scaleField(p.scale)}
        ${slot("gene_trees",L("物种 ID 单拷贝树集 · gCF","Single-copy trees · species IDs for gCF"),p.gene_trees,"genes.treefile / locus + newick TSV")}
        ${muted(L("每行一棵以分号结尾的树，或使用两列制表符表格，列名为 locus 与 newick。允许缺物种。每棵树每种至多一条。","One semicolon-terminated tree per line or a TSV with locus and newick. Subsets are allowed. Use at most one tip per taxon."))}
        <details class="ex-group ex-tree-compare" ${p.alt_tree?"open":""}>
          <summary>${L("双树对照 · 检查定根和分支差异","Compare roots and clades")}</summary>
          <div class="ex-grid">
            ${slot("alt_tree",L("对照树","Comparison tree"),p.alt_tree,"Newick / SpeciesTree_rooted.txt")}
            ${field(L("对照树的定根分支（留空沿用原根）","Rooting split for this tree only"),input("ex-alt-root",p.alt_root_on?.join(", ")||"","text",'placeholder="Cpa"'))}
          </div>
          ${muted(L("物种 ID 须与主树完全一致。只比较拓扑，不会移用时间或家族变化。无根树请明确指定定根分支，例如最远外类群 Cpa。","Use exactly the same taxa. Only topology is compared. No dates or family changes are transferred. Set a rooting split for unrooted trees."))}
        </details>
        <details class="ex-group ex-tree-compare" ${clockB?"open":""}>
          <summary>${L("年代对照 · 第二套校准或时钟","Compare dates · alternative calibration or clock")}</summary>
          <div class="ex-grid">
            ${slot("tree_b",L("时间树 B","Time tree B"),clockB?.tree,"FigTree.tre / ultrametric Newick")}
            ${scaleField(clockB?.scale,"ex-b-scale")}
            ${field(L("方案 B 名称","Scenario B name"),input("ex-b-name",clockB?.label||"","text",'maxlength="72" placeholder="Clock B"'))}
            ${clockB?.chain1?`<label class="ex-check"><input id="ex-b-traces" type="checkbox" checked>${L("保留 B 的诊断采样","Keep B diagnostic samples")}</label>`:""}
          </div>
          ${muted(L("与主树使用相同物种，均需设 Ma 比例。只对照完全相同的后代集合。若有 MCMCTree 任务包，请从「读入结果包」选择「作为年代对照」。","Both clocks require the same tips and explicit scales. Only exact descendant sets are compared. For MCMCTree outputs, load the job ZIP and choose Compare dates."))}
        </details>
        ${slot("orthogroups",L("家族拷贝或成员表","Copy numbers or members"),p.orthogroups,"N0.tsv / Orthogroups.GeneCount.tsv / CAFE5")}
        ${muted(L("可单独导入。N0.tsv 可按基因查找。计数表与树叶 ID 要完全一致。若同时提供 CAFE5，会核对同一家族在各末端的计数。","The table works on its own. N0.tsv supports gene lookup. Match all tips. Shared family IDs must agree with CAFE5 tip counts."))}
        ${slot("copy_trees",L("多拷贝基因树 · 基因 ID","Gene-copy trees · gene IDs"),p.copy_trees,"Newick / [method]　OG　newick TSV")}
        ${muted(L("配合 N0.tsv。每个 OG 一到两棵树，用成员 ID 或 物种|基因 标注树叶。双树须使用相同成员。","Requires N0.tsv. Use gene IDs or species|gene. Supply one or two trees per OG with the same members."))}
        <details class="ex-group ex-tree-compare">
          <summary>${L("按 OG 文件名批量配对 · OrthoFinder","Pair trees by OG filename · OrthoFinder")}</summary>
          ${muted(L("可选多份 OG0000001_tree.txt 或 OG0000001.treefile。B 可留空。两批按文件名中的 OG 精确对应。合并后替换上面的拷贝树输入，不修改本地文件。","Select files such as OG0000001_tree.txt or OG0000001.treefile. B is optional. Match by exact OG, independent of order. Merging replaces the input above without modifying original files."))}
          <div class="ex-grid">
            ${["a","b"].map((side,i)=>field(side.toUpperCase()+L(" · 选择文件"," · Files"),input("ex-gene-"+side,"","file","multiple"))+
              field(side.toUpperCase()+L(" · 方法名"," · Label"),input("ex-gene-name-"+side,i?"Resolved_Gene_Trees":"Gene_Trees","text",'maxlength="72"'))).join("")}
          </div>
          <div id="ex-gene-status" class="ex-hint" role="status"></div>
          <button type="button" class="ex-btn" id="ex-merge-trees" disabled>${L("合并并填入拷贝树","Merge and attach trees")}</button>
        </details>
        ${slot("cafe","CAFE5 · clade_results.txt",p.cafe,"Taxon_ID　Increase　Decrease")}
        ${slot("report",L("配套编号树","Node ID tree"),p.report,"Base_report.cafe / Gamma_report.cafe")}
        ${slot("changes",L("逐家族变化表","Family-level changes"),p.changes,"Base_change.tab / Gamma_change.tab")}
        ${slot("counts",L("节点拷贝数","Copies at nodes"),p.counts,"Base_count.tab / Gamma_count.tab")}
        ${slot("tests",L("家族级检验","Family tests"),p.tests,"Base_family_results.txt / Gamma_family_results.txt")}
        <details class="ex-group ex-tree-compare" ${fitB?"open":""}>
          <summary>${L("家族重拟合 · 核对外群和模型的影响","CAFE5 refit · sampling and model sensitivity")}</summary>
          <div class="ex-grid">
            ${field(L("重拟合名称","Fit B name"),input("ex-fit-b-name",fitB?.label||"","text",'maxlength="72" placeholder="Fit B"'))}
            ${field(L("重拟合 B 的配套时间树","Time tree for fit B"),select("ex-fit-clock",[
              ["primary",L("A · 主树或其完整子树","A · primary or full subtree")],
              ["comparison",L("B · 对照时间树，需同拓扑","B · clock comparison, same topology")]
            ],fitB?.clock||"primary",L("重拟合所用时间树","Clock for refit")))}
            ${slot("refit_cafe","B · clade_results.txt",fitB?.cafe,"Taxon_ID　Increase　Decrease")}
            ${slot("refit_report","B · report.cafe",fitB?.report,L("含拟合树和节点编号","Fitted tree and node IDs"))}
            ${slot("refit_changes","B · change.tab",fitB?.changes,L("每个家族的变化","Changes by family"))}
            ${slot("refit_counts","B · count.tab",fitB?.counts,L("各节点的拷贝数","Node counts"))}
            ${slot("refit_tests","B · family_results.txt",fitB?.tests,L("可选，家族级检验","Optional family tests"))}
          </div>
          ${muted(L("A 和 B 均需前四张表。A 覆盖全部物种，B 可去掉外类群。请保留原家族 ID 和定义。也可在读入 CAFE5 任务包时选择「作为家族对照」。","Supply clade, report, change and count files for both fits. Keep the same family definitions and IDs. A covers all taxa. B may exclude outgroups. A CAFE5 job ZIP can also be used for fit B."))}
          ${fitB?`<label class="ex-check"><input id="ex-fit-drop" type="checkbox">${L("从项目移除重拟合 B","Remove fit B from this project")}</label>`:""}
        </details>
        ${slot("species",L("物种名称映射","Tip labels"),p.species,"id　label")}
        ${slot("rates",L("分化对照 · 位点或 ksrates","Splits · Loci or ksrates"),p.rates,"ortholog_ks.tsv / adjustment_table_*_all.tsv")}
        </div>
        ${muted(L("默认保留原根，接受等时树或不含枝长的拓扑。只有确认时间单位后再填 Ma 比例。","Keep the supplied root on an ultrametric tree or a topology without lengths. Specify Ma per unit only when known."))}
        ${muted(L("分化对照需要已定根树。用分析包内的 measure_orthologs.py 输出位点表，物种 ID 应与叶名一致。也可导入 ksrates 的 _all.tsv，允许拉丁名映射。","Use a rooted tree. Supply ortholog_ks.tsv from measure_orthologs.py with exact tip IDs, or a ksrates _all.tsv with IDs or mapped Latin names."))}
        ${tracePair?`<label class="ex-check"><input type="checkbox" checked id="ex-chains">${L("保留双链采样，核对 R̂ 和 ESS。更换树后自动移除。","Keep both chains for R-hat and ESS. Changing the tree detaches the chains.")} ${tracePair.prior1?L("含两条无序列先验对照。","Includes both prior-only chains."):""}</label>`:""}
        <details class="ex-group" ${p.root_on?.length||result?.engine==="ml"?"open":""}>
          <summary>${L("按外类群定根（仅保留拓扑）","Root on an outgroup (topology only)")}</summary>
          ${field(L("用哪一支定根（可填多个同支物种 ID）","Taxa on the rooting side of one split"),input("ex-root-on",p.root_on?.join(", ")||"","text",'placeholder="Cpa"'))}
          ${muted(L("留空即保留原根。连续外类群只在此填最远的一支，例如 Cpa；项目外类群填 Cle, Cpa。定根后保留原文件，绘图副本移除所有枝长、支持度和内部标签。不能同时导入节点时间区间、时间比例或 CAFE5。","Blank keeps the supplied root. For successive outgroups, root on the most distant clade alone, e.g. Cpa, and list Cle, Cpa in the project. Retains the original file, omits lengths, support values and internal labels in the rooted copy. Incompatible with ages, time scaling and CAFE5."))}
        </details>
      </details>
      ${subhead(L("共线性与 Ks","Synteny & Ks"),btn("add-pair",L("添加比较","Add pair"),"add","ex-quiet"))}
      ${muted(L("可单用 WGDI 的 BlockInfo、collinearity 或 Ks 表。自比对两侧填同一 ID。用 MCScanX 时请附对应 BED 或坐标。","Use BlockInfo, collinearity or Ks. Use the same ID on both sides for self comparisons. MCScanX requires matching coordinates."))}
      <div id="ex-pairs">${p.pairs.map(pairRow).join("")}</div>
      ${subhead(L("核型与染色体着色","Chromosome painting"),btn("add-track",L("添加分段","Add segments"),"add","ex-quiet"))}
      <details class="ex-group"><summary>${L("批量核对核型物种 ID","Batch check track IDs")}</summary>
        ${muted(L("顶部批量匹配会将 .ancestor.txt 前的文件名作为物种 ID。仅当多个物种带同一参考后缀时才移除。原文件不变。","The batch matcher uses names before .ancestor.txt as taxon IDs. Remove a reference suffix only if appropriate. Original files stay unchanged."))}
        <div class="ex-line">${field(L("待去除的结尾","Suffix to remove"),input("ex-track-tail","","text",'maxlength="70" placeholder="_ACBK"'))}
        ${btn("track-strip",L("去掉后缀","Strip suffix"),"","ex-soft")}</div>
        <div role="status" class="ex-hint" id="ex-track-preview"></div></details>
      ${muted(L("制表符分隔，列为 [species]、chr、start、end、group、[class]、[order]，区间含端点，同一染色体分段不可重叠。","Tab-delimited [species], chr, start, end, group, [class], [order]. Inclusive, non-overlapping intervals."))}
      <div id="ex-tracks">${p.tracks.map(trackRow).join("")}</div>
      ${editing&&V().arrangements.length?`<label class="ex-check"><input id="ex-keep-order" type="checkbox" checked>${L("保留祖先核型模型，按新树及区块组重新核对","Retain ancestral orders and check their clades and groups again")}</label>`:""}
      ${editing&&V().events.length?`<label class="ex-check"><input id="ex-keep" type="checkbox" checked>${L("保留并按新输入重新核验现有假说","Revalidate and keep existing hypotheses")}</label>`:""}
      </form>`,btn("close",L("取消","Cancel"))+btn("analyse",L("核验并绘图","Check & draw"),"atlas","ex-primary"),"ex-large");
    $("ex-track-tail").oninput=()=>trackPreview(false);
    for(const side of ["a","b"]){
      $("ex-gene-"+side).onchange=previewCopyBatch;
      $("ex-gene-name-"+side).oninput=previewCopyBatch;
    }
    $("ex-merge-trees").onclick=()=>busy(mergeCopyBatch);
    trackPreview(false);
    $("ex-batch-in").onchange=()=>{
      const files=Array.from($("ex-batch-in").files);
      $("ex-batch-in").value="";
      busy(()=>matchBatch(files));
    };
  }
  async function analyse(){
    if(!$("ex-project-form").reportValidity())return;
    if(copyBatchFiles("a").length||copyBatchFiles("b").length)
      throw Error(L("已选多拷贝树文件，请先点合并或清空选择。","Merge or clear the selected gene-tree files first."));
    const p={name:$("ex-name").value.trim()||L("比较基因组学","Comparative genomics"),scope:$("ex-scope").value.trim(),
      pairs:[],tracks:[],scale:$("ex-scale").value===""?null:+$("ex-scale").value,...await collect($("ex-tree-in"))};
    for(const row of root.querySelectorAll(".ex-pair,.ex-track")){
      const entry=await collect(row);
      for(const item of row.querySelectorAll("[data-field]"))entry[item.dataset.field]=item.value.trim();
      (row.classList.contains("ex-pair")?p.pairs:p.tracks).push(entry);
    }
    const outgroups=$("ex-out-ids").value.split(/[,，\s]+/).filter(Boolean);
    p.root_on=$("ex-root-on").value.split(/[,，\s]+/).filter(Boolean);
    p.alt_root_on=p.alt_tree?$("ex-alt-root").value.split(/[,，\s]+/).filter(Boolean):[];
    const tree=p.tree_b;
    delete p.tree_b;
    const other={};
    for(const k of fitFiles){
      other[k]=p["refit_"+k]||"";
      delete p["refit_"+k];
    }
    if(!$("ex-fit-drop")?.checked&&Object.values(other).some(Boolean)){
      if(fitFiles.slice(0,4).some(k=>!p[k]||!other[k]))throw Error(L("两次拟合均需分支汇总、报告、变化及拷贝表。","Both fits need clade, report, change and count files."));
      const same=fitB&&fitFiles.every(k=>(fitB[k]||"")===other[k]);
      const clock=$("ex-fit-clock").value;
      if(clock==="comparison"&&!tree)throw Error(L("请为这次重拟合提供时间树 B。","Add clock B to check this refit."));
      p.family_reference={...other,clock,label:$("ex-fit-b-name").value.trim()||"Fit B",receipt:same?fitB.receipt:null};
    }
    if(tree){
      const scale=+$("ex-b-scale").value;
      if(!(scale>0&&p.scale>0))throw Error(L("请分别填写两棵树的时间比例。","Set the Ma scale of both trees."));
      const previous=clockB?.tree===tree?clockB:null;
      p.time_reference={...($("ex-b-traces")?.checked&&previous?previous:{}),
        tree,scale,label:$("ex-b-name").value.trim()||"Clock B",receipt:previous?.receipt||null};
    }
    if(tracePair&&p.tree===tracePair.tree&&$("ex-chains")?.checked)Object.assign(p,tracePair);
    if(!outgroups.length)outgroups.push(...p.root_on);
    const view=editing?{...V(),comparison:"",reference:"",paint_chr:"",focus:"",window:null,block:"",ingroup_only:false,
      ks_overlay:"all",ks_taxon:"",ks_custom:[],retention:{},
      arrangements:$("ex-keep-order")?.checked?V().arrangements:[],ancestry:{},paint_mode:"chromosomes",paint_detail:false,
      tree_flips:p.tree===E.project.tree&&JSON.stringify(p.root_on)===JSON.stringify(E.project.root_on||[])?V().tree_flips:[],
      family:"",copies:{},topology_focus:"",concordance_edge:"",gene_index:1,tree_paint:"auto",events:$("ex-keep")?.checked?V().events:[],outgroups}:{outgroups};
    message(L("正在核对物种与坐标…","Validating species and coordinates…"));
    if(p.time_reference&&($("ex-project-form").dataset.compare==="dates"||tree!==clockB?.tree))view.chart="ages";
    if(p.family_reference&&($("ex-project-form").dataset.compare==="cafe"||fitB?.cafe!==other.cafe)){
      view.chart="refit";view.refit={};
    }
    if(!editing||p.copy_trees!==E.project.copy_trees){
      view.copytree={};
      if(p.copy_trees)view.chart="copytree";
    }
    p.receipts=receipts;
    const res=await tracked("analyse",{project:p,view});
    p.receipts=res.summary.receipts;
    res.project=p;
    const live=new Set([p,p.time_reference||{},p.family_reference||{},...p.pairs,...p.tracks].flatMap(x=>Object.values(x)));
    res.sources=[...draft.values()].filter(f=>live.has(f.token));
    adopt(res);
  }

  function clearCoordinates(node){
    if(!node.closest('.ex-task-inputs[data-engine="wgdi"]'))return;
    coordinateFile=null;
    const out=$("ex-coordinates");
    if(out)out.innerHTML="";
  }
  async function coordinates(){
    const box=root.querySelector('.ex-task-inputs[data-engine="wgdi"]');
    const inputs=await collect(box,new Set(["a.gff","b.gff","a.lens","b.lens","a.seqids","b.seqids"]));
    const parameters={self:$("ex-self").checked};
    for(const el of box.querySelectorAll("[data-field^=format_]"))parameters[el.dataset.field]=el.value;
    message(L("正在本地核对注释和基因顺序…","Checking annotation IDs and ranks locally…"));
    const res=await post("tasks/coordinates",{engine:"wgdi",inputs,parameters});
    message();
    coordinateFile=res.file;
    const lines=res.stats.map(r=>`<div class="ex-group">
      <div class="ex-line"><b>${r.side.toUpperCase()}　·　${esc(r.format)}</b>
      <span>${number(r.chromosomes)} ${L("条染色体","chromosomes")}　${number(r.genes)} ${L("个 ID","IDs")}</span></div>
      ${r.dropped!==undefined?muted(L("未保留","Omitted")+" "+number(r.dropped)+"　·　"+L("等长并列基因","Tied genes")+" "+number(r.tied_genes)):""}
      ${muted(L("请与 FASTA 标识核对","Check FASTA headers")+"　"+r.examples.join(" / "))}
      ${r.derived?muted(L("lens 按最末注释和最大序号推算，非组装全长。","Derived lens from annotated ends and ranks, not full assembly spans.")):""}
      </div>`).join("");
    $("ex-coordinates").innerHTML=lines+btn("save-coordinates",L("保存 GFF、lens 和核对记录","Save GFF, lens & audit"),"export");
    $("ex-coordinates").scrollIntoView({block:"nearest"});
  }
  const formats=()=>[["wgdi",L("WGDI · 简化 GFF","WGDI · simplified GFF")],["gff3-cds",L("GFF3 · 每基因最长 CDS 转录本","GFF3 · longest CDS per gene")],
    ["gff3-protein",L("GFF3 · 最长 CDS 的 protein_id","GFF3 · longest CDS protein_id")],
    ["gff3-gene",L("GFF3 · gene 行 ID","GFF3 · gene IDs")],["bed6",L("BED6 · 第四列 ID","BED6 · column 4 ID")]];
  function calibrationRow(initial=false){
    const nodes=S().branches.filter(b=>b.tips.length>1);
    const choices=nodes.filter(n=>initial?n.root:!n.root).map(n=>[
      n.key,(n.root?L("根 · ","Root · "):"")+n.tips.join(" + ")]);
    const calibration=(id,title)=>field(title,input(roundId(),"","number",`data-bound="${id}" min="0" max="10000000" step="any"`));
    return `<div class="ex-calibration ex-group">
      <div class="ex-grid ex-three">${field(L("校准节点的全部后代","All descendants"),select(roundId(),choices,choices[0]?.[0],"Clade"))}
      ${calibration("lower",L("软下界（Ma）","Soft minimum (Ma)"))}
      ${calibration("upper",L("软上界（Ma）","Soft maximum (Ma)"))}</div>
      <div class="ex-line">${field(L("依据与出处","Evidence & source"),input(roundId(),"","text",`data-bound="source" maxlength="300" placeholder="${L("化石编号、文献 DOI 或实验说明","Fossil, DOI or simulation rationale")}"`))}
      ${initial?"":ib("remove-row",L("移除此节点","Remove clade"),"close")}</div>
    </div>`;
  }
  function calibrationPanel(){
    if(!E.result||S().demo||!E.project?.tree||S().tips.length<3)return "";
    return `<div class="ex-group">
       <label class="ex-check"><input type="checkbox" id="ex-cal-mode">${L("用项目完整拓扑设置校准点","Set calibrations on the full project topology")}</label>
       <div id="ex-cal-body" hidden>
       ${muted(L("保留所有外类群。只取已定根二叉拓扑，忽略原始枝长与支持度。必须提供根节点范围，每个节点使用独立的时间依据。","Keep all outgroups. Use only a rooted binary topology. Supply independent time bounds including the root."))}
       ${field(L("每个 PAML 时间单位对应的 Ma","Ma per PAML unit"),input("ex-cal-scale","","number",'min="0" max="10000000" step="any" placeholder="e.g. 100"'))}
       <div id="ex-cal-rows">${calibrationRow(true)}</div>
       ${btn("add-calibration",L("添加内部节点","Add internal node"),"add","ex-quiet")}
       ${muted(L("软件按比例换算上下界，写为 PAML 的 B 软界。速率先验同样要按该时间单位配置。请在运行前导出任务包核对。","Bounds map to PAML B soft calibrations. Align rate priors with the chosen time unit. Export the job ZIP to review."))}
       </div></div>`;
  }
  function taskPanel(engine){
    const tool=engines[engine], isWG=engine==="wgdi",isCafe=engine==="cafe";
    function num(k,title,x,lo,hi,step=1){
      return field(title,input("ex-opt-"+engine+"-"+k,x,"number",`data-field="${k}" required step="${step}" min="${lo}" max="${hi}"`));
    }
    const threads=num("threads",L("线程数","Threads"),2,1,32);
    let lead,tip,fields,controls;
    if(isWG){
      const choose=side=>`<div id="ex-format-${side}">${field(side.toUpperCase()+" · "+L("注释格式","Annotation format"),
        `<select data-field="format_${side}">${options(formats(),"wgdi")}</select>`)}</div>`;
      lead=L("提取共线性区块，按需计算基因对 Ks。","Detect collinear blocks and optionally compute Ks.");
      fields=`<label class="ex-check ex-full"><input type="checkbox" data-field="self" id="ex-self">${L("自比对（只需 A）","Self comparison (A only)")}</label>
        ${choose("a")}${choose("b")}
        ${slot("a.gff","A · GFF / BED6","","GFF / GFF3 / BED6 · .gz ✓")}
        ${slot("b.gff","B · GFF / BED6","","GFF / GFF3 / BED6 · .gz ✓")}
        ${slot("a.lens","A · lens","",L("可选 · chr　bp　genes","Optional · chr　bp　genes"))}
        ${slot("b.lens","B · lens","",L("可选 · chr　bp　genes","Optional · chr　bp　genes"))}
        <details class="ex-full"><summary>${L("筛选染色体或匹配 NCBI 组装报告","Select chromosomes or load NCBI assembly reports")}</summary>
        ${muted(L("可选。RefSeq assembly_report.txt 仅保留主组装核染色体，并使用报告的染色体命名与 bp 全长。也可用无表头 TSV，每行 原 ID、[显示 ID]、[bp 全长]。支架组装请用 TSV 选择。","Optional. RefSeq assembly reports select assembled nuclear chromosomes and give names and bp lengths. Or supply a headerless TSV of original ID, optional label and optional bp length. Use TSV to select scaffolds."))}
        <div class="ex-grid">${slot("a.seqids","A · RefSeq / TSV","","assembly_report.txt")}
        ${slot("b.seqids","B · RefSeq / TSV","","assembly_report.txt")}</div></details>
        <div class="ex-full">${btn("coordinates",L("预检与转换注释","Check & convert annotations"),"settings","ex-quiet")}
        ${muted(L("本机独立运行，可只填一侧。最长 CDS 按转录本各段长度之和选取，并列按 ID 排序。","Local conversion also accepts one side. Longest summed CDS, ties resolved by transcript ID."))}
        <div id="ex-coordinates"></div></div>
        ${slot("hits.tsv",L("已有同源搜索结果","Existing hits"),"","BLASTP / DIAMOND · outfmt 6")}
        ${slot("pairs.ks",L("已有 Ks 表","Existing Ks"),"","id1　id2　ks_NG86 …")}
        ${slot("all.pep",L("蛋白序列 · A 或已合并","Proteins · A or combined"),"","FASTA · .gz ✓")}
        ${slot("b.pep",L("蛋白序列 · B（已合并留空）","Proteins · B if separate"),"","FASTA · .gz ✓")}
        ${slot("all.cds",L("CDS · A 或已合并","CDS · A or combined"),"","FASTA · .gz ✓")}
        ${slot("b.cds",L("CDS · B（已合并留空）","CDS · B if separate"),"","FASTA · .gz ✓")}`;
      controls=threads+field(L("Ks 列","Ks column"),`<select data-field="method">${options(["ks_NG86","ks_YN00"],"ks_NG86")}</select>`)+
        field(L("无命中表时搜索","Search if no hits file"),`<select data-field="search">${options([["blastp","BLASTP"],["diamond","DIAMOND · sensitive"]],"blastp")}</select>`)+
        num("score","Score",100,0,100000)+num("evalue","E-value",1e-5,"1e-300",1,"any")+
        num("multiple","Multiple",1,1,10)+num("gap","Gap",25,1,100)+
        num("ks_limit",L("新算 Ks 上限（区块，0 全部）","Ks sample limit (blocks, 0 = all)"),0,0,40000);
      tip=L("提供命中表或蛋白序列。计算新 Ks 需蛋白和 CDS，已有 Ks 表请留空。缺少两种 Ks 来源时仅分析结构。两侧 ID 必须唯一并与序列匹配。","Supply hits or protein FASTA. Use protein + CDS to compute new Ks and leave the Ks slot empty. With neither source only structure is analysed. Ensure globally unique IDs matching FASTA.");
    }else if(engine==="ml"){
      lead=L("由已对齐的 DNA 推断无根最大似然树，再指定外类群。","Infer an unrooted maximum likelihood tree from aligned DNA, then select a rooting split.");
      fields=slot("aligned.phy",L("已比对的 DNA 序列","Aligned DNA"),"","FASTA / PHYLIP / TSV");
      controls=threads+num("seed",L("随机种子","Seed"),731,1,1e9)+
        field(L("替换模型","Substitution model"),`<select data-field="ml_model">${options(["MFP","GTR+G4","HKY+G4","JC"],"MFP")}</select>`)+
        `<label class="ex-check"><input type="checkbox" data-field="supports" checked>SH-aLRT + UFBoot × 1,000</label>`+
        `<label class="ex-check"><input type="checkbox" data-field="partitioned">${L("按位点分区（多基因 TSV）","Partition by locus (multi-locus TSV)")}</label>`+
        `<label class="ex-check"><input type="checkbox" data-field="gene_trees">${L("逐位点建树并计算 gCF（多基因 TSV，增加运行时间）","Separate locus trees and gCF (multi-locus TSV, longer run)")}</label>`;
      tip=L("每个基因须有完全相同的物种集合，每个物种一条已比对序列。多基因 TSV 表头为 locus、taxon、sequence。请核验直系同源和基因树冲突。结果包包含原树、支持度报告和可用于定年的 matrix.phy。","Use one aligned sequence per taxon and the same panel throughout. Multi-locus TSV headers are locus, taxon, sequence. Check orthology and gene tree conflicts. The results ZIP includes the raw tree, report and matrix.phy for dating.");
    }else if(isCafe){
      const p=E.result&&!S().demo&&E.project.tree?E.project:null;
      lead=L("根据等时树重建基因家族变化，交叉核验逐分支计数。","Fit family changes and cross-check counts on an ultrametric time tree.");
      fields=slot("time.nwk",L("已校准等时树","Calibrated time tree"),p?.tree,"Newick / FigTree.tre")+
        scaleField(p?.scale,"ex-task-scale")+slot("families.tsv",L("家族计数 / OrthoFinder","Counts / OrthoFinder"),"","CAFE5 / Orthogroups.GeneCount.tsv / N0.tsv")+
        field(L("仅拟合内群时，填要排除的外类群","Outgroups to exclude for an ingroup-only fit"),
          input("ex-task-out","","text",`placeholder="${L("留空 = 包含所有物种","Blank = include all taxa")}"`))+
        (p&&V().outgroups.length?btn("use-outgroups",L("填入项目外类群","Use project outgroups")+" · "+V().outgroups.length,"","ex-quiet"):"")+
        (p?.orthogroups?btn("use-copies",L("填入项目原始家族表","Use original project matrix"),"copies","ex-quiet"):"");
      controls=threads+num("gamma",L("Gamma 类数（1 为 Base）","Gamma categories (1 = Base)"),1,1,10)+
        num("max_spread",L("拷贝数极差上限（0 不限）","Max copy range (0 = off)"),0,0,5000);
      tip=L("默认用全树，枝长换算为 Ma。仅拟合内群时按下方名单排除外群。全零行会移除，家族 ID 随任务保留。可选极差按参与拟合物种的最大拷贝数减最小值计算，超出上限的家族另记。","By default fit all tips in Ma. List exclusions to fit a monophyletic ingroup. All-zero rows are removed, with IDs kept in the job. Optional range filtering uses max minus min across the fitted species.");
    }else{
      lead=L("在已定根和校准的拓扑上运行两条独立链，分别回读。","Run two chains on a rooted calibrated topology, with independent output trees.");
      fields=slot("aligned.phy",L("已比对的 DNA 序列","Aligned DNA"),"","FASTA / PHYLIP / TSV")+
        slot("calibrated.tre",L("带校准点的物种树","Calibrated tree"),"","PAML · n 1");
      controls=field(L("时钟模型","Clock"),`<select data-field="clock">${options([[1,L("全局","Strict")],[2,L("独立速率","Independent")],[3,L("相关速率","Correlated")]],2)}</select>`)+
        field(L("替换模型","Model"),`<select data-field="model">${options([[4,"HKY85"],[0,"JC69"]],4)}</select>`)+
        num("seed",L("种子基数","Seed basis"),731,1,1e9)+num("burnin","Burn-in",10000,100,1e8)+
        num("samples",L("每链样本数","Samples per chain"),20000,200,500000)+num("thin",L("抽样间隔","Thinning"),10,1,10000)+
        num("rate_shape","rgene_gamma · shape",2,.001,1e4,"any")+num("rate_rate","rgene_gamma · rate",20,.001,1e6,"any")+
        `<label class="ex-check"><input type="checkbox" data-field="prior_check">${L("增加两条仅先验链，对照时间范围（usedata=0）","Also sample two prior-only chains (usedata=0)")}</label>`;
      tip=L("推荐 PAML 4.10.10。单分区 DNA，完整似然，条件出生死亡先验。请检查双链、速率先验和校准。大型分析建议导出服务器任务包。","Tested with PAML 4.10.10. One DNA partition, exact likelihood, conditional birth-death prior. Review both chains, rate priors and bounds. Use a server kit for large jobs.");
    }
    return `<form class="ex-task-inputs" data-engine="${engine}" hidden>
      <h4>${esc(tool)}　·　${esc(lead)}</h4>${muted(tip)}
      <div class="ex-grid">${fields}</div>
      ${engine==="dates"?calibrationPanel():""}
      <details class="ex-group" ${engine==="dates"?"open":""}><summary>${L("模型与运行参数","Model & options")}</summary>
        <div class="ex-grid ex-three">${controls}</div></details></form>`;
  }
  let engine="wgdi", timer=0, probe=null;
  function showTask(which){
    engine=which;message();
    root.querySelectorAll(".ex-task-inputs").forEach(el=>el.hidden=el.dataset.engine!==which);
    root.querySelectorAll('[data-ex="engine"]').forEach(el=>{
      el.classList.toggle("is-on",el.dataset.key===which);
      el.setAttribute("aria-pressed",el.dataset.key===which);
    });
  }
  function showProbe(){
    const box=$("ex-env");
    if(!box||!probe)return;
    box.innerHTML=`<div class="ex-actions">${tag(probe.runtime)}${Object.entries(probe.tools).map(([name,ok])=>tag((ok?"✓ ":"– ")+name,ok?"":"ex-warm")).join("")}</div>`+
      muted(L("只检查命令是否存在。运行前请核对版本和使用权限。","Checks command availability only. Confirm versions and licensing before running."));
  }
  async function tools(){
    const servers=await post("tasks/servers");
    coordinateFile=null;
    probe=null;
    draft=new Map(E.sources);
    const tasks={wgdi:L("共线与 Ks","Synteny & Ks"),ml:L("物种树","Phylogeny"),dates:L("定年","Dating"),cafe:L("家族变化","Families")};
    dialog(L("运行分析","Run an analysis"),
      `<div id="ex-single-tools"><div class="ex-line ex-wrap"><div class="ex-tabs">${Object.entries(engines).map(([k,t])=>
          btn("engine",tasks[k]+" · "+t,"","",`data-key="${k}"`)).join("")}
          ${btn("joint-evolution",L("多物种联合分析","Joint species analysis"),"atlas","ex-quiet",'id="ex-comparative"')}</div>
        <div class="ex-actions">${btn("plan",L("多物种 WGDI","Multi-species WGDI"),"projection","ex-quiet")}${btn("volumes",L("分卷索引","Volumes"),"copies")}${btn("history",L("任务历史","History"))}${btn("import-job",L("读入结果包","Import results"),"open","ex-quiet")}</div>
        <input type="file" id="ex-use-zip" accept=".zip" hidden></div>
        <div class="ex-line ex-dest">${select("ex-destination",[["",L("本机 · Windows 使用 WSL","Local · WSL on Windows")],...servers.map(p=>[p.id,"SSH · "+p.name])],"",L("运行位置","Run target"))}
        ${btn("check",L("检查环境","Environment"),"settings")}</div>
        <div id="ex-remote-options" hidden>
        ${field(L("远程工具 bin 目录（可空）","Remote tools bin directory (optional)"),input("ex-bin-dir","","text",'placeholder="/home/user/envs/evolution/bin" maxlength="600"'))}
        ${notice(L("点「上传并运行」会将所选输入和任务脚本发送到选中的服务器，在独立目录直接运行。仅用于允许直接计算的节点，使用调度系统时请导出任务包。","Upload & run sends task inputs and the worker to the selected server, then executes in a new directory. Use a job kit for scheduler-managed clusters."))}</div>
        <div id="ex-env"></div>
        ${Object.keys(engines).map(taskPanel).join("")}
        ${muted(L("需要已安装的外部命令。任务目录会保留。先在「服务器」中配置 SSH，或下载任务包。超大输入可用空模板，按 README.txt 将文件放入 inputs 文件夹。","Requires installed commands. Run folders persist. Configure SSH under Servers, or export a kit. For large files use the empty template and follow README.txt."))}
        </div><div id="ex-many-tools" hidden></div>`,
      btn("plan-back",L("单项任务","Single task"),"","ex-plan-only")+
      btn("plan-download",L("导出批量计划","Save batch kit"),"export","ex-plan-only ex-primary")+
      btn("template",L("空模板","Template"))+btn("kit",L("导出任务包","Job ZIP"),"export")+
      btn("run",L("本机运行","Run locally"),"run","ex-primary",'id="ex-local-run" '+(E.job&&ongoing(E.job)?"disabled":""))+
      btn("ssh-run",L("上传并运行","Upload & run"),"run","ex-primary",'id="ex-remote-run" hidden '+(E.job&&ongoing(E.job)?"disabled":"")),"ex-large");
    showTask(engine);showProbe();
    const calibration=$("ex-cal-mode");
    if(calibration)calibration.onchange=()=>{
      $("ex-cal-body").hidden=!calibration.checked;
      root.querySelector('[data-slot="calibrated.tre"]').hidden=calibration.checked;
    };
    $("ex-use-zip").onchange=()=>{
      const f=$("ex-use-zip").files[0];
      $("ex-use-zip").value="";
      if(f)busy(()=>useResult(f));
    };
  }
  function planPanel(open){
    $("ex-dialog").classList.toggle("ex-planning",open);
    $("ex-single-tools").hidden=open;
    $("ex-many-tools").hidden=!open;
    $("ex-dialog-title").textContent=open?L("多物种 WGDI 计划","Multi-species WGDI plan"):L("运行分析","Run an analysis");
    if(!open||$("ex-plan-form"))return;
    const tips=S().tips, hasStudy=!S().demo;
    const fill=o=>hasStudy?tips.filter(t=>!!t.out===o).map(t=>t.id).join(", "):o?"Cle, Cpa":"Bra, Bol, Ath";
    $("ex-many-tools").innerHTML=`<form id="ex-plan-form">
      ${muted(L("先选物种对，文件稍后按目录填入。这里只导出本地计划，不复制当前项目或向服务器上传数据。","Choose pairs here and fill folders later. This exports only a local plan. No project files are copied or uploaded."))}
      <div class="ex-grid">
        ${field(L("计划名称","Study name"),input("ex-plan-name",hasStudy?S().name:"Brassicales","text",'maxlength="72" required'))}
        ${field(L("统一注释格式","Default annotation"),select("ex-plan-format",formats(),"wgdi","Format"))}
        ${field(L("内群 ID","Ingroup IDs"),input("ex-plan-in",fill(false),"text",'required placeholder="Bra, Bol, Ath"'))}
        ${field(L("外类群 ID","Outgroup IDs"),input("ex-plan-out",fill(true),"text",'placeholder="Cle, Cpa"'))}
      </div><div class="ex-actions">${btn("plan-update",L("更新物种矩阵","Update matrix"),"","ex-quiet")}
        ${muted(L("英文短名，逗号分隔。更新后按默认组合勾选。","Use comma-separated short IDs. Updating resets the pair choices."))}</div>
      <div id="ex-plan-sheet"></div>
      <div class="ex-grid ex-three">
      ${field(L("默认搜索","Search engine"),select("ex-plan-search",[["blastp","BLASTP"],["diamond","DIAMOND · sensitive"]],"blastp","Search"))}
      ${field(L("计算 Ks 范围","Compute Ks for"),select("ex-plan-ks",[["none",L("仅结构","Structure only")],["self",L("仅自比对","Self only")],["all",L("全部","All")]],"none","Ks"))}
      ${field(L("每任务线程数","Threads per job"),input("ex-plan-threads",2,"number",'min="1" max="32" step="1" required'))}
      ${field(L("新算 Ks 上限（区块，0 全部）","Ks sample limit (blocks, 0 = all)"),input("ex-plan-limit",0,"number",'min="0" max="40000" step="1" required'))}
      ${muted(L("设上限时，每组按基因对的哈希排序选整区块计算 Ks，保留所有结构区块。仅供抽样探索。","A positive limit selects whole blocks by gene-pair hashes per comparison. Full structure retained. Exploratory use."))}
      ${muted(L("也可先选「仅结构」，再用 extend_ks.py 为重点比较分批补算，回到项目选「合并补算」。","For larger studies, choose Structure only. Run extend_ks.py for selected pairs, then use Add Ks in the study."))}
      </div>
      ${muted(L("在 inputs/各物种/ 中放 genes.gff、proteins.fa，计算 Ks 时加 cds.fa。支持 .gz。可附 seqids 或 lens。按 README_zh.txt 顺序或通过作业数组执行。完成后在「打开项目」中选择 PhytoFlow_Family_*.zip。","Fill inputs/<taxon>/ with genes.gff, proteins.fa and optionally cds.fa, seqids and lens. Run sequentially or by job array as in README.txt. Load PhytoFlow_Family_*.zip via Open project."))}
      <details class="ex-group"><summary>${L("附带建树位点工具 · OrthoFinder × WGDI","Included marker preparation · OrthoFinder × WGDI")}</summary>
        ${muted(L("尚无家族表时，先用 build_markers.py --proteomes 导出同一套代表蛋白。核对组装覆盖后单独运行 OrthoFinder。","Use build_markers.py --proteomes to export the same representative proteins. Review assembly coverage before running OrthoFinder separately."))}
        ${muted(L("使用根层级 N0.tsv，或选齐内群两两及所有内外群比较。build_markers.py 可交叉核对单拷贝家族与共线候选，校验 CDS，按蛋白比对输出 markers.tsv。确认直系同源后，在 IQ-TREE 2 和 MCMCTree 中使用。","Supply root-level N0.tsv or include all ingroup and ingroup–outgroup pairs. build_markers.py checks single-copy families against collinearity, verifies CDS and aligns proteins. Inspect orthology before using markers.tsv in IQ-TREE 2 and MCMCTree."))}
      </details>
    </form>`;
    $("ex-plan-format").onchange=ev=>root.querySelectorAll(".ex-plan-fmt").forEach(el=>el.value=ev.target.value);
    for(const id of ["ex-plan-in","ex-plan-out"])$(id).oninput=()=>{$("ex-plan-sheet").innerHTML=notice(L("名单已改动，请更新物种矩阵。","Update matrix to apply species changes."))};
    planMatrix();
  }
  function planIDs(){
    const list=id=>$(id).value.split(/[,，\s]+/).filter(Boolean);
    const ingroup=list("ex-plan-in"),outgroups=list("ex-plan-out");
    const ids=[...ingroup,...outgroups];
    if(!ingroup.length||ids.length<2||ids.length>48||ids.some(x=>!/^[a-zA-Z0-9][a-zA-Z0-9_.-]{0,27}$/.test(x))||
       new Set(ids.map(x=>x.toLowerCase())).size!==ids.length)
      throw Error(L("需要 2–48 个不重复 ID，至少 1 个内群。仅用英文字母、数字、点、下划线和短横线，最长 28 字符。","Enter 2–48 unique short IDs, including a focal taxon. Up to 28 letters, digits, dots, underscores or hyphens."));
    return {ingroup,outgroups,ids};
  }
  function planMatrix(){
    const {ingroup,ids}=planIDs(),limit=ingroup.length;
    const tagFor=(x,j)=>tag(x,j>=limit?"ex-violet":"");
    const head=ids.map((t,j)=>`<th>${tagFor(t,j)}</th>`).join("");
    const initial=$("ex-plan-format").value;
    const body=ids.map((x,i)=>`<tr><th>${tagFor(x,i)}</th>${ids.map((y,j)=>i>j?"<td></td>":
        `<td class="${i===j?"ex-diagonal":j>=limit?"ex-outer":""}">
        <label title="${esc(x)} × ${esc(y)}"><input type="checkbox" class="ex-plan-cell" data-i="${i}" data-j="${j}"
        aria-label="${esc(x)} × ${esc(y)}" ${i<limit&&(i===j||j>=limit)?"checked":""}></label></td>`).join("")}
        <td><select aria-label="${esc(x)} format" class="ex-plan-fmt">${options(formats(),initial)}</select></td></tr>`).join("");
    $("ex-plan-sheet").innerHTML=`<div class="ex-line ex-wrap"><div class="ex-actions">
      ${btn("plan-default",L("内群自比与外群对照","Self + controls"),"","ex-small")}
      ${btn("plan-controls",L("加上外群自比","All self + controls"),"","ex-small")}
      ${btn("plan-anchors",L("建树所需种间对","Marker comparisons"),"","ex-small")}
      ${btn("plan-all",L("全选","All"),"","ex-small")}${btn("plan-clear",L("清空","Clear"),"","ex-small")}</div>
      <strong id="ex-plan-count" aria-live="polite"></strong></div>
      <div class="ex-scroll ex-matrix"><table><thead><tr><th>A × B</th>${head}<th>${L("注释格式","Annotation")}</th></tr></thead><tbody>${body}</tbody></table></div>
      <div id="ex-plan-details" class="ex-hint"></div>
      ${field(L("打开结果时的参考物种","Reference for viewing"),select("ex-plan-ref",[],"",L("显示参考","Display reference")))}
      ${muted(L("行是 A，列是 B。紫色为外类群。参考物种用于染色体比较，不会定根。超过单个桌面项目容量时，自动分卷并写出索引。","Row A × column B. Purple marks outgroups. The display reference does not set the root. Large plans produce multiple indexed projects."))}
      `;
    $("ex-plan-sheet").onchange=countPlan;
    countPlan();
  }
  function countPlan(){
    const cells=[...root.querySelectorAll(".ex-plan-cell:checked")],n=cells.length;
    const {ids,ingroup,outgroups}=planIDs(),m=ingroup.length;
    const used=new Set(),cross=new Set();
    let controls=0,self=0,outer=0,anchors=0;
    for(const c of cells){
      const i=+c.dataset.i,j=+c.dataset.j;
      used.add(ids[i]);used.add(ids[j]);
      if(i===j){self++;if(i>=m)outer++}
      else{
        cross.add(ids[i]);cross.add(ids[j]);
        if(i<m)anchors++;
        if(i<m&&j>=m)controls++;
      }
    }
    const ref=$("ex-plan-ref"),selected=ref.value;
    const valid=ids.filter(t=>cross.has(t)),auto=outgroups.find(t=>cross.has(t))||"";
    ref.innerHTML=options([["",L("自动","Automatic")+(auto?" · "+auto:"")],...valid],cross.has(selected)?selected:"");
    const need=m*(m-1)/2+m*outgroups.length,missing=ids.filter(k=>!used.has(k));
    $("ex-plan-details").textContent=[
      L("自比","Self")+" "+self,L("外群自比","Outgroup self")+" "+outer+"/"+outgroups.length,
      L("内外群比较","Focal × out")+" "+controls+"/"+(m*outgroups.length),
      L("建树种间对","Marker pairs")+" "+anchors+"/"+need,
      n>48?L("至少 ","At least ")+Math.ceil(n/48)+L(" 卷"," volumes"):"",
      missing.length?L("未参与 · ","Unused · ")+missing.join(", "):""
    ].filter(Boolean).join("   /   ");
    $("ex-plan-details").classList.toggle("ex-over",!!missing.length);
    $("ex-plan-count").textContent=number(n)+L(" 组比较"," pairs");
    $("ex-plan-count").classList.toggle("ex-over",n===0||!!missing.length);
  }
  function presetPlan(action){
    const {ingroup}=planIDs();
    for(const el of root.querySelectorAll(".ex-plan-cell")){
      const i=+el.dataset.i,j=+el.dataset.j;
      el.checked=action==="plan-all"||action==="plan-controls"&&(i===j||i<ingroup.length&&j>=ingroup.length)||
        action==="plan-anchors"&&i<ingroup.length&&i!==j||
        action==="plan-default"&&i<ingroup.length&&(i===j||j>=ingroup.length);
    }
    countPlan();
  }
  async function savePlan(){
    if(!$("ex-plan-form").reportValidity())return;
    if(!$("ex-plan-count"))throw Error(L("请先更新矩阵。","Update the matrix first."));
    const {ingroup,outgroups,ids}=planIDs();
    const pairs=Array.from(root.querySelectorAll(".ex-plan-cell:checked"),c=>[ids[c.dataset.i],ids[c.dataset.j]]);
    if(!pairs.length||new Set(pairs.flat()).size!==ids.length)
      throw Error(L("请至少选一组比较，每个物种至少出现一次。","Choose pairs covering every taxon."));
    const formats=Object.fromEntries(Array.from(root.querySelectorAll(".ex-plan-fmt"),(sel,i)=>[ids[i],sel.value]));
    const reference=$("ex-plan-ref").value||outgroups.find(k=>pairs.some(([a,b])=>a!==b&&(a===k||b===k)))||"";
    const parameters={threads:+$("ex-plan-threads").value,search:$("ex-plan-search").value,ks_limit:+$("ex-plan-limit").value};
    const plan={name:$("ex-plan-name").value,ingroup,outgroups,formats,pairs,reference,ks:$("ex-plan-ks").value,parameters};
    return saveFile(await post("tasks/family",plan));
  }
  async function prepare(action){
    const box=root.querySelector(`.ex-task-inputs[data-engine="${engine}"]`);
    if(!box.reportValidity())return;
    const parameters={};
    for(const el of box.querySelectorAll("[data-field]")){
      const k=el.dataset.field;
      parameters[k]=el.type==="checkbox"?el.checked:["method","search","ml_model"].includes(k)||k.startsWith("format_")?el.value:+el.value;
    }
    const template=action==="template", remote=action==="ssh-run", run=action==="run"||remote;
    const scale=engine==="cafe"&&!template&&$("ex-task-scale").value!==""?+$("ex-task-scale").value:null;
    const inputs=template?{}:await collect(box);
    message(L("准备运行文件…","Preparing job files…"));
    const outgroups=engine==="cafe"&&!template?$("ex-task-out").value.split(/[,，\s]+/).filter(Boolean):[];
    const task={engine,parameters,template,inputs,scale,outgroups};
    if(engine==="dates"&&!template&&$("ex-cal-mode")?.checked){
      inputs["calibrated.tre"]=E.project.tree;
      task.outgroups=V().outgroups;
      task.root_on=E.project.root_on||[];
      task.scale=+$("ex-cal-scale").value;
      task.calibrations=[...root.querySelectorAll(".ex-calibration")].map(el=>{
        const val=k=>el.querySelector(`[data-bound="${k}"]`).value;
        const item={clade:el.querySelector("select").value,lower:+val("lower"),upper:+val("upper"),source:val("source").trim()};
        if(!task.scale||!item.source||item.lower<=0||item.upper<=item.lower)throw Error(L("请补充单位、依据和有效的软上下界。","Provide units, source and meaningful soft bounds."));
        return item;
      });
    }
    const res=remote?await post("tasks/ssh-run",{...server(),task}):await post("tasks/prepare"+(run?"?run=true":""),task);
    message();
    if(!run)return saveFile(res);
    closeDialog();E.job=res;taskStatus();schedule();
  }
  const server=()=>({profile_id:$("ex-destination").value,bin_dir:$("ex-bin-dir").value.trim()});
  const ongoing=j=>["running","cancelling"].includes(j.status);
  const jobLabel=k=>({running:L("运行中","Running"),cancelling:L("停止中","Stopping"),cancelled:L("已停止","Stopped"),
    completed:L("已完成","Completed"),failed:L("未完成","Failed"),unknown:L("待查询","Check status")}[k]||k);
  async function history(){
    const rows=await post("tasks/history");
    dialog(L("进化分析任务记录","Evolution jobs"),muted(L("最近 50 次本机和 SSH 任务。选择条目后再查询，历史列表不会自动连服务器。","Last 50 local and SSH jobs. Only selecting a job can reconnect to its server."))+
      (rows.length?rows.map(r=>`<button type="button" class="ex-step" data-ex="resume" data-key="${esc(r.id)}">
      <span><b>${esc(engines[r.engine])} · ${r.ssh?"SSH":L("本机","Local")}</b>
      <small>${esc(r.id)}</small></span>${tag(jobLabel(r.status))}</button>`).join(""):notice(L("暂无历史记录。","No jobs yet."))),
      btn("tools",L("返回","Back")));
  }
  function stats(record){
    const labels={taxa:L("物种","Taxa"),valid_Ks_rows:L("有效 Ks 行","Valid Ks rows"),blocks:L("区块","Blocks"),
      collinear_pairs:L("非重复共线对","Distinct pairs"),estimated_pairs:L("有效 Ks 对","Measured pairs"),
      unestimated_pairs:L("缺失 Ks 对","Unestimated pairs"),partial_Ks_rows:L("只返回 ID","ID-only rows"),
      a_genes:L("A 基因","Genes in A"),b_genes:L("B 基因","Genes in B"),selected_cds:L("共线 CDS","Collinear CDSs"),
      a_input_features:L("A 候选记录","A candidates"),b_input_features:L("B 候选记录","B candidates"),
      a_dropped:L("A 筛除","A excluded"),b_dropped:L("B 筛除","B excluded"),
      a_tied_genes:L("A 同长择一","A ties"),b_tied_genes:L("B 同长择一","B ties"),
      wgdi:"WGDI",search:L("搜索方式","Search"),sites:L("对齐长度","Sites"),loci:L("基因区段","Loci"),matrix_type:L("矩阵格式","Matrix format"),
      anchor_rows:L("锚点行数","Anchor rows"),passing_hit_rows:L("达标比对行","Passing hits"),
      valid_medians:L("BlockInfo 有效中位数","BlockInfo medians"),input_families:L("提交家族","Families submitted"),
      ks_sampled:L("抽样区块","Sampled blocks"),ks_population:L("去重后区块","Distinct blocks"),
      original_families:L("原始家族","Original families"),zero_rows_removed:L("内群全零剔除","Ingroup zeros"),
      all_zero_removed:L("全零剔除","All-zero exclusions"),spread_removed:L("极差剔除","Range exclusions"),
      largest_spread:L("提交最大极差","Largest submitted range"),both_root_sides:L("根两侧均检出","On both root sides"),
      lambda:"λ",lambda_limit:L("λ 上界","λ limit"),neg_log_likelihood:"−ln L",
      rhat_flagged:L("R̂ 待核验","R-hat flags"),time_parameters:L("节点年代数","Node ages"),
      samples_per_chain:L("每链样本数","Samples per chain"),reconstructed_families:L("重建家族","Reconstructed families"),
      reported_branches:L("汇总表列出","Reported branches"),reconciled_branches:L("核对分支","Reconciled branches"),
      branches:L("分支数","Branches"),calibrations:L("软校准点","Soft bounds"),ma_per_unit:L("每单位 Ma","Ma per unit"),paml:"PAML"};
    return `<div class="ex-actions">${Object.entries(record.stats).map(([k,v])=>
      tag((Object.hasOwn(labels,k)?labels[k]:k)+" · "+(typeof v==="number"&&!k.startsWith("lambda")?number(v):String(v)),["rhat_flagged","unestimated_pairs","spread_removed","prior_rhat_flagged"].includes(k)&&v?"ex-warm":"")).join("")}</div>`+
      (record.calibrations?.length?`<div class="ex-scroll ex-smalltable"><table><thead><tr>
        <th>${L("校准节点的后代","Tips below node")}</th><th>${L("软界","Bounds")} (Ma)</th><th>${L("校准依据","Source")}</th>
        </tr></thead><tbody>${record.calibrations.map(c=>`<tr><td>${esc(c.clade.split("|").join(" + "))}</td>
          <td>${esc(c.lower)} – ${esc(c.upper)}</td><td>${esc(c.source)}</td></tr>`).join("")}</tbody></table></div>`:"")+
      record.notes.map(notice).join("");
  }
  function taskStatus(){
    const j=E.job, host=$("ex-task");
    if(!host)return;
    if(!j){host.innerHTML="";return}
    const status=jobLabel(j.status);
    const open=!!host.querySelector("details[open]")||j.status==="failed";
    const phase=j.log.trim().split("\n").pop()?.slice(0,100)||"";
    host.innerHTML=`<div class="ex-task ex-panel"><div class="ex-line ex-wrap">
      <div class="ex-actions">${tag((j.ssh?"SSH · ":"")+engines[j.engine]+" · "+status,["failed","unknown"].includes(j.status)?"ex-warm":"")}
        ${ongoing(j)?`<span>${esc(phase)} · ${j.elapsed}s</span>`:""}</div>
      <div class="ex-actions">
      ${j.status==="completed"?btn("job-download","results.zip","export")+btn("use-job",L("查看并回读","Review & import"),"open","ex-quiet"):""}
      ${j.status==="running"?btn("stop",L("停止","Stop")):""}
      ${j.status==="unknown"?btn("refresh-job",L("重新查询","Refresh")):""}
      ${ib("dismiss",ongoing(j)?L("暂停跟踪，任务继续运行","Pause tracking only"):L("收起任务","Dismiss"),"close")}</div></div>
      ${j.status==="unknown"?notice(L("没有确认运行结果。可重新查询或查看任务目录，请勿重复提交。","No confirmed outcome. Recheck the job or inspect its directory before resubmitting.")):""}
      <details ${open?"open":""}><summary>${L("运行记录与目录","Run details & folder")}</summary>
        ${stats(j)}<pre>${esc(j.folder)}\n${esc(j.log)}</pre></details></div>`;
  }
  function schedule(){
    clearTimeout(timer);
    if(E.job&&ongoing(E.job))timer=setTimeout(()=>poll(false),E.job.ssh?8000:1600);
  }
  async function poll(cancel){
    const key=E.job?.id;
    if(!key)return;
    clearTimeout(timer);
    const ticket=++E.tick;
    try{
      const j=await post("tasks/"+key+"/status"+(cancel?"?cancel=true":""));
      if(E.job?.id!==key||ticket!==E.tick)return;
      E.job=j;taskStatus();
      if(!ongoing(j))toast(engines[j.engine]+" · "+j.status);
      schedule();
    }catch(err){
      if(E.job?.id===key&&ticket===E.tick){
        message(err.message,true);
        if(ongoing(E.job))timer=setTimeout(()=>poll(false),E.job.ssh?30000:5000);
      }
    }
  }
  async function useResult(file=null,chain=1){
    jobData=file;
    message(L("检查结果文件…","Checking outputs…"));
    const data=file?await upload("tasks/import?chain="+chain,file):await post("tasks/"+E.job.id+"/use?chain="+chain);
    E.imported=data;
    dialog(engines[data.engine]+" · "+L("结果复核","Result review"),stats(data)+
      (data.engine==="dates"?field(L("选择一条链","Select chain"),select("ex-chain",[["1","Chain 1"],["2","Chain 2"]],String(chain),"Chain")):"")+
      muted(Object.values(data.files).map(f=>f.name+" · "+size(f.bytes)).join(" / "))+
      notice(L("这是分析输出，需独立检查参数、原始日志与估计质量。请在导入表单核对物种 ID、单位及输入文件。","Review parameters, logs and quality independently. Check names, units and input files in the next step.")),
      btn("new-job",L("新建项目","New project"),"add",E.result&&!S().demo?"":"ex-primary")+
      (data.engine==="dates"&&E.result&&!S().demo&&S().tree_unit==="Ma"?
        btn("compare-job",L("作为年代对照","Compare dates"),"ages","ex-quiet"):"")+
      (data.engine==="cafe"&&data.files.counts&&data.files.changes&&E.result&&!S().demo&&S().has_counts?
        btn("compare-job",L("作为家族对照","Compare fits"),"refit","ex-quiet"):"")+
      (E.result&&!S().demo?btn("merge-job",L("整合到当前项目","Merge into study"),"atlas","ex-primary"):""));
  }
  async function handle(k,key,b){
    switch(k){
    case "receipts":{
      const other=E.project?.time_reference;
      const fit=E.project?.family_reference;
      const records=[...S().receipts,...(other?.receipt?[other.receipt]:[]),...(fit?.receipt?[fit.receipt]:[])];
      return dialog(L("分析记录与质量提示","Run information & quality checks"),
      records.map(r=>`<div class="ex-group">${subhead(engines[r.engine]+(r===other?.receipt?" · B · "+other.label:r===fit?.receipt?" · B · "+fit.label:(r.engine==="dates"&&other||r.engine==="cafe"&&fit)?" · A":"")+(r.chain?" · Chain "+r.chain:"")+(r.comparison?" · "+r.comparison:""))}
        ${r.matrix_sha256?muted(L("原家族表","Original family table")+" · SHA-256 · "+r.matrix_sha256):""}
        ${stats(r)}${muted(Object.entries(r.parameters).map(([k,v])=>k+" = "+v).join(" · "))}
        ${r.toolchain?.python?`<details class="ex-tools-record"><summary>Python ${esc(r.toolchain.python)} · ${L("命令入口文件 SHA-256","Command entry point SHA-256")}</summary>
        ${Object.entries(r.toolchain).filter(([k])=>k!=="python").map(([k,v])=>muted(k+" · "+v)).join("")}
        ${muted(L("入口文件可能是脚本，请另存软件包与运行环境清单。","A command can be a wrapper. Keep a separate environment and dependency list."))}</details>`:""}
        ${muted("results.zip SHA-256 · "+r.job_sha256)}</div>`).join("")+
        muted(L("记录按输入摘要关联。项目包含记录和用于绘图的文件，完整日志及原始链请另存 results.zip。","Attached by file digests. Save results.zip separately for complete chains and tool outputs.")),"","ex-large");
    }
    case "new":case "edit":return newData(k==="edit");
    case "batch":return $("ex-batch-in").click();
    case "track-strip":return trackPreview(true);
    case "clear-file":{
      const el=b.closest(".ex-slot");el.querySelector("input").value="";mark(el,null);return;
    }
    case "add-pair":case "add-track":{
      const pair=k==="add-pair",box=$(pair?"ex-pairs":"ex-tracks");
      box.insertAdjacentHTML("beforeend",pair?pairRow():trackRow());
      box.lastElementChild.scrollIntoView({block:"nearest"});return;
    }
    case "remove-row":return b.closest(".ex-group").remove();
    case "analyse":return analyse();
    case "tools":return tools();
    case "guide-task":{
      const plan=key==="plan";
      if(!plan&&!Object.hasOwn(engines,key))return;
      engine=plan?"wgdi":key;
      await tools();
      if(plan)planPanel(true);
      return;
    }
    case "date-topology":engine="dates";await tools();$("ex-cal-mode")?.click();return;
    case "add-calibration":{
      const box=$("ex-cal-rows");
      if(box.childElementCount>=S().branches.filter(n=>n.tips.length>1).length)
        throw Error(L("已达到内部节点数。","No more internal nodes."));
      const selected=new Set([...box.querySelectorAll("select")].map(el=>el.value));
      box.insertAdjacentHTML("beforeend",calibrationRow());
      const el=box.lastElementChild.querySelector("select");
      el.value=[...el.options].find(o=>!selected.has(o.value))?.value||"";
      box.lastElementChild.scrollIntoView({block:"nearest"});return;
    }
    case "plan":case "plan-back":return planPanel(k==="plan");
    case "plan-default":case "plan-controls":case "plan-anchors":case "plan-all":case "plan-clear":return presetPlan(k);
    case "plan-update":return planMatrix();
    case "plan-download":return savePlan();
    case "coordinates":return coordinates();
    case "save-coordinates":return coordinateFile&&saveFile(coordinateFile);
    case "use-outgroups":$("ex-task-out").value=V().outgroups.join(", ");return;
    case "use-copies":{
      const box=root.querySelector('.ex-task-inputs [data-slot="families.tsv"]');
      box.outerHTML=slot("families.tsv",L("家族计数 / OrthoFinder","Counts / OrthoFinder"),E.project.orthogroups);
      return;
    }
    case "engine":return showTask(key);
    case "check":message(L("检查 PATH 中的命令…","Checking command availability…"));
      probe=$("ex-destination").value?await post("tasks/ssh-check",server()):await post("tasks/check");
      message();return showProbe();
    case "history":return history();
    case "refresh-job":return poll(false);
    case "resume":{
      const j=await post("tasks/"+key+"/status");
      ++E.tick;E.job=j;closeDialog();taskStatus();schedule();return;
    }
    case "template":case "kit":case "run":case "ssh-run":return prepare(k);
    case "stop":return poll(true);
    case "dismiss":++E.tick;clearTimeout(timer);E.job=null;return taskStatus();
    case "job-download":return saveFile(await post("tasks/"+E.job.id+"/download"));
    case "use-job":return useResult();
    case "import-job":return $("ex-use-zip").click();
    case "merge-job":case "new-job":case "compare-job":{
      const chain=$("ex-chain");
      if(chain&&+chain.value!==E.imported.chain){
        await useResult(jobData,+chain.value);
      }
      newData(k!=="new-job",E.imported,k==="compare-job");jobData=null;E.imported=null;return;
    }
    }
  }
  E.tick=0;
  function loadFormat(tree,counts,note){
    if(E.processing||$("ex-dialog").open)throw Error(L("请先结束当前操作。","Finish the current action first."));
    newData();
    for(const [key,f] of [["tree",new File([tree],"tree.nwk")],["orthogroups",new File([counts],"families.tsv")]]){
      const box=$("ex-tree-in").querySelector('[data-slot="'+key+'"]');
      mark(box,f);attached.set(box,f);
    }
    $("ex-scale").value="1";
    $("ex-name").value=L("格式示例 · 五物种片段","Format excerpt · five species");
    const p=document.createElement("p");
    p.className="cv-feedback";p.textContent=note;
    $("ex-tree-in").before(p);
  }
  window.EvolutionInputs={handle,taskStatus,loadFormat};
})();
