/* Local, explicit file handles only. No folder scans and no persistent storage.
   An index describes listed comparisons. It is not evidence of biological absence. */
(() => {
  "use strict";
  const {E,L,upload,tracked,adopt,change,busy,dialog,btn,field,select,muted,notice,tag,number,message,closeDialog}=window.Evolution.inputs;
  let index=null, selection=null, focus="", role="", part="", files=new Map();
  let opened=null;
  const input=' <input type="file" id="ex-vol-select" accept=".zip,.tsv" multiple hidden>';
  const prompt=()=>L("选择索引和分卷","Select index and volumes");
  const samePart=()=>opened&&opened.project===E.project&&opened.index===index&&opened.part===selection?.part;
  const key=(a,b)=>[a,b].sort().join("|");
  const partName=p=>L("第 "+p+" 卷","Part "+p);
  const pair=e=>e.left+" × "+e.right;
  const side=t=>index.out.has(t)?"ex-violet":"";
  const rawLabel=()=>L("原始区块 / 锚点","Raw blocks / anchors");
  function matching(e){
    if(part&&String(e.part)!==part)return false;
    if(focus&&e.left!==focus&&e.right!==focus)return false;
    const a=index.out.has(e.left),b=index.out.has(e.right);
    if(role==="cross")return a!==b;
    if(role==="in")return e.left!==e.right&&!a&&!b;
    if(role==="out")return e.left!==e.right&&a&&b;
    return role!=="self"||e.left===e.right;
  }
  function facts(){
    let text="", label=L("请点选比较","Select a comparison");
    if(selection){
      const e=selection;
      const short=files.has(e.file),active=samePart();
      text=`<div class="ex-vol-title">${tag(partName(e.part))}
        <span>${L("计划行","Plan row")} ${e.row}</span></div>
        <strong>${esc(pair(e))}</strong>
        <div>${rawLabel()}<b>${number(e.blocks)} / ${number(e.anchors)}</b></div>
        <span class="ex-vol-path">${esc(e.file)}</span>
        <span title="SHA-256 · ${e.sha256}">SHA-256　${e.sha256.slice(0,12)}…</span>
        <span>${active?L("当前分卷已核对","Verified, currently open"):short?L("已选文件，打开时核对","Selected, checked on open"):L("请指定此卷的 ZIP","Choose this ZIP to continue")}</span>`;
      label=active?L("在本卷查看点图","View dot plot"):short?L("核对并打开点图","Verify and open"):L("选取此卷并打开","Choose ZIP and open");
    }else text=muted(L("当前筛选没有收录的比较。请换一组条件。","No indexed comparison matches these filters."));
    $("ex-vol-facts").innerHTML=text;
    $("ex-vol-selection").textContent=selection?[partName(selection.part),pair(selection)].join(" · "):"";
    $("ex-vol-go").textContent=label;
    $("ex-vol-go").disabled=!selection;
  }
  function pick(e){
    if(E.processing)return;
    selection=e;
    message();
    for(const b of $("ex-vol-map").querySelectorAll("[data-row]")){
      b.setAttribute("aria-pressed",String(+b.dataset.row===e.row));
    }
    facts();
  }
  function matrix(){
    const rows=index.entries.filter(matching);
    const taxa=index.taxa.map(t=>t.id);
    const shown=new Map(rows.map(e=>[key(e.left,e.right),e]));
    if(!rows.includes(selection))selection=rows[0]||null;
    $("ex-vol-shown").textContent=number(rows.length)+" / "+number(index.entries.length)+L(" 组"," pairs");
    const cols=focus?[focus,...taxa.filter(t=>t!==focus)]:taxa;
    const header=cols.map(t=>`<th scope="col">${tag(t,side(t))}</th>`).join("");
    const body=(focus?[focus]:cols).map((a,i)=>`<tr><th scope="row">${tag(a,side(a))}</th>`+
      cols.map((b,j)=>{
        if(j<i)return '<td class="ex-vi-lower"></td>';
        const k=key(a,b), e=shown.get(k);
        if(!e)return index.pairs.has(k)?'<td></td>':`<td class="ex-vi-missing" title="${L("索引未列出","Unlisted")}">·</td>`;
        const title=pair(e)+" · "+partName(e.part)+" · "+rawLabel()+" "+number(e.blocks)+" / "+number(e.anchors);
        const cls=index.out.has(a)||index.out.has(b)?"ex-vi-control":"";
        return `<td><button type="button" class="${cls}" data-row="${e.row}" title="${esc(title)}"
          aria-label="${esc(title)}" aria-pressed="${selection===e}">${e.part}</button></td>`;
      }).join("")+"</tr>").join("");
    const table=$("ex-vol-map");
    table.innerHTML=`<table><thead><tr><th scope="col">${L("卷号","Part")}</th>${header}</tr></thead><tbody>${body}</tbody></table>`;
    table.onclick=ev=>{
      const b=ev.target.closest("button[data-row]");
      if(b)pick(index.byRow.get(+b.dataset.row));
    };
    facts();
    const current=table.querySelector('[aria-pressed="true"]');
    if(current){
      const corner=table.querySelector("thead th");
      const dx=current.offsetLeft+(current.clientWidth-table.clientWidth-corner.offsetWidth)/2;
      const dy=current.offsetTop+(current.clientHeight-table.clientHeight-corner.offsetHeight)/2;
      table.scrollLeft=Math.max(0,dx);
      table.scrollTop=Math.max(0,dy);
    }
  }
  function show(){
    const choose=btn("vol-select",prompt(),"open",index?"ex-quiet":"ex-primary")+input;
    const title=L("多物种 WGDI · 分卷索引","Multi-species WGDI · Volume index");
    if(!index){
      dialog(title,`<div class="ex-vol-intro"><b>PhytoFlow_index_*.tsv</b>
        ${muted(L("多物种计划分卷或部分汇集时会生成索引。选择一份原始 TSV，可同时选取对应的 ZIP，也可点到需要的比较后再选单卷。","Select one original TSV from a split or partial collection. You can include the ZIPs or choose a single file later."))}
        ${muted(L("只在打开目标卷时读取它的内容。请先确认数据来源可信，摘要校验不能证明作者身份。","Only the target ZIP is read when you open it. Use a trusted source. Digests do not authenticate authors."))}</div>`,choose);
    }else{
      const taxa=[["",L("全部物种","All taxa")],...index.taxa.map(t=>[t.id,t.id+(t.outgroup?L(" · 外群"," · OUT"):"")])];
      const kinds=[["",L("全部比较","All comparisons")],["cross",L("内群 × 外群","Ingroup × outgroup")],["self",L("全部自比","All self")],
        ["in",L("内群间","Between ingroup taxa")],["out",L("外群间","Between outgroup taxa")]];
      const parts=[["",L("全部分卷","All volumes")],...index.parts.map(p=>[String(p),partName(p)])];
      dialog(title,`<div class="ex-vol-stats"><div class="ex-actions">
          ${tag(number(index.parts.length)+L(" 卷"," volumes"))}
          ${tag(number(index.taxa.length-index.out.size)+L(" 个内群物种"," ingroup taxa"))}
          ${tag(number(index.out.size)+L(" 个外群物种"," outgroup taxa"),"ex-violet")}
          <span>${L("已指定 ZIP","ZIPs selected")} ${files.size}/${index.parts.length}</span>
        </div>${choose}</div>
        <div class="ex-vol-filters">${field(L("查找物种","Find a taxon"),select("ex-vol-taxon",taxa,focus,L("物种","Taxon")))}
        ${field(L("比较范围","Comparison"),select("ex-vol-role",kinds,role,L("范围","Category")))}
        ${field(L("卷号","Part"),select("ex-vol-part",parts,part,L("卷号","Part")))}
        <b id="ex-vol-shown" aria-live="polite"></b></div>
        <div class="ex-vol-grid"><div>
          <div id="ex-vol-map" tabindex="0" aria-label="${L("选择比较","Select a comparison")}"></div>
          ${muted(L("数字为卷号，紫色涉及外群。· 表示索引未列出，空白为筛选隐藏或对称格。索引只统计已列物种，不能据此推断信号缺失。","Numbers are volumes. Violet marks outgroup comparisons. A dot means unlisted. Blanks are filtered or mirrored. Only indexed taxa are shown. Missing data are not evidence of absence."))}
        </div><aside id="ex-vol-facts" aria-live="polite"></aside></div>
        <div class="ex-vol-meta">${index.named?L("索引文件名摘要通过","Index filename digest checked"):L("自定义文件名，无法核对原索引名","Renamed index, original name not checked")} · SHA-256 ${index.sha256.slice(0,16)}…</div>
        ${muted(L("打开新卷会替换当前项目，请先导出要保留的修改。仅使用可信来源，核对范围为目标卷及其中所有比较。","Save any changes before opening a different volume. Use a trusted source. Checks apply to the selected ZIP and all its indexed entries."))}
        <input type="file" id="ex-vol-one" accept=".zip" hidden>`,
        '<span id="ex-vol-selection"></span>'+btn("vol-clear",L("移除索引","Forget index"))+btn("vol-open","","","ex-primary",'id="ex-vol-go"'),"ex-volumes");
      matrix();
      for(const id of ["ex-vol-taxon","ex-vol-role","ex-vol-part"]){
        $(id).onchange=()=>{
          if(E.processing)return;
          focus=$("ex-vol-taxon").value;role=$("ex-vol-role").value;part=$("ex-vol-part").value;
          message();matrix();
        };
      }
      $("ex-vol-one").onchange=ev=>{
        const file=ev.target.files[0];
        ev.target.value="";
        if(file)busy(()=>openFile(file));
      };
    }
    $("ex-vol-select").onchange=ev=>{
      const files=Array.from(ev.target.files);
      ev.target.value="";
      if(files.length)busy(()=>read(files));
    };
  }
  async function read(chosen){
    const indexes=chosen.filter(f=>/\.tsv$/i.test(f.name));
    if(indexes.length>1||(!index&&!indexes.length))throw Error(L("请选择一份原始分卷索引 TSV。","Select a single original volume index TSV."));
    const next=indexes.length?await upload("volumes?name="+encodeURIComponent(indexes[0].name),indexes[0]):index;
    const valid=new Set(next.entries.map(e=>e.file));
    const zips=chosen.filter(f=>!indexes.includes(f));
    if(zips.some(f=>!valid.has(f.name))||new Set(zips.map(f=>f.name)).size!==zips.length){
      throw Error(L("有重复文件或文件名不属于此索引。重命名的分卷可单独打开。","Duplicate file or name not listed here. Choose renamed ZIPs individually."));
    }
    if(index!==next){
      next.out=new Set(next.taxa.filter(t=>t.outgroup).map(t=>t.id));
      next.taxa.sort((a,b)=>Number(a.outgroup)-Number(b.outgroup)||a.id.localeCompare(b.id,"en",{numeric:true}));
      next.parts=[...new Set(next.entries.map(e=>e.part))].sort((a,b)=>a-b);
      next.byRow=new Map(next.entries.map(e=>[e.row,e]));
      next.pairs=new Set(next.entries.map(e=>key(e.left,e.right)));
      index=next;files.clear();selection=next.entries[0];
      focus=role=part="";opened=null;
    }
    for(const f of zips)files.set(f.name,f);
    show();
  }
  async function openFile(file){
    const e=selection;
    E.waitTitle=L("正在核对","Checking")+" · "+partName(e.part);
    E.waitDetail=L("核对文件摘要、外群与原始任务，打开点图。","Checking digest, roles and original jobs before plotting.");
    try{
      const result=await tracked("volumes/"+index.id+"/"+e.row,file,upload);
      adopt(result);
      files.set(e.file,file);
      opened={project:E.project,index,part:e.part};
    }catch(err){
      if(files.get(e.file)===file&&!err.message?.includes("Read cancelled."))files.delete(e.file);
      if($("ex-vol-facts"))facts();
      throw err;
    }
  }
  function open(){
    if(!selection)return;
    if(samePart())return change({chart:"dots",comparison:pair(selection),window:null,block:""});
    const file=files.get(selection.file);
    if(file)return openFile(file);
    $("ex-vol-one").click();
  }
  function clear(){
    files.clear();index=selection=opened=null;
    focus=part=role="";
    closeDialog();
  }
  window.EvolutionVolumes={show,read,open,clear};
})();
