/* Local figure workspace. Figures are captured as immutable,
   validated snapshots. Captions and ordering are editable independently. */
window.Story=(()=>{
  "use strict";
  const L=(a,b)=>state.lang==="zh"?a:b;
  const root=$("view-story"), limit=18, maxBytes=32*1024**2;
  const post=(action,body)=>api("/api/figures/"+action,{method:"POST",headers:{"Content-Type":"application/octet-stream"},body});
  const button=(k,v,style="secondary",ext="")=>`<button type="button" id="book-${k}" class="btn small ${style}" ${ext}>${v}</button>`;
  const fileLink=result=>{
    const q=new URLSearchParams({download:"1"});
    if(FILE_TOKEN)q.set("token",FILE_TOKEN);
    return result.file+"?"+q.toString();
  };
  async function save(result){
    if(window.pywebview?.api?.save_chart){
      const saved=await window.pywebview.api.save_chart(result.render_id,result.format);
      if(saved)toast(t("bc_saved"));
      return !!saved;
    }
    const a=document.createElement("a");a.href=fileLink(result);a.download=result.name;
    document.body.appendChild(a);a.click();a.remove();return true;
  }
  async function svgFile(file){
    if(!/^\/api\/(?:charts\/file|jobs\/)/.test(file))throw Error("Artifact unavailable");
    const res=await fetch(file,{headers:{"X-PhytoFlow-Token":API_TOKEN}});
    if(!res.ok)throw Error(L("图形已过期，请重新绘制。","Figure expired. Render again."));
    return res.text();
  }
  const native=()=>!!window.pywebview?.api?.save_chart;
  function download(blob,name){
    const fmt=({svg:"single",png:"image",tsv:"table",webm:"webm",mp4:"mp4"})[name.split(".").at(-1)];
    if(native()&&fmt)return post(fmt,blob).then(save).catch(e=>{toast(e.message);return false;});
    const a=document.createElement("a");a.href=URL.createObjectURL(blob);a.download=name;
    document.body.appendChild(a);a.click();a.remove();
    setTimeout(()=>URL.revokeObjectURL(a.href),60000);return true;
  }

  const fresh=()=>({title:"",intro:"",columns:2,names:true,items:[]});
  let book=fresh(),selected=0,panel=false,working=false,dirty=false,revision=0,local=null;
  const A=i=>String.fromCharCode(65+i);
  const url=item=>item.url??(item.url=URL.createObjectURL(new Blob([item.svg],{type:"image/svg+xml"})));
  const dispose=item=>{if(item.url)URL.revokeObjectURL(item.url);};
  const bytes=item=>item.size??(item.size=new Blob([item.svg]).size);
  function changed(){dirty=true;revision++;updateCount();}
  function updateCount(){
    $("pf-basket").querySelector("b").textContent=book.items.length;
    if($("book-saved"))$("book-saved").textContent=dirty?L("修改未保存","Unsaved changes"):
      local?.marker===revision?L("本机已保存 · 修订 ","Saved locally · r")+local.revision:
      local?L("已生成图册 · 本机草稿未更新","Book generated · draft unchanged"):L("已生成图册","Book generated");
    if($("book-store"))$("book-store").textContent=local?L("更新本机草稿","Update draft"):L("保存到本机","Save locally");
  }
  const clean=({hash,raster,size,url,...item})=>item;
  const payload=()=>({...book,title:book.title.trim()||L("研究报告","Research report"),lang:state.lang,items:book.items.map(clean)});
  const status=i=>i.demo===true?L("合成示例","Synthetic"):i.demo===false?L("导入数据","User data"):L("来源待核对","Verify origin");
  const head=i=>i.name||i.source;
  function assign(item){
    if(book.items.length>=limit||book.items.reduce((n,i)=>n+bytes(i),0)+bytes(item)>maxBytes)
      throw Error(L("每份图册限 18 幅图、32 MiB。请先保存并新建图册。","Limit 18 figures and 32 MiB. Save the current book first."));
    book.items.push(item);book.brief?.notes.push("");selected=book.items.length-1;changed();
  }
  async function normalize(data){
    const validated=await post("check",data.svg);
    const item={name:"",caption:"",talk:"",method:"",full:false,demo:null,...data,...validated};
    // Headings and notes copied from long plot labels still need to fit the editor.
    for(const [key,limit] of Object.entries({name:180,source:125,caption:1600,talk:320,method:1600})){
      const chars=Array.from(String(item[key]??""));
      if(chars.length>limit)item[key]=chars.slice(0,limit-1).join("")+"…";
    }
    return item;
  }
  async function add(data){
    if(working){toast(L("当前报告正在处理，请稍后添加。","Please finish the current export first."));return false;}
    try{
      const snapshot=book;
      const item=await normalize(data);
      if(snapshot!==book)return false;
      const idx=book.items.findIndex(i=>i.hash===item.hash);
      if(idx>=0&&!confirm(L("图 "+A(idx)+" 的图形相同。仍要添加一份吗？","Same figure as "+A(idx)+". Add another copy?")))return false;
      assign(item);panel=false;
      if(root.classList.contains("active"))show();
      toast(L("已加入研究报告 · 图 ","Added to report · ")+A(selected)+"　"+head(item));
      return true;
    }catch(e){toast(e.message);return false;}
  }
  function research(k,d,chart,note){
    const fmt=v=>typeof v==="number"?v.toLocaleString("en-US"):v;
    const metrics=[...$("rs-output").querySelectorAll(".rs-kpi>div")].map(el=>el.lastElementChild.textContent+" "+el.firstElementChild.textContent);
    const mode=[...$("rs-output").querySelectorAll("[data-mode][aria-pressed=true],[data-filter][aria-pressed=true]")].map(el=>el.textContent.trim()).join(" · ");
    const inputs=d.data,result=d.result;
    const args={
      assembly:L("GC 仅按 A、C、G、T 计算。","GC uses A, C, G and T only."),
      pan:L("软核心阈值 ","Soft-core cutoff ")+inputs.soft,
      panfamily:L("软核心阈值 ","Soft-core cutoff ")+inputs.soft,
      family:L("按物种与基因 ID 计数，参考版本可能属于同一物种。","Counts use species and gene ID. Reference versions may belong to one species."),
      rna:L("对照 ","Control ")+inputs.control+" · BH < "+inputs.alpha+" · |log₂FC| ≥ "+inputs.effect,
      network:(inputs.module||L("全部模块","All modules"))+" · TOM ≥ "+fmt(inputs.weight)+" · |GS|, |MM| > "+fmt(inputs.hub)
    }[k];
    const extra=inputs.fit_origin?["GS "+inputs.fit_origin.trait,"β "+inputs.fit_origin.power,FitPlots.rule(inputs.fit_origin.rule),
      L("导出边 ","Exported edges ")+inputs.fit_origin.exported+" / "+inputs.fit_origin.passing]:[];
    if(inputs.fit_origin?.original_trait&&inputs.fit_origin.original_trait!==inputs.fit_origin.trait)
      extra.push(L("重算 GS，原始目标 ","GS recalculated from fitted target ")+inputs.fit_origin.original_trait);
    if(k==="panfamily"&&d.mode.focus!=null)extra.push(result.plot.heat[d.mode.focus][0]);
    return add({source:Workspace.label(k),name:chart.querySelector("title")?.textContent||Workspace.label(k),
      caption:note||args,method:[...metrics,args,mode,...extra].filter(Boolean).join(" · "),demo:d.demo,svg:chart.outerHTML});
  }

  const draft=body=>post("drafts",JSON.stringify(body));
  const refOf=record=>({key:record.key,revision:record.revision});
  async function storeDraft(copy=false){
    if(working||!book.items.length)return;
    await task(L("正在保存本机草稿…","Saving a local draft…"),async()=>{
      const marker=revision,cursor=local&&!copy?refOf(local):{};
      const response=await draft({operation:"save",project:payload(),...cursor});
      local={...response,marker};
      if(marker===revision)dirty=false;
      updateCount();
      toast(copy?L("已切换到新副本","Now editing a copy"):L("本机草稿已保存","Local draft saved"));
    });
  }
  async function drafts(){
    if(working)return;
    const d=Workspace.dialog("bk-shelf",L("本机草稿","Local drafts"),
      `<p>${L("草稿保存在此设备的应用数据目录，包含图中的样本名、图注和方法。共用设备请留意隐私。外发或备份请另存图册 ZIP。",
      "Drafts keep figures, visible sample names, notes and methods in local app storage. Check privacy on shared devices. Export a book ZIP for sharing or backup.")}</p>
       <div id="bk-shelf-error" class="rs-status rs-error" role="alert"></div>
       <div id="bk-folder" aria-live="polite"></div>
       <footer><div id="bk-pager"></div>${book.items.length?button("copy",L("将当前报告另存为副本","Save a copy of this report")):""}</footer>`);
    const live=()=>d.open&&d.isConnected;
    let busy=false,page=0;
    const during=async fn=>{
      if(busy||!live())return;
      busy=true;
      $("bk-shelf-error").textContent="";
      $("bk-folder").inert=true;
      try{await fn();}
      catch(e){if(live())$("bk-shelf-error").textContent=e.message;}
      finally{busy=false;if(live())$("bk-folder").inert=false;}
    };
    if($("book-copy"))$("book-copy").onclick=()=>{if(!busy){d.close();storeDraft(true);}};
    async function list(){
      const res=await draft({operation:"list",page});
      if(!live())return;
      page=res.page;
      const shortTime=t=>new Date(t).toLocaleString(state.lang==="zh"?"zh-CN":"en-GB");
      const count=Math.ceil(res.total/res.size);
      $("bk-folder").innerHTML=res.items.length?res.items.map((rec,i)=>
        `<article><div><strong>${esc(rec.title||L("研究报告","Research report"))}</strong>
        ${rec.key===local?.key?`<b>${L("当前","Current")}</b>`:""}
        <small>${rec.panels} ${L("幅图","figures")} · ${shortTime(rec.updated)} · ${L("修订 ","Revision ")}${rec.revision}</small></div>
        <button type="button" class="btn small secondary" data-bk-open="${i}">${L("打开","Open")}</button>
        <button type="button" class="btn small ghost" data-bk-remove="${i}">${L("删除","Delete")}</button></article>`).join(""):
        `<p>${L("还没有草稿。添加图形后，点“保存到本机”或按 Ctrl / ⌘ + S。","No drafts yet. Add a figure, then use Save locally or Ctrl / ⌘ + S.")}</p>`;
      $("bk-folder").onclick=e=>{
        const op=e.target.closest("[data-bk-open],[data-bk-remove]");
        if(!op||busy)return;
        const remove=op.dataset.bkRemove!=null;
        const rec=res.items[+(remove?op.dataset.bkRemove:op.dataset.bkOpen)];
        if(remove){
          if(!confirm(L("删除本机草稿？已导出的文件不受影响。此操作无法撤销。","Delete this local draft? Exports are kept. This cannot be undone.")+"\n"+rec.title))return;
          during(async()=>{
            await draft({operation:"remove",...refOf(rec)});
            if(rec.key===local?.key){local=null;dirty=true;updateCount();}
            if(live())await list();
          });
          return;
        }
        if(dirty&&!canDiscard())return;
        during(async()=>{
          const restored=await draft({operation:"open",...refOf(rec)});
          if(!live())return;
          delete restored.lang;
          d.close();replace(restored,rec);
        });
      };
      $("bk-pager").innerHTML=count<=1?"":`<button class="btn small secondary" type="button" ${page?"":"disabled"} id="bk-pre">←</button>
       ${page+1} / ${count} <button class="btn small secondary" type="button" ${page+1<count?"":"disabled"} id="bk-post">→</button>`;
      if(count>1)for(const [id,dir] of [["bk-pre",-1],["bk-post",1]])$(id).onclick=()=>during(()=>{page+=dir;return list();});
    }
    during(list);
  }
  document.addEventListener("keydown",event=>{
    if((event.ctrlKey||event.metaKey)&&!event.altKey&&!event.shiftKey&&event.key.toLowerCase()==="s"&&
       root.classList.contains("active")&&book.items.length&&!document.querySelector("dialog[open]")){
      event.preventDefault();
      if(!event.repeat)storeDraft();
    }
  });
  function show(){
    const n=book.items.length,rec=book.items[selected];
    const editor=L("编辑图注","Edit captions"),preview=L("预览组图","Preview plate");
    root.innerHTML=`<header class="view-header"><div><h1>${L("研究报告","Research report")}<small>Figure book</small></h1>
      <p>${L("收集不同分析的图，写下解读，再导出组图、报告或讲解。","Collect figures, add notes and export a panel, report or presentation.")}</p></div>
      <div class="header-actions">
        ${n?button("new",L("新建","New")):""}
        ${button("drafts",L("本机草稿","Local drafts"))}
        ${n?button("store",L("保存到本机","Save locally"),"secondary",'title="Ctrl / ⌘ + S"'):""}
        <button type="button" class="btn small secondary" id="book-load">${L("打开图册 ZIP","Open book ZIP")}</button>
        <input type="file" id="book-file" accept=".zip" hidden></div></header>
      <div id="book-status" class="rs-status" role="status"></div>`;
    $("book-file").onchange=e=>{const f=e.target.files[0];e.target.value="";if(f)load(f);};
    $("book-load").onclick=()=>$("book-file").click();
    $("book-drafts").onclick=drafts;
    if($("book-store"))$("book-store").onclick=()=>storeDraft();
    if(!n){
      root.insertAdjacentHTML("beforeend",`<section class="bk-empty">
        <div class="bk-art" aria-hidden="true"><i>A</i><i>B</i><i>C</i></div>
        <h2>${L("从第一张结果图开始","Start with one figure")}</h2>
        <p>${L("在分析结果或绘图工坊点击“加入报告”。保留当时的图形、方法与说明，调整原分析不会改变已收集的图。","Use Add to report on a result or chart. Snapshots keep their figure, method and notes when the original changes.")}</p>
        <div class="rs-actions">${button("demo",L("体验三图示例","Try a three-figure book"),"primary")}
         ${button("studio",L("去绘图工坊","Go to plot studio"))}</div></section>
        <p class="bk-advice">${L("草稿需主动保存。退出前可保存到本机，或另存图册 ZIP 以便继续编辑。","Drafts are manual. Save locally or save a book ZIP before closing to continue editing later.")}</p>`);
      $("book-studio").onclick=()=>switchView("studio");
      $("book-demo").hidden=!PlantStudies.available;
      $("book-demo").onclick=demo;
      return;
    }
    root.insertAdjacentHTML("beforeend",`<div class="bk-toolbar">
      <div><strong>${n} / ${limit}</strong> <span>${L("幅图","figures")}</span> <span id="book-saved"></span></div>
      <div class="rs-actions">
       ${button("brief",L("一页图解","Brief"))}${button("play",L("演示","Present"))}
       ${button("svg",L("组图 SVG","Panel SVG"))}${button("html",L("报告 HTML","HTML report"))}
       ${button("slides",L("讲解幻灯","Slides"))}${button("film",L("短视频","Video"))}
       ${button("zip",L("保存图册 ZIP","Save book ZIP"),"primary")}
      </div></div>
      <section class="bk-head">
        <div><label for="book-title">${L("报告标题","Report title")}</label>
          <input id="book-title" maxlength="180" placeholder="${L("研究报告","Research report")}" value="${esc(book.title)}"></div>
        <div><label for="book-intro">${L("研究问题与摘要","Question and summary")}</label>
          <textarea id="book-intro" rows="2" maxlength="2400" placeholder="${L("用一两句话说明研究问题和证据范围。","Describe the question and scope of evidence.")}">${esc(book.intro)}</textarea></div>
      </section>
      <div class="bk-layout">
        <aside class="bk-index"><header><strong>${L("图序","Figures")}</strong>
          <div>${button("up","↑","secondary",`aria-label="${L("上移","Move up")}" ${!selected?"disabled":""}`)}
           ${button("down","↓","secondary",`aria-label="${L("下移","Move down")}" ${selected===n-1?"disabled":""}`)}</div></header>
          <nav id="book-list">${book.items.map((i,j)=>`<button type="button" data-index="${j}" aria-pressed="${j===selected}">
            <b>${A(j)}</b><img alt="" src="${url(i)}"><span><strong>${esc(head(i))}</strong>
            <small>${esc(i.source)} · ${status(i)}</small></span></button>`).join("")}</nav>
          <div class="bk-foot">${button("remove",L("移除所选","Remove selected"))}</div>
        </aside>
        <article class="bk-content">
          <div class="rs-inline"><button id="book-edit" aria-pressed="${!panel}">${editor}</button>
            <button id="book-preview" aria-pressed="${panel}">${preview}</button>
            <label class="bk-check"><input id="book-wide" type="checkbox" ${rec.full?"checked":""}>${L("图 ","Panel ")+A(selected)+L(" 独占一行"," full row")}</label></div>
          <div id="book-detail"></div>
        </article>
      </div>
      <p class="bk-advice">${L("报告包含图中可见的名称和你的文字，不含源矩阵。提交前请核对隐私、示例标记与数据权限。图册 ZIP 可重新打开，复现计算还需原分析包。","Reports include visible labels and notes. Verify privacy and data rights. Reopen the ZIP to edit. Retain original analysis bundles for reproducibility.")}</p>`);
    updateCount();details();
    $("book-new").onclick=()=>{if(canDiscard())replace(fresh());};
    $("book-title").oninput=e=>{book.title=e.target.value;changed();};
    $("book-intro").oninput=e=>{book.intro=e.target.value;changed();};
    $("book-list").onclick=e=>{const b=e.target.closest("[data-index]");if(b)focus(+b.dataset.index);};
    $("book-up").onclick=()=>move(-1);
    $("book-down").onclick=()=>move(1);
    $("book-remove").onclick=()=>{
      if(!confirm(L("从报告中移除这幅图及其图注？","Remove this figure and its caption?")))return;
      if(book.brief){
        const spec=book.brief;
        spec.notes.splice(selected,1);
        spec.panels=spec.panels.filter(k=>k!==selected).map(k=>k>selected?k-1:k);
        if(!spec.panels.length)book.brief=null;
      }
      dispose(rec);book.items.splice(selected,1);selected=Math.max(0,Math.min(selected,n-2));changed();show();
    };
    $("book-preview").onclick=()=>{panel=true;details();};
    $("book-edit").onclick=()=>{panel=false;details();};
    $("book-wide").onchange=e=>{rec.full=e.target.checked;changed();if(panel)details();};
    function briefStatus(){
      $("book-brief").textContent=L("一页图解","Brief")+(book.brief?" · "+book.brief.panels.length:"");
    }
    briefStatus();
    $("book-brief").onclick=()=>{
      const target=book;
      ResearchBrief.edit(payload(),{url:i=>url(target.items[i]),post,save,svgFile,download,
        apply:value=>{if(book===target){target.brief=value;changed();briefStatus();}}});
    };
    $("book-play").onclick=()=>present();
    $("book-film").onclick=()=>{
      const target=book,refs=book.items.slice();
      StoryMovie.show(refs.map(i=>({...i,url:url(i),status:status(i)})),book.title,download,(k,text)=>{
        if(book!==target||target.items[k]!==refs[k]||refs[k].talk===text)return;
        refs[k].talk=text;
        if(selected===k&&$("book-talk"))$("book-talk").value=text;
        changed();
      },selected);
    };
    for(const fmt of ["zip","svg","html","slides"])$("book-"+fmt).onclick=()=>publish(fmt);
    root.querySelectorAll("button").forEach(b=>{if(working)b.disabled=true;});
  }
  function focus(i){
    const scroll=window.scrollY;
    selected=i;show();window.scrollTo(0,scroll);
    const el=$("book-list")?.querySelector("[aria-pressed=true]");
    if(el){$("book-list").scrollTop=el.offsetTop-80;el.focus({preventScroll:true});}
  }
  function move(dir){
    const i=selected+dir;
    if(i<0||i>=book.items.length)return;
    if(book.brief){
      const spec=book.brief;
      spec.panels=spec.panels.map(k=>k===i?selected:k===selected?i:k);
      [spec.notes[selected],spec.notes[i]]=[spec.notes[i],spec.notes[selected]];
    }
    [book.items[selected],book.items[i]]=[book.items[i],book.items[selected]];changed();focus(i);
  }

  function details(){
    $("book-edit").setAttribute("aria-pressed",String(!panel));
    $("book-preview").setAttribute("aria-pressed",String(panel));
    const rec=book.items[selected],box=$("book-detail");
    if(panel){
      const cols=Math.min(book.columns,book.items.length);
      box.innerHTML=`<div class="bk-tools">
        <label>${L("组图列数","Columns")} <select id="book-columns">${[1,2,3].map(n=>`<option ${book.columns===n?"selected":""}>${n}</option>`).join("")}</select></label>
        <label class="bk-check"><input id="book-names" type="checkbox" ${book.names?"checked":""}>${L("分图标题","Panel titles")}</label>
        <small>${L("点击分图编辑图注","Select a panel to edit")}</small></div>
        <div class="bk-canvas"><div class="bk-panel" style="--cols:${cols}">${book.items.map((v,i)=>`<button type="button" data-card="${i}" class="${v.full?"full":""}">
        <div><b>${A(i)}</b><span>${book.names?esc(head(v)):""}</span><em>${v.demo===false?"":status(v)}</em></div>
        <img src="${url(v)}" alt="${esc(head(v))}"></button>`).join("")}</div></div>`;
      $("book-columns").onchange=e=>{book.columns=+e.target.value;changed();details();};
      $("book-names").onchange=e=>{book.names=e.target.checked;changed();details();};
      box.querySelectorAll("[data-card]").forEach(b=>b.onclick=()=>{panel=false;focus(+b.dataset.card);});
    }else{
      box.innerHTML=`<div class="bk-single"><img src="${url(rec)}" alt="${esc(head(rec))}"></div>
       <div class="bk-meta"><b>${A(selected)}</b><span>${esc(rec.source)} · ${status(rec)}${rec.raster?L(" · 含位图"," · raster layer"):""}</span>
        <small title="${rec.hash}">SHA-256 · ${rec.hash.slice(0,12)}</small></div>
       <label for="book-name">${L("分图标题","Panel title")}</label><input maxlength="180" id="book-name" value="${esc(rec.name)}">
       <label for="book-caption">${L("报告图注","Report caption")}</label>
       <textarea id="book-caption" maxlength="1600" rows="3">${esc(rec.caption)}</textarea>
       <label for="book-talk">${L("演示短句（可选）","Presentation text (optional)")}</label>
       <textarea id="book-talk" maxlength="320" rows="2" placeholder="${L("放映、幻灯和短片优先使用。留空则沿用图注。","For slides and video. Leave blank to use the caption.")}">${esc(rec.talk||"")}</textarea>
       <p>${esc(rec.method)}</p><div class="rs-actions">
        ${button("one",L("下载单图 SVG","Save this SVG"))}
        ${button("zoom",L("放大查看","Enlarge"))}
       </div>`;
      $("book-name").oninput=e=>{
        rec.name=e.target.value;changed();
        $("book-list").querySelector("[aria-pressed=true] strong").textContent=head(rec);
      };
      $("book-caption").oninput=e=>{rec.caption=e.target.value;changed();};
      $("book-talk").oninput=e=>{rec.talk=e.target.value;changed();};
      $("book-one").onclick=()=>download(new Blob([rec.svg],{type:"image/svg+xml"}),"PhytoFlow_"+A(selected)+".svg");
      $("book-zoom").onclick=()=>present(selected);
    }
  }
  function canDiscard(){
    return !book.items.length||confirm(L("替换当前图册？未打包的图注和排序将丢失。","Replace this figure book? Unsaved edits will be lost."));
  }
  function replace(project,stored=null){
    book.items.forEach(dispose);
    book=project;selected=0;panel=false;dirty=false;++revision;
    local=stored?{...refOf(stored),marker:revision}:null;
    updateCount();show();
  }
  async function task(message,fn){
    if(working)return;
    working=true;
    const marker=revision;
    if($("book-status")){$("book-status").classList.remove("rs-error");$("book-status").textContent=message;}
    const controls=[...root.querySelectorAll("button,input,textarea,select")].filter(x=>!x.disabled);
    controls.forEach(b=>b.disabled=true);
    try{await fn();return true;}
    catch(e){toast(e.message);if($("book-status")){$("book-status").textContent=e.message;$("book-status").classList.add("rs-error");}return false;}
    finally{
      working=false;
      if($("book-status")?.textContent===message)$("book-status").textContent="";
      if(marker!==revision||controls.some(b=>!b.isConnected)){if(root.classList.contains("active"))show();}
      else controls.forEach(b=>b.disabled=false);
    }
  }
  async function publish(fmt){
    await task(L("正在生成，请稍候…","Preparing export…"),async()=>{
      const marker=revision,file=await post(fmt,JSON.stringify(payload()));
      const saved=await save(file);
      if(saved&&fmt==="zip"&&marker===revision){dirty=false;updateCount();}
    });
  }
  async function load(file){
    if(working||!canDiscard())return;
    if(!root.classList.contains("active"))switchView("story");
    await task(L("正在验证图册…","Checking the book…"),async()=>{
      if(file.size>72*1024**2)throw Error("Maximum 72 MiB");
      const restored=await post("reopen",file);
      delete restored.lang;
      replace(restored);
    });
  }
  function present(pos=0){
    const d=Workspace.dialog("bk-slides",book.title||L("研究报告","Research report"),
      `<div class="bk-stage"></div><footer>${button("prev",L("← 上一张","← Previous"))}<span></span>${button("next",L("下一张 →","Next →"))}</footer>`);
    function draw(i){
      pos=Math.min(Math.max(0,i),book.items.length-1);
      const item=book.items[pos];
      d.querySelector(".bk-stage").innerHTML=`<small>${esc(item.source)}　/　${status(item)}</small>
        <h3>${A(pos)}　${esc(head(item))}</h3>
        <img src="${url(item)}" alt="${esc(head(item))}"><p>${esc(item.talk?.trim()||item.caption)}</p>`;
      $("book-prev").disabled=pos===0;
      $("book-next").disabled=pos===book.items.length-1;
      d.querySelector("footer span").textContent=(pos+1)+" / "+book.items.length;
      d.querySelector(".bk-stage").scrollTop=0;
    }
    $("book-next").onclick=()=>draw(pos+1);
    $("book-prev").onclick=()=>draw(pos-1);
    d.onkeydown=e=>{
      if(["ArrowLeft","ArrowRight","PageUp","PageDown"].includes(e.key)){
        e.preventDefault();e.stopPropagation();
        draw(pos+(["ArrowLeft","PageUp"].includes(e.key)?-1:1));
      }
    };
    draw(pos);
  }
  async function demo(){
    if(book.items.length)return;
    await task(L("正在核对两组公开植物数据…","Checking two public plant studies…"),async()=>{
      const parts=[],cache={};
      for(const [k,mode] of [["pan",{pav:true}],["pan",{chart:"curve"}],["panfamily",{focus:0}]]){
        if(!cache[k]){
          const data=await PlantStudies.table(k);
          cache[k]=await api("/api/research/"+k,{method:"POST",body:JSON.stringify({...data,analysis:k,public_case:k})});
        }
        const res=cache[k],svg=ResearchPlots(k,res.plot,mode);
        const caption=mode.pav?L("甘蓝材料的二元存在与缺失记录，仅据检出状态着色。","Binary presence and absence in B. oleracea accessions."):
          mode.chart?L("泛集与核心集的期望值基于同一材料集合。","Both expectations refer to the same accessions."):
          L("五物种同源群由拟南芥蛋白登录号锚定，其他物种计数为同源群成员数。","Arabidopsis protein accessions anchor five-species HOGs. Counts refer to group membership.");
        parts.push(await normalize({source:Workspace.label(k),name:mode.pav?L("甘蓝位点检出情况","Presence in B. oleracea"):
          mode.chart?L("泛集与核心集的累积曲线","Pan and core curves"):L("家族与同源群映射","Family and orthogroup mapping"),caption,
          method:PlantStudies.info(k).name+" · "+(k==="pan"?"PAV · 0.90":"OrthoFinder · N0"),
          full:k==="panfamily",demo:false,svg}));
      }
      replace({...fresh(),title:L("从种内位点到跨物种家族","From accession loci to cross-species families"),items:parts,
        intro:L("前两图来自甘蓝种内研究，第三图使用独立的十字花目五物种同源群。","The first two panels use B. oleracea accessions. The third uses an independent five-species Brassicales panel.")});
      dirty=true;panel=true;
    });
  }
  function languageChanged(){if(root.classList.contains("active"))show();}
  return {add,research,download,native,save,svgFile,load,show,languageChanged};
})();
