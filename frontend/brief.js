/* The user writes every claim. Preview geometry comes from the same typesetter as
   the final SVG, with local image URLs overlaid instead of resending full figures. */
window.ResearchBrief=(()=>{
  "use strict";
  const L=(a,b)=>state.lang==="zh"?a:b;
  const letter=k=>String.fromCharCode(65+k);
  const url=data=>URL.createObjectURL(new Blob([data],{type:"image/svg+xml"}));
  async function png(svg){
    const img=new Image(),src=url(svg);
    try{
      img.src=src;await img.decode();
      const c=document.createElement("canvas");
      c.width=img.naturalWidth*2;c.height=img.naturalHeight*2;
      c.getContext("2d").drawImage(img,0,0,c.width,c.height);
      return await new Promise((resolve,reject)=>c.toBlob(b=>b?resolve(b):reject(Error("PNG unavailable")),"image/png"));
    }finally{URL.revokeObjectURL(src);}
  }
  function edit(book,bridge){
    const {items}=book;
    let row=book.brief?JSON.parse(JSON.stringify(book.brief)):{
      title:"",scope:"",result:"",layout:items.length===3?"focus":"compare",palette:"leaf",
      panels:items.slice(0,3).map((v,i)=>i),notes:items.map(()=>"")
    };
    const wide=items.length>4;
    const d=Workspace.dialog("br",L("一页图解","Research brief"),`
      <div class="br-work">
        <div class="br-write">
          <label>${L("版式","Layout")}<select id="br-layout">
            <option value="compare">${L("并列比较 · 16∶9","Compare · 16∶9")}</option>
            <option value="focus">${L("突出首图 · 16∶9","Lead panel · 16∶9")}</option>
            <option value="portrait">${L("纵向阅读 · A4","Portrait · A4")}</option>
          </select></label>
          <label>${L("配色","Palette")}<select id="br-palette">
            <option value="leaf">${L("叶绿","Leaf")}</option><option value="iris">${L("靛蓝","Iris")}</option>
            <option value="ink">${L("墨色","Ink")}</option></select></label>
          <label>${L("图解标题","Headline")}<input id="br-heading" maxlength="180" placeholder="${esc(book.title||L("跟随报告标题","Use report title"))}"></label>
          <label>${L("材料、范围或方法","Materials or scope")}<input id="br-scope" maxlength="240" placeholder="${L("例如样本量、比较条件和数据出处","Sample size, contrast or data source")}"></label>
          <label>${L("一句话要点","Take-home message")}<textarea id="br-result" maxlength="300" rows="2" placeholder="${L("可留空。写清证据支持的结论与限制。","Optional. State what the data support, including limits.")}"></textarea></label>
          <div class="br-select"><strong>${L("选择图形","Choose panels")}</strong><small id="br-count"></small></div>
          <small>${L("最多 4 幅，按点击顺序排列，图号沿用报告。","Up to four, in selection order. Letters follow the report.")}</small>
          <div id="br-choices" class="${wide?"many":""}"></div>
          <div id="br-notes"></div>
        </div>
        <div class="br-preview"><div id="br-paper"><div></div></div>
          <p id="br-msg" role="status"></p>
          <small>${L("页面按原比例放入图形。图解保留来源标记，数据和文字只在本机处理。","Charts retain their aspect ratio and origin labels. All processing stays local.")}</small>
        </div>
      </div>
      <footer>
        ${book.brief?`<button id="br-delete">${L("从图册移除图解","Remove brief")}</button>`:""}
        <button id="br-apply">${L("应用到图册","Keep in book")}</button>
        <button id="br-png">PNG <span id="br-pixels"></span></button>
        <button id="br-svg">${L("导出 SVG","Export SVG")}</button>
      </footer>`);
    const preview=$("br-paper").firstElementChild,alert=$("br-msg"),buttons=Array.from(d.querySelectorAll("footer button"));
    let revision=0,timer,src=null,saving=false,lastRequest=Promise.resolve(),edited=false;
    const message=txt=>{alert.textContent=txt;};
    const draft=()=>({...book,brief:row});
    function status(){
      const ok=!!row.panels.length;
      $("br-count").textContent=row.panels.length+" / 4";
      $("br-layout").querySelector('[value="focus"]').disabled=row.panels.length===4;
      if(row.panels.length===4&&row.layout==="focus")row.layout=$("br-layout").value="compare";
      $("br-pixels").textContent=row.layout==="portrait"?"2480 × 3508":"3360 × 1890";
      for(const b of buttons)b.disabled=saving||(!ok&&b.id!=="br-delete");
    }
    async function refresh(stamp){
      if(stamp!==revision||!d.open||saving)return;
      if(!row.panels.length){
        preview.replaceChildren();preview.style.aspectRatio="16/9";
        message(L("请至少选择一幅图。","Select at least one panel."));return;
      }
      // Layout requests contain no source data and no full SVG payloads.
      const payload={...draft(),intro:"",items:items.map(i=>({name:i.name,source:i.source,demo:i.demo,svg:"-"}))};
      try{
        const frame=await bridge.post("layout",JSON.stringify(payload));
        if(stamp!==revision||!d.open)return;
        const {width:w,height:h,slots}=frame;
        if(src)URL.revokeObjectURL(src);
        preview.dataset.stamp=String(stamp);
        src=url(frame.svg);preview.style.aspectRatio=w+"/"+h;
        preview.style.setProperty("--br-aspect",w/h);
        preview.innerHTML=`<img src="${src}" alt="${esc(row.title||book.title)}">`+slots.map(z=>
          `<img style="left:${z.x*100/w}%;top:${z.y*100/h}%;width:${z.w*100/w}%;height:${z.h*100/h}%" alt="${letter(z.index)}" src="${bridge.url(z.index)}">`).join("");
        message(frame.shortened?L("有文字过长，已显示省略号。请精简后导出。","Some text was shortened. Review the ellipses before export."):"");
      }catch(e){if(stamp===revision)message(e.message);}
    }
    function schedule(change=true){
      edited=edited||change;status();clearTimeout(timer);const stamp=++revision;
      timer=setTimeout(()=>{lastRequest=lastRequest.then(()=>refresh(stamp));},change?170:0);
    }
    function choices(){
      const tray=$("br-choices");
      tray.innerHTML=items.map((item,i)=>{
        const order=row.panels.indexOf(i);
        return `<button type="button" aria-pressed="${order>=0}" data-pick-index="${i}" title="${esc(item.name)}"
          ${order<0&&row.panels.length===4?"disabled":""}>
          <b>${letter(i)}</b><span>${esc(item.name||item.source)}</span><i>${order<0?"+":order+1}</i></button>`;
      }).join("");
      $("br-notes").innerHTML=row.panels.map(i=>`<label>${letter(i)} · ${esc(items[i].name||items[i].source)}
        <input id="br-note-${i}" maxlength="160" value="${esc(row.notes[i])}" placeholder="${L("单图注解 · 选填","Short panel note · optional")}"></label>`).join("");
      for(const i of row.panels)$("br-note-"+i).oninput=e=>{row.notes[i]=e.target.value;schedule();};
    }
    for(const key of ["title","scope","result","palette","layout"]){
      const el=$(key==="title"?"br-heading":"br-"+key);el.value=row[key];el.oninput=()=>{row[key]=el.value;schedule();};
    }
    $("br-choices").onclick=e=>{
      const item=e.target.closest("[data-pick-index]");if(!item||saving)return;
      const i=+item.dataset.pickIndex,idx=row.panels.indexOf(i);
      if(idx!==-1)row.panels.splice(idx,1);else if(row.panels.length<4)row.panels.push(i);
      choices();schedule();d.querySelector('[data-pick-index="'+i+'"]')?.focus({preventScroll:true});
    };
    function persist(){
      if(!edited&&book.brief)return;
      book.brief=JSON.parse(JSON.stringify(row));
      bridge.apply(book.brief);edited=false;
    }
    async function exportFile(format){
      if(saving||!row.panels.length)return;
      saving=true;status();await lastRequest;
      if(!d.isConnected)return;
      if(preview.dataset.stamp!==String(revision)){
        saving=false;clearTimeout(timer);await refresh(revision);saving=true;
      }
      if(!d.isConnected)return;
      const editable=[...d.querySelectorAll(".br-write :is(button,input,textarea,select)")].filter(el=>!el.disabled);
      editable.forEach(el=>el.disabled=true);
      try{
        message(L("正在生成图解…","Preparing the brief…"));
        if(!d.open)return;
        const file=await bridge.post("brief",JSON.stringify(draft()));
        let saved;
        if(format==="svg")saved=await bridge.save(file);
        else{
          const bytes=await png(await bridge.svgFile(file.file));
          if(d.open)saved=await bridge.download(bytes,"PhytoFlow_Brief.png");
        }
        if(saved){persist();message(L("图解已生成。保存图册 ZIP 可保留这次编排。","Brief created. Save the ZIP to keep this layout."));}
        else message(L("已取消保存。","Save cancelled."));
      }catch(e){message(e.message);}
      finally{
        saving=false;if(d.isConnected){editable.forEach(el=>el.disabled=false);status();if(!preview.firstElementChild)schedule(false);}
      }
    }
    $("br-apply").onclick=()=>{persist();d.close();};
    $("br-svg").onclick=()=>exportFile("svg");
    $("br-png").onclick=()=>exportFile("png");
    if($("br-delete"))$("br-delete").onclick=()=>{
      if(confirm(L("从图册移除图解及其文字？原图仍保留。","Remove this brief and its notes? Original panels stay in the book."))){
        bridge.apply(null);edited=false;d.close();
      }
    };
    const discard=()=>!saving&&(!edited||confirm(L("放弃未应用的图解修改？","Discard the unapplied brief changes?")));
    d.querySelector("[data-close]").onclick=()=>{if(discard())d.close();};
    d.onclick=e=>{if(e.target===d){const r=d.getBoundingClientRect();
      if((e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom)&&discard())d.close();
    }};
    d.addEventListener("cancel",e=>{if(!discard())e.preventDefault();});
    d.addEventListener("close",()=>{clearTimeout(timer);if(src)URL.revokeObjectURL(src);},{once:true});
    choices();schedule(false);
  }
  return {edit};
})();
