"use strict";
(function(){
  const tr=(zh,en)=>state.lang==="zh"?zh:en;
  const path="/api/comparative";
  const file=name=>`${path}/file/${name}?token=${encodeURIComponent(FILE_TOKEN)}`;
  const get=(target,opts)=>api(path+target,opts);
  const post=(target,data)=>get(target,{method:"POST",body:JSON.stringify(data)});
  const msg=(where,content,kind="hint")=>{
    if(!where)return;
    where.className=`cv-feedback cv-${kind}`;where.textContent=content||"";where.hidden=!content;
  };
  function save(blob,name){
    const a=document.createElement("a"),url=URL.createObjectURL(blob);
    a.href=url;a.download=name;document.body.append(a);a.click();a.remove();
    setTimeout(()=>URL.revokeObjectURL(url),60000);
  }
  async function exportPost(url,body,name){
    const res=await fetch(path+url,{method:"POST",headers:{"Content-Type":"application/json","X-PhytoFlow-Token":API_TOKEN},body:JSON.stringify(body)});
    if(!res.ok){
      const err=await res.json().catch(()=>({}));
      const d=Array.isArray(err.detail)?err.detail.map(x=>x.msg).join(" · "):err.detail;
      throw Error(d||`HTTP ${res.status}`);
    }
    save(await res.blob(),name);
  }
  const button=(id,label,mode="secondary small",attr="")=>`<button type="button" class="btn ${mode}" data-cv="${esc(id)}" ${attr}>${label}</button>`;
  const option=(value,label,chosen)=>`<option value="${esc(value)}" ${value===chosen?"selected":""}>${esc(label)}</option>`;
  const field=(label,control)=>`<label class="cv-field"><span>${label}</span>${control}</label>`;
  function metrics(items){
    return `<dl class="cv-metrics">${items.filter(([,value])=>value!=null).map(([label,value])=>
      `<div><dt>${esc(label)}</dt><dd>${esc(value)}</dd></div>`).join("")}</dl>`;
  }
  function num(a){
    return typeof a==="number" && !Number.isInteger(a)?String(Number(a.toPrecision(5))):String(a);
  }
  function table(rows,{keys,cell,label="",empty}={}){
    if(!rows?.length)return `<p class="cv-note">${esc(empty||tr("没有符合条件的记录","No matching rows"))}</p>`;
    const cols=keys||Array.from(new Set(rows.flatMap(r=>Object.keys(r))));
    const text=v=>v==null||v===""?`<span class="cv-na">NA</span>`:esc(typeof v==="object"?JSON.stringify(v):num(v));
    return `<div class="cv-overflow" tabindex="0"><table class="cv-table" aria-label="${esc(label)}"><thead><tr>${cols.map(c=>`<th scope="col">${esc(c)}</th>`).join("")}</tr></thead>
      <tbody>${rows.map((r,i)=>`<tr>${cols.map(k=>`<td>${cell?.(r,k,i)??text(r[k])}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`;
  }
  function paginate(root,rows,opts={}){
    const n=opts.size||40;
    let data=rows,skip=0;
    root.innerHTML=`<div class="cv-bar"><input type="search" data-find aria-label="${tr("过滤行","Filter rows")}" placeholder="${tr("筛选行…","Filter rows…")}">
      <small data-count></small><span class="cv-spacer"></span>${button("back",tr("上一页","Previous"))}${button("more",tr("下一页","Next"))}</div><div data-body></div>`;
    const $q=s=>root.querySelector(s);
    const back=$q('[data-cv="back"]'),more=$q('[data-cv="more"]');
    function update(){
      back.disabled=skip===0;more.disabled=skip+n>=data.length;
      $q("[data-count]").textContent=`${data.length?skip+1:0}–${Math.min(skip+n,data.length)} / ${data.length}`;
      $q("[data-body]").innerHTML=table(data.slice(skip,skip+n),opts);
    }
    $q("[data-find]").oninput=e=>{
      const needle=e.target.value.toLowerCase().trim();
      data=!needle?rows:rows.filter(r=>Object.values(r).some(k=>String(k??"NA").toLowerCase().includes(needle)));
      skip=0;update();
    };
    back.onclick=()=>{skip=Math.max(0,skip-n);update();};
    more.onclick=()=>{if(skip+n<data.length)skip+=n;update();};
    update();
  }
  async function read(file,limit=48){
    if(!file||file.size>limit*1024*1024)throw Error(tr("文件缺失或超过限制","Missing or oversized file")+` · ${limit} MiB`);
    try{return new TextDecoder("utf-8",{fatal:true}).decode(await file.arrayBuffer());}
    catch{throw Error(tr("请使用 UTF-8 文本","Use UTF-8 text"));}
  }
  window.ComparativeUI=Object.freeze({tr,path,file,get,post,msg,exportPost,save,button,option,field,metrics,num,table,paginate,read});
})();
