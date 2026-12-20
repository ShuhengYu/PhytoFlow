/* Inspect cutoffs on a fixed network without mutating fitted flags or transfers. */
window.FitSensitivity=(()=>{
  "use strict";
  const L=(zh,en)=>state.lang==="zh"?zh:en;
  const fixed=t=>+t.toFixed(2)===t?t.toFixed(2):String(t);
  const score=r=>r.module==="grey"?-1:Math.min(Math.abs(+r.MM),Math.abs(+r.GS));
  const passes=(row,t)=>score(row)>t;
  const cache=new WeakMap();
  function build(rows,reference){
    const assigned=[],byModule=new Map();
    let discordant=0;
    for(const r of rows){
      if(r.module==="grey")continue;
      const v=score(r);
      if(!Number.isFinite(v)||v<0||v>1)throw Error("GS / MM");
      if((v>reference)!==!!+r.candidate)discordant++;
      if(!byModule.has(r.module))byModule.set(r.module,[]);
      byModule.get(r.module).push(v);assigned.push(v);
    }
    for(const values of [assigned,...byModule.values()])values.sort((a,b)=>a-b);
    return {reference,assigned,byModule,discordant,grey:rows.length-assigned.length};
  }
  // Upper bound preserves the strict > rule for ties and for t=0 or t=1.
  function count(data,t){
    let lo=0,hi=data.length;
    while(lo<hi){
      const mid=(lo+hi)>>1;
      if(data[mid]<=t)lo=mid+1;else hi=mid;
    }
    return data.length-lo;
  }
  function inspect(fit,s,rows){
    const a=fit.associations[s.i],ref=+fit.meta.settings.hub;
    if(!cache.has(rows)||cache.get(rows).reference!==ref)cache.set(rows,build(rows,ref));
    const {byModule,assigned,grey,discordant}=cache.get(rows),group=byModule.get(a.module);
    const point=t=>({t,m:count(group,t),n:count(assigned,t)});
    const at=point(s.trial),base=point(ref);
    return {group:group.length,assigned:assigned.length,grey,discordant,at,base,a,point};
  }
  // Screen coordinates are separate from the full-size exported SVG.
  const bounds=small=>small?{w:414,h:374,left:53,right:392,top:141,bottom:301}:
    {w:726,h:466,left:72,right:688,top:144,bottom:357};
  function plot(fit,s,rows,small=false){
    const {svg,txt,line,rect,clip,pos}=FitPlots.vector;
    const {group,assigned,at,base,grey,a,point}=inspect(fit,s,rows);
    const ink="#183d35",green="#087461",amber="#a4461e",muted="#506963";
    const {w,h,left,right,top,bottom}=bounds(small);
    const x=t=>pos(left+t*(right-left)),y=f=>pos(bottom-(bottom-top)*f);
    const path=(key,size)=>Array.from({length:101},(_,i)=>{
      const t=i/100;
      return (i?"L":"M")+x(t)+" "+y(point(t)[key]/size);
    }).join("");
    let body="";
    const readout=(left,name,n,d,color,square)=>{
      if(small){
        const v=square?212:14;
        body+=rect(v,65,188,56,square?"#fcf4ec":"#eff8f4",8);
        body+=txt(v+10,86,(square?"■ ":"● ")+name,14,color,"start",600);
        body+=txt(v+10,108,n+" / "+d+"  ·  "+(100*n/d).toFixed(1)+"%",14,ink,"start",600);
        return;
      }
      body+=rect(left,71,330,49,square?"#fcf4ec":"#eff8f4",8);
      const mark=square?rect(left+13,91,10,10,color,0):`<circle cx="${left+18}" cy="96" r="5" fill="${color}"/>`;
      body+=mark+txt(left+32,100,name,13,color,"start",600)+txt(left+316,101,n+" / "+d+"   ·   "+(100*n/d).toFixed(1)+"%",15,ink,"end",600);
    };
    readout(24,L("所选模块","Module"),at.m,group,green,false);
    readout(372,L("全部已分配基因","All assigned"),at.n,assigned,amber,true);
    for(let i=0;i<=4;i++){
      const level=y(i/4);body+=line(left,level,right,level)+txt(left-9,level+4,i*25+"%",small?14:12,muted,"end");
    }
    for(let i=0;i<=10;i+=small?2:1)body+=txt(x(i/10),bottom+23,(i/10).toFixed(1),small?14:12,muted,"middle");
    body+=`<path d="${path("n",assigned)}" stroke="${amber}" fill="none" stroke-width="3.1" stroke-dasharray="7 5"/>`;
    body+=`<path d="${path("m",group)}" stroke="${green}" fill="none" stroke-width="2.6"/>`;
    if(at.t!==base.t)body+=`<path d="M${x(base.t)} ${top-5}V${bottom+4}" stroke="#879791" fill="none" stroke-width="1.5" stroke-dasharray="3 4"/>`;
    body+=line(x(at.t),top-6,x(at.t),bottom+4,ink);
    body+=rect(x(at.t)-6,y(at.n/assigned)-6,12,12,amber,0);
    body+=`<circle cx="${x(at.t)}" cy="${y(at.m/group)}" r="4.8" stroke="#fff" stroke-width="1" fill="${green}"/>`;
    body+=txt(w/2,small?354:411,"|GS| > t   &   |MM| > t      ·      t = "+fixed(at.t),small?15:14,ink,"middle",700);
    if(small)return svg(w,h,L("候选阈值试算","Candidate cutoffs"),clip(a.module,11)+" × "+clip(a.trait,13),body);
    body+=txt(24,443,L("原门槛 ","Original cutoff ")+fixed(base.t)+"   ·   "+L("灰色未分配 ","Unassigned ")+grey,12,muted);
    body+=txt(696,443,L("折线步长 0.01 · 标记对应所选门槛","Step 0.01 · markers use the exact cutoff"),12,muted,"end");
    const title=L("候选阈值试算","Candidate cutoffs")+"   ·   "+clip(a.module,12)+"  ×  "+clip(a.trait,15);
    return svg(w,h,title,L("曲线表示各自范围内的通过比例。网络固定，排除灰色基因。","Fractions passing within each set. Network fixed. Grey genes excluded."),body);
  }
  function caption(fit,s,rows){
    const {a,at,base,grey,group,assigned,discordant}=inspect(fit,s,rows);
    const note=discordant?L(" 原门槛处与现有标记不同的基因数 "," Existing flags differing at the original cutoff ")+discordant+".":"";
    return L("固定模块与网络，按 ","Fixed modules and network. Trait ")+a.trait+
      L(" 试算。|GS| 与 |MM| 均严格超过 ",". Strictly above ")+fixed(at.t)+
      L(" 时，"," for both |GS| and |MM|. ")+a.module+" "+at.m+"/"+group+
      L("，全部已分配基因 ",". All assigned ")+at.n+"/"+assigned+
      L("。按表中精度计算。原门槛 ",". From tabulated scores. Original cutoff ")+fixed(base.t)+
      L("，未分配基因数 ",", grey genes ")+grey+L("。仅用于探索性筛选。",". Exploratory only.")+note;
  }
  function controls(fit,s,rows,id,redraw,showHits){
    const d=inspect(fit,s,rows),{group,assigned,base,grey,discordant,a}=d;
    const box=$("wf-detail"),tag=t=>fixed(t);
    const cutoffs=[.70,.80,.90,.95].map(t=>`<button type="button" data-wf-level="${t}">${tag(t)}</button>`).join("");
    const levels=[...new Set([...Array.from({length:101},(_,i)=>i/100),base.t])].sort((a,b)=>a-b);
    $("wf-stats").innerHTML=`<div><b id="wf-here"></b><span>${L("所选模块","Selected module")}</span></div><div><b id="wf-all"></b><span>${L("全部已分配","All assigned")}</span></div>
      <small>${L("通过数 / 各自基因数 · 排除灰色基因 ","Passing / total per set · Grey genes excluded ")}${grey}</small>`;
    box.innerHTML=`<div class="wfc">
      <label for="wf-slider">${L("候选门槛","Candidate cutoff")} <output id="wf-value" for="wf-slider"></output></label>
      <input type="range" id="wf-slider" min="0" max="${levels.length-1}" step="1">
      <div class="wfc-levels">${cutoffs}</div>
      <button type="button" id="wf-reference">${L("回到原门槛","Restore cutoff")} ${tag(base.t)} ↺</button>
      <div class="wfc-live" role="status" id="wf-live"></div>
      ${discordant?`<small class="rs-error">${L("按表中精度在原门槛重算，和候选标记不同的基因数 ","Recounting tabulated values at the original cutoff differs from existing flags for ")}${discordant}${L("。"," genes.")}</small>`:""}
      <div class="rs-actions"><button type="button" class="btn primary small" id="wf-hits">${L("查看通过基因","View passing genes")}</button>
      <button type="button" class="btn secondary small" id="wf-share">${L("导出交互页","Export interactive HTML")}</button>
      <button type="button" class="btn secondary small" id="wf-counts">${L("计数表 TSV","Counts TSV")}</button></div>
      <small>${L("交互页含模块名、性状名和汇总数，不含样本表与基因清单。","HTML includes module and trait names and counts. Sample and gene lists are omitted.")}</small>
      </div>`;
    const slider=$("wf-slider"),share=$("wf-share");
    function apply(value,paint=true){
      s.trial=value;
      const {m,n}=d.point(value);
      slider.value=levels.indexOf(value);
      slider.setAttribute("aria-valuetext",tag(value));
      $("wf-value").textContent=tag(value);
      $("wf-here").textContent=m+" / "+group;
      $("wf-all").textContent=n+" / "+assigned;
      for(const b of box.querySelectorAll("[data-wf-level]"))b.setAttribute("aria-pressed",String(+b.dataset.wfLevel===value));
      const signed=delta=>(delta>0?"+":"")+delta;
      $("wf-live").textContent=value===base.t?
        L("当前为原门槛，移动滑块可比较数量变化。","At the original cutoff. Move the slider to compare counts."):
        L("相比原门槛，本模块 ","Change from baseline · Module ")+signed(m-base.m)+L("，全部已分配 "," · All assigned ")+signed(n-base.n);
      if(paint)redraw();
    }
    apply(s.trial,false);
    slider.oninput=()=>apply(levels[+slider.value]);
    $("wf-figure").onclick=event=>{
      const svg=event.target.closest("svg"),matrix=svg?.getScreenCTM();
      if(!matrix)return;
      const p=svg.createSVGPoint();p.x=event.clientX;p.y=event.clientY;
      const value=p.matrixTransform(matrix.inverse());
      const {left,right,top,bottom}=bounds(svg.viewBox.baseVal.width===bounds(true).w);
      if(value.x>=left&&value.x<=right&&value.y>=top&&value.y<=bottom){
        apply(Math.round(100*(value.x-left)/(right-left))/100);
      }
    };
    for(const b of box.querySelectorAll("[data-wf-level]"))b.onclick=()=>apply(+b.dataset.wfLevel);
    $("wf-reference").onclick=()=>apply(base.t);
    $("wf-hits").onclick=showHits;
    $("wf-counts").onclick=()=>{
      const meta=fit.meta;
      const data=[["module","trait","fit_trait","synthetic","reference_cutoff","cutoff","is_selected","module_hits","module_genes","all_hits","assigned_genes","grey_genes"]];
      for(const t of levels){
        const {m,n}=d.point(t);
        data.push([a.module,a.trait,meta.settings.target,meta.synthetic,base.t,t,Number(t===s.trial),m,group,n,assigned,grey]);
      }
      return Story.download(new Blob([data.map(r=>r.join("\t")).join("\n")+"\n"],{type:"text/tab-separated-values;charset=utf-8"}),"PhytoFlow_Cutoffs.tsv");
    };
    share.onclick=async()=>{
      share.disabled=true;
      try{
        const {t,m,n}=d.point(s.trial);
        const page=await api("/api/coexpression/sensitivity/"+id,{method:"POST",
          body:JSON.stringify({module:a.module,trait:a.trait,cutoff:t,lang:state.lang,module_hits:m,total_hits:n})});
        await Story.save(page);
      }catch(e){toast(e.message);}
      finally{share.disabled=false;}
    };
  }
  return {inspect,plot,caption,controls,passes};
})();
