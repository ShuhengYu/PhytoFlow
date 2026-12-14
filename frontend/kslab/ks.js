"use strict";
(() => {
 const $=s=>document.querySelector(s), $$=s=>Array.from(document.querySelectorAll(s));
 const d=JSON.parse($("#dataset").textContent);
 $("#dataset").remove();
 const {series,modes}=d;
 const esc=x=>String(x??"").replace(/[&<>"']/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;","\"":"&quot;","'":"&#39;"}[c]));
 const number=n=>n.toLocaleString("en-US"), dec=(n,k=5)=>n==null?"—":String(+n.toFixed(k)), pc=(n,t)=>t?dec(100*n/t,1)+"%":"—";
 const C={in:"#007865",out:"#b34a22",both:"#5464a7",no:"#76868c",missing:"#8a6835",ng:"#295c92",yn:"#774383",ink:"#173740",dim:"#52696e",line:"#dce5df"};
 const roles={self:"内群自比",out_self:"外群自比",cross:"内群种间",out_cross:"含外群种间"};
 const label={all:"全部区块",out:"退出窗口",in:"进入窗口",both:"两列都在",no:"两列都不在",missing:"缺中位数",cap:"含 YN00 = 99",repeat:"区块内有重复",support:"换样本后有变化"};
 const action={out:"退出",in:"进入",both:"都在",no:"都不在",missing:"缺值"};
 const taxa={Bra:"白菜",Bol:"甘蓝",Ath:"拟南芥",Cle:"近外群",Cpa:"远外群"};
 const names=["各列全部有效值","固定相同锚点","再排除 YN00 = 99","再按基因对去重"];
 const concise=["原始列","相同锚点","排除 99","区块内去重"];
 const rules=[
   "按两列各自的有效值求中位数。结果会同时受算法和缺失值影响。",
   "只取同一批有两列结果的锚点，让两种方法使用相同的基因对。",
   "两列都有效时，任一锚点的 YN00 等于 99 就同时剔除两列。",
   "排除上限值后，同一区块中反向或重复出现的同一基因对只计算一次。"
 ];
 const defaults=d.preview?[3,4,6,13,14,2,7,8,9,10,11,0,1,5,12]:series.map((_,i)=>i);
 const tag=s=>s.left+" × "+s.right, role=s=>d.preview||s.role.startsWith("out_")||series.some(q=>q.role.startsWith("out_"))?roles[s.role]:(s.left===s.right?"自比":"种间");
 let idx=series.findIndex(t=>d.active&&t.name===d.active),mode=1,[low,high]=d.window,zoom=true,selection="all",focus="",page=0,ordering="edge",query="";
 if(idx<0)idx=defaults[0];
 let s,live,chosen,summary,cache,plotted,timer,pinned=false;
 const PAGE=10;
 const selected=()=>live.find(r=>r.id===focus);
 const hit=n=>n!=null&&n>=low&&n<=high;
 const flag=(x,y)=>x==null||y==null?"missing":hit(x)?(hit(y)?"both":"out"):(hit(y)?"in":"no");
 const opt=(key,text)=>`<option value="${esc(key)}">${esc(text)}</option>`;
 const swatch=k=>`<i class="swatch ${k}" style="background:${C[k]}"></i>`;
 function message(str){
    clearTimeout(timer);$("#toast").textContent=str;$("#toast").hidden=false;
    timer=setTimeout(()=>{$("#toast").hidden=true},4100);
 }
 function invalid(str){
    $("#error").hidden=!str;$("#error").textContent=str;
    if(str)$("#error").scrollIntoView({block:"nearest"});
 }
 function summarize(t,m){
    const q={ng:0,yn:0,nx:0,ny:0,in:0,out:0,no:0,both:0,missing:0,xOnly:0,yOnly:0};
    for(const row of t.blocks){
        const [, ,x,y]=row[6][m];
        q.nx+=x!=null; q.ny+=y!=null;q.ng+=hit(x);q.yn+=hit(y);
        q[flag(x,y)]++;
        q.xOnly+=hit(x)&&y==null;
        q.yOnly+=hit(y)&&x==null;
    }
    return q;
 }
 function rowView(arr,index){
    const [id,ca,cb,p,mirrors,refs,scores]=arr,[nx,ny,x,y]=scores[mode];
    const cap=refs.some(a=>s.pairs[Math.abs(a[0])-1][3]===99);
    const repeat=new Set(refs.map(a=>Math.abs(a[0]))).size<refs.length;
    const support=[2,3].some(k=>scores[0][k]!==scores[1][k]);
    const dist=v=>v==null?Infinity:Math.min(Math.abs(v-low),Math.abs(v-high));
    const delta=x==null||y==null?-1:Math.abs(y-x);
    return {id,ca,cb,p,mirrors,refs,scores,x,y,nx,ny,cap,repeat,support,key:flag(x,y),index,edge:Math.min(dist(x),dist(y)),delta};
 }
 function value(x){
    if(x==null)return "无值";
    const a=dec(x);
    return Number(a)===x?a:"≈"+a;
 }
 function tip(row){
    return "#"+row.id+"　"+row.ca+" × "+row.cb+"\nNG86　"+value(row.x)+"　("+row.nx+")\nYN00　"+value(row.y)+"　("+row.ny+")\n"+label[row.key]+" · 点击追踪基因对";
 }
 const path=(d,stroke,width=1,more="")=>`<path d="${d}" stroke="${stroke}" stroke-width="${width}" fill="none" ${more}/>`;
 const line=(x,y,u,v,c,w=1,more="")=>path(`M${x} ${y}L${u} ${v}`,c,w,more);
 const rect=(x,y,w,h,c,r=0,more="")=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="${r}" fill="${c}" ${more}/>`;
 const tx=(x,y,text,anchor="start",size=13,c=C.dim,weight=450,more="")=>`<text x="${x}" y="${y}" font-size="${size}" text-anchor="${anchor}" fill="${c}" font-weight="${weight}" ${more}>${esc(text)}</text>`;
 function root(w,h,text,html){
   return `<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-label="${esc(text)}" viewBox="0 0 ${w} ${h}"><title>${esc(text)}</title>${html}</svg>`;
 }
 function extent(v){
    const step=Math.pow(10,Math.floor(Math.log10(v/5)));
    return [1,1.5,2,2.5,3,4,5,6,8,10].map(a=>a*step*5).find(a=>a>=v)||v;
 }
 function scatter(plain=false){
    const x0=66,y0=23,w=496,h=344,W=596,H=427;
    let ending=Math.max(high*1.48,0.12);
    if(!zoom)for(const t of live)ending=Math.max(ending,(t.x||0)*1.02,(t.y||0)*1.02);
    const max=extent(ending);
    const X=v=>x0+w*v/max,Y=v=>y0+h*(1-v/max);
    const f=(v,t)=>Math.round(t(v)*100)/100;
    let str=rect(x0,y0,w,h,"#f8faf9")+
      rect(X(low),y0,X(high)-X(low),h,"#e3eff8")+
      rect(x0,Y(high),w,Y(low)-Y(high),"#f0e6f2")+
      rect(X(low),Y(high),X(high)-X(low),Y(low)-Y(high),"#d5dcef");
    for(let i=0;i<=5;i++){
       const tick=i*max/5;
       str+=line(X(tick),y0,X(tick),Y(0),"#d6dfde")+
            line(x0,Y(tick),x0+w,Y(tick),"#d6dfde")+
            tx(X(tick),Y(0)+23,dec(tick,7),"middle",15)+tx(x0-11,Y(tick)+5,dec(tick,7),"end",15);
    }
    for(const b of [low,high]){
       str+=line(X(b),y0,X(b),Y(0),"#6895c4",1.25)+line(x0,Y(b),x0+w,Y(b),"#aa7bb3",1.25);
    }
    str+=line(x0,Y(0),x0+w,y0,"#7a8991",1.25,'stroke-dasharray="6 4"')+
      tx(x0+w/2,H-6,"NG86  ·  区块 Ks 中位数","middle",16,C.ng,600)+
      tx(17,y0+h/2,"YN00  ·  区块 Ks 中位数","middle",16,C.yn,600,`transform="rotate(-90 17 ${y0+h/2})"`);
    let count=0;
    const order={no:0,both:1,out:2,in:3};
    const dots=live.filter(t=>t.x!=null&&t.y!=null&&t.x<=max&&t.y<=max).sort((a,b)=>order[a.key]-order[b.key]);
    for(const t of dots){
       const xx=f(t.x,X),yy=f(t.y,Y),r=t.key==="both"?3.1:t.key==="no"?2.8:4.6;
       const attrs=plain?"":`class="p" data-point="${t.index}"`;
       const shape=t.key==="in"?`path d="M${xx} ${yy-6}l5.5 10h-11Z"`:t.key==="out"?`path d="M${xx} ${yy-6}l6 6 -6 6 -6 -6Z"`:`circle cx="${xx}" cy="${yy}" r="${r}"`;
       str+=`<${shape} ${attrs} fill="${C[t.key]}" fill-opacity="${r>4?.87:.43}"/>`;
       count++;
    }
    if(!count)str+=tx(x0+w/2,y0+h/2,"当前范围没有成对的有效区块","middle",17,C.ink,600);
    if(!plain)plotted={x0,y0,w,h,max,X,Y,count};
    return root(W,H,"横轴 NG86，纵轴 YN00。每点一个有两列中位数的区块。",str);
 }
 function flow(){
    const a=summary;
    const left=92,right=406,y=102,span=256;
    const k=span/Math.max(a.ng,a.yn,1);
    let g="";
    for(const [x,t,n,den,color] of [[left,"NG86",a.ng,a.nx,C.ng],[right,"YN00",a.yn,a.ny,C.yn]]){
        g+=tx(x,23,t,"middle",15,color,650)+tx(x,58,number(n),"middle",32,color,700)+tx(x,81,"共 "+number(den)+" 有值 · "+pc(n,den),"middle",13);
    }
    g+=tx(249,44,"净变化","middle",13)+tx(249,69,(a.yn>a.ng?"+":"")+(a.yn-a.ng),"middle",21,C.ink,650);
    for(const [x,n] of [[118,a.ng],[380,a.yn]])g+=rect(x,y,8,Math.max(1,n*k*.145),"#edf1f5",3);
    const common=a.both*k*.145;
    if(common>0){
       g+=rect(126,y,254,common,"#dce2f4")+rect(118,y,8,common,C.both,1)+rect(380,y,8,common,C.both,1);
       g+=tx(253,y+Math.max(common+21,22),"两列都在  "+number(a.both),"middle",15,C.both,650);
    }else g+=tx(253,123,"两列都在  0","middle",15,C.both,650);
    for(const [x,c,n,missing,lab] of [[118,C.out,a.out,a.xOnly,"退出"],[380,C.in,a.in,a.yOnly,"进入"]]){
       const r=x<200?-1:1;
       const w=n*k*.145;
       if(n){
         g+=rect(x,y+common,8,w,c)+path(`M${x+4} ${y+common+w/2}h${r*30}v${148-(y+common+w/2)}`,c,1.7);
       }
       if(missing)g+=rect(x,y+common+w,8,missing*k*.145,C.missing);
       g+=tx(x+4+r*30,168,lab+"  "+n,"middle",15,c,650);
    }
    return root(498,180,"两列分别有 "+a.ng+" 和 "+a.yn+" 个窗口内区块，其中 "+a.both+" 个相同。",g);
 }
 function ring(){
    $("#plot .halo")?.remove();
    const r=selected();
    if(!r||r.x==null||r.y==null||Math.max(r.x,r.y)>plotted.max)return;
    $("#plot svg").insertAdjacentHTML("beforeend",`<circle class="halo" cx="${plotted.X(r.x)}" cy="${plotted.Y(r.y)}" r="8" fill="none" pointer-events="none" stroke="#153c3c" stroke-width="2.1"/>`);
 }
 function paintPlot(){
    $("#plot").innerHTML=scatter();
    const outside=s.sampled-summary.missing-plotted.count;
    $("#caption").textContent="每点一个区块，三角形进入，菱形退出。黑圈标出当前选择。蓝带为 NG86 窗口，紫带为 YN00 窗口。虚线表示两列相等。图内 "+number(plotted.count)+" 个，轴外 "+number(outside)+" 个，另有 "+summary.missing+" 个缺中位数。";
    $("#zoom").setAttribute("aria-pressed",String(zoom));
    $("#zoom").textContent=zoom?"显示全部范围":"放大窗口附近";
    ring();
 }
 function render(resetClass=true){
    s=series[idx];
    $("#pair").value=idx;
    cache=series.map(t=>summarize(t,mode));
    summary=cache[idx];
    live=s.blocks.map(rowView);
    const a=summary,b=s.stats;
    $("#low").value=low;$("#high").value=high;
    $("#pairTitle").textContent=tag(s)+"　·　"+role(s)+(s.name&&s.name!==tag(s)?"　/　"+s.name:"");
    $("#coverage").textContent=s.sampled!==s.population?"仅抽样":s.sample_verified===false?"未附抽样单":"全部区块";
    $("#coverage").classList.toggle("warn",s.sampled!==s.population||s.sample_verified===false);
    $("#sample").textContent=number(s.sampled)+" / "+number(s.population)+" 区块　·　"+number(s.targets)+" 对目标";
    $("#modeLabel").textContent=concise[mode];
    $("#jump-peaks").hidden=!s.profiles;
    $$("#modes button").forEach((el,i)=>el.setAttribute("aria-pressed",String(mode===i)));
    $("#flowChart").innerHTML=flow();
    const net=a.yn-a.ng, lead=(a.xOnly||a.yOnly)?
        "两列都有中位数的区块中，"+a.in+" 个进入、"+a.out+" 个退出。另有 "+a.xOnly+" 个仅 NG86 有值且命中，"+a.yOnly+" 个仅 YN00 有值且命中。":
        "净变化 "+(net>0?"+":"")+net+"，有 "+number(a.in+a.out)+" 个区块跨过边界。";
    $("#explain").textContent=lead+" "+rules[mode];
    $("#classes").innerHTML=["out","in","both","no"].map(k=>
       `<button data-view="${k}" ${!a[k]?"disabled":""}>${swatch(k)}<span>${label[k]}</span><b style="color:${C[k]}">${number(a[k])}</b></button>`).join("");
    $("#exclusions").textContent="以不同目标基因对计，两列都有值 "+number(b.both)+" 对，仅 NG86 有值 "+number(b.ng_only)+" 对，仅 YN00 有值 "+number(b.yn_only)+" 对，两列均缺 "+number(b.neither)+" 对。YN00 等于 99 的有 "+number(b.yn99)+" 对。";
    $("#special").innerHTML=[["cap","含 99",b.capped_blocks],["repeat","有重复",b.repeated_blocks],["missing","缺中位数",a.missing],["all","查全部",s.sampled]].map(([k,title,n])=>
        `<button data-view="${k}" ${n?"":"disabled"}>${title}　${number(n)} 块</button>`).join("");
    $("#sensitivity").innerHTML=names.map((title,i)=>{
      const q=summarize(s,i);
      return `<button data-method="${i}" aria-pressed="${mode===i}"><span class="idx">0${i+1}</span>${title}
        <strong><span class="ng">${number(q.ng)}</span> → <span class="yn">${number(q.yn)}</span></strong>
        <small>同时命中 ${number(q.both)}　·　跨界 ${number(q.in+q.out)}</small></button>`;
    }).join("");
    paintPlot();
    overview();
    peakDisplay();
    if(resetClass&&pinned&&selected()){
       if(!matches(selected())){selection="all";query=""}
    }else if(resetClass){
       selection=a.in+a.out?(a.out>=a.in?"out":"in"):"all";
       focus="";query="";page=0;
    }
    filterList();
 }

 function matches(row){
    if(selection!=="all"&&selection!==row.key&&!row[selection])return false;
    if(!query)return true;
    if(query.startsWith("#"))return row.id===query.slice(1);
    return row.id===query||row.refs.some(([ref])=>s.pairs[Math.abs(ref)-1].slice(0,2).some(t=>t.toLowerCase().includes(query.toLowerCase())));
 }
 function filterList(){
    if($("#search").value!==query)$("#search").value=query;
    $("#sort").value=ordering;
    $("#which").value=selection;
    chosen=live.filter(matches);
    const compare={edge:(a,b)=>a.edge-b.edge,delta:(a,b)=>b.delta-a.delta,size:(a,b)=>b.refs.length-a.refs.length,id:(a,b)=>a.index-b.index};
    chosen.sort((a,b)=>compare[ordering](a,b)||a.index-b.index);
    const i=chosen.findIndex(t=>t.id===focus);
    if(i>=0)page=Math.floor(i/PAGE);
    else{
       page=Math.max(0,Math.min(page,Math.ceil(chosen.length/PAGE)-1));
       focus=chosen[page*PAGE]?.id||"";
    }
    const start=page*PAGE,count=chosen.length,part=chosen.slice(start,start+PAGE);
    $("#result").textContent=number(count)+" 个区块"+(count>PAGE?"　"+(page+1)+" / "+Math.ceil(count/PAGE)+" 页":"");
    $("#prev").disabled=!start;
    $("#next").disabled=start+PAGE>=count;
    $("#exportRows").disabled=!count;
    $("#list").innerHTML=part.map(t=>`<button data-block="${esc(t.id)}" aria-pressed="${t.id===focus}" title="${esc(tip(t))}"><span>#${esc(t.id)}</span><span class="ng">${dec(t.x,4)}</span><span class="yn">${dec(t.y,4)}</span><i style="color:${C[t.key]}">${action[t.key]}</i></button>`).join("")||
        "<p>没有相符记录。可先查看全部，再核对区块编号或基因 ID。</p>";
    ring();
    detail();
 }
 function genes(row){
    const seen=new Set();
    return row.refs.map(([ref,i,j],index)=>{
      const [a,b,x,y]=s.pairs[Math.abs(ref)-1];
      const repeat=seen.has(Math.abs(ref));
      seen.add(Math.abs(ref));
      const status=mode>=1&&(x==null||y==null)?"两列未配齐":mode>=2&&y===99?"排除上限值":mode>=3&&repeat?"重复去权":
         x==null?(y==null?"均缺":"仅 YN00"):y==null?"仅 NG86":"两列保留";
      const keep=mode===0||status==="两列保留";
      return {id:index+1,a:ref>0?a:b,b:ref>0?b:a,i,j,x,y,keepX:keep&&x!=null,keepY:keep&&y!=null,repeat,status};
    });
 }
 function anchors(r,items){
    const mx=extent(Math.max(high*1.42,(r.x||0)*1.15,(r.y||0)*1.15,.18));
    const min=93,span=452,X=x=>min+span*x/mx;
    let figure=rect(X(low),11,X(high)-X(low),125,"#dfedeb",3);
    for(let i=0;i<=4;i++){
       let x=mx*i/4;
       figure+=line(X(x),15,X(x),132,"#d9e1e3")+tx(X(x),156,dec(x,6),"middle",14);
    }
    for(const [m,keep,y,k,title] of [["x","keepX",42,"ng","NG86"],["y","keepY",105,"yn","YN00"]]){
       const count=items.filter(p=>p[keep]&&p[m]>mx).length;
       figure+=line(min,y,min+span,y,"#c9d8d9",1.2);
       figure+=tx(4,y-2,title,"start",16,C[k],600)+tx(4,y+17,"轴外 "+count,"start",13);
       const pool=items.filter(p=>p[keep]&&p[m]<=mx),step=Math.max(1,Math.ceil(pool.length/1800));
       for(let i=0;i<pool.length;i+=step){
         const p=pool[i];
         figure+=`<circle data-anchor="${p.id}" cx="${X(p[m])}" cy="${y+((p.id*7)%11-5)*2.1}" r="4.1" fill="${C[k]}" opacity=".55" style="cursor:pointer"><title>${esc("#"+p.id+" · "+p.a+" × "+p.b+" · "+title+" "+p[m])}</title></circle>`;
       }
       if(r[m]!=null){
          const x=X(r[m]);
          figure+=line(x,y-24,x,y+24,"white",5,'pointer-events="none"')+line(x,y-24,x,y+24,"#132c35",2.6,'pointer-events="none"');
       }
       figure+=tx(565,y-4,dec(r[m]),"start",17,C[k],650)+tx(565,y+17,number(m==="x"?r.nx:r.ny)+" 行","start",13);
    }
    return root(667,165,"各行的实心点代表纳入估计的锚点，竖线为中位数。",figure);
 }
 function detail(){
    const r=selected();
    $("#saveGenes").disabled=!r;$("#pin").disabled=!r;
    if(!r)pinned=false;
    $("#pin").setAttribute("aria-pressed",String(pinned));
    $("#pin").textContent=pinned?"解除固定":"固定区块";
    $("#pinned").hidden=!pinned;
    if(pinned)$("#pinned").textContent="#"+r.id+" 已固定　"+value(r.x)+" → "+value(r.y)+"　"+label[r.key]+"　↘ 追踪";
    $("#effect").innerHTML=r?r.scores.map(([x,y,ng,yn],i)=>`<button data-effect="${i}" title="${names[i]}　NG86 ${x} 行　YN00 ${y} 行" aria-pressed="${mode===i}">${concise[i]}<b>${dec(ng)} → ${dec(yn)}</b><span style="color:${C[flag(ng,yn)]}">${action[flag(ng,yn)]}</span></button>`).join(""):"";
    $("#detail .scroll").scrollTop=0;
    $("#detail .scroll").scrollLeft=0;
    if(!r){
       $("#pages").hidden=true;
       $("#blockTitle").textContent="等待选择";
       for(const q of ["meta","anchorPlot","anchorRows","geneNote"])$("#"+q).innerHTML="";
       return;
    }
    const values=genes(r),start=r.refs[0],end=r.refs[r.refs.length-1];
    $("#blockTitle").textContent="区块 #"+r.id+"　·　"+label[r.key];
    $("#meta").textContent=s.left+" "+r.ca+" ("+start[1]+"→"+end[1]+") × "+s.right+" "+r.cb+" ("+start[2]+"→"+end[2]+")　·　"+r.refs.length+" 行锚点　·　镜像 "+r.mirrors+" 条　·　最大 P "+(r.p??"未提供");
    $("#anchorPlot").innerHTML=anchors(r,values);
    const desc=values.filter(g=>g.repeat).length+" 行重复，"+values.filter(g=>g.y===99).length+" 行 YN00 等于 99。";
    const full=v=>v==null?"缺值":String(v);
    $("#geneNote").textContent="点代表纳入的锚点，纵向错开仅为可读。竖线为中位数（"+full(r.x)+" → "+full(r.y)+"）。"+desc+" 点击点位可定位表格行。";
    if(values.length>1800)$("#geneNote").textContent+=" 超过 1,800 行时，点位按顺序等距抽取，每列最多展示 1,800 个，计算和 TSV 使用全部数据。";
    const term=query&&!query.startsWith("#")&&query!==r.id?query.toLowerCase():"";
    const found=term?values.find(g=>g.a.toLowerCase().includes(term)||g.b.toLowerCase().includes(term)):null;
    genePage(values,found?.id||1,!!found);
 }
 const ROWS=200;
 function genePage(values,id,highlight){
    const pos=Math.floor((id-1)/ROWS)*ROWS;
    $("#pages").hidden=values.length<=ROWS;
    $("#range").textContent=(pos+1)+"–"+Math.min(pos+ROWS,values.length)+" / "+number(values.length);
    $("#before").disabled=pos===0;
    $("#after").disabled=pos+ROWS>=values.length;
    $("#before").onclick=()=>genePage(values,pos+1-ROWS,false);
    $("#after").onclick=()=>genePage(values,pos+1+ROWS,false);
    const col=v=>v==null?"—":esc(v);
    $("#anchorRows").innerHTML="<thead><tr><th>锚点</th><th>"+esc(s.left)+" · 1</th><th>"+esc(s.right)+" · 2</th><th>NG86</th><th>YN00</th><th>当前规则</th></tr></thead><tbody>"+
       values.slice(pos,pos+ROWS).map(g=>`<tr id="gene-${g.id}"><td>${g.id}</td><td>${esc(g.a)}</td><td>${esc(g.b)}</td><td class="${!g.keepX?"changed":"ng"}">${col(g.x)}</td><td class="${!g.keepY||g.y===99?"changed":"yn"}">${col(g.y)}</td><td>${g.status}${g.repeat?" · 重复":""}${g.y===99?" · 99":""}</td></tr>`).join("")+"</tbody>";
    const scroller=$("#detail .scroll");
    scroller.scrollTop=0;
    if(highlight){
      const row=$("#gene-"+id);row.classList.add("on");
      scroller.scrollTop=Math.max(0,row.getBoundingClientRect().top-scroller.getBoundingClientRect().top-100);
    }
 }
 function overview(){
    const a=s.stats;
    $("#overviewNote").textContent=concise[mode]+"　·　窗口 "+low+"–"+high+"。点击比较名称切换。进入、退出只统计两列都有区块中位数的记录。缺失另列。";
    $("#all").innerHTML="<thead><tr><th>比较</th><th>范围</th><th>入选 / 总区块</th><th>NG86 命中 / 有值</th><th>YN00 命中 / 有值</th><th>都在</th><th>进入</th><th>退出</th><th>缺中位数</th><th>99 基因对</th></tr></thead><tbody>"+
       defaults.map(i=>{
          const t=series[i],b=cache[i];
          return `<tr class="${i===idx?"on":""}"><td><button data-switch="${i}">${esc(t.name||tag(t))}</button></td><td>${role(t)}</td><td>${number(t.sampled)} / ${number(t.population)}${t.population!==t.sampled?"　抽样":""}</td><td class="ng">${number(b.ng)} / ${number(b.nx)}</td><td class="yn">${number(b.yn)} / ${number(b.ny)}</td><td>${number(b.both)}</td><td style="color:${C.in}">${number(b.in)}</td><td style="color:${C.out}">${number(b.out)}</td><td>${number(b.missing)}</td><td>${number(t.stats.yn99)}</td></tr>`;
       }).join("")+"</tbody>";
    const title=d.preview?"在桌面端复查":"在自己的项目中复查";
    const body=d.preview?"主项目采用 NG86 列。试用包的 Estimators 文件夹另有五物种自比对项目，可在桌面端切换比较、查看峰位、点图与局部共线。":"这里固定了标准峰位检查参数，锚点与区块数沿用原始纳入范围。默认窗口只供演示，可改成自己的区间。";
    $("#origin").innerHTML=`<h3>${title}</h3><p>${body} 区块号沿用原始 WGDI。这里未按 P 值或长度二次筛选。${s.sample_verified===false?'未提供抽样清单，已按导入的全部结构区块统计，不能确认每个基因对都尝试过估计。':''}${d.preview?'<a href="START_HERE.zh.html">试用包入口 ↗</a>':""}</p>
    <p>当前比较第 ${idx+1} 组，原始 ${number(s.raw_alignments)} 条。入选目标中，${s.absent==null?"":"未见结果行 "+number(s.absent)+" 对，"}NG86 零值 ${number(a.zero_ng)} 对，YN00 零值 ${number(a.zero_yn)} 对。</p>
    <p>区块表 SHA-256<br><code>${esc(s.structure)}</code><br>Ks 表 SHA-256<br><code>${esc(s.estimates)}</code></p>`;
    if(!d.preview)$("#overview h2").textContent=series.length===1?"比较汇总":"各组结果";
 }
 const fileBase=()=>"Ks_"+(idx+1)+"_"+modes[mode]+"_"+low+"_"+high;
 function download(name,content,type){
    const link=document.createElement("a");
    const url=URL.createObjectURL(new Blob([content],{type}));
    link.href=url;link.download=name;document.body.appendChild(link);link.click();link.remove();
    setTimeout(()=>URL.revokeObjectURL(url),30000);
 }
 function tsv(name,rows){
    const cell=v=>{
       if(v==null)return "";
       const text=String(v);
       if(typeof v==="string"&&/^\s*[=+\-@\t\r\n]/.test(text))return "'"+text.replace(/[\r\n\t]/g," ");
       if(/[\r\n\t"]/.test(text))return '"'+text.replaceAll('"','""')+'"';
       return text;
    };
    download(name+".tsv","\ufeff"+rows.map(row=>row.map(cell).join("\t")+"\n").join(""),"text/tab-separated-values;charset=utf-8");
 }
 const common=["comparison","left","right","mode","low","high","sampled","population"];
 const prefix=(t=s,i=idx,m=mode)=>[i+1,t.left,t.right,modes[m],low,high,t.sampled,t.population];
 function geneExport(){
    const r=selected();if(!r)return;
    tsv(fileBase()+"_block_"+r.id.replace(/[^.A-Za-z0-9_-]/g,"_"),[[...common,"block","anchor","chr1","gene1","order1","chr2","gene2","order2","NG86","YN00","keep_NG86","keep_YN00","repeated","flag_99"],
      ...genes(r).map(g=>[...prefix(),r.id,g.id,r.ca,g.a,g.i,r.cb,g.b,g.j,g.x,g.y,+g.keepX,+g.keepY,+g.repeat,+(g.y===99)])]);
 }
 function blockExport(){
    tsv(fileBase()+"_"+selection,[[...common,"block","chr1","start1","end1","chr2","start2","end2","max_p","mirrors","anchors","n_ng","n_yn","NG86","YN00","NG86_hit","YN00_hit","transition","has_99","has_repeated","support_changed_median"],
      ...chosen.map(r=>[...prefix(),r.id,r.ca,r.refs[0][1],r.refs.at(-1)[1],r.cb,r.refs[0][2],r.refs.at(-1)[2],r.p,r.mirrors,r.refs.length,r.nx,r.ny,r.x,r.y,r.x==null?null:+hit(r.x),r.y==null?null:+hit(r.y),r.key,+r.cap,+r.repeat,+r.support])]);
 }
 function summaryExport(){
    tsv("Ks_summary_"+low+"_"+high,[[...common,"ng_valid","yn_valid","ng_in","yn_in","paired_blocks","both_in","entered","exited","ng_in_yn_missing","yn_in_ng_missing","targets","both_pairs","ng_only","yn_only","neither","yn99"],
      ...series.flatMap((t,i)=>modes.map((_,m)=>{
         const q=summarize(t,m),a=t.stats;
         return [...prefix(t,i,m),q.nx,q.ny,q.ng,q.yn,t.sampled-q.missing,q.both,q.in,q.out,q.xOnly,q.yOnly,t.targets,a.both,a.ng_only,a.yn_only,a.neither,a.yn99];
      }))]);
 }
 function figure(){
    const a=summary,scope=s.sampled===s.population?"全部":"抽样";
    let html=rect(0,0,1110,622,"white")+tx(36,34,"PHYTOFLOW     /     WGDI    +    Ks", "start",14,C.ng,660)+
      tx(36,68,tag(s)+"    ·    "+role(s)+"    /    "+names[mode],"start",23,C.ink,680)+
      tx(36,94,"窗口 "+low+"–"+high+"    ·    "+scope+" "+s.sampled+" / "+s.population+" 个区块    ·    入选目标 "+s.targets+" 对","start",16)+
      scatter(true).replace("<svg ",'<svg x="17" y="120" width="580" height="416" ')+
      flow().replace("<svg ",'<svg x="623" y="138" width="458" height="166" ');
    for(const [i,k] of ["out","in","both","no","missing"].entries()){
        const y=344+i*37;
        html+=rect(685,y-12,12,12,C[k],5)+tx(712,y,label[k],"start",17,C.ink)+tx(1010,y,number(a[k]),"end",18,C[k],600);
    }
    html+=line(40,552,1070,552,C.line)+
        tx(39,579,"每点为一个区块，虚线表示两列相等。图内 "+plotted.count+" 个，图外 "+(s.sampled-a.missing-plotted.count)+" 个，缺中位数 "+a.missing+" 个。进出以双列有值为准。","start",15)+
        tx(39,604,"仅 NG86 有值且命中 "+a.xOnly+" 个，仅 YN00 有值且命中 "+a.yOnly+" 个。共享窗口不能证明共享加倍或相同事件年龄。","start",14);
    const svg=root(1110,622,"NG86 与 YN00 对照",html).replace("<svg ",'<svg width="1110" height="622" font-family="Microsoft YaHei, PingFang SC, sans-serif" ');
    download(fileBase()+".svg",svg,"image/svg+xml;charset=utf-8");
 }


 function inspect(kind,block="",scroll=true){
    selection=kind;focus=block;page=0;query="";filterList();
    const item=$("#list button[aria-pressed=true]");
    if(item)$("#list").scrollTop=Math.max(0,item.offsetTop-$("#list").offsetTop-46);
    if(scroll)(block&&matchMedia("(max-width:820px)").matches?$("#detail"):$("#blocks")).scrollIntoView();
 }
 function switchPair(i,scroll=false){
    idx=i;focus="";pinned=false;invalid("");render();
    if(scroll)$("#top").scrollIntoView();
 }
 function update(){
    const a=$("#low").valueAsNumber,b=$("#high").valueAsNumber;
    if(!(a>=0&&a<b&&b<=100)){
       invalid("窗口需满足 0 ≤ 下限 < 上限 ≤ 100。仍展示上一次有效窗口。");return;
    }
    invalid("");low=a;high=b;render();
 }
 function saveState(){
    const route=[idx+1,modes[mode],low,high,Number(zoom),selection,focus?"b"+encodeURIComponent(focus):"-",ordering,Number(pinned)].join("/");
    if(query&&!focus){message("没有相符区块。请先清除搜索。");return}
    location.hash="v1/"+route;
    message("可用浏览器书签返回本区块。网址只记录选择，不含搜索词。");
 }
 let routed=false;
 function restore(){
    if(!location.hash.startsWith("#v1/"))return false;
    const [id,m,x,y,z,k,block,order,pin,...rest]=location.hash.slice(4).split("/");
    const i=Number(id)-1;
    let b="";
    if(block?.startsWith("b")){try{b=decodeURIComponent(block.slice(1))}catch{return false}}
    if(!Number.isInteger(i)||!series[i]||!modes.includes(m)||!x||!y||!(+x>=0&&+x<+y&&+y<=100)||!["0","1"].includes(z)||
       !["0","1"].includes(pin)||!Object.hasOwn(label,k)||!["edge","delta","size","id"].includes(order)||rest.length||
       (block!=="-"&&!series[i].blocks.some(a=>a[0]===b))){
       invalid("未找到此位置。可重新选择比较或区块。");return false;
    }
    idx=i;pinned=pin==="1";mode=modes.indexOf(m);low=+x;high=+y;zoom=z==="1";selection=k;ordering=order;focus=b;query="";page=0;
    invalid("");render(false);
    if(!routed)$("#blocks").scrollIntoView();
    return true;
 }
 $("#modes").innerHTML=names.map((t,i)=>`<button data-method="${i}" aria-pressed="false">${t}</button>`).join("");
 $("#pair").innerHTML=defaults.map(i=>{
    const t=series[i],title=d.preview&&t.left===t.right?"　"+taxa[t.left]:"";
    return opt(i,(i+1).toString().padStart(2,"0")+"　"+(t.name||tag(t))+title+(t.sampled===t.population?"":"　抽样"));
 }).join("");
 $("#which").innerHTML=Object.entries(label).map(([k,v])=>opt(k,v)).join("");
 $("#pair").onchange=e=>switchPair(+e.target.value);
 $("#go").onclick=update;
 $("#reset").onclick=()=>{[low,high]=d.window;mode=1;zoom=true;ordering="edge";pinned=false;invalid("");render()};
 $("#zoom").onclick=()=>{zoom=!zoom;paintPlot()};
 $("#pin").onclick=()=>{pinned=!pinned;detail();message(pinned?"调整窗口或计入规则将保留这个区块。":"已解除固定。")};
 $("#pinned").onclick=()=>$("#detail").scrollIntoView();
 $("#clear").onclick=()=>inspect("all","",false);
 $("#next").onclick=()=>{page++;focus="";filterList();$("#list").scrollTop=0};
 $("#prev").onclick=()=>{page--;focus="";filterList();$("#list").scrollTop=0};
 $("#sort").onchange=e=>{ordering=e.target.value;focus="";page=0;filterList()};
 $("#which").onchange=e=>{selection=e.target.value;focus="";page=0;filterList()};
 $("#search").oninput=e=>{
    if(e.isComposing)return;
    query=e.target.value;page=0;focus="";filterList();
 };
 $("#saveSummary").onclick=summaryExport;
 $("#saveGenes").onclick=geneExport;
 $("#exportRows").onclick=blockExport;
 $("#saveFig").onclick=figure;
 $("#bookmark").onclick=()=>{routed=true;saveState();setTimeout(()=>{routed=false},0)};
 for(const el of [$("#low"),$("#high")])el.addEventListener("keydown",e=>{if(e.key==="Enter")update()});
 window.addEventListener("hashchange",()=>{if(!routed)restore()});
 document.addEventListener("click",e=>{
    const t=e.target.closest("[data-method],[data-view],[data-switch],[data-point],[data-block],[data-anchor],[data-effect]");
    if(!t)return;
    const a=t.dataset;
    if(a.effect!==undefined){
       const y=$("#detail").getBoundingClientRect().top;
       pinned=true;mode=+a.effect;invalid("");render();
       window.scrollBy(0,$("#detail").getBoundingClientRect().top-y);
       $("#effect button[aria-pressed=true]").focus({preventScroll:true});
    }else if(a.method!==undefined){
       mode=+a.method;invalid("");render();
       if(!t.isConnected)$("#stage").scrollIntoView();
       $("#modes button[aria-pressed=true]").focus({preventScroll:true});
    }else if(a.switch!==undefined)switchPair(+a.switch,true);
    else if(a.view)inspect(a.view);
    else if(a.point!==undefined){
       const r=live[+a.point];
       $("#bubble").hidden=true;
       inspect(r.key,r.id);
    }else if(a.block){
       focus=a.block;
       $$("#list [data-block]").forEach(btn=>btn.setAttribute("aria-pressed",String(btn.dataset.block===focus)));
       detail();ring();
       if(matchMedia("(max-width:820px)").matches)$("#detail").scrollIntoView();
    }else if(a.anchor){
       genePage(genes(selected()),+a.anchor,true);
       const row=$("#gene-"+a.anchor);
       row.classList.add("on");
       row.scrollIntoView({block:"center",inline:"nearest"});
    }
 });
 $("#plot").addEventListener("pointermove",e=>{
    const t=e.target.closest("[data-point]"),b=$("#bubble");
    if(!t||e.pointerType==="touch"){b.hidden=true;return}
    b.textContent=tip(live[+t.dataset.point]);b.hidden=false;
    b.style.left=Math.max(6,Math.min(e.clientX+16,innerWidth-b.offsetWidth-10))+"px";
    b.style.top=Math.max(6,Math.min(e.clientY+13,innerHeight-b.offsetHeight-10))+"px";
 });
 $("#plot").addEventListener("pointerleave",()=>{$("#bubble").hidden=true});
 document.addEventListener("scroll",()=>{$("#bubble").hidden=true});
 document.addEventListener("keydown",e=>{if(e.key==="Escape"){$("#bubble").hidden=true;$("#toast").hidden=true}});
let profileTab="grid";
 const profileNames={grid:"参数组合",omissions:"逐条剔除",axes:"改变横轴"};
 const pset=()=>s.profiles?.slice(2*mode,2*mode+2);
 const usable=t=>t.enough&&t.removed!==0;
 const pickInside=t=>usable(t)&&t.peaks.some(hit);
 function trialName(t,key){
    if(key==="axes")return "上限 "+dec(t.x);
    if(key==="omissions")return "移除 "+t.chrom;
    return (t.unit==="blocks"?"区块":"锚点")+"   ≥"+t.length+"   P≤"+t.p+"   h="+t.h.toFixed(2);
 }
 function peakDisplay(){
    const models=pset(),present=!!models;
    for(const code of ["peaks","peakRule","peakCheck","jump-peaks"])$("#"+code).hidden=!present;
    if(!present)return;
    const topic=profileTab;
    const [a,b]=models;
    $("#peakTitle").textContent=tag(s)+"　·　窗口里有峰吗？";
    const text=r=>{
       const here=r.grid[1].peaks.filter(hit);
       const near=r.unbinned.filter(x=>low-.1<=x&&x<=high+.1);
       return (r.method?"YN00":"NG86")+" "+(here.length?"检出 "+here.map(x=>dec(x)).join("、"):"未检出")+(near.length?"（不分箱的邻近极大值 "+near.map(x=>dec(x)).join("、")+"）":"");
    };
    $("#peakExplain").textContent="采用"+concise[mode]+"，以区块为单位，带宽 0.10，横轴 0–3。"+text(a)+"，"+text(b)+"。";
    const cnt=arr=>number(arr.filter(pickInside).length)+" / "+number(arr.filter(usable).length);
    $("#peakSwitch").innerHTML=Object.entries(profileNames).map(([k,title])=>`<button data-topic="${k}" aria-pressed="${topic===k}">${title}<b><span class="ng">${cnt(a[k])}</span>　<span class="yn">${cnt(b[k])}</span></b></button>`).join("");
    const max=Math.max(.75,Math.min(20,high*1.32)),min=0;
    const W=1140,L=244,R=822,pitch=29,N=a[topic].length,H=92+N*pitch;
    const X=x=>L+(R-L)*(x-min)/(max-min);
    let str=rect(0,0,W,H,"#ffffff");
    const name={grid:"单位　锚点数　P　带宽",omissions:"剔除的序列",axes:"显示范围"}[topic];
    str+=tx(12,26,name,"start",15,C.ink,600)+tx(884,26,"NG86","middle",16,C.ng,680)+tx(1002,26,"YN00","middle",16,C.yn,680)+tx(1098,26,"同窗","middle",14);
    const top=48,bt=H-39;
    for(let i=0;i<N;i++)if(i%2===0)str+=rect(0,top+i*pitch,W,pitch,"#f5f8f7",5);
    if(low<=max)str+=rect(X(low),top,X(Math.min(high,max))-X(low),bt-top,"#cde8d7",1,'fill-opacity=".68"');
    for(let i=0;i<=5;i++){
       const tick=i*max/5;
       str+=line(X(tick),top,X(tick),bt,C.line)+tx(X(tick),28,dec(tick,4),"middle",14)+tx(X(tick),bt+22,dec(tick,4),"middle",14);
    }
    for(const x of [low,high])if(x<=max)str+=line(X(x),top,X(x),bt,"#87b496",1.3);
    for(let i=0;i<N;i++){
       const r=a[topic][i],other=b[topic][i],y=top+(i+.5)*pitch;
       const t=trialName(r,topic);
       str+=tx(12,y+5,t.length<=25?t:t.slice(0,22)+"…","start",14,C.ink);
       const p=[r,other];
       for(const [j,item] of p.entries()){
          const color=j?C.yn:C.ng;
          const v=item.peaks.find(hit);
          const dist=x=>Math.min(Math.abs(x-low),Math.abs(x-high));
          const shown=v??item.peaks.slice().sort((a,b)=>dist(a)-dist(b))[0];
          const name=usable(item)?(shown==null?"无峰":dec(shown,5)):(item.removed===0?"未覆盖":"不足");
          const title=trialName(item,topic)+" · "+(j?"YN00":"NG86")+" · n="+item.n+" · "+(item.peaks.map(q=>dec(q)).join(", ")||name);
          str+=`<g><title>${esc(title)}</title>`+tx(j?1002:884,y+5,name,"middle",14,v!=null?color:C.dim,v!=null?690:420);
          for(const x of item.peaks){
             if(x>max)continue;
             const xx=X(x);
             const mark=j?rect(xx-4.4,y+1,8.8,8.8,color,1.5):`<circle cx="${xx}" cy="${y-5}" r="4.8" fill="${color}"/>`;
             str+=`<g opacity="${hit(x)?1:.5}">${mark}</g>`;
          }
          str+="</g>";
       }
       const status=!p.every(usable)?"—":p.every(pickInside)?"两列":p.some(pickInside)?"单列":"无";
       str+=tx(1098,y+5,status,"middle",14,status==="两列"?C.in:status==="单列"?C.out:C.dim,600);
    }
    $("#peakGraph").innerHTML=root(W,H,profileNames[topic]+"下的局部峰对照。NG86 为圆点，YN00 为方点。",str);
    const foot={grid:"长度筛选按原始锚点数计。锚点模式对所有保留区块中的同一基因对只计一次。",omissions:"逐次排除任一端涉及给定序列的区块。没有移除有效观测的序列不计入分母。",axes:"仅调整显示上限。峰位网格固定。轴内有效值和可见的峰支撑区间仍会影响能否报告。"}[topic];
    $("#peakFoot").textContent="圆点为 NG86，方点为 YN00。浅绿色是所选区间。分数表示有窗口内峰的设置数 / 可评估设置数。图显示 0–"+dec(max,4)+"，数值列优先列出窗口内最高峰，否则列出离窗口最近的峰。"+foot+" 各次计算共享原始数据，比例不能当作置信度。";
 }
 function exportPeaks(){
    const rows=[[...common,"method","check","min_length","max_p","unit","bandwidth","x_max","removed_sequence","removed_n","valid","missing","over","evaluable","in_window","all_detected_peaks"]];
    for(const profile of s.profiles){
       const head=[...prefix(s,idx,profile.mode),profile.method?"YN00":"NG86"];
       for(const key of Object.keys(profileNames))for(const t of profile[key]){
           rows.push([...head,key,t.length??1,t.p??1,t.unit??"blocks",t.h??.1,t.x??3,t.chrom??"",t.removed??0,t.n,t.missing,t.over,+usable(t),usable(t)?+pickInside(t):"",t.peaks.join("|")]);
       }
       rows.push([...head,"unbinned_reference",1,1,"blocks",.1,3,"",0,profile.grid[1].n,profile.grid[1].missing,profile.grid[1].over,"","",profile.unbinned.join("|")]);
    }
    tsv("Ks_peaks_"+(idx+1)+"_"+low+"_"+high,rows);
 }
 $("#savePeaks").onclick=exportPeaks;
 $("#peakSwitch").onclick=e=>{
    const b=e.target.closest("button[data-topic]");if(!b)return;
    profileTab=b.dataset.topic;peakDisplay();
    $("#peakSwitch [aria-pressed=true]").focus({preventScroll:true});
 }; if(d.example_window)document.querySelector(".desc").textContent="项目未指定 Ks 窗口，先用 0.24–0.45 演示。请改成适合自己研究的区间。";
 if(!restore())render();
})();
