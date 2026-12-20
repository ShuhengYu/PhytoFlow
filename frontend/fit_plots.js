/* Standalone SVG views of the fit. All numeric locations come from tables,
   including the original R hclust merges. Only view controls carry data-* keys. */
window.FitPlots=(()=>{
  "use strict";
  const L=(a,b)=>state.lang==="zh"?a:b;
  const ink="#183d35",muted="#506963",accent="#047960",hot="#b04b2b",bg="#fff";
  const pos=v=>Number(v.toFixed(2));
  const fmt=(v,n=3)=>Number.isFinite(+v)?(+v).toLocaleString("en-US",{maximumFractionDigits:n}):"NA";
  // A value close to one must not be labelled as perfect correlation.
  function corr(v,n=3,dense=false){
    if(v==null||!Number.isFinite(+v))return "NA";
    const r=+v,m=Math.abs(r);
    if(m<1&&m.toFixed(n)===(1).toFixed(n)){
      if(dense)return m>=.9995?(r<0?"<−.999":">.999"):r.toFixed(3);
      return String(r);
    }
    return dense?(m.toFixed(n)===(0).toFixed(n)?(0).toFixed(n):r.toFixed(n)):fmt(r,n);
  }
  const prob=v=>v==null||!Number.isFinite(+v)?"NA":+v===0?"0":+v<.001?(+v).toExponential(2):(+v).toPrecision(3);
  const clip=(s,len=16)=>Array.from(s).length<=len?s:Array.from(s).slice(0,len-5).join("")+"…"+Array.from(s).slice(-4).join("");
  const title=v=>`<title>${esc(v)}</title>`;
  const txt=(x,y,v,size=12,fill=ink,anchor="start",weight=400)=>`<text x="${pos(x)}" y="${pos(y)}" font-size="${size}" font-weight="${weight}" text-anchor="${anchor}" fill="${fill}">${esc(v)}</text>`;
  const line=(x,y,a,b,color="#e1eae5")=>`<path d="M${pos(x)} ${pos(y)} L${pos(a)} ${pos(b)}" stroke="${color}" fill="none"/>`;
  const rect=(x,y,w,h,color,r=2)=>`<rect x="${pos(x)}" y="${pos(y)}" width="${pos(w)}" height="${pos(h)}" rx="${r}" fill="${color}"/>`;
  const swatch=n=>/^[a-zA-Z]{2,24}$/.test(n)&&CSS.supports("color",n)?n:"#65887c";
  const svg=(w,h,head,note,body,extra="")=>`<svg xmlns="http://www.w3.org/2000/svg" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}" font-family="Arial, Microsoft YaHei, sans-serif" role="img" aria-label="${esc(head)}">
    ${title(head)}<desc>${esc(note)}</desc>${rect(0,0,w,h,bg,0)}${txt(24,32,head,18,ink,"start",700)}${txt(24,54,note,12,muted)}${body}${extra}</svg>`;
  function shade(r){
    const hi=r<0?[37,93,161]:[180,66,34],white=[246,248,248];
    return white.map((v,i)=>Math.round(v+(hi[i]-v)*Math.min(1,Math.abs(r))));
  }
  const color=r=>"rgb("+shade(r).join(",")+")";
  function textColor(r){
    const light=shade(r).reduce((sum,c,i)=>sum+[.2126,.7152,.0722][i]*((c/255+.055)/1.055)**2.4,0);
    return light<.18?bg:light<.34?"#071311":ink;
  }
  const labels=(s,n=16)=>clip(s,/[^\x00-\x7f]/.test(s)?Math.ceil(n*.63):n);
  function matrix(f,selection){
    const all=f.associations;
    const traitNames=f.meta.traits, moduleNames=Object.keys(f.scores.modules);
    const modules=moduleNames.slice(selection.y,selection.y+14),traits=traitNames.slice(selection.x,selection.x+8);
    const index=new Map(all.map((a,i)=>[a.module+"\t"+a.trait,i]));
    const dx=Math.min(112,528/traits.length),left=161,top=161,dy=38;
    const w=762,h=top+dy*modules.length+66;
    let g="";
    traits.forEach((name,j)=>{
      g+=`<g transform="translate(${left+dx*(j+.5)-7} ${top-8}) rotate(-43)">${title(name)}${txt(0,0,labels(name,13),12,name===f.meta.settings.target?accent:muted,"start",name===f.meta.settings.target?700:500)}</g>`;
    });
    modules.forEach((name,i)=>{
      const y=top+dy*i;
      g+=`<g>${title(name)}${rect(18,y+12,10,12,swatch(name))}${txt(35,y+23,labels(name,14),12)}${txt(151,y+23,f.distribution[name],11,muted,"end")}</g>`;
      traits.forEach((t,j)=>{
        const x=left+j*dx,k=index.get(name+"\t"+t),record=all[k],r=+record.r,significant=+record.padj<.05;
        const a11y=name+" · "+t+"  r = "+corr(r,5)+"  BH = "+prob(record.padj);
        g+=`<g data-fit-cell="${k}" tabindex="${k===selection.i?0:-1}" role="button" aria-label="${esc(a11y)}" aria-pressed="${k===selection.i}">
        ${title(a11y)}${rect(x,y,dx-3,dy-3,color(r),4)}
        ${txt(x+dx/2-1,y+22,corr(r,2,true)+(significant?" *":""),Math.abs(r)>=.995?12:13,textColor(r),"middle",600)}
        ${k===selection.i?`<rect x="${x+1}" y="${y+1}" width="${dx-5}" height="${dy-5}" rx="4" stroke="#102d32" stroke-width="2.2" fill="none"/>`:""}</g>`;
      });
    });
    for(let i=0;i<=40;i++)g+=rect(45+4*i,h-37,4.1,10,color(i/20-1),0);
    g+=txt(35,h-27,"−1",11,muted,"end")+txt(127,h-14,"0",11,muted,"middle")+txt(215,h-27,"+1",11,muted);
    g+=txt(694,h-29,L("星号表示全表 BH < 0.05","* Global BH < 0.05"),12,muted,"end");
    const pg=moduleNames.length>14||traitNames.length>8?"  ·  "+(selection.y+1)+"–"+(selection.y+modules.length)+"/"+moduleNames.length+" × "+(selection.x+1)+"–"+(selection.x+traits.length)+"/"+traitNames.length:"";
    return svg(w,h,L("模块与性状的相关性","Module–trait correlations")+pg,
      L("Pearson r  ·  模块旁数字为基因数，绿色列名为拟合时的 GS 性状","Pearson r  ·  counts show module size, green marks the fitted GS trait"),g);
  }
  const rule=s=>({manual:L("指定值","User-specified"),first_eligible:L("首个达标值","First eligible"),
    exploratory_fallback:L("探索性回退值","Exploratory fallback")})[s]||s;
  function powers(f,selection){
    const cut=+f.meta.settings.fit_cut;
    const rows=[...f.power].sort((a,b)=>a.power-b.power);
    const x=v=>69+(+v-1)*613/29,high=Math.max(1,...rows.map(r=>+r.mean_k||0));
    let body="";
    for(const [field,offset,max,leg] of [["R2",100,1,"R²"],["mean_k",305,high,L("平均连接度","Mean connectivity")]]){
      const y=v=>offset+135-135*(+v)/max;
      body+=txt(26,offset-15,leg,13,ink,"start",600);
      for(let i=0;i<=4;i++){
        const t=i*max/4;
        body+=line(69,y(t),682,y(t))+txt(60,y(t)+4,fmt(t,max===1?2:1),11,muted,"end");
      }
      if(field==="R2")body+=`<path d="M69 ${y(cut)}H682" stroke="#cf8529" stroke-dasharray="5 4"/>`+txt(676,offset-15,L("阈值 ","Cutoff ")+cut,12,hot,"end");
      for(const v of [1,5,10,15,20,25,30])body+=txt(x(v),offset+154,v,11,muted,"middle");
      let prev;
      rows.forEach((p,j)=>{
        if(!Number.isFinite(+p[field])){prev=null;return;}
        const a=x(p.power),b=y(p[field]);
        if(prev)body+=line(prev[0],prev[1],a,b,accent);prev=[a,b];
        const info="β "+p.power+" · R² "+fmt(p.R2)+" · slope "+fmt(p.slope)+" · k "+fmt(p.mean_k);
        body+=`<g data-fit-power="${j}" tabindex="-1" role="button" aria-label="${esc(info)}">${title(info)}
          <circle cx="${a}" cy="${b}" r="9" fill="transparent"/>
          <circle cx="${a}" cy="${b}" r="${+p.selected?6:3.7}" fill="${+p.selected?hot:accent}"/>
          ${+p.power===selection.beta?`<circle cx="${a}" cy="${b}" r="8.5" fill="none" stroke="${ink}" stroke-width="1.7"/>`:""}</g>`;
      });
    }
    body+=txt(380,487,L("软阈值 β","Power β"),13,muted,"middle");
    return svg(726,507,L("软阈值检查","Power diagnostics")+"   ·   β "+f.summary.power+"   "+rule(f.summary.rule),
      L("橙色为实际采用值。自动选择还要求斜率 < 0、平均连接度 ≥ 1。","Orange marks the fit. Automatic selection also requires slope < 0 and mean connectivity ≥ 1."),body);
  }
  function scatter(f,selection){
    const row=f.associations[selection.i],samples=f.scores.samples,
      xs=f.scores.traits[row.trait],ys=f.scores.modules[row.module];
    const ax=Math.min(...xs),bx=Math.max(...xs),ay=Math.min(...ys),by=Math.max(...ys);
    const w=726,H=453;
    const x=n=>96+560*(n-ax)/(bx-ax||1),y=n=>375-271*(n-ay)/(by-ay||1);
    const ticks=(vs,a,b)=>new Set(vs).size<=6?[...new Set(vs)].sort((x,y)=>x-y):Array.from({length:5},(_,i)=>a+i*(b-a)/4);
    let g="";
    for(const v of ticks(ys,ay,by)){g+=line(83,y(v),673,y(v))+txt(75,y(v)+4,fmt(v,4),12,muted,"end");}
    for(const v of ticks(xs,ax,bx)){g+=line(x(v),91,x(v),386)+txt(x(v),406,fmt(v,3),11,muted,"middle");}
    g+=txt(378,433,labels(row.trait,56),13,muted,"middle");
    g+=txt(24,81,"ME · "+row.module,13,accent,"start",600)+txt(692,81,"r = "+corr(row.r)+"   BH = "+prob(row.padj),13,ink,"end",600);
    samples.forEach((s,i)=>{
      const tip=s+" · "+row.trait+" = "+fmt(xs[i],6)+" · ME = "+fmt(ys[i],6);
      g+=`<circle cx="${pos(x(xs[i]))}" cy="${pos(y(ys[i]))}" r="5.5" fill="${accent}" stroke="#fff" opacity=".78" data-fit-sample="${i}" role="button" aria-label="${esc(tip)}">${title(tip)}</circle>`;
    });
    const k=selection.sample;
    if(k>=0&&k<samples.length){
      const a=x(xs[k]),b=y(ys[k]),right=a>448;
      g+=`<circle cx="${a}" cy="${b}" r="7" stroke="${hot}" stroke-width="2.3" fill="none"/>`;
      g+=txt(a+(right?-12:12),b-4,labels(samples[k],20),13,hot,right?"end":"start",700);
    }
    return svg(w,H,L("样本与模块特征向量","Sample values and module eigengenes"),
      L("每点为一个样本，坐标未经抖动。重叠点可在列表中单独查看。","One point per sample. Coordinates are unjittered. Select overlapping points from the list."),g);
  }
  function tree(f,selection){
    const gene=selection.chart==="genes",t=f.trees[selection.chart];
    const n=t.leaves.length,span=Math.max(646,n*(gene?.56:17));
    const height=gene?456:567,w=Math.ceil((gene?95:164)+span),step=span/n;
    const x=i=>72+step*(i-.5),peak=Math.max(1e-12,...t.merges.map(m=>m[2])),y=v=>337-242*v/peak;
    let body="",path="";
    const nodes=new Map();
    for(let i=0;i<=4;i++){
      const v=peak*i/4;
      body+=txt(59,y(v)+4,fmt(v,3),11,muted,"end")+line(66,y(v),w-22,y(v));
    }
    t.order.forEach((pos,i)=>{
      const a=x(pos);
      nodes.set(-i-1,[a,y(0)]);
      if(!gene){
        body+=`<g transform="translate(${a} 352) rotate(67)">${title(t.leaves[i])}${txt(0,4,labels(t.leaves[i],21))}</g>`;
      }else{
        for(const [key,yy] of [["initial",348],["module",373]]){
          body+=`<g>${title(t.leaves[i]+" · "+t[key][i])}${rect(a-step/2,yy,step+.02,20,swatch(t[key][i]),0)}</g>`;
        }
      }
    });
    t.merges.forEach(([l,r,h],i)=>{
      const a=nodes.get(l),b=nodes.get(r),c=pos(y(h));
      path+="M"+pos(a[0])+" "+pos(a[1])+"V"+c+"H"+pos(b[0])+"V"+pos(b[1]);
      nodes.set(i+1,[(a[0]+b[0])/2,c]);
    });
    body+=`<path d="${path}" fill="none" stroke="#264538" stroke-width="${gene&&n>500?.45:1.1}"/>`;
    if(gene){
      body+=txt(62,362,L("初始","Initial"),12,muted,"end")+txt(62,387,L("合并","Merged"),12,muted,"end");
      body+=txt(72,422,L("叶序与 membership.tsv 的 order 一致。灰色为未分配基因。","Leaf order matches membership.tsv. Grey denotes unassigned genes."),12,muted);
    }
    return svg(w,height,(gene?L("基因聚类与模块合并","Gene clustering and module merging"):L("样本聚类","Sample clustering"))+"   ·   n = "+n,
      gene?L("有符号 TOM 相异度，平均连接。分支高度取自原始聚类。","Signed TOM dissimilarity. Average linkage using original merge heights."):
            L("欧氏距离，平均连接。分支高度取自原始聚类。","Euclidean distance. Average linkage using original merge heights."),body);
  }
  function genes(f,selection,rows){
    const a=f.associations[selection.i],cut=f.meta.settings.hub,w=726,h=466;
    const filtered=rows.filter(r=>r.module===a.module);
    const limits=values=>{
      if(!selection.zoom)return [-1,1];
      const lo=Math.min(...values),hi=Math.max(...values),pad=Math.max(.005,(hi-lo)*.1);
      return [Math.max(-1,lo-pad),Math.min(1,hi+pad)];
    };
    const [xmin,xmax]=limits(filtered.map(r=>+r.MM)),[ymin,ymax]=limits(filtered.map(r=>+r.GS));
    const x=v=>78+(v-xmin)*596/(xmax-xmin),y=v=>392-(v-ymin)*290/(ymax-ymin);
    let g="";
    for(let i=0;i<5;i++){
      const t=ymin+(ymax-ymin)*i/4,v=xmin+(xmax-xmin)*i/4;
      g+=line(78,y(t),674,y(t))+txt(64,y(t)+4,fmt(t,4),11,muted,"end");
      g+=line(x(v),102,x(v),392)+txt(x(v),415,fmt(v,4),11,muted,"middle");
    }
    for(const v of [-cut,cut]){
      const part=(v>=xmin&&v<=xmax?"M"+x(v)+" 102V392":"")+(v>=ymin&&v<=ymax?"M78 "+y(v)+"H674":"");
      if(part)g+=`<path d="${part}" stroke="${hot}" fill="none" stroke-dasharray="4 4" opacity=".72"/>`;
    }
    for(const r of filtered){
      const info=r.gene_id+" · MM "+fmt(r.MM,4)+" · GS "+fmt(r.GS,4);
      g+=`<circle cx="${pos(x(+r.MM))}" cy="${pos(y(+r.GS))}" r="${filtered.length>500?2.8:4.2}" fill="${+r.candidate?hot:accent}" opacity=".66" stroke="#fff" stroke-width=".55" data-fit-gene="${esc(r.gene_id)}" aria-label="${esc(info)}">${title(info)}</circle>`;
    }
    const selected=filtered.find(r=>r.gene_id===selection.gene);
    if(selected){
      const xx=x(+selected.MM),yy=y(+selected.GS),right=xx>455;
      g+=`<circle cx="${xx}" cy="${yy}" r="7" stroke="${ink}" stroke-width="2" fill="none"/>`;
      g+=txt(xx+(right?-10:10),yy-8,labels(selected.gene_id,24),13,ink,right?"end":"start",700);
    }
    g+=txt(375,444,L("模块成员度 MM","Module membership (MM)"),13,muted,"middle");
    g+=txt(24,82,"GS · "+labels(a.trait,33),13,accent,"start",600)+txt(686,82,"|MM| > "+cut+"   &   |GS| > "+cut,12,hot,"end");
    return svg(w,h,L("模块内候选","Module candidates")+"   ·   "+clip(a.module,20)+"  (n = "+filtered.length+")",
      (selection.zoom?L("坐标按本模块范围展开。","Axes scaled to this module. "):"")+L("红点同时超过两条阈值，用于探索性筛选。","Red points pass both exploratory cutoffs."),g);
  }
  const make=(fit,s,rows)=>s.chart==="matrix"?matrix(fit,s):s.chart==="power"?powers(fit,s):
    s.chart==="scatter"?scatter(fit,s):s.chart==="mm"?genes(fit,s,rows):tree(fit,s);
  return {make,rule,prob,fmt,corr,vector:{svg,txt,line,rect,clip,pos}};
})();
