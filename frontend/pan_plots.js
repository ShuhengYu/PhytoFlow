/* The visible SVG is also the downloadable figure. All coordinates use reported values. */
"use strict";
window.PanPlots=(()=>{
  const L=(zh,en)=>state.lang==="zh"?zh:en;
  const safe=s=>String(s).replaceAll("&","&amp;").replaceAll("<","&lt;").replaceAll(">","&gt;").replaceAll('"',"&quot;").replaceAll("'","&apos;");
  const short=(s,n)=>Array.from(String(s)).length>n?Array.from(String(s)).slice(0,n-1).join("")+"…":String(s);
  // Shared species prefixes are common. Keep accession suffixes and disambiguate collisions.
  function materialLabels(names,n){
    const labels=names.map(v=>{
      const s=Array.from(String(v));
      return s.length<=n?s.join(""):"…"+s.slice(1-n).join("");
    });
    if(new Set(labels).size===names.length)return labels;
    return names.map((v,i)=>(i+1)+" · "+short(v,n-6));
  }
  const fmt=(n,p=4)=>n==null?"NA":n===0?"0":Number(n.toPrecision(p)).toString();
  const colors=["#08796d","#c67133","#5266aa","#985383"],ink="#183833",muted="#506b67";
  const label=c=>({core:L("核心","Core"),soft:L("软核心","Soft core"),shared:L("可变 · 共享","Shared"),private:L("特有","Private")}[c]||c);
  const text=(x,y,s,size=13,align="start",fill=ink,extra="")=>`<text x="${x}" y="${y}" text-anchor="${align}" font-size="${size}" fill="${fill}" ${extra}>${safe(s)}</text>`;
  const line=(x,y,a,b,c="#dce6e3",w=1,extra="")=>`<path d="M${x} ${y}L${a} ${b}" stroke="${c}" stroke-width="${w}" fill="none" ${extra}/>`;
  const rect=(x,y,w,h,c)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="2" fill="${c}"/>`;
  const point=(x,y,r,c)=>`<circle cx="${x}" cy="${y}" r="${r}" fill="${c}" stroke="white" stroke-width=".85"/>`;
  const tip=(s,body,focus=false)=>`<g${focus?' tabindex="0" role="img" aria-label="'+safe(s)+'"':""}><title>${safe(s)}</title>${body}</g>`;
  function svg(w,h,title,subtitle,body){
    return `<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-label="${safe(title)}" viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" font-family="Arial, 'Microsoft YaHei', sans-serif">
      ${rect(0,0,w,h,"#fff")}${rect(24,22,5,34,colors[0])}${text(43,35,title,19,"start",ink,'font-weight="700"')}
      ${text(43,56,subtitle,12,"start",muted)}${body}</svg>`;
  }
  function bounds(values,zero=false){
    let lo=Math.min(...values),hi=Math.max(...values);
    if(zero)lo=Math.min(lo,0);
    const pad=(hi-lo||Math.abs(hi)||1)*.07;
    return [zero&&lo===0?0:lo-pad,hi+pad];
  }
  const scale=([a,b],l,r)=>v=>l+(v-a)/(b-a)*(r-l);
  function axes(xb,yb,xname,yname,integerX=false){
    const x=scale(xb,100,790),y=scale(yb,399,100);
    let b=text(445,458,xname,14,"middle")+text(28,246,yname,14,"middle",ink,'transform="rotate(-90 28 246)"');
    for(let i=0;i<=5;i++){
      const v=yb[0]+(yb[1]-yb[0])*i/5;
      b+=line(100,y(v),790,y(v))+text(90,y(v)+4,fmt(v,5),12,"end",muted);
    }
    const nx=integerX?Math.min(5,xb[1]-xb[0]):5;
    for(let i=0;i<=nx;i++){
      const raw=xb[0]+(xb[1]-xb[0])*i/nx,u=integerX?Math.round(raw):raw;
      b+=line(x(u),399,x(u),404,muted)+text(x(u),421,fmt(u,4),12,"middle",muted);
    }
    b+=line(100,100,100,399,muted)+line(100,399,790,399,muted);
    return {x,y,b};
  }
  function heaps(res,target){
    const pan=target==="pan",rows=pan?res.curve:res.curve.slice(1);
    const names=[L("精确期望","Exact"),L("精确拟合","Exact fit"),L("排列均值","Order mean"),L("排列拟合","Order fit")];
    const keys=["exact_"+target,"exact_"+target+"_fit","permutation_"+target,"permutation_"+target+"_fit"];
    const {x,y,b}=axes([rows[0].n,rows.at(-1).n],bounds(rows.flatMap(r=>keys.map(k=>r[k])).filter(v=>v!=null),!pan),
      L("内群材料数 n","Ingroup materials n"),pan?L("同源群总数","Cumulative groups"):L("新增同源群","New groups"),true);
    let body=b,series=[["x","y","group"]];
    keys.forEach((k,i)=>{
      const valid=rows.filter(r=>r[k]!=null);
      if(!valid.length)return;
      const c=colors[i],dash=i%2?'stroke-dasharray="7 4"':"";
      body+=line(106+172*i,79,131+172*i,79,c,2.7,dash)+text(137+172*i,83,names[i],12);
      body+=`<path fill="none" stroke="${c}" stroke-width="2.4" ${dash} d="M${valid.map(r=>[x(r.n),y(r[k])].join(",")).join("L")}"/>`;
      valid.forEach(r=>{
        series.push([r.n,r[k],names[i]]);
        if(i%2===0)body+=tip(names[i]+" · n="+r.n+" · "+fmt(r[k],8),point(x(r.n),y(r[k]),rows.length>50?2:3.5,c));
      });
    });
    const title=pan?L("累计同源群 · Heaps 拟合","Cumulative groups · Heaps fit"):L("新增同源群 · 幂律衰减","New groups · Power-law decay");
    return {svg:svg(840,480,title,pan?"N(n) = κ n^γ  ·  n ≥ 1":"ΔN(n) = κd n^−α  ·  n ≥ 2",body),
      studio:["line_area",series,{title,xlabel:"n",ylabel:pan?"N(n)":"ΔN(n)",area_fill:false,markers:false}]};
  }
  function scores(s,mode){
    const pca=mode==="pca",ord=pca?"PCA":"PCoA",delta=pca?1:3,ev=s[mode];
    const rows=s.ordination.map(r=>[r[0],r[delta],r[delta+1]]);
    if(!rows.length||rows.some(r=>r[1]==null||r[2]==null))throw Error(L("少于两条正特征轴，无法绘制二维排序。可在 ZIP 核查可用轴和特征值。","Fewer than two positive axes. Check eigenvalues and available scores in the ZIP."));
    const axis=i=>(pca?"PC":"PCo")+(i+1)+" ("+fmt(ev[i].fraction*100)+"%)";
    const {x,y,b}=axes(bounds(rows.map(r=>r[1])),bounds(rows.map(r=>r[2])),axis(0),axis(1));
    let body=b;
    if(x(0)>=100&&x(0)<=790)body+=line(x(0),100,x(0),399,"#99b2aa",1,'stroke-dasharray="5 4"');
    if(y(0)>=100&&y(0)<=399)body+=line(100,y(0),790,y(0),"#99b2aa",1,'stroke-dasharray="5 4"');
    const labels=materialLabels(rows.map(r=>r[0]),16);
    for(const [i,[name,u,v]] of rows.entries()){
      const left=x(u)>658;
      body+=tip(name+" · "+fmt(u,7)+" / "+fmt(v,7),point(x(u),y(v),5,colors[0])+
        (rows.length<=12?text(x(u)+(left?-9:9),y(v)-7,labels[i],12,left?"end":"start"):""),true);
    }
    const title=ord+" · "+(pca?L("中心化矩阵","Centered matrix"):distName(s.distance));
    return {svg:svg(840,480,title,rows.length+L(" 份材料 · 百分比按正特征值总和计算"," materials · positive inertia"),body),
      studio:[pca?"pca_score":"pcoa_plot",[["sample","axis1","axis2"],...rows],{scores_only:true,scale:false,ellipse:false,
        show_labels:rows.length<=12,title,xlabel:axis(0),ylabel:axis(1)}]};
  }
  const distName=d=>d==="jaccard"?"Jaccard":"Bray–Curtis";
  function topology(s,heat){
    const {order,merges,method}=s.tree,n=order.length,H=heat?Math.max(14,Math.min(43,500/n)):23;
    const left=heat?Math.min(330,175+H*n*.2):554;
    const w=heat?Math.max(790,left+n*H+220):905;
    const h=heat?Math.max(270,214+n*H):160+n*H;
    const yy=i=>99+H*(i+.5),xx=i=>left+H*(i+.5);
    const nodes=s.names.map((name,i)=>({x:left-12,y:yy(order.indexOf(i)),depth:0,name}));
    for(const [a,b] of merges){
      const l=nodes[a],r=nodes[b];
      nodes.push({depth:Math.max(l.depth,r.depth)+1,y:(l.y+r.y)/2});
    }
    const ceiling=Math.max(...s.matrix.map(r=>Math.max(...r)))||1;
    const distanceColor=v=>{
      const u=Math.round(100*v/ceiling)/100;
      return "rgb("+[236-211*u,246-147*u,242-146*u].map(Math.round).join(",")+")";
    };
    const height=nodes.at(-1).depth;
    let body="";
    merges.forEach(([a,b,l,r],i)=>{
      const p=nodes[n+i];
      p.x=left-12-p.depth/height*(left-45);
      body+=line(p.x,nodes[a].y,p.x,nodes[b].y,"#688c85",1.4);
      [a,b].forEach((id,j)=>{
        const v=j?r:l,q=nodes[id];
        body+=tip(L("枝长 ","Branch length ")+fmt(v,7),line(p.x,q.y,q.x,q.y,v<0?colors[1]:"#648b83",1.6));
      });
    });
    const ordered=order.map(i=>s.names[i]);
    const labels=materialLabels(s.names,heat?17:40),columns=materialLabels(s.names,13);
    const matrix=[["material",...ordered]];
    order.forEach((id,i)=>{
      const y=yy(i);
      if(heat){
        matrix.push([s.names[id],...order.map(j=>s.matrix[id][j])]);
        body+=tip(s.names[id],text(xx(i)+4,110+n*H,columns[id],11,"end",muted,`transform="rotate(-55 ${xx(i)+4} ${110+n*H})"`));
        order.forEach((j,pos)=>{
          const v=s.matrix[id][j];
          const cell=rect(left+pos*H,99+i*H,H-.65,H-.65,distanceColor(v))+(H>=39?text(xx(pos),y+4,v.toFixed(2),11,"middle",v/ceiling>.65?"#fff":ink):"");
          body+=tip((n>100?labels[id]+" × "+labels[j]:s.names[id]+" × "+s.names[j])+" · "+fmt(v,7),cell);
        });
      }
      body+=tip(s.names[id],text(left+(heat?H*n+9:1),y+4,labels[id],heat?11:13));
    });
    if(heat){
      for(let i=0;i<20;i++)body+=rect(w-250+i*8,33,8,12,distanceColor(ceiling*i/19));
      body+=text(w-258,44,"0",12,"end")+text(w-82,44,fmt(ceiling,4),12);
    }
    const title=distName(s.distance)+" · "+method.toUpperCase()+" · "+(heat?L("距离","Distance"):L("基因内容树","Content tree"));
    return {svg:svg(w,h,title,L("等阶显示拓扑，枝长见 Newick。橘色为负枝长。","Rank topology · lengths in Newick · negative branches in orange"),body),
      wide:n>32,studio:["cluster_heatmap",matrix,{title:distName(s.distance)+" · "+method.toUpperCase()+" order",
        preset:"distance",cluster_rows:false,cluster_cols:false,show_numbers:n<10}]};
  }
  function upset(s){
    const cols=s.sets.top,n=s.names.length,dx=Math.max(32,Math.min(72,640/cols.length));
    const dy=n>60?15:20,w=Math.max(830,212+dx*cols.length),h=364+n*dy;
    const top=Math.max(...cols.map(x=>x[1])),y=j=>312+j*dy;
    let body=line(174,267,w-25,267,muted);
    const labels=materialLabels(s.names,18);
    s.names.forEach((name,j)=>{
      const marks=n>30||cols.length>32;
      body+=tip(name,text(157,y(j)+4,labels[j],12,"end"))+line(168,y(j),w-24,y(j),"#e4edeb",.7);
      if(!marks)for(let i=0;i<cols.length;i++)body+=point(177+(i+.5)*dx,y(j),3,"#d6e1df");
    });
    cols.forEach(([rank,count,degree,mask],i)=>{
      const x=177+(i+.5)*dx,q=165*count/top,active=Array.from(mask,Number).map((v,j)=>v?j:null).filter(j=>j!=null);
      let g=rect(x-dx*.31,267-q,dx*.62,q,colors[0])+text(x,258-q,count,dx<40?9:11,"middle")+
        text(x,286,"#"+rank,10,"middle",muted)+line(x,y(active[0]),x,y(active.at(-1)),ink,1.5);
      for(const j of active)g+=point(x,y(j),4.5,ink);
      body+=tip("#"+rank+" · "+count+" / "+degree+" · "+active.map(j=>s.names[j]).join(", "),g,true);
    });
    const title=L("互斥交集","Exclusive intersections")+" · "+cols.length+" / "+s.sets.patterns;
    return {svg:svg(w,h,title,L("条高表示同源群数，实点为检出材料。","Bar height counts groups. Dots indicate detected materials."),body),
      wide:w>1140||n>32,studio:["upset_plot",[["groups",...s.names],...cols.map(r=>[r[1],...Array.from(r[3],Number)])],
        {title:L("所选组合中的交集","Supplied exclusive patterns")+" · "+cols.length+" / "+s.sets.patterns,
          patterns:true,max_intersections:Math.max(5,Math.min(30,cols.length))}]};
  }
  function features(r,field){
    const rows=r.summary.filter(v=>v.feature===field&&v.observed);
    if(!rows.length)throw Error(L("所选特征在可用群中均缺测。","No measured values for the selected feature."));
    const limits=bounds(rows.flatMap(r=>[r.minimum,r.maximum]));
    const y=scale(limits,366,87);
    let body="";
    for(let i=0;i<6;i++){
      const v=limits[0]+i*(limits[1]-limits[0])/5;
      body+=line(93,y(v),798,y(v))+text(83,y(v)+4,fmt(v),12,"end");
    }
    const data=[["x","y"]];
    rows.forEach((r,i)=>{
      const x=100+(i+.5)*690/rows.length,c=colors[i];
      const g=line(x,y(r.minimum),x,y(r.maximum),c,1.4)+line(x-13,y(r.minimum),x+13,y(r.minimum),c,1.4)+
        line(x-13,y(r.maximum),x+13,y(r.maximum),c,1.4)+rect(x-35,y(r.q3),70,y(r.q1)-y(r.q3),c)+
        line(x-35,y(r.median),x+35,y(r.median),ink,3)+text(x,399,label(r.stratum),13,"middle")+text(x,418,"n = "+r.observed,12,"middle",muted);
      body+=tip([r.minimum,r.q1,r.median,r.q3,r.maximum].map(v=>fmt(v,6)).join(" / "),g,true);
      data.push([label(r.stratum),r.median]);
    });
    const title=short(field,56);
    return {svg:svg(840,450,title,L("中位数与四分位区间 · 须线为最小及最大观测值","Medians and quartiles · whiskers span the observed range"),body),
      studio:["grouped_bar",data,{title:title+" · Median",ylabel:title+" · Median",error_type:"none"}]};
  }
  function enriched(r,key){
    const rows=r.hits.filter(h=>h.database+" / "+h.stratum===key);
    if(!rows.length)throw Error(L("这一层没有可展示的命中。请查看背景和检验计数。","No hits for this comparison. Review the background and test counts."));
    const maximum=Math.max(...rows.map(r=>r.count/r.bg_count)),x=scale([0,maximum],345,775);
    const title=rows[0].database+" · "+label(rows[0].stratum);
    let body="";
    const data=[["term","ratio","count","padj","ontology"]];
    const h=138+rows.length*29;
    rows.forEach((r,i)=>{
      const y=93+29*i,v=r.count/r.bg_count,c=r.padj<.05?colors[0]:muted;
      body+=tip(r.term_id+" · "+r.term_name+" · k="+r.count+" · BH="+fmt(r.padj,6),
        text(28,y+4,short(r.term_id+" · "+r.term_name,40),11)+line(345,y,x(v),y,"#a7cac3",2)+point(x(v),y,6,c),true);
      data.push([r.term_id+" · "+short(r.term_name,46),v,r.count,r.padj,r.ontology]);
    });
    body+=line(345,h-37,775,h-37,muted)+text(345,h-18,"0",12,"middle")+text(775,h-18,fmt(maximum),12,"middle");
    return {svg:svg(840,h,title,L("横轴为命中数 / 背景条目数 · 绿点 BH < 0.05 · 按调整后 P 值排序","Hit fraction k/K · green if BH < 0.05 · ordered by adjusted P"),body),
      studio:["enrich_bubble",data,{title}]};
  }
  return {heaps,scores,topology,upset,features,enriched,label,fmt,distName};
})();
