/* The exported vector is the same chart that is shown on the local canvas. */
window.ResearchPlots = (() => {
  const en = () => state.lang === "en";
  const L = (zh, english) => en() ? english : zh;
  const ink="#1e3f38", muted="#537169", green="#127762", blue="#4175ab", orange="#cc673d";
  const palette=[green,blue,orange,"#9068a2","#b38729","#41868e","#ad5470","#5a8044"];
  const clip=(s,n=15)=>Array.from(String(s)).length>n ? Array.from(String(s)).slice(0,n-1).join("")+"…" : s;
  const fmt=n=>Number(n).toLocaleString("en-US",{maximumFractionDigits:2});
  const label=(x,y,s,anchor="start",color=ink,size=12,bold=400)=>
    `<text x="${x}" y="${y}" font-size="${size}" text-anchor="${anchor}" fill="${color}" font-weight="${bold}">${esc(s)}</text>`;
  const line=(x,y,X,Y,c="#dde7e2",w=1)=>`<line x1="${x}" y1="${y}" x2="${X}" y2="${Y}" stroke="${c}" stroke-width="${w}"/>`;
  const rect=(x,y,w,h,fill,r=3)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" fill="${fill}" rx="${r}"/>`;
  const dot=(x,y,r,c)=>`<circle cx="${x}" cy="${y}" r="${r}" fill="${c}"/>`;
  const tip=(s,body)=>`<g><title>${esc(s)}</title>${body}</g>`;
  const svg=(title,note,height,body,width=720)=>`<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-label="${esc(title)}" viewBox="0 0 ${width} ${height}" width="${width}" height="${height}" font-family="Arial, Microsoft YaHei, sans-serif">
  <title>${esc(title)}</title><desc>${esc(note)}</desc>${rect(0,0,width,height,"#fff",0)}
  ${label(26,34,title,"start",ink,18,700)}${label(26,56,note,"start",muted)}${body}</svg>`;

  function shortName(name,n){
    const ch=Array.from(name);
    return ch.length<=n?name:ch.slice(0,Math.ceil((n-1)*.44)).join("")+"…"+ch.slice(-Math.floor((n-1)*.56)).join("");
  }
  function lines(rows, assembly) {
    const count=rows[0][1].length, max=Math.max(1,...rows.flatMap(r=>r[1]));
    const x=i=>94+(i/(count-1))*578, y=v=>273-v/max*177;
    let body="";
    for(let i=0;i<=4;i++){
      const v=i*max/4;
      body+=line(94,y(v),672,y(v))+label(84,y(v)+4,fmt(v),"end",muted,11);
    }
    for(let i=0;i<count;i++)if(i===0||i===count-1||((i+1)%Math.ceil(count/5)===0&&i<count-1.5&&i>0))
      body+=label(x(i),294,i+1,"middle",muted);
    rows.forEach(([name,values],k)=>{
      const col=palette[k%palette.length];
      const points=values.map((v,i)=>x(i)+","+y(v)).join(" ");
      body+=tip(name,`<polyline fill="none" stroke="${col}" stroke-width="2.3" points="${points}"/>`);
      values.forEach((v,i)=>{
        body+=tip(name+" · "+(i+1)+"  /  "+fmt(v),dot(x(i),y(v),i===49&&assembly?4:count>30?1.5:4,col));
      });
      const lx=42+(k%2)*340,ly=340+Math.floor(k/2)*23;
      const txt=assembly?shortName(name,/[^\x00-\x7f]/.test(name)?21:35):name;
      body+=tip(name,dot(lx,ly-4,5,col)+label(lx+11,ly,txt));
    });
    if(assembly) body+=`<path d="M${x(49)} 88 V273" stroke="#596e68" stroke-dasharray="4 4"/>`+label(x(49),82,"N50","middle",muted);
    body+=label(382,317,assembly?L("累计长度占比 (%)","Cumulative span (%)"):L("抽取材料数","Materials sampled"),"middle",muted);
    return svg(assembly?L("组装连续性","Assembly continuity"):L("泛基因组与核心集","Pan and core sets"),
      assembly?L("Nx 长度 (bp)  ·  最多展示前 8 份组装","Nx in bp  ·  first 8 assemblies"):
        L("完整内群记录的同源群数期望值  ·  等概率无放回抽样","Expected group counts  ·  complete rows, sampling without replacement"),
      340+Math.ceil(rows.length/2)*23,body);
  }

  function bars(rows,family) {
    const slice=rows.slice(0,24), max=Math.max(1,...slice.map(r=>family?r[2]:Math.max(r[5],r[6])));
    let content=family?label(155,82,L("成员数","Members"),"start",muted)+label(540,82,L("长度中位数 (aa)","Median (aa)"),"start",muted):
      label(352,82,L("下调","Down"),"end",blue)+label(383,82,L("上调","Up"),"start",orange)+line(368,88,368,90+rows.length*31);
    slice.forEach((r,i)=>{
      const y=101+31*i, col=r[1]==="outgroup"?orange:green;
      let mark=label(26,y+5,clip(r[0],12));
      if(family){
        const w=309*r[2]/max;
        mark+=rect(154,y-8,w,16,col)+label(161+w,y+5,r[2])+label(550,y+5,r[4]??"—","start",muted);
      }else if(!r[4]){
        mark+=label(395,y+4,L("未检验","Untested"),"start",muted);
      }else{
        const a=180*r[6]/max,b=180*r[5]/max;
        mark+=rect(367-a,y-8,a,16,blue)+rect(369,y-8,b,16,orange)+label(360-a,y+4,r[6],"end")+label(377+b,y+4,r[5]);
      }
      content+=tip(r.join(" · "),mark);
    });
    return svg(family?L("家族成员分布","Family membership"):L("各处理相对共同对照","Treatments vs shared control"),
      family?L("绿色为内群，橙色为外类群  ·  最多展示 24 个物种","Green ingroup, orange outgroup  ·  first 24 species"):
        L("按全局 BH 和效应阈值统计  ·  鼠标悬停查看各组样本数","Global BH and effect cutoffs  ·  hover for sample sizes"),
      117+31*slice.length,content);
  }

  function materialName(s,binary){
    return binary?s.replace(/^Brassica_oleracea_(SAMN\d+)$/,"$1"):s;
  }
  function heatmap(p,mode,rna){
    const cols=rna?p.groups:p.materials;
    const width=Math.max(720,196+cols.length*38);
    const step=Math.min(88,(width-192)/cols.length), x=i=>154+i*step;
    const groups={core:"核心",soft:"软核心",shared:"其他共有",private:"特有",absent:"内群全零",uncertain:"待核查"};
    let rows=p.heat;
    if(!rna&&mode.filter)rows=rows.filter(r=>r[1]===mode.filter);
    if(!rna&&rows.length>24){
      // Interleave classes so a long core block cannot hide every rare class.
      const byClass=Object.keys(p.classes).map(k=>rows.filter(r=>r[1]===k));
      rows=[];
      for(let i=0;i<24&&rows.length<24;i++)
        for(const bucket of byClass)if(bucket[i]&&rows.length<24)rows.push(bucket[i]);
    }
    const paint=v=>v===null?"#d4d7df":!v?"#edf2ef":mode.pav?green:v===1?"#92d4bc":v===2?"#36a68a":"#095c51";
    let body="";
    cols.forEach((s,i)=>{
      const a=x(i)+step/2;
      body+=tip(s,`<g transform="translate(${a} 158) rotate(-48)">${label(0,0,shortName(materialName(s,p.binary),p.binary?15:10),"start",!rna&&i>=p.n?orange:muted,12)}</g>`);
    });
    rows.forEach((r,j)=>{
      const by=170+j*23;
      body+=tip(r[0],label(143,by+14,shortName(r[0],/[^\x00-\x7f]/.test(r[0])?10:17),"end",ink,12));
      (rna?r[1]:r[2]).forEach((v,i)=>{
        let fill=paint(v), mark=v===null?"?":mode.pav?Number(v>0):v;
        if(rna){
          const a=Math.min(1,Math.abs(v)/3);
          fill=`hsl(${v<0?209:16},55%,${96-54*a}%)`;
          mark=r[2][i]?"●":"";
        }
        const txt=rna?Math.abs(v)>=2:((mode.pav&&v>0)||v>=2);
        const content=tip([r[0],cols[i],v??"NA",rna?"log2FC":(en()?r[1]:groups[r[1]])].join(" · "),
          rect(x(i),by,step-2,21,fill,2)+label(x(i)+step/2-1,by+14,String(mark).length>5?"…":mark,"middle",txt?"white":ink,11));
        body+=p.family?`<g data-pf-cell="${j}:${i}">${content}</g>`:content;
      });
    });
    if(!rows.length) body+=label(26,202,L("没有符合条件的记录","No eligible records"));
    if(p.family)return svg((p.name?shortName(p.name,14)+"   ·   ":"")+(mode.pav?L("家族存在与缺失","Family presence"):L("家族总拷贝数","Family copy number"))+(p.page?"   ·   "+p.page:""),
      L("灰色问号为未知，橙色列名为外类群。家族分类仅用内群。","Grey ? = unknown. Orange labels = outgroups (excluded from classification)."),
      205+Math.max(1,rows.length)*23,body,width);
    return svg(rna?L("表达响应","Expression response"):mode.pav?L("存在与缺失","Presence / absence"):L("拷贝数","Copy number"),
      rna?L("蓝色下调，橙色上调，圆点标记通过全局筛选的结果  ·  前 16 个已检验基因","Blue down, orange up, dots pass both cutoffs  ·  first 16 tested genes"):
        L("橙色列名为外类群，灰色问号为缺测  ·  预览最多 24 行 × 24 列","Orange labels denote outgroups, grey ? missing  ·  preview up to 24 × 24"),
      205+Math.max(1,rows.length)*23,body,width);
  }

  function materialSummary(rows,binary){
    const max=Math.max(1,...rows.map(r=>r[4]));
    let body=label(158,82,binary?L("检出位点数","Positive loci"):L("拷贝总数","Total copies"),"start",muted)+label(566,82,"PAV","middle",muted)+label(645,82,L("缺测","Missing"),"middle",muted);
    const shown=rows.slice(0,24);
    shown.forEach(([s,role,detected,missing,,presence,total],i)=>{
      const n=binary?detected:total;
      const y=105+28*i, color=role==="ingroup"?green:orange;
      const w=n==="NA"?0:300*n/max;
      body+=tip(s,label(26,y,shortName(materialName(s,binary),15),"start",color)+rect(158,y-12,w,15,color)+label(166+w,y,n)+label(566,y,presence,"middle")+label(645,y,missing,"middle"));
    });
    return svg(L("所选同源群的材料分布","Selected groups by material"),L("橙色为外类群  ·  此处最多展示 24 份，详见 materials.tsv","Orange indicates outgroups  ·  first 24 materials, see materials.tsv"),115+28*shown.length,body);
  }

  function spectrum(p){
    const counts=p.occupancy, n=counts.length, hi=Math.max(1,...counts);
    const decades=Math.max(1,Math.ceil(Math.log10(hi)));
    const ymax=Math.log10(10**decades+1), w=598/n;
    const X=i=>85+(i+.5)*w, Y=v=>288-188*Math.log10(v+1)/ymax;
    let body="";
    const ticks=decades===1?[0,1,2,5,10]:[0,...Array.from({length:decades},(_,i)=>10**(i+1))];
    for(const v of ticks){
      body+=line(85,Y(v),683,Y(v))+label(75,Y(v)+4,fmt(v),"end",muted);
    }
    const threshold=Math.max(1,Math.round(n/8));
    counts.forEach((count,i)=>{
      const color=i===n-1?green:i===0?orange:(i+1)/n>=p.soft?blue:"#86afa7";
      const width=Math.min(46,w*.88);
      body+=tip((i+1)+" / "+n+" · "+fmt(count),
        rect(X(i)-width/2,Y(count),width,288-Y(count),color,0));
      if(!i||i===n-1||((i+1)%threshold===0&&n-1-i>threshold*.6&&i>threshold*.6))
        body+=label(X(i),310,i+1,"middle",muted);
    });
    body+=label(83,84,L("位点数","Groups"),"start",ink,13,600);
    [[orange,L("特有","Private")],["#86afa7",L("其他共享","Shared")],[blue,L("软核心","Soft core")+" ≥ "+fmt(p.soft*100)+"%"]].forEach(([c,name],i)=>{
      const x=177+i*102;
      body+=rect(x,73,11,11,c,2)+label(x+16,84,name,"start",ink,12);
    });
    body+=label(384,339,L("存在该位点的内群材料数","Ingroup materials with a positive call"),"middle",ink);
    body+=label(681,84,L("核心","Core")+"  "+fmt(counts.at(-1)),"end",green,13,700);
    return svg(L("泛基因组出现频谱","Pan-genome frequency spectrum"),
      L("完整且非零的位点","Complete, present groups")+" · "+fmt(counts.reduce((a,b)=>a+b,0))+"    /    "+
      L("纵轴","Vertical scale")+" log₁₀(count + 1)    /    "+
      L("不计外类群与缺失记录","Outgroups and incomplete rows excluded"),364,body);
  }

  function graph(p){
    const mods=Array.from(new Set(p.nodes.map(r=>r[2]))).sort();
    const list=p.nodes.slice().sort((a,b)=>mods.indexOf(a[2])-mods.indexOf(b[2]));
    const knownColors=new Map([["blue","#407ebc"],["brown","#a9633a"],["turquoise","#0a978d"],["grey","#90979d"],["yellow","#c59702"],["red","#c54a56"],["green","#378046"]]);
    const moduleColor=mod=>knownColors.get(mod.toLowerCase())||palette[mods.indexOf(mod)%palette.length];
    const position=new Map(list.map((r,i)=>{
      const theta=i*2*Math.PI/list.length-Math.PI/2;
      return [r[0],[360+219*Math.cos(theta),315+202*Math.sin(theta)]];
    }));
    let body="";
    for(const [a,b,w] of p.edges){
      body+=tip(a+" ↔ "+b+" · "+w,line(...position.get(a),...position.get(b),"#bccfc8",0.7+w*2.7));
    }
    list.forEach(([name,,mod,gs,mm,,,candidate,degree],i)=>{
      const [x,y]=position.get(name), side=x>360?1:-1;
      const c=moduleColor(mod), rad=5+Math.min(Math.sqrt(degree)*2,9);
      let mark=candidate?dot(x,y,rad+3,ink)+dot(x,y,rad+1.5,"white"):"";
      mark+=dot(x,y,rad,c);
      if(list.length<=20||degree>0&&i%2===0){
        mark+=label(x+side*(rad+6),y+4,clip(name,13),side>0?"start":"end",ink,11,candidate?700:400);
      }
      body+=tip([name,mod,"GS "+(gs??"NA"),"MM "+(mm??"NA"),"degree "+degree].join(" · "),mark);
    });
    mods.slice(0,12).forEach((m,i)=>{
      const x=40+170*(i%4),y=560+23*Math.floor(i/4);
      body+=dot(x,y-4,5,moduleColor(m))+label(x+12,y,clip(m,15));
    });
    return svg(L("模块共表达网络","Module co-expression network"),
      L("外环标记候选，点大小按度数  ·  最多 44 个节点和 180 条边，完整网络见 CSV","Rings mark candidates, size shows degree  ·  ≤44 nodes and 180 edges, full graph in CSV"),
      568+Math.ceil(Math.min(12,mods.length)/4)*23,body);
  }

  return (kind,p,mode)=>{
    if(kind==="panfamily"){
      const i=20*(mode.row||0),j=20*(mode.col||0);
      const focus=p.loci[mode.focus], all=focus||p.heat;
      const a=all.slice(i,i+20), headers=p.materials.slice(j,j+20);
      const page=all.length<=20&&p.materials.length<=20?"":(i+1)+"–"+(i+a.length)+" / "+all.length+"   ×   "+(j+1)+"–"+(j+headers.length)+" / "+p.materials.length;
      if(focus)a.unshift(p.heat[mode.focus]);
      const heat=a.map((r,pos)=>[(focus&&!pos?"Σ  ":"")+r[0],r[1],r[mode.pav&&r[3]?3:2].slice(j,j+20)]);
      return heatmap({heat,n:p.n-j,materials:headers,family:true,page,name:focus?p.heat[mode.focus][0]:""},mode,false);
    }
    if(kind==="assembly")return lines(p.curves.slice(0,8),true);
    if(kind==="family")return bars(p.species,true);
    if(kind==="network")return graph(p);
    if(kind==="rna")return mode.chart==="heat"?heatmap(p,mode,true):bars(p.lines,false);
    if(mode.chart==="set")return materialSummary(p.totals,p.binary);
    if(mode.chart==="spectrum")return spectrum(p);
    if(mode.chart==="curve")return lines([["Pan",p.curve.map(v=>v[1])],["Core",p.curve.map(v=>v[2])]],false);
    return heatmap(p,mode,false);
  };
})();
