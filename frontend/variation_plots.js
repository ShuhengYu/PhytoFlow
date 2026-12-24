"use strict";
// Every plot is a complete SVG. Export serializes this same node including the current theme.
window.VariationPlots=(()=>{
  const {tr:L,num}=ComparativeUI;
  const width=960;
  function shorten(x,n=22){
    let units=0,s="";
    for(const ch of String(x)){units+=ch.codePointAt(0)>255?1.7:1;if(units>n)return s+"…";s+=ch;}
    return s;
  }
  const reg=k=>({
    body:L("基因体","Gene body"),promoter:L("启动子","Promoter"),exon:L("外显子","Exon"),
    intron:L("内含子","Intron"),upstream:L("外侧上游","Outer upstream"),downstream:L("下游","Downstream")
  })[k]||k;
  const val=n=>n==null?"NA":num(n);
  function canvas(title,subtitle){
    const dark=document.documentElement.dataset.theme==="dark";
    const [paper,ink,muted,hair,base]=dark?["#14242b","#f0f8fa","#bbccd5","#3e555d","#21363e"]:["#ffffff","#192e39","#516774","#d5e1e5","#f2f6f8"];
    const colors=dark?["#58d4be","#91b6ff","#ffbc7a","#dcafff","#fb9aab","#bedf78"]:["#137e70","#3768b2","#bc641a","#8052aa","#b24660","#648224"];
    const rect=(x,y,w,h,c,r=0)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" fill="${c}" rx="${r}"/>`;
    const line=(x,y,X,Y,c=hair,w=1)=>`<line x1="${x}" y1="${y}" x2="${X}" y2="${Y}" stroke="${c}" stroke-width="${w}"/>`;
    const label=(x,y,txt,anchor="start",size=14,c=ink,weight=400)=>`<text x="${x}" y="${y}" font-size="${size}" font-weight="${weight}" text-anchor="${anchor}" fill="${c}">${esc(txt)}</text>`;
    const pick=(txt,contents)=>`<g tabindex="0" role="button" aria-label="${esc(txt)}" data-pick="${esc(txt)}"><title>${esc(txt)}</title>${contents}</g>`;
    const svg=(h,content)=>`<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${h}" viewBox="0 0 ${width} ${h}" role="group" aria-label="${esc(title)}" font-family="Segoe UI, Microsoft YaHei, Arial, sans-serif">
      <title>${esc(title)}</title><desc>${esc(subtitle)}</desc>${rect(0,0,width,h,paper)}
      ${rect(26,23,5,46,colors[0],2)}${label(45,40,shorten(title,47),"start",20,ink,650)}
      ${label(45,66,shorten(subtitle,110),"start",13,muted)}${content}</svg>`;
    return {ink,muted,hair,base,colors,rect,line,label,pick,svg};
  }
  function mosaic(d,start,skip){
    const cols=d.variables.slice(start,start+22),ids=d.order.slice(skip,skip+18);
    const m=d.metric,head=m.locus_id+" · "+(d.isUpstream?L("上游变异","Promoter variation"):L("编码变异","Coding variation"));
    const sub=`${L("比对列，等距显示","Alignment columns, evenly spaced")}  ${start+1}–${start+cols.length} / ${d.variables.length}   ·   ${L("参考","Ref.")} ${m.reference??"NA"}   ·   n = ${m.n}`;
    const {svg,label,rect,base,ink,muted,pick}=canvas(head,sub);
    const fill={A:"#b0e7d5",C:"#abcff5",G:"#f8d499",T:"#eeb8c9","-":"#d8dde2"};
    const hap=new Map(d.samples.map(r=>[r.code,r.haplotype]));
    const origin=210,step=Math.min(52,720/cols.length),from=137;
    let body=label(28,119,L("材料","Accession"),"start",13,muted)+label(origin-14,119,"Hap","end",13,muted);
    const rows=[["haplotype","marker","position","allele"]];
    ids.forEach((id,i)=>{
      const y=from+29*i;
      if(i%2===0)body+=rect(22,y-1,914,29,base,4);
      body+=pick(id+" · "+hap.get(id),label(28,y+18,shorten(id,14),"start",13,ink,id===m.reference?700:400))+
        label(origin-14,y+18,hap.get(id),"end",13,muted);
      cols.forEach(([pos,ref,after,seq],j)=>{
        const x=origin+j*step,a=seq[i+skip],where=ref==null?(after==null?"NA":L("窗口内前置参考碱基数","preceding ref. bases")+" "+after):(d.isUpstream?L("上游","Promoter"):"CDS")+" "+ref;
        const txt=`${id} · ${hap.get(id)} · ${L("比对列","alignment")} ${pos} · ${where} · ${a}`;
        body+=pick(txt,rect(x,y,step-2,26,fill[a],4)+label(x+(step-2)/2,y+18,a,"middle",15,"#1e3240",650));
        rows.push([id+" · "+hap.get(id),"aln"+pos,pos,a]);
      });
    });
    cols.forEach(([pos],i)=>{
      const x=origin+step*(i+.5)-1;
      body+=`<g transform="translate(${x} 126) rotate(-55)">${label(0,0,pos,"start",13)}</g>`;
    });
    const end=from+29*ids.length;
    body+=label(28,end+24,L("横线表示比对空位。π 和 D 只统计所有材料均有明确碱基的列。","Dashes are alignment gaps. Only columns with A/C/G/T in all accessions contribute to π and D."),"start",13,muted);
    return {svg:svg(end+46,body),studio:["haplotype_tile",rows,{title:shorten(head,75),letters:true}]};
  }
  function promoters(d,motif,skip){
    const records=d.upstream.filter(r=>r.motif_id===motif),shown=records.slice(skip,skip+15);
    const span=records.reduce((n,r)=>Math.max(n,r.scanned_bp||0),0);
    const head=d.metric.locus_id+" · "+motif+" · "+records[0].consensus;
    const {svg,rect,line,label,base,colors,ink,muted,pick}=canvas(head,
      L("启动子候选位置，基因前一碱基为 −1，橙色菱形为新增匹配","Promoter matches · −1 precedes the gene · orange diamonds mark gains"));
    const x=p=>178+590*(1+p/(span||1));
    let body=label(28,105,L("材料","Accession"),"start",13,muted)+label(860,105,L("总数 / 新增 / 减少","Hits / gain / loss"),"middle",13,muted);
    const end=126+shown.length*32;
    if(span)for(let i=0;i<=4;i++){
      const p=i===4?-1:-Math.round((4-i)*span/4);
      body+=line(x(p),116,x(p),end)+label(x(p),105,p,"middle",13,muted);
    }
    const entries=new Map(shown.map(r=>[r.code,[]]));
    for(const s of d.sites)if(s[1]===motif)entries.get(s[0])?.push(s);
    const rows=[["gene_id","scanned_bp","position_bp","motif","category"]];
    shown.forEach((r,i)=>{
      const y=138+i*32,hits=entries.get(r.code);
      body+=pick(r.code+" · "+r.status,label(28,y+4,shorten(r.code,15),"start",13,ink,r.code===d.metric.reference?700:400));
      if(r.scanned_bp)body+=rect(x(-r.scanned_bp),y-3,768-x(-r.scanned_bp),6,muted,3);
      else body+=label(180,y+4,L("未扫描","Not scanned"),"start",13,muted);
      body+=label(860,y+4,[r.hits,r.gain,r.loss].map(val).join(" / "),"middle",13);
      if(!hits.length)rows.push([r.code,r.scanned_bp||0,"","",""]);
      for(const [code,id,p,b,strand,change] of hits){
        const X=x(p),txt=`${code} · ${id} · ${p}…${b} bp · ${strand} · ${change}`;
        const mark=change==="gain"?`<path d="M${X} ${y-10}l6 10 -6 10 -6 -10Z" fill="${colors[2]}"/>`:
          rect(X-3,y-10,Math.max(6,x(b)-X),20,change==="unpaired"?colors[3]:colors[0],2);
        body+=pick(txt,mark);rows.push([code,r.scanned_bp,p,id,r.consensus]);
      }
    });
    body+=label(28,end+21,L("绿色为参考或共有匹配，紫色为无可比参考。序列匹配不能证明调控。","Green = reference or shared. Purple = no comparable reference. A match does not establish regulation."),"start",13,muted);
    return {svg:svg(end+41,body),studio:shown.some(r=>r.scanned_bp)?["cis_track",rows,{title:shorten(head,75)}]:null};
  }
  // Quantitative plots show actual accession means with the median, without inferential annotations.
  function observations(title,unit,groups,observed){
    const rows=[["x","y"]],points=new Map(groups.map(g=>[g,[]]));
    const page=observed.filter(([,g])=>points.has(g));
    const {svg,line,rect,label,colors,ink,muted,pick}=canvas(title,
      `${shorten(unit,25)}   ·   ${L("每点为一个材料，横线为中位数","One point per accession · line = median")}   ·   n = ${page.length}`);
    const x=i=>112+(i+.5)*815/groups.length,all=[];
    for(const [id,g,value] of page){
      all.push(value);points.get(g).push([id,value]);rows.push([g,value]);
    }
    if(!all.length)return null;
    let lo=Math.min(...all),hi=Math.max(...all);
    const pad=(hi-lo)*.085||Math.abs(hi)*.1||1;
    lo-=pad;hi+=pad;
    const y=v=>361-252*(v-lo)/(hi-lo);
    let body="";
    for(let i=0;i<=4;i++){
      const v=lo+i*(hi-lo)/4;
      body+=line(114,y(v),930,y(v))+label(100,y(v)+5,val(v),"end",13,muted);
    }
    let violin=true;
    groups.forEach((g,i)=>{
      const a=points.get(g).sort((a,b)=>a[1]-b[1]),n=a.length;
      const space=Math.min(61,274/groups.length);
      if(n<2||a[0][1]===a[n-1][1])violin=false;
      body+=label(x(i),393,shorten(g,10),"middle",13,ink,600)+label(x(i),415,"n = "+n,"middle",13,muted);
      if(!n)return;
      for(let j=0;j<n;j++){
        const [id,v]=a[j],px=x(i)+(n===1?0:((j*.61803399+.5)%1-.5)*2*space);
        body+=pick(`${g} · ${id} · ${num(v)} ${unit}`,`<circle cx="${px}" cy="${y(v)}" r="${n>100?3.4:5.4}" fill="${colors[i%colors.length]}" fill-opacity=".72"/>`);
      }
      const median=(a[Math.floor((n-1)/2)][1]+a[Math.floor(n/2)][1])/2;
      body+=pick(g+" · "+L("中位数","Median")+" "+val(median),rect(x(i)-space,y(median)-1.6,2*space,3.2,ink,1));
    });
    return {svg:svg(439,body),studio:all.length>=2&&groups.every(g=>points.get(g).length)?
      [violin?"violin_box":"box_jitter",rows,{stat_test:"none",title:shorten(title,76),ylabel:unit}]:null};
  }
  const barOptions=title=>({title:shorten(title,76),show_sig:false,show_points:false,err_type:"none"});
  function totals(data,size=false){
    const title=size?L("结构变异长度分布","SV size distribution"):L("结构变异与基因重叠","SV events and gene intersections");
    const {svg,label,rect,pick,base,ink,muted,colors}=canvas(title,size?
      L("按事件数分箱，未知长度单列","Binned event counts · unknown lengths kept separate"):
      L("按输入筛选后保留的独立事件计数","Distinct supplied events passing filters"));
    const rows=[size?["x","group","y"]:["x","y"]];
    let body="";
    if(!size){
      const top=Math.max(...data.counts.map(d=>d.events),1);
      body+=label(624,108,L("事件数","Events"),"end",13,muted)+label(762,108,L("长度中位数","Median bp"),"end",13,muted)+
        label(924,108,L("事件与基因对","Event–gene pairs"),"end",13,muted);
      data.counts.forEach((r,i)=>{
        const y=139+i*46;
        body+=pick(`${r.svtype} · n = ${r.events} · ${val(r.min_bp)}–${val(r.max_bp)} bp`,
          label(33,y+5,r.svtype,"start",15,ink,650)+rect(94,y-10,447,20,base,5)+
          rect(94,y-10,447*r.events/top,20,colors[i%colors.length],5)+label(624,y+5,r.events,"end")+
          label(762,y+5,val(r.median_bp),"end")+label(924,y+5,r.event_gene_pairs,"end"));
        rows.push([r.svtype,r.events]);
      });
    }else{
      const bins=["1–49","50–99","100–499","500–999","1k–<10k","10k–<100k","≥100k","NA"];
      const max=Math.max(1,...data.bins.map(b=>b.events));
      bins.forEach((t,i)=>body+=label(145+i*104,110,t,"middle",13,muted));
      body+=label(34,110,"bp","start",13,muted);
      data.counts.forEach((r,i)=>{
        const y=140+i*46;
        body+=label(33,y+4,r.svtype,"start",15,ink,650);
        data.bins.filter(b=>b.svtype===r.svtype).forEach((b,j)=>{
          const x=145+j*104;
          body+=pick(`${r.svtype} · ${b.from_bp==null?"NA":b.from_bp+"–"+(b.to_bp??"∞")+" bp"} · n = ${b.events}`,
            rect(x-48,y-17,96,36,base,4)+rect(x-47,y+13,94*b.events/max,5,colors[i],2)+label(x,y+4,b.events,"middle",14));
          rows.push([bins[j],r.svtype,b.events]);
        });
      });
    }
    return {svg:svg(368,body),studio:["grouped_bar",rows,barOptions(title)]};
  }
  // Fold is left undefined for a zero simulated mean. The exact hits remain inspectable.
  function enrichment(data,kind){
    const group=data.enrichment.filter(r=>r.svtype===kind),rows=[["x","group","y"]];
    const title=kind+" · "+L("区域富集","Region enrichment");
    const {svg,label,rect,colors,pick,ink,muted,base}=canvas(title,!group.some(r=>r.permutations)?
      L("仅统计观察数，无有效平移检验","Observed events only · no eligible shift test"):
      L("绿色为观察数，蓝色为 999 次染色体平移的均值，同一事件在每类区域只计一次","Observed events in green · mean of 999 shifts in blue · once per region"));
    const top=Math.max(1,...group.flatMap(r=>[r.observed||0,r.null_mean||0]));
    let body=label(614,105,L("观察数","Observed"),"end",13,muted)+label(710,105,L("平移均值","Null mean"),"end",13,muted)+
      label(818,105,L("倍数","Fold"),"end",13,muted)+label(924,105,"BH q","end",13,muted);
    group.forEach((r,i)=>{
      const y=138+49*i;
      let g=label(33,y+5,reg(r.region),"start",14,ink,550)+rect(158,y-12,366,26,base,4);
      for(const [i,n] of [r.observed,r.null_mean].entries()){
        if(n!=null)g+=rect(158,y+(i?2:-12),366*n/top,11,colors[i],2);
      }
      for(const [x,n] of [[614,r.observed],[710,r.null_mean],[818,r.fold],[924,r.q]])g+=label(x,y+5,val(n),"end");
      body+=pick(`${reg(r.region)} · ${r.status} · p = ${val(r.p)} · q = ${val(r.q)} · ${r.annotated_genes} ${L("个基因","genes")}`,g);
      if(r.null_mean!=null)rows.push([reg(r.region),L("观察数","Observed"),r.observed],[reg(r.region),L("平移均值","Null mean"),r.null_mean]);
    });
    return {svg:svg(419,body),studio:rows.length===13?["grouped_bar",rows,barOptions(title)]:null};
  }
  function tracks(d,skip){
    const g=d.gene,events=d.events.slice(skip,skip+12),tracks=["upstream","promoter","body","exon","intron","downstream"];
    const all=Object.values(d.regions).flat().filter(Boolean);
    const lo=all.reduce((n,v)=>Math.min(n,v[0]),Infinity),hi=all.reduce((n,v)=>Math.max(n,v[1]),0);
    const left=218,right=911;
    const x=n=>left+(right-left)*(Math.min(hi,Math.max(n,lo))-lo)/(hi-lo);
    const title=g.gene_id+" · "+L("基因区域与事件","Gene intervals and events");
    const {svg,rect,label,line,colors,pick,base,ink,muted}=canvas(title,
      `${g.seqid}   ·   ${lo+1}–${hi} bp   ·   ${g.strand}   ·   ${L("显示范围内的片段","Clipped to view")}   ·   ${skip+1}–${skip+events.length} / ${d.total}`);
    const rows=[["x","y"]];
    let body="";
    const end=294+events.length*29;
    for(let i=0;i<=4;i++){
      const p=lo+Math.round(i*(hi-lo)/4);
      if(i>0&&i<4&&hi-lo<4)continue;
      body+=line(x(p),108,x(p),end)+label(x(p),98,i===0?p+1:p,"middle",13,muted);
    }
    tracks.forEach((k,i)=>{
      const y=126+i*26,spans=d.regions[k],count=events.filter(v=>v.regions?.split(",").includes(k)).length;
      body+=label(28,y+5,reg(k),"start",14)+label(188,y+5,spans?count:"NA","end",13,muted);
      if(spans)rows.push([reg(k),count]);
      for(const [a,b] of spans||[])body+=pick(`${reg(k)} · ${g.seqid} · ${a+1}–${b} bp`,rect(x(a),y-7,Math.max(1,x(b)-x(a)),14,colors[i],2));
    });
    body+=line(25,277,933,277,muted);
    events.forEach((v,i)=>{
      const y=298+i*29,c=colors[["DEL","DUP","INS","INV","TRA"].indexOf(v.svtype)];
      let marks=i%2===0?rect(22,y-13,912,26,base,3):"";
      marks+=label(28,y+5,v.svtype,"start",13,c,700)+label(74,y+5,shorten(v.variant_id,15),"start",13,ink);
      const locs=[];
      for(const side of v.sides.split(",")){
        const a=side==="1"?v.start0:v.start2,b=side==="1"?v.end0:v.start2+1;
        locs.push(a===b?L("切点","Cut")+" "+a:`${a+1}–${b}`);
        marks+=a===b?`<path d="M${x(a)} ${y-9} l6 9 -6 9 -6 -9Z" fill="${c}"/>`:
          rect(x(a),y-6,Math.max(2,x(b)-x(a)),12,c,2);
      }
      const regions=v.regions?.split(",").map(reg).join(" · ")||L("仅边界","Boundary only");
      body+=pick(`${v.variant_id} · ${v.svtype} · ${g.seqid} · ${locs.join(" / ")} · ${regions}`,marks);
    });
    return {svg:svg(end+12,body),studio:["grouped_bar",rows,barOptions(g.gene_id+" · "+L("当前页各区事件数","Events by region on page"))]};
  }
  return {mosaic,promoters,observations,totals,enrichment,tracks,reg,val};
})();
