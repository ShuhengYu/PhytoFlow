/* Inspect a gene in the current, verified WGCNA fit. No remote requests or refitting. */
window.GeneProfile=(()=>{
  "use strict";
  const L=(zh,en)=>state.lang==="zh"?zh:en;
  const {fmt,prob,corr}=FitPlots;
  const scale=data=>data.counts?"log₂(CPM + 1)":L("输入的对数表达量","Input log expression");
  const clip=(text,n)=>Array.from(text).length>n?Array.from(text).slice(0,n-5).join("")+"…"+Array.from(text).slice(-4).join(""):text;
  const theme=["#08755f","#b35a20","#4668af","#9f4780","#427037","#995029","#507582","#7846a1"];
  const colors=idx=>theme[idx]||"#38756b";
  const px=v=>Math.round(v*100)/100;
  const axis=(lo,hi)=>{
    const span=hi-lo;
    const vals=Array.from({length:5},(_,i)=>lo+span*i/4);
    for(const digits of [2,4,6,9]){
      const labels=vals.map(v=>fmt(v,digits));
      if(new Set(labels).size===5&&labels.every(x=>x.length<=10))return labels;
    }
    return vals.map(v=>v.toExponential(2));
  };
  function plot(data,grouped,highlight=-1,interactive=false){
    const {samples,conditions,expression:y,values:x}=data;
    const levels=[...new Set(conditions)];
    const split=data.split, values=split?.values||[];
    const strata=split?[...new Set(values)].sort((a,b)=>a-b):[null];
    const colorFor=i=>split?colors(strata.indexOf(values[i])):(grouped?colors(levels.indexOf(conditions[i])):theme[0]);
    const left=94,right=787,top=91,bottom=338;
    const xmin=Math.min(...x),xmax=Math.max(...x),ymin=Math.min(...y),ymax=Math.max(...y);
    const Y=v=>px(bottom-(bottom-top)*(v-ymin)/(ymax-ymin||1));
    const X=v=>px(left+(right-left)*(v-xmin)/(xmax-xmin||1));
    const middle=i=>px(left+(right-left)*(i+.5)/levels.length);
    const label=(x,y,v,size=12,color="#466158",anchor="start",weight=400,extra="")=>
      `<text x="${x}" y="${y}" font-size="${size}" text-anchor="${anchor}" font-weight="${weight}" fill="${color}" ${extra}>${esc(v)}</text>`;
    const rule=(x,y,a,b,color="#dfe9e4",width=1)=>
      `<line x1="${x}" y1="${y}" x2="${a}" y2="${b}" stroke="${color}" stroke-width="${width}"/>`;
    const heading=grouped?L("分组表达","Expression by group"):L("表达与性状","Expression by trait");
    const subtitle=grouped?L("每点为一份样本，横线表示组内中位数。横向错开仅为区分重复。","One dot per sample. Bars show medians. Horizontal offsets separate replicates."):
      L("每点为一份样本，原始坐标可能重叠。相关性不代表因果。","Unjittered observations may overlap. Association does not imply causality.");
    const wide=grouped&&levels.some(t=>t.length>8);
    const base=wide?498:416,height=base+(split?48:0);
    let svg=`<svg xmlns="http://www.w3.org/2000/svg" width="832" height="${height}" viewBox="0 0 832 ${height}" font-family="Arial, Microsoft YaHei, sans-serif">
      <title>${esc(data.gene+" · "+heading)}</title><desc>${esc(subtitle)}</desc><rect width="832" height="${height}" fill="#fff"/>`;
    svg+=label(22,28,heading+"   ·   "+clip(data.gene,34),18,"#183d35","start",700);
    svg+=label(807,28,"n = "+samples.length,14,"#126854","end",600);
    svg+=label(22,49,subtitle,12)+label(22,76,scale(data),13,"#126854","start",600);
    svg+=label(802,76,grouped?L("分组数 ","Groups ")+levels.length:"GS = "+corr(data.GS,4)+"    BH = "+prob(data.bh),13,"#163d33","end",600);
    const ys=axis(ymin,ymax);
    ys.forEach((tick,i)=>{
      const t=Y(ymin+(ymax-ymin)*i/4);
      svg+=rule(left,t,right,t)+label(left-10,t+4,tick,11,"#47615b","end");
    });
    if(split){
      svg+=rule(22,base+3,808,base+3);
      svg+=label(24,base+31,clip(split.key,22),13,"#304f45","start",600);
      strata.forEach((key,index)=>{
        const a=240+index*560/strata.length,count=values.filter(v=>v===key).length;
        svg+=`<circle cx="${a}" cy="${base+26}" r="5" fill="${colors(index)}"/>`;
        svg+=label(a+12,base+30,clip(String(key),10)+" (n="+count+")",12,"#17432f");
      });
    }
    const xPos=x.map(v=>X(v));
    if(grouped){
      const stride=(right-left)/levels.length;
      levels.forEach((name,i)=>{
        const center=middle(i);
        strata.forEach((key,j)=>{
          const idx=conditions.map((v,k)=>v===name&&(!split||values[k]===key)?k:-1).filter(k=>k>=0);
          if(!idx.length)return;
          const v=idx.map(k=>y[k]).sort((a,b)=>a-b),m=v.length>>1;
          const stride2=stride*.85/strata.length,mid=center+stride2*(j-(strata.length-1)/2);
          const med=v.length%2?v[m]:(v[m-1]+v[m])/2;
          const w=Math.min(stride2*.4,46);
          idx.forEach((k,q)=>{xPos[k]=px(mid+(idx.length===1?0:(q/(idx.length-1)-.5)*1.55*w));});
          if(idx.length>1)svg+=rule(px(mid-w),Y(med),px(mid+w),Y(med),"#193b31",2.8);
        });
        const compact=clip(name,wide?16:levels.length>6?6:9);
        svg+=`<g transform="translate(${center} 361) rotate(${wide?51:0})"><title>${esc(name)}</title>${label(0,0,compact,12,split?"#2c493f":colors(i),wide?"start":"middle",600)}</g>`;
      });
    }else{
      // Preserve the true x-coordinates. Avoid collisions for closely spaced values.
      const unique=[...new Set(x)].sort((a,b)=>a-b);
      const short=unique.map(v=>fmt(v,4));
      if(unique.length<=6&&new Set(short).size===unique.length&&short.every(v=>v.length<=10)&&
         unique.every((v,i)=>!i||X(v)-X(unique[i-1])>70)){
        unique.forEach((v,i)=>{svg+=rule(X(v),top,X(v),bottom)+label(X(v),363,short[i],12,"#47615b","middle");});
      }else axis(xmin,xmax).forEach((v,i)=>{
        const at=X(xmin+(xmax-xmin)*i/4);
        svg+=rule(at,top,at,bottom)+label(at,363,v,11,"#47615b","middle");
      });
    }
    svg+=label(436,base-12,grouped?L("样本分组","Condition"):clip(data.trait,45),13,"#355948","middle",600);
    for(let i=0;i<samples.length;i++){
      const mark=interactive?' data-gp-point="'+i+'"':"";
      const tip=[samples[i],conditions[i],split?split.key+" = "+values[i]:"",data.trait+" = "+x[i],scale(data)+" = "+fmt(y[i],6)].filter(Boolean).join(" · ");
      svg+=`<circle cx="${xPos[i]}" cy="${Y(y[i])}" r="${samples.length>90?4:5.6}" fill="${colorFor(i)}" stroke="#fff" stroke-width="1.2" opacity=".84"${mark}><title>${esc(tip)}</title></circle>`;
    }
    if(highlight>=0){
      const cx=xPos[highlight],cy=Y(y[highlight]);
      svg+=`<circle cx="${cx}" cy="${cy}" r="8" fill="none" stroke="#152f26" stroke-width="2"/>`;
    }
    return svg+"</svg>";
  }

  function table(data,synthetic){
    const head=["gene_id","sample","condition","trait","trait_value","scale","fitted_expression",
      ...(data.counts?["raw_count","library_total"]:[]),"module","GS","GS_pvalue","GS_padj","MM",
      "candidate","passing_degree","exported_degree","fit_trait","synthetic","display_stratum","stratum_value"];
    const rows=data.samples.map((sample,i)=>[data.gene,sample,data.conditions[i]||"",data.trait,data.values[i],
      data.counts?"log2(CPM+1)":"input_log",data.expression[i],...(data.counts?[data.counts[i],data.libraries[i]]:[]),
      data.module,data.GS,data.p,data.bh,data.MM??"NA",+data.candidate,data.passing,data.exported,data.fitted_trait,synthetic,data.split?.key||"",data.split?.values[i]??""]);
    return [head,...rows].map(r=>r.join("\t")).join("\n")+"\n";
  }
  const btn=(id,title,kind="secondary")=>`<button type="button" class="btn small ${kind}" id="gp-${id}">${title}</button>`;
  function open(id,fit,gene,trait,save){
    const demo=fit.meta.synthetic;
    const d=Workspace.dialog("gp",L("基因表达与网络邻居","Gene expression and network neighbors"),
      `<div id="gp-status" role="status"></div><div id="gp-view"></div>`);
    const factors=fit.meta.traits.filter(name=>name!==trait&&!Object.prototype.hasOwnProperty.call(fit.meta.groups,name)&&
      new Set(fit.scores.traits[name]).size<=5);
    let data,grouped=false,highlight=-1,working=false,factor="";
    function updateFactor(){
      data.split=factor?{key:factor,values:fit.scores.traits[factor]}:null;
    }
    const history=[];
    const current=()=>d.open&&d.isConnected&&$("gp")===d;
    function status(v,err=false){
      if(!current())return;
      $("gp-status").textContent=v;
      $("gp-status").classList.toggle("rs-error",err);
    }
    async function load(name,back=false){
      if(working||!current())return;
      working=true;status(L("核对表达量与相关性…","Checking expression and correlations…"));
      $("gp-view").inert=true;
      try{
        const next=await api("/api/coexpression/gene/"+id,{method:"POST",body:JSON.stringify({gene:name,trait})});
        if(!current())return;
        if(back)history.pop();
        else if(data){history.push(data.gene);if(history.length>30)history.shift();}
        data=next;updateFactor();highlight=-1;status("");paint();
        d.scrollTop=0;
      }catch(e){status(e.message,true);}
      finally{working=false;if(current())$("gp-view").inert=false;}
    }
    const filename=()=>("PhytoFlow_"+data.gene.replace(/[\\/:*?"<>|\s]/g,"_").slice(0,52)+(demo?"_demo":""));
    function sampleInfo(){
      const sample=$("gp-sample"),i=highlight;
      sample.value=String(i);
      $("gp-coords").textContent=i<0?L("点选图中样本，或从列表定位重叠点。","Pick a point or select an overlapping sample from the list."):
        [data.conditions[i],data.split?factor+" = "+data.split.values[i]:"",data.trait+" = "+fmt(data.values[i],6),scale(data)+" = "+fmt(data.expression[i],6),
         data.counts?L("计数 ","Count ")+data.counts[i]+" / "+data.libraries[i]:""].filter(Boolean).join(" · ");
    }
    function draw(){
      $("gp-trait").setAttribute("aria-pressed",String(!grouped));
      $("gp-groups")?.setAttribute("aria-pressed",String(grouped));
      $("gp-chart").innerHTML=plot(data,grouped,highlight,true);sampleInfo();
    }
    function paint(){
      const g=data;
      const hasGroups=new Set(g.conditions).size;
      if(hasGroups<2||hasGroups>8)grouped=false;
      const k=g.neighbors.length;
      const metric=(title,value)=>`<span><small>${title}</small><b>${value}</b></span>`;
      const chips=[metric("GS",corr(g.GS,4)),metric("GS · BH",prob(g.bh)),metric("MM",g.MM==null?"NA":corr(g.MM,4)),
        metric(L("达标 / 导出度数","Passing / exported"),g.passing+" / "+g.exported)].join("");
      const origin=L("建网目标","Fitted target")+" · "+g.fitted_trait;
      const row=(v,i)=>`<tr><td><button class="gp-link" data-gp-pos="${i}" type="button">${esc(v)}</button></td>
        <td>${esc(g.conditions[i]||"—")}</td>${g.split?"<td>"+g.split.values[i]+"</td>":""}<td>${g.values[i]}</td>${g.counts?`<td>${g.counts[i]}</td><td>${g.libraries[i]}</td>`:""}
        <td>${fmt(g.expression[i],6)}</td></tr>`;
      const historyBtn=history.length?btn("back",L("← 上一个基因","← Previous gene")):"";
      const near=g.neighbors.map((v,i)=>`<button data-gp-next="${i}" type="button" title="${esc(v.gene)}">
        <span>${esc(v.gene)}<small>${esc(v.module)} · GS ${corr(v.GS,3)}</small></span>
        <b>${fmt(v.weight,4)}<i style="--gp-percent:${Math.min(100,px(100*v.weight))}%"></i></b></button>`).join("");
      const disabled=k===0||g.samples.length>80;
      const signal=g.module==="grey"?L("未分配","Unassigned"):g.candidate?L("达到候选阈值","Passes cutoffs"):L("未达候选阈值","Below cutoffs");
      const intro=g.exported?L("仅按已导出边的 TOM 降序，最多显示 10 个。点基因可继续查看。",
        "Up to 10 exported neighbors by TOM. Select a gene to explore it."):
        (g.passing?L("该基因有达标连接，但导出图未保留这些边。","Passing connections exist but are absent from the export."):
          L("此基因没有达到当前 TOM 门槛的边。","No incident edge passed this TOM cutoff."));
      $("gp-view").innerHTML=`<div class="gp-meta"><div><strong>${esc(g.gene)}</strong>
        <div>${demo?L("合成示例 · ","Synthetic · "):""}${esc(g.module)} · ${signal} · ${esc(g.trait)}
          ${g.trait!==g.fitted_trait?" · "+L("探索性重算","Exploratory")+" ("+esc(origin)+")":""}</div></div>
        <div class="gp-metrics">${chips}</div></div>
        <div class="gp-grid"><article>
          <div class="gp-guide"><div class="gp-switch">
           ${btn("trait",L("按性状","By trait"))}${hasGroups>1&&hasGroups<=8?btn("groups",L("按分组","By group")):""}</div>${historyBtn}
          ${factors.length?`<label class="gp-factor">${L("分层显示","Stratify by")}<select id="gp-factor">
             <option value="">${L("不分层","No strata")}</option>
             ${factors.map((name,i)=>`<option value="${i}" ${factor===name?"selected":""}>${esc(name)}</option>`).join("")}
          </select></label>`:""}
          ${btn("wide",L("原图大小","Actual size"))}
          </div>
          ${g.split?`<small>${L("分层仅用于描述，GS 与 BH 仍按全部样本计算。","Strata are descriptive. GS and BH still use all samples.")}</small>`:""}
          <div id="gp-chart"></div><div class="gp-pick"><select id="gp-sample" aria-label="${L("定位样本","Locate sample")}">
            <option value="-1">${L("全部样本","All samples")} · ${g.samples.length}</option>
            ${g.samples.map((v,i)=>`<option value="${i}">${esc(v)}</option>`).join("")}
          </select><span id="gp-coords"></span></div>
          <details id="gp-table"><summary>${L("逐样本核对表达量","Inspect expression by sample")}</summary>
            <div class="rs-scroll"><table><thead><tr><th>${L("样本","Sample")}</th><th>${L("分组","Group")}</th>${g.split?"<th>"+esc(factor)+"</th>":""}<th>${esc(g.trait)}</th>
              ${g.counts?L("<th>计数</th><th>文库总量</th>","<th>Count</th><th>Library size</th>"):""}<th>${scale(g)}</th></tr></thead>
            <tbody>${g.samples.map(row).join("")}</tbody></table></div>
          </details>
          <div class="rs-actions">${btn("tsv",L("样本明细 TSV","Sample TSV"))}${btn("svg",L("保存本图 SVG","Save SVG"))}
            ${btn("add",L("加入报告","Add to report"),"primary")}</div>
          <small>${L("GS 为表达与所选性状的相关，BH 在该性状的全部入网基因上校正。MM 为与所属模块特征基因的相关。",
            "GS correlates expression with the selected trait. BH covers all retained genes for that trait. MM uses the assigned module eigengene.")}</small>
        </article><aside><h3>${L("网络邻居","Network neighbors")}<span>TOM ↓</span></h3>
          <p>${intro}</p><div id="gp-neighbors">${near}</div>
          ${k?`<footer>${btn("matrix",L("矩阵 TSV","Matrix TSV"))}${g.samples.length<=80?btn("studio",L("绘图工坊 · 热图","Studio · heatmap")):""}</footer>
            <small>${L("当前基因与所列邻居的表达矩阵。","Expression matrix for this gene and the listed neighbors.")}
            ${disabled?L("超过 80 个样本，请导出完整矩阵。","More than 80 samples. Save the full matrix."):""}</small>`:""}
        </aside></div>`;
      if($("gp-factor"))$("gp-factor").onchange=e=>{
        factor=e.target.value===""?"":factors[+e.target.value];updateFactor();paint();$("gp-factor").focus();
      };
      $("gp-wide").onclick=e=>{
        const big=$("gp-chart").classList.toggle("gp-wide");
        e.target.textContent=big?L("适应宽度","Fit width"):L("原图大小","Actual size");
      };
      const locate=i=>{highlight=i;draw();};
      if($("gp-back"))$("gp-back").onclick=()=>load(history.at(-1),true);
      $("gp-chart").onclick=e=>{if(e.target.dataset.gpPoint!=null)locate(+e.target.dataset.gpPoint);};
      $("gp-sample").onchange=e=>locate(+e.target.value);
      $("gp-table").onclick=e=>{if(e.target.dataset.gpPos!=null){locate(+e.target.dataset.gpPos);$("gp-chart").scrollIntoView({block:"nearest"});}};
      $("gp-neighbors").onclick=e=>{
        const el=e.target.closest("[data-gp-next]");if(el)load(g.neighbors[+el.dataset.gpNext].gene);
      };
      $("gp-trait").onclick=()=>{grouped=false;draw();};
      if($("gp-groups"))$("gp-groups").onclick=()=>{grouped=true;draw();};
      const blob=(text,type="text/tab-separated-values")=>new Blob([text],{type:type+";charset=utf-8"});
      const matrix=()=>[["gene_id",...g.samples],...[g,...g.neighbors].map(v=>[v.gene,...v.expression])];
      $("gp-tsv").onclick=()=>save(blob(table(g,demo)),filename()+"_expression.tsv");
      $("gp-svg").onclick=()=>save(blob(plot(g,grouped),"image/svg+xml"),filename()+"_expression.svg");
      if(k)$("gp-matrix").onclick=()=>save(blob(matrix().map(r=>r.join("\t")).join("\n")+"\n"),filename()+"_neighbors.tsv");
      if(!disabled)$("gp-studio").onclick=async()=>{
        if(working)return;
        working=true;
        try{
          d.close();
          await BioCharts.openResearch("cluster_heatmap",matrix(),{preset:"row_zscore",cluster_cols:false,
            cluster_rows:true,title:clip(g.gene,32)+" · "+L("已导出邻居","exported neighbors")+" · "+scale(g)},demo);
        }catch(e){toast(e.message);}
        finally{working=false;}
      };
      $("gp-add").onclick=async()=>{
        const notes=[scale(g),L("模块 ","Module ")+g.module,"n = "+g.samples.length,"GS · "+g.trait,origin,
          "β = "+fit.summary.power+" ("+FitPlots.rule(fit.summary.rule)+")","WGCNA "+fit.summary.engine];
        if(factor)notes.push(L("分层显示，未校正 ","Visual strata only · ")+factor);
        const name=g.gene+" · "+(grouped?L("分组表达","Grouped expression"):g.trait);
        const ok=await Story.add({source:"WGCNA",demo,name,svg:plot(g,grouped),
          method:notes.join(" · "),caption:g.gene+" · "+g.trait+" · GS = "+corr(g.GS,5)+" · BH = "+prob(g.bh)+
          (grouped?L("。分组横线为中位数。",". Bars represent group medians."):"")+
          L(" 关联不代表因果。"," Association does not imply causality.")});
        if(ok&&current())status(L("已将表达图加入报告。","Expression figure added."));
      };
      draw();
    }
    load(gene);
  }
  return {open};
})();
