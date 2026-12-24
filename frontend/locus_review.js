"use strict";
window.LocusReview=(()=>{
  const {tr:L,get,option,metrics,table,button:B,msg}=ComparativeUI;
  function loadVector(value){
    const root=new DOMParser().parseFromString(value,"image/svg+xml").documentElement;
    const attrs=new Set(("xmlns role aria-label viewBox width height font-family font-size font-weight x y rx fill d stroke opacity "+
      "stroke-width stroke-dasharray data-hog data-gene data-site tabindex text-anchor cx cy r").split(" "));
    const nodes=new Set(["svg","title","text","path","circle","rect"]);
    if(root.localName!=="svg"||[root,...root.querySelectorAll("*")].some(n=>!nodes.has(n.localName)||
      n.namespaceURI!=="http://www.w3.org/2000/svg"||[...n.attributes].some(a=>!attrs.has(a.name)||
        (["fill","stroke"].includes(a.name)&&!/^#[0-9A-Fa-f]{6}$|^none$/.test(a.value)))))
      throw Error(L("图形校验失败","Invalid vector output"));
    if(L("zh","en")==="zh"){
      const labels={target:"目标",mapped:"已映射",unmapped:"未映射","tandem?":"串联候选",
        repeated:"重复",unpaired:"未配对",reversed:"反向排列",forward:"正向",reverse:"反向",unknown:"未知",
        "strand mismatch":"目标链向不符","Contig boundary":"序列边界"};
      for(const el of root.querySelectorAll("text,title")){
        const old=el.textContent;
        if(Object.hasOwn(labels,old)&&((el.localName==="title"&&!el.parentElement.hasAttribute("data-hog"))||
          (el.localName==="text"&&(el.getAttribute("font-size")==="12"||el.getAttribute("x")==="24"&&el.getAttribute("font-size")==="11"))))
          el.textContent=labels[old];
        else if(el.getAttribute("y")==="54")
          el.textContent=old.replace(/^Gene rank · (±\d+) · (\d+) material\(s\) · not to physical scale$/,"基因次序 · $1 · $2 份材料 · 非物理距离");
      }
    }
    return document.importNode(root,true);
  }
  function mount(root,s){
    const path="/jobs/"+encodeURIComponent(s.key);
    if(s.task==="absence"){
      root.innerHTML=`<div class="cv-bar">${B("review-transfer",L("核查结果 → 位点工作台","Send calls to Loci"))}
        ${B("review-save",L("保存 loci.tsv","Save loci.tsv"))}</div><p role="alert" hidden></p>`;
      root.querySelectorAll("button").forEach(b=>b.onclick=async()=>{
        b.disabled=true;
        try{
          const r=await get(path+"/locus-input");
          if(b.dataset.cv==="review-save")await Story.download(new Blob([r.text],{type:"text/tab-separated-values"}),"loci.tsv");
          else window.Loci.loadReview(r.text,s.key);
        }catch(e){msg(root.querySelector("[role=alert]"),e.message,"error");}finally{b.disabled=false;}
      });
      return;
    }
    const windows=s.stats.windows;
    const mismatch=v=>["discordant","mixed"].includes(v.strand_vs_flanks);
    const anchorStatus=w=>w.status==="anchored"?L("已锚定","Anchored"):L("未定位","Unresolved");
    const caption=L("图中只连接相邻材料，完整配对见结果表。橙线表示侧翼反向排列，紫红色目标表示链向与至少一组侧翼排列不符。金色箭头为未配对候选，虚线表示序列边界。倒位、串联和插缺证据均需独立复核。",
      "Links connect adjacent rows. Orange links show reversed flanks. A magenta target indicates a strand mismatch with flank order in at least one pair. Gold arrows mark unpaired candidates and dashed bars mark contig edges. Check all pairs in the table and confirm structural events independently.");
    root.innerHTML=`<h3>${L("多材料微共线性","Micro-synteny")}</h3><div class="cv-bar">
      <select aria-label="${L("锚定组","Anchor group")}" data-window>${windows.map(w=>option(w.id,[w.id,w.family,w.target,w.materials,anchorStatus(w),mismatch(w)?L("目标链向不符","Strand mismatch"):""].filter(Boolean).join(" · "),windows[0].id)).join("")}</select>
      ${B("vector",L("保存 SVG","Save SVG"))}${B("arrows",L("绘图工坊 · 基因箭头","Studio · Gene arrows"))}</div>
      <p class="cv-caption">${caption}</p><div role="alert" hidden></div><div data-map></div><div data-gene-detail aria-live="polite"></div>`;
    const pick=root.querySelector("select"),card=root.querySelector("[data-gene-detail]"),map=root.querySelector("[data-map]");
    const status=root.querySelector("[role=alert]"),save=root.querySelector('[data-cv="vector"]'),arrows=root.querySelector('[data-cv="arrows"]');
    let ticket=0;

    async function show(){
      const now=++ticket,key=pick.value;
      save.disabled=arrows.disabled=true;
      card.replaceChildren();map.replaceChildren();msg(status,L("正在读取图形…","Reading diagram…"));
      try{
        const r=await get(path+"/neighborhood/"+encodeURIComponent(key));
        if(now!==ticket||!root.isConnected)return;
        const svg=loadVector(r.svg),figure=document.createElement("figure");
        figure.className="pa-figure";if(r.sites.length>7||+svg.getAttribute("width")>1080)figure.classList.add("pa-wide");
        map.append(figure);figure.append(svg);
        msg(status,"");
        card.innerHTML=`<small>${L("点选箭头核查基因。工坊使用实际坐标和证据类别着色。","Select a gene arrow. Studio uses genomic coordinates and evidence categories.")}</small>`+
          table(r.sites,{keys:["code","accession","gene_id","seqid","start","end","target_group","strand","orientation","strand_vs_flanks","boundary","missing_groups","tandem_candidate"]});
        const originals=new Map();
        const attrs=["stroke","stroke-width","opacity"];
        function select(t){
          if(!t?.dataset.gene)return;
          const site=r.sites.find(v=>v.id===t.dataset.site);
          const gene=site?.genes.find(g=>g.gene_id===t.dataset.gene);
          if(!gene)return;
          const matches=[];
          for(const [el,values] of originals){
            attrs.forEach((a,i)=>values[i]===null?el.removeAttribute(a):el.setAttribute(a,values[i]));
            el.removeAttribute("class");
          }
          originals.clear();
          for(const el of svg.querySelectorAll("[data-hog]")){
            if(gene.support!=="unknown"?el.dataset.hog!==gene.group_id:el!==t)continue;
            originals.set(el,attrs.map(a=>el.getAttribute(a)));
            el.setAttribute("class","pa-pick");
            el.setAttribute("stroke","#bd502f");
            el.setAttribute("stroke-width",el.hasAttribute("data-gene")?"3":"6");
            el.setAttribute("opacity","1");
          }
          for(const row of r.sites)for(const item of row.genes)
            if(item===gene||(gene.support!=="unknown"&&item.group_id===gene.group_id))
              matches.push({code:row.code,accession:row.accession,...item});
          card.innerHTML=metrics([[L("选中基因","Gene"),gene.gene_id],[L("同源群","Group"),gene.group_id],
            [L("相对次序","Rank"),gene.offset]])+
            table(matches,{keys:["code","accession","gene_id","seqid","start","end","strand","offset","support","tandem","unpaired"]});
        }
        svg.addEventListener("click",e=>select(e.target.closest("[data-gene]")));
        svg.addEventListener("keydown",e=>{if(e.key==="Enter"||e.key===" "){e.preventDefault();select(e.target);}});
        save.disabled=arrows.disabled=false;
        save.onclick=async()=>{
          try{
            await Story.download(new Blob([svg.outerHTML],{type:"image/svg+xml"}),"PhytoFlow_"+key+".svg");
          }catch(e){msg(status,e.message,"error");}
        };
        arrows.onclick=async()=>{
          try{
            const data=[["region","gene_id","start","end","strand","family","origin"]];
            for(const site of r.sites)for(const g of site.genes){
              if(!["+","-"].includes(g.strand))throw Error(L("有基因链向未知，无法绘制工坊方向箭头。","Studio requires known strands."));
              const category=g.offset===0?(mismatch(site)?"target strand mismatch":"target"):g.tandem?"tandem candidate":g.unpaired?"unpaired":g.support;
              data.push([site.code,g.gene_id,g.start,g.end,g.strand,category,site.start]);
            }
            if(r.sites.length>18||data.length>421)throw Error(L("工坊最多 18 个区域、420 个基因。可保存完整 SVG。","Studio accepts 18 regions and 420 genes. Save the complete SVG."));
            if(!BioCharts.canLeave("locus_arrows"))return;
            await BioCharts.openResearch("locus_arrows",data,{title:key+" · "+L("基因邻域","Gene neighborhoods")});
          }catch(e){msg(status,e.message,"error");}
        };
      }catch(e){if(ticket===now)msg(status,e.message,"error");}
    }
    pick.onchange=show;show();
  }
  return {mount};
})();
