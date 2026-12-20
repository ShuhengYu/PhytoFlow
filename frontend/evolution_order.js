/* Test a sourced block order. Models attach to clades, never to taxon rows or node numbers. */
(()=>{
  "use strict";
  const {inputs,orderTools:{panel,dataRow,paintedRegion,showSide}}=window.Evolution;
  const {E,S,V,L,change,busy,dialog,btn,stepCard,field,input,select,muted,tag,root,subhead,number}=inputs;
  const attr=k=>`data-key="${esc(String(k))}"`;
  const model=()=>V().arrangements.find(m=>m.name===V().ancestry.selected);
  const title=e=>e.chrom+" · "+e.left+(e.right?" / "+e.right:"");
  const update=(next,patch={})=>change({chart:"ancestry",ancestry:{...V().ancestry,page:1,...next},...patch});
  function toolbar(){
    const p=S().ancestry;
    const choices=[["",L("输入分段","Input tracks")],...S().tips.filter(t=>t.segment_unit==="order"&&S().references.includes(t.id))
      .map(t=>[t.id,L("投影 · ","Paint · ")+t.id])];
    return select("ex-order-model",V().arrangements.map(m=>m.name),p.model,L("祖先核型模型","Order model"))+
      (choices.length>1?select("ex-order-source",choices,p.reference,L("区块组来源","Group source")):"")+
      select("ex-order-edge",p.edges.map((e,i)=>[String(i+1),(i+1)+" · "+title(e)]),String(p.edge),L("待核对的相邻组","Proposed neighbors"))+
      btn("model-tree",L("回到树上","On tree"),"karyotype","ex-soft")+
      btn("model-edit",L("编辑","Edit"),"","ex-quiet",attr(p.model));
  }
  function treePanel(node){
    const inside=node?.tips.length>1;
    if(node&&!inside)return "";
    const list=V().arrangements.filter(m=>!inside||m.clade===node.key);
    const add=(!inside||!list.length)&&V().arrangements.length<8;
    return panel(subhead(L("祖先核型假说","Ancestral orders"),add?btn("model-new",L("添加","Add"),"add","ex-quiet",attr(inside?node.key:"")):"")+
      list.map(m=>stepCard(m.name+" ?",m.chromosomes.length+L(" 条模型染色体 · "," model chromosomes · ")+(m.chromosomes[0].intervals.length?L("检查组覆盖","Inspect group spans"):L("检查相邻性","Inspect neighbors")),"model-show",m.name)).join("")+
      (list.length&&(!V().tree_details||!S().tree_paint||S().tree_paint==="reference"&&!S().order_reference)?
       btn("model-tree",L("在树上展开模型","Expand on tree"),"karyotype","ex-soft",attr(list[0].name)):"")+
      (!list.length?muted(L("用带来源的区块顺序对照现生物种与外群。","Compare a sourced order with extant taxa and outgroups.")):""));
  }
  function details(){
    const p=S().ancestry,q=V().ancestry,m=model(),row=p.rows[p.row-1];
    const reference=p.reference;
    const explanation={
      bp:L("仅有物理坐标，跳过序号核对。","Physical positions cannot be tested as gene ranks."),
      zero:L("分段含零序号。请核实坐标起点。","Rank zero found. Check the origin."),
      missing:L("该物种没有当前类型的分段。","No tracks of the selected type."),
      reference:L("参考行用于读图。来自同一参考的投影不独立。","Context only. Projections share this reference."),
    };
    const verdict={
      detected:L("检出该组","Group detected"),
      touching:L("存在直接相接","Touching intervals"),
      gap:L("仅跨未标区段","Unlabeled gap only"),
      apart:L("两组均检出，未见相邻","Both detected, no link"),
      insufficient:L("至少一组证据不足","Insufficient coverage")
    };
    let html=panel(subhead(title(p.edges[p.edge-1]),tag("#"+p.edge))+
      select("ex-order-row",p.rows.map((r,i)=>[String(i+1),r.taxon+(r.outgroup?L(" · 外群"," · OUT"):"")+(r.pair?" · "+r.pair:"")]),String(p.row),L("核对物种与比较","Taxon and comparison"))+
      dataRow(row.taxon,row.descendant?L("节点后代","Descendant"):L("节点之外","Outside clade"))+
      muted(explanation[row.origin]||verdict[row.state])+
      (row.origin==="reference"?muted(verdict[row.state]):"")+
      (row.total?dataRow(p.coverage?L("序列 / 区段","Sequences / spans"):L("命中序列 / 连接","Sequences / links"),row.sequences+" / "+number(row.total))+
      (p.coverage?dataRow(L("覆盖序号","Covered ranks"),number(row.ranks)):dataRow(L("直接相接 / 跨空白","Touching / gap"),number(row.touching)+" / "+number(row.total-row.touching))):"")+
      p.hits.map((h,i)=>`<div class="ex-order-link">${subhead(h.chrom,tag(p.coverage?number(h.b-h.a+1)+L(" 序号"," ranks"):h.gap?L("空白 ","Gap ")+number(h.gap):L("直接相接","Touching")))}
        ${[[h.left,h.a,h.b],[h.right,h.c,h.d]].filter(x=>x[0]).map(([g,a,b],j)=>{
          const label=g+" · "+number(a)+"–"+number(b);
          return row.pair?btn("order-span",label,"next","ex-quiet",attr(2*i+j)):muted(label);
        }).join("")}</div>`).join("")+
      (p.pages>1?`<div class="ex-pager">${btn("order-page","‹","","",attr(p.page-1)+(p.page===1?" disabled":""))} ${p.page} / ${p.pages} ${btn("order-page","›","","",attr(p.page+1)+(p.page===p.pages?" disabled":""))}</div>`:"")+
      (row.pair&&row.total?muted(L("点区段回看支撑区块。","Select a span to inspect its supporting blocks.")):"")+
      (row.origin==="input"||row.origin==="reference"?btn("order-track",L("核对原核型","Input chromosomes"),"chromosomes","ex-soft",attr(row.taxon)):""));
    html+=panel(subhead(L("核对标准","Test criteria"))+
      field(L("最短连续跨度（序号）","Minimum span in ranks"),input("ex-order-min",q.min_span,"number",'min="1" max="1000000"'))+
      (p.coverage?"":field(L("最多未标注序号","Maximum empty ranks"),input("ex-order-gap",q.max_gap,"number",'min="0" max="10000"')))+
      (reference?muted(L("参考投影","Projection")+" · "+reference+" · "+V().paint_min+L(" 锚点，步长 ≤ "," anchors, step ≤ ")+V().paint_gap)+
        btn("order-projection",L("查看参考投影","Inspect painting"),"projection","ex-quiet"):"")+
      btn("order-apply",L("重新核对","Apply thresholds"),"","ex-soft")+
      muted(p.coverage?L("每个组在同一条序列上只计一次。请确认各物种使用同一套色码，覆盖不能直接解释为拷贝数。","Count a group once per target sequence. Verify shared color codes. Coverage alone cannot establish copy number."):
       L("数字为命中的不同序列数。短标签、其他组和冲突标签都会中断连接。只核对相邻，不推断方向或重排机制。","Numbers count distinct target sequences. Short, intervening and conflicting labels break a link. Orientation and mechanism remain unresolved.")));
    return html+panel(subhead(m.name+" ?",btn("model-edit",L("编辑","Edit"),"","ex-quiet",attr(m.name)))+
      muted(m.clade.replaceAll("|"," · "))+muted(m.source)+
      btn("model-tree",L("综合树中定位","Show in atlas"),"atlas","ex-soft",attr(m.name)));
  }
  function parse(text,format){
    const rows=text.trim().split(/\r?\n/).map(line=>line.trim()).filter(Boolean).map(line=>
      (line.includes("\t")?line.split("\t"):line.split(/\s+/)).map(x=>x.trim()));
    if(!rows.length)throw Error(L("请填写区块顺序。","Supply the model order."));
    const chrs=[];
    if(format==="segments"){
      const group=new Map();
      if(/^(chr|chromosome)$/i.test(rows[0][0])&&rows[0][1]?.toLowerCase()==="start")rows.shift();
      for(const cells of rows){
        const [c,x,y,g]=cells,a=Number(x),b=Number(y);
        if(cells.length<4||cells.length>6||!c||!g||!/^\d+$/.test(x)||!/^\d+$/.test(y)||!Number.isSafeInteger(b)||a>b||b<1)
          throw Error(L("请核查 chr、start、end、group 四列。","Check chr, start, end and group columns."));
        if(!group.has(c))group.set(c,[]);
        group.get(c).push({a,b,g});
      }
      for(const [name,bands] of group){
        bands.sort((a,b)=>a.a-b.a);
        if(bands.some((r,i)=>i&&r.a<=bands[i-1].b))throw Error(name+L(" 分段重叠"," has overlapping segments"));
        if(!bands[0].a)throw Error(L("模型分段使用从 1 起的基因序号。","Use one-based gene ranks for model segments."));
        chrs.push({name,groups:bands.map(r=>r.g),intervals:bands.map(r=>[r.a,r.b])});
      }
    }else{
      for(const [name,...groups] of rows)chrs.push({name,groups});
    }
    if(!chrs.length||chrs.length>48||chrs.some(c=>!c.name||!c.groups.length||!c.groups.every(Boolean)))
      throw Error(L("每行填写一条染色体及区块组，至多 48 条染色体。","List one chromosome and its groups per line. Maximum 48 chromosomes."));
    if(new Set(chrs.map(c=>c.name)).size!==chrs.length)throw Error(L("染色体编号重复。","Duplicate chromosome name."));
    const labels=chrs.flatMap(c=>c.groups);
    const unknown=labels.filter(g=>!S().order_groups.includes(g));
    if(unknown.length)throw Error(L("未登记的区块组 · ","Unknown group · ")+unknown.slice(0,4).join(", "));
    if(format==="segments")return chrs;
    if(new Set(labels).size!==labels.length)throw Error(L("顺序模型内每个组只能出现一次。","Each group can occur once per symbolic order."));
    if(labels.length===chrs.length)throw Error(L("至少给出一对相邻组。","Include at least one pair of neighbors."));
    return chrs;
  }

  function editor(existing,clade=""){
    const used=V().arrangements.filter(m=>m!==existing).map(m=>m.clade);
    const nodes=S().branches.filter(n=>n.tips.length>1&&!used.includes(n.key));
    if(!nodes.length)throw Error(L("每个内部节点均已有模型。请编辑原模型。","All nodes already have models. Edit an existing one."));
    const current=existing?.clade||clade||nodes.find(n=>!n.root&&n.role==="in")?.key||nodes[0].key;
    const coverage=existing?.chromosomes[0].intervals.length>0;
    const lines=existing?.chromosomes.flatMap(c=>coverage?c.groups.map((g,i)=>[c.name,...c.intervals[i],g].join("\t")):[[c.name,...c.groups].join("\t")])||[];
    dialog(L("祖先核型 · 登记假说","Proposed ancestral chromosome order"),
      `<div id="ex-order-editor" data-name="${esc(existing?.name||"")}">
      ${field(L("模型名称","Model name"),input("ex-model-name",existing?.name||"","text",'maxlength="36"'))}
      ${field(L("以全部后代确定内部节点","Bind to the full descendant set"),
        select("ex-model-clade",nodes.map(n=>[n.key,(S().node_codes[n.key]||"·")+"　"+n.tips.join(" + ")]),current,L("后代集合","Descendant set")))}
      ${field(L("依据或文献来源（必填）","Source or rationale (required)"),
        input("ex-model-source",existing?.source||"","text",'maxlength="420"'))}
      <div class="ex-actions">${select("ex-model-format",[["order",L("区块顺序 · 相邻性","Order · neighbors")],["segments",L("WGDI 分段 · 组覆盖","WGDI segments · coverage")]],coverage?"segments":"order",L("输入格式","Format"))}
      <label class="ex-choose">${L("读取文本","Load text")}<input type="file" id="ex-model-file"></label></div>
      <p id="ex-model-guide" class="ex-hint"></p>
      <textarea id="ex-model-text" rows="7" wrap="off" spellcheck="false" maxlength="120000" aria-label="${L("模型区块顺序","Model orders")}">${esc(lines.join("\n"))}</textarea>
      <div id="ex-model-preview" class="ex-order-status" aria-live="polite"></div>
      ${muted(L("项目中的区块组","Available groups")+" · "+S().order_groups.join(" · "))}
      ${muted(L("符号顺序中每组只用一次。WGDI 表保留基因序号区间，可重复用组。核实组名或颜色在所有表中含义相同。请另存原表。","Use each group once in symbolic orders. WGDI models retain rank intervals and allow repeated groups. Verify a shared color key and keep the original table."))}
      </div>`,
      (existing?btn("model-remove",L("移除模型","Remove model"),"","ex-band",attr(existing.name)):"")+
      btn("close",L("取消","Cancel"))+btn("model-save",L("核对模型","Check model"),"ancestry","ex-primary"));
    const box=$("ex-model-text"),format=$("ex-model-format"),preview=$("ex-model-preview"),file=$("ex-model-file");
    function refresh(){
      const formatText=format.value==="order"?
        L("每行写染色体编号和区块组，用空格或制表符分隔。组名含空格时只用制表符。","One chromosome ID and its groups per line, separated by spaces or tabs. Use tabs for labels with spaces."):
        L("粘贴单个模型的 chr、start、end、group 列，使用从 1 起的基因序号。按起点排序，忽略可选的 class 与 order。","One model with chr, start, end, group columns in one-based ranks. Optional class and order are ignored.");
      $("ex-model-guide").textContent=formatText;
      const tags=S().order_groups.slice(0,5);
      box.placeholder=format.value==="order"?"Anc1\t"+tags.slice(0,3).join("\t")+(tags.length>3?"\nAnc2\t"+tags.slice(3).join("\t"):""):
        "chr\tstart\tend\tgroup\n"+tags.map((g,i)=>"Anc1\t"+(i*50+1)+"\t"+(i*50+50)+"\t"+g).join("\n");
      preview.textContent="";preview.classList.remove("issue");
      if(!box.value.trim())return;
      try{
        const chrs=parse(box.value,format.value);
        preview.textContent=chrs.length+L(" 条染色体 · "," chromosomes · ")+(format.value==="segments"?
          new Set(chrs.flatMap(c=>c.groups)).size+L(" 个组"," groups"):
          chrs.reduce((n,c)=>n+c.groups.length-1,0)+L(" 对相邻组"," pairs of neighbors"));
      }catch(e){preview.textContent=e.message;preview.classList.add("issue")}
    }
    box.oninput=format.onchange=refresh;
    file.onchange=()=>busy(async()=>{
      const f=file.files?.[0];if(!f)return;file.value="";
      if(f.size>120000)throw Error(L("模型文件限 120 KB。","Model files are limited to 120 KB."));
      box.value=new TextDecoder("utf-8",{fatal:true}).decode(await f.arrayBuffer());refresh();
    });
    refresh();
  }
  async function handle(k,key){
    const v=V(),p=S().ancestry;
    const list=v.arrangements;
    switch(k){
    case "model-new":return editor(null,key);
    case "model-edit":return editor(list.find(m=>m.name===key));
    case "model-show":return update({selected:key,edge:1,row:1});
    case "model-save":{
      const name=$("ex-model-name").value.trim(),clade=$("ex-model-clade").value,source=$("ex-model-source").value.trim();
      const old=$("ex-order-editor").dataset.name;
      if(!name||!source)throw Error(L("请同时填写名称与依据。","Supply the name and source."));
      const chromosomes=parse($("ex-model-text").value,$("ex-model-format").value);
      const record={name,clade,source,chromosomes};
      const arrangements=old?list.map(m=>m.name===old?record:m):[...list,record];
      return update({selected:name,edge:1,row:1},{arrangements,tree_details:true});
    }
    case "model-remove":{
      const arrangements=list.filter(m=>m.name!==key);
      return change({arrangements,ancestry:{},chart:arrangements.length?"ancestry":"karyotype"});
    }
    case "model-tree":{
      const m=list.find(t=>t.name===key)||model();
      return change({chart:"atlas",ingroup_only:false,tree_details:true,
        tree_paint:S().order_reference?"reference":"auto"},"push",m.clade);
    }
    case "order-apply":{
      const a=$("ex-order-min"),b=$("ex-order-gap");
      if(!a.value||!a.checkValidity()||(b&&(!b.value||!b.checkValidity())))throw Error(L("检查最短跨度和空白序号上限。","Check the span and gap thresholds."));
      return update({min_span:Number(a.value),max_gap:b?Number(b.value):v.ancestry.max_gap,edge:p.edge,row:p.row});
    }
    case "order-edge":return update({edge:+key,row:p.row});
    case "order-cell":{
      await update({edge:key[0],row:key[1]});
      if(E.wide)showSide(true);
      const box=$("ex-inspector");box.scrollTop=0;
      if(box.getBoundingClientRect().top>window.innerHeight-60)box.scrollIntoView({block:"nearest"});
      return;
    }
    case "order-track":return change({chart:"chromosomes",focus:key});
    case "order-projection":return change({chart:"projection",paint_detail:false,paint_chr:""});
    case "order-page":return update({page:+key});
    case "order-span":{
      const r=p.rows[p.row-1],h=p.hits[Math.floor(+key/2)];
      return paintedRegion([r.pair,h.chrom,...(+key%2?[h.c,h.d]:[h.a,h.b])]);
    }
    }
  }
  root.addEventListener("change",ev=>{
    const {id,value}=ev.target;
    if(id==="ex-order-edge")busy(()=>update({edge:+value}));
    if(id==="ex-order-model")busy(()=>update({selected:value,edge:1,row:1}));
    if(id==="ex-order-row")busy(()=>update({row:+value}));
    if(id==="ex-order-source")busy(()=>update({row:1},value?{
      reference:value,tree_paint:"reference",paint_mode:"groups",paint_detail:false,paint_chr:""}:{tree_paint:"auto"}));
  });
  window.EvolutionOrder={toolbar,treePanel,details,handle};
})();
