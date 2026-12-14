/* Gene IDs are joined to the N0 table on the server, not by splitting on underscores. */
(()=>{
  "use strict";
  const {inputs,orderTools:{panel,dataRow,showSide,copyPager}}=window.Evolution;
  const {E,S,V,L,change,busy,dialog,btn,stepCard,field,input,select,muted,tag,root,subhead,number}=inputs;
  const update=patch=>change({chart:"copytree",copytree:{...V().copytree,pair_page:1,...patch}});
  const from=(family,branch,use_copies=false)=>update({family,branch:branch||V().copytree.branch,
    use_copies,self_ks:"all",query:"",subset:"all",group:1,member:0,cursor:1});
  const kitButton=()=>btn("ct-kit",L("提取或重建基因树","Collect or infer trees"),"export","ex-quiet ex-stretch");
  function kitDialog(){
    const s=S(),v=V(),q=v[v.chart],fid=q.family;
    const n=v.chart==="copies"?s.copies.matched:s[v.chart].total;
    dialog(L("多拷贝树任务包","Gene tree panel"),
      (s.demo?muted(L("当前是教学数据。使用真实 OrthoFinder 结果时，先导入对应的 N0.tsv。","Teaching data. Import the matching N0.tsv before using actual OrthoFinder outputs.")):"")+
      stepCard(fid,L("只导出选中家族的完整母组","One complete parent OG"),"save","tree-one")+
      (n>1?stepCard(number(n)+L(" 个匹配家族"," matching HOGs"),L("全部匹配结果，跨页合并，按母组去重","All pages, deduplicated by parent OG"),"save","tree-list"):"")+
      muted(L("清单包含基因 ID、同一 OG 中的其他 HOG 和外群成员。最多 512 个 OG，每组 4–128 个成员，合计不超过 12,000 个。请核对成员表与结果目录。","Includes gene IDs, all sibling HOGs and outgroups. Up to 512 OGs with 4–128 members each and 12,000 total. Check N0 against the results directory."))+
      subhead(L("在数据所在的计算机上运行","Run beside your OrthoFinder results"))+
      `<div class="ex-members"><code>python3 copy_runner.py Results_name --mode pair</code></div>`+
      muted(L("解压后把 Results_name 换为真实结果目录。默认收集原树和校正树。更换建树方法可用 compare，需 MAFFT 与 IQ-TREE 2。把输出 copy_trees.tsv 填入「多拷贝基因树」。","Extract and substitute the results directory. The default reads both trees. Use compare with MAFFT and IQ-TREE 2 to estimate an alternative. Attach copy_trees.tsv under Gene-copy trees.")),
      btn("close",L("返回","Back")));
  }
  const applyProfile=(patch)=>change({copies:{...V().copies,...patch,page:1,members_page:1,focus:false}});
  function profileDialog(){
    const q=V().copies,c=S().copies;
    const lower=L("最少","Minimum"),upper=L("最多","Maximum");
    function row(t,i){
      const out=V().outgroups.includes(t);
      const k=Object.hasOwn(q.limits,t)?q.limits[t]:[];
      const cell=j=>input("ex-limit-"+i+"-"+j,k[j]??"","number",
        `min="0" max="999999" step="1" placeholder="—" aria-label="${esc(t+" · "+(j?upper:lower))}"`);
      return `<div class="ex-profile-row ${out?"is-outgroup":""}">
        <span>${esc(t)}${out?tag(L("外群","Out"),"ex-warm"):""}</span>${cell(0)}${cell(1)}</div>`;
    }
    dialog(L("按物种筛选拷贝数","Copy limits per species"),
      muted(L("两栏相同表示精确值。留空表示不限，0 表示零份。隐藏的外群也参与筛选。物种条件与已有筛选和检索同时生效。","Set both limits to the same value for an exact count. Blank means unrestricted, 0 means zero. Hidden outgroups count. These limits intersect the active filter and search."))+
      `<div class="ex-actions">${c.all_counts.length?btn("ct-prefill",L("沿用当前家族","Use current counts"),"copies","ex-quiet",'data-key="selected"'):""}
       ${btn("ct-prefill",L("全部一份","All single"),"","ex-quiet",'data-key="one"')}
       ${V().outgroups.length?btn("ct-prefill",L("外群各一份","Outgroups single"),"","ex-quiet",'data-key="out"'):""}
       ${btn("ct-prefill",L("清空各栏","Clear fields"),"","ex-quiet",'data-key="clear"')}</div>
      <div class="ex-profile-list">
        <div class="ex-profile-row"><span>${L("物种","Taxon")}</span><span>${lower}</span><span>${upper}</span></div>
        ${c.all_taxa.map(row).join("")}
      </div>`+
      muted(L("条件绑定物种 ID，日后改外群也不会把条件转移到别的物种。","Limits stay with their taxon IDs when outgroups change.")),
      btn("close",L("取消","Cancel"))+btn("ct-apply-profile",L("筛选家族","Apply limits"),"filter","ex-primary"));
  }
  function fill(kind){
    const c=S().copies;
    c.all_taxa.forEach((t,i)=>{
      if(kind==="out"&&!V().outgroups.includes(t))return;
      const value=kind==="selected"?c.all_counts[i]:kind==="clear"?"":"1";
      for(const j of [0,1])$("ex-limit-"+i+"-"+j).value=value;
    });
  }
  function readProfile(){
    const entries=[],taxa=S().copies.all_taxa;
    for(let i=0;i<taxa.length;i++){
      const cells=[0,1].map(j=>$("ex-limit-"+i+"-"+j));
      if(!cells.every(input=>input.reportValidity()))return;
      const [lo,hi]=cells.map(input=>input.value===""?null:Number(input.value));
      if(lo!=null&&hi!=null&&lo>hi){
        cells[1].focus();
        throw Error(taxa[i]+L(" · 上限小于下限。"," · Maximum below minimum."));
      }
      if(lo!=null||hi!=null)entries.push([taxa[i],[lo,hi]]);
    }
    return applyProfile({limits:Object.fromEntries(entries)});
  }
  const filters=d=>Object.entries({
    all:L("所有 HOG","All HOGs"),tested:L("可核对","Testable"),multiple:L("树 A 分组 ≥","A groups ≥")+V().copytree.minimum,
    shared:L("两树共有 ≥","Shared ≥")+V().copytree.minimum,changed:L("两树分组不同","Different groups"),
    anchored:L("全有锚点 ≥","Fully linked ≥")+V().copytree.minimum,untested:L("缺少核对条件","Untested")
  }).map(([k,t])=>[k,t+" · "+number(d.sizes[k])]).concat(V().copytree.support_method?
    [["joint",L("锚点与支持度 ≥","Linked + support ≥")+V().copytree.minimum+" · "+number(d.support.counts.pass)]]:[]);
  const reasons=()=>({
    no_branch:L("需有含两个以上后代的非根分支。可先在项目中添加物种树。","Choose a non-root internal branch on a species tree."),
    partial:L("这棵树缺少当前 HOG 的部分成员。","This HOG has missing members in the input tree."),
    missing_target:L("该 HOG 没有覆盖所有目标物种。","At least one target taxon is missing in this HOG."),
    no_outside:L("需至少一份同 HOG 的目标分支外拷贝。","Require a copy from the same HOG outside the chosen clade."),
    too_few:L("内边两侧须各有至少两个叶。","Each side of an internal edge needs at least two tips.")
  });
  function toolbar(){
    const d=S().copytree,q=V().copytree;
    return select("ex-ct-scope",filters(d),q.subset,L("拷贝树筛选","Filter HOGs"))+
      btn("ct-gates",L("交叉筛选","Intersect")+" · ≥"+q.minimum,"filter",q.use_copies||q.self_ks!=="all"||q.support_method?"ex-soft":"ex-quiet")+
      btn("ct-search",L("查找与跳转","Find & jump"),"","ex-quiet")+
      (d.total>1?copyPager("ct-page",q.cursor,d.total):"")+
      (d.folds?btn("ct-expand",q.fold?L("展开其他 HOG","Show other HOGs"):L("折叠其他 HOG","Fold other HOGs"),"","ex-quiet"):"")+
      (d.stats?.method_b?btn("ct-rotate",q.rotate?L("恢复原序","Original order"):L("减少交叉","Untangle"),"","ex-quiet"):"");
  }
  function supportFields(d,q){
    if(!d.support.options.length)return "";
    const pct='min="0" max="100" step="any" required';
    return field(L("确认按 SH-aLRT / UFBoot 解读哪种方法的内边标签","Confirm which method reports SH-aLRT / UFBoot"),
      select("ex-ct-method",[["",L("不解读，仅保留原标签","Keep raw labels only")],...d.support.options],
        q.support_method,L("按方法解读支持度","Support method")))+
      '<div id="ex-ct-score-limits" class="ex-grid"'+(q.support_method?"":" hidden")+'>'+
      field("SH-aLRT ≥ (%)",input("ex-ct-alrt",q.alrt,"number",pct))+
      field("UFBoot ≥ (%)",input("ex-ct-ufboot",q.ufboot,"number",pct))+
      '<div style="grid-column:1/-1">'+muted(L("仅核对全锚定分组。请查原程序确认百分数的顺序，缺失、重复或格式不符均列为未知。阈值供敏感性检查。","Fully linked groups only. Verify the order and percentage units against the original program. Missing, repeated and invalid labels are unknown. Use cutoffs for sensitivity checks."))+'</div></div>';
  }
  function gates(){
    const d=S().copytree,c=d.cohort,v=V(),q=v.copytree,w=c.window;
    const conditions=[S().copies.criteria,v.copies.query, v.copies.subset==="all"?"":v.copies.subset].filter(Boolean).join(" · ");
    dialog(L("拷贝数、种内 Ks 与树分组","Copy numbers, self Ks and tree groups"),
      field(L("先选家族范围","Family pool"),select("ex-ct-pool",[
        ["all",L("已导入的树中全部家族 · ","All HOGs in imported trees · ")+number(d.families)],
        ["copies",L("与「家族拷贝」筛选结果取交集 · ","Intersect copy-number selection · ")+number(c.represented)+" / "+number(c.copy_matches)]
      ],q.use_copies?"copies":"all",L("家族范围","Family pool")))+
      muted(L("拷贝图当前匹配 ","Copy numbers matches ")+number(c.copy_matches)+L(" 个，已入树 "," HOGs, represented in trees ")+number(c.represented)+(conditions?" · "+conditions:""))+
      (w?field(L("目标分支各物种的自比 Ks","Self Ks in target species"),select("ex-ct-ks",[
        ["all",L("不限制","Unrestricted")],["every",L("各物种至少一对命中","At least one hit per species")],
        ["complete",L("各物种全部可能的基因对均命中","Every possible pair within each species")]
      ],q.self_ks,L("自比 Ks 条件","Self Ks filter")))+
        muted(w.name+" · "+w.method+" · "+w.interval.join(" – ")+L("。各物种均须至少两份，且有可用自比。三份对应三对，缺少锚点和未估值均不计为命中。"," · Both positive filters require ≥2 copies per taxon and usable self comparisons. Three copies imply three pairs. Missing links or Ks never count as hits.")):
        muted(L("如要叠加种内 Ks 条件，先选择同一目标分支的假说和带基因 ID 的自比。","To intersect self Ks, select a hypothesis on the same clade and provide named self anchors.")))+
      field(L("每个家族的分组数下限","Minimum groups per HOG"),input("ex-ct-min",q.minimum,"number",'min="1" max="64" step="1" required'))+
      muted(L("下限用于各项分组统计和对应筛选。仅在两棵树的基因集合相同时计作共有。组数无法确定加倍倍数。","Applies to group counts and filters. Shared groups require identical member sets. Counts cannot identify ploidy."))+
      supportFields(d,q),
      btn("ct-reset",L("重置范围","Reset pool"))+btn("ct-gates-apply",L("查看交集","Apply"),"filter","ex-primary"));
    const method=$("ex-ct-method");
    if(method)method.onchange=()=>$("ex-ct-score-limits").hidden=!method.value;
  }
  const supportText=()=>({pass:L("达标","Pass"),below:L("低于阈值","Below"),unknown:L("无法判断","Unknown"),ineligible:L("全锚定组不足","Too few linked groups")});
  function scores(d,q){
    if(!q.support_method)return "";
    const {counts,selected:r}=d.support, labels=supportText();
    return dataRow("SH-aLRT / UFBoot",q.alrt+" / "+q.ufboot+" %")+
      muted(q.support_method)+
      ["below","unknown","ineligible"].map(k=>dataRow(labels[k],number(counts[k]))).join("")+
      (r?dataRow(L("当前家族","Selected HOG"),labels[r.state]+" · "+r.passing+" / "+r.eligible):"");
  }
  function cohort(d,q){
    const c=d.cohort,n=d.sizes,w=c.window,t=c.cell;
    const items=filters(d).filter(a=>["multiple","shared","anchored","joint"].includes(a[0]));
    return panel(subhead(L("交叉筛选","Intersection"),btn("ct-gates","", "settings","ex-icon",'aria-label="'+L("设置交叉筛选","Set filters")+'"'))+
      (q.use_copies?dataRow(L("拷贝筛选入树","With trees"),number(c.represented)+" / "+number(c.copy_matches)):"")+
      (q.self_ks!=="all"&&w?dataRow(q.self_ks==="every"?L("各物种命中","Hit per species"):L("全部自比对命中","All self pairs"),number(n.all)+" / "+number(c.self_counts.all)):"")+
      dataRow(L("可核对 / 文本检索前","Testable / before search"),number(n.tested)+" / "+number(n.all))+
      items.map(([k,label])=>btn("ct-subset",label,"",k===q.subset?"ex-soft ex-stretch":"ex-quiet ex-stretch",'data-key="'+k+'"')).join("")+
      scores(d,q)+
      (t&&w?dataRow(L("该家族命中 / 应查自比对","Self hits / possible"),t.available?t.hits+" / "+t.possible:L("来源不完整","Incomplete sources"))+
        muted(w.name+" · "+w.method+" · "+w.interval.join(" – ")): "")+
      (q.subset!=="all"||q.use_copies||q.self_ks!=="all"||q.support_method?btn("ct-reset",L("清空筛选","Clear filters"),"close","ex-quiet ex-stretch"):""));
  }
  function search(){
    const d=S().copytree,q=V().copytree;
    dialog(L("查找多拷贝家族","Find a gene family"),
      field(L("基因 ID、HOG 或母组 OG","Gene ID, HOG or parent OG"),input("ex-ct-query",q.query,"text",'maxlength="160" autocomplete="off"'))+
      field(L("分组条件","Group filter"),select("ex-ct-choice",filters(d),q.subset,L("分组条件","Group filter")))+
      field(L("在结果中的序号","Match number"),input("ex-ct-jump",q.cursor,"number",'min="1" step="1" max="24000"'))+
      muted(L("按 N0 顺序，任意部分匹配。筛选数量按全部已导入的拷贝树计算。","Partial match in N0 order. Filter totals refer to all imported trees.")),
      btn("ct-reset",L("清空","Clear"))+btn("ct-apply",L("查看家族","Show family"),"copytree","ex-primary"));
    for(const id of ["ex-ct-query","ex-ct-choice"])$(id).oninput=()=>$("ex-ct-jump").value="1";
    $("ex-ct-query").onkeydown=ev=>{if(ev.key==="Enter"&&!ev.isComposing){ev.preventDefault();busy(()=>handle("ct-apply"))}};
    $("ex-ct-query").focus();
  }
  const gene=g=>g.species+" · "+g.gene;
  const method=g=>g.state==="shared"?"A + B":g.state.toUpperCase();
  const gname=g=>"#"+g.group+"  ·  "+method(g)+"  ·  "+g.linked+" / "+g.possible+L(" 对有锚点"," pairs linked");
  function groupDetails(d,q){
    const g=d.groups[q.group-1];
    if(!g)return d.stats.status==="tested"?panel(muted(L("没有符合条件的分组。未检出不能解释为丢失。","No exact group observed. This does not establish a loss."))):"";
    const labels={apart:L("两者均出现，未相连","Both seen, not linked"),
      no_context:L("缺锚点上下文","Insufficient anchor context"),no_comparison:L("没有可核对的物种对","No comparable anchors"),
      conflict:L("基因坐标冲突","Gene position conflict")};
    const inner=([k,id])=>btn("ct-member",k+" · "+id,"","ex-quiet",'data-key="'+d.members.find(m=>m.species===k&&m.gene===id).tip+'"');
    const pair=(p,i)=>p.state==="linked"?
      stepCard(p.gene1+" ↔ "+p.gene2,p.comparison+" · #"+p.block+" · "+p.block_anchors+L(" 个锚点"," anchors"),"ct-link",i):
      dataRow(p.gene1+" ↔ "+p.gene2,labels[p.state]);
    const raw=["a","b"].filter(k=>g[k]?.length).map(k=>dataRow(k.toUpperCase(),g[k].join(" / "))).join("");
    return panel(subhead(L("跨物种配对","Cross-species pairs"))+
      select("ex-ct-group",d.groups.map(t=>[String(t.group),gname(t)]),String(g.group),L("选择分组","Group"))+
      `<div class="ex-members">${g.genes.map(inner).join("")}</div>`+
      raw+(g.support?dataRow((g.support.side?g.support.side.toUpperCase()+" · ":"")+L("支持度","Support"),
        g.support.eligible?supportText()[g.support.status]:L("非全锚定，未计入","Not eligible")):
        raw?muted(L("原树内边标签，未换算支持度。","Original edge labels, no support interpretation.")):"")+
      (d.link_pages>1?copyPager("ct-pairs",q.pair_page,d.link_pages):"")+
      d.links.map(pair).join("")+muted(L("按保留的结构锚点核对，不限 Ks。多个区块时展示锚点最多的一个。","All retained structural anchors, irrespective of Ks. The largest supporting block is shown.")));
  }
  function details(){
    const d=S().copytree,q=V().copytree,r=d.stats,m=d.members[q.member-1];
    const branch=d.branches.length?field(L("目标物种树分支","Target species clade"),
      select("ex-ct-branch",d.branches.map(k=>[k,k.split("|").join(" + ")]),q.branch,L("目标物种树分支","Target species clade"))):"";
    let out=panel(subhead(L("多拷贝基因树","Gene trees"),tag(number(d.trees)+L(" 棵"," trees")))+
      dataRow(L("母组 / 有双树的母组","OGs / paired"),number(d.ogs)+" / "+number(d.paired))+
      branch+(q.query?btn("ct-reset",q.query+" ×","","ex-band ex-stretch"):"")+
      (r?dataRow(r.og,q.family)+dataRow(L("当前 HOG 已入树","Present in tree"),r.observed+" / "+r.expected)+
       (r.status==="tested"?dataRow(L("分组数 A / B","Groups A / B"),r.groups_a+" / "+(r.groups_b??"—"))+
        dataRow(L("共有 / 全有锚点","Shared / all linked"),(r.shared??"—")+" / "+r.anchored)+
        ((r.excluded_zero_a||r.excluded_zero_b)?dataRow(L("已排除零长边 A / B","Excluded A / B"),r.excluded_zero_a+" / "+(r.excluded_zero_b??"—")):""):
        muted(reasons()[r.status])):muted(L("当前条件没有匹配家族。","No families match."))+btn("ct-reset",L("清空筛选","Clear filters"))));
    if(!r)return out+cohort(d,q);
    if(m){
      const roles=m.outgroup?tag(L("外类群","Outgroup"),"ex-warm"):m.role==="target"?tag(L("目标","Target")):tag(L("分支外","Outside"));
      const route=S().charts.includes("paralogs")&&S().events.some(t=>t.name===V().hypothesis&&t.branch===q.branch);
      const hot=m.groups.a||m.groups.b;
      out+=panel(subhead(L("选中成员","Selected gene"),roles)+
        select("ex-ct-member",d.members.map(t=>[String(t.tip),gene(t)+(t.family===q.family?"":" · "+t.family)]),String(m.tip),L("物种与基因","Species and gene"))+
        dataRow(m.species,m.gene)+
        (hot&&hot!==q.group?btn("ct-group",L("查看分组 #","Show group #")+hot,"","ex-stretch",'data-key="'+hot+'"'):"")+
        (m.conflict?muted(L("不同输入报告了冲突的坐标。","Position conflict among inputs.")):
         m.rank!=null&&S().charts.includes("locus")?btn("ct-locus",m.chromosome+" · "+m.rank+L("   局部共线","   Neighborhood"),"locus","ex-stretch"):"")+
        (route?btn("ct-within",L("同一家族的自比 Ks","Self Ks in this family"),"paralogs","ex-stretch"):"")+
        (r.expected>1&&S().series.some(t=>t.source==="collinearity"||t.source==="MCScanX")?
          btn("ct-grid",L("当前家族锚点矩阵","Family anchor matrix"),"copies","ex-soft ex-stretch"):"")+
        btn("ct-copies",L("全部拷贝数","Copy numbers"),"copies","ex-quiet ex-stretch")+kitButton());
    }
    out+=groupDetails(d,q)+cohort(d,q);
    return out+panel(subhead(L("判读范围","Interpretation"))+
      dataRow("A",r.method_a)+(r.method_b?dataRow("B",r.method_b):"")+
      muted(L("用输入树无根内边的任意一侧，要求每个目标物种各一个同 HOG 成员且无其他叶。排除显式零长边。","Test either side of an unrooted internal split. Require one member per target taxon in the same HOG and no other tips. Explicit zero edges are excluded."))+
      muted(L("双树仅对两边成员完全相同的组统计全锚定。校正树可能用过物种树。拓扑与共线不能单独证明直系同源或加倍。","For paired trees, fully linked totals require identical groups. Resolution may use a species tree. Topology and synteny alone do not establish orthology or WGD.")));
  }
  async function handle(k,key){
    const d=S().copytree,q=V().copytree,m=d?.members[q.member-1];
    switch(k){
    case "ct-kit":return kitDialog();
    case "ct-profile":return profileDialog();
    case "ct-prefill":return fill(key);
    case "ct-apply-profile":return readProfile();
    case "ct-no-profile":return applyProfile({limits:{}});
    case "ct-no-query":return applyProfile({query:""});
    case "ct-from-copy":return from(V().copies.family,"",!!S().copies.criteria);
    case "ct-from-anchor":return from(V().paralogs.family,S().paralogs.branch);
    case "ct-from-family":return from(V().family,E.focus);
    case "ct-search":return search();
    case "ct-gates":return gates();
    case "ct-gates-apply":
      if(!$("ex-ct-min").reportValidity())return;
      if($("ex-ct-method")?.value&&(!$("ex-ct-alrt").reportValidity()||!$("ex-ct-ufboot").reportValidity()))return;
      return update({use_copies:$("ex-ct-pool").value==="copies",self_ks:$("ex-ct-ks")?.value||"all",
        support_method:$("ex-ct-method")?.value||"",alrt:$("ex-ct-method")?.value?+$("ex-ct-alrt").value:80,
        ufboot:$("ex-ct-method")?.value?+$("ex-ct-ufboot").value:95,
        minimum:+$("ex-ct-min").value,subset:"all",cursor:1,family:"",query:"",group:1,member:0});
    case "ct-subset":return update({subset:q.subset===key?"all":key,cursor:1,family:"",group:1,member:0});
    case "ct-apply":
      if(!$("ex-ct-jump").reportValidity())return;
      return update({subset:$("ex-ct-choice").value,query:$("ex-ct-query").value.trim(),cursor:+$("ex-ct-jump").value||1,family:"",member:0,group:1});
    case "ct-reset":return update({family:"",use_copies:false,self_ks:"all",support_method:"",alrt:80,ufboot:95,query:"",minimum:2,subset:"all",group:1,member:0,cursor:1});
    case "ct-page":return update({cursor:+key,family:"",member:0,group:1});
    case "ct-pairs":return update({pair_page:+key});
    case "ct-expand":return update({fold:!q.fold});
    case "ct-rotate":return update({rotate:!q.rotate});
    case "ct-member":{
      const g=d.members[+key-1];
      if(E.wide)showSide(true);
      const group=Object.values(g.groups).includes(q.group)?q.group:g.groups.a||g.groups.b||q.group;
      return update(g.family===q.family?{member:g.tip,group}:
        {family:g.family,member:g.tip,group:1,query:"",subset:"all"});
    }
    case "ct-group":if(E.wide)showSide(true);return update({group:+key,member:0});
    case "ct-link":{
      const p=d.links[+key];
      return change({chart:"dots",comparison:p.comparison,block:p.block,window:null,ingroup_only:false});
    }
    case "ct-grid":{
      const first=d.members.find(t=>t.family===q.family);
      return change({chart:"copies",member_grid:{},copies:{...(first?.filtered_page?V().copies:{}),
        family:q.family,members_page:1}});
    }
    case "ct-copies":return change({chart:"copies",ingroup_only:false,copies:{
      ...(q.use_copies&&m.filtered_page?V().copies:{}),family:m.family,species:m.species,members_page:1,
      page:q.use_copies&&m.filtered_page?m.filtered_page:m.copies_page}});
    case "ct-locus":return change({chart:"locus",ingroup_only:false,locus:{species:m.species,gene:m.gene,radius:V().locus.radius}});
    case "ct-within":return change({chart:"paralogs",paralogs:{...V().paralogs,subset:"all",control_state:"all",change:"all",
      query:q.family,family:q.family,species:m.species,pair_page:1,page:1}});
    }
  }
  root.addEventListener("change",ev=>{
    const {id,value}=ev.target;
    if(id==="ex-ct-scope")busy(()=>update({subset:value,cursor:1,family:"",group:1,member:0}));
    if(id==="ex-ct-branch")busy(()=>update({branch:value,group:1,member:0,self_ks:"all"}));
    if(id==="ex-ct-group")busy(()=>handle("ct-group",value));
    if(id==="ex-ct-member")busy(()=>handle("ct-member",value));
  });
  window.EvolutionCopies={toolbar,details,handle,kitButton};
})();
