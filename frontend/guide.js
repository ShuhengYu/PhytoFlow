/* Small, task-specific recipes are local and searchable in both languages. */
window.StudyGuide=(()=>{
  "use strict";
  const L=(zh,en)=>state.lang==="zh"?zh:en;
  const entries={
    assembly:[
      "组装 注释 基因组 质量 N50 L50 BUSCO QV LAI GC nx fai fasta assembly quality genome",
      ["FASTA、.fai 或长度表，评估表可选","FASTA, .fai or lengths, with optional QC"],
      ["哪份组装更连续？","Which assembly is more contiguous?"],
      ["对比三份组装，虚线标出累计长度达到 50% 的位置。","Compare three assemblies. The dashed line marks 50% cumulative span."],
      ["先看 N50 和 L50，再对照 BUSCO 完整度与注释覆盖率。索引只提供长度。","Read N50 and L50 alongside BUSCO completeness and annotation coverage. A FAI only provides lengths."],
      ["从头组装、Hi-C 和预测需另外运行。大数据建议在服务器完成，再将结果带回。","Run de novo assembly, Hi-C scaffolding and prediction externally. For large jobs, use a server and bring back the summaries."],
      "assembly\tsequence\tlength\nRef_A\tchr01\t13040000\nRef_B\tchr02\t9873000"],
    pan:[
      "泛基因组 OrthoFinder 拷贝 同源群 presence absence 核心 泛基因家族 PAV CNV soft core pan genome",
      ["Orthogroups.GeneCount.tsv，或同源群 × 材料","Orthogroups.GeneCount.tsv or groups × materials"],
      ["哪些同源群是内群共享的？","Which groups occur throughout the ingroup?"],
      ["示例中 Out 是外类群。切到 PAV，点“待核查”找出缺测位置。","Out is an outgroup. Choose PAV and the uncertain class to find missing calls."],
      ["切到累积曲线，比较样本量增大时泛集与核心集的期望值。","Inspect the expected sizes of the pan and core sets as samples accumulate."],
      ["缺测写 NA，确认未检出写 0。只有完整且在内群出现过的行参与曲线。","Use NA for unknowns and 0 for confirmed non-detections. Only complete rows present in the ingroup enter the curves."],
      "Orthogroup\tA\tB\tOut\nOG01\t1\t2\t0\nOG02\t1\tNA\t0"],
    panfamily:[
      "泛家族 泛基因家族 家族拷贝 剂量 同源位点 pan family group_id FLC dosage gene family",
      ["拷贝数矩阵和 family、group_id 两列映射表","Copy counts plus a family and group_id map"],
      ["缺一个位点，整个家族也缺失吗？","Does one missing locus imply loss of a family?"],
      ["选 F1 展开位点。首行是家族合计，下面是各同源群。","Select F1. The first row summarizes the family and the next rows show its individual groups."],
      ["对照总拷贝数与存在状态。即便有缺测，只要另一个位点为阳性，就能确认家族存在。","Compare dosage with presence. One positive call can establish presence despite an unknown total."],
      ["每个同源群只归入一个家族。不要重复计算转录本。计数差异不能单独证明扩张或收缩。","Map each group once. Avoid counting isoforms twice. Differences in counts alone cannot establish expansion or contraction."],
      "family\tgroup_id\nF1\tOG01\nF1\tOG02\nF2\tOG03"],
    rnaseq:[
      "转录组 RNA-seq RNAseq 比对 差异 DE DEG FASTQ counts featureCounts DESeq2 RNA M1",
      ["双组样本表、FASTQ 与参考，或已有计数","Two groups, reads and a reference or existing counts"],
      ["一个处理相对于对照有何变化？","How does one treatment differ from the control?"],
      ["先用内置示例体验提交、进度和结果。真实分析请切到自己的输入，核对处理与对照。","Use the built-in example to try a submission. For your own data, check treatment and reference levels."],
      ["先点数据预检，再按资源情况选择本机或 SSH。完成后可在多处理页读取计数。","Check inputs, choose local or SSH, then run. Reuse completed counts in Multiple treatments."],
      ["独立生物学重复决定可用的推断。技术重复和多个基因不能替代独立样本。","Use independent biological replicates. Technical repeats or multiple genes do not replace independent samples."]],
    rna:[
      "多处理 对照 差异 转录 表达 多组 RNA M1 DEG log2FC BH FDR control counts",
      ["整数基因计数和 sample、condition 分组表","Integer gene counts and sample, condition table"],
      ["多个处理对同一对照有哪些共同响应？","How do multiple treatments compare with one control?"],
      ["示例用 CK 作为共同对照。切换响应热图查看各组方向，打开预览核对重复数。","CK is the shared control. Switch to the response map and check replication in the results table."],
      ["选一个比较送到基因证据，或把完整计数与设计转到 WGCNA。","Send a contrast to Gene evidence, or transfer all counts and sample labels to WGCNA."],
      ["各比较独立拟合，全局 BH 汇总。含配对、批次或交互效应的实验需要相应模型。","Contrasts are fitted independently with global BH adjustment. Paired, batch or interaction designs need corresponding models."],
      "gene_id\tC1\tC2\tT1\tT2\nGene1\t115\t96\t312\t287\n\nsample\tcondition\nC1\tCK\nC2\tCK\nT1\tTreat\nT2\tTreat"],
    network:[
      "共表达 模块 性状 枢纽 WGCNA TOM hub beta soft threshold matrix normalized counts R SSH",
      ["表达矩阵和样本性状表，或完整 WGCNA 结果 ZIP","Expression plus sample traits, or a WGCNA results ZIP"],
      ["哪个模块最值得继续核查？","Which module should I inspect first?"],
      ["离线示例含 24 个合成样本、180 个基因。先看样本树、软阈值和模块与性状的关联。","The offline case uses 24 synthetic samples and 180 genes. Inspect the sample tree, power and module–trait associations."],
      ["选中性状与模块，再筛选对应节点。检查截断前后的度数，避免把导出的子图当作完整网络。","Select a trait and module, then filter nodes. Compare degrees before and after the edge cap."],
      ["建网需 15–200 个独立样本。先处理批次和缺失，不按差异显著性预筛。GS 对应拟合时的目标性状。","Use 15–200 independent samples. Address batch and missingness first. Avoid DE preselection. GS refers to the fitted target."],
      "sample\tcondition\tindex_value\nS01\tA\t0.1\nS02\tB\t0.6"],
    genefamily:[
      "基因家族 HMMER Blast motif protein 基序 蛋白 鉴定 物化 同源 M2 hmm fasta",
      ["参考基因组和注释，或蛋白与查询序列","Genome and annotation or protein sequences and query"],
      ["哪些基因符合家族定义？","Which genes meet the family criteria?"],
      ["从示例熟悉检索和结果目录。自己的数据需匹配相同版本的序列与注释。","Try the example first. Use matching versions of sequences and annotations for real data."],
      ["核对命中边界、结构和序列，再选择同一标准的已完成任务做多物种比较。","Inspect hit boundaries and structures. Combine jobs using the same search criteria."],
      ["同源检索给出候选。注意异构体、结构域组合和缺失注释。","Review isoforms, domain architecture and incomplete annotation before accepting candidates."]],
    family:[
      "多物种 基因家族 参考 WRKY 蛋白 pI 长度 species M2 family comparative homologs",
      ["成员表或多个已完成家族任务","Member table or multiple completed family jobs"],
      ["不同参考的成员数量与长度是否一致？","How do member counts vary across references?"],
      ["示例按物种与基因 ID 组合去重。核对外类群，并比较数量和长度。","Members must be unique by species plus gene ID. Check outgroups and compare member counts and lengths."],
      ["合并自己的任务前，给每个参考版本一个独立标签。可在多处理比较页联查相同参考。","Label each reference separately before merging jobs. Link only matching references in Multiple treatments."],
      ["零命中需要已完成的检索作依据。同一物种的不同版本不代表独立物种。","A zero requires a completed search. Reference versions are not independent species."],
      "species\tgene_id\tlength_aa\nRef_A\tG001\t325\nRef_B\tG001\t317"],
    evolution:[
      "加倍 基因组进化 比较进化 共线性 外群 核型 MCMCTree WGDI CAFE5 IQ-TREE Ks WGD WGT synteny tree",
      ["物种、树和同源区块，可附家族拷贝与时间信息","Species, trees and anchors, with optional counts and dates"],
      ["一张树怎样串联多类证据？","How do different signals align on one tree?"],
      ["打开进化工作台，从分析向导选择已有数据。先确认物种名称、内外群与树根。","Open the evolution guide and select available inputs. Check species names, outgroups and rooting."],
      ["对照点图、Ks 与树上标注，检查同一事件是否有独立证据。","Compare dot plots, Ks and tree annotations. Look for independent support for each interpretation."],
      ["不要凭单个峰值确定加倍事件或直接转换成年代。回看时请保留参考和参数。","A single peak cannot establish a duplication or its date. Retain references and settings."]],
    studio:[
      "绘图 图表 图片 SVG PDF BioChart illustration editable chart plot recipe palette",
      ["自己的表格、内置示例或复现 ZIP","Tables, built-in examples or a plot ZIP"],
      ["如何从示例得到可修改的图？","How do I customize a plot?"],
      ["选择一张图，先看示例的列名。替换数据后，核对各列对应的含义。","Pick a chart. Inspect its example columns, then load data and check the mapping."],
      ["设置标题、配色和尺寸，重新绘制后保存 SVG 和复现 ZIP。","Set titles, colors and size. Render again and save the SVG and recipe ZIP."],
      ["复现包可能包含原始数据。仅分享图形时，可选 SVG 或报告。","Recipes may include source data. Use a figure or report to share a view."]],
    evidence:[
      "差异 基因证据 交集 联查 证据 candidate overlap DE evidence compare RNA gene",
      ["差异表，可附表达矩阵与家族成员","Differential results with optional expression and family data"],
      ["为什么某个基因没有进入交集？","Why is a gene missing from the intersection?"],
      ["试用示例，选择筛选条件。搜索一个基因 ID，核对每个比较的状态。","Try example filters. Search one gene ID and check its status in each contrast."],
      ["将需复查的基因标记为候选，保存项目 ZIP，下次可从首页打开。","Pin genes for further inspection and save a project ZIP. Reopen it from Research home."],
      ["区分未检测、未检验与未通过阈值。ID 相同仍须确认参考与注释版本。","Distinguish missing data, untested genes and failed cutoffs. Verify references even for exact ID matches."]]
  };
  const quick={
    story:["报告 组图 图版 演示 导出 分镜 视频 讲解 拼图 report slides video storyboard panels SVG PDF", "收集图形，编排图版与讲解","Collect figures, arrange panels and present results"],
    servers:["服务器 SSH 绑定 连接 conda 集群 配置 主机 compute server", "管理 SSH 计算环境","Manage SSH connections"],
    jobs:["任务 进度 日志 结果 job logs results", "查看已提交的任务与文件","Inspect submitted jobs and files"],
    plugins:["插件 版本 plugins", "核对插件信息","Inspect plugin versions"],
    home:["首页 文件识别 选择导入 数据 home files", "选择文件并匹配工具","Select files and find compatible tools"]
  };
  const entry=k=>{
    const e=entries[k];
    if(e)return {tags:e[0],input:L(...e[1]),title:L(...e[2]),steps:e.slice(3,5).map(s=>L(...s)),note:L(...e[5]),snippet:e[6]};
    const item=quick[k];
    return item&&{tags:item[0],input:L(item[1],item[2])};
  };
  function show(k){
    const keys=Object.keys(entries), W=Workspace;
    const modal=W.dialog("ws-guide",L("从示例到自己的数据","From an example to your data"),`<div class="wg-layout"><nav></nav><article></article></div>`);
    const nav=modal.querySelector("nav"),box=modal.querySelector("article");
    nav.innerHTML=keys.map(t=>`<button type="button" data-pick="${t}">${W.navIcon(t)} ${W.label(t)}</button>`).join("");
    function choose(key){
      const data=entry(key);
      for(const b of nav.children)b.setAttribute("aria-pressed",String(b.dataset.pick===key));
      const demo=["assembly","pan","rna","network","family","panfamily"].includes(key);
      box.innerHTML=`<small>${W.section(W.parent(key))}</small><h3>${data.title}</h3>
        <p>${data.input}</p>${data.snippet?`<pre tabindex="0">${esc(data.snippet)}</pre>`:""}
        <ol>${data.steps.map(v=>`<li>${v}</li>`).join("")}</ol><aside>${data.note}</aside>
        <div>${demo?`<button data-try type="button">${L("打开合成示例","Try synthetic example")}</button>`:""}
        ${W.jump(key,L("进入工具","Open tool")+" →")}</div>`;
      const test=box.querySelector("[data-try]");
      if(test)test.onclick=async()=>{
        modal.close();try{await Research.preview(key);}catch(e){toast(e.message);}
      };
      box.scrollTop=0;
    }
    nav.onclick=e=>{const b=e.target.closest("button");if(b)choose(b.dataset.pick);};
    choose(keys.includes(k)?k:"assembly");
    nav.querySelector('[aria-pressed="true"]').scrollIntoView({block:"nearest",inline:"center"});
  }
  return {entry,show};
})();
