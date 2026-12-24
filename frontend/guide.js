/* Small, task-specific recipes are local and searchable in both languages. */
window.StudyGuide=(()=>{
  "use strict";
  const L=(zh,en)=>state.lang==="zh"?zh:en;
  const entries={
    quality:[
      "基因组评估 染色体 缺口 端粒 结构注释 功能注释 重复序列 着丝粒 GFF3 GTF BUSCO QUAST LAI Merqury bedGraph gene models quality assessment",
      ["已有 FASTA / FAI 或 GFF3 / GTF","An assembled FASTA / FAI or annotation GFF3 / GTF"],
      ["哪些序列或基因模型需要复查？","Which sequences or gene models need review?"],
      ["在本机运行拟南芥真实案例，查看 N 串切分前后的 N50、缺口坐标和逐序列轨迹。","Run the Arabidopsis study to compare Nx before and after gap splitting."],
      ["加入 GFF3，核对基因、转录本、外显子、CDS。功能表按唯一 ID 去重。","Add a GFF3 and inspect gene models and unique functional assignments."],
      ["导出 ZIP 获取参数、明细和报告。末端命中仅作线索，外部报告保留来源。","Save a ZIP with options, full tables and a report. End repeats are clues, not a completeness call."],
      "FASTA / FAI + GFF3 / GTF\nBED · bedGraph · BUSCO · QUAST · .qv · .LAI"],
    assembly:[
      "组装 注释 基因组 质量 N50 L50 BUSCO QV LAI GC nx fai fasta assembly quality genome",
      ["FASTA、.fai 或长度表，评估表可选","FASTA, .fai or lengths, with optional QC"],
      ["哪份组装更连续？","Which assembly is more contiguous?"],
      ["对比白菜和甘蓝两份组装，虚线标出累计长度达到 50% 的位置。","Compare the two Brassica assemblies. The dashed line marks 50% cumulative span."],
      ["先看 N50 和 L50，再对照 BUSCO 完整度与注释覆盖率。索引只提供长度。","Read N50 and L50 alongside BUSCO completeness and annotation coverage. A FAI only provides lengths."],
      ["从头组装、Hi-C 和预测需另外运行。大数据建议在服务器完成，再将结果带回。","Run de novo assembly, Hi-C scaffolding and prediction externally. For large jobs, use a server and bring back the summaries."],
      "assembly\tsequence\tlength\nGCF_000309985.2\tNC_024804.2\t20725698\nGCF_000695525.1\tNC_027748.1\t43764888"],
    pan:[
      "泛基因组 OrthoFinder 拷贝 同源群 presence absence 核心 泛基因家族 PAV CNV soft core pan genome",
      ["Orthogroups.GeneCount.tsv，或同源群 × 材料","Orthogroups.GeneCount.tsv or groups × materials"],
      ["哪些同源群是内群共享的？","Which groups occur throughout the ingroup?"],
      ["查看 86 份甘蓝材料的 58,315 个位点，切换出现频谱。深绿色为全部材料都有的位点。","Inspect 58,315 loci across 86 cabbage accessions. In the frequency spectrum, dark green marks core loci."],
      ["切到累积曲线，比较样本量增大时泛集与核心集的期望值。","Inspect the expected sizes of the pan and core sets as samples accumulate."],
      ["缺测写 NA，确认未检出写 0。只有完整且在内群出现过的行参与曲线。","Use NA for unknowns and 0 for confirmed non-detections. Only complete rows present in the ingroup enter the curves."],
      "group_id\tBrassica_oleracea_SAMN00138238\tBrassica_oleracea_SAMN01173935\nevm.model.C1.1\t1\t1\nevm.model.C1.1042\t1\t0"],
    panfamily:[
      "泛家族 泛基因家族 家族拷贝 剂量 同源位点 pan family group_id FLC dosage gene family",
      ["拷贝数矩阵和 family、group_id 两列映射表","Copy counts plus a family and group_id map"],
      ["缺一个位点，整个家族也缺失吗？","Does one missing locus imply loss of a family?"],
      ["选 TCP、WRKY 或 NAC 展开位点。首行为家族合计，下面为各同源群。","Select TCP, WRKY or NAC. View family totals followed by individual groups."],
      ["对照总拷贝数与存在状态。即便有缺测，只要另一个位点为阳性，就能确认家族存在。","Compare dosage with presence. One positive call can establish presence despite an unknown total."],
      ["每个同源群只归入一个家族。不要重复计算转录本。计数差异不能单独证明扩张或收缩。","Map each group once. Avoid counting isoforms twice. Differences in counts alone cannot establish expansion or contraction."],
      "family\tgroup_id\nNAC\tN0.HOG0000497\nNAC\tN0.HOG0000777\nTCP\tN0.HOG0020108"],
    rnaseq:[
      "转录组 RNA-seq RNAseq 比对 差异 DE DEG FASTQ counts featureCounts DESeq2 RNA M4",
      ["双组样本表、FASTQ 与参考，或已有计数","Two groups, reads and a reference or existing counts"],
      ["一个处理相对于对照有何变化？","How does one treatment differ from the control?"],
      ["载入 PRJNA1222333 的六份野生型叶片计数，处理组为 45 天，对照为 25 天。","Inspect six wild-type libraries in PRJNA1222333. Compare day 45 with day 25."],
      ["先点数据预检，再按资源情况选择本机或 SSH。完成后可在多处理页读取计数。","Check inputs, choose local or SSH, then run. Reuse completed counts in Multiple treatments."],
      ["独立生物学重复决定可用的推断。技术重复和多个基因不能替代独立样本。","Use independent biological replicates. Technical repeats or multiple genes do not replace independent samples."]],
    rna:[
      "多处理 对照 差异 转录 表达 多组 RNA M4 DEG log2FC BH FDR control counts GSE277254 GSE289280",
      ["整数基因计数和 sample、condition 分组表","Integer gene counts and sample, condition table"],
      ["多个处理对同一对照有哪些共同响应？","How do multiple treatments compare with one control?"],
      ["拟南芥叶片用 WT_25d 作对照。换到油菜萌发案例后，对照为 DS，检查四组比较及重复数。","Use WT_25d for Arabidopsis leaves. Switch to JY1605 for four contrasts against dry seeds (DS)."],
      ["选一个比较送到基因证据，或把完整计数与设计转到 WGCNA。","Send a contrast to Gene evidence, or transfer all counts and sample labels to WGCNA."],
      ["各比较独立拟合，全局 BH 汇总。含配对、批次或交互效应的实验需要相应模型。","Contrasts are fitted independently with global BH adjustment. Paired, batch or interaction designs need corresponding models."],
      "gene_id\tWT_25d_1\tWT_25d_2\tWT_45d_1\tWT_45d_2\nAT1G01010\t2\t3\t8\t6\n\nsample\tcondition\nWT_25d_1\tWT_25d\nWT_25d_2\tWT_25d\nWT_45d_1\tWT_45d\nWT_45d_2\tWT_45d"],
    rna_analysis:[
      "GSEA 富集 核心基因 批次 协变量 多因素 设计 时间 序列 轨迹 聚类 batch condition design time course cluster NES FDR",
      ["全基因排序和基因集，或原始计数与批次或时间样本表","All ranked genes and gene sets, or raw counts and a batch or time sheet"],
      ["如何核对条件效应、富集方向与时间趋势？","How can I check a contrast, enrichment or a time trend?"],
      ["在多因素页输入两个条件和分类批次，核对各批次重复分布。可将全部已检验基因的 t 值带入 GSEA。","For two conditions, provide a categorical batch and check replicates per cell. Transfer all tested t statistics into GSEA."],
      ["在 GSEA 添加基因集，计算后选中集合，送入绘图工坊。单条件时间序列可单独聚类。","Add membership pairs in GSEA and run. Select a set to draw in the chart studio. Cluster a single-condition time series separately."],
      ["加性模型假定独立样本，未拟合交互。基因集置换依赖完整排序。时间聚类只描述趋势。","The additive model assumes independent samples and no interaction. Permutations need the full ranking. Trend clusters are descriptive."]],
    network:[
      "共表达 模块 性状 枢纽 WGCNA TOM hub beta soft threshold matrix normalized counts R SSH",
      ["表达矩阵和样本性状表，或完整 WGCNA 结果 ZIP","Expression plus sample traits, or a WGCNA results ZIP"],
      ["哪个模块最值得继续核查？","Which module should I inspect first?"],
      ["离线案例为油菜 GSE277254，含 30 个样本、1,800 个入网基因。先看样本树、软阈值和模块与性状的关联。","GSE277254 uses 30 libraries and 1,800 network genes. Inspect the sample tree, power and module–trait associations."],
      ["选中性状与模块，再筛选对应节点。检查截断前后的度数，避免把导出的子图当作完整网络。","Select a trait and module, then filter nodes. Compare degrees before and after the edge cap."],
      ["建网需 15–200 个独立样本。先处理批次和缺失，不按差异显著性预筛。GS 对应拟合时的目标性状。","Use 15–200 independent samples. Address batch and missingness first. Avoid DE preselection. GS refers to the fitted target."],
      "sample\thours\tline_JY1621\tDS\t8H_25\t36H_25\t8H_8\t36H_8\nJY1605_DS-1_1\t0\t0\t1\t0\t0\t0\t0\nJY1605_DS-2_1\t0\t0\t1\t0\t0\t0\t0"],
    genefamily:[
      "基因家族 HMMER Blast motif protein 基序 蛋白 鉴定 物化 同源 M3 hmm fasta",
      ["参考基因组和注释，或蛋白与查询序列","Genome and annotation or protein sequences and query"],
      ["哪些基因符合家族定义？","Which genes meet the family criteria?"],
      ["在 TAIR10.1 上核对 24 个 TCP 候选。案例复用结构域命中和 MAFFT 比对，后续特征在本机重算。","Check 24 TCP candidates in TAIR10.1. Reuse domain hits and MAFFT alignment for local downstream analysis."],
      ["核对命中边界、结构和序列，再选择同一标准的已完成任务做多物种比较。","Inspect hit boundaries and structures. Combine jobs using the same search criteria."],
      ["同源检索给出候选。注意异构体、结构域组合和缺失注释。","Review isoforms, domain architecture and incomplete annotation before accepting candidates."]],
    family:[
      "多物种 材料 基因家族 单倍型 启动子 结构变异 缺失 微共线性 WRKY 蛋白 pI 长度 species M3 family comparative homologs haplotype promoter Tajima SV VCF BED synteny",
      ["成员表或多个已完成家族任务","Member table or multiple completed family jobs"],
      ["不同参考的成员数量与长度是否一致？","How do member counts vary across references?"],
      ["示例按物种与基因 ID 组合去重。核对外类群，并比较数量和长度。","Members must be unique by species plus gene ID. Check outgroups and compare member counts and lengths."],
      ["合并自己的任务前，给每个参考版本一个独立标签。可在多处理比较页联查相同参考。","Label each reference separately before merging jobs. Link only matching references in Multiple treatments."],
      ["零命中需要已完成的检索作依据。同一物种的不同版本不代表独立物种。","A zero requires a completed search. Reference versions are not independent species."],
      "species\tgene_id\tlength_aa\nA_thaliana\tAT1G13960\t514\nB_napus_ZS11\tBnaA01G0058600ZS\t309"],
    evolution:[
      "加倍 基因组进化 比较进化 共线性 外群 核型 MCMCTree WGDI CAFE5 IQ-TREE Ks WGD WGT synteny tree",
      ["物种、树和同源区块，可附家族拷贝与时间信息","Species, trees and anchors, with optional counts and dates"],
      ["一张树怎样串联多类证据？","How do different signals align on one tree?"],
      ["使用五个十字花目参考基因组的已有分析结果。确认物种名称、内外群与树根。","Open the five-genome Brassicales study. Check names, outgroups and rooting."],
      ["对照点图、Ks 与树上标注，检查同一事件是否有独立证据。","Compare dot plots, Ks and tree annotations. Look for independent support for each interpretation."],
      ["不要凭单个峰值确定加倍事件或直接转换成年代。回看时请保留参考和参数。","A single peak cannot establish a duplication or its date. Retain references and settings."]],
    studio:[
      "绘图 图表 图片 植物科研案例库 专题 数据包 复现 SVG PDF BioChart plant cases study series editable chart plot recipe palette",
      ["自己的表格、植物科研案例库或复现 ZIP","Tables, plant cases or a plot ZIP"],
      ["如何从示例得到可修改的图？","How do I customize a plot?"],
      ["按作物或问题找案例。选研究专题可整组下载模拟表格，单图可用自己的表格替换。核对各列含义。","Search by crop or question. Choose a series for a full set of simulated tables, or replace a single input and check the mapping."],
      ["设置标题、配色和尺寸，重新绘制后保存 SVG 和复现 ZIP。","Set titles, colors and size. Render again and save the SVG and recipe ZIP."],
      ["复现包可能包含原始数据。仅分享图形时，可选 SVG 或报告。","Recipes may include source data. Use a figure or report to share a view."]],
    evidence:[
      "差异 基因证据 交集 联查 证据 candidate overlap DE evidence compare RNA gene",
      ["差异表，可附表达矩阵与家族成员","Differential results with optional expression and family data"],
      ["为什么某个基因没有进入交集？","Why is a gene missing from the intersection?"],
      ["在 GSE289280 野生型的三种拟合结果中检索基因，核对各方法的判定。","Search the GSE289280 WT results and check the call for each of the three fits."],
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
      const demo=PlantStudies.available&&["quality","assembly","pan","rna","network","family","panfamily"].includes(key);
      box.innerHTML=`<small>${W.section(W.parent(key))}</small><h3>${data.title}</h3>
        <p>${data.input}</p>${data.snippet?`${key==="quality"?"":`<small>${L("真实数据节选 · 仅示意列名和格式","Public data excerpt · column format only")}</small>`}<pre tabindex="0">${esc(data.snippet)}</pre>`:""}
        <ol>${data.steps.map(v=>`<li>${v}</li>`).join("")}</ol><aside>${data.note}</aside>
        <div>${demo?`<button data-try type="button">${L("打开真实案例","Try public data")}</button>`:""}
        ${W.jump(key,L("进入工具","Open tool")+" →")}</div>
        ${PlantStudies.citation(({rnaseq:"leaves",genefamily:"tcp"})[key]||key)}`;
      const test=box.querySelector("[data-try]");
      if(test)test.onclick=async()=>{
        modal.close();try{await Research.preview(key);}catch(e){toast(e.message);}
      };
      box.scrollTop=0;
    }
    nav.onclick=e=>{const b=e.target.closest("button");if(b)choose(b.dataset.pick);};
    choose(keys.includes(k)?k:"quality");
    nav.querySelector('[aria-pressed="true"]').scrollIntoView({block:"nearest",inline:"center"});
  }
  return {entry,show};
})();
