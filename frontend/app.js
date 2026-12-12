/* PhytoFlow v0.3.0 Frontend Controller — Zero-Bundler Vanilla ES
 * Implements:
 *   1. True ZH / EN i18n switch (localStorage persisted)
 *   2. Collapsible 68px icon rail + Light / Dark theme (white scientific plot canvas invariant)
 *   3. Progressive-disclosure <details> parameter drawers with live override pills
 *   4. Unified Plot Studio (RNA-seq 4 interactive plots + Gene Family 5-figure gallery + Lightbox zoom)
 *   5. In-app embedded HTML Report viewer + One-click Open Folder / Copy Path + Job search/filter
 *   6. Searchable, sortable, paginated DEG & ExPASy Table 1 explorer with "+ Highlight" bridge
 */

const I18N = {
  zh: {
    brand_sub: "植物多组学工作台 v0.5.1",
    nav_rnaseq: "转录组一键分析",
    nav_rnaseq_sub: "RNA-seq 全流程",
    nav_gf: "基因家族一键分析",
    nav_gf_sub: "家族鉴定与联动",
    nav_jobs: "任务监控与结果",
    nav_jobs_sub: "日志 · 报告 · 表格",
    nav_studio: "出版级图形画板",
    nav_studio_sub: "改图 · 画廊 · 矢量",
    nav_servers: "远程服务器管理",
    nav_servers_sub: "无 Root SSH 算力",
    nav_plugins: "插件扩展中心",
    nav_plugins_sub: "Plugin SDK v1",
    rna_title: "植物转录组一键全流程分析",
    rna_desc: "输入原始 FASTQ 或表达矩阵与植物参考基因组，自动完成前置体检、GFF3 清洗、定量、差异表达分析、非模式植物 GO/KEGG 富集与双语交互报告。",
    btn_preflight: "运行植物数据体检",
    btn_run_rna: "一键开始全流程",
    rna_sec1: "1. 核心数据与运行环境",
    rna_sec2: "2. 高级参数与植物前置体检",
    lbl_job_name: "项目名称",
    lbl_exec_mode: "计算引擎模式",
    opt_local_rna: "本机零配置模式 (免 WSL/Docker)",
    opt_remote_rna: "远程 Linux 服务器模式 (SSH · 无 root)",
    lbl_server_profile: "远程服务器节点",
    lbl_input_type: "数据输入类型",
    opt_rna_demo: "内置十字花科合成演示数据 (快速一键体验)",
    opt_rna_fastq: "原始测序数据 (Raw FASTQ + Genome + GFF3)",
    opt_rna_matrix: "基因表达矩阵 (Count Matrix + Sample Sheet)",
    lbl_ctrl: "对照组名称",
    lbl_trt: "处理组名称",
    lbl_fastq_dir: "原始 FASTQ 文件夹",
    ph_fastq_dir: "本地路径或远程服务器 /data/... 路径",
    lbl_genome_fa: "参考基因组 FASTA",
    lbl_gff: "基因注释 GFF3 / GTF",
    lbl_matrix: "基因表达 Count 矩阵 (TSV/CSV)",
    lbl_sample_sheet: "样本分组表 (CSV/TSV: sample, condition)",
    lbl_annot_table: "非模式植物 GO/KEGG 注释表 (可选)",
    lbl_upload_local: "自动将本地输入文件上传到远程服务器执行（填服务器已有路径请勿勾选）",
    btn_browse: "浏览",
    adv_params: "高级参数设置",
    lbl_aligner: "比对 / 定量引擎",
    lbl_de_method: "差异统计方法",
    lbl_threads: "最大线程数",
    lbl_clean_gff: "启用植物 GFF3 自动清洗（统一染色体命名并记录转录本区间来源）",
    lbl_resume: "启用断点续跑（跳过已完成步骤）",
    pf_title: "植物数据前置体检报告 (Pre-flight Validator)",
    pf_idle: "点击右上角「运行植物数据体检」核查基因组/GFF3/FASTQ 一致性，或直接启动一键分析。",
    gf_title: "植物基因家族一键分析",
    gf_desc: "输入参考基因组、GFF3 与 Pfam HMM（支持一键联动已完成转录组任务），全自动输出理化性质 Table 1、四合一结构联图、染色体定位、Ka/Ks、离线顺式元件与家族表达热图。",
    btn_run_gf: "一键运行基因家族全流程",
    gf_sec1: "1. 基因组与家族鉴定输入",
    gf_sec2: "2. 转录组原生联动与进化参数",
    opt_local_gf: "本机零配置模式 (5秒体验)",
    opt_remote_gf: "远程 Linux 服务器 (HMMER3 + MAFFT + FastTree)",
    lbl_input_source: "输入来源",
    opt_gf_demo: "内置 24 成员植物 WRKY 演示数据",
    opt_gf_custom: "自定义基因组 FASTA + GFF3 + Pfam HMM",
    lbl_gf_prefix: "家族命名前缀",
    lbl_hmm: "Pfam HMM 模型文件 (.hmm)",
    lbl_seed: "种子蛋白 FASTA (可选 BLAST 交叉验证)",
    lbl_link_rna: "一键联动已完成转录组任务 (可选)",
    opt_no_link: "不联动转录组（仅做静态基因家族分析）",
    lbl_link_tpm: "或手动指定外部 TPM 表达矩阵 (可选)",
    lbl_promoter: "启动子长度 (bp)",
    lbl_tree_method: "系统发育建树引擎",
    lbl_offline_cis: "启用内置离线植物顺式元件库（20 类激素/逆境/防御/光响应元件）",
    gf_deliverables_title: "一键自动产出清单",
    gf_deliverables_desc: "Table 1 理化性质表 · 四合一结构联图 · 染色体物理图 · 饱和感知 Ka/Ks 描述统计 · 离线顺式元件热图 · 联动转录组表达热图与双语 HTML 报告",
    jobs_title: "任务监控与结果浏览",
    jobs_desc: "一站式追踪任务进度与实时日志，窗口内直接预览双语 HTML 报告、搜索筛选差异基因 / Table 1，并一键直达输出目录与图形画板。",
    btn_refresh: "刷新列表",
    jobs_history: "任务历史",
    ph_search_jobs: "筛选任务名称或 ID...",
    flt_all: "全部",
    flt_gf: "基因家族",
    select_job: "选择一个任务查看详情",
    btn_stop: "停止任务",
    btn_open_folder: "打开目录",
    btn_copy_path: "复制路径",
    btn_goto_studio: "前往图形画板",
    btn_ext_report: "浏览器打开报告",
    tab_overview: "概览与实时日志",
    tab_report: "内嵌 HTML 报告",
    tab_deg: "差异基因 / 数据表速查",
    live_log: "实时运行日志",
    report_empty: "任务完成后，此处可直接预览完整离线双语 HTML 报告。",
    ph_search_gene: "搜索基因 ID (如 SAG12, WRKY75, AT5G)...",
    sort_asc: "升序",
    sort_desc: "降序",
    lbl_only_sig: "仅看显著 DEG",
    btn_prev: "上一页",
    btn_next: "下一页",
    studio_title: "出版级图形画板",
    studio_desc: "统一集成「任务专属改图」与「24 款离线生信通用绘图工坊」，支持拖拽上传 Excel/CSV/TSV、剪贴板粘贴、一键联动任务结果与可复现脚本导出。",
    btn_reattach: "重新连接",
    btn_replot: "应用参数并重新出图",
    studio_empty: "暂无已完成任务。请先在「转录组一键分析」或「基因家族一键分析」中完成任意任务（或切换至「生信通用绘图工坊」直接上传数据绘图）。",
    tab_job_figures: "任务专属改图 (Job Figures)",
    tab_biochart_gallery: "生信通用绘图工坊 (24 款离线工具)",
    btn_open_biochart: "在绘图工坊打开",
    ph_bc_search: "搜索 24 款生信绘图工具（如 火山图、热图、Venn、UpSet、桑基图、GWAS、云雨图）...",
    bc_back: "返回图表画廊",
    bc_dl_template: "下载模板 TSV",
    bc_render: "生成 / 更新出版图",
    bc_sec_data: "1. 数据输入（完全离线）",
    bc_in_demo: "植物示例",
    bc_in_upload: "上传文件",
    bc_in_paste: "Excel 粘贴",
    bc_in_job: "导入任务结果",
    bc_demo_hint: "一键载入与当前图种匹配的植物组学真实风格演示表并自动绘制，亦可下载标准模板后按列替换。",
    bc_load_demo: "重新加载示例并绘图",
    bc_drop_title: "点击选择或拖拽表格文件至此",
    bc_encoding: "字符编码",
    bc_sheet: "Excel 工作表",
    ph_bc_paste: "直接从 Excel / WPS 全选复制 (Ctrl+C) 后粘贴于此（支持制表符与逗号分隔）...",
    bc_parse_paste: "解析粘贴数据并绘图",
    bc_pick_job: "选择已完成 PhytoFlow 任务",
    bc_pick_artifact: "选择任务结果数据表",
    bc_import_job: "一键导入并自动映射",
    bc_data_preview: "数据表预览",
    bc_sec_mapping: "2. 智能列映射",
    bc_sec_style: "3. 统计参数与期刊出版样式",
    bc_title_opt: "自定义图标题 (留空自动)",
    bc_xlabel: "X 轴标题",
    bc_ylabel: "Y 轴标题",
    bc_width: "宽 (in)",
    bc_height: "高 (in)",
    bc_fontsize: "字号 (pt)",
    bc_canvas_ready: "出版级实时预览画布（纯白底 · AI 可编辑矢量）",
    bc_dl_repro: "复现脚本包",
    bc_canvas_empty: "正在准备预览画布...",
    bc_open_tool: "打开绘图 →",
    bc_select_all_num: "全选数值列",
    bc_clear_cols: "清空",
    bc_no_job_artifacts: "暂无已完成任务的可导入表格（请先运行一次 RNA-seq 或基因家族分析）",
    lbl_palette: "顶刊配色方案",
    lbl_topn: "热图 Top N 基因",
    lbl_highlight: "高亮基因 ID (逗号分隔)",
    srv_title: "远程 Linux 服务器管理",
    srv_desc: "配置实验室共享 Linux 服务器节点，一键探测 CPU、内存、实时负载、隔离 Conda 环境与安全线程上限。",
    srv_list_title: "已配置计算节点",
    srv_form_title: "新增 / 更新服务器配置",
    lbl_srv_name: "显示名称",
    lbl_srv_host: "主机 IP / Host",
    lbl_srv_user: "用户名",
    lbl_srv_alias: "SSH 别名 (可选)",
    lbl_srv_workdir: "远端工作目录",
    lbl_srv_conda: "Conda 根目录",
    lbl_srv_threads: "安全线程上限",
    btn_save_srv: "保存服务器配置",
    plg_title: "插件扩展中心",
    plg_desc: "所有分析模块均通过声明式 plugin.manifest.json 注册，便于课题组无缝扩展 WGCNA、共线性分析、代谢组联合与 BSA-seq 模块。",
    lb_fit: "适应窗口",
    // Dynamic strings
    no_jobs: "暂无任务记录，请先启动一次一键分析。",
    no_profiles: "暂无服务器配置，可在右侧添加实验室 Linux 服务器。",
    no_table_data: "当前任务暂无可浏览的结果表（请等待任务完成）。",
    btn_zoom: "放大",
    btn_highlight: "+ 高亮",
    btn_probe: "探针检测",
    kpi_genes: "定量基因",
    kpi_samples: "样本数",
    kpi_up: "显著上调",
    kpi_down: "显著下调",
    kpi_enrich: "富集条目 (FDR<0.05)",
    kpi_members: "鉴定家族成员",
    kpi_chroms: "分布染色体",
    kpi_dups: "串联 / 远距候选重复",
    kpi_kaks: "中位 Ka/Ks",
    kpi_gf_deg: "联动 DEG (Up/Down)",
    fig_volcano: "火山图 · Volcano Plot",
    fig_pca: "样本主成分分析 · PCA Plot",
    fig_heatmap: "差异基因聚类热图 · DEG Heatmap",
    fig_enrich: "GO / KEGG 富集气泡图 · Enrichment",
    fig_gf_4in1: "四合一联图 · 进化树 / 结构域 / Motif / 基因结构",
    fig_gf_chr: "染色体物理定位与串联重复簇",
    fig_gf_cis: "启动子离线顺式作用元件热图",
    fig_gf_kaks: "距离分类复制模式与 Ka/Ks 进化选择压力",
    fig_gf_expr: "原生联动转录组家族表达热图",
    toast_folder_opened: "已打开结果文件夹",
    toast_path_copied: "已复制结果目录路径到剪贴板",
    toast_added_hl: "已加入画板高亮基因列表：",
  },
  en: {
    brand_sub: "Plant Multi-Omics v0.5.1",
    nav_rnaseq: "One-Click RNA-seq",
    nav_rnaseq_sub: "Transcriptome Pipeline",
    nav_gf: "Gene Family Analysis",
    nav_gf_sub: "Mining & RNA Linkage",
    nav_jobs: "Jobs & Results",
    nav_jobs_sub: "Logs · Report · Tables",
    nav_studio: "Plot Studio",
    nav_studio_sub: "Replot · Gallery · SVG",
    nav_servers: "Remote Servers",
    nav_servers_sub: "Rootless SSH Compute",
    nav_plugins: "Plugin Center",
    nav_plugins_sub: "Plugin SDK v1",
    rna_title: "One-Click Plant RNA-seq Pipeline",
    rna_desc: "Provide raw FASTQ reads (or a count matrix) with a plant reference genome to automate pre-flight checks, GFF3 cleaning, quantification, differential expression, non-model GO/KEGG enrichment, and reporting.",
    btn_preflight: "Run Pre-flight Check",
    btn_run_rna: "Launch RNA-seq Pipeline",
    rna_sec1: "1. Core Inputs & Compute Mode",
    rna_sec2: "2. Advanced Options & Pre-flight Validator",
    lbl_job_name: "Project / Job Name",
    lbl_exec_mode: "Execution Mode",
    opt_local_rna: "Local Zero-Dep Mode (No WSL / Docker)",
    opt_remote_rna: "Remote Linux Server (Rootless OpenSSH)",
    lbl_server_profile: "Remote Server Profile",
    lbl_input_type: "Input Data Type",
    opt_rna_demo: "Built-in Brassicaceae Synthetic Demo (Instant Trial)",
    opt_rna_fastq: "Raw Sequencing Reads (FASTQ + Genome + GFF3)",
    opt_rna_matrix: "Expression Count Matrix + Sample Sheet",
    lbl_ctrl: "Control Group",
    lbl_trt: "Treatment Group",
    lbl_fastq_dir: "FASTQ Directory",
    ph_fastq_dir: "Local directory or remote /data/... path",
    lbl_genome_fa: "Reference Genome FASTA",
    lbl_gff: "Gene Annotation GFF3 / GTF",
    lbl_matrix: "Count Matrix (TSV / CSV)",
    lbl_sample_sheet: "Sample Sheet (CSV/TSV: sample, condition)",
    lbl_annot_table: "Non-model Plant GO/KEGG Table (Optional)",
    lbl_upload_local: "Upload local input files to remote server (uncheck for existing server paths)",
    btn_browse: "Browse",
    adv_params: "Advanced Parameters",
    lbl_aligner: "Quantification Engine",
    lbl_de_method: "Differential Expression Engine",
    lbl_threads: "Max Threads",
    lbl_clean_gff: "Auto-clean plant GFF3 (harmonize contigs and audit transcript intervals)",
    lbl_resume: "Enable checkpoint resume (skip completed steps)",
    pf_title: "Plant Genomics Pre-flight Validator",
    pf_idle: "Click 'Run Pre-flight Check' to audit FASTA/GFF3/FASTQ consistency or launch directly.",
    gf_title: "One-Click Plant Gene Family Analysis",
    gf_desc: "Provide genome FASTA, GFF3, and Pfam HMM (optionally linking a completed RNA-seq run) to generate ExPASy Table 1, 4-in-1 structure figure, chromosomal map, saturation-aware Ka/Ks, offline cis-elements, and linked expression heatmap.",
    btn_run_gf: "Launch Gene Family Pipeline",
    gf_sec1: "1. Genome & Family Identification Inputs",
    gf_sec2: "2. Native RNA-seq Linkage & Evolution Settings",
    opt_local_gf: "Local Zero-Dep Mode (5s Demo)",
    opt_remote_gf: "Remote Linux Server (HMMER3 + MAFFT + FastTree)",
    lbl_input_source: "Input Source",
    opt_gf_demo: "Built-in 24-Member Synthetic WRKY Demo",
    opt_gf_custom: "Custom Genome FASTA + GFF3 + Pfam HMM",
    lbl_gf_prefix: "Family Name Prefix",
    lbl_hmm: "Pfam HMM Profile (.hmm)",
    lbl_seed: "Seed Protein FASTA (Optional BLAST cross-check)",
    lbl_link_rna: "Link Completed PhytoFlow RNA-seq Job (Optional)",
    opt_no_link: "None (static gene family characterization only)",
    lbl_link_tpm: "Or specify external TPM matrix path (Optional)",
    lbl_promoter: "Promoter Length (bp)",
    lbl_tree_method: "Phylogeny Engine",
    lbl_offline_cis: "Enable offline plant cis-element scanner (20 canonical motifs)",
    gf_deliverables_title: "Automated Deliverables",
    gf_deliverables_desc: "ExPASy Table 1 · 4-in-1 Tree/Domain/Motif/Structure · Chromosomal Map · Saturation-Aware Ka/Ks · Offline Cis-Elements · Linked RNA-seq Expression Heatmap & HTML Report",
    jobs_title: "Jobs Monitor & Results Hub",
    jobs_desc: "Track live local and remote runs, preview interactive HTML reports in place, search DEGs or Table 1, and jump straight to outputs or Plot Studio.",
    btn_refresh: "Refresh",
    jobs_history: "Job History",
    ph_search_jobs: "Filter by job name or ID...",
    flt_all: "All",
    flt_gf: "Gene Family",
    select_job: "Select a job to inspect",
    btn_stop: "Cancel Job",
    btn_open_folder: "Open Folder",
    btn_copy_path: "Copy Path",
    btn_goto_studio: "Open in Studio",
    btn_ext_report: "Open in Browser",
    tab_overview: "Overview & Logs",
    tab_report: "Embedded Report",
    tab_deg: "DEG / Table 1 Explorer",
    live_log: "Live Execution Log",
    report_empty: "Once the job finishes, the offline interactive HTML report will render here.",
    ph_search_gene: "Search gene ID (e.g. SAG12, WRKY75, AT5G)...",
    sort_asc: "Asc",
    sort_desc: "Desc",
    lbl_only_sig: "Significant DEGs only",
    btn_prev: "Previous",
    btn_next: "Next",
    studio_title: "Publication Plot Studio",
    studio_desc: "Unified workspace combining Job Figures customization with a 24-tool offline BioChart Gallery (Excel/CSV/TSV upload, clipboard paste, job linkage, and reproducible vector exports).",
    btn_reattach: "Reconnect",
    btn_replot: "Apply & Re-render",
    studio_empty: "No completed jobs yet. Run an RNA-seq or Gene Family job, or switch to the BioChart Gallery tab to plot uploaded tables directly.",
    tab_job_figures: "Job Figures",
    tab_biochart_gallery: "BioChart Gallery (24 Offline Tools)",
    btn_open_biochart: "Open in BioChart",
    ph_bc_search: "Search 24 bio charts (Volcano, Heatmap, Venn, UpSet, Sankey, GWAS, Raincloud)...",
    bc_back: "Back to Gallery",
    bc_dl_template: "Template TSV",
    bc_render: "Render / Update",
    bc_sec_data: "1. Data Input (100% Offline)",
    bc_in_demo: "Plant Demo",
    bc_in_upload: "Upload File",
    bc_in_paste: "Paste Excel",
    bc_in_job: "From Job",
    bc_demo_hint: "Load a realistic plant multi-omics demo table for this chart or download the standard TSV template.",
    bc_load_demo: "Reload Demo & Plot",
    bc_drop_title: "Click or drop table file here",
    bc_encoding: "Encoding",
    bc_sheet: "Excel Sheet",
    ph_bc_paste: "Copy directly from Excel / WPS (Ctrl+C) and paste here (tab or comma delimited)...",
    bc_parse_paste: "Parse Pasted Data & Plot",
    bc_pick_job: "Completed PhytoFlow Job",
    bc_pick_artifact: "Result Table Artifact",
    bc_import_job: "Import & Auto-Map",
    bc_data_preview: "Data Table Preview",
    bc_sec_mapping: "2. Column Mapping",
    bc_sec_style: "3. Chart Options & Publication Style",
    bc_title_opt: "Custom Title (blank = auto)",
    bc_xlabel: "X-Axis Label",
    bc_ylabel: "Y-Axis Label",
    bc_width: "Width (in)",
    bc_height: "Height (in)",
    bc_fontsize: "Font (pt)",
    bc_canvas_ready: "Live Publication Canvas (White BG · Editable Vector)",
    bc_dl_repro: "Repro ZIP",
    bc_canvas_empty: "Preparing live publication canvas...",
    bc_open_tool: "Open Tool →",
    bc_select_all_num: "Select Numeric",
    bc_clear_cols: "Clear",
    bc_no_job_artifacts: "No completed job tables available yet (run RNA-seq or Gene Family first).",
    lbl_palette: "Journal Palette",
    lbl_topn: "Heatmap Top N",
    lbl_highlight: "Highlight Gene IDs (comma-separated)",
    srv_title: "Remote Linux Server Profiles",
    srv_desc: "Configure shared campus Linux servers (no root, no Docker) and probe CPU, RAM, load average, isolated Conda environments, and safe thread caps.",
    srv_list_title: "Configured Compute Nodes",
    srv_form_title: "Add / Update Server Profile",
    lbl_srv_name: "Display Name",
    lbl_srv_host: "Host / IP",
    lbl_srv_user: "Username",
    lbl_srv_alias: "SSH Alias (Optional)",
    lbl_srv_workdir: "Remote Work Directory",
    lbl_srv_conda: "Conda Root Path",
    lbl_srv_threads: "Max Thread Cap",
    btn_save_srv: "Save Server Profile",
    plg_title: "Plugin Extension Center",
    plg_desc: "Modules register via declarative plugin.manifest.json descriptors, ready for WGCNA, collinear synteny, metabolomics integration, and BSA-seq extensions.",
    lb_fit: "Fit",
    // Dynamic strings
    no_jobs: "No jobs yet. Launch an RNA-seq or Gene Family workflow to get started.",
    no_profiles: "No server profiles configured yet. Add a lab Linux server on the right.",
    no_table_data: "No interactive result table available for this job yet.",
    btn_zoom: "Zoom",
    btn_highlight: "+ Highlight",
    btn_probe: "Probe Node",
    kpi_genes: "Quantified Genes",
    kpi_samples: "Samples",
    kpi_up: "Upregulated",
    kpi_down: "Downregulated",
    kpi_enrich: "Enriched Terms (FDR<0.05)",
    kpi_members: "Family Members",
    kpi_chroms: "Chromosomes",
    kpi_dups: "Tandem / Distant Pairs",
    kpi_kaks: "Median Ka/Ks",
    kpi_gf_deg: "Linked DEGs (Up/Down)",
    fig_volcano: "Volcano Plot",
    fig_pca: "Sample PCA Plot",
    fig_heatmap: "Top DEG Clustered Heatmap",
    fig_enrich: "GO / KEGG Enrichment Bubble Plot",
    fig_gf_4in1: "4-in-1 Integrated Phylogeny, Domains, Motifs & Gene Structure",
    fig_gf_chr: "Chromosomal Distribution & Tandem Clusters",
    fig_gf_cis: "Offline Promoter Cis-Regulatory Elements",
    fig_gf_kaks: "Distance-Based Duplication Mode & Nei-Gojobori Ka/Ks",
    fig_gf_expr: "Native Linked RNA-seq Family Expression Heatmap",
    toast_folder_opened: "Opened job results folder",
    toast_path_copied: "Copied results path to clipboard",
    toast_added_hl: "Added to Plot Studio highlight list: ",
  },
};

const state = {
  lang: localStorage.getItem("phytoflow_lang") || "zh",
  theme: localStorage.getItem("phytoflow_theme") || "light",
  railCollapsed: localStorage.getItem("phytoflow_rail") === "1",
  profiles: [],
  jobs: [],
  selectedJobId: null,
  activeJobFilter: "all",
  activeSubtab: "overview",
  loadedReportJobId: null,
  tblPage: 1,
  tblTotal: 0,
  tblPageSize: 20,
  tblMode: "deg", // "deg" or "family"
  tblTimer: null,
  pollTimer: null,
  studioTab: "job", // "job" or "gallery"
};

const API_TOKEN = document.querySelector('meta[name="phytoflow-token"]')?.content || "";
const FILE_TOKEN = document.querySelector('meta[name="phytoflow-file-token"]')?.content || API_TOKEN;

function $(id) {
  return document.getElementById(id);
}

function t(key) {
  return (I18N[state.lang] && I18N[state.lang][key]) || I18N.en[key] || key;
}

function esc(val) {
  return String(val ?? "")
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&#39;");
}

function fileUrl(jobId, key, extraParams = {}) {
  const params = new URLSearchParams();
  if (FILE_TOKEN) params.set("token", FILE_TOKEN);
  for (const [k, v] of Object.entries(extraParams)) {
    params.set(k, String(v));
  }
  const qs = params.toString();
  return `/api/jobs/${encodeURIComponent(jobId)}/file/${encodeURIComponent(key)}${qs ? `?${qs}` : ""}`;
}

function toast(msg) {
  const el = $("toast");
  el.textContent = msg;
  el.classList.add("show");
  clearTimeout(toast._t);
  toast._t = setTimeout(() => el.classList.remove("show"), 3200);
}

async function api(url, opts = {}) {
  const baseHeaders = { "Content-Type": "application/json" };
  if (API_TOKEN) baseHeaders["X-PhytoFlow-Token"] = API_TOKEN;
  const res = await fetch(url, {
    ...opts,
    headers: { ...baseHeaders, ...(opts.headers || {}) },
  });
  const data = await res.json().catch(() => ({}));
  if (!res.ok) {
    throw new Error(data.detail || `HTTP ${res.status}`);
  }
  return data;
}

/* ---------------- THEME, RAIL & I18N ---------------- */

function applyTheme(theme) {
  state.theme = theme === "dark" ? "dark" : "light";
  document.documentElement.setAttribute("data-theme", state.theme);
  localStorage.setItem("phytoflow_theme", state.theme);
  $("icon-sun").style.display = state.theme === "dark" ? "block" : "none";
  $("icon-moon").style.display = state.theme === "dark" ? "none" : "block";
}

function applyRail(collapsed) {
  state.railCollapsed = Boolean(collapsed);
  $("app-shell").classList.toggle("sidebar-collapsed", state.railCollapsed);
  localStorage.setItem("phytoflow_rail", state.railCollapsed ? "1" : "0");
}

function applyLang(lang) {
  state.lang = lang === "en" ? "en" : "zh";
  document.documentElement.lang = state.lang === "zh" ? "zh-CN" : "en";
  localStorage.setItem("phytoflow_lang", state.lang);

  document.querySelectorAll(".lang-opt").forEach((b) => {
    b.classList.toggle("active", b.dataset.lang === state.lang);
  });
  document.querySelectorAll("[data-i18n]").forEach((el) => {
    const key = el.dataset.i18n;
    if (key) el.textContent = t(key);
  });
  document.querySelectorAll("[data-i18n-placeholder]").forEach((el) => {
    const key = el.dataset.i18nPlaceholder;
    if (key) el.placeholder = t(key);
  });
  document.querySelectorAll("[data-i18n-title]").forEach((el) => {
    const key = el.dataset.i18nTitle;
    if (key) el.title = t(key);
  });

  updateRnaAdvSummary();
  updateGfAdvSummary();
  if ($("view-jobs").classList.contains("active")) renderSelectedJob(true);
  if ($("view-studio").classList.contains("active")) {
    loadStudioPlots($("studio-job-select").value);
    if (window.BioCharts) window.BioCharts.onLangChange();
  }
  if ($("view-servers").classList.contains("active")) loadProfiles();
  if ($("view-plugins").classList.contains("active")) loadPlugins();
}

/* ---------------- PROGRESSIVE DISCLOSURE SUMMARIES ---------------- */

function updateRnaAdvSummary() {
  const alignerMap = { salmon: "Salmon", hisat2_featurecounts: "HISAT2+fC", kallisto: "Kallisto" };
  const deMap = { deseq2: "DESeq2", edger: "edgeR", py_nb: "Moderated t" };
  const a = $("inp-input-type").value === "matrix" ? "Counts" :
    $("inp-input-type").value === "demo" && $("inp-exec-mode").value === "local" ? "Demo k-mer" :
    alignerMap[$("inp-aligner").value] || $("inp-aligner").value;
  const d = deMap[$("inp-de-method").value] || $("inp-de-method").value;
  const lfc = $("inp-lfc").value || "1.0";
  const padj = $("inp-padj").value || "0.05";
  const thr = $("inp-threads").value || "4";
  const flags = [];
  if ($("inp-clean-gff").checked) flags.push("GFF-Clean");
  if ($("inp-resume").checked) flags.push("Resume");
  $("rna-adv-summary").textContent = `${a} · ${d} · |log2FC|≥${lfc} · FDR<${padj} · ${thr}T${flags.length ? " · " + flags.join(" · ") : ""}`;
}

function updateGfAdvSummary() {
  const treeMap = { fasttree: "FastTree", iqtree: "IQ-TREE", upgma_local: "UPGMA" };
  const tr = treeMap[$("gf-tree-method").value] || $("gf-tree-method").value;
  const ev = $("gf-evalue").value || "1e-5";
  const prom = $("gf-promoter").value || "2000";
  const thr = $("gf-threads").value || "4";
  const cis = $("gf-offline-cis").checked ? " · Offline Cis" : "";
  $("gf-adv-summary").textContent = `${tr} · E≤${ev} · ${prom}bp · ${thr}T${cis}`;
}

/* ---------------- NAVIGATION ---------------- */

function switchView(name) {
  document.querySelectorAll(".view").forEach((v) => v.classList.remove("active"));
  document.querySelectorAll(".nav-btn").forEach((b) => b.classList.remove("active"));
  const v = $(`view-${name}`);
  if (v) v.classList.add("active");
  const b = document.querySelector(`.nav-btn[data-view="${name}"]`);
  if (b) b.classList.add("active");

  if (name === "jobs") refreshJobs();
  if (name === "genefamily") refreshLinkedRnaSelector();
  if (name === "studio") {
    refreshStudioSelector();
    if (state.studioTab === "gallery" && window.BioCharts) {
      window.BioCharts.ensureInitialized();
    }
  }
  if (name === "servers") loadProfiles();
  if (name === "plugins") loadPlugins();
}

function switchStudioTab(tab) {
  state.studioTab = tab === "gallery" ? "gallery" : "job";
  document.querySelectorAll("#studio-mode-tabs .subtab").forEach((b) => {
    b.classList.toggle("active", b.dataset.studioTab === state.studioTab);
  });
  document.querySelectorAll("#view-studio > .subpanel").forEach((p) => {
    p.classList.toggle("active", p.id === `studio-panel-${state.studioTab}`);
  });
  const jobActs = $("studio-job-actions");
  if (jobActs) jobActs.style.display = state.studioTab === "job" ? "flex" : "none";
  if (state.studioTab === "gallery" && window.BioCharts) {
    window.BioCharts.ensureInitialized();
  }
}

function switchJobSubtab(tab) {
  state.activeSubtab = tab;
  document.querySelectorAll("#job-subtabs .subtab").forEach((b) => {
    b.classList.toggle("active", b.dataset.subtab === tab);
  });
  document.querySelectorAll("#view-jobs .subpanel").forEach((p) => {
    p.classList.toggle("active", p.id === `subpanel-${tab}`);
  });
  if (tab === "report") syncEmbeddedReport();
  if (tab === "table") loadExplorerTable(true);
}

/* ---------------- RNA-SEQ & GENE FAMILY FORMS ---------------- */

function limitMethods(id, allowed) {
  const select = $(id);
  for (const opt of select.options) opt.disabled = !allowed.includes(opt.value);
  if (!allowed.includes(select.value)) select.value = allowed[0];
}

function updateFormVisibility() {
  const mode = $("inp-exec-mode").value;
  const inputType = $("inp-input-type").value;
  const local = mode === "local";
  limitMethods("inp-aligner", local ? ["kallisto"] : ["salmon", "hisat2_featurecounts"]);
  limitMethods("inp-de-method", local ? ["py_nb"] : ["deseq2", "edger"]);
  $("inp-aligner").disabled = inputType === "matrix" || (local && inputType === "demo");
  $("inp-clean-gff").checked = true;
  $("inp-clean-gff").disabled = true;
  updateRnaAdvSummary();
  $("row-server-select").style.display = mode === "remote_ssh" ? "block" : "none";
  $("custom-paths-box").style.display = inputType === "demo" ? "none" : "block";
  $("row-fastq-dir").style.display = inputType === "fastq" ? "block" : "none";
  $("row-genome-fa").style.display = inputType === "fastq" ? "block" : "none";
  $("row-gff").style.display = inputType === "fastq" ? "block" : "none";
  $("row-matrix").style.display = inputType === "matrix" ? "block" : "none";
  $("row-upload-flag").style.display = mode === "remote_ssh" && inputType !== "demo" ? "flex" : "none";
}

function updateGfFormVisibility() {
  const mode = $("gf-exec-mode").value;
  const local = mode === "local";
  limitMethods("gf-input-type", local ? ["demo", "fastq"] : ["fastq"]);
  limitMethods("gf-tree-method", local ? ["upgma_local"] : ["fasttree", "iqtree"]);
  $("gf-seed").disabled = local;
  updateGfAdvSummary();
  const src = $("gf-input-type").value;
  $("gf-row-server").style.display = mode === "remote_ssh" ? "block" : "none";
  $("gf-custom-box").style.display = src === "demo" ? "none" : "block";
  $("gf-row-upload").style.display = mode === "remote_ssh" && src !== "demo" ? "flex" : "none";
}

function collectJobConfig() {
  return {
    job_name: $("inp-job-name").value.trim() || "Plant_RNAseq_Job",
    plugin_id: "plant-rnaseq",
    execution_mode: $("inp-exec-mode").value,
    input_type: $("inp-input-type").value,
    server_profile_id: $("inp-exec-mode").value === "remote_ssh" ? $("inp-server-profile").value || null : null,
    fastq_dir: $("inp-fastq-dir").value.trim(),
    genome_fasta: $("inp-genome-fa").value.trim(),
    annotation_gff: $("inp-gff").value.trim(),
    counts_matrix: $("inp-matrix").value.trim(),
    sample_sheet: $("inp-sample-sheet").value.trim(),
    annotation_table: $("inp-annot-table").value.trim(),
    control_group: $("inp-ctrl").value.trim() || "Control",
    treatment_group: $("inp-trt").value.trim() || "Treatment",
    aligner: $("inp-aligner").value,
    de_method: $("inp-de-method").value,
    log2fc_threshold: parseFloat($("inp-lfc").value || "1.0"),
    padj_threshold: parseFloat($("inp-padj").value || "0.05"),
    threads: parseInt($("inp-threads").value || "4", 10),
    auto_clean_gff: $("inp-clean-gff").checked,
    resume: $("inp-resume").checked,
    upload_local_inputs: $("inp-upload-local").checked,
  };
}

async function runPreflight() {
  const cfg = collectJobConfig();
  const box = $("preflight-box");
  box.innerHTML = `<div class="pf-title">${esc(t("pf_title"))}</div><div class="pf-body muted">...</div>`;
  try {
    const rep = await api("/api/preflight", {
      method: "POST",
      body: JSON.stringify({
        mode: cfg.execution_mode,
        upload_local_inputs: cfg.upload_local_inputs,
        control_group: cfg.control_group,
        treatment_group: cfg.treatment_group,
        input_type: cfg.input_type,
        fastq_dir: cfg.fastq_dir,
        genome_fasta: cfg.genome_fasta,
        annotation_gff: cfg.annotation_gff,
        counts_matrix: cfg.counts_matrix,
        sample_sheet: cfg.sample_sheet,
        auto_clean_gff: cfg.auto_clean_gff,
        threads: cfg.threads,
      }),
    });
    const sumText = state.lang === "en" ? rep.summary : rep.summary_zh;
    const itemsHtml = rep.checks
      .map((c) => {
        const title = state.lang === "en" ? c.title : c.title_zh || c.title;
        return `<div class="pf-item ${esc(c.severity)}"><strong>[${esc(c.severity.toUpperCase())}] ${esc(title)}</strong><div>${esc(c.detail)}</div>${c.suggestion ? `<div class="muted">${esc(c.suggestion)}</div>` : ""}</div>`;
      })
      .join("");
    box.innerHTML = `<div class="pf-title">${esc(sumText)}</div><div class="pf-body">${itemsHtml}</div>`;
  } catch (err) {
    box.innerHTML = `<div class="pf-item error">${esc(err.message)}</div>`;
  }
}

async function submitJob() {
  const cfg = collectJobConfig();
  try {
    const job = await api("/api/jobs", { method: "POST", body: JSON.stringify(cfg) });
    state.selectedJobId = job.job_id;
    state.activeSubtab = "overview";
    toast(`${job.job_id}`);
    switchView("jobs");
  } catch (err) {
    toast(`Error: ${err.message}`);
  }
}

async function refreshLinkedRnaSelector() {
  let jobs;
  try {
    jobs = await api("/api/jobs");
  } catch {
    // Preserve existing dropdown options & selection on transient fetch failure
    return;
  }
  state.jobs = jobs;
  const rnaDone = state.jobs.filter((j) => j.status === "completed" && j.config.plugin_id === "plant-rnaseq");
  const sel = $("gf-linked-rna");
  const cur = sel.value;
  sel.innerHTML =
    `<option value="">${esc(t("opt_no_link"))}</option>` +
    rnaDone
      .map((j) => `<option value="${esc(j.job_id)}">${esc(j.config.job_name)} (${esc(j.job_id)})</option>`)
      .join("");
  if (cur && rnaDone.some((j) => j.job_id === cur)) sel.value = cur;
}

async function submitGeneFamilyJob() {
  const mode = $("gf-exec-mode").value;
  const src = $("gf-input-type").value;
  const cfg = {
    job_name: $("gf-job-name").value.trim() || "Plant_GeneFamily_Job",
    plugin_id: "plant-gene-family",
    execution_mode: mode,
    input_type: src,
    server_profile_id: mode === "remote_ssh" ? $("gf-server-profile").value || null : null,
    genome_fasta: $("gf-genome-fa").value.trim(),
    annotation_gff: $("gf-gff").value.trim(),
    hmm_profile: $("gf-hmm").value.trim(),
    seed_protein_fasta: mode === "local" ? "" : $("gf-seed").value.trim(),
    family_prefix: $("gf-prefix").value.trim() || "Family",
    evalue: parseFloat($("gf-evalue").value || "1e-5"),
    promoter_bp: parseInt($("gf-promoter").value || "2000", 10),
    tree_method: $("gf-tree-method").value,
    threads: parseInt($("gf-threads").value || "4", 10),
    offline_cis_scan: $("gf-offline-cis").checked,
    linked_rnaseq_job_id: $("gf-linked-rna").value || "",
    linked_tpm_matrix: $("gf-linked-tpm").value.trim(),
    upload_local_inputs: $("gf-upload-local").checked,
  };
  try {
    const job = await api("/api/jobs", { method: "POST", body: JSON.stringify(cfg) });
    state.selectedJobId = job.job_id;
    state.activeSubtab = "overview";
    toast(`${job.job_id}`);
    switchView("jobs");
  } catch (err) {
    toast(`Error: ${err.message}`);
  }
}

/* ---------------- JOBS HUB, EMBEDDED REPORT & TABLE EXPLORER ---------------- */

function getFilteredJobs() {
  const q = ($("job-search")?.value || "").trim().toLowerCase();
  return state.jobs.filter((j) => {
    if (state.activeJobFilter !== "all" && j.config.plugin_id !== state.activeJobFilter) return false;
    if (q) {
      const hay = `${j.config.job_name} ${j.job_id} ${j.config.plugin_id}`.toLowerCase();
      if (!hay.includes(q)) return false;
    }
    return true;
  });
}

function renderJobsList() {
  const filtered = getFilteredJobs();
  $("jobs-count").textContent = String(filtered.length);
  const list = $("jobs-list");
  if (!filtered.length) {
    list.innerHTML = `<div class="empty-state">${esc(t("no_jobs"))}</div>`;
    return;
  }
  if (!state.selectedJobId || !filtered.some((j) => j.job_id === state.selectedJobId)) {
    state.selectedJobId = filtered[0].job_id;
  }
  list.innerHTML = filtered
    .map((j) => {
      const wf = j.config.plugin_id === "plant-gene-family" ? "Gene Family" : "RNA-seq";
      const md = j.config.execution_mode === "remote_ssh" ? "SSH" : "Local";
      return `
      <div class="job-item ${j.job_id === state.selectedJobId ? "active" : ""}" data-job="${esc(j.job_id)}">
        <div class="j-name">${esc(j.config.job_name)}</div>
        <div class="j-meta">
          <span>${esc(wf)} · ${esc(md)} · ${Number(j.progress_pct)}%</span>
          <span class="status-pill ${esc(j.status)}">${esc(j.status)}</span>
        </div>
      </div>`;
    })
    .join("");

  list.querySelectorAll(".job-item").forEach((el) => {
    el.onclick = () => {
      if (state.selectedJobId !== el.dataset.job) {
        state.selectedJobId = el.dataset.job;
        state.loadedReportJobId = null;
        state.tblPage = 1;
      }
      renderJobsList();
      renderSelectedJob(true);
    };
  });
}

async function refreshJobs() {
  try {
    state.jobs = await api("/api/jobs");
    renderJobsList();
    await renderSelectedJob(false);
  } catch (err) {
    console.error(err);
  }
}

function syncEmbeddedReport() {
  const job = state.jobs.find((j) => j.job_id === state.selectedJobId);
  const iframe = $("report-iframe");
  const empty = $("report-empty");
  if (!job || job.status !== "completed" || !job.outputs?.report_html) {
    iframe.style.display = "none";
    iframe.src = "about:blank";
    empty.style.display = "block";
    state.loadedReportJobId = null;
    return;
  }
  empty.style.display = "none";
  iframe.style.display = "block";
  if (state.loadedReportJobId !== job.job_id) {
    iframe.src = fileUrl(job.job_id, "report_html");
    state.loadedReportJobId = job.job_id;
  }
}

function configureExplorerSortOptions(isGeneFamily) {
  const sel = $("tbl-sort");
  const mode = isGeneFamily ? "family" : "deg";
  if (state.tblMode === mode && sel.options.length > 0) return;
  state.tblMode = mode;
  if (isGeneFamily) {
    sel.innerHTML = `
      <option value="family_name">Name</option>
      <option value="length_aa">Length (aa)</option>
      <option value="mw_kda">MW (kDa)</option>
      <option value="pi">pI</option>
      <option value="gravy">GRAVY</option>
    `;
    $("tbl-sig-wrap").style.display = "none";
  } else {
    sel.innerHTML = `
      <option value="padj">padj (FDR)</option>
      <option value="abs_lfc">|log2FC|</option>
      <option value="log2FoldChange">log2FC</option>
      <option value="baseMean">baseMean</option>
      <option value="gene_id">Gene ID</option>
    `;
    $("tbl-sig-wrap").style.display = "inline-flex";
  }
}

async function loadExplorerTable(resetPage = false) {
  const job = state.jobs.find((j) => j.job_id === state.selectedJobId);
  const thead = $("explorer-thead");
  const tbody = $("explorer-tbody");
  if (!job || job.status !== "completed") {
    thead.innerHTML = "";
    tbody.innerHTML = `<tr><td class="empty-state">${esc(t("no_table_data"))}</td></tr>`;
    $("tbl-meta").textContent = "";
    $("tbl-page-info").textContent = "0 / 0";
    return;
  }
  if (resetPage) state.tblPage = 1;

  const isGf = job.config.plugin_id === "plant-gene-family";
  configureExplorerSortOptions(isGf);

  const params = new URLSearchParams({
    q: ($("tbl-search").value || "").trim(),
    sort_by: $("tbl-sort").value,
    sort_dir: $("tbl-dir").value,
    page: String(state.tblPage),
    page_size: String(state.tblPageSize),
  });
  if (!isGf) {
    params.set("only_sig", $("tbl-only-sig").checked ? "true" : "false");
  }
  const endpoint = isGf
    ? `/api/jobs/${encodeURIComponent(job.job_id)}/family-table?${params}`
    : `/api/jobs/${encodeURIComponent(job.job_id)}/deg-preview?${params}`;

  try {
    const res = await api(endpoint);
    state.tblTotal = res.total || 0;
    const totalPages = Math.max(1, Math.ceil(state.tblTotal / state.tblPageSize));
    if (state.tblPage > totalPages) state.tblPage = totalPages;
    $("tbl-meta").textContent = `${state.tblTotal} / ${res.total_all ?? state.tblTotal}`;
    $("tbl-page-info").textContent = `${state.tblPage} / ${totalPages}`;
    $("tbl-prev").disabled = state.tblPage <= 1;
    $("tbl-next").disabled = state.tblPage >= totalPages;

    if (!res.rows || !res.rows.length) {
      thead.innerHTML = "";
      tbody.innerHTML = `<tr><td class="empty-state">${esc(t("no_table_data"))}</td></tr>`;
      return;
    }

    if (isGf) {
      thead.innerHTML = `<tr><th>Name</th><th>Gene ID</th><th>Chrom</th><th>AA</th><th>MW (kDa)</th><th>pI</th><th>GRAVY</th><th>Aliphatic</th></tr>`;
      tbody.innerHTML = res.rows
        .map(
          (r) => `<tr>
          <td><strong>${esc(r.family_name)}</strong></td>
          <td><code>${esc(r.gene_id)}</code></td>
          <td>${esc(r.chrom)}:${esc(r.start)}-${esc(r.end)} (${esc(r.strand)})</td>
          <td>${esc(r.length_aa)}</td>
          <td>${r.mw_kda != null ? Number(r.mw_kda).toFixed(2) : "-"}</td>
          <td>${r.pi != null ? Number(r.pi).toFixed(2) : "-"}</td>
          <td>${r.gravy != null ? Number(r.gravy).toFixed(3) : "-"}</td>
          <td>${r.aliphatic_index != null ? Number(r.aliphatic_index).toFixed(1) : "-"}</td>
        </tr>`
        )
        .join("");
    } else {
      thead.innerHTML = `<tr><th>Gene ID</th><th>baseMean</th><th>log2FC</th><th>padj (FDR)</th><th>Action</th></tr>`;
      tbody.innerHTML = res.rows
        .map((r) => {
          const lfc = r.log2FoldChange != null ? Number(r.log2FoldChange) : null;
          const padj = r.padj != null ? Number(r.padj) : null;
          const isSig = padj !== null && padj < 0.05 && lfc !== null && Math.abs(lfc) >= 1.0;
          const cls = isSig ? (lfc > 0 ? "up" : "down") : "ns";
          const lfcStr = lfc !== null ? `${lfc >= 0 ? "+" : ""}${lfc.toFixed(3)}` : "-";
          const padjStr = padj !== null ? padj.toExponential(2) : "-";
          const bmStr = r.baseMean != null ? Number(r.baseMean).toFixed(1) : "-";
          return `<tr>
            <td><code>${esc(r.gene_id)}</code></td>
            <td>${esc(bmStr)}</td>
            <td><span class="lfc-tag ${cls}">${esc(lfcStr)}</span></td>
            <td>${esc(padjStr)}</td>
            <td><button class="btn ghost xs" data-hl-gene="${esc(r.gene_id)}">${esc(t("btn_highlight"))}</button></td>
          </tr>`;
        })
        .join("");
      tbody.querySelectorAll("[data-hl-gene]").forEach((btn) => {
        btn.onclick = () => addGeneToStudioHighlight(btn.dataset.hlGene);
      });
    }
  } catch (err) {
    tbody.innerHTML = `<tr><td class="empty-state">${esc(err.message)}</td></tr>`;
  }
}

function addGeneToStudioHighlight(geneId) {
  const inp = $("st-highlight");
  const cur = inp.value
    .split(/[,;\s]+/)
    .map((s) => s.trim())
    .filter(Boolean);
  if (!cur.includes(geneId)) cur.push(geneId);
  inp.value = cur.join(", ");
  toast(`${t("toast_added_hl")}${geneId}`);
}

async function renderSelectedJob(forceReloadSubtabs = false) {
  const job = state.jobs.find((j) => j.job_id === state.selectedJobId);
  if (!job) return;
  $("detail-title").textContent = `${job.config.job_name} (${job.job_id})`;
  $("detail-meta").textContent = `Mode: ${job.config.execution_mode} · Plugin: ${job.config.plugin_id} · Status: ${job.status}${job.remote_pid ? ` · PID ${job.remote_pid}` : ""}`;
  $("detail-progress").style.width = `${job.progress_pct}%`;
  $("detail-pct").textContent = `${job.progress_pct}%`;

  const isDone = job.status === "completed";
  $("btn-reattach").style.display = job.remote_work_dir && ["failed", "running"].includes(job.status) ? "inline-flex" : "none";
  $("btn-cancel-job").style.display = job.status === "running" || job.status === "queued" ? "inline-flex" : "none";
  $("btn-open-folder").style.display = job.local_work_dir ? "inline-flex" : "none";
  $("btn-copy-path").style.display = job.local_work_dir ? "inline-flex" : "none";
  $("btn-goto-studio").style.display = isDone ? "inline-flex" : "none";

  const repLink = $("btn-open-report");
  if (isDone && job.outputs?.report_html) {
    repLink.style.display = "inline-flex";
    repLink.href = fileUrl(job.job_id, "report_html");
  } else {
    repLink.style.display = "none";
  }

  const m = job.summary_metrics || {};
  if (isDone && job.config.plugin_id === "plant-gene-family") {
    $("detail-kpis").innerHTML = `
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_members"))}</div><div class="k-v">${esc(m.family_members ?? "-")}</div></div>
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_chroms"))}</div><div class="k-v">${esc(m.chromosomes ?? "-")}</div></div>
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_dups"))}</div><div class="k-v">${esc(m.tandem_pairs ?? 0)} / ${esc(m.dispersed_pairs ?? m.dispersed_wgd_candidate_pairs ?? m.wgd_pairs ?? 0)}</div></div>
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_kaks"))}</div><div class="k-v">${m.median_kaks != null ? esc(Number(m.median_kaks).toFixed(3)) : "N/A"}</div></div>
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_gf_deg"))}</div><div class="k-v">${esc(m.family_deg_up ?? 0)} / ${esc(m.family_deg_down ?? 0)}</div></div>`;
  } else {
    $("detail-kpis").innerHTML = isDone
      ? `
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_genes"))}</div><div class="k-v">${esc(m.total_genes ?? "-")}</div></div>
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_samples"))}</div><div class="k-v">${esc(m.num_samples ?? "-")}</div></div>
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_up"))}</div><div class="k-v" style="color:var(--danger)">${esc(m.up_genes ?? 0)}</div></div>
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_down"))}</div><div class="k-v" style="color:var(--info)">${esc(m.down_genes ?? 0)}</div></div>
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_enrich"))}</div><div class="k-v">${esc(m.enriched_terms_fdr05 ?? 0)}</div></div>`
      : "";
  }

  $("detail-steps").innerHTML = (job.steps || [])
    .map(
      (s) => `
      <div class="step-chip ${esc(s.status)}">
        <strong>${esc(s.name)}</strong><br/>
        <span class="muted">${esc(s.status)}${s.message ? " · " + esc(s.message) : ""}</span>
      </div>`
    )
    .join("");

  const logRes = await api(`/api/jobs/${encodeURIComponent(job.job_id)}/logs?tail=160`).catch(() => ({ logs: "" }));
  const pre = $("detail-logs");
  pre.textContent = logRes.logs || (job.error ? `ERROR: ${job.error}` : "...");
  pre.scrollTop = pre.scrollHeight;

  if (state.activeSubtab === "report" && (forceReloadSubtabs || state.loadedReportJobId !== job.job_id)) {
    syncEmbeddedReport();
  }
  if (state.activeSubtab === "table" && forceReloadSubtabs) {
    loadExplorerTable(true);
  }
}

async function copyText(str) {
  try {
    await navigator.clipboard.writeText(str);
  } catch {
    const ta = document.createElement("textarea");
    ta.value = str;
    document.body.appendChild(ta);
    ta.select();
    document.execCommand("copy");
    ta.remove();
  }
}

async function openSelectedJobFolder(copyOnly = false) {
  if (!state.selectedJobId) return;
  try {
    if (copyOnly) {
      const job = state.jobs.find((j) => j.job_id === state.selectedJobId);
      const p = job?.local_work_dir ? `${job.local_work_dir}/results` : "";
      if (p) {
        await copyText(p);
        toast(`${t("toast_path_copied")}: ${p}`);
      }
      return;
    }
    const res = await api(`/api/jobs/${encodeURIComponent(state.selectedJobId)}/open-folder`, { method: "POST" });
    if (res.opened) {
      toast(`${t("toast_folder_opened")}: ${res.path}`);
    } else {
      await copyText(res.path);
      toast(`${t("toast_path_copied")}: ${res.path}`);
    }
  } catch (err) {
    toast(`Error: ${err.message}`);
  }
}

/* ---------------- UNIFIED PLOT STUDIO (RNA-SEQ + GENE FAMILY) & LIGHTBOX ---------------- */

const RNA_FIG_SPECS = [
  { titleKey: "fig_volcano", png: "volcano_png", svg: "volcano_svg", span2: false },
  { titleKey: "fig_pca", png: "pca_png", svg: "pca_svg", span2: false },
  { titleKey: "fig_heatmap", png: "heatmap_png", svg: "heatmap_svg", span2: false },
  { titleKey: "fig_enrich", png: "enrichment_png", svg: "enrichment_svg", span2: false },
];

const GF_FIG_SPECS = [
  { titleKey: "fig_gf_4in1", png: "four_in_one_png", svg: "four_in_one_svg", span2: true },
  { titleKey: "fig_gf_expr", png: "linked_expr_png", svg: "linked_expr_svg", span2: false },
  { titleKey: "fig_gf_kaks", png: "kaks_png", svg: "kaks_svg", span2: false },
  { titleKey: "fig_gf_chr", png: "chromosome_png", svg: "chromosome_svg", span2: false },
  { titleKey: "fig_gf_cis", png: "cis_png", svg: "cis_svg", span2: false },
];

async function refreshStudioSelector() {
  state.jobs = await api("/api/jobs").catch(() => []);
  const completed = state.jobs.filter((j) => j.status === "completed");
  const sel = $("studio-job-select");
  if (!completed.length) {
    sel.innerHTML = `<option value="">--</option>`;
    $("studio-empty").style.display = "block";
    $("studio-rna-controls").style.display = "none";
    $("btn-replot").style.display = "none";
    $("studio-plots").innerHTML = "";
    return;
  }
  $("studio-empty").style.display = "none";
  sel.innerHTML = completed
    .map((j) => {
      const tag = j.config.plugin_id === "plant-gene-family" ? "[Gene Family]" : "[RNA-seq]";
      return `<option value="${esc(j.job_id)}">${esc(tag)} ${esc(j.config.job_name)} (${esc(j.job_id)})</option>`;
    })
    .join("");
  if (state.selectedJobId && completed.some((j) => j.job_id === state.selectedJobId)) {
    sel.value = state.selectedJobId;
  }
  loadStudioPlots(sel.value);
}

function loadStudioPlots(jobId) {
  const job = state.jobs.find((j) => j.job_id === jobId);
  const grid = $("studio-plots");
  if (!job) {
    grid.innerHTML = "";
    return;
  }
  const isGf = job.config.plugin_id === "plant-gene-family";
  $("studio-rna-controls").style.display = isGf ? "none" : "block";
  $("btn-replot").style.display = isGf ? "none" : "inline-flex";

  const specs = (isGf ? GF_FIG_SPECS : RNA_FIG_SPECS).filter((sp) => job.outputs && job.outputs[sp.png]);
  const ts = Date.now();
  grid.innerHTML = specs
    .map((sp) => {
      const title = t(sp.titleKey);
      const pngSrc = fileUrl(job.job_id, sp.png, { t: ts });
      const pngDl = fileUrl(job.job_id, sp.png, { download: 1 });
      const svgDl = fileUrl(job.job_id, sp.svg, { download: 1 });
      return `
      <div class="card plot-card ${sp.span2 ? "span-2" : ""}">
        <div class="plot-head">
          <span>${esc(title)}</span>
          <div class="plot-actions">
            <button class="btn ghost xs" data-zoom-src="${esc(pngSrc)}" data-zoom-title="${esc(title)}" data-zoom-svg="${esc(svgDl)}" data-zoom-png="${esc(pngDl)}">${esc(t("btn_zoom"))}</button>
            <a class="btn ghost xs" href="${esc(pngDl)}" download>PNG</a>
            <a class="btn primary xs" href="${esc(svgDl)}" download>SVG</a>
          </div>
        </div>
        <div class="plot-canvas" data-zoom-src="${esc(pngSrc)}" data-zoom-title="${esc(title)}" data-zoom-svg="${esc(svgDl)}" data-zoom-png="${esc(pngDl)}">
          <img class="plot-img" src="${esc(pngSrc)}" alt="${esc(title)}" loading="lazy" />
        </div>
      </div>`;
    })
    .join("");

  grid.querySelectorAll("[data-zoom-src]").forEach((el) => {
    el.onclick = () => openLightbox(el.dataset.zoomTitle, el.dataset.zoomSrc, el.dataset.zoomSvg, el.dataset.zoomPng);
  });
}

function openLightbox(title, src, svgHref, pngHref) {
  $("lb-title").textContent = title;
  const img = $("lb-img");
  img.src = src;
  img.style.width = "auto";
  img.style.maxWidth = "100%";
  $("lb-dl-svg").href = svgHref;
  $("lb-dl-png").href = pngHref;
  const modal = $("lightbox-modal");
  modal.classList.add("open");
  modal.setAttribute("aria-hidden", "false");
}

function closeLightbox() {
  const modal = $("lightbox-modal");
  modal.classList.remove("open");
  modal.setAttribute("aria-hidden", "true");
}

async function replotSelected() {
  const jobId = $("studio-job-select").value;
  if (!jobId) return;
  const highlight = $("st-highlight")
    .value.split(/[,;\s]+/)
    .map((s) => s.trim())
    .filter(Boolean);
  try {
    toast("Re-rendering SVG/PNG...");
    await api(`/api/jobs/${encodeURIComponent(jobId)}/replot`, {
      method: "POST",
      body: JSON.stringify({
        log2fc_threshold: parseFloat($("st-lfc").value || "1.0"),
        padj_threshold: parseFloat($("st-padj").value || "0.05"),
        palette: $("st-palette").value,
        top_n_heatmap: parseInt($("st-topn").value || "30", 10),
        highlight_genes: highlight,
      }),
    });
    state.loadedReportJobId = null;
    loadStudioPlots(jobId);
    toast("Plots & HTML report updated!");
  } catch (err) {
    toast(`Error: ${err.message}`);
  }
}

/* ---------------- SERVERS & PLUGINS ---------------- */

async function loadProfiles() {
  state.profiles = await api("/api/profiles").catch(() => []);
  const optsHtml = state.profiles.length
    ? state.profiles.map((p) => `<option value="${esc(p.id)}">${esc(p.name)} (${esc(p.host)})</option>`).join("")
    : `<option value="">--</option>`;
  $("inp-server-profile").innerHTML = optsHtml;
  if ($("gf-server-profile")) $("gf-server-profile").innerHTML = optsHtml;

  const box = $("profiles-list");
  if (!state.profiles.length) {
    box.innerHTML = `<div class="empty-state">${esc(t("no_profiles"))}</div>`;
    return;
  }
  box.innerHTML = state.profiles
    .map(
      (p) => `
    <div class="profile-card">
      <div class="profile-head">
        <strong>${esc(p.name)}</strong>
        <button class="btn secondary small" data-probe="${esc(p.id)}">${esc(t("btn_probe"))}</button>
      </div>
      <div class="small-text muted">${esc(p.user)}@${esc(p.host)} ${p.ssh_alias ? `(alias: ${esc(p.ssh_alias)})` : ""} · Max ${esc(p.max_threads)}T</div>
      <div class="small-text muted">Work: <code>${esc(p.remote_work_root)}</code> · Conda: <code>${esc(p.rna_env)}</code> / <code>${esc(p.r_env)}</code> / <code>${esc(p.gf_env)}</code></div>
      <div class="probe-box" id="probe-${esc(p.id)}" style="display:none;"></div>
    </div>`
    )
    .join("");

  box.querySelectorAll("[data-probe]").forEach((btn) => {
    btn.onclick = () => probeProfile(btn.dataset.probe);
  });
}

async function probeProfile(profileId) {
  const out = $(`probe-${profileId}`);
  out.style.display = "block";
  out.textContent = "Probing remote SSH & Conda environments...";
  try {
    const res = await api(`/api/profiles/${encodeURIComponent(profileId)}/probe`, { method: "POST" });
    if (!res.ok) {
      out.innerHTML = `<span style="color:var(--danger)">Failed: ${esc(res.error)}</span>`;
      return;
    }
    const toolList = Object.entries(res.tools || {})
      .map(([k, v]) => `${k}: ${v ? "OK" : "missing"}`)
      .join(" · ");
    out.innerHTML = `
      <div><strong>${esc(res.hostname)}</strong> · CPU ${esc(res.cpus)} cores (load ${esc(res.load_1m)}) · RAM ${esc(res.mem_avail_gb)}/${esc(res.mem_total_gb)} GB · Disk ${esc(res.disk_free_gb)} GB free</div>
      <div class="muted">Safe Threads: <strong>${esc(res.safe_recommended_threads)}</strong> · ${esc(toolList)}</div>`;
  } catch (err) {
    out.textContent = `Error: ${err.message}`;
  }
}

async function saveProfile() {
  const profile = {
    id: $("srv-id").value.trim() || `node-${Date.now()}`,
    name: $("srv-name").value.trim() || "Lab Linux Node",
    host: $("srv-host").value.trim(),
    user: $("srv-user").value.trim(),
    ssh_alias: $("srv-alias").value.trim() || null,
    remote_work_root: $("srv-workdir").value.trim(),
    conda_base: $("srv-conda").value.trim(),
    rna_env: $("srv-rna-env").value.trim(),
    r_env: $("srv-r-env").value.trim(),
    gf_env: $("srv-gf-env").value.trim() || "phytoflow_gf",
    max_threads: parseInt($("srv-threads").value || "8", 10),
  };
  if (!profile.host || !profile.user) return toast("Host & Username required");
  try {
    await api("/api/profiles", { method: "POST", body: JSON.stringify(profile) });
    toast("Server profile saved");
    loadProfiles();
  } catch (err) {
    toast(`Error: ${err.message}`);
  }
}

async function loadPlugins() {
  const plugins = await api("/api/plugins").catch(() => []);
  const box = $("plugins-list");
  box.innerHTML = plugins
    .map(
      (p) => `
    <div class="card plugin-card">
      <div class="profile-head">
        <h3>${esc(state.lang === "en" ? p.name : p.name_zh || p.name)}</h3>
        <span class="badge ${p.status === "ready" ? "" : "planned"}">${esc(p.status.toUpperCase())} · v${esc(p.version)}</span>
      </div>
      <div class="muted small-text">${esc(p.description)}</div>
      <ul>${(p.steps || []).map((s) => `<li><strong>${esc(s.name)}</strong> (${esc(s.id)})</li>`).join("")}</ul>
    </div>`
    )
    .join("");
}

function bindFilePickers() {
  document.querySelectorAll("[data-pick-file]").forEach((btn) => {
    btn.onclick = async () => {
      if (window.pywebview?.api?.pick_file) {
        const p = await window.pywebview.api.pick_file();
        if (p) $(btn.dataset.pickFile).value = p;
      } else {
        toast("Native file dialog available in desktop window; paste path directly in browser mode.");
      }
    };
  });
  document.querySelectorAll("[data-pick-dir]").forEach((btn) => {
    btn.onclick = async () => {
      if (window.pywebview?.api?.pick_directory) {
        const p = await window.pywebview.api.pick_directory();
        if (p) $(btn.dataset.pickDir).value = p;
      } else {
        toast("Native folder dialog available in desktop window; paste path directly in browser mode.");
      }
    };
  });
}

/* ---------------- BOOTSTRAP ---------------- */

async function init() {
  applyTheme(state.theme);
  applyRail(state.railCollapsed);
  applyLang(state.lang);

  document.querySelectorAll(".nav-btn").forEach((b) => {
    b.onclick = () => switchView(b.dataset.view);
  });
  document.querySelectorAll(".lang-opt").forEach((b) => {
    b.onclick = () => applyLang(b.dataset.lang);
  });
  $("btn-toggle-theme").onclick = () => applyTheme(state.theme === "dark" ? "light" : "dark");
  $("btn-toggle-rail").onclick = () => applyRail(!state.railCollapsed);

  $("inp-exec-mode").onchange = updateFormVisibility;
  $("inp-input-type").onchange = updateFormVisibility;
  $("gf-exec-mode").onchange = updateGfFormVisibility;
  $("gf-input-type").onchange = updateGfFormVisibility;

  // Live override summaries in <details> drawers
  ["inp-aligner", "inp-de-method", "inp-lfc", "inp-padj", "inp-threads", "inp-clean-gff", "inp-resume"].forEach((id) => {
    $(id).addEventListener("change", updateRnaAdvSummary);
    $(id).addEventListener("input", updateRnaAdvSummary);
  });
  ["gf-tree-method", "gf-evalue", "gf-promoter", "gf-threads", "gf-offline-cis"].forEach((id) => {
    $(id).addEventListener("change", updateGfAdvSummary);
    $(id).addEventListener("input", updateGfAdvSummary);
  });

  $("btn-preflight").onclick = runPreflight;
  $("btn-run-job").onclick = submitJob;
  $("btn-run-gf").onclick = submitGeneFamilyJob;
  $("btn-refresh-jobs").onclick = refreshJobs;
  $("btn-save-profile").onclick = saveProfile;
  $("btn-replot").onclick = replotSelected;
  $("studio-job-select").onchange = (e) => loadStudioPlots(e.target.value);

  // Jobs search, filters, subtabs & actions
  $("job-search").addEventListener("input", () => renderJobsList());
  document.querySelectorAll("#job-filters .chip").forEach((c) => {
    c.onclick = () => {
      state.activeJobFilter = c.dataset.filter;
      document.querySelectorAll("#job-filters .chip").forEach((x) => x.classList.toggle("active", x === c));
      renderJobsList();
    };
  });
  document.querySelectorAll("#job-subtabs .subtab").forEach((b) => {
    b.onclick = () => switchJobSubtab(b.dataset.subtab);
  });

  $("btn-open-folder").onclick = () => openSelectedJobFolder(false);
  $("btn-copy-path").onclick = () => openSelectedJobFolder(true);
  $("btn-goto-studio").onclick = () => {
    switchStudioTab("job");
    switchView("studio");
  };
  document.querySelectorAll("#studio-mode-tabs .subtab").forEach((b) => {
    b.onclick = () => switchStudioTab(b.dataset.studioTab);
  });
  $("btn-open-table-biochart").onclick = () => {
    const job = state.jobs.find((j) => j.job_id === state.selectedJobId);
    if (!job || job.status !== "completed") return toast(t("no_table_data"));
    const isGf = job.config.plugin_id === "plant-gene-family";
    const artifact = isGf ? "physicochemical_table.tsv" : "deg_results.tsv";
    const chartId = isGf ? "hist_kde" : "volcano_plot";
    switchView("studio");
    switchStudioTab("gallery");
    if (window.BioCharts) {
      window.BioCharts.openWithJobArtifact(job.job_id, artifact, chartId);
    }
  };
  $("btn-reattach").onclick = async () => {
    if (!state.selectedJobId) return;
    try {
      await api("/api/jobs/" + encodeURIComponent(state.selectedJobId) + "/reattach", {method: "POST"});
      await refreshJobs();
    } catch (err) { toast(err.message); }
  };
  $("btn-cancel-job").onclick = async () => {
    if (!state.selectedJobId) return;
    try {
      const result = await api("/api/jobs/" + encodeURIComponent(state.selectedJobId) + "/cancel", {method: "POST"});
      toast(result.status === "cancelled" ? (state.lang === "en" ? "Cancelled" : "已取消") :
        (state.lang === "en" ? "Cancellation not confirmed. Check the job log." : "未确认停止，请查看任务日志。"));
    } catch (err) { toast(err.message); }
    refreshJobs();
  };

  // Explorer controls
  $("tbl-search").addEventListener("input", () => {
    clearTimeout(state.tblTimer);
    state.tblTimer = setTimeout(() => loadExplorerTable(true), 220);
  });
  $("tbl-sort").onchange = () => loadExplorerTable(true);
  $("tbl-dir").onchange = () => loadExplorerTable(true);
  $("tbl-only-sig").onchange = () => loadExplorerTable(true);
  $("tbl-prev").onclick = () => {
    if (state.tblPage > 1) {
      state.tblPage -= 1;
      loadExplorerTable(false);
    }
  };
  $("tbl-next").onclick = () => {
    state.tblPage += 1;
    loadExplorerTable(false);
  };

  // Lightbox controls
  $("lb-close").onclick = closeLightbox;
  $("lightbox-modal").onclick = (e) => {
    if (e.target === $("lightbox-modal")) closeLightbox();
  };
  document.addEventListener("keydown", (e) => {
    if (e.key === "Escape") closeLightbox();
  });
  $("lb-zoom-fit").onclick = () => {
    $("lb-img").style.width = "auto";
    $("lb-img").style.maxWidth = "100%";
  };
  $("lb-zoom-125").onclick = () => {
    $("lb-img").style.maxWidth = "none";
    $("lb-img").style.width = "125%";
  };
  $("lb-zoom-160").onclick = () => {
    $("lb-img").style.maxWidth = "none";
    $("lb-img").style.width = "160%";
  };

  bindFilePickers();
  updateFormVisibility();
  updateGfFormVisibility();
  updateRnaAdvSummary();
  updateGfAdvSummary();

  try {
    const h = await api("/api/health");
    $("health-pill").textContent = `${h.app} v${h.version} · Ready`;
  } catch {
    $("health-pill").textContent = "API Offline";
  }

  await loadProfiles();
  await refreshLinkedRnaSelector();

  state.pollTimer = setInterval(() => {
    if ($("view-jobs").classList.contains("active")) {
      refreshJobs();
    }
  }, 3000);
}

window.addEventListener("DOMContentLoaded", init);
