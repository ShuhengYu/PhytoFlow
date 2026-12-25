/* PhytoFlow Frontend Controller — Zero-Bundler Vanilla ES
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
    brand_sub: "植物多组学工作台",
    nav_home: "研究首页",
    nav_research: "基因组分析",
    nav_pan: "泛基因组",
    nav_panfamily: "泛基因家族",
    nav_story: "研究报告",
    placement: "运行规划",
    find: "查找工具",
    basket: "报告",
    back: "返回",
    rna_multi: "多处理比较",
    rna_net: "WGCNA 共表达网络",
    gf_multi: "多物种家族",
    gf_pan: "泛基因家族",
    nav_rnaseq: "转录组分析",
    nav_gf: "基因家族分析",
    nav_jobs: "任务与结果",
    nav_evidence: "基因证据",
    nav_evolution: "比较进化",
    bc_reopen: "打开复现 ZIP",
    bc_recent: "本次会话的最近绘图",
    nav_studio: "绘图工坊",
    nav_servers: "服务器",
    nav_plugins: "插件中心",
    rna_title: "转录组分析",
    rna_desc: "从原始读段或基因计数矩阵开始，比较两组样本的表达差异。",
    btn_preflight: "数据预检",
    btn_run_rna: "开始分析",
    rna_sec1: "项目与数据",
    rna_sec2: "分析参数",
    lbl_job_name: "项目名称",
    lbl_exec_mode: "运行环境",
    opt_local_rna: "本机运行",
    opt_remote_rna: "远程 SSH",
    lbl_server_profile: "远程服务器节点",
    lbl_input_type: "输入数据",
    opt_rna_demo: "拟南芥叶片",
    opt_rna_fastq: "原始 FASTQ",
    opt_rna_matrix: "计数矩阵",
    lbl_ctrl: "对照组",
    lbl_trt: "处理组",
    lbl_fastq_dir: "原始 FASTQ 文件夹",
    ph_fastq_dir: "本地路径或远程服务器 /data/... 路径",
    lbl_genome_fa: "参考基因组 FASTA",
    lbl_gff: "基因注释 GFF3 / GTF",
    lbl_matrix: "基因表达 Count 矩阵 (TSV/CSV)",
    lbl_sample_sheet: "样本分组表 (CSV/TSV: sample, condition)",
    lbl_annot_table: "非模式植物 GO/KEGG 注释表 (可选)",
    lbl_upload_local: "自动将本地输入文件上传到远程服务器执行（填服务器已有路径请勿勾选）",
    btn_browse: "浏览",
    adv_params: "调整参数",
    lbl_aligner: "比对 / 定量引擎",
    lbl_de_method: "差异统计方法",
    lbl_threads: "最大线程数",
    lbl_clean_gff: "启用植物 GFF3 自动清洗（统一染色体命名并记录转录本区间来源）",
    lbl_resume: "启用断点续跑（跳过已完成步骤）",
    pf_title: "数据预检",
    pf_idle: "开始前可检查输入文件、样本分组和参考注释。",
    gf_title: "基因家族分析",
    gf_desc: "鉴定家族成员，分析基因结构与进化关系，可关联转录组结果。",
    btn_run_gf: "开始分析",
    gf_sec1: "项目与数据",
    gf_sec2: "表达联动与参数",
    opt_local_gf: "本机运行",
    opt_remote_gf: "远程 SSH",
    lbl_input_source: "输入来源",
    opt_gf_demo: "拟南芥 TCP",
    opt_gf_custom: "自定义数据",
    lbl_gf_prefix: "家族命名前缀",
    lbl_hmm: "Pfam HMM 模型文件 (.hmm)",
    lbl_seed: "种子蛋白 FASTA (可选 BLAST 交叉验证)",
    lbl_link_rna: "关联转录组任务（可选）",
    opt_no_link: "不关联任务",
    lbl_link_tpm: "或选择外部表达矩阵（TPM／CPM）",
    lbl_promoter: "启动子长度 (bp)",
    lbl_tree_method: "系统发育建树引擎",
    lbl_offline_cis: "启用内置离线植物顺式元件库（20 类激素/逆境/防御/光响应元件）",
    gf_deliverables_title: "预期输出",
    gf_deliverables_desc: "成员理化性质表、基因结构图、染色体定位和 Ka/Ks 统计。关联表达数据后可查看热图。",
    jobs_title: "任务与结果",
    jobs_desc: "跟踪运行进度，查看日志、交互报告和结果表。",
    btn_refresh: "刷新",
    jobs_history: "任务历史",
    ph_search_jobs: "筛选任务名称或 ID...",
    flt_all: "全部",
    flt_gf: "基因家族",
    select_job: "选择一个任务查看详情",
    btn_stop: "停止任务",
    btn_open_folder: "打开目录",
    btn_copy_path: "复制路径",
    btn_goto_studio: "在工坊改图",
    btn_ext_report: "浏览器打开报告",
    tab_overview: "概览与日志",
    tab_report: "分析报告",
    tab_deg: "结果表",
    live_log: "实时运行日志",
    report_empty: "任务完成后，此处可直接预览完整离线双语 HTML 报告。",
    ph_search_gene: "搜索基因 ID (如 SAG12, WRKY75, AT5G)...",
    sort_asc: "升序",
    sort_desc: "降序",
    lbl_only_sig: "仅看显著 DEG",
    btn_prev: "上一页",
    btn_next: "下一页",
    studio_title: "绘图工坊",
    studio_desc: "用示例、自己的表格或分析结果绘图，支持导出 SVG、PDF 和 PNG。",
    btn_reattach: "重新连接",
    btn_replot: "重新绘图",
    studio_empty: "暂无已完成的分析。可在图表库直接使用示例或自己的表格。",
    tab_job_figures: "任务图件",
    tab_biochart_gallery: "图表库",
    btn_open_biochart: "在绘图工坊打开",
    ph_bc_search: "搜索图表、用途或关键词",
    bc_back: "返回图表库",
    bc_dl_template: "下载模板",
    bc_render: "更新图形",
    bc_sec_data: "输入数据",
    bc_in_demo: "模拟示例",
    bc_in_upload: "我的文件",
    bc_in_paste: "Excel 粘贴",
    bc_in_job: "导入任务结果",
    bc_demo_hint: "已载入示例表，可下载模板后替换自己的数据。",
    bc_load_demo: "用模拟模板绘图",
    bc_drop_title: "点击选择或拖拽表格文件至此",
    bc_encoding: "字符编码",
    bc_sheet: "Excel 工作表",
    ph_bc_paste: "直接从 Excel / WPS 全选复制 (Ctrl+C) 后粘贴于此（支持制表符与逗号分隔）...",
    bc_parse_paste: "解析粘贴数据并绘图",
    bc_pick_job: "选择已完成 PhytoFlow 任务",
    bc_pick_artifact: "选择任务结果数据表",
    bc_import_job: "一键导入并自动映射",
    bc_data_preview: "数据表预览",
    bc_sec_mapping: "对应数据列",
    bc_sec_style: "统计与样式",
    bc_title_opt: "自定义图标题 (留空自动)",
    bc_xlabel: "X 轴标题",
    bc_ylabel: "Y 轴标题",
    bc_width: "宽 (in)",
    bc_height: "高 (in)",
    bc_fontsize: "字号 (pt)",
    bc_canvas_ready: "图形预览",
    bc_dl_repro: "复现包（含数据）",
    bc_saved: "文件已保存",
    bc_save_failed: "保存失败，请检查目标目录或重新绘图。",
    bc_repro_hint: "含绘图输入表、配置及代码，分享前请核对数据。解压后按 README.txt 重绘。",
    bc_canvas_empty: "正在准备预览画布...",
    bc_open_tool: "打开",
    bc_select_all_num: "全选数值列",
    bc_clear_cols: "清空",
    bc_no_job_artifacts: "暂无已完成任务的可导入表格（请先运行一次 RNA-seq 或基因家族分析）",
    lbl_palette: "配色方案",
    lbl_topn: "热图 Top N 基因",
    lbl_highlight: "高亮基因 ID (逗号分隔)",
    srv_title: "远程服务器",
    srv_desc: "配置 SSH 计算节点并检查分析环境、资源和负载。",
    srv_list_title: "计算节点",
    srv_form_title: "服务器配置",
    lbl_srv_name: "显示名称",
    lbl_srv_host: "主机地址",
    lbl_srv_user: "用户名",
    lbl_srv_alias: "SSH 别名 (可选)",
    lbl_srv_workdir: "远端工作目录",
    lbl_srv_conda: "Conda 根目录",
    lbl_srv_threads: "安全线程上限",
    btn_save_srv: "保存服务器配置",
    plg_title: "插件中心",
    plg_desc: "查看已注册的分析模块、版本和功能。",
    lb_fit: "适应窗口",
    // Dynamic strings
    no_jobs: "暂无任务记录",
    no_profiles: "尚未添加服务器",
    no_table_data: "当前任务暂无可浏览的结果表（请等待任务完成）。",
    add_story: "加入报告",
    bc_composer_open: "多面板拼图",
    bc_composer_add: "加入拼图",
    btn_zoom: "放大",
    btn_highlight: "+ 高亮",
    btn_probe: "检查环境",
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
    toast_added_hl: "已加入绘图工坊的高亮基因列表：",
    group_analysis: "分析工具",
    bench_genome: "基因组与比较进化",
    bench_families: "基因家族与泛基因家族",
    bench_transcript: "转录组",
    group_work: "共享空间",
    group_system: "管理",
    ready: "本机服务在线",
    unavailable: "本机服务离线",
    rail: "展开或收起侧栏",
    theme: "切换明暗模式",
    stage_files: "数据输入",
    stage_qc: "质量检查",
    stage_quant: "表达定量",
    stage_de: "差异分析",
    stage_report: "结果报告",
    stage_fam: "家族鉴定",
    stage_structure: "结构分析",
    stage_tree: "进化分析",
    stage_count: "计数校验",
    stage_ora: "可选富集",
    public_hint: "PRJNA1222333 · 拟南芥野生型叶片，45 天对 25 天，各 3 个样本。使用已有 HISAT2 + featureCounts 计数，在本机重算表达差异及 GO 富集。",
    public_gf_hint: "TAIR10.1 · GCF_000001735.4。提取蛋白，核对 24 个 TCP 成员。复用 PF03634.21 命中和 MAFFT 比对，在本机重算结构、理化性质、树和候选顺式元件。",
    fastq_hint: "准备 FASTQ、参考基因组、GFF3 / GTF 和样本表。",
    matrix_hint: "提供非负整数计数，样本列与分组表一一对应。",
    custom_hint: "准备参考基因组、GFF3 / GTF 和 Pfam HMM。",
    add_server: "添加服务器",
    pf_pending: "待检查",
    pf_busy: "正在检查…",
    pf_demo: "本机公开计数案例，可先核对样本和矩阵。",
    quant: "定量方法",
    de_method: "统计方法",
    thread_count: "线程数",
    tree: "建树方法",
    promoter: "启动子",
    edit_close: "收起",
    empty_start: "从一个分析开始",
    empty_note: "运行内置示例后，可在这里查看进度、日志和结果。",
    no_match: "没有匹配的任务",
    clear_search: "清除筛选",
    open_gallery: "浏览图表库",
    status_completed: "已完成",
    status_running: "运行中",
    status_queued: "排队中",
    status_failed: "失败",
    status_cancelled: "已取消",
    paste_path: "网页模式请直接粘贴路径。桌面版可打开文件选择窗口。",
    job_new: "任务已提交",
    all_categories: "全部用途",
    bc_favorites: "收藏",
    bc_star: "收藏图表",
    bc_unstar: "取消收藏",
    bc_empty_fav: "点击图表右上角的星标，收藏常用图表。",
    srv_id: "配置 ID",
    srv_rna: "RNA 环境",
    srv_r: "统计环境",
    srv_gf: "基因家族环境",
    srv_help: "添加计算节点后，可在分析页选择「远程 SSH」。",
    srv_missing: "请填写主机地址和用户名",
    srv_saved: "已保存服务器配置",
    job_direct: "打开模块",
    status_pending: "等待中",
    status_skipped: "已跳过",
  },
  en: {
    brand_sub: "Plant multi-omics",
    nav_home: "Research home",
    nav_research: "Genomes",
    nav_pan: "Pan-genomes",
    nav_panfamily: "Pan-families",
    nav_story: "Research report",
    placement: "Resources",
    find: "Find a tool",
    basket: "Report",
    back: "Back",
    rna_multi: "Multiple treatments",
    rna_net: "WGCNA networks",
    gf_multi: "Multiple species",
    gf_pan: "Pan-family",
    nav_rnaseq: "RNA-seq",
    nav_gf: "Gene families",
    nav_jobs: "Jobs & results",
    nav_evidence: "Gene evidence",
    nav_evolution: "Comparative evolution",
    bc_reopen: "Open plot ZIP",
    bc_recent: "Recent charts in this session",
    nav_studio: "Plot studio",
    nav_servers: "Servers",
    nav_plugins: "Plugins",
    rna_title: "RNA-seq analysis",
    rna_desc: "Compare two groups using raw reads or a gene count matrix.",
    btn_preflight: "Check inputs",
    btn_run_rna: "Run analysis",
    rna_sec1: "Project & data",
    rna_sec2: "Analysis settings",
    lbl_job_name: "Project name",
    lbl_exec_mode: "Run on",
    opt_local_rna: "Local",
    opt_remote_rna: "Remote SSH",
    lbl_server_profile: "Remote Server Profile",
    lbl_input_type: "Input data",
    opt_rna_demo: "WT leaves",
    opt_rna_fastq: "FASTQ",
    opt_rna_matrix: "Counts",
    lbl_ctrl: "Control group",
    lbl_trt: "Treatment group",
    lbl_fastq_dir: "FASTQ Directory",
    ph_fastq_dir: "Local directory or remote /data/... path",
    lbl_genome_fa: "Reference Genome FASTA",
    lbl_gff: "Gene Annotation GFF3 / GTF",
    lbl_matrix: "Count Matrix (TSV / CSV)",
    lbl_sample_sheet: "Sample Sheet (CSV/TSV: sample, condition)",
    lbl_annot_table: "Non-model Plant GO/KEGG Table (Optional)",
    lbl_upload_local: "Upload local input files to remote server (uncheck for existing server paths)",
    btn_browse: "Browse",
    adv_params: "Edit settings",
    lbl_aligner: "Quantification Engine",
    lbl_de_method: "Differential Expression Engine",
    lbl_threads: "Max Threads",
    lbl_clean_gff: "Auto-clean plant GFF3 (harmonize contigs and audit transcript intervals)",
    lbl_resume: "Enable checkpoint resume (skip completed steps)",
    pf_title: "Input checks",
    pf_idle: "Check input files, sample groups and reference annotations before running.",
    gf_title: "Gene family analysis",
    gf_desc: "Identify family members, inspect gene structures and link RNA-seq results.",
    btn_run_gf: "Run analysis",
    gf_sec1: "Project & data",
    gf_sec2: "Expression & settings",
    opt_local_gf: "Local",
    opt_remote_gf: "Remote SSH",
    lbl_input_source: "Input Source",
    opt_gf_demo: "AtTCP",
    opt_gf_custom: "My files",
    lbl_gf_prefix: "Family Name Prefix",
    lbl_hmm: "Pfam HMM Profile (.hmm)",
    lbl_seed: "Seed Protein FASTA (Optional BLAST cross-check)",
    lbl_link_rna: "Link an RNA-seq job (optional)",
    opt_no_link: "No linked job",
    lbl_link_tpm: "Or select an expression matrix (TPM / CPM)",
    lbl_promoter: "Promoter Length (bp)",
    lbl_tree_method: "Phylogeny Engine",
    lbl_offline_cis: "Enable offline plant cis-element scanner (20 canonical motifs)",
    gf_deliverables_title: "Expected results",
    gf_deliverables_desc: "Member properties, gene structures, chromosome locations and Ka/Ks statistics. Link expression data to include a heatmap.",
    jobs_title: "Jobs & results",
    jobs_desc: "Track progress, inspect logs and explore reports and tables.",
    btn_refresh: "Refresh",
    jobs_history: "Job History",
    ph_search_jobs: "Filter by job name or ID...",
    flt_all: "All",
    flt_gf: "Gene Family",
    select_job: "Select a job to inspect",
    btn_stop: "Cancel Job",
    btn_open_folder: "Open Folder",
    btn_copy_path: "Copy Path",
    btn_goto_studio: "Edit plots",
    btn_ext_report: "Open in Browser",
    tab_overview: "Overview & logs",
    tab_report: "Report",
    tab_deg: "Results table",
    live_log: "Live Execution Log",
    report_empty: "Once the job finishes, the offline interactive HTML report will render here.",
    ph_search_gene: "Search gene ID (e.g. SAG12, WRKY75, AT5G)...",
    sort_asc: "Asc",
    sort_desc: "Desc",
    lbl_only_sig: "Significant DEGs only",
    btn_prev: "Previous",
    btn_next: "Next",
    studio_title: "Plot studio",
    studio_desc: "Plot sample data, your tables or job results. Export SVG, PDF or PNG.",
    btn_reattach: "Reconnect",
    btn_replot: "Update plots",
    studio_empty: "No completed jobs yet. Use the gallery to plot a sample or your own data.",
    tab_job_figures: "Job figures",
    tab_biochart_gallery: "Chart gallery",
    btn_open_biochart: "Open in BioChart",
    ph_bc_search: "Search charts or keywords",
    bc_back: "All charts",
    bc_dl_template: "Template",
    bc_render: "Update plot",
    bc_sec_data: "Data",
    bc_in_demo: "Examples",
    bc_in_upload: "My file",
    bc_in_paste: "Paste Excel",
    bc_in_job: "From Job",
    bc_demo_hint: "Use the demo table or download a template and replace the sample values.",
    bc_load_demo: "Plot simulated template",
    bc_drop_title: "Click or drop table file here",
    bc_encoding: "Encoding",
    bc_sheet: "Excel Sheet",
    ph_bc_paste: "Copy directly from Excel / WPS (Ctrl+C) and paste here (tab or comma delimited)...",
    bc_parse_paste: "Parse Pasted Data & Plot",
    bc_pick_job: "Completed PhytoFlow Job",
    bc_pick_artifact: "Result Table Artifact",
    bc_import_job: "Import & Auto-Map",
    bc_data_preview: "Data Table Preview",
    bc_sec_mapping: "Columns",
    bc_sec_style: "Statistics & style",
    bc_title_opt: "Custom Title (blank = auto)",
    bc_xlabel: "X-Axis Label",
    bc_ylabel: "Y-Axis Label",
    bc_width: "Width (in)",
    bc_height: "Height (in)",
    bc_fontsize: "Font (pt)",
    bc_canvas_ready: "Preview",
    bc_dl_repro: "ZIP with data",
    bc_saved: "File saved",
    bc_save_failed: "Save failed. Check the destination or render again.",
    bc_repro_hint: "Includes the plotting table, recipe and code. Check before sharing. See README.txt for replay.",
    bc_canvas_empty: "Preparing live publication canvas...",
    bc_open_tool: "Open",
    bc_select_all_num: "Select Numeric",
    bc_clear_cols: "Clear",
    bc_no_job_artifacts: "No completed job tables available yet (run RNA-seq or Gene Family first).",
    lbl_palette: "Palette",
    lbl_topn: "Heatmap Top N",
    lbl_highlight: "Highlight Gene IDs (comma-separated)",
    srv_title: "Remote servers",
    srv_desc: "Set up SSH connections and check the available software and resources.",
    srv_list_title: "Compute nodes",
    srv_form_title: "Server settings",
    lbl_srv_name: "Display Name",
    lbl_srv_host: "Host",
    lbl_srv_user: "Username",
    lbl_srv_alias: "SSH Alias (Optional)",
    lbl_srv_workdir: "Remote Work Directory",
    lbl_srv_conda: "Conda Root Path",
    lbl_srv_threads: "Max Thread Cap",
    btn_save_srv: "Save Server Profile",
    plg_title: "Plugins",
    plg_desc: "Browse registered modules, versions and capabilities.",
    lb_fit: "Fit",
    // Dynamic strings
    no_jobs: "No jobs yet",
    no_profiles: "No servers yet",
    no_table_data: "No interactive result table available for this job yet.",
    add_story: "Add to report",
    bc_composer_open: "Panel composer",
    bc_composer_add: "Add to figure",
    btn_zoom: "Zoom",
    btn_highlight: "+ Highlight",
    btn_probe: "Check server",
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
    group_analysis: "Analysis",
    bench_genome: "Genomes & evolution",
    bench_families: "Gene & pan-gene families",
    bench_transcript: "Transcriptomics",
    group_work: "Shared workspace",
    group_system: "Manage",
    ready: "Local service online",
    unavailable: "Local service offline",
    rail: "Toggle sidebar",
    theme: "Switch theme",
    stage_files: "Input",
    stage_qc: "Quality checks",
    stage_quant: "Quantification",
    stage_de: "Differential test",
    stage_report: "Report",
    stage_fam: "Identification",
    stage_structure: "Structure",
    stage_tree: "Phylogeny",
    stage_count: "Count checks",
    stage_ora: "Optional ORA",
    public_hint: "PRJNA1222333 · WT leaves, 45 vs 25 days, three libraries each. Recompute DE and GO using existing HISAT2 + featureCounts counts.",
    public_gf_hint: "GCF_000001735.4 · Extract proteins and check 24 TCP members. Reuse PF03634.21 hits and MAFFT alignment for local downstream analyses.",
    fastq_hint: "Provide FASTQ, a reference genome, GFF3 / GTF and a sample sheet.",
    matrix_hint: "Use integer counts and match columns to the sample sheet.",
    custom_hint: "Provide a genome, GFF3 / GTF and a Pfam HMM.",
    add_server: "Add server",
    pf_pending: "Not checked",
    pf_busy: "Checking…",
    pf_demo: "Validate the six public count libraries or run directly.",
    quant: "Quantification",
    de_method: "Statistical test",
    thread_count: "Threads",
    tree: "Tree method",
    promoter: "Promoter",
    edit_close: "Collapse",
    empty_start: "Start an analysis",
    empty_note: "Run a demo to explore progress, logs and results here.",
    no_match: "No matching jobs",
    clear_search: "Reset filters",
    open_gallery: "Browse gallery",
    status_completed: "Completed",
    status_running: "Running",
    status_queued: "Queued",
    status_failed: "Failed",
    status_cancelled: "Cancelled",
    paste_path: "Paste the path in web mode. File dialogs are available in the desktop app.",
    job_new: "Job submitted",
    all_categories: "All uses",
    bc_favorites: "Favorites",
    bc_star: "Save to favorites",
    bc_unstar: "Remove from favorites",
    bc_empty_fav: "Use the star on a chart to save it here.",
    srv_id: "Profile ID",
    srv_rna: "RNA environment",
    srv_r: "R environment",
    srv_gf: "Family environment",
    srv_help: "Add a compute node to use Remote SSH in analysis settings.",
    srv_missing: "Enter the host and username",
    srv_saved: "Server profile saved",
    job_direct: "Open module",
    status_pending: "Pending",
    status_skipped: "Skipped",
  },
};

// WebKitGTK can disable storage entirely for private WebViews. Preferences are optional.
const preferences = {
  get(key) {
    try { return window.localStorage?.getItem(key); } catch { return null; }
  },
  set(key, value) {
    try { window.localStorage?.setItem(key, value); } catch { /* Keep in-memory state. */ }
  }
};

const state = {
  lang: preferences.get("phytoflow_lang") || "zh",
  theme: preferences.get("phytoflow_theme") || "light",
  railCollapsed: preferences.get("phytoflow_rail") === "1",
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
  studioTab: "gallery", // "job" or "gallery"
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
    const detail = Array.isArray(data.detail) ? data.detail.map(e => e.msg).join(" · ") : data.detail;
    throw new Error(detail || `HTTP ${res.status}`);
  }
  return data;
}

/* ---------------- THEME, RAIL & I18N ---------------- */

function applyTheme(theme) {
  state.theme = theme === "dark" ? "dark" : "light";
  document.documentElement.setAttribute("data-theme", state.theme);
  preferences.set("phytoflow_theme", state.theme);
  $("icon-sun").style.display = state.theme === "dark" ? "block" : "none";
  $("icon-moon").style.display = state.theme === "dark" ? "none" : "block";
}

function applyRail(collapsed) {
  state.railCollapsed = Boolean(collapsed);
  $("btn-toggle-rail").setAttribute("aria-expanded", String(!state.railCollapsed));
  $("app-shell").classList.toggle("sidebar-collapsed", state.railCollapsed);
  preferences.set("phytoflow_rail", state.railCollapsed ? "1" : "0");
}

function applyLang(lang) {
  state.lang = lang === "en" ? "en" : "zh";
  document.documentElement.lang = state.lang === "zh" ? "zh-CN" : "en";
  preferences.set("phytoflow_lang", state.lang);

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
    if (key) {
      el.title = t(key);
      el.setAttribute("aria-label", t(key));
    }
  });

  syncChoices();
  displayCheck();
  updateHealth();
  updateRnaAdvSummary();
  updateGfAdvSummary();
  if ($("view-jobs").classList.contains("active")) renderJobsList();
  if ($("gf-linked-rna").options[0]) $("gf-linked-rna").options[0].textContent = t("opt_no_link");
  if ($("view-jobs").classList.contains("active")) renderSelectedJob(true);
  if (window.BioCharts) window.BioCharts.onLangChange();
  window.Evidence?.languageChanged();
  window.Evolution?.languageChanged();
  window.Workspace?.languageChanged();
  window.Research?.languageChanged();
  for (const [view, module] of [["rnaseq","M4"],["genefamily","M3"]]) {
    if ($("view-"+view)?.classList.contains("active")) window.InputFormats?.mount($(view+"-formats"),module);
  }
  window.Story?.languageChanged();
  if ($("view-studio").classList.contains("active")) {
    loadStudioPlots($("studio-job-select").value);
  }
  if ($("view-servers").classList.contains("active")) loadProfiles();
  if ($("view-plugins").classList.contains("active")) loadPlugins();
}

/* ---------------- PROGRESSIVE DISCLOSURE SUMMARIES ---------------- */

// Native radios project the existing select values, including per-engine restrictions.
function setupFormChoices() {
  document.querySelectorAll(".form-row > label:first-child").forEach((label) => {
    const input = label.parentElement.querySelector("select, input");
    if (input?.id) label.htmlFor = input.id;
  });
  const icons = { public: "demo", matrix: "matrix", fastq: "files", local: "local", remote_ssh: "server" };
  document.querySelectorAll(".choice-select").forEach((select) => {
    const label = select.previousElementSibling;
    label.id = select.id + "-title";
    label.removeAttribute("for");
    const group = document.createElement("div");
    group.className = "choices";
    group.setAttribute("role", "radiogroup");
    group.setAttribute("aria-labelledby", label.id);
    for (const option of select.options) {
      const item = document.createElement("label");
      item.innerHTML = `<input type="radio" name="${select.id}" value="${option.value}">
        <svg class="glyph" aria-hidden="true" viewBox="0 0 24 24"><use href="#ic-${icons[option.value]}"/></svg>
        <span data-i18n="${option.dataset.i18n}"></span>`;
      group.append(item);
    }
    group.onchange = (e) => {
      select.value = e.target.value;
      select.dispatchEvent(new Event("change", { bubbles: true }));
    };
    select.hidden = true;
    select.after(group);
  });
}

function syncChoices() {
  document.querySelectorAll(".choice-select").forEach((select) => {
    select.nextElementSibling.querySelectorAll("input").forEach((radio, index) => {
      radio.checked = select.value === radio.value;
      radio.disabled = select.options[index].disabled;
    });
  });
  const input = $("inp-input-type").value;
  $("rna-input-hint").textContent = t(input + "_hint");
  $("gf-input-hint").textContent = t($("gf-input-type").value === "public" ? "public_gf_hint" : "custom_hint");
  $("rna-public-source").innerHTML=input==="public"?PlantStudies.citation("leaves"):"";
  $("gf-public-source").innerHTML=$("gf-input-type").value==="public"?PlantStudies.citation("tcp"):"";
  const matrix = input === "matrix" || input === "public";
  const stages = matrix ? ["count", "de", "ora"] : ["qc", "quant", "de"];
  document.querySelectorAll("#view-rnaseq .workflow li").forEach((item, i) => {
    if (!stages[i - 1]) return;
    const stage = stages[i - 1];
    const label = item.querySelector("span");
    label.dataset.i18n = "stage_" + stage;
    label.textContent = t(label.dataset.i18n);
    item.querySelector("use").setAttribute("href", "#ic-" + (stage === "count" ? "qc" : stage));
  });
  $("inp-aligner").closest(".form-row").hidden = $("inp-aligner").disabled;
  $("inp-clean-gff").closest("label").hidden = matrix;
  $("gf-seed").closest(".form-row").hidden = $("gf-seed").disabled;
}

function showParameters(id, entries) {
  $(id).innerHTML = entries.map(([label, value]) =>
    `<span><small>${esc(label)}</small><b>${esc(value)}</b></span>`).join("");
}

function jobThresholds(job) {
  return job.summary_metrics?.view_thresholds || job.config;
}

function jobEffectLabel(job) {
  return job.summary_metrics?.local_effect_definition === "mean_log2_norm_plus_one_v2" ? "Δ mean log₂(norm. count + 1)" : "log₂FC";
}

function updateRnaAdvSummary() {
  const aligner = { salmon: "Salmon", hisat2_featurecounts: "HISAT2 + featureCounts", kallisto: "Kallisto" };
  const de = { deseq2: "DESeq2", edger: "edgeR", py_nb: "Moderated t" };
  const type = $("inp-input-type").value;
  const method = type === "matrix" || type === "public" ? t("opt_rna_matrix") : aligner[$("inp-aligner").value];
  const effect = $("inp-de-method").value === "py_nb" ? "|Δ mean log₂(norm. count + 1)|" : "|log₂FC|";
  document.querySelector('label[for="inp-lfc"]').textContent = effect;
  showParameters("rna-adv-summary", [
    [type !== "fastq" ? t("lbl_input_type") : t("quant"), method],
    [t("de_method"), de[$("inp-de-method").value]],
    [effect, "≥ " + ($("inp-lfc").value || "1.0")],
    ["FDR", "< " + ($("inp-padj").value || "0.05")],
    [t("thread_count"), $("inp-threads").value || "4"],
    [state.lang === "zh" ? "断点续跑" : "Resume", $("inp-resume").checked ? (state.lang === "zh" ? "已启用" : "On") : (state.lang === "zh" ? "已关闭" : "Off")],
  ]);
}

function updateGfAdvSummary() {
  const tree = { fasttree: "FastTree", iqtree: "IQ-TREE", upgma_local: "UPGMA" };
  showParameters("gf-adv-summary", [
    [t("tree"), tree[$("gf-tree-method").value]], ["E-value", "≤ " + ($("gf-evalue").value || "1e-5")],
    [t("promoter"), ($("gf-promoter").value || "2000") + " bp"], [t("thread_count"), $("gf-threads").value || "4"],
  ]);
}

/* ---------------- NAVIGATION ---------------- */

function switchView(name, options = {}) {
  if (name === "pan" || name === "panfamily") {
    options = {...options, study: name};
    name = "research";
  }
  if (!$('view-' + name)) return;
  window.Research?.navigate(name, options);
  document.querySelectorAll(".view").forEach((v) => v.classList.remove("active"));
  document.querySelectorAll(".nav-btn").forEach((b) => b.classList.remove("active"));
  const v = $(`view-${name}`);
  if (v) v.classList.add("active");
  const parent = name === "research" ? Workspace.parent(Research.kind) : name;
  const b = document.querySelector(`.nav-btn[data-view="${parent}"]`);
  if (b) b.classList.add("active");
  document.querySelectorAll(".nav-btn").forEach((el) => el.setAttribute("aria-current", el === b ? "page" : "false"));
  window.scrollTo(0, 0);

  window.Workspace?.visit(name);
  if (name === "home") window.Workspace?.home();
  if (name === "story") window.Story?.show();
  if (name === "research") window.Research?.show();
  if (name === "jobs") refreshJobs();
  if (name === "evidence") window.Evidence?.show(options.projectFile);
  if (name === "evolution") window.Evolution?.show(options.projectFile);
  if (name === "genefamily") refreshLinkedRnaSelector();
  if (name === "genefamily" || name === "rnaseq")
    window.InputFormats?.mount($(name+"-formats"),name === "genefamily" ? "M3" : "M4");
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
  if (state.studioTab === "gallery" && window.BioCharts && $("view-studio").classList.contains("active")) {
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

function defaultStudyLabel(id,reference,custom,active) {
  const field=$(id);
  if(field.value===(active?custom:reference))field.value=active?reference:custom;
}

function updateFormVisibility() {
  const mode = $("inp-exec-mode").value;
  const local = mode === "local";
  limitMethods("inp-input-type",local&&PlantStudies.available?["public","matrix","fastq"]:["matrix","fastq"]);
  const inputType = $("inp-input-type").value;
  defaultStudyLabel("inp-job-name","Arabidopsis_WT_45d_vs_25d","Plant_RNAseq_Job",inputType==="public");
  $("view-rnaseq").classList.toggle("custom-input", inputType !== "public");
  limitMethods("inp-aligner", local ? ["kallisto"] : ["salmon", "hisat2_featurecounts"]);
  limitMethods("inp-de-method", local ? ["py_nb"] : ["deseq2", "edger"]);
  $("inp-aligner").disabled = inputType === "matrix" || (local && inputType === "public");
  for (const [id,value] of [["inp-ctrl","Control"],["inp-trt","Treatment"]]){
    const field=$(id);
    if(inputType==="public"&&!field.disabled){field.dataset.beforeStudy=field.value;field.value=value;field.disabled=true;}
    else if(inputType!=="public"&&field.disabled){field.disabled=false;field.value=field.dataset.beforeStudy||value;}
  }
  $("inp-clean-gff").checked = true;
  $("inp-clean-gff").disabled = true;
  syncChoices();
  resetCheck();
  updateRnaAdvSummary();
  $("row-server-select").style.display = mode === "remote_ssh" ? "block" : "none";
  $("custom-paths-box").style.display = inputType === "public" ? "none" : "block";
  $("row-fastq-dir").style.display = inputType === "fastq" ? "block" : "none";
  $("row-genome-fa").style.display = inputType === "fastq" ? "block" : "none";
  $("row-gff").style.display = inputType === "fastq" ? "block" : "none";
  $("row-matrix").style.display = inputType === "matrix" ? "block" : "none";
  $("row-upload-flag").style.display = mode === "remote_ssh" && inputType !== "public" ? "flex" : "none";
}

function updateGfFormVisibility() {
  const mode = $("gf-exec-mode").value;
  const local = mode === "local";
  limitMethods("gf-input-type", local&&PlantStudies.available ? ["public", "fastq"] : ["fastq"]);
  limitMethods("gf-tree-method", local ? ["upgma_local"] : ["fasttree", "iqtree"]);
  $("gf-seed").disabled = local;
  const preset=$("gf-input-type").value==="public";
  defaultStudyLabel("gf-job-name","Arabidopsis_TCP_Family","Plant_GeneFamily_Job",preset);
  defaultStudyLabel("gf-prefix","AtTCP","Family",preset);
  const cutoff=$("gf-evalue");
  if(preset&&!cutoff.disabled){cutoff.dataset.beforeStudy=cutoff.value;cutoff.value="1e-5";}
  else if(!preset&&cutoff.disabled)cutoff.value=cutoff.dataset.beforeStudy||"1e-5";
  cutoff.disabled=preset;
  syncChoices();
  updateGfAdvSummary();
  const src = $("gf-input-type").value;
  $("view-genefamily").classList.toggle("custom-input", src !== "public");
  $("gf-row-server").style.display = mode === "remote_ssh" ? "block" : "none";
  $("gf-custom-box").style.display = src === "public" ? "none" : "block";
  $("gf-row-upload").style.display = mode === "remote_ssh" && src !== "public" ? "flex" : "none";
}

function collectJobConfig() {
  const config = {
    job_name: $("inp-job-name").value.trim() || "Plant_RNAseq_Job",
    plugin_id: "plant-rnaseq",
    execution_mode: $("inp-exec-mode").value,
    input_type: $("inp-input-type").value,
    server_profile_id: $("inp-exec-mode").value === "remote_ssh" ? $("inp-server-profile").value || null : null,
    fastq_dir: $("inp-fastq-dir").value.trim(),
    genome_fasta: $("inp-genome-fa").value.trim(),
    annotation_gff: $("inp-gff").value.trim(),
    counts_matrix: $("inp-matrix").value.trim(),
    unit: $("inp-input-type").value==="matrix"?"counts":null,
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
  if(config.input_type==="public"){
    for(const key of ["fastq_dir","genome_fasta","annotation_gff","counts_matrix","sample_sheet","annotation_table"])config[key]="";
    config.upload_local_inputs=false;
  }
  return config;
}

let checkRevision = 0;
let latestCheck = null;

function resetCheck() {
  checkRevision += 1;
  latestCheck = null;
  displayCheck();
}

function displayCheck() {
  const box = $("preflight-box");
  const badge = $("pf-status");
  const rep = latestCheck;
  const busy = rep === "busy";
  $("btn-preflight").disabled = busy;
  box.setAttribute("aria-busy", String(busy));
  if (!rep || busy) {
    badge.textContent = t(busy ? "pf_busy" : "pf_pending");
    badge.className = "check-state";
    box.textContent = t($("inp-input-type").value === "public" ? "pf_demo" : "pf_idle");
    return;
  }
  const severity = ["error", "warn"].find(level => rep.checks.some(c => c.severity === level)) || "pass";
  badge.className = "check-state " + severity;
  const labels = state.lang === "zh" ? {error:"有错误", warn:"有提示", pass:"已通过"} :
    {error:"Errors", warn:"Warnings", pass:"Passed"};
  badge.textContent = labels[severity];
  box.innerHTML = `<div class="pf-title">${esc(state.lang === "en" ? rep.summary : rep.summary_zh)}</div>` +
    rep.checks.filter(c => c.title || c.title_zh || c.detail).map((c) => {
      const title = state.lang === "en" ? c.title : c.title_zh || c.title;
      return `<div class="pf-item ${esc(c.severity)}"><strong>${esc(title)}</strong><div>${esc(c.detail)}</div>${c.suggestion ? `<div class="muted">${esc(c.suggestion)}</div>` : ""}</div>`;
    }).join("");
}

async function runPreflight() {
  const cfg = collectJobConfig();
  const revision = ++checkRevision;
  latestCheck = "busy";
  displayCheck();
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
        unit: cfg.unit,
        sample_sheet: cfg.sample_sheet,
        auto_clean_gff: cfg.auto_clean_gff,
        threads: cfg.threads,
      }),
    });
    if (revision !== checkRevision) return;
    latestCheck = rep;
  } catch (err) {
    if (revision !== checkRevision) return;
    latestCheck = {summary: err.message, summary_zh: err.message, checks: [{severity: "error"}]};
  }
  displayCheck();
  if ($("view-rnaseq").classList.contains("active")) {
    $("pf-status").scrollIntoView({block:"nearest"});
  }
}

async function submitJob() {
  const cfg = collectJobConfig();
  try {
    const job = await api("/api/jobs", { method: "POST", body: JSON.stringify(cfg) });
    showSubmittedJob(job);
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

function collectGeneFamilyConfig() {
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
  if(src==="public"){
    cfg.genome_fasta=cfg.annotation_gff=cfg.hmm_profile="";
    cfg.upload_local_inputs=false;
  }
  return cfg;
}

async function submitGeneFamilyJob() {
  const cfg = collectGeneFamilyConfig();
  try {
    const job = await api("/api/jobs", { method: "POST", body: JSON.stringify(cfg) });
    showSubmittedJob(job);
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

function showSubmittedJob(job) {
  state.jobs = [job, ...state.jobs.filter(j => j.job_id !== job.job_id)];
  state.selectedJobId = job.job_id;
  state.loadedReportJobId = null;
  state.tblPage = 1;
  switchJobSubtab("overview");
  clearJobFilter();
  toast(t("job_new"));
  switchView("jobs");
}

function clearJobFilter() {
  $("job-search").value = "";
  state.activeJobFilter = "all";
  document.querySelectorAll("#job-filters .chip").forEach(c => c.classList.toggle("active", c.dataset.filter === "all"));
  renderJobsList();
  renderSelectedJob(true);
}

function renderJobsList() {
  const focused = document.activeElement?.dataset.job;
  const filtered = getFilteredJobs();
  $("jobs-count").textContent = String(filtered.length);
  const list = $("jobs-list");
  $("jobs-placeholder").hidden = !!filtered.length;
  document.querySelector(".job-detail-card").hidden = !filtered.length;
  if (!filtered.length) {
    list.innerHTML = state.jobs.length
      ? `<div class="empty-state">${esc(t("no_match"))}<br><button class="btn secondary small" id="reset-filter">${esc(t("clear_search"))}</button></div>`
      : `<div class="empty-state">${esc(t("no_jobs"))}</div>`;
    if (state.jobs.length) list.querySelector("button").onclick = () => clearJobFilter();
    return;
  }
  if (!state.selectedJobId || !filtered.some((j) => j.job_id === state.selectedJobId)) {
    state.selectedJobId = filtered[0].job_id;
  }
  list.innerHTML = filtered
    .map((j) => {
      const wf = j.config.plugin_id === "plant-gene-family" ? t("nav_gf") : "RNA-seq";
      const md = j.config.execution_mode === "remote_ssh" ? "SSH" : t("opt_local_rna");
      return `
      <button class="job-item ${j.job_id === state.selectedJobId ? "active" : ""}" data-job="${esc(j.job_id)}" aria-pressed="${j.job_id === state.selectedJobId}" title="${esc(j.config.job_name)}">
        <div class="j-name">${esc(j.config.job_name)}</div>
        <div class="j-meta">
          <span>${esc(wf)} · ${esc(md)} · ${Number(j.progress_pct)}%</span>
          <span class="status-pill ${esc(j.status)}">${esc(I18N[state.lang]["status_" + j.status] || j.status)}</span>
        </div>
      </button>`;
    })
    .join("");

  list.querySelectorAll(".job-item").forEach((el) => {
    if (focused === el.dataset.job) el.focus({preventScroll:true});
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

let jobsRequest = 0;
async function refreshJobs() {
  const requested = ++jobsRequest;
  try {
    const jobs = await api("/api/jobs");
    if (requested !== jobsRequest || !$("view-jobs").classList.contains("active")) return;
    state.jobs = jobs;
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

let explorerRequest = 0;
function explorerKey(job) {
  const v = jobThresholds(job);
  return JSON.stringify([job.job_id, v.log2fc_threshold, v.padj_threshold]);
}
async function loadExplorerTable(resetPage = false) {
  const request = ++explorerRequest;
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
  tbody.dataset.view = explorerKey(job);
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
    params.set("lfc_min", String(jobThresholds(job).log2fc_threshold ?? 1));
    params.set("padj_max", String(jobThresholds(job).padj_threshold ?? 0.05));
    $("tbl-sort").querySelector('[value="abs_lfc"]').textContent = "|" + jobEffectLabel(job) + "|";
    $("tbl-sort").querySelector('[value="log2FoldChange"]').textContent = jobEffectLabel(job);
  }
  const endpoint = isGf
    ? `/api/jobs/${encodeURIComponent(job.job_id)}/family-table?${params}`
    : `/api/jobs/${encodeURIComponent(job.job_id)}/deg-preview?${params}`;

  try {
    const res = await api(endpoint);
    if (request !== explorerRequest || job.job_id !== state.selectedJobId) return;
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
      thead.innerHTML = `<tr><th>Gene ID</th><th>baseMean</th><th>${jobEffectLabel(job)}</th><th>padj (FDR)</th><th>Action</th></tr>`;
      tbody.innerHTML = res.rows
        .map((r) => {
          const lfc = r.log2FoldChange != null ? Number(r.log2FoldChange) : null;
          const padj = r.padj != null ? Number(r.padj) : null;
          const isSig = padj !== null && padj >= 0 && padj < (jobThresholds(job).padj_threshold ?? 0.05)
            && lfc !== null && lfc !== 0 && Math.abs(lfc) >= (jobThresholds(job).log2fc_threshold ?? 1);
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
    if (request !== explorerRequest || job.job_id !== state.selectedJobId) return;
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

function stepName(step) {
  const names = {
    preflight: "数据预检", qc: "读段质控", quant: "表达定量", de: "差异表达", enrich: "功能富集", report: "图表与报告",
    extract: "序列提取", identify: "家族鉴定", physico: "理化性质", phylo: "系统发育与基序",
    synteny: "染色体定位与 Ka/Ks", cis: "顺式元件", expr: "表达联动与报告",
  };
  return state.lang === "zh" ? names[step.id] || step.name_zh || step.name : step.name;
}

function currentStepMessage(step, summary, completedRNA) {
  if (!completedRNA || step.status !== "completed") return step.message;
  const zh = state.lang === "zh";
  if (step.id === "de" && summary.up_genes != null && summary.down_genes != null) {
    return zh
      ? "当前结果上调 " + summary.up_genes + "，下调 " + summary.down_genes
      : "Current view · " + summary.up_genes + " up, " + summary.down_genes + " down";
  }
  if (step.id !== "enrich" || !("enrichment_hit_terms" in summary)) return step.message;
  const tests = summary.enrichment_tested_terms;
  const hits = summary.enrichment_hit_terms;
  if (!tests && !hits) return zh ? "暂无符合条件的条目检验" : "No eligible term tests";
  const n = tests ?? "—", pass = summary.enriched_terms_fdr05 ?? "—";
  return zh
    ? "检验 " + n + " 项，命中 " + hits + " 项，FDR < 0.05 有 " + pass + " 项"
    : n + " tested, " + hits + " with hits, " + pass + " at FDR < 0.05";
}

async function renderSelectedJob(forceReloadSubtabs = false) {
  const job = state.jobs.find((j) => j.job_id === state.selectedJobId);
  if (!job || document.querySelector(".job-detail-card").hidden) return;
  $("detail-title").textContent = job.config.job_name;
  const route = job.config.execution_mode === "remote_ssh" ? "SSH" : t("opt_local_rna");
  const family = job.config.plugin_id === "plant-gene-family";
  $("detail-meta").textContent = [family ? t("nav_gf") : "RNA-seq", route,
    I18N[state.lang]["status_" + job.status] || job.status, job.job_id,
    job.remote_pid ? "PID " + job.remote_pid : ""].filter(Boolean).join(" · ");
  $("detail-progress").style.width = `${job.progress_pct}%`;
  $("detail-pct").textContent = `${job.progress_pct}%`;

  const isDone = job.status === "completed";
  $("btn-reattach").style.display = job.remote_work_dir && ["failed", "running"].includes(job.status) ? "inline-flex" : "none";
  $("btn-cancel-job").style.display = job.status === "running" || job.status === "queued" ? "inline-flex" : "none";
  $("btn-open-folder").style.display = job.local_work_dir ? "inline-flex" : "none";
  $("btn-copy-path").style.display = job.local_work_dir ? "inline-flex" : "none";
  $("btn-goto-studio").style.display = isDone ? "inline-flex" : "none";
  $("btn-goto-evidence").style.display = isDone ? "inline-flex" : "none";

  const repLink = $("btn-open-report");
  if (isDone && job.outputs?.report_html) {
    repLink.style.display = "inline-flex";
    repLink.href = fileUrl(job.job_id, "report_html");
  } else {
    repLink.style.display = "none";
  }

  const m = job.summary_metrics || {};
  const filter = $("detail-filter");
  filter.hidden = family || !isDone;
  if (!filter.hidden) {
    const v = jobThresholds(job);
    const zh = state.lang === "zh";
    const thresholds = "|" + jobEffectLabel(job) + "| ≥ " + (v.log2fc_threshold ?? 1) +
      (zh ? "，调整后 P < " : ", adjusted P < ") + (v.padj_threshold ?? 0.05);
    const recorded = m.view_thresholds
      ? (zh ? "　·　重绘后已更新结果，下方日志保留初次分析记录。" : " · Replotted. The log records the original run.")
      : "";
    filter.textContent = (zh ? "当前差异筛选　" : "Current DE filter · ") + thresholds + recorded;
  }
  if (isDone && job.config.plugin_id === "plant-gene-family") {
    const linked = m.linkage;
    const linkageNote = linked?.linked && linked.tested_genes != null && linked.matched_genes != null
      ? '<div class="k-l">' + (state.lang === "zh" ? "可检验 / 匹配 " : "Tested / matched ") +
        esc(linked.tested_genes) + ' / ' + esc(linked.matched_genes) + '</div>'
      : "";
    $("detail-kpis").innerHTML = `
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_members"))}</div><div class="k-v">${esc(m.family_members ?? "-")}</div></div>
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_chroms"))}</div><div class="k-v">${esc(m.chromosomes ?? "-")}</div></div>
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_dups"))}</div><div class="k-v">${esc(m.tandem_pairs ?? 0)} / ${esc(m.dispersed_pairs ?? m.dispersed_wgd_candidate_pairs ?? m.wgd_pairs ?? 0)}</div></div>
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_kaks"))}</div><div class="k-v">${m.median_kaks != null ? esc(Number(m.median_kaks).toFixed(3)) : "N/A"}</div></div>
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_gf_deg"))}</div><div class="k-v">${m.linkage?.linked===false||m.family_deg_up==null||m.family_deg_down==null||m.linkage?.tested_genes===0?"—":esc(m.family_deg_up)+" / "+esc(m.family_deg_down)}</div>${linkageNote}</div>`;
  } else {
    $("detail-kpis").innerHTML = isDone
      ? `
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_genes"))}</div><div class="k-v">${esc(m.total_genes ?? "-")}</div></div>
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_samples"))}</div><div class="k-v">${esc(m.num_samples ?? "-")}</div></div>
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_up"))}</div><div class="k-v" style="color:var(--danger)">${esc(m.up_genes ?? 0)}</div></div>
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_down"))}</div><div class="k-v" style="color:var(--info)">${esc(m.down_genes ?? 0)}</div></div>
      <div class="kpi-mini"><div class="k-l">${esc(t("kpi_enrich"))}</div><div class="k-v">${esc(m.enriched_terms_fdr05 ?? "—")}</div></div>`
      : "";
  }

  $("detail-steps").innerHTML = (job.steps || [])
    .map(s => ({...s, message:currentStepMessage(s, m, isDone && !family)}))
    .map(
      (s) => `
      <div class="step-chip ${esc(s.status)}">
        <strong>${esc(stepName(s))}</strong><br/>
        <span class="muted">${esc(I18N[state.lang]["status_" + s.status] || s.status)}${s.message ? " · " + esc(s.message) : ""}</span>
      </div>`
    )
    .join("");

  const pre = $("detail-logs");
  if (pre.dataset.job !== job.job_id) pre.textContent = "...";
  const logRes = await api(`/api/jobs/${encodeURIComponent(job.job_id)}/logs?tail=160`).catch(() => ({ logs: "" }));
  if (state.selectedJobId !== job.job_id) return;
  const follow = pre.dataset.job !== job.job_id || pre.scrollHeight - pre.scrollTop - pre.clientHeight < 8;
  pre.dataset.job = job.job_id;
  const logs = logRes.logs || (job.error ? `ERROR: ${job.error}` : "...");
  if (pre.textContent !== logs) pre.textContent = logs;
  if (follow) pre.scrollTop = pre.scrollHeight;

  if (state.activeSubtab === "report" && (forceReloadSubtabs || state.loadedReportJobId !== job.job_id)) {
    syncEmbeddedReport();
  }
  if (state.activeSubtab === "table" && (forceReloadSubtabs || $("explorer-tbody").dataset.view !== explorerKey(job))) {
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
    sel.hidden = true;
    $("studio-empty").style.display = "block";
    $("studio-rna-controls").style.display = "none";
    $("btn-replot").style.display = "none";
    $("studio-plots").innerHTML = "";
    return;
  }
  sel.hidden = false;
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
  if (!isGf) {
    document.querySelector('label[for="st-lfc"]').textContent = "|" + jobEffectLabel(job) + "|";
    if ($("st-lfc").dataset.job !== jobId) {
      $("st-lfc").dataset.job = jobId;
      $("st-lfc").value = jobThresholds(job).log2fc_threshold ?? 1;
      $("st-padj").value = jobThresholds(job).padj_threshold ?? 0.05;
    }
  }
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
            ${job.outputs[sp.svg]?`<button class="btn secondary xs" type="button" data-story-job="${esc(sp.svg)}" data-story-name="${esc(title)}">${t("add_story")}</button>`:""}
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

  grid.querySelectorAll("[data-story-job]").forEach(b=>b.onclick=async()=>{
    b.disabled=true;
    try{
      const key=b.dataset.storyJob,svg=await Story.svgFile(fileUrl(job.job_id,key));
      await Story.add({source:isGf?t("nav_gf"):t("nav_rnaseq"),name:b.dataset.storyName,
        method:job.config.plugin_id+" · "+key,demo:job.config.input_type==="demo",svg});
    }catch(e){toast(e.message);}finally{b.disabled=false;}
  });
  grid.querySelectorAll("[data-zoom-src]").forEach((el) => {
    el.onclick = () => openLightbox(el.dataset.zoomTitle, el.dataset.zoomSrc, el.dataset.zoomSvg, el.dataset.zoomPng);
  });
}

let lightboxTrigger;
function openLightbox(title, src, svgHref, pngHref) {
  lightboxTrigger = document.activeElement;
  $("lb-title").textContent = title;
  const img = $("lb-img");
  img.src = src;
  img.style.width = "auto";
  img.style.maxWidth = "100%";
  img.style.maxHeight = "100%";
  $("lb-dl-svg").href = svgHref;
  $("lb-dl-png").href = pngHref;
  const modal = $("lightbox-modal");
  modal.classList.add("open");
  modal.setAttribute("aria-hidden", "false");
  $("app-shell").inert = true;
  $("lb-close").focus();
  modal.querySelector(".lightbox-body").scrollTo(0, 0);
}

function closeLightbox() {
  const modal = $("lightbox-modal");
  if (!modal.classList.contains("open")) return;
  modal.classList.remove("open");
  $("app-shell").inert = false;
  lightboxTrigger?.focus({preventScroll:true});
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
    $("explorer-tbody").dataset.view = "";
    state.jobs = await api("/api/jobs");
    if ($("studio-job-select").value === jobId) loadStudioPlots(jobId);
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
  for (const id of ["inp-server-profile", "gf-server-profile"]) {
    const select = $(id);
    const previous = select.value;
    select.innerHTML = optsHtml;
    if (previous && state.profiles.some(p => p.id === previous)) select.value = previous;
    select.hidden = !state.profiles.length;
    select.nextElementSibling.hidden = !!state.profiles.length;
    if (id === "inp-server-profile" && previous !== select.value) resetCheck();
  }

  const box = $("profiles-list");
  if (!state.profiles.length) {
    box.innerHTML = `<div class="placeholder"><svg class="glyph" aria-hidden="true" viewBox="0 0 24 24"><use href="#ic-server"/></svg><h3>${esc(t("no_profiles"))}</h3><p>${esc(t("srv_help"))}</p><button class="btn secondary small" id="new-node">${esc(t("add_server"))}</button></div>`;
    box.querySelector("button").onclick = () => $("srv-name").focus();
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
  if (!profile.host || !profile.user) return toast(t("srv_missing"));
  try {
    await api("/api/profiles", { method: "POST", body: JSON.stringify(profile) });
    toast(t("srv_saved"));
    loadProfiles();
  } catch (err) {
    toast(`Error: ${err.message}`);
  }
}

async function loadPlugins() {
  const plugins = await api("/api/plugins").catch(() => []);
  const box = $("plugins-list");
  const destinations = new Map([["plant-rnaseq","rnaseq"], ["plant-gene-family","genefamily"]]);
  box.innerHTML = plugins.map(p => {
    const view = destinations.get(p.id);
    const name = view ? t(view === "rnaseq" ? "nav_rnaseq" : "nav_gf") : state.lang === "zh" ? p.name_zh || p.name : p.name;
    const summary = view ? t(view === "rnaseq" ? "rna_desc" : "gf_desc") : state.lang === "zh" ? p.summary_zh || p.summary : p.summary;
    return `<div class="card plugin-card">
      <div class="profile-head">
        <h3>${esc(name)}</h3>
        <span class="badge ${p.status === "ready" ? "" : "planned"}">${esc(p.status.toUpperCase())} · v${esc(p.version)}</span>
      </div>
      <p class="muted">${esc(summary)}</p>
      <ol>${(p.steps || []).map(s => `<li>${esc(stepName(s))}</li>`).join("")}</ol>
      ${view && p.status === "ready" ? `<button class="btn secondary small" data-module="${view}">${esc(t("job_direct"))}</button>` : ""}
    </div>`;
  }).join("");
  box.querySelectorAll("[data-module]").forEach(btn => btn.onclick = () => switchView(btn.dataset.module));
}

function bindFilePickers() {
  document.querySelectorAll("[data-pick-file]").forEach((btn) => {
    btn.onclick = async () => {
      if (window.pywebview?.api?.pick_file) {
        const p = await window.pywebview.api.pick_file();
        if (p) {
          const control = $(btn.dataset.pickFile);
          control.value = p;
          control.dispatchEvent(new Event("input", {bubbles:true}));
        }
      } else {
        toast(t("paste_path"));
      }
    };
  });
  document.querySelectorAll("[data-pick-dir]").forEach((btn) => {
    btn.onclick = async () => {
      if (window.pywebview?.api?.pick_directory) {
        const p = await window.pywebview.api.pick_directory();
        if (p) {
          const control = $(btn.dataset.pickDir);
          control.value = p;
          control.dispatchEvent(new Event("input", {bubbles:true}));
        }
      } else {
        toast(t("paste_path"));
      }
    };
  });
}

/* ---------------- BOOTSTRAP ---------------- */

function updateHealth() {
  const pill = $("health-pill");
  if (pill.dataset.online) pill.textContent = t(pill.dataset.online === "yes" ? "ready" : "unavailable");
}

async function init() {
  await PlantStudies.init().catch(()=>{});
  setupFormChoices();
  applyTheme(state.theme);
  applyRail(state.railCollapsed);
  applyLang(state.lang);

  document.querySelectorAll(".nav-btn").forEach((b) => {
    b.onclick = () => switchView(b.dataset.view, b.dataset.view === "research" ? {study:"quality"} : {});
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

  const onEdit = (event) => {
    if (event.target.matches("input,select")) resetCheck();
  };
  $("view-rnaseq").addEventListener("input", onEdit);
  $("view-rnaseq").addEventListener("change", onEdit);
  document.querySelectorAll("[data-open]").forEach(btn => {
    btn.onclick = () => {
      switchView(btn.dataset.open);
      if (btn.dataset.open === "servers") $("srv-name").focus();
    };
  });
  $("open-gallery").onclick = () => switchStudioTab("gallery");
  $("btn-preflight").onclick = runPreflight;
  for (const [id, submit] of [["btn-run-job", submitJob], ["btn-run-gf", submitGeneFamilyJob]]) {
    const btn = $(id);
    btn.onclick = async () => {
      btn.disabled = true;
      btn.setAttribute("aria-busy", "true");
      try { await submit(); }
      finally {
        btn.disabled = false;
        btn.removeAttribute("aria-busy");
      }
    };
  }
  $("btn-refresh-jobs").onclick = refreshJobs;
  $("btn-save-profile").onclick = saveProfile;
  $("btn-replot").onclick = replotSelected;
  $("studio-job-select").onchange = (e) => loadStudioPlots(e.target.value);

  // Jobs search, filters, subtabs & actions
  $("job-search").addEventListener("input", () => { renderJobsList(); renderSelectedJob(true); });
  document.querySelectorAll("#job-filters .chip").forEach((c) => {
    c.onclick = () => {
      state.activeJobFilter = c.dataset.filter;
      document.querySelectorAll("#job-filters .chip").forEach((x) => x.classList.toggle("active", x === c));
      renderJobsList();
      renderSelectedJob(true);
    };
  });
  document.querySelectorAll("#job-subtabs .subtab").forEach((b) => {
    b.onclick = () => switchJobSubtab(b.dataset.subtab);
  });

  $("btn-open-folder").onclick = () => openSelectedJobFolder(false);
  $("btn-copy-path").onclick = () => openSelectedJobFolder(true);
  $("btn-goto-evidence").onclick = () => {
    const job = state.jobs.find(j => j.job_id === state.selectedJobId);
    if (job?.status === "completed") window.Evidence?.openJob(job);
  };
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
    switchStudioTab("gallery");
    switchView("studio");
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
    $("lb-img").style.maxHeight = "100%";
  };
  $("lb-zoom-125").onclick = () => {
    $("lb-img").style.maxWidth = "none";
    $("lb-img").style.maxHeight = "none";
    $("lb-img").style.width = "125%";
  };
  $("lb-zoom-160").onclick = () => {
    $("lb-img").style.maxWidth = "none";
    $("lb-img").style.maxHeight = "none";
    $("lb-img").style.width = "160%";
  };

  bindFilePickers();
  updateFormVisibility();
  updateGfFormVisibility();
  updateRnaAdvSummary();
  updateGfAdvSummary();

  try {
    const h = await api("/api/health");
    $("health-pill").dataset.online = "yes";
    document.querySelector(".version").textContent = "v" + h.version;
  } catch {
    $("health-pill").dataset.online = "no";
  }
  updateHealth();

  await loadProfiles();
  await refreshLinkedRnaSelector();

  state.pollTimer = setInterval(() => {
    if ($("view-jobs").classList.contains("active")) {
      refreshJobs();
    }
  }, 3000);
}

window.addEventListener("DOMContentLoaded", init);
