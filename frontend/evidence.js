/* Gene evidence. Large tables remain in memory in the local service. */
(function () {
  "use strict";
  const lang = (zh,en) => state.lang === "en" ? en : zh;
  const root = $("view-evidence");
  const fmt = v => Number(v).toLocaleString("en-US");
  const pct = (x,n) => n ? (100*x/n).toFixed(1)+"%" : "—";
  const num = v => v == null ? "—" : Number(v.toPrecision(5)).toString();
  // Preserve the side of each threshold even in the compact results table.
  function statistic(v,cut) {
    if (v == null) return "—";
    const label = num(v);
    const side = x => Math.sign(Math.abs(x)-cut);
    return side(v)===side(Number(label)) ? label : String(v);
  }
  const kinds = {fit_1:"fit",fit_2:"fit",fit_3:"fit",family:"family",matrix:"matrix"};
  const acceptable = {fit:["deg_results.tsv"],family:["family_members.tsv","physicochemical_table.tsv"],matrix:["tpm_matrix.tsv","cpm_matrix.tsv"]};
  const defaults = () => ({lfc:1,alpha:.05,top:120,log:true,lock_rows:false,labels:["A","B","C"]});
  const blank = () => ({subset:"all",common:false,family:false,query:"",exact:false,sort:"gene",desc:false});
  const e = {initialized:false, busy:false, slots:{}, jobs:[], config:defaults(), result:null, notes:new Map(), previous:null,encoding:"auto",
    filters:blank(), scope:false, demo:false, page:null, seq:0, timer:null, dirty:true, msg:"", level:""};
  const icon = id => `<svg class="glyph" aria-hidden="true"><use href="#ic-${id}"/></svg>`;
  const post = (route, data={}) => api("/api/evidence/"+route,{method:"POST",body:JSON.stringify(data)});
  const send = (route,file) => api("/api/evidence/"+route,{
    method:"POST",headers:{"Content-Type":"application/octet-stream"},body:file});
  const access = () => e.result && !e.dirty;
  const visible = () => root.classList.contains("active");
  const pretty = (s) => ({
    up:lang("上调","Higher"),down:lang("下调","Lower"),other:lang("受检未达标","Other tested"),
    absent:lang("表中缺失","Absent"),untested:lang("未检验","Untested"),
    independent_filtered:lang("独立过滤","Independent filtering"),all_zero:lang("全零计数","All counts zero"),
    cooks_outlier_or_untested:lang("异常或未检验","Outlier or untested"),low_count_untested:lang("低计数","Low count"),
    no_replicates:lang("缺少重复","No replicates"),called:lang("达到阈值","Called"),
    selected:lang("入图","Shown"),below_rank:lang("排名靠后","Below rank"),constant:lang("恒定","Constant"),
    not_shared:lang("非共同达标","Not shared"),no_matrix:lang("无表达行","No profile"),outside:lang("范围外","Outside pool")
  })[s] || s;

  function message(text="",level="") {
    e.msg=text;
    e.level=level;
    const el=$("ev-message");
    if (!el) return;
    el.hidden=!text;
    el.textContent=text;
    el.dataset.level=level;
  }

  function change() {
    e.seq++;
    clearTimeout(e.timer);
    e.dirty = true;
    $("ev-results").hidden=true;
    $("ev-pending").hidden=false;
    $("ev-pending").textContent=e.slots.fit_1
      ? lang("输入或参数已变更，更新结果后可继续查看和导出。","Inputs or settings changed. Update before inspecting or exporting results.")
      : lang("先提供差异结果 A。其余表格可选，文件也可以直接拖入对应行。","Add fit A to begin. Drop files into the matching rows to add optional tables.");
  }

  function remember() {
    if (e.result && (!e.dirty || e.notes.size) && (!e.demo || e.notes.size)) {
      const last=e.result.summary.settings;
      e.previous={slots:{...e.slots},result:e.result,filters:{...e.filters},scope:e.scope,page:e.page,
        notes:new Map(e.notes),demo:e.demo,config:{...last,labels:[...last.labels]}};
    }
  }

  function undo() {
    if (!e.previous) return;
    const prev=e.previous;
    e.previous=null;
    remember();
    e.seq++;
    clearTimeout(e.timer);
    Object.assign(e,prev,{dirty:false});
    message();
    shell();
    loadPage(e.page.page);
  }

  function reset() {
    remember();
    e.slots={};
    e.notes=new Map();
    e.result=null;
    e.page=null;
    e.demo=false;
    e.config=defaults();
    e.dirty=true;
    e.filters=blank();
    e.scope=false;
    e.seq++;
    clearTimeout(e.timer);
    message();
    shell(true);
  }

  function accept(res,keepNotes=false) {
    if(!keepNotes) {
      remember();
      e.notes=new Map(Object.entries(res.view?.notes||{}));
    }
    e.seq++;
    clearTimeout(e.timer);
    e.result=res;
    e.dirty=false;
    e.filters={...blank(),...res.view?.filters};
    e.scope=!!res.view?.scope;
    e.page=res.page;
    e.config={...res.summary.settings,labels:[...res.summary.settings.labels]};
    if(res.slots) e.slots=res.slots;
  }

  const publicStudy=()=>Object.keys(e.slots).length===5&&Object.entries(e.slots).every(([k,s])=>s.metadata?.source===(k==="family"?"GCF_000001735.4":"GSE289280"));
  function useStudy() {
    if(Object.keys(e.slots).length&&(!publicStudy()||e.notes.size)&&!confirm(lang("载入公开数据并替换当前分析？","Replace the current analysis with the public study?")))return;
    return busy(lang("正在核对 GSE289280 的三份拟合…","Checking three GSE289280 fits…"),async()=>{
      const res=await post("reference");
      accept(res);
      e.demo=Object.values(e.slots).every(src=>src.metadata?.demo);
      shell();
    });
  }

  function setSlot(key,src) {
    if (e.demo||publicStudy()) reset();
    remember();
    e.notes.clear();
    e.slots[key]=src;
    const i=Number(key.slice(-1))-1;
    if(src.kind==="fit" && src.metadata?.label) {
      const label=src.metadata.label;
      e.config.labels[i]=e.config.labels.some((v,k)=>k!==i && v===label) ? "ABC"[i] : label;
    }
    if(key==="fit_1" && src.metadata?.alpha!=null && src.metadata?.lfc!=null) {
      $("ev-alpha").value=e.config.alpha=src.metadata.alpha;
      $("ev-lfc").value=e.config.lfc=src.metadata.lfc;
    }
    change();
    sourceRows();
    $("ev-inputs").open=true;
  }

  async function fileInput(key,file,encoding=e.encoding) {
    if(!file) return;
    return busy(lang("正在核对列、ID 和数值…","Checking columns, IDs and values…"),async()=>{
      if(file.size>32*1024*1024) throw new Error(lang("单表超过 32 MiB","Table exceeds 32 MiB."));
      const unit=key==="matrix"?"&unit="+$("ev-unit").value:"";
      const res=await send("source/"+kinds[key]+"?encoding="+encoding+"&name="+encodeURIComponent(file.name)+unit,file);
      setSlot(key,res);
    });
  }

  function project(file) {
    if(!file) return;
    return busy(lang("正在核对项目并重新计算…","Checking and recomputing…"),async()=>{
      if(file.size>96*1024*1024) throw new Error(lang("项目超过 96 MiB","Project exceeds 96 MiB."));
      const res=await send("project",file);
      accept(res);
      e.demo=Object.values(e.slots).every(src=>src.metadata?.demo);
      shell();
    });
  }

  function captureConfig() {
    e.config.lfc=$("ev-lfc").value;
    e.config.alpha=$("ev-alpha").value;
    e.config.top=$("ev-top").value;
    e.config.log=$("ev-transform").value==="log";
    e.config.lock_rows=$("ev-lock").checked&&!$("ev-lock-box").hidden;
    root.querySelectorAll("[data-fit]").forEach(el=>{e.config.labels[+el.dataset.fit]=el.value;});
  }

  async function compute() {
    captureConfig();
    const fits=["fit_1","fit_2","fit_3"].filter(key=>e.slots[key]);
    if(!e.slots.fit_1 || (e.slots.fit_3&&!e.slots.fit_2)) {
      throw new Error(lang("请从 A 开始依次添加差异结果。","Add fit tables in order, beginning with A."));
    }
    if (!$("ev-lfc").value || !$("ev-alpha").value || (e.slots.matrix&&!$("ev-top").value)) {
      throw new Error(lang("请填写完整阈值与热图行数。","Enter the cutoffs and row count."));
    }
    const settings={labels:e.config.labels.slice(0,fits.length),alpha:Number(e.config.alpha),
      lfc:Number(e.config.lfc),top:e.slots.matrix?Number(e.config.top):120,log:e.config.log,lock_rows:!!e.config.lock_rows};
    if(settings.alpha<=0 || settings.alpha>1 || settings.lfc<0 || settings.lfc>100 || !Number.isInteger(settings.top) || settings.top<1 || settings.top>180) {
      throw new Error(lang("校正 P 范围为 (0, 1]，|log₂FC| 为 0–100，行数为 1–180 的整数。","Use 0 < alpha ≤ 1, fold change 0–100 and 1–180 whole rows."));
    }
    const res=await post("compare",{fits:fits.map(key=>e.slots[key].token),
      family:e.slots.family?.token,matrix:e.slots.matrix?.token,settings});
    accept(res,true);
    shell();
  }

  function refreshJobs(){
    return api("/api/charts/job-artifacts").then(jobs=>{
      if(JSON.stringify(e.jobs)!==JSON.stringify(jobs)) {
        e.jobs=jobs;
        if(e.initialized) sourceRows();
      }
      return jobs;
    });
  }

  async function openJob(job) {
    if(e.busy) return;
    if(!e.initialized) {
      e.initialized=true;
      shell(true);
    }
    switchView("evidence");
    await busy(lang("正在读取任务快照…","Reading result tables…"),async()=>{
      const jobs=await refreshJobs();
      const find=(id,kind)=>{
        const item=jobs.find(j=>j.job_id===id);
        return acceptable[kind].find(name=>item?.artifacts.some(a=>a.filename===name));
      };
      const family=job.config.plugin_id==="plant-gene-family";
      const id=family?job.config.linked_rnaseq_job_id:job.job_id;
      const sources={};
      const add=async(key,id,artifact)=>{
        if(artifact) sources[key]=await post("from-job",{job_id:id,artifact});
      };
      if(family) await add("family",job.job_id,find(job.job_id,"family"));
      if(id) {
        await add("fit_1",id,find(id,"fit"));
        await add("matrix",id,find(id,"matrix"));
      }
      if(!sources.family&&!sources.fit_1) throw new Error(lang("任务中未找到所需文件。","No matching tables in this job."));
      reset();
      for(const [key,source] of Object.entries(sources)) setSlot(key,source);
      if(sources.fit_1) await compute();
    });
  }

  function warnings(s) {
    const msgs={
      duplicates:lang("有分析使用了相同的输入文件。","Some fits have identical files."),
      different_ids:lang("各表的 ID 范围不同。空缺记录与未检验记录分别统计。","ID coverage differs by fit. Absent rows are tracked separately."),
      no_common:lang("各表之间没有共同受检的基因，请核对参考基因组和 ID。","No jointly tested genes. Check the reference and IDs."),
      missing_family:lang("部分家族成员在 A 中没有对应行。","Some family members are absent from A."),
      missing_matrix:lang("候选名单中有基因缺少表达行。","Some genes in the display pool lack profiles."),
      cutoff_tie:lang("选行边界存在并列方差，已按完整 ID 排序。","A tie at the display cutoff was resolved by gene ID."),
      no_variable:lang("没有符合条件的变异行，无法绘制热图。","No variable rows available for the heatmap."),
      contrast:lang("任务的比较标签不一致，须核对方向。","The contrast labels differ. Verify the comparison direction."),
    };
    const notes=s.warnings.filter(v=>msgs[v]).map(v=>msgs[v]);
    return notes.length?`<div class="ev-message" data-level="warning">${notes.map(esc).join(" ")}</div>`:"";
  }

  function display(){
    if(!access()) return change();
    const s=e.result.summary;
    $("ev-pending").hidden=true;
    const body=$("ev-results");
    body.hidden=false;
    const many=s.fits.length>1;
    const kpi=(title,num,filter,desc)=>`<button class="ev-kpi" data-subset="${filter}"><small>${title}</small><strong>${fmt(num)}</strong><span>${desc}</span></button>`;
    const callNote=lang("达到两项差异标准","Pass both cutoffs");
    body.innerHTML=`
      ${warnings(s)}
      <div class="cv"><div class="cv-light" id="ev-states">
        <strong>${lang("五种检验状态","Five differential states")}</strong>
        <div class="cv-bar">${["up","down","other","untested","absent"].map(k=>`<span class="cv-state">${k}${state.lang==="zh"?" · "+pretty(k):""}</span>`).join("")}</div>
        <small>${lang("other 已检验但未达到阈值。untested 有记录，未获得有效检验。absent 在该表中无记录。FitExplorer 用于查看单次拟合。","Other means tested below cutoff. Untested has a record without a valid test. Absent has no row in that fit. FitExplorer inspects one fit.")}</small>
      </div></div>
      <div class="ev-metrics">${many?[
        kpi(lang("差异基因并集","Union of calls"),s.union,"union",lang("至少一份结果达标","In at least one fit")),
        kpi(lang("全部共同检出","Called by all"),s.shared,"shared",pct(s.shared,s.union)+lang(" 的并集"," of union")),
        kpi(lang("检验不完整","Incomplete tests"),s.union-s.common_union,"incomplete",lang("已入并集，部分表未检验","In union, not all tested")),
        kpi(lang("方向相反","Opposing calls"),s.opposing,"conflict",lang("至少两份结果方向相反","Check contrast direction"))
      ].join(""):[
        kpi(lang("结果表基因","Genes in A"),s.fits[0].rows,"in_a",lang("拟合结果 A","Analysis A")),
        kpi(lang("达到阈值","Called"),s.fits[0].called,"primary",callNote),
        kpi(lang("没有有效检验","Untested"),s.fits[0].untested,"untested",lang("包括过滤或零计数","Includes filtered and all-zero")),
        s.has_family?kpi(lang("未匹配到 A","Missing from A"),s.pool-s.matched,"unmatched",lang("家族名单内","Within family list"))
          :kpi(lang("受检未达标","Other tested"),s.fits[0].tested-s.fits[0].called,"group:other",lang("至少一项未达标","Failed either cutoff"))
      ].join("")}</div>
      <div class="ev-panes">
        <div class="card ev-panel" id="ev-intersections"></div>
        <div class="card ev-panel" id="ev-display"></div>
      </div>
      <section class="card ev-explorer" id="ev-explorer" tabindex="-1">
        <div class="ev-row"><h2>${lang("逐基因核查","Inspect genes")} <span id="ev-count"></span></h2>
          <div class="ev-row">
            <button class="btn ghost small" id="ev-candidates" data-subset="candidates"></button>
            <button class="btn secondary small" data-export="table">${lang("导出筛选结果 TSV","Filtered TSV")}</button>
          </div>
        </div>
        <div id="ev-filters"></div>
        <div id="ev-table"></div>
      </section>
      <div class="card ev-deliver">
        <div><b>${lang("保存完整分析","Save this comparison")}</b><p>${lang("项目保留所有输入的 ID、表达量、检验结果、筛选和人工备注。分享前请核对权限和备注。","Projects include all IDs, expression values, test results, filters and personal notes. Review notes and permissions before sharing.")}</p></div>
        <button class="btn secondary" data-export="story">${t("add_story")}</button>
        <button class="btn secondary" data-export="svg">SVG</button>
        <button class="btn secondary" data-export="pdf">${lang("汇总图 PDF","Summary PDF")}</button>
        <button class="btn primary" data-export="zip">${lang("保存项目 ZIP","Save project ZIP")}</button>
      </div>`;
    intersections();
    breakdown();
    filters();
    pageTable();
  }

  async function busy(action,task) {
    if(e.busy) return;
    e.busy=true;
    root.setAttribute("aria-busy","true");
    root.querySelectorAll("fieldset").forEach(x => x.disabled=true);
    message(action);
    try {
      await task();
      if(e.msg===action)message();
    } catch (err) {
      message(err.message,"error");
      toast(err.message);
    } finally {
      e.busy=false;
      root.setAttribute("aria-busy","false");
      root.querySelectorAll("fieldset").forEach(x => x.disabled=false);
    }
  }

  function shell(open=false) {
    const formatBar=$("ev-format-bar");
    root.innerHTML=`
      <header class="view-header">
        <div><h1>${lang("基因证据","Gene evidence")}${lang("<small>Gene evidence</small>","")}</h1>
          <p>${lang("核对差异基因交集，追踪家族成员为何入图或缺席。","Trace differential calls, family membership and the profiles selected for display.")}</p>
        </div>
        <div class="header-actions">
          <button class="btn ghost" id="ev-demo" ${PlantStudies.available?"":"hidden"}>${lang("拟南芥案例","Arabidopsis study")}</button>
          <button class="btn secondary" id="ev-open">${lang("打开项目","Open project")}</button>
          <input type="file" id="ev-archive" accept=".zip" hidden>
          <button class="btn primary" id="ev-new">${icon("files")}${!e.demo&&!publicStudy()&&Object.keys(e.slots).length?lang("新建分析","New analysis"):lang("使用我的数据","Use my data")}</button>
        </div>
      </header>
      <div id="ev-format-bar"></div><div id="ev-citation"></div>
      <div id="ev-message" class="ev-message" role="status" hidden></div>
      <button class="ev-link" id="ev-undo" hidden>↶ ${lang("恢复上一个分析","Restore previous analysis")}</button>
      <fieldset id="ev-form">
        <div class="ev-config card">
          <details id="ev-inputs" ${open?"open":""}>
            <summary><span>${lang("输入与来源","Inputs & sources")}</span><span id="ev-origin"></span></summary>
            <div class="ev-help">${lang("A 是家族核查的基准。可额外对比 B、C 两张同一参考版本、同一比较方向的完整结果表。请勿只提供筛选后的差异基因。","Use complete results for up to three fits on the same reference and contrast direction. A is the reference for the family audit. Do not use prefiltered gene lists.")}</div>
            <div id="ev-sources"></div>
            <div class="ev-input-footer">
              <span>${lang("单表 ≤ 32 MiB · TSV、CSV、单页 XLSX 或压缩文本 .gz","Up to 32 MiB per table · TSV, CSV, one-sheet XLSX or gzip text")}</span>
              <label>${lang("下次导入表达矩阵单位","Next matrix unit")}
                <select id="ev-unit"><option value="unspecified">${lang("未声明","Unspecified")}</option><option>CPM</option><option>TPM</option></select>
              </label>
              <label>${lang("下次导入编码","Next import encoding")}
                <select id="ev-encoding"><option value="auto">${lang("自动","Auto")}</option><option value="utf-8-sig">UTF-8</option><option value="gb18030">GB18030</option><option value="utf-16">UTF-16</option></select>
              </label>
              <button class="btn ghost small" id="ev-paste">${lang("粘贴基因名单","Paste a gene list")}</button>
            </div>
            <details class="ev-guide"><summary>${lang("列名、阈值与选行规则","Columns, thresholds and selection")}</summary>
              <p>${lang("差异表需要基因 ID、带方向的 log₂ 倍数变化和已校正 P 值。可用 DESeq2 的 gene_id、log2FoldChange、padj，或 edgeR 的 gene_id、logFC、FDR。NA 表示缺少检验值。","Fit tables need a gene ID, signed log₂ fold change and an adjusted P value. Use gene_id, log2FoldChange, padj or gene_id, logFC, FDR. NA denotes missing statistics.")}</p>
              <p>${lang("家族表使用 gene_id，可选 family_name、chrom。也可粘贴一列 ID。矩阵用 gene_id 和 2–32 个非负表达量样本列，请优先使用同一单位的 TPM 或 CPM。","Family tables use gene_id and optionally family_name and chrom. A plain list also works. Provide gene_id and 2–32 non-negative sample columns in the same units, preferably TPM or CPM.")}</p>
              <p>${lang("只去掉首尾空格，保留前导零、版本后缀和大小写。用绝对值达到门槛且不为零、校正 P 严格小于门槛定义差异。调阈值不会重新拟合。","IDs retain case, leading zeros and suffixes. Outer spaces are trimmed. Calls require a nonzero absolute effect at or above the cutoff and adjusted P strictly below alpha. No model is refitted.")}</p>
              <p>${lang("家族名单只限定下方选行范围，不改变全表交集。按变换后样本方差降序选取有变化的行，同分时按 ID 排序。行 z 分数使用总体标准差。","A family list limits the display pool only. Variable profiles are ordered by sample variance after the selected transform, with gene ID as a tie-breaker. Row z scores use population SD.")}</p>
            </details>
          </details>
          <div class="ev-thresholds">
            <label>|log₂FC| ≥ <input id="ev-lfc" type="number" min="0" max="100" step="any"></label>
            <label>${lang("校正 P","Adj. P")} &lt; <input id="ev-alpha" type="number" min="0" max="1" step="any"></label>
            <label id="ev-top-box">${lang("热图行数","Top rows")}<input id="ev-top" type="number" min="1" step="1" max="180"></label>
            <label id="ev-transform-box">${lang("方差排序","Rank by variance")}<select id="ev-transform"><option value="log">log₂(x + 1)</option><option value="raw">${lang("原始数值","Input values")}</option></select></label>
            <button id="ev-apply" class="btn primary">${lang("更新结果","Update")}</button>
          </div>
          <label id="ev-lock-box" class="pf-ev-lock"><input type="checkbox" id="ev-lock">
            ${lang("锁定网络图和热图为同一批基因。取所有流程均达标、在当前范围内且表达有变化的成员，按方差选前 N 行。","Lock the network and heatmap to the same IDs. Take the top N varying profiles in the current pool called by all fits.")}</label>
        </div>
        <div id="ev-pending" class="ev-message" hidden></div>
        <div id="ev-results" hidden></div>
      </fieldset>
      <dialog id="ev-dialog" aria-labelledby="ev-dialog-title"></dialog>`;
    $("ev-lfc").value=e.config.lfc;
    $("ev-alpha").value=e.config.alpha;
    $("ev-top").value=e.config.top;
    $("ev-transform").value=e.config.log?"log":"raw";
    $("ev-lock").checked=!!e.config.lock_rows;
    if(formatBar?.dataset.lang===state.lang)$("ev-format-bar").replaceWith(formatBar);
    else window.InputFormats?.mount($("ev-format-bar"),"Evidence");
    $("ev-encoding").value=e.encoding;
    sourceRows();
    display();
    message(e.msg,e.level);
    $("ev-form").disabled=e.busy;
  }

  function sourceRows() {
    $("ev-undo").hidden=!e.previous;
    const names = {fit_1:lang("差异结果 A","Fit A"),fit_2:lang("差异结果 B","Fit B"),fit_3:lang("差异结果 C","Fit C"),
      family:lang("家族 / 名单","Family / list"),matrix:lang("表达矩阵","Expression")};
    const count = Object.values(e.slots).filter(s=>s.kind==="fit").length;
    const sample = Object.values(e.slots).some(s=>s.metadata?.demo);
    const labels = [count ? lang(count+" 份差异表",count+" fit"+(count===1?"":"s")):lang("请导入 A","Add fit A")];
    if (e.slots.family) labels.push(fmt(e.slots.family.rows)+lang(" 个成员"," members"));
    if (e.slots.matrix) labels.push(e.slots.matrix.columns.length+lang(" 个样本"," samples")+" · "+(["TPM","CPM"].includes(e.slots.matrix.metadata?.unit)?e.slots.matrix.metadata.unit:lang("单位未声明","unit unspecified")));
    $("ev-citation").innerHTML=publicStudy()?PlantStudies.citation("evidence",true):"";
    $("ev-origin").innerHTML=`${publicStudy()?"GSE289280 · ":""}${sample?`<b class="ev-demo">${lang("模拟数据","Simulated")}</b>`:""} ${labels.join(" · ")}`;
    $("ev-top-box").hidden=$("ev-transform-box").hidden=!e.slots.matrix;
    $("ev-lock-box").hidden=!e.slots.matrix||!e.slots.fit_2;
    if($("ev-lock-box").hidden)$("ev-lock").checked=e.config.lock_rows=false;
    $("ev-sources").innerHTML=Object.keys(kinds).map((key,i)=>{
      const src=e.slots[key];
      const kind=kinds[key];
      const list=[];
      for(const job of e.jobs) {
        for(const a of job.artifacts.filter(a=>acceptable[kind].includes(a.filename))){
          const val=JSON.stringify([job.job_id,a.filename]);
          list.push(`<option value="${esc(val)}">${esc(job.job_name)} · ${esc(a.filename)} · ${esc(job.job_id.slice(-6))}</option>`);
        }
      }
      const label = src?.metadata?.contrast || "";
      const hint=src?.metadata?.ambiguous_encoding;
      const idPreview=src?`${src.metadata.encoding} · ${src.sample_ids.join(" · ")}`:"";
      const info = src ? `<span title="${esc(src.name)}">${esc(src.name)}</span><small title="SHA-256  ${esc(src.sha256)}">${fmt(src.rows)} ${lang("行","rows")} · ${esc(label || src.sha256.slice(0,10))}</small>
        <small class="ev-id-preview" title="${esc(idPreview)}">${esc(idPreview)}</small>${hint?`<small class="ev-ambiguous">${lang("可能是 GB18030，请核对 ID。乱码时选定编码后重新导入。","May also be GB18030. Check IDs and reimport with an explicit encoding if needed.")}</small>`:""}`
        : `<small>${key==="fit_1"?lang("必填","Required"):lang("可选","Optional")} · ${kind==="fit"?"deg_results.tsv":kind==="family"?"family_members.tsv":"TPM / CPM"}</small>`;
      return `<div class="ev-source" data-source="${key}">
        <b>${names[key]}</b>
        ${kind==="fit"?`<input class="ev-label" data-fit="${i}" value="${esc(e.config.labels[i]||"ABC"[i])}" maxlength="40" aria-label="${names[key]} ${lang("名称","label")}">`:`<span class="ev-slot-note">${kind==="family"?"gene_id":"2–32 "+lang("个样本","samples")}</span>`}
        <div class="ev-filelabel">${info}</div>
        <select data-ev-job="${key}" aria-label="${names[key]} ${lang("任务","job")}" ${list.length?"":"disabled"}><option value="">${list.length?lang("从任务选择","Choose a job"):lang("暂无对应任务","No matching jobs")}</option>${list.join("")}</select>
        <div class="ev-slot-actions"><input type="file" id="ev-file-${key}" data-ev-file="${key}" hidden accept=".tsv,.csv,.xlsx,.txt,.gz">
        <button class="btn secondary small" data-pick="${key}">${lang("选择文件","Browse")}</button>
        <button class="icon-btn" data-remove="${key}" aria-label="${lang("清除","Remove")} ${names[key]}" ${src?"":"disabled"}>×</button></div>
      </div>`;
    }).join("");
    $("ev-apply").disabled=!e.slots.fit_1;
  }


  function intersections(){
    const s=e.result.summary, many=s.fits.length>1;
    const total=e.scope?s.common_union:s.union;
    const combos=s.patterns.map(r=>{
      const count=e.scope?r.common:r.count;
      const mask=[...r.pattern].map((v,i)=>v==="1"?"ABC"[i]:"").join("+");
      const dots=`<span class="ev-dots" aria-hidden="true">${[...r.pattern].map(v=>`<i class="${v==="1"?"on":""}"></i>`).join("")}</span>`;
      return `<button class="ev-combo" data-pattern="${r.pattern}" aria-label="${mask} · ${fmt(count)}" title="${mask}">
        ${dots}<span class="ev-track"><i style="width:${total?100*count/total:0}%"></i></span><b>${fmt(count)}</b><small>${pct(count,total)}</small>
      </button>`;
    }).join("");
    const legend=s.fits.map(f=>`<span title="${esc(f.label)}"><b>${f.tag}</b>${esc(f.label)}</span>`).join("");
    const pair=s.pairs.map(p=>`<tr><th>${p.pair}</th><td>${fmt(p.shared)}</td><td>${fmt(p.union)}</td><td>${p.jaccard==null?"—":p.jaccard.toFixed(4)}</td><td>${fmt(p.opposing)}</td></tr>`).join("");
    const table=`<div class="ev-scroll"><table><thead><tr><th>${lang("分析","Fit")}</th><th>${lang("受检","Tested")}</th><th>${lang("上调","Higher")}</th><th>${lang("下调","Lower")}</th><th>${lang("未检验","Untested")}</th></tr></thead>
      <tbody>${s.fits.map(f=>`<tr><th>${f.tag}</th><td>${fmt(f.tested)}</td><td>${fmt(f.up)}</td><td>${fmt(f.down)}</td><td>${fmt(f.untested)}</td></tr>`).join("")}</tbody></table></div>
      <div class="ev-volcano">${s.fits.filter(f=>f.tested).map(f=>`<button class="ev-link" data-chart="volcano_plot" data-tag="${f.tag}">${lang("火山图","Volcano")} ${f.tag} ↗</button>`).join("")}</div>`;
    const box=$("ev-intersections");
    box.innerHTML=`<div class="ev-row"><h2>${many?lang("精确交集","Exact intersections"):lang("差异检验","Test status")}</h2>
      ${many?`<div class="ev-switch"><button data-scope="all" aria-pressed="${!e.scope}">${lang("全表","All")}</button><button data-scope="common" aria-pressed="${e.scope}">${lang("共同受检","Jointly tested")}</button></div>`:""}</div>
      <div class="ev-legend">${legend}</div>
      ${many?`<p class="ev-help">${e.scope
        ?lang("仅比较全部受检的 "+fmt(s.common_tested)+" 个基因。","Restricted to "+fmt(s.common_tested)+" genes eligible in every fit.")
        :lang("实点表示达标，空点包括未达标、未检验和缺失。","Filled dots indicate calls. Open dots include untested and missing genes.")}</p>
       <div class="ev-combo ev-head"><span class="ev-dots">${s.fits.map(f=>`<b>${f.tag}</b>`).join("")}</span>
        <span>${lang("并集","Union")} · ${fmt(total)}</span><span>${lang("基因","Genes")}</span><span>${lang("占比","Share")}</span></div>
        <div class="ev-patterns">${combos}</div>
        <details class="ev-pair"><summary>${lang("两两交集和各表检验结果","Pairwise overlap and fit totals")}</summary>
          <p class="ev-help">${lang("下表使用各自完整结果，不受上方切换影响。","Totals use each full fit and are independent of the switch.")}</p>
          <div class="ev-scroll"><table><thead><tr><th>${lang("比较","Pair")}</th><th>${lang("共有","Shared")}</th><th>${lang("并集","Union")}</th><th>Jaccard</th><th>${lang("反向","Opposite")}</th></tr></thead><tbody>${pair}</tbody></table></div>
          ${table}
        </details>
        <div class="ev-footer"><span>${lang("点任意一行核对成员","Select a row to inspect IDs")}</span>
          <button class="btn secondary small" data-chart="network_venn">${lang("编辑交集图","Edit set plot")} →</button></div>`:
        `${table}<p>${lang("可在输入与来源中添加 B、C 两份结果表，对照精确交集、共同受检范围和方向分歧。","Add fit B or C above to compare exact sets, joint eligibility and effect directions.")}</p>
         <div class="ev-footer"><button class="btn secondary small" data-action="inputs">${lang("添加对照结果","Add fits")}</button></div>`}`;
  }

  function breakdown(){
    const s=e.result.summary;
    const p=s.profile;
    const names=s.breakdown.filter(r=>r.total || ["called","other"].includes(r.group));
    const metrics=names.map(r=>`<button class="ev-group ${p?"":"no-profile"}" data-subset="group:${r.group}">
      <span>${pretty(r.group)}</span>
      <span class="ev-track"><i style="width:${p?(r.total?100*r.displayed/r.total:0):100*r.total/s.pool}%"></i></span>
      ${p?`<b>${fmt(r.displayed)}</b><span>${fmt(r.remaining)}</span>`:""}<b>${fmt(r.total)}</b>
      </button>`).join("");
    const actions=p?`<div class="ev-quick">
        <button data-subset="selected"><strong>${fmt(p.selected)}</strong> ${lang("已入图","Shown")}</button>
        <button data-subset="omitted"><strong>${fmt(s.omitted)}</strong> ${lang("达标未入图","Calls omitted")}</button>
        <button data-subset="extra"><strong>${fmt(s.extra)}</strong> ${lang("入图未达标","Other tested shown")}</button>
      </div>`:"";
    const ptext=p?lang("按"+(s.settings.log?" log₂(x + 1) ":"原始数值")+"的方差排序，"+fmt(p.varying)+" 行有变化，"+fmt(p.constant)+" 行恒定，"+fmt(p.missing)+" 行缺失。","Ranked by variance of "+(s.settings.log?"log₂(x + 1)":"input values")+". "+fmt(p.varying)+" varying, "+fmt(p.constant)+" constant, "+fmt(p.missing)+" missing."):
      lang("可加入表达矩阵，查看按方差选行时哪些达标基因没有出现在热图中。","Add a matrix to check which qualifying genes were omitted by variance selection.");
    $("ev-display").innerHTML=`<div class="ev-row"><h2>${p?lang("热图选行核查","Heatmap selection"):lang("成员检验状态","Member status")}</h2>
      <span class="ev-tag">${s.has_family?lang("家族名单","Family list"):lang("分析 A","Fit A")} · ${fmt(s.pool)}</span></div>
      <p class="ev-help">${s.has_family?lang("基准 A 匹配 ","Matched to A ")+fmt(s.matched)+" / "+fmt(s.pool)+" · ":""}${p?lang("已入图的达标基因","Calls shown")+" "+fmt(s.retained)+" / "+fmt(s.primary_hits):lang("按结果表 A 的检验状态分类。","Classified by analysis A.")}</p>
      ${p&&s.fits.length>1?`<div class="pf-ev-rule">
        <strong>${s.settings.lock_rows?lang("选行已锁定","Row lock on"):lang("分别选行","Independent row selection")}</strong>
        <span>${lang("全部流程共同达标","Called by all")} ${fmt(p.network_intersection)} · ${lang("范围内","In pool")} ${fmt(p.pool_intersection)} · ${lang("有变异表达","Varying")} ${fmt(p.shared_variable)} · ${lang("两图共有","Shown in both")} ${fmt(p.displayed_intersection)}</span>
        <small>${s.settings.lock_rows?lang("两图导出相同 ID。上方交集统计保留原始范围。","Both charts export identical IDs. The intersection table retains the original universe."):lang("网络按各流程的效应与校正 P 选成员。热图按表达方差选行，可包含未检验成员。可在输入区锁定。","The network uses each fit’s calls. The heatmap ranks by variance and may include untested members. Lock rows in Inputs.")}</small>
      </div>`:""}
      ${actions}
      <div class="ev-group ev-head ${p?"":"no-profile"}"><span>${lang("A 中的状态","Status in A")}</span><span></span>${p?`<span>${lang("入图","Shown")}</span><span>${lang("未入图","Left out")}</span>`:""}<span>${lang("总数","Total")}</span></div>
      ${metrics}<p class="ev-help">${ptext}</p>
      <div class="ev-footer">
        ${s.has_family?`<button class="ev-link" data-subset="family">${lang("查看家族成员","Inspect family")}</button>`:`<button class="ev-link" data-action="inputs">${lang("限定家族名单","Add family list")}</button>`}
        ${p?`<button class="btn secondary small" data-chart="radial_heatmap" ${p.selected?"":"disabled"}>${lang("编辑环形热图","Edit heatmap")} →</button>`:
        `<button class="btn secondary small" data-action="inputs">${lang("添加表达矩阵","Add matrix")}</button>`}
      </div>`;
  }

  function options(s) {
    const o={all:lang("全部基因","All genes"),in_a:lang("A 表内基因","Genes in A"),primary:lang("A 达到阈值","Calls in A"),untested:lang("A 未检验","Untested in A")};
    o.candidates=lang("我的候选","My candidates");
    if(s.fits.length>1) Object.assign(o,{union:lang("差异基因并集","Union"),shared:lang("共同检出","Called by all"),
      conflict:lang("方向相反","Opposing calls"),incomplete:lang("检验不完整","Incomplete tests")});
    if(s.has_family) Object.assign(o,{family:lang("家族成员","Family members"),unmatched:lang("未匹配到 A","Not in A")});
    if(s.profile) Object.assign(o,{selected:lang("已入图","Shown"),omitted:lang("达标未入图","Calls omitted"),
      extra:lang("入图未达标且已受检","Other tested shown"),missing_matrix:lang("无表达行","Missing profile")});
    if(s.fits.length>1) for(const p of s.patterns){
      o["pattern:"+p.pattern]=lang("精确交集 ","Exact ")+[...p.pattern].map((bit,i)=>bit==="1"?"ABC"[i]:"").filter(Boolean).join("+");
    }
    for(const g of s.breakdown) o["group:"+g.group]=lang("范围内 · ","Pool · ")+pretty(g.group);
    return o;
  }

  const choices=(obj,value)=>Object.entries(obj).map(([k,v])=>`<option value="${esc(k)}" ${value===k?"selected":""}>${esc(v)}</option>`).join("");
  function filters(){
    const s=e.result.summary;
    const f=e.filters;
    const sorts={gene:lang("基因 ID","Gene ID"),A_padj:lang("A 校正 P","A adj. P"),A_log2FC:"A log₂FC",abs_lfc:"A |log₂FC|"};
    if (s.profile) sorts.variance_rank=lang("方差排名","Variance rank");
    $("ev-filters").innerHTML=`<div class="ev-query">
      <input type="search" id="ev-search" aria-label="${lang("搜索基因","Search genes")}" placeholder="${lang("基因 ID 或家族名","Gene ID or family name")}" value="${esc(f.query)}" maxlength="256">
      <select id="ev-subset" aria-label="${lang("基因范围","Subset")}">${choices(options(s),f.subset)}</select>
      <select id="ev-sort" aria-label="${lang("排序依据","Sort by")}">${choices(sorts,f.sort)}</select>
      <button class="btn secondary small" id="ev-dir" title="${lang("切换排序方向","Reverse sort")}">${f.desc?"↓":"↑"}</button>
      </div>
      <div class="ev-checks">
        <label><input type="checkbox" id="ev-exact" ${f.exact?"checked":""}>${lang("精确 ID","Exact ID")}</label>
        ${s.fits.length>1?`<label><input type="checkbox" id="ev-common" ${f.common?"checked":""}>${lang("仅共同受检","Jointly tested")}</label>`:""}
        ${s.has_family?`<label><input type="checkbox" id="ev-family" ${f.family?"checked":""}>${lang("仅家族成员","Family only")}</label>`:""}
        <button class="ev-link" id="ev-clear">${lang("清空筛选","Clear filters")}</button>
      </div>`;
  }

  function badge(kind){
    return `<span class="ev-state" data-state="${esc(kind)}">${esc(pretty(kind))}</span>`;
  }

  function pageTable(){
    if(!access() || !e.page) return;
    const {page,rows,total,size}=e.page;
    const s=e.result.summary;
    const pages=Math.max(1,Math.ceil(total/size));
    const columns=[lang("基因 ID","Gene ID"),...s.fits.map(f=>f.tag),"A log₂FC",lang("A 校正 P","A adj. P"),...(s.profile?[lang("方差排名","Rank"),lang("选行","Display")]:[])];
    $("ev-count").textContent=fmt(total)+" / "+fmt(s.rows);
    $("ev-candidates").textContent="★ "+lang("我的候选","Candidates")+" · "+e.notes.size;
    $("ev-candidates").setAttribute("aria-pressed",String(e.filters.subset==="candidates"));
    const body=rows.map(row=>`<tr>
      <td>${star(row.gene_id)}<button class="ev-link" data-gene="${esc(row.gene_id)}">${esc(row.gene_id)}</button>${row.family_name?`<small>${esc(row.family_name)}</small>`:""}${e.notes.get(row.gene_id)?`<small class="ev-note">${esc(e.notes.get(row.gene_id))}</small>`:""}</td>
      ${s.fits.map(f=>`<td>${badge(row[f.tag+"_state"])}</td>`).join("")}
      <td title="${esc(row.A_log2FC??"—")}">${statistic(row.A_log2FC,s.settings.lfc)}</td>
      <td title="${esc(row.A_padj??"—")}">${statistic(row.A_padj,s.settings.alpha)}</td>
      ${s.profile?`<td>${row.variance_rank??"—"}</td><td>${badge(row.selection)}</td>`:""}</tr>`).join("");
    $("ev-table").innerHTML=`<div class="ev-scroll">
      <table><thead><tr>${columns.map(n=>`<th>${esc(n)}</th>`).join("")}</tr></thead><tbody>${body}</tbody></table>
      ${!rows.length?`<p class="ev-empty">${lang("没有符合条件的基因。试试清空筛选。","No matching genes. Try clearing the filters.")}</p>`:""}</div>
      <div class="ev-footer"><span>${lang("点基因 ID 查看每份结果的原始数值","Select an ID to inspect unrounded statistics")}</span>
      <div class="ev-page"><button class="btn secondary small" data-page="${page-1}" ${page===1?"disabled":""}>${lang("上一页","Prev")}</button>
      <span>${fmt(page)} / ${fmt(pages)}</span><button class="btn secondary small" data-page="${page+1}" ${page>=pages?"disabled":""}>${lang("下一页","Next")}</button></div></div>`;
  }

  async function loadPage(page=1,focus=false) {
    if(!access()) return;
    const seq=++e.seq;
    clearTimeout(e.timer);
    const key=e.result.id;
    const table=$("ev-table");
    table.setAttribute("aria-busy","true");
    try {
      const result=await post(key+"/rows?page="+page,{...e.filters,candidates:e.filters.subset==="candidates"?[...e.notes.keys()]:[]});
      if(seq!==e.seq || !access() || key!==e.result.id) return;
      e.page=result;
      pageTable();
      if(focus && visible()){
        $("ev-explorer").focus({preventScroll:true});
        $("ev-explorer").scrollIntoView({block:"start"});
      }
    } catch(err){
      if(seq===e.seq) {
        table.textContent=err.message;
        $("ev-count").textContent="";
      }
    } finally {
      if(seq===e.seq) table.removeAttribute("aria-busy");
    }
  }

  function choose(subset,common=false){
    e.filters={...blank(),subset,common};
    if(subset==="selected") e.filters.sort="variance_rank";
    filters();
    return loadPage(1,true);
  }

  function modal(title,content){
    const dialog=$("ev-dialog");
    dialog.innerHTML=`<div class="ev-row"><h2 id="ev-dialog-title">${esc(title)}</h2>
      <button class="icon-btn" id="ev-close" aria-label="${lang("关闭","Close")}">×</button></div>${content}`;
    $("ev-close").onclick=()=>dialog.close();
    dialog.onclick=evt=>{if(evt.target===dialog && (evt.clientX<dialog.getBoundingClientRect().left || evt.clientX>dialog.getBoundingClientRect().right || evt.clientY<dialog.getBoundingClientRect().top || evt.clientY>dialog.getBoundingClientRect().bottom))dialog.close();};
    dialog.showModal();
  }

  function pasteList(){
    modal(lang("粘贴家族成员或关注基因","Paste family members or genes"),`
      <p>${lang("每行一个完整 ID，可含 gene_id 表头。也可直接粘贴含该列的制表符表格。","One exact ID per row, optionally starting with gene_id. TSV with a gene_id column is also accepted.")}</p>
      <textarea id="ev-list" rows="8" placeholder="gene_id&#10;DemoA01&#10;DemoC02"></textarea>
      <button class="btn primary" id="ev-use-list">${lang("使用名单","Use list")}</button>`);
    $("ev-list").focus();
    $("ev-use-list").onclick=()=>{
      const text=$("ev-list").value;
      if(!text.trim()) return;
      $("ev-dialog").close();
      fileInput("family",new File([text],"members.tsv",{type:"text/plain"}),"utf-8-sig");
    };
  }

  function star(id) {
    const marked=e.notes.has(id);
    const title=marked?lang("编辑或移除候选","Edit or remove candidate"):lang("加入候选","Add candidate");
    return `<button class="ev-star" data-mark="${esc(id)}" title="${title}" aria-label="${title} ${esc(id)}" aria-pressed="${marked}">${marked?"★":"☆"}</button>`;
  }

  function annotate(id,note) {
    if(note===null) e.notes.delete(id);
    else {
      if(!e.notes.has(id) && e.notes.size>=500) {
        toast(lang("每个项目最多标记 500 个候选。","Limit of 500 candidates per project."));
        return;
      }
      e.notes.set(id,note);
    }
    const dialog=$("ev-dialog");
    if(dialog.open) dialog.close();
    if(e.filters.subset==="candidates" && note===null) return loadPage(e.page.page);
    pageTable();
    Array.from(root.querySelectorAll("[data-mark]")).find(b=>b.dataset.mark===id)?.focus({preventScroll:true});
  }

  async function gene(id){
    const current=e.result;
    const row=await post(current.id+"/gene",{gene_id:id});
    if(!access() || e.result!==current || !visible()) return;
    const s=e.result.summary;
    const details=s.fits.map(f=>{
      const a=f.tag;
      const sc=row[a+"_state"];
      const reason=row[a+"_reason"];
      return `<tr><td>${a} · ${esc(f.label)}</td>
        <td>${row[a+"_log2FC"]??"—"}</td><td>${row[a+"_padj"]??"—"}</td><td>${badge(sc)}
        ${sc==="untested" && reason!=="untested"?`<small>${esc(pretty(reason))}</small>`:""}</td>
        <td>${["up","down","other"].includes(sc)?`<button class="ev-link" data-chart="volcano_plot" data-tag="${a}" data-pin="${esc(id)}">${lang("定位","Locate")} ↗</button>`:"—"}</td></tr>`;
    }).join("");
    const tags=[row.family_name,row.chrom,row.family?lang("家族成员","In family"):s.has_family?lang("不在名单中","Outside list"):""].filter(Boolean);
    const heat=row.profile?.map(p=>`<tr><td>${esc(p.sample)}</td><td>${num(p.raw)}</td><td>${num(p.x)}</td>
      <td><span class="ev-spark" style="--value:${Math.min(50,Math.abs(p.z)*50/Math.max(1,...row.profile.map(v=>Math.abs(v.z))))}%" data-neg="${p.z<0}"><i></i></span>${num(p.z)}</td></tr>`).join("");
    const scope=s.profile?`<h3>${lang("热图选行","Heatmap selection")} · ${esc(pretty(row.selection))}</h3>
      <p>${lang("方差排名","Rank")} ${row.variance_rank??"—"}　/　${lang("样本方差","Variance")} ${num(row.variance)}</p>
      ${heat?`<div class="ev-scroll"><table><thead><tr><th>${lang("样本","Sample")}</th>
        <th>${lang("原值","Value")}</th><th>${s.settings.log?"log₂(x+1)":lang("未变换","Unchanged")}</th>
        <th>${lang("行 z 分数","Row z")}</th></tr></thead><tbody>${heat}</tbody></table></div>`:""}`:"";
    modal(id,`
      <div class="ev-row"><span>${esc(tags.join(" · "))}</span><button class="btn ghost small" id="ev-copy">${lang("复制 ID","Copy ID")}</button></div>
      <div class="ev-annotation">
        <input type="text" id="ev-annotation" maxlength="320" aria-label="${lang("候选备注","Candidate note")}" placeholder="${lang("备注（可选），保存在项目 ZIP 内","Optional note, saved with the project ZIP")}">
        <button class="btn secondary small" id="ev-save-note">★ ${e.notes.has(id)?lang("更新备注","Update note"):lang("加入候选","Add candidate")}</button>
        ${e.notes.has(id)?`<button class="btn ghost small" id="ev-remove-note">${lang("移除候选和备注","Remove with note")}</button>`:""}
      </div>
      ${row.opposing_calls?`<div class="ev-message" data-level="warning">${lang("结果方向相反。请先核实处理组和对照组顺序。","Opposing hits. Verify contrast direction first.")}</div>`:""}
      <div class="ev-scroll"><table><thead><tr><th>${lang("分析","Fit")}</th><th>log₂FC</th>
        <th>${lang("校正 P","Adj. P")}</th><th>${lang("检验状态","State")}</th><th>${lang("火山图","Volcano")}</th></tr></thead><tbody>${details}</tbody></table></div>
      ${scope}`);
    const entry=$("ev-annotation");
    entry.value=e.notes.get(id)||"";
    $("ev-save-note").onclick=()=>annotate(id,entry.value.replace(/[\x00-\x1f\x7f]/g," ").trim());
    entry.onkeydown=event=>{if(event.key==="Enter"&&!event.isComposing)$("ev-save-note").click();};
    if($("ev-remove-note"))$("ev-remove-note").onclick=()=>annotate(id,null);
    $("ev-copy").onclick=async()=>{try{await copyText(id);$("ev-copy").textContent=lang("已复制","Copied");}catch{toast(lang("请手动复制","Copy the ID manually."));}};
  }

  async function download(format){
    const req={fmt:format==="story"?"svg":format,filters:{...e.filters},scope:e.scope,page:e.page?.page||1,notes:Object.fromEntries(e.notes)};
    const res=await post(e.result.id+"/export",req);
    if(format==="story"){
      const svg=await Story.svgFile(res.file);
      await Story.add({name:lang("基因证据汇总","Gene evidence summary"),source:t("nav_evidence"),svg,
        method:"BH · "+e.config.alpha+"   |log₂FC| · "+e.config.lfc,
        caption:lang("按比较核对可检验范围，缺测和未检验不作为阴性。","Check test eligibility for each contrast. Do not count missing or untested genes as negatives."),
        demo:e.demo||e.result.summary.warnings.includes("demo")});
      return;
    }
    const bridge=window.pywebview?.api;
    if(bridge?.save_chart){
      if(await bridge.save_chart(res.render_id,res.format)) toast(t("bc_saved"));
      return;
    }
    const a=document.createElement("a");
    const qs=new URLSearchParams({download:"1"});
    if(FILE_TOKEN) qs.set("token",FILE_TOKEN);
    a.href=res.file+"?"+qs.toString();
    a.download=res.name;
    document.body.append(a);
    a.click();
    a.remove();
  }

  async function openChart(chart,tag,pin){
    const prepared=await post(e.result.id+"/chart",{chart,common:e.scope,tag:tag||"A",pins:pin?[pin]:[]});
    if(!visible())return;
    if($("ev-dialog").open) $("ev-dialog").close();
    switchStudioTab("gallery");
    switchView("studio");
    await window.BioCharts.openPrepared(prepared);
  }

  root.addEventListener("click", evt=>{
    const b=evt.target.closest("button");
    if(!b || e.busy || b.disabled) return;
    const d=b.dataset;
    if(b.id==="ev-new") return reset();
    if(b.id==="ev-undo") return undo();
    if(b.id==="ev-demo") return useStudy();
    if(b.id==="ev-open") return $("ev-archive").click();
    if(b.id==="ev-paste") return pasteList();
    if(d.pick) return $("ev-file-"+d.pick).click();
    if(d.remove){
      remember();
      e.notes.clear();
      delete e.slots[d.remove];
      change();
      return sourceRows();
    }
    if(b.id==="ev-apply") return busy(lang("正在比较差异结果…","Comparing fits…"),compute);
    if(!access()) return;
    if(d.scope){
      e.scope=d.scope==="common";
      intersections();
      return;
    }
    if(d.action==="inputs"){
      $("ev-inputs").open=true;
      $("ev-inputs").scrollIntoView({block:"start"});
      return;
    }
    if(d.pattern) return choose("pattern:"+d.pattern,e.scope);
    if(d.subset) return choose(d.subset);
    if(b.id==="ev-dir"){
      e.filters.desc=!e.filters.desc;
      b.textContent=e.filters.desc?"↓":"↑";
      return loadPage();
    }
    if(b.id==="ev-clear") return choose("all");
    if(d.page) return loadPage(Number(d.page),true);
    if(d.mark) {
      if(e.notes.get(d.mark)) return busy(lang("正在读取候选…","Loading candidate…"),()=>gene(d.mark));
      return annotate(d.mark,e.notes.has(d.mark)?null:"");
    }
    if(d.gene) return busy(lang("正在读取基因…","Reading gene…"),()=>gene(d.gene));
    if(d.export) return busy(lang("正在准备导出…","Preparing export…"),()=>download(d.export));
    if(d.chart) return busy(lang("正在准备工坊输入…","Preparing the workbench…"),()=>openChart(d.chart,d.tag,d.pin));
  });

  root.addEventListener("input",evt=>{
    const el=evt.target;
    if(e.busy) return;
    if(el.id==="ev-search"){
      e.filters.query=el.value;
      e.seq++;
      clearTimeout(e.timer);
      $("ev-table").setAttribute("aria-busy","true");
      e.timer=setTimeout(()=>loadPage(),190);
    } else if(["ev-alpha","ev-lfc","ev-top"].includes(el.id) || el.matches("[data-fit]")){
      captureConfig();
      change();
    }
  });

  root.addEventListener("change",evt=>{
    if(e.busy) return;
    const el=evt.target;
    const key=el.dataset.evJob;
    if(key && el.value){
      const [job_id,artifact]=JSON.parse(el.value);
      el.value="";
      return busy(lang("读取任务结果…","Reading job…"),async()=>{
        const src=await post("from-job",{job_id,artifact});
        setSlot(key,src);
      });
    }
    if(el.type==="file"){
      const file=el.files?.[0];
      el.value="";
      return el.id==="ev-archive"?project(file):fileInput(el.dataset.evFile,file);
    }
    if(el.id==="ev-encoding"){
      e.encoding=el.value;
      return;
    }
    if(el.id==="ev-transform"||el.id==="ev-lock"){
      captureConfig();
      return change();
    }
    if(!access())return;
    const field=el.id.slice(3);
    if(["subset","sort","exact","common","family"].includes(field)){
      e.filters[field]=el.type==="checkbox"?el.checked:el.value;
      loadPage();
    }
  });

  root.addEventListener("dragover",evt=>{
    if(!evt.dataTransfer?.types.includes("Files"))return;
    evt.preventDefault();
    evt.target.closest("[data-source]")?.classList.add("dragging");
  });
  root.addEventListener("dragleave",evt=>{
    evt.target.closest("[data-source]")?.classList.remove("dragging");
  });
  root.addEventListener("drop",evt=>{
    evt.preventDefault();
    const row=evt.target.closest("[data-source]");
    row?.classList.remove("dragging");
    if(e.busy) return;
    const files=evt.dataTransfer.files;
    if(files.length!==1) return toast(lang("请一次拖入一份文件。","Drop one file at a time."));
    if(/\.zip$/i.test(files[0].name)) return project(files[0]);
    if(row) fileInput(row.dataset.source,files[0]);
    else toast(lang("请将文件拖到对应的输入行。","Drop the file onto a matching input row."));
  });

  function show(projectFile){
    const fresh=!e.initialized;
    if(fresh) {
      e.initialized=true;
      shell();
      if(!projectFile&&PlantStudies.available)useStudy();
    }
    if(projectFile){
      if(e.busy)return toast(lang("请等待当前操作完成。","Wait for the current operation."));
      if(fresh||confirm(lang("打开项目并替换当前基因证据？","Replace this evidence workspace?")))project(projectFile);
    }
    refreshJobs().catch(err=>toast(err.message));
  }

  function languageChanged(){
    if(!e.initialized || !root.hasChildNodes())return;
    const open=$("ev-inputs").open;
    captureConfig();
    shell(open);
    if(access())loadPage(e.page?.page||1);
  }
  async function openResearch(data, cfg) {
    if(e.busy) throw Error(lang("基因证据正在计算","Evidence is busy"));
    if((e.notes.size||Object.keys(e.slots).length)&&!confirm(lang("替换基因证据中的当前输入与备注？","Replace current evidence inputs and notes?"))) return;
    if(!e.initialized){e.initialized=true;shell(true);}
    switchView("evidence");
    await busy(lang("正在核对全量基因与全局 BH…","Checking all genes and global BH…"),async()=>{
      const load=(kind,name)=>send("source/"+kind+"?encoding=auto&name="+encodeURIComponent(name+".tsv"),new Blob([data[kind]]));
      const fit=await load("fit",(cfg.demo?"Demo_":"")+"global_BH_"+cfg.condition+"_vs_"+cfg.control);
      const family=data.family?await load("family",cfg.reference):null;
      reset();
      setSlot("fit_1",fit);
      if(family)setSlot("family",family);
      e.demo=cfg.demo;
      $("ev-alpha").value=e.config.alpha=cfg.alpha;
      $("ev-lfc").value=e.config.lfc=cfg.effect;
      const label=(cfg.demo?"Demo ":"")+"Global BH "+cfg.condition.slice(0,11)+" / "+cfg.control.slice(0,10);
      root.querySelector('[data-fit="0"]').value=e.config.labels[0]=label;
      await compute();
      message(lang("已使用全部比较的全局 BH","Global BH across comparisons")+
        (family?" · "+cfg.reference+" "+data.matched+" / "+data.total+" IDs":""));
    });
  }
  async function openLinked({fits=[],family,matrix,note="",calculate=true,parameters}) {
    if(e.busy) throw Error(lang("基因证据正在计算","Evidence is busy"));
    if((!fits.length&&(calculate||!matrix))||fits.length>3) throw Error(lang("请提供 1 至 3 份同一对比的差异表","Supply 1–3 differential tables for one contrast"));
    if((e.notes.size||Object.keys(e.slots).length)&&!confirm(lang("替换当前基因证据输入和备注？","Replace the current evidence inputs and notes?")))return;
    if(!e.initialized){e.initialized=true;shell(true);}
    switchView("evidence");
    let loaded=false;
    await busy(lang("正在核对成员和检验状态","Checking IDs and test status"),async()=>{
      const slots={};
      const load=(kind,name,body)=>send("source/"+kind+"?encoding=auto&name="+encodeURIComponent(name+".tsv")+(kind==="matrix"?"&unit="+encodeURIComponent(matrix.unit):""),new Blob([body]));
      for(let i=0;i<fits.length;i++)slots["fit_"+(i+1)]=await load("fit",fits[i].label,fits[i].text);
      if(family)slots.family=await load("family","Members",family);
      if(matrix)slots.matrix=await load("matrix",matrix.unit,matrix.text);
      reset();
      for(const [k,src] of Object.entries(slots))setSlot(k,src);
      fits.forEach((r,i)=>{root.querySelector('[data-fit="'+i+'"]').value=e.config.labels[i]=r.label;});
      if(parameters){
        $("ev-alpha").value=e.config.alpha=parameters.alpha;
        $("ev-lfc").value=e.config.lfc=parameters.lfc;
      }
      if(calculate)await compute();
      else $("ev-inputs").open=true;
      loaded=true;
    });
    if(loaded&&note)message(note);
    return loaded;
  }
  window.Evidence={show,languageChanged,openJob,openResearch,openLinked};
})();
