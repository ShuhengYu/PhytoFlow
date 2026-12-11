/* PhytoFlow Frontend Controller (Zero-bundler vanilla ES) */

const state = {
  profiles: [],
  jobs: [],
  selectedJobId: null,
  pollTimer: null,
};

function $(id) {
  return document.getElementById(id);
}

function toast(msg) {
  const el = $("toast");
  el.textContent = msg;
  el.classList.add("show");
  setTimeout(() => el.classList.remove("show"), 3200);
}

const API_TOKEN = document.querySelector('meta[name="phytoflow-token"]')?.content || "";

function fileUrl(jobId, key, extraParams = {}) {
  const params = new URLSearchParams();
  if (API_TOKEN) params.set("token", API_TOKEN);
  for (const [k, v] of Object.entries(extraParams)) {
    params.set(k, String(v));
  }
  const qs = params.toString();
  return `/api/jobs/${jobId}/file/${key}${qs ? `?${qs}` : ""}`;
}

async function api(url, opts = {}) {
  const baseHeaders = { "Content-Type": "application/json" };
  if (API_TOKEN) baseHeaders["X-PhytoFlow-Token"] = API_TOKEN;
  const res = await fetch(url, {
    headers: { ...baseHeaders, ...(opts.headers || {}) },
    ...opts,
  });
  const data = await res.json().catch(() => ({}));
  if (!res.ok) {
    throw new Error(data.detail || `HTTP ${res.status}`);
  }
  return data;
}

function switchView(name) {
  document.querySelectorAll(".view").forEach((v) => v.classList.remove("active"));
  document.querySelectorAll(".nav-btn").forEach((b) => b.classList.remove("active"));
  const v = $(`view-${name}`);
  if (v) v.classList.add("active");
  const b = document.querySelector(`.nav-btn[data-view="${name}"]`);
  if (b) b.classList.add("active");

  if (name === "jobs") refreshJobs();
  if (name === "genefamily") refreshLinkedRnaSelector();
  if (name === "studio") refreshStudioSelector();
  if (name === "servers") loadProfiles();
  if (name === "plugins") loadPlugins();
}

function syncGfVisibility() {
  const mode = $("gf-exec-mode").value;
  const itype = $("gf-input-type").value;
  $("gf-row-server").style.display = mode === "remote_ssh" ? "block" : "none";
  $("gf-custom-box").style.display = itype === "demo" ? "none" : "block";
  $("gf-row-upload").style.display = mode === "remote_ssh" && itype !== "demo" ? "flex" : "none";
}

async function refreshLinkedRnaSelector() {
  const jobs = await api("/api/jobs").catch(() => []);
  const rnaDone = jobs.filter((j) => j.status === "completed" && j.config.plugin_id === "plant-rnaseq");
  const sel = $("gf-linked-rna");
  const prev = sel.value;
  sel.innerHTML =
    `<option value="">不联动转录组（仅做静态基因家族分析）</option>` +
    rnaDone.map((j) => `<option value="${j.job_id}">${j.config.job_name} (${j.job_id})</option>`).join("");
  if (prev && rnaDone.some((j) => j.job_id === prev)) sel.value = prev;
}

async function submitGeneFamilyJob() {
  const execMode = $("gf-exec-mode").value;
  const cfg = {
    job_name: $("gf-job-name").value.trim() || "PhytoFlow_GeneFamily",
    plugin_id: "plant-gene-family",
    execution_mode: execMode,
    input_type: $("gf-input-type").value,
    server_profile_id: execMode === "remote_ssh" ? $("gf-server-profile").value || null : null,
    genome_fasta: $("gf-genome-fa").value.trim(),
    annotation_gff: $("gf-gff").value.trim(),
    hmm_profile: $("gf-hmm").value.trim(),
    seed_protein_fasta: $("gf-seed").value.trim(),
    family_prefix: $("gf-prefix").value.trim() || "AtWRKY",
    evalue: parseFloat($("gf-evalue").value || "1e-5"),
    promoter_bp: parseInt($("gf-promoter").value || "2000", 10),
    threads: parseInt($("gf-threads").value || "4", 10),
    tree_method: $("gf-tree-method").value,
    offline_cis_scan: $("gf-offline-cis").checked,
    upload_local_inputs: $("gf-upload-local").checked,
    linked_rnaseq_job_id: $("gf-linked-rna").value,
    linked_tpm_matrix: $("gf-linked-tpm").value.trim(),
  };
  try {
    const job = await api("/api/jobs", { method: "POST", body: JSON.stringify(cfg) });
    state.selectedJobId = job.job_id;
    toast(`基因家族任务已提交: ${job.job_id}`);
    switchView("jobs");
    await refreshJobs();
  } catch (err) {
    toast(`提交失败: ${err.message}`);
  }
}

function syncFormVisibility() {
  const execMode = $("inp-exec-mode").value;
  const inputType = $("inp-input-type").value;
  $("row-server-select").style.display = execMode === "remote_ssh" ? "block" : "none";
  $("custom-paths-box").style.display = inputType === "demo" ? "none" : "block";
  $("row-fastq-dir").style.display = inputType === "fastq" ? "block" : "none";
  $("row-genome-fa").style.display = inputType === "fastq" ? "block" : "none";
  $("row-gff").style.display = inputType === "fastq" ? "block" : "none";
  $("row-matrix").style.display = inputType === "matrix" ? "block" : "none";
  $("row-upload-flag").style.display = execMode === "remote_ssh" && inputType !== "demo" ? "flex" : "none";
}

function collectJobConfig() {
  return {
    job_name: $("inp-job-name").value.trim() || "PhytoFlow_RNAseq",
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
    aligner: $("inp-aligner").value,
    de_method: $("inp-de-method").value,
    control_group: $("inp-ctrl").value.trim() || "Control",
    treatment_group: $("inp-trt").value.trim() || "Treatment",
    log2fc_threshold: parseFloat($("inp-lfc").value || "1.0"),
    padj_threshold: parseFloat($("inp-padj").value || "0.05"),
    threads: parseInt($("inp-threads").value || "4", 10),
    auto_clean_gff: $("inp-clean-gff").checked,
    upload_local_inputs: $("inp-upload-local").checked,
    resume: $("inp-resume").checked,
  };
}

async function runPreflight() {
  const cfg = collectJobConfig();
  const box = $("preflight-box");
  box.innerHTML = `<div class="pf-title">🩺 正在执行植物组学数据体检...</div>`;
  try {
    const rep = await api("/api/preflight", {
      method: "POST",
      body: JSON.stringify({
        mode: cfg.execution_mode,
        input_type: cfg.input_type,
        fastq_dir: cfg.fastq_dir,
        genome_fasta: cfg.genome_fasta,
        annotation_gff: cfg.annotation_gff,
        counts_matrix: cfg.counts_matrix,
        sample_sheet: cfg.sample_sheet,
        annotation_table: cfg.annotation_table,
        threads: cfg.threads,
        auto_clean_gff: cfg.auto_clean_gff,
        server_profile_id: cfg.server_profile_id,
      }),
    });
    const itemsHtml = rep.checks
      .map(
        (c) =>
          `<div class="pf-item ${c.severity}"><strong>${c.title_zh}</strong> (${c.severity.toUpperCase()})<br/>${c.detail}${
            c.suggestion ? `<br/><span class="muted">建议: ${c.suggestion}</span>` : ""
          }</div>`
      )
      .join("");
    box.innerHTML = `<div class="pf-title">🩺 ${rep.summary_zh}</div>${itemsHtml}`;
    toast(rep.ok ? "前置体检通过" : "体检发现阻断错误，请检查");
  } catch (err) {
    box.innerHTML = `<div class="pf-item error">体检调用失败: ${err.message}</div>`;
  }
}

async function submitJob() {
  const cfg = collectJobConfig();
  try {
    const job = await api("/api/jobs", { method: "POST", body: JSON.stringify(cfg) });
    state.selectedJobId = job.job_id;
    toast(`任务已提交: ${job.job_id}`);
    switchView("jobs");
    await refreshJobs();
  } catch (err) {
    toast(`提交失败: ${err.message}`);
  }
}

async function refreshJobs() {
  try {
    state.jobs = await api("/api/jobs");
    const list = $("jobs-list");
    if (!state.jobs.length) {
      list.innerHTML = `<div class="muted">暂无任务，去“转录组一键分析”运行一个演示或真实项目吧。</div>`;
      return;
    }
    if (!state.selectedJobId || !state.jobs.some((j) => j.job_id === state.selectedJobId)) {
      state.selectedJobId = state.jobs[0].job_id;
    }
    list.innerHTML = state.jobs
      .map(
        (j) => `
      <div class="job-item ${j.job_id === state.selectedJobId ? "active" : ""}" data-job="${j.job_id}">
        <div class="j-name">${j.config.job_name}</div>
        <div class="j-meta">
          <span>${j.config.execution_mode === "remote_ssh" ? "🖥️ Remote" : "💻 Local"} · ${j.progress_pct}%</span>
          <span class="status-pill ${j.status}">${j.status}</span>
        </div>
      </div>`
      )
      .join("");
    list.querySelectorAll(".job-item").forEach((el) => {
      el.onclick = () => {
        state.selectedJobId = el.dataset.job;
        refreshJobs();
      };
    });
    await renderSelectedJob();
  } catch (err) {
    console.error(err);
  }
}

async function renderSelectedJob() {
  const job = state.jobs.find((j) => j.job_id === state.selectedJobId);
  if (!job) return;
  $("detail-title").textContent = `${job.config.job_name} (${job.job_id})`;
  $("detail-meta").textContent = `Mode: ${job.config.execution_mode} | Input: ${job.config.input_type} | Aligner: ${job.config.aligner} | Status: ${job.status}${job.remote_pid ? ` | Remote PID: ${job.remote_pid}` : ""}`;
  $("detail-progress").style.width = `${job.progress_pct}%`;
  $("detail-pct").textContent = `${job.progress_pct}%`;

  $("btn-cancel-job").style.display = job.status === "running" || job.status === "queued" ? "inline-flex" : "none";
  $("btn-goto-studio").style.display = job.status === "completed" && job.config.plugin_id === "plant-rnaseq" ? "inline-flex" : "none";
  const repLink = $("btn-open-report");
  if (job.status === "completed" && job.outputs.report_html) {
    repLink.style.display = "inline-flex";
    repLink.href = fileUrl(job.job_id, "report_html");
  } else {
    repLink.style.display = "none";
  }

  const m = job.summary_metrics || {};
  if (job.status === "completed" && job.config.plugin_id === "plant-gene-family") {
    $("detail-kpis").innerHTML = `
      <div class="kpi-mini"><div class="k-l">鉴定家族成员</div><div class="k-v">${m.family_members ?? "-"}</div></div>
      <div class="kpi-mini"><div class="k-l">分布染色体</div><div class="k-v">${m.chromosomes ?? "-"}</div></div>
      <div class="kpi-mini"><div class="k-l">串联 / 远距候选重复</div><div class="k-v">${m.tandem_pairs ?? 0} / ${m.dispersed_wgd_candidate_pairs ?? m.wgd_pairs ?? 0}</div></div>
      <div class="kpi-mini"><div class="k-l">中位 Ka/Ks</div><div class="k-v">${m.median_kaks != null ? Number(m.median_kaks).toFixed(3) : "N/A"}</div></div>
      <div class="kpi-mini"><div class="k-l">联动 DEG (Up/Down)</div><div class="k-v">${m.family_deg_up ?? 0} / ${m.family_deg_down ?? 0}</div></div>`;
  } else {
    $("detail-kpis").innerHTML =
      job.status === "completed"
        ? `
      <div class="kpi-mini"><div class="k-l">定量基因</div><div class="k-v">${m.total_genes ?? "-"}</div></div>
      <div class="kpi-mini"><div class="k-l">样本数</div><div class="k-v">${m.num_samples ?? "-"}</div></div>
      <div class="kpi-mini"><div class="k-l">显著上调</div><div class="k-v" style="color:#dc2626">${m.up_genes ?? 0}</div></div>
      <div class="kpi-mini"><div class="k-l">显著下调</div><div class="k-v" style="color:#2563eb">${m.down_genes ?? 0}</div></div>
      <div class="kpi-mini"><div class="k-l">富集条目 (FDR<0.05)</div><div class="k-v">${m.enriched_terms_fdr05 ?? 0}</div></div>`
        : "";
  }

  $("detail-steps").innerHTML = (job.steps || [])
    .map(
      (s) => `
      <div class="step-chip ${s.status}">
        <strong>${s.name}</strong><br/>
        <span class="muted">${s.status}${s.message ? " · " + s.message : ""}</span>
      </div>`
    )
    .join("");

  const logRes = await api(`/api/jobs/${job.job_id}/logs?tail=160`).catch(() => ({ logs: "" }));
  const pre = $("detail-logs");
  pre.textContent = logRes.logs || (job.error ? `ERROR: ${job.error}` : "等待日志输出...");
  pre.scrollTop = pre.scrollHeight;
}

async function refreshStudioSelector() {
  state.jobs = await api("/api/jobs").catch(() => []);
  const completed = state.jobs.filter((j) => j.status === "completed" && j.config.plugin_id === "plant-rnaseq");
  const sel = $("studio-job-select");
  if (!completed.length) {
    sel.innerHTML = `<option value="">暂无已完成任务</option>`;
    return;
  }
  sel.innerHTML = completed.map((j) => `<option value="${j.job_id}">${j.config.job_name} (${j.job_id})</option>`).join("");
  if (state.selectedJobId && completed.some((j) => j.job_id === state.selectedJobId)) {
    sel.value = state.selectedJobId;
  }
  loadStudioPlots(sel.value);
}

function loadStudioPlots(jobId) {
  if (!jobId) return;
  const ts = Date.now();
  $("img-volcano").src = fileUrl(jobId, "volcano_png", { t: ts });
  $("img-pca").src = fileUrl(jobId, "pca_png", { t: ts });
  $("img-heatmap").src = fileUrl(jobId, "heatmap_png", { t: ts });
  $("img-enrich").src = fileUrl(jobId, "enrichment_png", { t: ts });
  $("dl-volcano-svg").href = fileUrl(jobId, "volcano_svg");
  $("dl-pca-svg").href = fileUrl(jobId, "pca_svg");
  $("dl-heatmap-svg").href = fileUrl(jobId, "heatmap_svg");
  $("dl-enrich-svg").href = fileUrl(jobId, "enrichment_svg");
}

async function replotSelected() {
  const jobId = $("studio-job-select").value;
  if (!jobId) return toast("请先完成一个转录组分析任务");
  const highlight = $("st-highlight")
    .value.split(/[,;\s]+/)
    .map((s) => s.trim())
    .filter(Boolean);
  try {
    toast("正在重新渲染出版级 SVG/PNG 图表...");
    await api(`/api/jobs/${jobId}/replot`, {
      method: "POST",
      body: JSON.stringify({
        log2fc_threshold: parseFloat($("st-lfc").value || "1.0"),
        padj_threshold: parseFloat($("st-padj").value || "0.05"),
        palette: $("st-palette").value,
        top_n_heatmap: parseInt($("st-topn").value || "30", 10),
        highlight_genes: highlight,
      }),
    });
    loadStudioPlots(jobId);
    toast("图表与 HTML 报告已更新！");
  } catch (err) {
    toast(`改图失败: ${err.message}`);
  }
}

async function loadProfiles() {
  state.profiles = await api("/api/profiles").catch(() => []);
  const optsHtml = state.profiles.length
    ? state.profiles.map((p) => `<option value="${p.id}">${p.name} (${p.host})</option>`).join("")
    : `<option value="">请先在“远程服务器管理”添加节点</option>`;
  $("inp-server-profile").innerHTML = optsHtml;
  if ($("gf-server-profile")) $("gf-server-profile").innerHTML = optsHtml;

  const box = $("profiles-list");
  if (!state.profiles.length) {
    box.innerHTML = `<div class="muted">暂无服务器配置，可在右侧添加实验室 Linux 服务器。</div>`;
    return;
  }
  box.innerHTML = state.profiles
    .map(
      (p) => `
    <div class="profile-card">
      <div class="profile-head">
        <strong>${p.name}</strong>
        <button class="btn secondary small" data-probe="${p.id}">🩺 探针检测</button>
      </div>
      <div class="muted small-text">${p.user}@${p.host} (alias: ${p.ssh_alias || "-"}) · RNA env: <code>${p.rna_env}</code> · R env: <code>${p.r_env}</code> · Max threads: ${p.max_threads}</div>
      <div class="probe-box" id="probe-${p.id}" style="display:none;"></div>
    </div>`
    )
    .join("");
  box.querySelectorAll("[data-probe]").forEach((btn) => {
    btn.onclick = async () => {
      const pid = btn.dataset.probe;
      const out = $(`probe-${pid}`);
      out.style.display = "block";
      out.textContent = "正在通过 SSH 检测服务器硬件、负载与隔离 Conda 环境...";
      const res = await api(`/api/profiles/${pid}/probe`, { method: "POST" });
      if (!res.ok) {
        out.innerHTML = `<span style="color:#dc2626">连接失败: ${res.error}</span>`;
      } else {
        const readyTools = Object.entries(res.tools || {})
          .filter(([, v]) => v)
          .map(([k]) => k)
          .join(", ");
        const readyR = Object.entries(res.r_packages || {})
          .filter(([, v]) => v)
          .map(([k]) => k)
          .join(", ");
        out.innerHTML = `
          <div><strong>✅ ${res.hostname}</strong> | CPU: ${res.cpus} 核 | 1m负载: ${res.load_1m} | 可用内存: ${res.mem_avail_gb}/${res.mem_total_gb} GB | 可用磁盘: ${res.disk_free_gb} GB</div>
          <div>安全推荐线程上限: <strong>${res.safe_recommended_threads}</strong> | 工具就绪: <code>${readyTools}</code> | R 包: <code>${readyR}</code></div>`;
      }
    };
  });
}

async function saveProfile() {
  const p = {
    id: $("srv-id").value.trim(),
    name: $("srv-name").value.trim(),
    host: $("srv-host").value.trim(),
    user: $("srv-user").value.trim(),
    ssh_alias: $("srv-alias").value.trim() || null,
    remote_work_root: $("srv-workdir").value.trim(),
    conda_base: $("srv-conda").value.trim(),
    rna_env: $("srv-rna-env").value.trim(),
    r_env: $("srv-r-env").value.trim(),
    max_threads: parseInt($("srv-threads").value || "8", 10),
  };
  if (!p.id || !p.host || !p.user) return toast("请填写 Profile ID、主机 IP 和用户名");
  await api("/api/profiles", { method: "POST", body: JSON.stringify(p) });
  toast("服务器配置已保存");
  loadProfiles();
}

async function loadPlugins() {
  const plugins = await api("/api/plugins").catch(() => []);
  $("plugins-list").innerHTML = plugins
    .map(
      (pl) => `
    <div class="card plugin-card">
      <div class="profile-head">
        <h3>${pl.name_zh} <small class="muted">(${pl.id} v${pl.version})</small></h3>
        <span class="badge ${pl.status === "ready" ? "" : "planned"}">${pl.status.toUpperCase()}</span>
      </div>
      <p class="muted">${pl.summary_zh}</p>
      <div class="small-text"><strong>流程步骤 (${pl.steps.length}):</strong></div>
      <ul>${pl.steps.map((s) => `<li>${s.name_zh} <span class="muted">(${s.name})</span></li>`).join("")}</ul>
    </div>`
    )
    .join("");
}

function wireNativePickers() {
  document.querySelectorAll("[data-pick-file]").forEach((btn) => {
    btn.onclick = async () => {
      if (window.pywebview?.api?.pick_file) {
        const p = await window.pywebview.api.pick_file();
        if (p) $(btn.dataset.pickFile).value = p;
      } else {
        toast("浏览器模式请直接粘贴绝对路径；原生桌面端支持弹窗选择文件。");
      }
    };
  });
  document.querySelectorAll("[data-pick-dir]").forEach((btn) => {
    btn.onclick = async () => {
      if (window.pywebview?.api?.pick_directory) {
        const p = await window.pywebview.api.pick_directory();
        if (p) $(btn.dataset.pickDir).value = p;
      } else {
        toast("浏览器模式请直接粘贴绝对路径；原生桌面端支持弹窗选择目录。");
      }
    };
  });
}

async function init() {
  document.querySelectorAll(".nav-btn").forEach((b) => {
    b.onclick = () => switchView(b.dataset.view);
  });
  $("inp-exec-mode").onchange = syncFormVisibility;
  $("inp-input-type").onchange = syncFormVisibility;
  $("gf-exec-mode").onchange = syncGfVisibility;
  $("gf-input-type").onchange = syncGfVisibility;
  $("btn-preflight").onclick = runPreflight;
  $("btn-run-job").onclick = submitJob;
  $("btn-run-gf").onclick = submitGeneFamilyJob;
  $("btn-refresh-jobs").onclick = refreshJobs;
  $("btn-cancel-job").onclick = async () => {
    if (state.selectedJobId) {
      await api(`/api/jobs/${state.selectedJobId}/cancel`, { method: "POST" });
      toast("已发送取消指令");
      refreshJobs();
    }
  };
  $("btn-goto-studio").onclick = () => switchView("studio");
  $("studio-job-select").onchange = (e) => loadStudioPlots(e.target.value);
  $("btn-replot").onclick = replotSelected;
  $("btn-save-profile").onclick = saveProfile;

  wireNativePickers();
  syncFormVisibility();
  syncGfVisibility();

  const health = await api("/api/health").catch(() => null);
  $("health-pill").textContent = health ? `Engine Ready · v${health.version}` : "Engine Offline";

  await loadProfiles();
  await loadPlugins();

  state.pollTimer = setInterval(() => {
    const active = document.querySelector(".view.active")?.id;
    if (active === "view-jobs" && state.jobs.some((j) => j.status === "running" || j.status === "queued")) {
      refreshJobs();
    }
  }, 2500);
}

window.addEventListener("DOMContentLoaded", init);
