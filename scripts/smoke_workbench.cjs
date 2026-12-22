// Invoked by smoke_desktop.py --ui against its disposable, loopback-only data directory.
// Requires Node and Playwright in the development environment. The app itself needs neither.
const { chromium } = require("playwright");
const assert = require("node:assert/strict");

async function check(page, port) {
  const errors = [];
  page.on("pageerror", error => errors.push(error.message));
  const click = selector => page.locator(selector).first().click();
  const view = name => click(`[data-view="${name}"]`);
  const ready = () => page.waitForSelector("#view-evidence[aria-busy=false]");
  const counted = n => page.waitForFunction(expected =>
    document.querySelector("#ev-count")?.textContent.startsWith(expected + " /"),String(n));
  const choose = (name, value) => click(`label:has(input[name="${name}"][value="${value}"])`);
  await require("./ui_fixtures.cjs").legacy(page,{jobs:true});
  await page.goto(`http://127.0.0.1:${port}/`, { waitUntil: "networkidle" });
  await view("jobs");
  await page.waitForSelector(".job-item:has-text(\"WRKY archived UI fixture\")");
  await view("rnaseq");
  await click("#btn-preflight");
  await page.waitForSelector("#pf-status.pass");
  await choose("inp-input-type", "matrix");
  assert.equal(await page.locator("#pf-status.pass").count(), 0);
  assert(await page.isVisible("#row-matrix"));
  assert(!await page.isVisible("#row-gff"));
  await choose("inp-input-type", "public");

  for (const [name, button, title] of [
    ["rnaseq", "#btn-run-job", "RNAseq"],
    ["genefamily", "#btn-run-gf", "WRKY"],
  ]) {
    await view(name);
    if(name==="genefamily"){
      // Check a historical family result without claiming external tools ran on CI.
      await view("jobs");
      await click('.job-item:has-text("WRKY archived UI fixture")');
    }else{
      await page.fill("#inp-job-name","RNAseq regression fixture");
      await click(button);
    }
    await page.waitForSelector(".job-item.active .status-pill.completed", { timeout: 90000 });
    assert((await page.innerText("#detail-title")).includes(title));
    await click("#btn-goto-evidence");
    await ready();
    if (name==="rnaseq") {
      await page.waitForSelector("#ev-results:visible");
      assert(await page.isVisible(".ev-kpi[data-subset=in_a]"));
      assert(await page.isVisible("#ev-top"));
    } else {
      await page.waitForSelector("[data-source=family] .ev-filelabel span",{state:"attached"});
    }
    await view("jobs");
  }
  await page.fill("#job-search", "no-matching-job");
  assert(!await page.isVisible(".job-detail-card"));
  await click("#reset-filter");
  await click("#btn-goto-studio");
  await page.waitForSelector("#studio-panel-job .plot-img");
  await click(".plot-img");
  await click("#lb-zoom-160");
  assert(await page.locator(".lightbox-body").evaluate(box => box.scrollWidth > box.clientWidth * 1.4));
  await page.keyboard.press("Escape");
  await click("#studio-tab-gallery");
  await click("[data-star=volcano_plot]");
  await click("[data-bc-cat=favorites]");
  assert.equal(await page.locator(".bc-card").count(), 1);
  await click("[data-bc-cat=all]");
  await click("[data-star=volcano_plot]");
  await page.fill("#bc-search", "PCA");
  assert(await page.isVisible("[data-chart-id=pca_score]"));
  await page.fill("#bc-search", "");
  const ids = await page.locator(".bc-card").evaluateAll(cards => cards.map(card => card.dataset.chartId));
  assert.equal(new Set(ids).size, 60);
  let tables = 0;
  const snapshot = async name => {
    if (process.env.PHYTOFLOW_UI_SHOTS) {
      await page.screenshot({path: require("path").join(process.env.PHYTOFLOW_UI_SHOTS, name+".png")});
    }
  };
  await snapshot("gallery");
  async function renderAction(fn) {
    const before = await page.getAttribute("#bc-dl-svg","href");
    const res = page.waitForResponse(r=>r.url().endsWith("/api/charts/render"));
    await fn();
    const response = await res;
    if (!response.ok()) throw new Error(await response.text());
    await page.waitForFunction(old => {
      const href = document.querySelector("#bc-dl-svg").getAttribute("href");
      return href && href !== old;
    },before);
    await page.locator("#bc-canvas-img").evaluate(img=>img.decode());
    return response.json();
  }
  for (const id of ids) {
    await click(`[data-chart-id="${id}"]`);
    await page.waitForSelector("#bc-preview-demo");
    assert(await page.locator('[data-bc-in="upload"]').evaluate(b=>b.classList.contains("active")));
    assert.equal(await page.getAttribute("#bc-dl-zip","href"),null);
    const result = await renderAction(()=>click("#bc-preview-demo"));
    await page.waitForSelector("#bc-dl-svg[href]");
    await page.locator("#bc-canvas-img").evaluate(img => img.decode());
    const preview = await page.locator("#bc-canvas-img").boundingBox();
    assert(preview && preview.width > 0 && preview.y < 600, id);
    assert(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), id);
    if (result.files.table) {
      tables += 1;
      const link = await page.getAttribute("#bc-dl-table","href");
      const table = await page.request.get(new URL(link,page.url()).href);
      assert(table.ok() && (await table.text()).split("\n").length>2, id);
      for (const width of [768,390,1060]) {
        await page.setViewportSize({width,height:700});
        assert(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), [id,width].join(" "));
      }
    } else {
      assert(!await page.isVisible("#bc-dl-table"));
    }
    if (id==="synteny_atlas") {
      await snapshot("atlas");
      const dots = await renderAction(()=>click("[data-quick-view=dots]"));
      assert.equal(dots.stats.anchors,84);
      await page.fill("#bc-inspector input", "B02");
      const local = await renderAction(()=>click("#bc-inspector button"));
      assert.equal(local.stats.focus,"B02");
      const zoomed = await renderAction(()=>click("[data-quick-view=local]"));
      assert.equal(zoomed.stats.focus,"B02");
      assert.equal(zoomed.inspector.rows.length,7);
      const block = await page.request.get(new URL(await page.getAttribute("#bc-dl-table","href"),page.url()).href);
      assert.equal((await block.text()).trim().split("\n").length,8);
      await click("#bc-inspector summary");
      await snapshot("local");
      await page.fill("[data-chart-opt=window]", "3");
      const firstPage = await renderAction(()=>click("#bc-btn-render"));
      assert.equal(firstPage.inspector.pager.total,7);
      assert(await page.isDisabled("#bc-page-prev"));
      const pageTwo = await renderAction(()=>click("#bc-page-next"));
      assert.deepEqual(pageTwo.inspector.rows, zoomed.inspector.rows.slice(3,6));
      const last = await renderAction(()=>click("#bc-page-next"));
      assert.equal(last.inspector.pager.count,1);
      assert(await page.isDisabled("#bc-page-next"));
      await page.fill("#bc-inspector input","B03");
      const other = await renderAction(()=>click("#bc-inspector .bc-follow:first-child button:first-of-type"));
      assert.equal(other.inspector.pager.offset,0);
      await click("#bc-anchor-tab");
      for (const format of ["mcscanx","jcvi","wgdi"]) {
        await page.selectOption("#bc-anchor-format",format);
        const joined = await renderAction(()=>click("#bc-anchor-example"));
        assert.equal(joined.stats.anchors,12);
      }
      const file = (name, contents) => ({name, mimeType:"text/plain", buffer:Buffer.from(contents)});
      await page.selectOption("#bc-anchor-format","jcvi");
      await page.setInputFiles("#bc-anchor-file",file("pair.anchors","###\n001 NA 1\n"));
      const pos = "gene\tgenome\tchr\tlength\tstart\tend\n001\tA\tA01\t99\t1\t2\n";
      await page.setInputFiles("#bc-loci-file",file("genes.tsv",pos));
      await click("#bc-join");
      await page.waitForFunction(()=>document.querySelector("#bc-canvas-status").textContent.includes("Missing coordinate"));
      assert(await page.isDisabled("#bc-btn-render"));
      assert.equal(await page.locator("#bc-dl-table[href],#bc-dl-zip[href],#bc-dl-svg[href]").count(),0);
      await page.setInputFiles("#bc-loci-file",file("genes.tsv",pos+"NA\tB\tB01\t200\t22\t23\n"));
      const real = await renderAction(()=>click("#bc-join"));
      assert.equal(real.stats.anchors,1);
      const self = "gene\tgenome\tchr\tstart\tend\n001\tA\tA01\t1\t2\nNA\tA\tA02\t22\t23\n";
      await page.setInputFiles("#bc-loci-file",file("self.tsv",self));
      const joinedSelf = await renderAction(()=>click("#bc-join"));
      assert.equal(joinedSelf.stats.anchors,1);
      assert.equal(await page.inputValue("[data-chart-opt=scale]"),"rank");
      assert(await page.isVisible("#bc-warnings"));
    }
    if (id==="network_venn") {
      const [x,y,key] = result.inspector.points.find(p=>p[2]==="Gene001");
      const img=page.locator("#bc-canvas-img");
      const box=await img.boundingBox();
      const traced = await renderAction(()=>img.click({position:{x:x*box.width,y:y*box.height}}));
      assert.equal(traced.stats.focus,key);
      assert.equal(traced.stats.member_sets.length,3);
      const counts = await renderAction(()=>click("[data-quick-view=matrix]"));
      assert.equal(counts.stats.members,154);
      assert.equal(counts.stats.focus,key);
      await snapshot("sets");
      await click("[data-bc-in=paste]");
      await page.fill("#bc-paste-area", "Drought\tControl\n001\t001\nNA\t002");
      assert(await page.isDisabled("#bc-btn-render"));
      const wide = await renderAction(()=>click("#bc-btn-parse-paste"));
      assert.equal(wide.stats.shared,1);
      assert.equal(wide.stats.members,3);
      await page.fill("#bc-paste-area","X\tY\n"+Array.from({length:610},(_,i)=>"x"+i+"\ty"+i).join("\n"));
      await page.selectOption("[data-chart-opt=view]", "petals");
      const large = await renderAction(()=>click("#bc-btn-parse-paste"));
      assert(large.inspector.auto_matrix);
      assert.equal(await page.inputValue("[data-chart-opt=view]"), "matrix");
    }
    if (id==="interaction_network") {
      // Drop a new file without blurring the previous number input first.
      await click("[data-bc-in=upload]");
      await page.fill("[data-chart-opt=labels]", "18");
      const network = {name:"edges.tsv",mimeType:"text/plain",buffer:Buffer.from("source\ttarget\nA\tB\nB\tC\n")};
      await renderAction(()=>page.setInputFiles("#bc-file-input",network));
      await page.fill("#bc-inspector input","B");
      assert.equal(await page.inputValue("[data-chart-opt=labels]"), "18");
      assert(await page.isVisible("#bc-inspector"));
      const focused=await renderAction(()=>click("#bc-inspector button"));
      assert.equal(focused.stats.focus,"B");
    }
    if (id==="genome_circos") {
      await snapshot("circos");
      await page.fill('[data-chart-opt="genes"]',"WRKY1, WRKY5");
      const highlighted = await renderAction(()=>click("#bc-btn-render"));
      assert.equal(highlighted.stats.highlighted_loci,2);
      await click("[data-bc-in=job]");
      const job=page.locator("#bc-job-select option").filter({hasText:"WRKY archived UI fixture"}).first();
      await page.selectOption("#bc-job-select",await job.getAttribute("value"));
      const family = await renderAction(()=>click("#bc-btn-import-job"));
      assert(family.stats.chromosomes>0);
      assert.equal(family.stats.highlighted_loci,0);
    }
    if (result.inspector?.key==="peek") {
      const img=page.locator("#bc-canvas-img");
      const box=await img.boundingBox();
      const [x,y,key]=result.inspector.points[0];
      const position={x:x*box.width,y:y*box.height};
      await img.hover({position});
      assert.equal(await page.textContent("#bc-peek"),key);
      await img.click({position});
      await page.locator("#bc-peek").hover();
      assert.equal(await page.textContent("#bc-peek.pinned"),key);
      await img.click({position});
      assert.equal(await page.locator("#bc-peek.pinned").count(),0);
    }
    if (id==="sample_map") {
      await snapshot("map");
      const group=result.inspector.groups[0];
      const part=await renderAction(()=>page.selectOption("#bc-group-filter",group));
      assert(part.stats.samples>0 && part.stats.samples<result.stats.samples);
      const all=await renderAction(()=>page.selectOption("#bc-group-filter",""));
      assert.equal(all.stats.samples,result.stats.samples);
    }
    if (id === "volcano_plot") {
      const zoom=await renderAction(()=>click("[data-quick-view=near]"));
      assert.equal(zoom.stats.n_up,result.stats.n_up);
      assert.equal(zoom.stats.n_down,result.stats.n_down);
      await page.fill("#bc-opt-title", "Review");
      assert.equal(await page.locator("#bc-dl-svg[href]").count(), 0);
      assert(await page.isDisabled("#bc-btn-zoom"));
      await click("#bc-btn-render");
      await page.waitForSelector("#bc-dl-svg[href]");
    }
    await click("#bc-btn-back");
  }
  await view("evidence");
  page.once("dialog",d=>d.accept());await click("#ev-demo");
  await ready();
  await counted(36);
  assert.equal(await page.textContent("[data-subset=union] strong"),"29");
  await click("[data-scope=common]");
  await click('[data-pattern="111"]');
  await counted(8);
  assert(await page.isChecked("#ev-common"));
  await click("[data-subset=omitted]");
  await counted(4);
  await click("[data-gene]");
  await page.waitForSelector("#ev-dialog[open]");
  const note="WRKY <check> & review";
  await page.fill("#ev-annotation",note);
  await click("#ev-save-note");
  await click("#ev-candidates");
  await counted(1);
  assert.equal(await page.textContent(".ev-note"),note);
  const [dl] = await Promise.all([page.waitForEvent("download"),click('[data-export="zip"]')]);
  const archive={name:"study.zip",mimeType:"application/zip",buffer:require("fs").readFileSync(await dl.path())};
  await ready();
  await click("#ev-new");
  await click("#ev-undo");
  await counted(1);
  await click("#ev-new");
  await page.setInputFiles("#ev-archive",archive);
  await ready();
  await counted(1);
  assert.equal(await page.textContent(".ev-note"),note);
  assert.equal(await page.getAttribute('[data-scope="common"]',"aria-pressed"),"true");
  await page.fill("#ev-top","7");
  assert(!await page.isVisible("#ev-results"));
  await click("#ev-apply");
  await ready();
  await counted(36);
  assert.equal(await page.textContent("[data-subset=selected] strong"),"7");
  const heat=await renderAction(()=>click("[data-chart=radial_heatmap]"));
  assert(heat.files.table && heat.plot_data_sha256);
  await click("#bc-reopen-note button");
  await ready();
  await click("#ev-candidates");
  await counted(1);
  await click("#ev-table [data-gene]");
  await page.waitForSelector("#ev-dialog[open]");
  const volcano=await renderAction(()=>click('#ev-dialog [data-pin][data-tag="A"]'));
  assert.equal(volcano.stats.n_pinned,1);
  assert.equal(volcano.stats.n_pin_missing,0);
  assert(volcano.files.table);
  await click("#bc-reopen-note button");
  await ready();
  await counted(1);
  const set=await renderAction(()=>click("[data-chart=network_venn]"));
  assert.equal(set.stats.members,29);
  const saved=new URL(await page.getAttribute("#bc-dl-zip","href"),page.url()).href;
  const bundle={name:"sets.zip",mimeType:"application/zip",buffer:await (await page.request.get(saved)).body()};
  await click("#bc-btn-back");
  if (!await page.isVisible(".bc-snapshot")) await click("#bc-recents summary");
  const recent=await renderAction(()=>click(".bc-snapshot"));
  assert.equal(recent.plot_data_sha256,set.plot_data_sha256);
  await click("#bc-btn-back");
  const restored=await renderAction(()=>page.setInputFiles("#bc-zip-input",bundle));
  assert.equal(restored.input_sha256,set.input_sha256);
  assert.equal(restored.plot_data_sha256,set.plot_data_sha256);
  assert.equal(await page.locator("#bc-reopen-note.attention").count(),0);
  await click("#bc-btn-back");
  await page.setInputFiles("#bc-zip-input",archive);
  await page.waitForSelector("#bc-zip-message.attention");
  await view("evidence");
  await click("#ev-new");
  const literal={name:"fit.tsv",mimeType:"text/plain",buffer:Buffer.from("gene_id\tlogFC\tFDR\n001\t0.9999999999999999\t0.049999999999999996\nNA\t0\t0\n")};
  await page.setInputFiles("#ev-file-fit_1",literal);
  await ready();
  await click("#ev-paste");
  await page.fill("#ev-list","NA\n001\nabsent");
  await click("#ev-use-list");
  await ready();
  await click("#ev-apply");
  await ready();
  await counted(3);
  await click("[data-subset=in_a]");
  await counted(2);
  await page.fill("#ev-search","001");
  await page.check("#ev-exact");
  await counted(1);
  assert.equal(await page.textContent("[data-gene]"),"001");
  const boundary = await page.locator("#ev-table").innerText();
  assert(boundary.includes("0.9999999999999999") && boundary.includes("0.049999999999999996"));
  page.once("dialog",d=>d.accept());await click("#ev-demo");
  await ready();
  await snapshot("evidence");
  await page.setViewportSize({width:1330,height:860});
  await require("./smoke_evolution.cjs").checkEvolution(page);
  for (const lang of ["zh", "en"]) {
    await click(`[data-lang="${lang}"]`);
    for (const name of ["rnaseq", "genefamily", "evolution", "jobs", "evidence", "studio", "servers", "plugins"]) {
      await view(name);
      for (const width of [1440, 1060, 1024, 920, 768, 390]) {
        await page.setViewportSize({ width, height: 700 });
        assert(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), [lang, name, width].join(" "));
      }
    }
    await click("#btn-toggle-theme");
  }
  assert.deepEqual(errors, []);
  assert.equal(tables,37);
  console.log("UI passed: RNA matrix and historical family import, job evidence, notes, project recovery, literal IDs, 60 chart previews, 37 data tables, chart ZIPs, recent renders, anchor import, matrix paste, family tracks, stale exports, page and workbench layout checks");
}

(async () => {
  const port = Number(process.argv[2]);
  assert(Number.isInteger(port) && port > 0 && port < 65536, "Use smoke_desktop.py --ui");
  const browser = await chromium.launch({ channel: process.env.PHYTOFLOW_BROWSER || undefined });
  try {
    const page = await browser.newPage({ viewport: {width: 1060, height: 700} });
    page.setDefaultTimeout(20000);
    await check(page, port);
  } finally {
    await browser.close();
  }
})().catch(err => { console.error(err); process.exitCode = 1; });
