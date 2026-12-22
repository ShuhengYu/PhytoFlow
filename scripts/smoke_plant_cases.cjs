// Run against a disposable loopback PhytoFlow instance. Never use a real user profile.
const {chromium} = require("playwright");
const assert = require("node:assert/strict");
const path = require("node:path");
const {createHash} = require("node:crypto");
const {readFileSync} = require("node:fs");

async function run(page, port) {
  const errors = [];
  page.on("pageerror", err => errors.push(err.message));
  const shot = async key => {
    if (process.env.PHYTOFLOW_UI_SHOTS) {
      await page.screenshot({path:path.join(process.env.PHYTOFLOW_UI_SHOTS, key + ".png")});
    }
  };
  const fit = async key => {
    const dims = await page.evaluate(() => [document.documentElement.scrollWidth, innerWidth]);
    assert(dims[0] <= dims[1], key + " overflow " + dims);
  };
  const click = selector => page.locator(selector).first().click();
  const card = id => '[data-case-id="' + id + '"]';
  const total = async n => assert.equal(await page.locator("[data-case-id]").count(), n);
  const render = async action => {
    const waiting = page.waitForResponse(r => r.url().endsWith("/api/charts/render"));
    await action();
    const res = await waiting;
    if (!res.ok()) throw Error(await res.text());
    const data = await res.json();
    await page.waitForFunction(id => document.querySelector("#bc-dl-svg")?.getAttribute("href")?.includes(id), data.render_id);
    await page.locator("#bc-canvas-img").evaluate(img=>img.decode());
    return data;
  };
  await page.goto("http://127.0.0.1:"+port+"/", {waitUntil:"networkidle"});
  const find = async (query,id) => {
    await page.keyboard.press("Control+k");
    await page.fill("#ws-query",query);
    await page.waitForSelector('#ws-results [data-go="case:'+id+'"]');
    await click('#ws-results [data-go="case:'+id+'"]');
  };
  const direct = await render(()=>find("水稻 盐 火山图","volcano_plot-rice"));
  assert.equal(direct.stats.n_genes,480);
  assert.equal(await page.inputValue("#bc-study-step"),"volcano_plot-rice");
  let confirmed=false;
  page.once("dialog", async dialog=>{confirmed=true;await dialog.dismiss();});
  await find("NAC 顺式","cis_track-b");
  assert(confirmed);
  assert.equal(await page.inputValue("#bc-study-step"),"volcano_plot-rice");
  await click("#bc-btn-back");
  await total(10);
  await page.selectOption("#bc-study","");
  await click('[data-view="studio"]');
  await click("#studio-tab-gallery");
  await click("#bc-case-library");
  await total(270);
  const ids = await page.locator("[data-case-id]").evaluateAll(items => items.map(el=>el.dataset.caseId));
  assert.equal(new Set(ids).size,270);
  assert.equal(await page.locator("#bc-study option").count(),17);
  assert.equal(await page.locator("[data-case-area]").count(),8);
  await page.locator(".bc-case-card img").evaluateAll(images=>Promise.all(images.map(image=>{
    image.loading="eager";
    return image.decode();
  })));
  await shot("library");
  for (const width of [390,768,1060,1360]) {
    await page.setViewportSize({width,height:850});
    await fit("library "+width);
  }
  await page.fill("#bc-search","水稻 NAC");
  assert(await page.locator(card("cis_track-b")).count());
  await click('[data-lang="en"]');
  assert(await page.isVisible(card("cis_track-b")));
  assert((await page.innerText("#bc-case-library")).includes("Plant cases"));
  await page.fill("#bc-search","no-example-matches-90311");
  await total(0);
  await click("#bc-cards-grid .placeholder button");
  await total(270);
  await page.selectOption("#bc-study","single");
  await total(120);
  await page.selectOption("#bc-study","rice");
  await total(10);
  await click("#bc-study-intro summary");
  assert.match(await page.innerText("#bc-study-intro"),/480/);
  const archive=await page.request.get(new URL(await page.getAttribute("[data-study-download]","href"),page.url()).href);
  assert(archive.ok() && (await archive.body()).subarray(0,2).toString()==="PK");
  await shot("study-filter");
  const firstStep=await render(()=>click(card("volcano_plot-rice")));
  assert.equal(firstStep.stats.n_genes,480);
  assert(await page.isDisabled('[data-study-move="-1"]'));
  const secondStep=await render(()=>click('[data-study-move="1"]'));
  assert.equal(secondStep.chart_id,"ma_plot");
  assert.equal(firstStep.stats.n_up,secondStep.stats.n_up);
  assert.equal(firstStep.stats.n_down,secondStep.stats.n_down);
  await render(()=>page.selectOption("#bc-study-step","annotated_matrix-rice"));
  assert(await page.isDisabled('[data-study-move="1"]'));
  await shot("study-workbench");
  await click("#bc-btn-back");
  await total(10);
  await page.selectOption("#bc-study","");
  await click('[data-case-area="Genetics & breeding"]');
  await total(53);
  await page.selectOption("#bc-subcategory","ld_triangle");
  await total(4);
  await shot("english-filter");
  await click("#bc-chart-library");
  assert.equal(await page.locator("[data-chart-id]").count(),60);
  await click("#bc-case-library");
  await total(4);
  await click('[data-case-area=""]');
  await click('[data-lang="zh"]');
  assert.equal(await page.locator("#bc-cards-grid [data-case-download]").count(),0);
  assert.match(await page.locator(card("cis_track-b")+" .bc-card-title").innerText(),/顺式元件/);
  const first = await render(()=>click(card("cis_track-b")));
  const tsv = await page.getAttribute('[data-case-download="cis_track-b"]',"href");
  const input = await page.request.get(new URL(tsv,page.url()).href);
  assert(input.ok());
  assert.match(await input.text(),/OsNAC/);
  assert.equal(first.stats.unscanned,1);
  assert.equal(first.stats.no_hits,1);
  assert.equal(await page.getAttribute("#bc-btn-template","data-case-download"),"cis_track-b");
  await fit(first.chart_id);
  await shot("case-workbench");
  await click('[data-lang="en"]');
  assert.equal(await page.getAttribute('[data-pick-case="cis_track-b"]',"aria-pressed"),"true");
  assert.match(await page.innerText(".bc-case-tip"),/Synthetic case/);
  await click('[data-lang="zh"]');
  const sib = await render(()=>click('[data-pick-case="cis_track-a"]'));
  assert.equal(sib.stats.genes,11);
  assert.notEqual(sib.input_sha256, first.input_sha256);
  assert.equal(await page.getAttribute("#bc-btn-template","data-case-download"),"cis_track-a");
  const zip = await page.request.get(new URL(await page.getAttribute("#bc-dl-zip","href"),page.url()).href);
  assert(zip.ok());
  await click("#bc-case-picker .bc-case-edit");
  await page.waitForFunction(()=>document.querySelector("#bc-paste-area").value.includes("BrTCP"));
  const text = await page.inputValue("#bc-paste-area");
  await page.fill("#bc-paste-area",text.replaceAll("BrTCP01","Changed01"));
  assert.equal(await page.getAttribute("#bc-dl-svg","href"),null);
  assert.equal(await page.getAttribute("#bc-btn-template","data-case-download"),null);
  assert.equal(await page.inputValue("#bc-opt-title"),"");
  const pasted = await render(()=>click("#bc-btn-parse-paste"));
  assert.notEqual(pasted.input_sha256, sib.input_sha256);
  await click("#bc-btn-back");
  const reopened = await render(async()=>page.setInputFiles("#bc-zip-input",
    {name:"check.zip",mimeType:"application/zip",buffer:await zip.body()}));
  assert.equal(reopened.input_sha256,sib.input_sha256);
  assert.equal(reopened.plot_data_sha256,sib.plot_data_sha256);
  assert.equal(await page.getAttribute('[data-pick-case="cis_track-a"]',"aria-pressed"),"true");
  await click("#bc-btn-back");
  await render(()=>click(card("annotated_tree-b")));
  await click('[data-bc-in="upload"]');
  const tree = await render(()=>page.setInputFiles("#bc-file-input",
    {name:"trial.nwk",mimeType:"text/plain",buffer:Buffer.from("((L1:0.1,L2:0.12):0.2,L3:0.3);")}));
  assert.equal(tree.stats.tips,3);
  await click("#bc-edit-tree");
  assert.match(await page.inputValue("#bc-paste-area"),/parent\tchild\tlength/);
  await click("#bc-btn-back");
  // Custom HEX keeps the active physical layout across an export and an import.
  await render(()=>click(card("chrom_map-a")));
  assert.equal(await page.getAttribute('[data-preset="nature"]','aria-pressed'),"true");
  await render(()=>click('[data-preset="custom"]'));
  await render(()=>page.fill("#bc-opt-custom-colors","#126831,#CEF386,#0F6A82"));
  const recolored=await page.request.get(new URL(await page.getAttribute("#bc-dl-zip","href"),page.url()).href);
  assert(recolored.ok());
  await click("#bc-btn-back");
  await render(async()=>page.setInputFiles("#bc-zip-input",
    {name:"custom-colors.zip",mimeType:"application/zip",buffer:await recolored.body()}));
  assert.equal(await page.getAttribute('[data-preset="custom"]','aria-pressed'),"true");
  assert.equal(await page.inputValue("#bc-opt-custom-colors"),"#126831,#CEF386,#0F6A82");
  assert.equal(await page.inputValue("#bc-opt-width"),"183");
  await click("#bc-btn-back");
  const subset = process.env.PHYTOFLOW_CASES_ALL ? ids : ["genome_circos-b","annotated_matrix-a","matrix_bubble-b",
    "chrom_map-a","gene_structure_track-a","gwas_manhattan-a",
    "network_comparison-b","forest_interval-b","field_layout-a","paired_change-b","assembly_nx-a","effect_concordance-a"];
  const hashes = new Set();
  const reference=process.env.PHYTOFLOW_CASE_MANIFEST;
  const expected=new Map(reference ? JSON.parse(readFileSync(reference,"utf8")).map(item=>[item.id,item]) : []);
  if(reference) assert.equal(expected.size,ids.length);
  for (const id of subset) {
    const res=await render(()=>click(card(id)));
    assert.equal(res.chart_id,id.split("-")[0]);
    assert(!hashes.has(res.input_sha256),id+" duplicate");
    hashes.add(res.input_sha256);
    if (reference) {
      const entry=expected.get(id);
      assert.equal(res.input_sha256,entry.input_sha256,id+" input");
      assert.equal(res.plot_data_sha256||null,entry.plot_data_sha256,id+" plot table");
      const png=await page.request.get(new URL(await page.getAttribute("#bc-canvas-img","src"),page.url()).href);
      assert(png.ok());
      assert.equal(createHash("sha256").update(await png.body()).digest("hex"),entry.png_sha256,id+" PNG");
    }
    assert(!/object Object/.test(await page.innerText("#bc-stats-bar")));
    if (id==="genome_circos-b") assert.equal(res.stats.tracks,"heat, bar, point");
    if (id==="forest_interval-b") assert.equal(res.stats.reference,1);
    if (id==="field_layout-a") {
      for (const width of [390,768,1060,1360]) {
        await page.setViewportSize({width,height:850});
        await fit(id+" "+width);
      }
    }
    await fit(id);
    await click("#bc-btn-back");
    if (hashes.size%10===0) console.log("Rendered",hashes.size);
  }
  await page.setViewportSize({width:1360,height:920});
  // Preserve the original tiny bridge fixtures as an independent compatibility test.
  // The full public-data transfers are exercised in smoke_public_studies.cjs.
  const {fixture}=require("./ui_fixtures.cjs");
  for(const kind of ["assembly","pan","panfamily","family","rna"])await fixture(page,kind);
  for (const [kind,id] of Object.entries({assembly:"assembly_nx",pan:"pan_core_curve",panfamily:"annotated_matrix",
    family:"ecdf",rna:"categorical_chord"})) {
    const route=({assembly:"research",rna:"rnaseq",family:"genefamily"})[kind]||kind;
    await click(".nav-btn[data-view="+route+"]");
    if(kind==="assembly")await click("[data-tab=assembly]");
    if(["rna","family"].includes(kind))await click('[data-study="'+kind+'"]');
    await page.waitForSelector("#rs-plant-plot");
    if(kind==="panfamily")await page.selectOption("#rs-focus","0");
    const data=await render(()=>click("#rs-plant-plot"));
    assert.equal(data.chart_id,id);
    if(kind==="assembly")assert.equal(data.stats.contigs,51);
    if(kind==="pan"){assert.equal(data.stats.core,2);assert.equal(data.stats.families,8);}
    if(kind==="panfamily"){assert.equal(data.stats.row_count,3);assert.equal(data.stats.missing,1);}
    if(kind==="family")assert.equal(data.stats.observations,69);
    if(kind==="rna")assert.equal(data.stats.flows,6);
    assert.equal(await page.getAttribute("#bc-btn-template","data-case-download"),null);
    await click("#bc-btn-back");
    console.log(kind,"→",id,"OK");
  }
  assert.deepEqual(errors,[]);
  if(reference) console.log("Input, plot table and PNG matched offline manifest for",hashes.size,"cases.");
  console.log("Plant gallery passed. 270 previews, 15 series, 7 domains, case editing and ZIP reopen, tree upload, bilingual navigation,",hashes.size,"case renders.");
}

(async()=>{
  const port = Number(process.argv[2]);
  assert(Number.isInteger(port)&&port>0&&port<65536);
  const browser = await chromium.launch({channel:process.env.PHYTOFLOW_BROWSER||undefined});
  try {
    const page=await browser.newPage({viewport:{width:1360,height:850}});
    page.setDefaultTimeout(30000);
    try { await run(page,port); }
    catch(err) {
      if (process.env.PHYTOFLOW_UI_SHOTS) await page.screenshot({path:path.join(process.env.PHYTOFLOW_UI_SHOTS,"library-failure.png")});
      throw err;
    }
  } finally { await browser.close(); }
})().catch(err=>{console.error(err);process.exitCode=1});
