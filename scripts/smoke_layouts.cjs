// Exercise the desktop against a disposable profile on loopback.
const {chromium} = require("playwright");
const assert = require("node:assert/strict");
const path = require("node:path");

async function run(page,port) {
  const errors = [];
  page.on("pageerror",e=>errors.push(e.message));
  const click = s=>page.locator(s).first().click();
  async function render(action) {
    const waiting=page.waitForResponse(r=>r.url().endsWith("/api/charts/render"));
    await action();
    const res=await waiting;
    if (!res.ok()) throw new Error(await res.text());
    const output=await res.json();
    await page.waitForFunction(id=>document.querySelector("#bc-dl-svg")?.getAttribute("href")?.includes(id),output.render_id);
    await page.locator("#bc-canvas-img").evaluate(img=>img.decode());
    return output;
  }
  async function shot(name) {
    if (process.env.PHYTOFLOW_UI_SHOTS)
      await page.screenshot({path:path.join(process.env.PHYTOFLOW_UI_SHOTS,name+".png")});
  }
  const navigate = async width => {
    await page.setViewportSize({width,height:900});
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),"Overflow at "+width);
  };
  await page.goto("http://127.0.0.1:"+port+"/",{waitUntil:"networkidle"});
  await click('[data-view="studio"]');
  await click("#studio-tab-gallery");
  await click("#bc-chart-library");
  await page.waitForSelector("[data-bc-cat='01']");
  const unique=new Set();
  for (const [i,n] of [16,9,7,7,12,9].entries()) {
    await click(`[data-bc-cat="0${i+1}"]`);
    const ids=await page.locator(".bc-card").evaluateAll(nodes=>nodes.map(n=>n.dataset.chartId));
    assert.equal(ids.length,n);
    ids.forEach(k=>unique.add(k));
  }
  assert.equal(unique.size,60);
  await click('[data-bc-cat="all"]');
  await shot("taxonomy");
  for (const w of [1040,390,1440]) await navigate(w);
  await click('[data-chart-id="grouped_bar"]');
  let output=await render(()=>click("#bc-preview-demo"));
  assert.equal(output.layout.preset,"nature");
  output=await render(()=>click('[data-width-mm="89"]'));
  assert.equal(output.layout.width_mm,89);
  assert.deepEqual(output.layout.font_sizes_pt,[6,7,8]);
  await shot("nature");
  await render(()=>click('[data-preset="science"]'));
  assert.equal(await page.locator("#bc-layout-widths button").count(),4);
  output=await render(()=>page.fill("#bc-opt-width","121"));
  assert.equal(output.layout.width_mm,121);
  output=await render(()=>click('[data-preset="custom"]'));
  assert.equal(output.layout.preset,"science");
  assert.equal(output.layout.width_mm,121);
  await page.fill("#bc-opt-custom-colors","#fff");
  assert.equal(await page.getAttribute("#bc-opt-custom-colors","aria-invalid"),"true");
  output=await render(()=>page.fill("#bc-opt-custom-colors","#ffffff,#FEFEFE,#005599"));
  assert.match(await page.textContent("#bc-contrast"),/3/);
  assert(output.layout.warnings.some(s=>s.includes("contrast")));
  await click("#bc-type-weights summary");
  output=await render(()=>page.fill("#bc-opt-line-width","1.2"));
  assert.equal(output.layout.line_pt,1.2);
  await click("[data-lang=en]");
  assert.match(await page.textContent("#bc-layout-note"),/121/);
  assert.match(await page.textContent("#bc-source-pill"),/Simulated demo/);
  for (const w of [1040,390,1440]) await navigate(w);
  await page.locator("#bc-publication").scrollIntoViewIfNeeded();
  await shot("custom");
  await click("#bc-btn-back");
  for (const w of [1040,390,1440]) {
    await navigate(w);
    if (w===390) await shot("narrow");
  }
  if (process.env.PHYTOFLOW_TEST_OLD_CHART) {
    const old=await render(()=>page.setInputFiles("#bc-zip-input",process.env.PHYTOFLOW_TEST_OLD_CHART));
    assert(!old.layout);
    assert(await page.isVisible("#bc-legacy-info"));
    assert.match(await page.textContent("#bc-legacy-info"),/legacy\//);
    assert.match(await page.textContent("#bc-width-label"),/in/);
    await shot("legacy");
    output=await render(()=>click('[data-preset="cell"]'));
  } else {
    await click('[data-chart-id="line_area"]');
    await render(()=>click("#bc-preview-demo"));
    output=await render(()=>click('[data-preset="cell"]'));
  }
  assert.equal(output.layout.preset,"cell");
  assert.equal(output.layout.width_mm,174);
  assert.deepEqual(output.layout.font_sizes_pt,[7,8,9]);
  assert(!await page.isVisible("#bc-legacy-info"));
  assert.equal(errors.length,0,JSON.stringify(errors));
  console.log("PASS 60 chart IDs, six categories, physical sizes, four style selections, HEX and layout warnings, bilingual UI");
}

(async()=>{
  const port=Number(process.argv[2]);
  assert(Number.isInteger(port)&&port>0&&port<65536);
  const browser=await chromium.launch({channel:process.env.PHYTOFLOW_BROWSER||undefined});
  try {
    const page=await browser.newPage({viewport:{width:1440,height:900}});
    page.setDefaultTimeout(45000);
    try {await run(page,port);}
    catch (err) {
      if(process.env.PHYTOFLOW_UI_SHOTS)
        await page.screenshot({path:path.join(process.env.PHYTOFLOW_UI_SHOTS,"layout-error.png")});
      throw err;
    }
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
