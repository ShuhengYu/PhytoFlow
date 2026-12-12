// Invoked by smoke_desktop.py --ui against its disposable, loopback-only data directory.
// Requires Node and Playwright in the development environment. The app itself needs neither.
const { chromium } = require("playwright");
const assert = require("node:assert/strict");

async function check(page, port) {
  const errors = [];
  page.on("pageerror", error => errors.push(error.message));
  const click = selector => page.locator(selector).first().click();
  const view = name => click(`[data-view="${name}"]`);
  const choose = (name, value) => click(`label:has(input[name="${name}"][value="${value}"])`);
  await page.goto(`http://127.0.0.1:${port}/`, { waitUntil: "networkidle" });
  await view("jobs");
  await page.waitForSelector("#jobs-placeholder");
  await view("rnaseq");
  await click("#btn-preflight");
  await page.waitForSelector("#pf-status.pass");
  await choose("inp-input-type", "matrix");
  assert.equal(await page.locator("#pf-status.pass").count(), 0);
  assert(await page.isVisible("#row-matrix"));
  assert(!await page.isVisible("#row-gff"));
  await choose("inp-input-type", "demo");

  for (const [name, button, title] of [
    ["rnaseq", "#btn-run-job", "RNAseq"],
    ["genefamily", "#btn-run-gf", "WRKY"],
  ]) {
    await view(name);
    await click(button);
    await page.waitForSelector(".job-item.active .status-pill.completed", { timeout: 90000 });
    assert((await page.innerText("#detail-title")).includes(title));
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
  assert.equal(new Set(ids).size, 24);
  for (const id of ids) {
    await click(`[data-chart-id="${id}"]`);
    await page.waitForSelector("#bc-dl-svg[href]");
    await page.locator("#bc-canvas-img").evaluate(img => img.decode());
    const preview = await page.locator("#bc-canvas-img").boundingBox();
    assert(preview && preview.width > 0 && preview.y < 600, id);
    assert(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), id);
    if (id === "volcano_plot") {
      await page.fill("#bc-opt-title", "Review");
      assert.equal(await page.locator("#bc-dl-svg[href]").count(), 0);
      assert(await page.isDisabled("#bc-btn-zoom"));
      await click("#bc-btn-render");
      await page.waitForSelector("#bc-dl-svg[href]");
    }
    await click("#bc-btn-back");
  }
  for (const lang of ["zh", "en"]) {
    await click(`[data-lang="${lang}"]`);
    for (const name of ["rnaseq", "genefamily", "jobs", "studio", "servers", "plugins"]) {
      await view(name);
      for (const width of [1440, 1060, 1024, 920, 768, 390]) {
        await page.setViewportSize({ width, height: 700 });
        assert(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), [lang, name, width].join(" "));
      }
    }
    await click("#btn-toggle-theme");
  }
  assert.deepEqual(errors, []);
  console.log("UI passed: both workflows, filters, zoom, 24 chart previews, stale exports and 72 layout checks");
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
