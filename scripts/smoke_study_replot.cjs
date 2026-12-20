/* Optional real-study regression. Run against a fresh local preview with the public cases. */
const assert = require("node:assert/strict");
const path = require("node:path");
const {chromium} = require("playwright");
const url = "http://127.0.0.1:" + process.argv[2];
const out = process.env.PHYTOFLOW_UI_SHOTS;
async function run(p) {
  const issues = [];
  p.on("pageerror", e => issues.push(e.message));
  p.on("request", r => { if (/^https?:/.test(r.url()) && !r.url().startsWith(url+"/")) issues.push("external request"); });
  p.on("response", r => { if (r.status() >= 400) issues.push([new URL(r.url()).pathname,r.status()]); });
  const click = s => p.locator(s).first().click();
  const read = s => p.locator(s).first().innerText();
  const nav = k => click(".nav-btn[data-view="+k+"]");
  const done = async name => {
    await p.waitForSelector(".job-item.active .status-pill.completed,.job-item.active .status-pill.failed",{timeout:180000});
    assert.match(await read("#detail-title"), name);
    assert(await p.isVisible(".job-item.active .status-pill.completed"),await read(".job-item.active"));
  };
  async function check(terms,hits,fdr,up,down,shot) {
    await click('[data-subtab="overview"]');
    await p.waitForFunction(n => document.querySelector("#detail-steps")?.innerText.includes(n),String(hits));
    const kpis=await p.locator("#detail-kpis .k-v").allTextContents();
    assert.deepEqual(kpis.map(Number),[38295,6,up,down,fdr]);
    const condition=await read("#detail-filter");
    assert(condition.includes(up===1353?"≥ 2，调整后 P < 0.01":"≥ 1，调整后 P < 0.05"));
    if(up===1353) assert(condition.includes("日志保留初次分析记录"));
    assert((await read("#detail-steps")).includes(terms+""));
    if (out&&shot) await p.screenshot({path:path.join(out,"study-"+shot+".png"),animations:"disabled"});
    await click('#tab-btn-table');
    await p.check("#tbl-only-sig");
    await p.waitForFunction(n => document.querySelector("#tbl-meta")?.innerText.split('/')[0].trim()===String(n),up+down);
    await click('[data-subtab="report"]');
    const report = p.frameLocator("#report-iframe");
    await report.getByText("参与检验 "+terms+" 项",{exact:false}).first().waitFor({timeout:60000});
    const body = await report.locator("body").innerText();
    assert(body.includes("差异基因 "+hits+" 项") && body.includes("0.05 的有 "+fdr+" 项"));
    assert(body.includes("PRJNA1222333"));
    console.log("Verified KPIs, job step, DE table and HTML",up,down,terms,hits,fdr);
  }
  async function change(effect,alpha,old) {
    await click("#btn-goto-studio");
    await p.waitForSelector("#st-lfc:visible");
    assert.equal(Number(await p.inputValue("#st-lfc")),old);
    await p.fill("#st-lfc",String(effect));
    await p.fill("#st-padj",String(alpha));
    const [res]=await Promise.all([
      p.waitForResponse(r=>r.url().endsWith("/replot")&&r.request().method()==="POST",{timeout:120000}),
      click("#btn-replot")
    ]);
    assert(res.ok());
    await nav("jobs");
    await p.waitForSelector('.job-item.active .status-pill.completed');
  }
  await p.goto(url,{waitUntil:"networkidle"});
  await click("[data-lang=zh]");
  await nav("rnaseq");
  assert.equal(await p.inputValue("#inp-input-type"),"public");
  await click("#btn-preflight");
  await p.waitForSelector("#pf-status.pass");
  await click("#btn-run-job");
  await done(/WT_45d/);
  await check(2295,2175,87,2955,4369);
  await change(2,.01,1);
  await check(2295,1775,108,1353,2404,"WT-stricter");
  await p.reload({waitUntil:"networkidle"});
  await click("[data-lang=zh]");
  await nav("jobs");
  await done(/WT_45d/);
  await check(2295,1775,108,1353,2404);
  await nav("genefamily");
  await p.waitForSelector("#gf-linked-rna option:nth-child(2)",{state:"attached"});
  const choices=await p.locator("#gf-linked-rna option").evaluateAll(nodes=>nodes.filter(o=>o.textContent.includes("WT_45d")).map(o=>o.value));
  assert.equal(choices.length,1);
  await p.selectOption("#gf-linked-rna",choices[0]);
  await click("#btn-run-gf");
  await done(/TCP_Family/);
  await click('[data-subtab="report"]');
  const link=p.frameLocator("#report-iframe");
  await link.getByText(/PRJNA1222333/).first().waitFor({state:"attached"});
  const text=await link.locator("body").textContent();
  assert.match(text,/absolute effect and adjusted P are 2(?:\.0)? and 0\.01/);
  assert.match(text,/检验结果可用 17/);
  console.log("TCP report retained the replot thresholds and both verified sources.");
  await p.locator(".job-item").filter({hasText:"WT_45d"}).first().click();
  await done(/WT_45d/);
  await change(1,.05,2);
  await check(2295,2175,87,2955,4369,"WT-restored");
  assert.deepEqual(issues,[]);
  console.log("PASS initial, changed, reloaded, linked and restored views with no external requests");
}
(async()=>{
  const browser=await chromium.launch({channel:process.env.PHYTOFLOW_BROWSER||undefined});
  try {
    const p=await browser.newPage({viewport:{width:1570,height:1060},locale:"zh-CN"});
    p.setDefaultTimeout(30000);
    try {await run(p);}
    catch(e) {
      if(out) await p.screenshot({path:path.join(out,"replot-error.png")});
      throw e;
    }
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1});
