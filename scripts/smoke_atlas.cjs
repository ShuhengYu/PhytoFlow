// No routing, network mocks, study folders or seed projects. Use a fresh browser context.
const {chromium}=require("playwright");
const assert=require("node:assert/strict");
const fs=require("node:fs/promises"),path=require("node:path");

async function checkAtlas(page,port,folder){
  const errors=[],requests=[],shots=[];
  const loc=s=>page.locator(s).first();
  page.on("pageerror",e=>errors.push(e.message));
  page.on("request",r=>requests.push(r.url()));
  await page.goto("http://127.0.0.1:"+port+"/",{waitUntil:"networkidle"});
  const shot=async name=>{
    if(!folder)return;
    await fs.mkdir(folder,{recursive:true});
    await page.screenshot({path:path.join(folder,name+".png")});
    shots.push(name);
  };
  await shot("home");
  const summary=()=>page.evaluate(()=>Evolution.inputs.S());
  const idle=async (ok=true)=>{
    await page.waitForSelector("#view-evolution[aria-busy=false]");
    if(ok)assert.deepEqual(await page.locator(".ex-message.is-error:visible").allTextContents(),[]);
  };
  const action=async(k,suffix="")=>{
    await loc('[data-ex="'+k+'"]'+suffix).click();
    await idle();
  };
  const render=async k=>{
    await action("chart",'[data-chart="'+k+'"]');
    assert.equal((await summary()).view.chart,k);
    assert.ok(await loc("#ex-picture svg").isVisible(),k);
    return page.locator("#ex-picture [data-target]").count();
  };
  const start=Date.now();
  await loc('[data-view="evolution"]').click();
  await idle();
  const ms=Date.now()-start;
  const s=await summary();
  assert.equal(s.demo,false);
  assert.equal(s.atlas.license,"CC BY 4.0");
  assert.equal(s.tips.length,8);
  assert.equal(s.families,1500);
  assert.equal(s.nodes_with_counts,14);
  assert.equal(s.series.length,9);
  assert.equal(s.tracks,8);
  assert.equal(s.view.chart,"atlas");
  assert(!s.charts.includes("ks"));
  assert.equal(await page.locator(".ex-map .ex-menu").count(),4);
  assert.equal(await page.locator(".ex-map .ex-menu .ex-btn").count(),24);
  assert.equal(await page.locator(".ex-map .ex-needs").count(),24-s.charts.length);
  await loc('.ex-needs[data-key="ks"]').click();
  assert.match(await loc("#ex-dialog").innerText(),/Ks/);
  await action("close");
  assert((await loc("#ex-picture svg").boundingBox()).y<page.viewportSize().height-180);
  assert.equal(await page.locator("#ex-picture .ex-branch-hit").count(),14);
  assert((await loc("#ex-picture svg").textContent()).includes("Aethionema arabicum"));
  await shot("atlas");
  await action("sources");
  assert.match(await loc("#ex-dialog").innerText(),/10\.5281\/zenodo\.24296595/);
  await action("close");
  await action("catalog");
  assert.equal(await page.locator(".ex-catalog-item").count(),24);
  assert.equal(await page.locator(".ex-catalog-item.ex-ready").count(),s.charts.length);
  await loc('#ex-dialog [data-ex="view-info"][data-key="ks"]').click();
  assert.match(await loc("#ex-dialog").innerText(),/Ks/);
  assert.equal(await page.locator("#ex-dialog [data-chart=ks]").count(),0);
  await action("close");
  const branch=loc("#ex-picture .ex-branch-hit");
  await branch.focus();
  await page.keyboard.press("Enter");
  await idle();
  assert.equal(await branch.getAttribute("aria-pressed"),"true");
  await action("toggle-in");
  assert.equal((await summary()).view.ingroup_only,true);
  await action("undo");
  assert.equal((await summary()).view.ingroup_only,false);
  await action("redo");
  await action("toggle-in");
  const interactive={};
  for(const k of s.charts)interactive[k]=await render(k);
  await render("dots");
  await shot("markers");
  await action("exports");
  const [download]=await Promise.all([page.waitForEvent("download"),action("save",'[data-key="zip"]')]);
  const zip=await fs.readFile(await download.path());
  assert.equal(zip.subarray(0,2).toString(),"PK");
  await render("atlas");
  const load=async(buffer,ok)=>{
    await page.setInputFiles("#ex-open",{name:"project.zip",mimeType:"application/zip",buffer});
    await idle(ok);
  };
  await load(Buffer.from("damaged"),false);
  assert.equal((await summary()).view.chart,"atlas");
  assert(await page.locator(".ex-message.is-error:visible").count());
  await load(zip,true);
  const reopened=await summary();
  assert.equal(reopened.view.chart,"dots");
  assert.equal(reopened.atlas.license,"CC BY 4.0");
  await shot("reopened");
  await loc('[data-view="studio"]').click();
  await loc('[data-view="evolution"]').click();
  await idle();
  assert.equal((await summary()).view.chart,"dots");
  assert.equal(requests.filter(u=>u.endsWith("/api/evolution/atlas")).length,1);
  assert(!requests.some(u=>u.endsWith("/api/evolution/reference")||u.endsWith("/api/evolution/demo")));
  assert(!requests.some(u=>/^https?:/.test(u)&&new URL(u).hostname!=="127.0.0.1"));
  assert.deepEqual(errors,[]);
  const result={ms,interactive,shots,views:s.charts.length,zip:zip.length,restored:reopened.view.chart};
  if(folder)await fs.writeFile(path.join(folder,"atlas.json"),JSON.stringify(result,null,2));
  console.log("Offline evolution passed",JSON.stringify(result));
}

async function main(){
  const port=Number(process.argv[2]);
  assert(Number.isInteger(port)&&port>0&&port<65536);
  const browser=await chromium.launch({channel:process.env.PHYTOFLOW_BROWSER||undefined});
  try{
    const page=await browser.newPage({viewport:{width:1600,height:950},locale:"zh-CN"});
    page.setDefaultTimeout(45000);
    await checkAtlas(page,port,process.argv[3]);
  }finally{await browser.close()}
}
if(require.main===module)main().catch(e=>{console.error(e);process.exitCode=1});
module.exports={checkAtlas};
