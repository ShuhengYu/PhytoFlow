// Fresh session. Exercise real routes, cross-workbench handoffs and errors, without interception.
const assert=require("node:assert/strict");
const {chromium}=require("playwright");
const fs=require("node:fs/promises"),path=require("node:path");

async function checkDesks(p,port,folder){
  const errors=[],dialogs=[],transfers=[],remote=[];
  const el=s=>p.locator(s).first(),click=s=>el(s).click(),field=id=>el("#rs-"+id);
  const nav=k=>click('.nav-btn[data-view="'+k+'"]');
  p.on("pageerror",e=>errors.push(e.message));
  p.on("request",r=>{
    const u=new URL(r.url());
    if(u.protocol.startsWith("http")&&u.hostname!=="127.0.0.1")remote.push(u.hostname);
    if(u.pathname.endsWith("/from-pan")||u.pathname.endsWith("/research-transfer/evidence"))transfers.push(u.pathname);
  });
  let cancel=false;
  p.on("dialog",async d=>{
    dialogs.push(d.message());
    if(cancel){cancel=false;await d.dismiss()}else await d.accept();
  });
  async function snap(name){
    if(folder){await fs.mkdir(folder,{recursive:true});await p.screenshot({path:path.join(folder,name+".png")})}
  }
  async function run(){
    await click("#rs-run");
    await p.waitForSelector("#rs-output .rs-kpi,#rs-status.rs-error");
    if(await el("#rs-status.rs-error").isVisible())throw Error(await field("status").innerText());
    await p.waitForFunction(()=>!document.querySelector("#rs-run").disabled);
  }
  const find=async(q,k)=>{
    await click("#pf-find");
    await el("#ws-query").fill(q);
    await click('#ws-results [data-go="'+k+'"]');
  };
  const idle=()=>p.waitForSelector("#view-evolution.active[aria-busy=false] #ex-picture svg");
  const ev=()=>p.evaluate(()=>Evolution.inputs.S());
  const report={};
  await p.goto("http://127.0.0.1:"+port+"/",{waitUntil:"networkidle"});
  try{
    const desks=await p.locator(".ws-topic").evaluateAll(items=>Object.fromEntries(items.map(el=>
      [el.dataset.desk,[...el.querySelectorAll("button")].map(b=>b.dataset.go)])));
    assert.deepEqual(desks,{genome:["quality","assembly","pan","evolution"],
      families:["genefamily","family","panfamily"],transcript:["rnaseq","rna","network","evidence","rna_analysis"]});
    report.desks=desks;
    await snap("home-small");
    await click('.ws-topic [data-go=evolution]');
    await idle();
    const original=await ev();
    assert.equal(original.atlas.license.includes("CC BY"),true);
    assert.match(await el("#pf-route").textContent(),/基因组与比较进化/);
    await snap("first-tree-small");
    await nav("pan");
    await click("#rs-evo");
    await p.waitForFunction(()=>document.getElementById("rs-primary")?.value.includes("\t"));
    const table=await field("primary").inputValue(),exclude=await field("exclude").inputValue();
    const rows=table.trim().split("\n");
    assert.equal(rows.length,1501);
    assert.equal(rows[0].split("\t").length,9);
    const subset=rows.slice(1,5).map(r=>r.split("\t")[0]);
    await field("subset").fill(subset.join("\n"));
    await run();
    await click("[data-mode=curve]");
    await nav("story");
    await click("#pf-back");
    assert.equal(await field("subset").inputValue(),subset.join("\n"));
    assert.equal(await el("#rs-output [data-mode=curve]").getAttribute("aria-pressed"),"true");
    await field("to-evolution").scrollIntoViewIfNeeded();
    await snap("pan");
    cancel=true;
    await click("#rs-to-evolution");
    assert.equal(transfers.length,0);
    assert.equal((await ev()).view.chart,"atlas");
    await click("#rs-to-evolution");
    await idle();
    const partial=await ev();
    assert.deepEqual(partial.charts,["copies"]);
    assert.equal(partial.view.chart,"copies");
    assert.deepEqual(partial.view.outgroups,exclude.trim().split("\n").filter(Boolean));
    assert.match(await el("#ex-project-title,.ex-project-title").textContent(),/GeneCount/);
    await snap("counts");
    report.pan={input:rows.length-1,selected:subset.length,outgroups:partial.view.outgroups.length,chart:partial.view.chart};
    await click("#pf-back");
    assert.equal(await field("primary").inputValue(),table);
    await click("#rs-evo");
    await p.waitForFunction(()=>document.getElementById("rs-primary")?.value.trim().split("\n").length===5);
    const returned=(await field("primary").inputValue()).trim().split("\n");
    assert.deepEqual(returned,rows.slice(0,5));
    assert.equal(await field("exclude").inputValue(),exclude);
    // Format-only regression probes. Do not substitute zeros for unknowns or turn PAV into copy counts.
    await field("primary").fill("group\tA\tB\tC\nG1\tNA\t0\t2\nG2\t1\t1\t0");
    await field("exclude").fill("");
    await run();
    await click("#rs-to-evolution");
    await p.waitForSelector(".rs-flow [role=status]:not(:empty)");
    assert.match(await el(".rs-flow [role=status]").innerText(),/G1 · A/);
    assert.equal((await ev()).view.chart,"copies");
    await field("primary").fill("group\tA\tB\tC\nP1\tNA\t0\t1\nP2\t1\t1\t0");
    await field("matrix_type").selectOption("presence");
    await run();
    assert.equal(await p.locator("#rs-to-evolution,#rs-to-pf").count(),0);
    assert.match(await el(".rs-flow").textContent(),/存在／缺失/);
    report.guards=["cancel","no substitution","binary blocked"];
    await find("多物种","family");
    await field("primary").fill("species\tgene_id\tlength_aa\nA\t0001\t200\nB\t0002\t300\nB\tmissing_id\t71\nC\tunmatched\t150");
    await run();
    await field("family-ref").selectOption("B");
    await click("#rs-go-rna");
    await field("primary").fill("gene\ta\tb\tc\td\te\n0001\t2\t2\t89\t102\t2\n0002\t41\t39\t3\t2\t3\n0003\t0\t0\t0\t0\t0");
    await field("secondary").fill("sample\tcondition\na\tC\nb\tC\nc\tT\nd\tT\ne\tH");
    await field("control").fill("C");
    await run();
    assert.equal(await field("ref").inputValue(),"B");
    await field("contrast").selectOption("T");
    await field("ref").selectOption("C");
    const failure=p.waitForResponse(r=>r.url().endsWith("/research-transfer/evidence"));
    await click("#rs-evidence");
    assert.equal((await failure).status(),422);
    const message=el(".rs-flow [role=status]");
    await p.waitForSelector(".rs-flow [role=status]:not(:empty),#rs-status.rs-error");
    assert.match((await message.textContent())+(await field("status").textContent()),/Zero exact gene ID matches|完全不匹配/);
    assert.equal(await p.locator("#view-evidence.active").count(),0);
    await field("ref").selectOption("B");
    assert.equal(await message.textContent(),"");
    assert.equal(await field("status").textContent(),"");
    await field("evidence").scrollIntoViewIfNeeded();
    await snap("rna");
    const response=p.waitForResponse(r=>r.url().endsWith("/research-transfer/evidence"));
    await click("#rs-evidence");
    const x=await (await response).json();
    assert.deepEqual([x.matched,x.total,x.count],[1,2,3]);
    assert(!x.family.includes("0001")&&x.family.includes("0002")&&x.family.includes("missing_id"));
    await p.waitForFunction(()=>document.querySelector("#view-evidence.active")?.textContent.includes("1 / 2 IDs"));
    assert(dialogs.some(s=>s.includes("1 / 2")));
    report.family={matched:x.matched,total:x.total,fit:x.count};
    await snap("ids");
    await click("#pf-back");
    assert.equal(await field("ref").inputValue(),"B");
    assert.equal(await field("contrast").inputValue(),"T");
    assert.equal(await message.textContent(),"");
    assert.equal(await field("status").textContent(),"");
    report.referenceRetry=true;
    await click("#pf-back");
    assert.equal(await field("family-ref").inputValue(),"B");
    await find("泛基因家族","panfamily");
    const panel="#rs-comparative ";
    await click(panel+'button[data-choice="upload"]');
    const raw="accession\tlocus_id\tgene_id\tsubgenome\ttissue\tcondition\tunit\texpression\n"+
      "A\tl\tg\tA\tleaf\tT\tTPM\t0\nB\tl\th\tA\tleaf\tT\tTPM\t\r\n";
    await el(panel+'[data-tsv=expression]').setInputFiles({
      name:"probe.tsv",mimeType:"text/tab-separated-values",buffer:Buffer.from(raw)
    });
    await p.waitForSelector(panel+"[data-loaded=expression]:not(:empty)");
    const analysis=p.waitForResponse(r=>r.url().endsWith("/api/comparative/loci"));
    await click(panel+"[data-cv=analyze]");
    const res=await analysis;
    assert.equal(res.status(),200);
    const {summary,tables,sources}=await res.json();
    assert.equal(sources.expression,require("node:crypto").createHash("sha256").update(raw).digest("hex"));
    assert.deepEqual(tables.expression.map(r=>r.expression),[0,null]);
    report.expression=[summary.expression.measured_zero,summary.expression.missing];
    assert.deepEqual(report.expression,[1,1]);
    await p.waitForSelector(panel+"[data-cv=export]:visible");
    await click("[data-lang=en]");
    assert.match(await el("#pf-route").textContent(),/Gene & pan-gene families/);
    await nav("home");
    await snap("home-en");
    assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),true);
    assert.deepEqual(errors,[]);assert.deepEqual(remote,[]);
    report.requests=transfers;report.uiErrors=errors;report.externalHosts=remote;
    if(folder)await fs.writeFile(path.join(folder,"desks.json"),JSON.stringify(report,null,2));
    console.log("Workbenches passed",JSON.stringify(report));
  }catch(e){
    console.error("Route",await el("#pf-route").textContent(),"Errors",errors,"Dialogs",dialogs.length);
    console.error(await p.locator(".rs-flow [role=status]:visible,#rs-status:visible,#ex-message:visible").allTextContents());
    await snap("failed");throw e;
  }
}

async function main(){
  const port=Number(process.argv[2]);
  assert(Number.isInteger(port)&&port>0&&port<65536);
  const browser=await chromium.launch({channel:process.env.PHYTOFLOW_BROWSER||undefined});
  try{
    const p=await browser.newPage({viewport:{width:1366,height:768},locale:"zh-CN"});
    p.setDefaultTimeout(20000);
    await checkDesks(p,port,process.argv[3]);
  }finally{await browser.close()}
}
if(require.main===module)main().catch(e=>{console.error(e);process.exitCode=1});
module.exports={checkDesks};
