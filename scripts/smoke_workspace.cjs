/* Run against an isolated --web instance. Network and account access are not required. */
const assert=require("node:assert/strict"),fs=require("node:fs/promises"),path=require("node:path");
const {chromium}=require("playwright");
const url="http://127.0.0.1:"+process.argv[2];
async function run(p){
  const errors=[],external=[],calls=[];
  p.on("pageerror",e=>{errors.push(e.message);console.error(e.message);});
  p.on("request",r=>{
    if(!r.url().startsWith(url+"/")&&/^https?:/.test(r.url()))external.push(r.url().split("?")[0]);
    if(r.method()==="POST")calls.push(new URL(r.url()).pathname);
  });
  const click=s=>p.locator(s).first().click();
  const read=s=>p.locator(s).first().innerText();
  const home=()=>click('.nav-btn[data-view="home"]');
  const ready=()=>p.waitForSelector("#rs-output .rs-kpi:visible");
  const f=(name,text)=>({name,mimeType:"text/plain",buffer:Buffer.from(text)});
  const choose=async(files,tool)=>{
    const n=calls.length;
    await p.setInputFiles("#ws-files",files);
    await p.waitForSelector("[data-intake="+tool+"]");
    assert.equal(calls.length,n,"Header inspection must not submit data");
    await click("[data-intake="+tool+"]");
  };
  const download=async id=>{
    const [d]=await Promise.all([p.waitForEvent('download'),click(id)]);
    return {name:d.suggestedFilename(),buffer:await fs.readFile(await d.path()),mimeType:"application/zip"};
  };
  const snap=async name=>{
    if(process.env.PHYTOFLOW_PREVIEWS)await p.screenshot({path:path.join(process.env.PHYTOFLOW_PREVIEWS,"ws-"+name+".png")});
  };
  const compare=[];
  const gi=1024**3,capacity={total:16*gi,available:7*gi,disk:128*gi,cpus:8,writable:true,approximate:false,basis:"available"};
  const profile={name:"Test node",id:"simulated",ssh_alias:"",host:"node.invalid",user:"test",max_threads:12};
  await p.route("**/api/profiles",r=>r.fulfill({json:[profile]}));
  await p.route("**/api/research/resources",r=>r.fulfill({json:capacity}));
  await p.route("**/api/research-transfer/capacity",r=>{
    compare.push(r.request().postDataJSON());
    return r.fulfill({json:{...capacity,available:96*gi,total:128*gi,disk:350*gi,cpus:32,limit:12}});
  });
  await p.goto(url,{waitUntil:"networkidle"});
  await p.waitForSelector("#ws-choose");
  for(const [lang,w] of [["zh",1360],["en",1024],["zh",390]]){
    await p.setViewportSize({width:w,height:850});await click("[data-lang="+lang+"]");
    await click("#pf-capacity");await p.waitForSelector("#hp-this .hp-verdict");
    await p.fill("#hp-ram","48");await p.fill("#hp-disk","64");await p.fill("#hp-threads","8");
    assert.equal(await p.locator("#hp-this .hp-verdict").getAttribute("data-grade"),"short");
    await p.selectOption("#hp-node","simulated");assert.equal(compare.length,w===1360?0:w===1024?1:2);
    await click("#hp-read");await p.waitForSelector("#hp-there .hp-verdict");
    assert.deepEqual(compare.at(-1),{profile_id:"simulated"});
    assert.equal(await p.locator("#hp-there .hp-verdict").getAttribute("data-grade"),"ok");
    assert(await p.locator("#hp").evaluate(d=>d.scrollWidth<=d.clientWidth+1));
    await snap("compare-"+lang+w);
    await p.fill("#hp-threads","13");
    assert.equal(await p.locator("#hp-there .hp-verdict").getAttribute("data-grade"),"short");
    await p.selectOption("#hp-task","network");assert.equal(await p.inputValue("#hp-ram"),"");
    await p.keyboard.press("Escape");
    await click("#ws-examples");await click('[data-pick="network"]');
    await p.waitForSelector(".wg-layout [data-try]");
    assert.match(await read(".wg-layout article"),/180/);
    await snap("guide-"+lang+w);
    assert(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    await p.keyboard.press("Escape");
  }
  await p.setViewportSize({width:1400,height:960});
  await click(".nav-btn[data-view=rnaseq]");
  await click("#pf-capacity");assert.equal(await p.inputValue("#hp-task"),"rnaseq");
  await p.fill("#hp-ram","14");await p.fill("#hp-disk","64");await p.selectOption("#hp-node","simulated");
  await click("#hp-read");await click("#hp-use");
  assert.equal(await p.inputValue("#inp-exec-mode"),"remote_ssh");
  assert(!(await p.isChecked("#inp-upload-local")));
  assert(!calls.some(r=>r.includes("/api/jobs")));
  await click('.choices label:has(input[name="inp-exec-mode"][value="local"])');await home();
  await p.keyboard.press("Control+k");await p.fill("#ws-query","WGCNA");await p.keyboard.press("Enter");
  await p.waitForSelector("#wc-example");await click("#wc-example");
  await p.waitForSelector("#wc-results .rs-kpi,#wc-track .rs-error");
  assert(!await p.isVisible("#wc-track .rs-error"),await read("#wc-track"));
  assert.match(await read("#wc-results .rs-kpi"),/160/);
  assert(!await p.isVisible("#rs-output"),"Do not mix a fit with a second demo");
  assert.deepEqual(await p.evaluate(()=>[.995662,-.999991,1,-1,-.002].map(r=>FitPlots.corr(r,2,true))),
    ["0.996","<−.999","1.00","-1.00","0.00"]);
  for(const chart of ["samples","genes","matrix","power","scatter","mm"]){
    await click('[data-wf="'+chart+'"]');await p.waitForSelector("#wf-figure svg");
    const clipped=await p.locator("#wf-figure svg").evaluate(svg=>{
      const frame=svg.getBoundingClientRect();
      return [...svg.querySelectorAll("text")].filter(el=>{
        const r=el.getBoundingClientRect();
        return r.left<frame.left-2||r.right>frame.right+2||r.top<frame.top-2||r.bottom>frame.bottom+2;
      }).map(el=>el.textContent).slice(0,4);
    });
    assert.deepEqual(clipped,[],chart+" clipped labels: "+clipped);
  }
  await click(".wf-drill summary");
  const firstGene=await p.locator("[data-wf-gene]").first().getAttribute("data-wf-gene");
  await click("[data-wf-gene]");await p.waitForSelector("#gp-chart svg");
  assert.equal(await read(".gp-meta strong"),firstGene);
  assert.equal(await p.locator("#gp-chart [data-gp-point]").count(),24);
  await click("#gp-groups");
  await p.selectOption("#gp-sample","1");
  const expr=await download("#gp-tsv");
  assert.equal(expr.buffer.toString().trim().split(/\r?\n/).length,25);
  assert.match(expr.buffer.toString(),/library_total/);
  const profileSvg=await download("#gp-svg");assert(!profileSvg.buffer.toString().includes("data-gp-"));
  await click("#gp-neighbors button");
  await p.waitForSelector("#gp-back");
  assert.notEqual(await read(".gp-meta strong"),firstGene);
  await click("#gp-back");
  await p.waitForFunction(s=>document.querySelector(".gp-meta strong")?.textContent===s,firstGene);
  await p.keyboard.press("Escape");await p.waitForSelector("#gp",{state:"detached"});
  console.log("Audited teaching gene, all 24 samples, saved TSV and SVG and navigated exported neighbors");
  const fit=await download("#wc-download");
  await home();
  await choose([fit],"restore-fit");
  await p.waitForFunction(()=>document.querySelector("#wc-track")?.textContent.includes("恢复"));
  await click("#wc-use");await ready();
  assert.match(await read("#rs-output"),/650/);
  console.log("Opened offline teaching fit, restored a saved ZIP and transferred 650 edges");
  await home();
  const counts=f("Orthogroups.GeneCount.tsv","\ufeffOrthogroup\tX\tY\tZ\nOG1\t1\t2\t1\nOG2\t0\tNA\t1");
  const map=f('family.csv','"family","group_id"\n"α, one","OG1"\n"α, one","OG2"');
  await choose([map,counts],"panfamily");
  await p.waitForSelector("#rs-secondary");
  assert.match(await p.inputValue("#rs-primary"),/Orthogroup/);assert.match(await p.inputValue("#rs-secondary"),/one/);
  await click("#rs-run");await ready();await p.selectOption("#rs-focus","0");
  await click('[data-pf-cell="0:1"]');
  assert.match(await read(".pf-call"),/家族存在/);
  assert.match(await read(".pf-call"),/总拷贝数\s*未知/);
  assert.match(await read(".pf-call"),/已观测下界\s*2/);
  await snap("dosage");
  await p.locator('[data-pf-cell="0:1"]').press("ArrowDown");
  assert.match(await read(".pf-call"),/OG1/);
  await p.locator('[data-pf-cell="1:1"]').press("ArrowDown");
  assert.match(await read(".pf-call"),/OG2/);
  const picture=await download("#rs-svg");assert(!picture.buffer.toString().includes("data-pf-cell"));
  await p.selectOption("#rs-focus","");await click('[data-pf-cell="0:1"]');await click("#rs-trace");
  await p.waitForSelector('[data-pf-cell="0:1"][aria-pressed=true]');
  assert.equal(await p.locator(".rs-chart svg text").filter({hasText:/^\?$/}).count(),2);
  await click("[data-mode=pav]");
  assert.equal(await p.locator(".rs-chart svg text").filter({hasText:/^\?$/}).count(),1);
  const saved=await download("#rs-zip");
  await home();
  p.once("dialog",d=>d.accept());
  await choose([saved],"restore");
  await p.waitForSelector("#rs-secondary");
  await p.waitForSelector(".rs-empty");
  assert.match(await p.inputValue("#rs-primary"),/OG2/);
  await click("#rs-run");await ready();
  await home();
  await choose([f("sample.fa",">A\nAACGTN\n>B\nGC\n")],"sequences");
  await p.waitForFunction(()=>document.querySelector("#rs-primary")?.value.includes("sample\tA\t6"));
  await click("#rs-run");await ready();
  await home();
  const design=f("samples.csv","sample,condition\nA,CK\nB,CK\nC,Heat\nD,Heat\n");
  const matrix=f("counts.tsv","gene_id\tA\tB\tC\tD\nGene1\t2\t3\t4\t5\n");
  await choose([design,matrix],"rna");await p.waitForSelector("#rs-control");
  assert.equal(await p.inputValue("#rs-control"),"");
  assert.match(await p.inputValue("#rs-secondary"),/A,CK/);
  await home();await p.setInputFiles("#ws-files",[design,matrix]);
  await p.waitForSelector("[data-intake=fit]");await snap("intake");
  await click("#ws-clear");assert(!await p.isVisible("#ws-intake"));
  await click("#pf-find");await p.fill("#ws-query","火山图");
  await p.waitForSelector('#ws-results [data-go="chart:volcano_plot"]');
  await snap("search");await click('[data-go="chart:volcano_plot"]');
  await p.waitForSelector("#bc-canvas-img:visible",{timeout:50000});
  await home();await click("#pf-find");await p.fill("#ws-query","SSH");
  await p.keyboard.press("ArrowDown");await p.keyboard.press("Escape");
  assert.equal(await p.locator("dialog[open]").count(),0);
  assert.deepEqual(errors,[]);assert.deepEqual(external,[]);
  assert(!calls.some(x=>x.startsWith("/api/coexpression/ssh/")));
  console.log("PASS home, bilingual guides, intake, pan-family drill-down, ZIP, FASTA, expression design, chart search, no external requests");
}
(async()=>{
 const browser=await chromium.launch({channel:process.env.PHYTOFLOW_BROWSER||undefined});
 try{
  const p=await browser.newPage();p.setDefaultTimeout(18000);await run(p);
 }finally{await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
