/* Offline real plant study checks. No mock routes, remote compute or external data requests. */
const assert=require("node:assert/strict"),fs=require("node:fs/promises"),path=require("node:path");
const {chromium}=require("playwright");
const url="http://127.0.0.1:"+process.argv[2],out=process.env.PHYTOFLOW_UI_SHOTS;
async function run(p){
  const errors=[],external=[],failed=[];
  p.on("pageerror",e=>{errors.push(e.message);console.error(e);});
  p.on("request",r=>{if(/^https?:/.test(r.url())&&!r.url().startsWith(url+"/"))external.push(r.url().split("?")[0]);});
  p.on("response",r=>{if(r.status()>=400)failed.push([r.status(),new URL(r.url()).pathname]);});
  const read=s=>p.locator(s).first().innerText();
  const click=s=>p.locator(s).first().click();
  const nav=k=>click(".nav-btn[data-view="+k+"]");
  const shot=async(name,top=true)=>{
    if(top)await p.evaluate(()=>scrollTo(0,0));
    await p.evaluate(()=>document.fonts.ready);
    if(out)await p.screenshot({path:path.join(out,"study-"+name+".png"),animations:"disabled"});
    assert(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),"layout overflow: "+name);
  };
  const save=async(selector,name)=>{
    const [dl]=await Promise.all([p.waitForEvent("download",{timeout:120000}),click(selector)]);
    assert.equal(await dl.failure(),null);
    const data=await fs.readFile(await dl.path());
    if(out)await fs.writeFile(path.join(out,"study-"+name),data);
    console.log("download",name,data.length);
    return {name,buffer:data,mimeType:"application/zip"};
  };
  const ready=async label=>{
    await p.waitForSelector("#rs-output .rs-kpi:visible,#rs-status.rs-error:visible");
    if(await p.isVisible("#rs-status.rs-error"))throw Error(await read("#rs-status"));
    await p.waitForSelector(".rs-main .rs-chart svg");
    assert.match(await read("#rs-badge"),/Public data|公开数据/);
    assert(await p.isVisible(".rs-input .study-source"));
    console.log(label,(await read("#rs-output .rs-kpi")).replace(/\n/g," "));
    await shot(label);
  };
  async function studio(chart, checks){
    const [res]=await Promise.all([
      p.waitForResponse(r=>r.url().endsWith("/api/charts/render")),
      click("#rs-plant-plot")
    ]);
    if(!res.ok())throw Error(await res.text());
    const data=await res.json();
    assert.equal(data.chart_id,chart);
    for(const [key,value] of Object.entries(checks))assert.equal(data.stats[key],value,chart+" "+key);
    await p.waitForFunction(id=>document.querySelector("#bc-dl-svg")?.getAttribute("href")?.includes(id),data.render_id);
    await p.locator("#bc-canvas-img").evaluate(img=>img.decode());
    assert.doesNotMatch(await p.inputValue("#bc-opt-title"),/Synthetic|合成示例/);
    assert.equal(await p.getAttribute("#bc-btn-template","data-case-download"),null);
    console.log("Studio",chart,JSON.stringify(checks));
    await click("#bc-btn-back");
  }
  await p.goto(url,{waitUntil:"networkidle"});
  await click("[data-lang=en]");
  assert(await p.evaluate(()=>PlantStudies.available));
  await shot("home");
  await nav("research");await click("[data-tab=assembly]");await ready("assembly-profile");
  assert.match(await read("#rs-output"),/33,986|33986/);
  await save("#rs-svg","assembly-profile.svg");
  await nav("pan");await ready("PAV-view");
  assert.match(await read("#rs-output"),/58,315|58315/);
  assert.equal(await p.getAttribute("[data-mode=pav]","aria-pressed"),"true");
  assert.equal(await p.inputValue("#rs-matrix_type"),"presence");
  assert(await p.isDisabled("#rs-matrix_type"));
  assert(!await p.isVisible('#rs-output [data-mode=""]'));
  assert(!await p.isVisible("#rs-to-pf"));
  await save("#rs-svg","PAV-view.svg");
  await click("[data-mode=set]");await shot("PAV-materials");
  assert.match(await p.locator(".rs-main .rs-chart svg").textContent(),/Positive loci/);
  await click("[data-mode=spectrum]");await shot("PAV-spectrum");
  const svg=await save("#rs-svg","PAV-spectrum.svg");
  assert.match(svg.buffer.toString(),/45,961/);
  await click("#rs-add");await p.waitForFunction(()=>document.querySelector("#pf-basket").innerText.includes("1"));
  await click("[data-mode=curve]");await shot("PAV-curve");await save("#rs-svg","PAV-curve.svg");
  const pack=await save("#rs-zip","full-PAV.zip");
  await click("#rs-reset");
  await p.setInputFiles("input[data-import=restore]",pack);
  await p.waitForSelector(".rs-input .study-source");
  await click("#rs-run");await ready("reopen-pan");
  assert.equal(await p.inputValue("#rs-matrix_type"),"presence");
  assert.equal(await p.getAttribute("[data-mode=pav]","aria-pressed"),"true");
  await click("#rs-reset");
  await p.selectOption("#rs-matrix_type","presence");
  await p.fill("#rs-primary","group_id,A,B\ng1,1,0\ng2,2,1\n");
  await click("#rs-run");
  await p.waitForSelector("#rs-status.rs-error");
  assert.match(await read("#rs-status"),/Presence requires/);
  assert.deepEqual(failed.splice(0),[[422,"/api/research/pan"]],"Only the invalid binary table should be rejected");
  await p.fill("#rs-primary","group_id,A,B\ng1,1,0\ng2,NA,1\n");
  await click("#rs-run");await p.waitForSelector("#rs-output .rs-kpi:visible");
  assert.equal(await p.getAttribute("[data-mode=pav]","aria-pressed"),"true");
  assert(!await p.isVisible("#rs-to-pf"));
  assert.match(await p.locator(".rs-main .rs-chart svg").textContent(),/Presence \/ absence/);
  p.once("dialog",dialog=>dialog.accept());
  await click("#rs-reset");await ready("PAV-reload");
  await studio("pan_core_curve",{core:45961,families:58315});
  await nav("research");await click("[data-tab=assembly]");
  await studio("assembly_nx",{contigs:33986});
  await nav("panfamily");await ready("panfamily");
  await p.selectOption("#rs-focus",{label:(await p.locator("#rs-focus option").allTextContents()).find(x=>x.includes("TCP"))});
  await shot("panfamily-TCP");
  await studio("annotated_matrix",{missing:0});
  await nav("genefamily");
  assert.equal(await p.inputValue("#gf-input-type"),"public");assert(await p.isDisabled("#gf-evalue"));
  assert.match(await read("#gf-input-hint"),/PF03634/);await shot("tcp");
  await click("[data-study=family]");await ready("family");
  assert.match(await read(".rs-main"),/347/);
  await studio("ecdf",{observations:347});
  await nav("rnaseq");
  assert.equal(await p.inputValue("#inp-input-type"),"public");
  assert.match(await read("#rna-input-hint"),/PRJNA1222333/);await shot("leaves");
  await click("#btn-preflight");await p.waitForSelector("#pf-status.pass");
  await click("[data-study=rna]");await ready("rna");
  assert.match(await read(".rs-main"),/37,336|37336/);
  await click("#rs-other-study");await ready("rna-seed");
  assert.equal(await p.inputValue("#rs-control"),"DS");
  await click("[data-mode=heat]");await shot("response-map");
  await save("#rs-svg","response-map.svg");
  await save("#rs-zip","JY1605.zip");
  await studio("categorical_chord",{flows:8});
  await nav("rnaseq");await click("[data-study=rna]");await ready("rna-restored");
  assert.equal(await p.inputValue("#rs-control"),"DS");
  await p.fill("#rs-secondary","sample\tcondition\nx\tA\ny\tB\n");
  assert.equal(await p.locator(".rs-input .study-source").count(),0);
  assert(!await p.isVisible("#rs-zip"));
  await nav("rnaseq");await click("[data-study=network]");
  await click("#wc-example");
  await p.waitForSelector("#wc-results .rs-kpi,#wc-track .rs-error");
  assert(!await p.isVisible("#wc-track .rs-error"),await read("#wc-track"));
  assert.match(await read("#wc-results"),/GSE277254/);
  assert.match(await read("#wc-results .rs-kpi"),/1,800|1800/);
  for(const key of ["samples","genes","matrix","power","scatter","mm","sensitivity"]){
    await click("[data-wf="+key+"]");await p.waitForSelector("#wf-figure svg");
    await p.locator("#wf-figure").scrollIntoViewIfNeeded();
    await shot("network-"+key,false);
  }
  await save("#wc-download","network.zip");
  await click("[data-network=filter]");await ready("network-filter");
  assert.match(await read(".rs-main"),/4,993|4993/);
  await nav("evidence");
  await p.waitForSelector("#ev-results:visible");
  await p.waitForSelector("#view-evidence[aria-busy=false]");
  assert.match(await read("#ev-citation"),/GSE289280/);
  await shot("evidence-support");
  await p.fill("#ev-search","AT1G01010");await p.check("#ev-exact");
  await p.waitForSelector("#ev-table [data-gene]:has-text('AT1G01010')");
  await p.locator("#ev-table").scrollIntoViewIfNeeded();
  await shot("evidence-gene",false);
  const evidence=await save("[data-export=zip]","evidence.zip");
  await click("#ev-new");await p.setInputFiles("#ev-archive",evidence);
  await p.waitForSelector("#ev-results:visible");
  assert.match(await read("#ev-citation"),/GSE289280/);
  await nav("evolution");
  await p.waitForSelector("#ex-picture svg:visible,#ex-message.is-error:visible",{timeout:120000});
  if(await p.isVisible("#ex-message.is-error"))throw Error(await read("#ex-message"));
  const s=await p.evaluate(()=>Evolution.inputs.S());
  console.log("evolution",s.tips.length,s.charts,s.view.chart);
  assert.equal(s.tips.length,5);assert(!s.demo);assert(s.public_study);
  const view=async k=>{
    if(await p.evaluate(k=>Evolution.inputs.V().chart!==k,k)){
      await click("[data-ex=chart][data-chart="+k+"]");
      await p.waitForSelector("#view-evolution[aria-busy=false]");
      assert.equal(await p.evaluate(()=>Evolution.inputs.V().chart),k);
    }
    assert(await p.isVisible("#ex-content .study-source"));
  };
  await view("atlas");await shot("evolution-atlas");
  await view("ks");await shot("evolution-ks");
  for(const [lang,w] of [["zh",1440],["en",1000],["zh",390]]){
    await p.setViewportSize({width:w,height:900});await click("[data-lang="+lang+"]");
    for(const k of ["rnaseq","genefamily","evolution","evidence","pan","panfamily","home"]){
      await nav(k);await shot(k+"-"+lang+w);
    }
  }
  await p.setViewportSize({width:1570,height:1060});
  if(!process.env.PHYTOFLOW_SKIP_JOBS){
    for(const [k,button,name] of [["rnaseq","#btn-run-job","WT_45d"],["genefamily","#btn-run-gf","TCP_Family"]]){
      await nav(k);
      if(k==="genefamily"){
        await p.waitForSelector("#gf-linked-rna option:nth-child(2)",{state:"attached"});
        const values=await p.locator("#gf-linked-rna option").evaluateAll(nodes=>nodes.filter(o=>o.textContent.includes("WT_45d")).map(o=>o.value));
        assert.equal(values.length,1);
        await p.selectOption("#gf-linked-rna",values[0]);
      }
      await click(button);
      await p.waitForSelector(".job-item.active .status-pill.completed,.job-item.active .status-pill.failed",{timeout:180000});
      assert.match(await read("#detail-title"),new RegExp(name));
      assert(await p.isVisible(".job-item.active .status-pill.completed"),await read(".job-item.active"));
      if(k==="genefamily"){
        assert.match(await read("#detail-kpis"),/2 \/ 2/);
        assert.match(await read("#detail-kpis"),/17 \/ 24/);
      }else if(k==="rnaseq"){
        assert.match(await read("#detail-steps"),/2295.*2175.*FDR < 0\.05.*87|2295.*2175.*87.*FDR < 0\.05/);
        assert(!/Enriched terms: 2175/.test(await read("#detail-steps")));
      }
      await shot("job-"+k);
      if(k==="rnaseq"){
        await click("#tab-btn-table");
        await p.waitForSelector("#explorer-thead th:has-text('Δ mean')");
        const [response]=await Promise.all([p.waitForResponse(r=>r.url().includes("/deg-preview?")&&r.url().includes("only_sig=true")),p.check("#tbl-only-sig")]);
        assert.equal((await response.json()).total,2955+4369);
        await p.waitForSelector("#explorer-tbody .lfc-tag.up,#explorer-tbody .lfc-tag.down");
        await shot("WT-significant");
      }
    }
  }
  assert.deepEqual(errors,[]);assert.deepEqual(external,[]);assert.deepEqual(failed,[]);
  console.log("PASS real study UI, offline interpretation and exports, no external requests");
}
(async()=>{
  const browser=await chromium.launch({channel:process.env.PHYTOFLOW_BROWSER||undefined});
  try{
    const p=await browser.newPage({viewport:{width:1570,height:1060},deviceScaleFactor:1});
    p.setDefaultTimeout(42000);
    try{await run(p);}catch(e){
      if(out)await p.screenshot({path:path.join(out,"study-error.png")});
      console.error((await p.locator(".view.active").innerText()).slice(0,450));
      throw e;
    }
  }finally{await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
