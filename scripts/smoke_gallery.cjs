// Drive the actual desktop UI and validate every export. No intercepted endpoints.
const {chromium}=require("playwright");
const assert=require("node:assert/strict");
const {execFileSync}=require("node:child_process");
const {createHash}=require("node:crypto");
const path=require("node:path"),fs=require("node:fs/promises");
const sha=b=>createHash("sha256").update(b).digest("hex");
const file=(name,buffer)=>({name,mimeType:"application/octet-stream",buffer:Buffer.from(buffer)});
const probes=JSON.parse(execFileSync(process.env.PHYTOFLOW_PYTHON||"python",[
  "-B",path.join(__dirname,"..","tests","gallery_inputs.py")
],{encoding:"utf8"}));

async function exercise(p,port,folder,ids){
  const errors=[],remote=[],records=[];
  p.on("pageerror",e=>errors.push(e.message));
  p.on("request",r=>{
    if(/^https?:/.test(r.url())&&new URL(r.url()).hostname!=="127.0.0.1")remote.push(new URL(r.url()).hostname);
  });
  const click=sel=>p.locator(sel).first().click();
  const get=async sel=>{
    const href=await p.getAttribute(sel,"href");
    assert(href,sel);
    const r=await p.request.get(new URL(href,p.url()).href);
    assert(r.ok(),sel+" "+r.status());
    return r.body();
  };
  const render=async fn=>{
    const [r]=await Promise.all([p.waitForResponse(r=>r.url().endsWith("/api/charts/render")),fn()]);
    if(!r.ok())throw Error("Render "+(await r.text()).slice(0,300));
    const result=await r.json();
    await p.waitForFunction(id=>document.getElementById("bc-dl-zip").getAttribute("href")?.includes(id),result.render_id);
    await p.locator("#bc-canvas-img").evaluate(img=>img.decode());
    const box=await p.locator("#bc-canvas-img").boundingBox();
    assert(box&&box.width>50&&box.height>30,result.chart_id+" blank preview");
    assert(!result.missing_glyphs?.length,"Missing glyphs "+result.chart_id);
    return result;
  };
  const shot=async name=>{
    if(!folder)return;
    await fs.mkdir(folder,{recursive:true});
    await p.screenshot({path:path.join(folder,name+".png")});
  };
  const input=async file=>p.setInputFiles("#bc-file-input",file);
  const setup=async()=>{
    await p.goto("http://127.0.0.1:"+port+"/",{waitUntil:"networkidle"});
    await click('[data-view="studio"]');
    await click("#studio-tab-gallery");
    await click("#bc-chart-library");
    await p.waitForSelector(".bc-card[data-chart-id]");
  };
  await setup();
  await shot("gallery");
  const all=new Map();
  for(const [index,size] of [16,9,7,7,12,9].entries()){
    const group="0"+(index+1);
    await click('[data-bc-cat="'+group+'"]');
    const listed=await p.locator(".bc-card").evaluateAll(nodes=>nodes.map(n=>n.dataset.chartId));
    assert.equal(listed.length,size,"Category "+group);
    for(const id of listed){assert(!all.has(id));all.set(id,group)}
  }
  assert.deepEqual([...all.keys()].sort(),Object.keys(probes).sort());
  await click('[data-bc-cat="all"]');
  assert.equal(await p.locator("#bc-cards-grid [download], #bc-cards-grid [data-case-id]").count(),0);
  for(const chart of ids.length?ids:all.keys()){
    assert(all.has(chart),chart);
    const rec={chart,category:all.get(chart)};
    records.push(rec);
    const start=Date.now();
    try{
      await click('[data-chart-id="'+chart+'"]');
      await p.waitForSelector("#bc-preview-demo");
      assert(await p.isVisible("#bc-in-upload"));
      assert.equal(await p.getAttribute("#bc-dl-zip","href"),null);
      assert.equal(await p.innerText("#bc-data-dims"),"0 × 0");
      rec.name=await p.innerText("#bc-wb-title");
      if(chart==="pca_score")await shot("input");
      const table=await get("#bc-btn-template");
      assert(table.length>15&&table.includes(9),chart+" TSV");
      rec.template=sha(table);
      const template=await render(()=>input(file(chart+"_template.tsv",table)));
      rec.templateRendered=template.input_sha256;
      const [bad]=await Promise.all([
        p.waitForResponse(r=>r.url().endsWith("/api/charts/parse")),
        input(file("incomplete.xlsx","broken workbook"))
      ]);
      assert.equal(bad.status(),400,chart+" invalid workbook");
      assert((await bad.json()).detail);
      rec.rejected=bad.status();
      assert.equal(await p.getAttribute("#bc-dl-zip","href"),null);
      assert(!await p.isVisible("#bc-canvas-img"));
      await click('[data-bc-in="paste"]');
      await p.fill("#bc-paste-area",probes[chart]);
      const fresh=await render(()=>click("#bc-btn-parse-paste"));
      assert.equal(fresh.chart_id,chart);
      assert.notEqual(fresh.input_sha256,rec.templateRendered);
      rec.independent=fresh.input_sha256;
      rec.preset=fresh.layout.preset;
      rec.mm=[fresh.layout.width_mm,fresh.layout.height_mm];
      rec.plot=fresh.plot_data_sha256||null;
      if(chart==="pca_score"){
        const title="Trial 017";
        await p.fill("#bc-opt-title",title);
        await click('[data-bc-in="demo"]');
        await render(()=>click("#bc-btn-load-demo"));
        const restored=await render(()=>click("#bc-draft-back"));
        assert.equal(restored.input_sha256,rec.independent);
        assert.equal(await p.inputValue("#bc-opt-title"),title);
        assert.equal(await p.inputValue("#bc-paste-area"),probes[chart]);
        rec.draftRestored=true;
      }
      assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),true,"Layout");
      const results={};
      for(const fmt of ["svg","png","pdf","zip",...(fresh.files.table?["table"]:[])]){
        const payload=await get("#bc-dl-"+fmt);
        if(fmt==="svg"){
          assert(payload.includes("<svg")&&payload.includes("</svg>"));
          assert(!payload.includes("<script"));
        }else if(fmt==="png"){
          assert.equal(payload.readUInt32BE(),0x89504e47);
          rec.pixels=[payload.readUInt32BE(16),payload.readUInt32BE(20)];
          assert(Math.min(...rec.pixels)>60);
        }else if(fmt==="pdf")assert.equal(payload.subarray(0,5).toString(),"%PDF-");
        else if(fmt==="zip")assert.equal(payload.subarray(0,2).toString(),"PK");
        else assert(payload.toString("utf8").trim().split("\n").length>=2);
        results[fmt]=payload;
        rec[fmt]=sha(payload);
      }
      if(folder&&process.env.PHYTOFLOW_CAPTURE_CHARTS==="1"){
        // Only the synthetic reference render. Never include a project, source file or path.
        assert.match(chart,/^[a-z0-9_]+$/);
        const out=path.join(folder,"exports");
        await fs.mkdir(out,{recursive:true});
        const snapshot={};
        for(const fmt of ["svg","png","pdf","table"]){
          if(results[fmt])snapshot[fmt]=results[fmt].toString("base64");
        }
        await fs.writeFile(path.join(out,chart+".json"),JSON.stringify(snapshot),{flag:"wx"});
      }
      if(folder&&process.env.PHYTOFLOW_VALIDATE_EXPORTS){
        const out=path.join(folder,"charts",chart);
        await fs.mkdir(out,{recursive:true});
        for(const [fmt,payload] of Object.entries(results))await fs.writeFile(path.join(out,"figure."+fmt),payload);
      }
      if(["pca_score","field_layout","annotated_tree","volcano_plot"].includes(chart))await shot(chart);
      await click("#bc-btn-back");
      const reopened=await render(()=>p.setInputFiles("#bc-zip-input",file(chart+".zip",results.zip)));
      assert.equal(reopened.chart_id,chart);
      assert.equal(reopened.input_sha256,rec.independent);
      assert.equal(reopened.plot_data_sha256||null,rec.plot);
      assert.equal(reopened.layout.preset,rec.preset);
      assert.equal(sha(await get("#bc-dl-png")),rec.png,"Raster differs after ZIP reopen");
      rec.reopened=true;
      await click("#bc-btn-back");
      rec.status="pass";
    }catch(e){
      rec.status="fail";
      rec.error=e.message.slice(0,350);
      console.log("FAIL",chart,rec.error);
      await shot("fail-"+chart);
      await setup();
    }
    rec.ms=Date.now()-start;
    console.log(records.length,chart,rec.status,rec.ms);
    if(folder)await fs.writeFile(path.join(folder,"gallery.json"),JSON.stringify(records,null,2));
  }
  assert.deepEqual(remote,[]);
  assert.deepEqual(errors,[]);
  assert.deepEqual(records.filter(r=>r.status!=="pass").map(r=>r.chart),[]);
  console.log("PASS",records.length,"chart types, template, independent input, invalid file, exports and ZIP replay");
}

(async()=>{
  const port=Number(process.argv[2]);
  assert(Number.isInteger(port)&&port>0&&port<65536);
  const browser=await chromium.launch({channel:process.env.PHYTOFLOW_BROWSER||undefined});
  try{
    const page=await browser.newPage({viewport:{width:1440,height:900},locale:"zh-CN"});
    page.setDefaultTimeout(35000);
    await exercise(page,port,process.argv[3],process.argv.slice(4));
  }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
