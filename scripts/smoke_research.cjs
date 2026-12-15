// Run against a disposable PhytoFlow --web session only, via smoke_desktop.py --research.
const assert=require("node:assert/strict");
const { chromium } = require("playwright");
const fs=require("node:fs/promises");
const path=require("node:path");
const port=Number(process.argv[2]);
assert(port>0&&port<65536);
const output=process.env.PHYTOFLOW_RESEARCH_PREVIEWS;
async function test(p){
  const errors=[], base="http://127.0.0.1:"+port;
  p.on("pageerror",err=>errors.push(err.message));
  const click=s=>p.locator(s).first().click();
  const read=s=>p.locator(s).first().innerText();
  const ready=async()=>{
    await p.waitForSelector("#rs-output .rs-kpi,#rs-status.rs-error");
    if(await p.locator("#rs-status.rs-error").count())throw Error(await read("#rs-status"));
    await p.waitForFunction(()=>!document.querySelector("#rs-run").disabled);
  };
  const demo=async kind=>{
    const route=({assembly:"research",network:"rnaseq",rna:"rnaseq",family:"genefamily"})[kind]||kind;
    await click(".nav-btn[data-view="+route+"]");
    if(["rna","family","network"].includes(kind))await click('[data-study="'+kind+'"]');
    if(kind==="network")await click("[data-network=filter]");
    assert.equal(await p.locator(".nav-btn.active").getAttribute("data-view"),route);
    await ready();
  };
  await p.goto(base,{waitUntil:"networkidle"});
  await p.waitForSelector("#view-home.active");
  await click("[data-view=rnaseq]");
  await p.fill("#inp-job-name","Keep this draft");
  await click('[data-study="rna"]');await ready();
  assert.match(await read(".rs-kpi"),/216/);
  await click('[data-mode="heat"]');
  await p.fill("#rs-effect","1.25");
  assert.equal(await p.locator("#rs-zip").count(),0);
  await click("#rs-run");await ready();
  await click("#pf-back");
  assert.equal(await p.inputValue("#inp-job-name"),"Keep this draft");
  await demo("rna");
  assert.equal(await p.inputValue("#rs-effect"),"1.25");
  await demo("assembly");
  await p.waitForFunction(()=>document.getElementById("rs-snapshot").textContent.includes("CPU"));
  await click("#rs-host summary");await p.fill("#rs-disk","99999999");
  await p.waitForSelector("#rs-advice.rs-error");await click("#rs-host summary");
  const download=async(id,k)=>{
    const [evt]=await Promise.all([p.waitForEvent("download"),click("#rs-"+id)]);
    assert.equal(await evt.failure(),null);
    const data=await fs.readFile(await evt.path());
    if(id==="svg")assert.match(data.toString(),/^<svg .*<\/svg>$/s);
    else assert.equal(data.subarray(0,2).toString(),"PK");
    if(output)await evt.saveAs(path.join(output,k+(id==="svg"?".svg":".zip")));
  };
  for(const kind of ["assembly","family","pan","panfamily","network","rna"]){
    await demo(kind);
    if(kind==="pan"){
      await click("[data-mode=pav]");await click('[data-filter="uncertain"]');
      assert.equal(await p.locator(".rs-chart svg").getByText("?",{exact:true}).count(),1);
      for(const m of ["set","curve",""])await click('[data-mode="'+m+'"]');
    }
    if(kind==="panfamily"){
      await p.selectOption("#rs-focus","0");
      assert.equal(await p.locator(".rs-chart text").filter({hasText:/OG00010/}).count(),1);
      await click("[data-mode=pav]");
    }
    if(output)await p.screenshot({path:path.join(output,kind+".png"),fullPage:true});
    await download("svg",kind);await download("zip",kind);await ready();
  }
  // Always verify the portable WGCNA kit in the frozen application, even without R.
  await click("#rs-wgcna");await p.waitForSelector("#wc-expression");
  assert(!await p.isVisible("#rs-output"));
  assert((await p.inputValue("#wc-expression")).includes("Gene1"));
  p.once("dialog",d=>d.accept());await click("#wc-clear");
  const samples=Array.from({length:24},(_,i)=>"S"+i);
  const table=[["gene_id",...samples],...Array.from({length:120},(_,g)=>["G"+g,
    ...samples.map((_,i)=>Math.round(100+56*Math.sin(i*.76+1.57*Math.floor(g/30))+5*Math.sin(g*i+.1)))])];
  const design=[["sample","condition","hours"],...samples.map((s,i)=>[s,"C"+Math.floor(i/8),i])];
  for(const [id,rows] of [["expression",table],["traits",design]]){
    await p.fill("#wc-"+id,rows.map(r=>r.join("\t")).join("\n"));
  }
  await p.fill('[data-w="power"]',"6");
  await p.fill('[data-w="max_genes"]',"100");
  await click(".wc-advanced summary");
  await p.fill('[data-w="min_size"]',"10");
  await p.fill('[data-w="weight"]',"0");
  await p.fill('[data-w="edge_limit"]',"175");
  const [kit]=await Promise.all([p.waitForEvent("download"),click("#wc-kit")]);
  assert.equal((await fs.readFile(await kit.path())).subarray(0,2).toString(),"PK");
  if(process.env.PHYTOFLOW_FROZEN_R){
    await p.selectOption('[data-w="engine"]',process.env.PHYTOFLOW_FROZEN_R);
    const proceed=d=>/规划估算|planning estimates/.test(d.message())?d.accept():d.dismiss();
    p.on("dialog",proceed);
    await click("#wc-run");
    await p.waitForSelector("#wc-use,#wc-track .rs-error",{timeout:180000});
    p.off("dialog",proceed);
    assert(await p.isVisible(".cp-plan"));
    if(await p.locator("#wc-track .rs-error").count())throw Error(await read("#wc-track"));
    assert.match(await read("#wc-results .rs-kpi"),/175/);
    await click("#wc-use");await ready();
    assert.match(await read("#rs-output .rs-kpi"),/175/);
    await click("[data-network=fit]");
    const [response]=await Promise.all([p.waitForResponse(r=>r.url().endsWith("/api/charts/render"),{timeout:40000}),click("#wc-trait")]);
    assert(response.ok(),"Module-trait chart");
    await p.waitForSelector("#bc-canvas-img:visible");await demo("network");
    p.once("dialog",d=>d.accept());await click("#rs-reset");await ready();
    await click("[data-network=fit]");
    p.once("dialog",d=>d.accept());await click("#wc-clear");
    console.log("R WGCNA fit, TOM transfer and BioChart render passed");
  }
  await click("#wc-panel summary");
  await demo("rna");
  console.log("RNA draft transfer and portable WGCNA export passed");
  for(const lang of ["en","zh"]){
    await click("[data-lang="+lang+"]");
    await click("#btn-toggle-theme");
    for(const k of ["assembly","pan","panfamily","family","rna","network"]){
      await demo(k);
      for(const width of [1366,1024,900,768,390]){
        await p.setViewportSize({width,height:740});
        assert(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),lang+" "+k+" "+width);
      }
      await p.setViewportSize({width:1300,height:920});
    }
  }
  await p.fill("#rs-groups","7,8");await click("#rs-run");await ready();
  assert(await p.isVisible(".rs-caution"));
  await demo("family");
  await p.evaluate(()=>{
    const dt=new DataTransfer();
    dt.setData("text/plain","species,gene_id,length_aa\nPlantA,001,110\nPlantB,001,115");
    document.querySelector("#rs-primary").dispatchEvent(new ClipboardEvent("paste",{clipboardData:dt,cancelable:true}));
  });
  assert.equal(await p.inputValue("#rs-exclude"),"");
  assert.match(await p.inputValue("#rs-primary"),/PlantB/);
  await click("#rs-run");await ready();
  await demo("assembly");
  const upload=async(which,list)=>{
    await p.setInputFiles("[data-import="+which+"]",list.map(([name,src])=>({name,mimeType:"text/plain",buffer:Buffer.from(src)})));
    await p.waitForFunction(()=>!document.querySelector("#rs-run").disabled);
  };
  const saved=await p.evaluate(()=>Object.fromEntries([...document.querySelectorAll("[data-field]")].map(el=>[el.dataset.field,el.value])));
  const restore={primary:saved.primary,secondary:saved.secondary,exclude:"",subset:"",control:"",source:"reference",
    soft:0.95,weight:0.1,hub:0.8,groups:"",module:"",alpha:0.05,effect:1,analysis:"assembly",synthetic:true};
  await upload("restore",[["inputs.json",JSON.stringify(restore)]]);
  assert.equal(await p.inputValue("#rs-primary"),saved.primary);
  await click("#rs-run");await ready();
  await upload("sequence",[["First.fa",">chr1\n"+"AGCTN".repeat(240000)+"\n>chr2\nAGCT\n"],["Second.fa.fai","chrA\t125\t1\t10\t11\n"]]);
  assert.equal(await p.inputValue("#rs-secondary"),"");
  assert.match(await p.inputValue("#rs-primary"),/1200000\t480000\t960000\t240000/);
  await click("#rs-run");await ready();
  await click(".rs-data summary");
  assert.match(await read(".rs-data"),/1200004/);
  await demo("pan");
  await upload("restore",[["inputs.json",JSON.stringify(restore)]]);
  await p.waitForSelector("#rs-status.rs-error");
  await upload("primary",[["Orthogroups.GeneCount.tsv","OG\tA\tB\tO\tTotal\nx\t0\t1\t3\t4\ny\t0\t1\t3\t6\n"]]);
  await p.fill("#rs-exclude","O");
  await click("#rs-run");await p.waitForSelector("#rs-status.rs-error");
  assert.equal(await p.locator("#rs-zip").count(),0);
  await p.fill("#rs-primary","OG\tA\tB\tO\tTotal\nx\t0\t1\t3\t4\ny\t0\t1\t3\t4");
  await p.fill("#rs-subset","x");await click("#rs-run");await ready();
  await p.keyboard.press("Alt+ArrowLeft");await ready();
  assert.match(await p.inputValue("#rs-primary"),/1200000/);
  await click("[data-view=genefamily]");await click("[data-study=family]");await ready();
  p.once("dialog",dialog=>dialog.accept());await click("#rs-reset");await ready();
  await click(".rs-batch summary");
  const plan="A\tA.fa\tA.gff\nB\tB.fa\tB.gff\nC\tC.fa\tC.gff";
  await p.fill("#rs-hmm","study.hmm");await p.fill("#rs-plan",plan);
  const reply=(route,obj)=>route.fulfill({status:200,contentType:"application/json",body:JSON.stringify(obj)});
  const requests=[];
  await p.route("**/api/research/resources",route=>reply(route,{hmmsearch:false}));
  await click("#rs-queue");await p.waitForFunction(()=>document.querySelector("#rs-queue-info").textContent.includes("hmmsearch"));
  await p.unroute("**/api/research/resources");
  await p.route("**/api/research/resources",route=>reply(route,{hmmsearch:true}));
  await p.route("**/api/jobs",route=>{
    if(route.request().method()!=="POST")return route.continue();
    requests.push(route.request().postDataJSON());
    return reply(route,{job_id:"demo_"+requests.length,status:requests.length===1?"completed":"failed"});
  });
  p.once("dialog",dialog=>dialog.accept());await click("#rs-queue");
  await p.waitForFunction(()=>document.querySelector("#rs-queue-info").textContent.includes("failed"));
  assert.deepEqual(requests.map(r=>r.genome_fasta),["A.fa","B.fa"]);
  assert(requests.every(r=>r.hmm_profile==="study.hmm"&&r.input_type==="fastq"&&r.execution_mode==="local"&&!r.linked_rnaseq_job_id));
  await p.unroute("**/api/jobs");await p.unroute("**/api/research/resources");
  // Two independent, built-in demo jobs verify the real table and cross-species path.
  const ids=await p.evaluate(async()=>{
    const ids=[];
    for(const sp of ["a","b"]){
      const j=await api("/api/jobs",{method:"POST",body:JSON.stringify({plugin_id:"plant-gene-family",input_type:"demo",job_name:"Synthetic_"+sp})});
      let res=j;
      for(let i=0;i<160&&["running","queued"].includes(res.status);i++){
        await new Promise(r=>setTimeout(r,550));res=await api("/api/jobs/"+j.job_id);
      }
      if(res.status!=="completed")throw Error(res.status+" "+res.error);
      ids.push(j.job_id);
    }
    return ids;
  });
  await p.fill("#rs-pairs","SpA\t"+ids[0]+"\nSpB\t"+ids[1]);
  await click("#rs-merge");
  await p.waitForFunction(()=>document.getElementById("rs-primary").value.includes("SpB\t")&&!document.getElementById("rs-primary").value.includes("SpC\t"));
  await click("#rs-run");await ready();
  assert.match(await read(".rs-kpi"),/48/);
  assert.deepEqual(errors,[]);
  console.log("Passed 6 analyses, 12 downloads, 60 layouts in both languages, back/drafts, missing-tool and simulated queue failure, 2 actual synthetic family jobs, large-line FASTA + FAI and stale output checks.");
}
(async()=>{
  const browser=await chromium.launch({channel:process.env.PHYTOFLOW_BROWSER||undefined});
  try{
    const page=await browser.newPage({viewport:{width:1370,height:940}});
    page.setDefaultTimeout(16000);
    await test(page);
  }finally{await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1});
