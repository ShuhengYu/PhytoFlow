/* UI checks for user-controlled, script-free exports. Uses labelled regression fixtures only. */
const assert=require("node:assert/strict"),fs=require("node:fs/promises"),path=require("node:path");
const {chromium}=require("playwright");
const url="http://127.0.0.1:"+process.argv[2],dest=process.env.PHYTOFLOW_PREVIEWS;
const shot=(p,name)=>dest?p.screenshot({path:path.join(dest,"book-"+name+".png")}):null;
async function run(browser,p){
 const errors=[],outside=[];
 p.on("pageerror",e=>{errors.push(e.message);console.error(e.message);});
 p.on("response",r=>{if(r.status()>=400)console.error("HTTP",r.status(),new URL(r.url()).pathname);});
 p.on("request",r=>{if(/^https?:/.test(r.url())&&!r.url().startsWith(url+"/"))outside.push(r.url().split("?")[0]);});
 const click=s=>p.locator(s).first().click();
 const read=s=>p.locator(s).first().innerText();
 const waitCount=n=>p.waitForFunction(n=>document.querySelector("#pf-basket b").innerText===String(n),n);
 const dl=async(id,file)=>{
   const [d]=await Promise.all([p.waitForEvent("download",{timeout:60000}),click(id)]);
   if(dest&&file)await d.saveAs(path.join(dest,file));
   return {name:d.suggestedFilename(),buffer:await fs.readFile(await d.path())};
 };
 const render=async(selector,expected)=>{
   await click(selector);await waitCount(expected);
 };
 await require("./ui_fixtures.cjs").legacy(p);
 await p.goto(url,{waitUntil:"networkidle"});
 const {example}=require("./ui_fixtures.cjs");
 await p.evaluate(async inputs=>{
   for(const [k,mode] of [["pan",{pav:true}],["pan",{chart:"curve"}],["panfamily",{focus:0}]]){
     const res=await api("/api/research/"+k,{method:"POST",body:JSON.stringify({...inputs[k],analysis:k,synthetic:true})});
     const ok=await Story.add({source:"QA",name:"Legacy test "+(mode.chart||k),method:"Replay-only fixture",
       caption:"Archived regression input",full:k==="panfamily",demo:true,svg:ResearchPlots(k,res.plot,mode)});
     if(!ok)throw Error("Cannot add fixture to book");
   }
 },{pan:example("pan"),panfamily:example("panfamily")});
 await click("#pf-basket");await waitCount(3);
 await click("#book-up");await click("#book-up");await click("#book-preview");
 await p.waitForSelector("#book-columns");await shot(p,"demo");
 await click("#book-edit");
 await p.fill("#book-title","Example <α> & 01");
 await p.fill("#book-caption","One visual note & a second line.\nA scientific caveat.");
 await click("#book-down");assert.match(await p.inputValue("#book-caption"),/scientific/);
 await click("#book-preview");await p.selectOption("#book-columns","3");
 await click("#book-brief");await p.waitForSelector("#br-paper img");
 await p.fill("#br-heading","A <title> and β · 双语验证");
 await p.fill("#br-scope","Materials & methods · no remote call.");
 await p.fill("#br-note-0","Follow panel A");
 await p.fill("#br-note-1","Follow panel B");
 await p.fill("#br-result","合成演示 · No causal claims.");
 await p.selectOption("#br-palette","iris");
 await p.waitForFunction(()=>document.querySelectorAll("#br-paper img").length===4);
 const brief=await dl("#br-svg","trial-Brief.svg");
 assert(brief.buffer.toString().includes("Follow panel A")&&brief.buffer.toString().includes("A &lt;title&gt;"));
 await shot(p,"brief");
 await p.selectOption("#br-layout","portrait");
 const png=await dl("#br-png","trial-brief.png");
 assert.equal(png.buffer.readUInt32BE(16),2480);assert.equal(png.buffer.readUInt32BE(20),3508);
 await click("#br-apply");await click("#book-up");
 await click("#book-brief");assert.equal(await p.inputValue("#br-note-1"),"Follow panel A");
 await click("#br-apply");await click("#book-down");
 await click("#book-play");await p.keyboard.press("ArrowRight");await shot(p,"slides");
 assert.match(await read(".bk-stage"),/scientific/);
 await p.keyboard.press("Escape");await p.waitForSelector("#bk-slides",{state:"detached"});
 // Preview is available without a video encoder. Short slide text should
 // follow the figure across page changes, ZIP, reload and draft operations.
 const short="Short takeaway · 样本 <30> & α";
 await click("#book-film");await p.waitForSelector("#bk-jump button");
 assert.equal(await p.locator("#bk-jump button").count(),3);
 await p.locator("#bk-jump button").nth(1).click();
 await p.fill("#bk-talk","网络".repeat(150));
 await p.waitForSelector("#bk-jump button.bk-clipped");
 await p.keyboard.press("ArrowLeft");
 assert.equal(await p.locator("#bk-jump button[aria-pressed=true]").innerText(),"B");
 await p.fill("#bk-talk",short);
 await p.waitForSelector("#bk-jump button:nth-child(2):not(.bk-clipped)");
 await p.waitForFunction(()=>document.querySelector("#bk-frame").getAttribute("aria-label")?.includes("Short takeaway"));
 await shot(p,"rehearse");
 await p.setViewportSize({width:390,height:805});
 assert(await p.locator("#bk-movie").evaluate(d=>d.scrollWidth<=d.clientWidth+1));
 await p.setViewportSize({width:1360,height:912});
 await click("#bk-back");await click("#bk-forward");
 assert.equal(await p.inputValue("#bk-talk"),short);
 await p.keyboard.press("Escape");await p.waitForSelector("#bk-movie",{state:"detached"});
 await click("#book-play");await p.keyboard.press("ArrowRight");
 assert.match(await read(".bk-stage"),/Short takeaway/);
 await p.keyboard.press("Escape");await p.waitForSelector("#bk-slides",{state:"detached"});
 console.log("PASS slide text, pre-recording truncation warning, mobile rehearsal, navigation");
 if(process.env.PHYTOFLOW_TEST_VIDEO){
   await click("#book-film");
   await p.selectOption("#bk-speed","4");
   const video=await dl("#bk-record","trial.webm");
   console.log("video",video.name,video.buffer.length);
   assert(video.buffer.length>30000);
   const movie=await browser.newPage({viewport:{width:960,height:540}});
   await movie.setContent('<body style="margin:0"><video style="width:100%" muted></video><input type="file" hidden></body>');
   await movie.setInputFiles("input",{...video,mimeType:video.name.endsWith("mp4")?"video/mp4":"video/webm"});
   await movie.evaluate(()=>document.querySelector("video").src=URL.createObjectURL(document.querySelector("input").files[0]));
   await movie.waitForFunction(()=>document.querySelector("video").readyState>1);
   const meta=await movie.locator("video").evaluate(v=>[v.videoWidth,v.videoHeight,v.duration]);
   assert.deepEqual(meta.slice(0,2),[1920,1080]);
   assert(meta[2]>11&&meta[2]<16,JSON.stringify(meta));
   for(const s of [1.5,10,6]){
     await movie.locator("video").evaluate((v,t)=>{v.currentTime=t;},s);
     await movie.waitForFunction(t=>{const v=document.querySelector("video");return !v.seeking&&v.readyState>1&&Math.abs(v.currentTime-t)<.5;},s,{timeout:10000});
     await shot(movie,"video-"+s);
   }
   console.log("decode/seek PASS",meta);await movie.close();
   await p.keyboard.press("Escape");
 }
 await require("./ui_fixtures.cjs").fixture(p,"assembly");await p.waitForSelector("#rs-output svg");
 await render("#rs-add",4);
 // A warning-free demo never entered the warning lookup used by Add to report.
 // Exercise a localized warning and a future code using the same demo SVG.
 await p.route("**/api/evolution/reference",async route=>{
   const response=await require("./ui_fixtures.cjs").history(route,"evolution"),json=await response.json();
   json.summary.warnings.push("ks_sampled","new_warning_for_test");
   await route.fulfill({response,json});
 },{times:1});
 await click("[data-view=evolution]");await p.waitForSelector("#ex-picture svg",{timeout:50000});
 await render("#ex-story",5);
 await click("[data-view=evidence]");await p.waitForSelector("#ev-results:visible");
 const evidence=await dl('[data-export="svg"]',"evidence-raw.svg");assert.match(evidence.buffer.toString(),/<svg/);
 await render('[data-export="story"]',6);
 await click("[data-view=home]");await click('[data-go="network"]');await click("#wc-example");
 await render("#wf-add",7);
 await click("[data-view=home]");await click('[data-go="chart:genome_circos"]');
 await click("#bc-preview-demo");
 await p.waitForSelector("#bc-dl-svg[href]",{timeout:50000});await render("#bc-add-story",8);
 await click("#pf-basket");await p.waitForSelector("#book-name");
 await shot(p,"mixed");await click("#book-preview");await p.selectOption("#book-columns","2");
 await shot(p,"panel");
 const result=await dl("#book-zip","trial-FigureBook.zip");assert.equal(result.buffer.subarray(0,2).toString(),"PK");
 const plate=await dl("#book-svg","trial-Figure.svg");
 const source=plate.buffer.toString();assert.match(source,/viewBox/);assert(!/NaN|undefined|<script|<foreignObject/i.test(source));
 const ids=Array.from(source.matchAll(/ id="([^"]+)"/g),m=>m[1]);assert.equal(ids.length,new Set(ids).size);
 for(const fmt of ["html","slides"]){
   const page=await dl("#book-"+fmt,"trial-"+fmt+".html"),data=page.buffer.toString();
   assert(!/<script|XMLHttpRequest|file_token|X-PhytoFlow-Token/i.test(data));assert.match(data,/Example &lt;α&gt; &amp; 01/);
   const check=await browser.newPage({viewport:{width:1360,height:900}});
   await check.setContent(data,{waitUntil:"load"});await check.evaluate(()=>Promise.all([...document.images].map(img=>img.decode())));
   assert.equal(await check.locator("section img").count(),8);
   const bcaption=await check.locator("#B p").innerText();
   if(fmt==="slides")assert.equal(bcaption,short);
   else{assert.match(bcaption,/scientific/);assert(!bcaption.includes(short));}
   if(dest&&fmt==="html")await check.pdf({path:path.join(dest,"trial-demo.pdf"),preferCSSPageSize:true,printBackground:true});
   if(fmt==="slides"){await check.click('header a');await check.waitForFunction(()=>location.hash==="#A");}
   await shot(check,fmt);await check.close();
 }
 p.once("dialog",d=>d.accept());await click("#book-new");await waitCount(0);
 await click("[data-view=home]");
 await p.setInputFiles("#ws-files",{...result,mimeType:"application/zip"});
 await click("[data-intake=story]");await waitCount(8);await p.waitForSelector("#book-title");
 assert.equal(await p.inputValue("#book-title"),"Example <α> & 01");
 await click('[data-index="4"]');
 const method=await read("#book-talk + p");
 assert.match(method,/Ks is sampled by whole blocks|Ks 仅取预先抽中的整区块/);
 assert.match(method,/new_warning_for_test/);
 await click('[data-index="1"]');assert.match(await p.inputValue("#book-caption"),/scientific/);
 assert.equal(await p.inputValue("#book-talk"),short);
 await click("#book-brief");
 assert.equal(await p.inputValue("#br-note-1"),"Follow panel B");
 assert.equal(await p.inputValue("#br-layout"),"portrait");
 await click("[data-pick-index='7']");await p.waitForSelector("#br-note-7");
 await p.selectOption("#br-palette","leaf");await p.selectOption("#br-layout","compare");
 await p.waitForFunction(()=>document.querySelectorAll("#br-paper img").length===5);
 await shot(p,"brief-4");
 await p.setViewportSize({width:390,height:805});
 assert(await p.locator("#br").evaluate(el=>el.scrollWidth<=el.clientWidth+1),"brief fits mobile");
 await click("#br-apply");
 await p.setViewportSize({width:1360,height:912});
 for(const lang of ["en","zh"]){
   await click("[data-lang="+lang+"]");await click("#btn-toggle-theme");
   for(const width of [1360,1070,810,390]){
     await p.setViewportSize({width,height:804});
     assert(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),lang+" "+width);
   }
   await p.setViewportSize({width:1360,height:912});
 }
 await click("#book-store");
 await p.waitForFunction(()=>document.querySelector("#book-saved")?.textContent.includes("1"));
 await p.fill("#book-title","Report <α> & 02");
 await p.keyboard.press("Control+s");
 await p.waitForFunction(()=>document.querySelector("#book-saved")?.textContent.includes("2"));
 await p.reload({waitUntil:"networkidle"});
 await click("#pf-basket");await click("#book-drafts");
 await p.waitForSelector("[data-bk-open]");await shot(p,"drafts");
 await p.setViewportSize({width:390,height:805});
 assert(await p.locator("#bk-shelf").evaluate(d=>d.scrollWidth<=d.clientWidth+1));
 await click("[data-bk-open]");await waitCount(8);
 assert.equal(await p.inputValue("#book-title"),"Report <α> & 02");
 await click('[data-index="1"]');assert.equal(await p.inputValue("#book-talk"),short);
 await p.setViewportSize({width:1360,height:912});
 await click("#book-drafts");await click("#book-copy");
 await p.waitForFunction(()=>document.querySelector("#book-saved")?.textContent.includes("1"));
 await click("#book-drafts");
 await p.waitForFunction(()=>document.querySelectorAll("[data-bk-open]").length===2);
 for(const n of [1,0]){
   p.once("dialog",d=>d.accept());await click("[data-bk-remove]");
   await p.waitForFunction(n=>document.querySelectorAll("[data-bk-open]").length===n,n);
 }
 await p.keyboard.press("Escape");await waitCount(8);
 console.log("PASS draft save, keyboard update, reload, copy and remove without losing current panels");
 assert.deepEqual(errors,[]);assert.deepEqual(outside,[]);
 console.log("PASS 8 panels from research, evolution, evidence, WGCNA and BioChart. Vector, report, slides, offline images, reorder and ZIP replay.");
}
(async()=>{
  const b=await chromium.launch({channel:process.env.PHYTOFLOW_BROWSER||undefined});
  const p=await b.newPage({viewport:{width:1370,height:927}});
  try{p.setDefaultTimeout(18000);await run(b,p);}
  catch(e){await shot(p,"error");console.error(await p.locator("#toast").innerText());throw e;}
  finally{await b.close();}
})().catch(e=>{console.error(e);process.exitCode=1});
