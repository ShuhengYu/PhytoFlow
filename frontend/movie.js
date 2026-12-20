/* Record the app's own figure canvas only. No camera, microphone, screen capture
   or service. Keep points fixed and cross-fade only between complete figures. */
window.StoryMovie=(()=>{
  "use strict";
  const L=(a,b)=>state.lang==="zh"?a:b;
  function support(){
    if(!window.MediaRecorder||typeof MediaRecorder.isTypeSupported!=="function"||!HTMLCanvasElement.prototype.captureStream)return "";
    return ["video/webm;codecs=vp9","video/webm;codecs=vp8","video/mp4;codecs=avc1.42E028","video/mp4","video/webm"]
      .find(t=>MediaRecorder.isTypeSupported(t))||"";
  }
  const font=' "Segoe UI", "PingFang SC", "Microsoft YaHei", Arial, sans-serif';
  // Avoid separating a closing punctuation mark, an ASCII identifier or a
  // combining sequence just because the next character no longer fits.
  const graphemes=typeof Intl!=="undefined"&&Intl.Segmenter?
    new Intl.Segmenter(undefined,{granularity:"grapheme"}):null;
  const units=s=>graphemes?Array.from(graphemes.segment(s),p=>p.segment):Array.from(s);
  const words=graphemes?new Intl.Segmenter("zh",{granularity:"word"}):null;
  function tokens(ctx,value,width){
    const out=[];
    const chunks=value.match(/[^\s\u3000-\u9fff\uf900-\ufaff\uff01-\uffef]+|[\u3400-\u9fff]+|[^\s]|\s+/gu)||[];
    for(const raw of chunks.flatMap(s=>!(/^[\u3400-\u9fff]/u.test(s))?[s]:
      words?Array.from(words.segment(s),p=>p.segment):Array.from(s))){
      const list=ctx.measureText(raw).width>width?units(raw):[raw];
      for(const s of list){
        const last=out.at(-1)||"";
        if(last&&(/^[、，。！？；：）》】」』”’%….,;:!?)]/u.test(s)||/[（《【「『“‘(]$/u.test(last))
            &&ctx.measureText(last+s).width<=width)out[out.length-1]+=s;
        else out.push(s);
      }
    }
    return out;
  }
  function layout(ctx,value,width,maxLines,size,weight,balance=false){
    ctx.font=weight+" "+size+"px"+font;
    const measure=s=>ctx.measureText(s).width;
    const blocks=String(value||"").trim().split(/\r?\n/).filter(s=>s.trim()).slice(0,maxLines+1)
      .map(v=>tokens(ctx,v.trim().replace(/\s+/gu," "),width));
    function rows(cap){
      const found=[];
      for(const block of blocks){
        let line="";
        for(const tok of block){
          if(!line&&!tok.trim())continue;
          if(line&&measure(line+tok)>cap){
            found.push(line.trimEnd());line="";
            if(found.length>maxLines)return found;
          }
          if(line||tok.trim())line+=tok;
        }
        if(line.trim())found.push(line.trim());
        if(found.length>maxLines)break;
      }
      return found;
    }
    let lines=rows(width);
    const clipped=lines.length>maxLines;
    if(clipped){
      lines=lines.slice(0,maxLines);
      const pieces=units(lines.at(-1));
      while(pieces.length&&measure(pieces.join("")+"…")>width)pieces.pop();
      lines[maxLines-1]=pieces.join("").trimEnd()+"…";
    }else if(lines.length>1&&(balance||measure(lines.at(-1))<width*.31)){
      // Reduce the measure to redistribute short final lines without adding a row.
      let lo=Math.max(width/lines.length,...blocks.flat().map(measure)),hi=width;
      for(let k=0;k<9&&hi-lo>.5;k++){
        const mid=(lo+hi)/2,trial=rows(mid);
        if(trial.length>lines.length)lo=mid;
        else{lines=trial;hi=mid;}
      }
    }
    return {lines,size,weight,width,clipped};
  }
  const W=1920,H=1080, pad=64;
  function canvas(){
    const c=document.createElement("canvas");
    c.width=W;c.height=H;
    return c;
  }
  const note=v=>v.talk?.trim()||v.caption||v.method;
  const letter=k=>String.fromCharCode(65+k);
  function compose(ctx,v,title){
    const header=layout(ctx,title||L("研究报告","Research report"),500,2,26,500,true);
    let heading=layout(ctx,v.name||v.source,500,3,48,650,true);
    // Prefer a single legible headline when only one or two glyphs spill over.
    if(heading.lines.length>1){
      for(const pts of [45,42]){
        const q=layout(ctx,v.name||v.source,500,3,pts,650,true);
        if(q.lines.length<heading.lines.length||heading.clipped&&!q.clipped){heading=q;break;}
      }
    }
    const y=395+Math.max(1,heading.lines.length)*65;
    let body;
    for(const pts of [34,31,28]){
      const n=1+Math.floor((900-y)/(pts*1.46));
      body=layout(ctx,note(v),500,n,pts,450);
      if(!body.clipped)break;
    }
    const source=layout(ctx,v.source+"   /   "+v.status,500,2,24,550);
    return {header,heading,y,body,source,clipped:header.clipped||heading.clipped||body.clipped||source.clipped};
  }
  async function frame(items,k,title){
    const v=items[k],img=new Image(),sheet=canvas(),ctx=sheet.getContext("2d");
    img.src=v.url;await img.decode();
    const view=compose(ctx,v,title);
    ctx.fillStyle="#edf4f0";ctx.fillRect(0,0,W,H);ctx.fillStyle="#123f36";ctx.fillRect(0,0,628,H);
    function draw(block,y,color,gap){
      ctx.font=block.weight+" "+block.size+"px"+font;ctx.fillStyle=color;
      block.lines.forEach((s,i)=>ctx.fillText(s,pad,y+i*(gap||block.size*1.46),block.width));
    }
    ctx.font="700 27px"+font;ctx.fillStyle="#b5ecd2";ctx.fillText("PHYTOFLOW",pad,83);
    ctx.font="550 26px"+font;ctx.textAlign="right";
    ctx.fillText(String(k+1).padStart(2,"0")+"  /  "+String(items.length).padStart(2,"0"),564,83);
    ctx.textAlign="left";
    draw(view.header,151,"#c8dfd7");
    ctx.fillStyle="#c3f6ba";ctx.fillRect(pad,240,55,55);
    ctx.fillStyle="#123f36";ctx.font="700 34px"+font;ctx.textAlign="center";ctx.fillText(letter(k),pad+27.5,280);
    ctx.textAlign="left";
    ctx.fillStyle="#437866";ctx.fillRect(pad+78,267,422,2);
    draw(view.heading,372,"#fff",65);
    draw(view.body,view.y,"#e3f3ef");
    draw(view.source,980,"#c3f6ba");
    ctx.fillStyle="#fff";ctx.fillRect(665,48,1215,984);
    const scale=Math.min(1179/img.naturalWidth,948/img.naturalHeight);
    const w=Math.round(img.naturalWidth*scale),h=Math.round(img.naturalHeight*scale);
    ctx.drawImage(img,Math.round(1272.5-w/2),Math.round(540-h/2),w,h);
    return sheet;
  }
  // Chromium emits a live, unknown-length WebM stream. Add Duration to SegmentInfo
  // only for its small canonical no-index header. Do not modify MP4 or other muxers.
  async function finalize(blob,elapsed){
    if(blob.type!=="video/webm"||!Number.isFinite(elapsed)||elapsed<=0)return blob;
    const data=new Uint8Array(await blob.slice(0,256).arrayBuffer());
    const at=(i,...bytes)=>bytes.every((b,k)=>data[i+k]===b);
    if(!at(0,0x1a,0x45,0xdf,0xa3)||!(data[4]&0x80))return blob;
    const seg=5+(data[4]&0x7f);
    if(!at(seg,0x18,0x53,0x80,0x67,1,255,255,255,255,255,255,255,0x15,0x49,0xa9,0x66))return blob;
    const n=seg+16;
    if(!(data[n]&0x80)||(data[n]&0x7f)>115||!at(n+1,0x2a,0xd7,0xb1,0x83,0x0f,0x42,0x40))return blob;
    let pos=n+8;
    for(const [a,b] of [[0x4d,0x80],[0x57,0x41]]){
      if(!at(pos,a,b)||!(data[pos+2]&0x80))return blob;
      pos+=3+(data[pos+2]&0x7f);
    }
    if(pos!==n+1+(data[n]&0x7f)||!at(pos,0x16,0x54,0xae,0x6b))return blob;
    const field=new Uint8Array(11);
    field.set([0x44,0x89,0x88]);new DataView(field.buffer).setFloat64(3,elapsed,false);
    data[n]+=field.length;
    return new Blob([data.subarray(0,pos),field,blob.slice(pos)],{type:blob.type});
  }
  async function record(items,title,view,mime,seconds,requestedStop,progress){
    const ctx=view.getContext("2d"),stream=view.captureStream(25);
    let rec,raf=0,bytes=0,failure="",timer;
    const chunks=[];
    try{
      rec=new MediaRecorder(stream,{mimeType:mime,videoBitsPerSecond:5900000});
      const ended=new Promise(resolve=>{rec.onstop=resolve;});
      rec.ondataavailable=e=>{
        if(e.data.size){
          bytes+=e.data.size;
          if(bytes>78*1024**2)failure=L("视频过大，请减少页数。","Video too large. Use fewer slides.");
          else chunks.push(e.data);
        }
      };
      rec.onerror=()=>{failure=L("编码失败，请使用讲解幻灯。","Encoding failed. Use the HTML slides.");};
      const step=seconds*1000;
      let start=0;
      for(let k=0;k<items.length;k++){
        if(failure||requestedStop())break;
        const sheet=await frame(items,k,title);
        if(failure||requestedStop())break;
        if(k===0){rec.start(1000);start=performance.now();}
        const began=performance.now();
        await new Promise(resolve=>{
          const paint=now=>{
            if(requestedStop()||failure)return resolve();
            if(document.hidden){failure=L("录制期间需保持应用在前台。","Please keep the app visible while recording.");return resolve();}
            const local=Math.max(0,now-began);
            const phase=Math.min(1,k===0?1:local/235,k===items.length-1?1:(step-local)/235);
            ctx.fillStyle="#133e35";ctx.fillRect(0,0,W,H);
            ctx.globalAlpha=Math.max(0,phase);ctx.drawImage(sheet,0,0);ctx.globalAlpha=1;
            ctx.fillStyle="#7bd9ac";ctx.fillRect(0,H-6,Math.min(W,W*(k+local/step)/items.length),6);
            progress((k+Math.min(1,local/step))/items.length);
            if(local>=step)return resolve();
            raf=requestAnimationFrame(paint);
          };
          // A hidden view can stop animation frames entirely.
          timer=setInterval(()=>{
            if(document.hidden||requestedStop()||failure){
              if(document.hidden)failure=L("录制中断，请保持应用在前台。","Recording interrupted. Keep the view visible.");
              cancelAnimationFrame(raf);resolve();
            }
          },250);
          paint(performance.now());
        });
        clearInterval(timer);
      }
      const elapsed=performance.now()-start;
      if(rec.state!=="inactive"){rec.stop();await ended;}
      if(failure)throw Error(failure);
      if(requestedStop())return null;
      if(!chunks.length)throw Error(L("没有生成可播放的视频。","No playable video was recorded."));
      return finalize(new Blob(chunks,{type:mime.split(";")[0]}),elapsed);
    }finally{
      clearInterval(timer);cancelAnimationFrame(raf);
      if(rec&&rec.state!=="inactive")rec.stop();
      stream.getTracks().forEach(t=>t.stop());
    }
  }
  async function show(items,title,download,update,selected=0){
    if(!items.length)return;
    const mime=support(),kind=mime.includes("mp4")?"MP4":"WebM";
    const d=Workspace.dialog("bk-movie",L("短片预演","Video rehearsal"),`
      <div class="bk-rehearse">
        <div class="bk-screen">
          <canvas id="bk-frame" width="1920" height="1080" role="img"></canvas>
          <div class="bk-paging">
            <button type="button" id="bk-back">${L("← 上一张","← Previous")}</button>
            <span id="bk-number"></span>
            <button type="button" id="bk-forward">${L("下一张 →","Next →")}</button>
          </div>
        </div>
        <div class="bk-cues">
          <nav id="bk-jump" aria-label="${L("选择分图","Choose figure")}"></nav>
          <label for="bk-talk">${L("演示短句","Presentation text")}</label>
          <textarea id="bk-talk" rows="4" maxlength="320" placeholder="${L("留空时沿用完整图注","Leave blank to use the full caption")}"></textarea>
          <p>${L("与图册中的演示短句同步，报告原图注保持不变。修改后请保存图册。","Edits change the slides and video, keeping report captions intact. Save your book after editing.")}</p>
          <div id="bk-cut" role="status"></div>
        </div>
      </div>
      <footer>
        ${mime?`<label>${L("每张停留","Per figure")} <select id="bk-speed">${[4,6,10,15].map(n=>`<option value="${n}" ${n===6?"selected":""}>${n} s</option>`).join("")}</select></label>
        <span id="bk-time"></span><button type="button" class="bk-confirm" id="bk-record" disabled>${L("开始录制","Record")}</button>`:""}
      </footer>
      <progress id="bk-progress" value="0" max="1" hidden></progress>
      <p id="bk-record-status" role="status"></p>
      <p>${mime?L("仅录制图表画布，无声。请保持当前窗口在前台，关闭即取消。","Silent, canvas only. Keep this window visible. Closing cancels recording."):
       L("当前系统不支持录制，仍可预演。请用讲解幻灯导出可离线放映的 HTML。","Recording unavailable. You can still rehearse and export offline HTML slides.")}</p>`);
    const el=id=>d.querySelector("#bk-"+id);
    const view=el("frame"),ctx=view.getContext("2d"),start=el("record"),speed=el("speed"),
      bar=el("progress"),status=el("record-status"),input=el("talk"),nav=el("jump"),cut=el("cut");
    let recording=false,cancel=false,position=Math.min(Math.max(selected,0),items.length-1);
    let revision=0,paintHandle=0;
    const audit=items.map(v=>compose(ctx,v,title));
    const jumps=items.map((v,i)=>{
      const btn=document.createElement("button");
      btn.type="button";btn.textContent=letter(i);
      btn.onclick=()=>select(i);
      nav.appendChild(btn);return btn;
    });
    function describe(){
      const n=items.length,short=[];
      for(let i=0;i<n;i++){
        const btn=jumps[i],v=items[i],clipped=audit[i].clipped;
        if(clipped)short.push(letter(i));
        btn.title=letter(i)+" · "+(v.name||v.source)+(clipped?L(" · 视频文字有省略"," · Text shortened in video"):"");
        btn.setAttribute("aria-label",btn.title);btn.setAttribute("aria-pressed",String(i===position));
        btn.classList.toggle("bk-clipped",clipped);
        btn.disabled=recording;
      }
      el("back").disabled=recording||position===0;
      el("forward").disabled=recording||position===n-1;
      el("number").textContent=letter(position)+"   ·   "+(position+1)+" / "+n;
      if(mime)el("time").textContent=`1920 × 1080 · ${kind} · ${+speed.value*n} s`;
      cut.classList.toggle("bk-flagged",!!short.length);
      cut.textContent=short.length?(L("短片中会省略部分文字，请检查 ","Video text shortened on ")+short.join("、")):
        L("各页文字均能完整显示","All text fits the video");
    }
    async function redraw(){
      const own=++revision;
      if(start)start.disabled=true;
      try{
        const sheet=await frame(items,position,title);
        if(!d.open||own!==revision||recording)return;
        ctx.drawImage(sheet,0,0);
        const v=items[position];
        view.setAttribute("aria-label",letter(position)+" · "+(v.name||v.source)+" · "+note(v));
        if(start)start.disabled=false;
      }catch(e){
        if(d.open&&own===revision){
          ctx.clearRect(0,0,W,H);
          status.textContent=L("无法预览这幅图。","Unable to preview this figure.");
        }
      }
    }
    function select(i){
      if(recording||!items[i])return;
      cancelAnimationFrame(paintHandle);
      position=i;
      status.textContent="";
      input.value=items[i].talk||"";
      describe();
      redraw();
    }
    el("back").onclick=()=>select(position-1);
    el("forward").onclick=()=>select(position+1);
    d.onkeydown=e=>{
      if(recording||e.target===input||e.target===speed||e.altKey||e.ctrlKey||e.metaKey||e.isComposing)return;
      if(["ArrowLeft","ArrowRight","PageUp","PageDown"].includes(e.key)){
        e.preventDefault();e.stopPropagation();
        select(position+(["ArrowLeft","PageUp"].includes(e.key)?-1:1));
      }
    };
    input.oninput=()=>{
      if(recording)return;
      const v=items[position];
      v.talk=input.value;
      update(position,v.talk);
      audit[position]=compose(ctx,v,title);
      status.textContent="";
      describe();
      ++revision;
      if(start)start.disabled=true;
      cancelAnimationFrame(paintHandle);
      paintHandle=requestAnimationFrame(redraw);
    };
    d.addEventListener("close",()=>{cancel=true;++revision;cancelAnimationFrame(paintHandle);},{once:true});
    select(position);
    if(!mime)return;
    speed.onchange=describe;
    start.onclick=async()=>{
      if(recording){cancel=true;start.disabled=true;return;}
      recording=true;cancel=false;speed.disabled=input.disabled=true;
      describe();status.textContent=L("从第一张开始录制…","Recording from the first figure…");
      bar.hidden=false;bar.value=0;
      start.textContent=L("取消录制","Cancel recording");
      let showing=-1;
      function progress(v){
        bar.value=v;
        const slide=Math.min(items.length-1,Math.floor(v*items.length));
        if(slide===showing)return;
        showing=slide;position=slide;describe();
        input.value=items[slide].talk||"";
        view.setAttribute("aria-label",letter(slide)+" · "+(items[slide].name||items[slide].source)+" · "+note(items[slide]));
        status.textContent=L("正在录制第 ","Recording figure ")+(slide+1)+" / "+items.length;
      }
      const firstPreview=position;
      try{
        const blob=await record(items,title,view,mime,+speed.value,()=>cancel||!d.open,progress);
        if(!blob||!d.open){status.textContent=L("录制已取消。","Recording cancelled.");return;}
        status.textContent=L("录制完成，正在导出。","Recording complete. Exporting.");
        start.disabled=true;
        const saved=await download(blob,"PhytoFlow_Slides."+kind.toLowerCase());
        status.textContent=saved===false?L("未保存。","Not saved."):L("录制完成","Recorded")+" · "+(blob.size/1024**2).toFixed(1)+" MiB";
      }catch(e){status.textContent=e.message;}
      finally{
        recording=false;bar.hidden=true;speed.disabled=input.disabled=false;
        start.textContent=L("重新录制","Record again");
        if(d.open){position=firstPreview;input.value=items[position].talk||"";describe();redraw();}
      }
    };
  }
  return {show};
})();
