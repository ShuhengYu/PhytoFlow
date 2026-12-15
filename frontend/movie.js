/* Record the app's own figure canvas only. No camera, microphone, screen capture
   or service. Keep points fixed and cross-fade only between complete figures. */
window.StoryMovie=(()=>{
  "use strict";
  const L=(a,b)=>state.lang==="zh"?a:b;
  function support(){
    if(!window.MediaRecorder||!HTMLCanvasElement.prototype.captureStream)return "";
    return ["video/webm;codecs=vp9","video/webm;codecs=vp8","video/mp4;codecs=avc1.42E028","video/mp4","video/webm"]
      .find(t=>MediaRecorder.isTypeSupported(t))||"";
  }
  const font=' "Segoe UI", "PingFang SC", "Microsoft YaHei", Arial, sans-serif';
  function wrap(ctx,value,width,lines){
    const segments=value.split(/(\s+|[\u3000-\u9fff\uff01-\uffef])/u),rows=[];
    let line="";
    for(const token of segments){
      if(!token)continue;
      const split=ctx.measureText(token).width>width?Array.from(token):[token];
      for(const part of split){
        if(ctx.measureText(line+part).width>width||part.includes("\n")){
          if(line.trim())rows.push(line.trim());
          line="";
        }
        line+=part.replace(/\s+/g," ");
      }
    }
    if(line.trim())rows.push(line.trim());
    const shown=rows.slice(0,lines);
    if(rows.length>lines)shown[lines-1]=shown[lines-1].replace(/.{1,2}$/u,"…");
    return shown;
  }
  const W=1920,H=1080, pad=68;
  function canvas(){
    const c=document.createElement("canvas");
    c.width=W;c.height=H;
    return c;
  }
  async function frame(items,k,title){
    const v=items[k],img=new Image(),sheet=canvas(),ctx=sheet.getContext("2d");
    // SVG images with intrinsic dimensions are resampled directly at display resolution.
    img.src=v.url;await img.decode();
    ctx.fillStyle="#edf4f0";ctx.fillRect(0,0,W,H);ctx.fillStyle="#133e35";ctx.fillRect(0,0,628,H);
    function text(x,y,txt,size,color,width,lines=1,weight=500){
      ctx.font=weight+" "+size+"px"+font;ctx.fillStyle=color;
      const run=wrap(ctx,txt,width,lines);
      run.forEach((line,i)=>ctx.fillText(line,x,y+i*size*1.44));
    }
    text(pad,88,"PHYTOFLOW    /    "+(k+1).toString().padStart(2,"0")+" — "+items.length,24,"#b4e9d3",500);
    text(pad,157,title||L("研究报告","Research report"),26,"#c8dfd7",486,2);
    ctx.fillStyle="#c3f6ba";ctx.fillRect(pad,257,78,6);
    text(pad,352,String.fromCharCode(65+k)+"   "+(v.name||v.source),47,"#fff",498,3,650);
    text(pad,583,v.caption||v.method,30,"#dcedea",492,7);
    text(pad,971,v.source+"   /   "+v.status,25,"#c3f6ba",500,2,600);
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
        if(k===0){rec.start(1000);start=performance.now();}
        await new Promise(resolve=>{
          const paint=now=>{
            if(requestedStop()||failure)return resolve();
            if(document.hidden){failure=L("录制期间需保持应用在前台。","Please keep the app visible while recording.");return resolve();}
            const local=Math.max(0,now-start-k*step);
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
  async function show(items,title,download){
    const mime=support(),kind=mime.includes("mp4")?"mp4":"webm";
    const d=Workspace.dialog("bk-movie",L("录制图表讲解","Record a figure walkthrough"),mime?`<div>
      <p>${L("仅录制下方图表画布，无声。长图注在视频中缩略，完整文字保留在报告。录制时请保持本窗口可见。","Only the canvas below is recorded, without audio. Long notes are shortened. Keep this view visible.")}</p>
      <canvas id="bk-frame" width="1920" height="1080"></canvas>
      <footer><label>${L("每张停留","Seconds per figure")} <select id="bk-speed"><option>4</option><option selected>6</option><option>10</option></select> s</label>
        <span>1920 × 1080 · ${kind.toUpperCase()}</span>
        <button class="bk-confirm" id="bk-record" disabled>${L("开始录制","Record")}</button></footer>
      <progress id="bk-progress" value="0" max="1"></progress><p id="bk-record-status" role="status"></p>
      </div>`:`<p>${L("当前系统 WebView 缺少视频编码器。可导出讲解幻灯，离线逐页展示。","This WebView has no compatible video encoder. Export HTML slides for offline presentation.")}</p>`);
    if(!mime)return;
    const view=$("bk-frame"),start=$("bk-record"),speed=$("bk-speed"),bar=$("bk-progress"),note=$("bk-record-status");
    let recording=false,cancel=false;
    function reset(){
      note.textContent=items.length+L(" 张图 · 预计 "," figures · about ")+items.length*(+speed.value)+" s";
      start.textContent=L("开始录制","Record");
    }
    reset();speed.onchange=reset;
    try{view.getContext("2d").drawImage(await frame(items,0,title),0,0);start.disabled=false;}
    catch(e){note.textContent=e.message;return;}
    start.onclick=async()=>{
      if(recording){cancel=true;start.disabled=true;return;}
      recording=true;cancel=false;speed.disabled=true;start.textContent=L("取消录制","Cancel recording");
      try{
        const blob=await record(items,title,view,mime,+speed.value,()=>cancel||!d.open,v=>{bar.value=v;});
        if(!blob){note.textContent=L("录制已取消。","Recording cancelled.");bar.value=0;return;}
        note.textContent=L("录制完成，正在导出。","Recording complete. Exporting.");
        const saved=await download(blob,"PhytoFlow_Slides."+kind);
        note.textContent=saved===false?L("未保存。","Not saved."):L("录制完成","Recorded")+" · "+(blob.size/1024**2).toFixed(1)+" MiB";
      }catch(e){note.textContent=e.message;}
      finally{recording=false;start.disabled=speed.disabled=false;start.textContent=L("重新录制","Record again");}
    };
  }
  return {show};
})();
