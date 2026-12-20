/* All external references are printed as text. No network fetch can leave the session. */
window.PlantStudies=(()=>{
  "use strict";
  const L=(a,b)=>state.lang==="zh"?a:b;
  let registry={}, ready, available=false;
  const init=()=>ready ||= api("/api/plant-studies").then(r=>{registry=r.cases;available=!!r.available;return r;});
  const table=async k=>{
    await init();
    return api("/api/plant-studies/tables/"+encodeURIComponent(k));
  };
  function citation(key,open=false){
    const s=registry[key];
    if(!s)return "";
    const urls=s.links.map(link=>`<code>${esc(link)}</code>`).join("");
    const list=`<details class="study-links"><summary>${L("查看来源网址","Show source URLs")} · ${s.links.length}</summary>${urls}</details>`;
    if(key==="quality"&&open)return `<div class="study-source"><p>${esc(L(s.zh,s.en))}</p>${list}</div>`;
    return `<details class="study-source" ${open?"open":""}><summary>${L("公开数据","Public data")} · ${esc(s.name)}</summary>
      <p>${esc(L(s.zh,s.en))}</p>${open?list:urls}</details>`;
  }
  return {init,table,citation,info:k=>registry[k], get available(){return available;}};
})();
