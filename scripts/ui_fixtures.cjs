/* Development-only compatibility checks for v0.8 synthetic inputs.
 * These routes exist only on a disposable Playwright page. They are not used
 * by smoke_public_studies.cjs or smoke_genome_qc.cjs, or shipped in the app. */
const fs=require("node:fs"),path=require("node:path");
const folder=()=>process.env.PHYTOFLOW_TEST_HISTORY;
async function history(route,kind){
  const dest=kind==="evidence"?"/api/evidence/project":"/api/evolution/open";
  const file=kind==="evidence"?"PhytoFlow_Evidence.zip":"PhytoFlow_Evolution.zip";
  const headers={...route.request().headers(),"content-type":"application/octet-stream"};
  delete headers["content-length"];
  return route.fetch({url:new URL(dest,route.request().url()).href,method:"POST",headers,
    postData:fs.readFileSync(path.join(folder(),file))});
}
async function legacy(page,{jobs=false}={}){
  if(!folder())throw Error("Use scripts/smoke_desktop.py to prepare isolated history fixtures.");
  await page.route("**/api/plant-studies",async route=>{
    const response=await route.fetch(),data=await response.json();
    await route.fulfill({response,json:{...data,available:true}});
  });
  for(const kind of ["evidence","evolution"]){
    await page.route("**/api/"+kind+"/reference",async route=>{
      await route.fulfill({response:await history(route,kind)});
    });
  }
  await page.route("**/api/plant-studies/network",route=>route.fulfill({
    path:path.join(folder(),"fit.zip"),contentType:"application/zip"
  }));
  if(jobs){
    const files=JSON.parse(fs.readFileSync(path.join(folder(),"inputs.json"),"utf8"));
    for(const api of ["preflight","jobs"])await page.route("**/api/"+api,async route=>{
      const r=route.request();
      if(r.method()!=="POST")return route.continue();
      const body=r.postDataJSON();
      if(body.input_type==="public"&&body.plugin_id!=="plant-gene-family"){
        Object.assign(body,files,{input_type:"matrix",control_group:"Control",treatment_group:"Treatment"});
      }
      return route.continue({postData:JSON.stringify(body)});
    });
  }
}
  const defaults=()=>({primary:"",secondary:"",exclude:"",subset:"",control:"",source:"reference",matrix_type:"copies",soft:0.95,weight:0.1,hub:0.8,groups:"",module:"",alpha:0.05,effect:1});
  function example(k){
    const data=defaults();
    const rows=arr=>arr.map(r=>r.join("\t")).join("\n");
    const materials=["A01","A02","A03","B01","B02","B03","C01","C02","C03","C04","Out"];
    if(k==="assembly"){
      data.primary=rows([["assembly","sequence","length","GC_bp","ACGT_bp","N_bp"],
        ...["A01","A02","B01"].flatMap((a,j)=>Array.from({length:14+j*3},(_,i)=>{
          const n=2050000*(16-j*2)-i*900000+(j+1)*16000;
          return [a,"scf"+(i+1),n,Math.floor((n-200)*(.358+j*.003)),n-200,200];
        }))]);
      data.secondary="assembly\tgenes\tannotated\tBUSCO_C\tBUSCO_D\tQV\tLAI\nA01\t36800\t32400\t98.5\t20.2\t49\t15\nA02\t35800\t31080\t96\t20\t45\t13\nB01\t35200\t31160\t94.2\t18\t38\t12";
    }else if(k==="pan"){
      const patterns=["11112111111","21121213110","11111111100","01010110101","11000001110","01112210001","10000000000","00000020000","00000000001","010?1000000"];
      data.primary=rows([["Orthogroup",...materials],...patterns.map((p,i)=>["OG"+String(i+1).padStart(5,"0"),...p])]);
      data.exclude="Out"; data.soft=0.9;
    }else if(k==="panfamily"){
      Object.assign(data,example("pan"));
      data.secondary=rows([["family","group_id"],...["F1","F1","F2","F2","F2","F3","F4","F4","F5","F1"].map((f,i)=>[f,"OG"+String(i+1).padStart(5,"0")])]);
    }else if(k==="family"){
      data.primary=rows([["species","gene_id","length_aa","pi","mw_kda","chrom"],
        ...["SpA","SpB","SpC","SpD","Out"].flatMap((a,j)=>Array.from({length:[18,14,21,9,7][j]},(_,i)=>
          [a,"G"+(i+1),210+(i*17+j*41)%176,(5+i*0.21).toFixed(2),28+i,"Chr"+(i%5+1)]))]);
      data.exclude="Out";
    }else if(k==="rna"){
      const samples=["CK","Salt","Heat","Cold"].flatMap(g=>[1,2,3].map(i=>[g+i,g]));
      data.control="CK";data.secondary=rows([["sample","condition"],...samples]);
      data.primary=rows([["gene_id",...samples.map(s=>s[0])],...Array.from({length:72},(_,i)=>["Gene"+(i+1),
        ...samples.map((_,j)=>{const g=Math.floor(j/3);return (i<36&&g===1+i%3?(i%2?480:3):52+i)+(j+i*3)%5;})])]);
    }else{
      const genes=Array.from({length:18},(_,i)=>"Gene"+(i+1));
      data.groups="8, 8, 8";data.weight=0.45;
      data.primary=rows([["gene_id","module","GS","MM","log2FC","family"],
        ...genes.map((g,i)=>[g,["turquoise","blue","brown"][Math.floor(i/6)],i%4?0.6:-0.91,i%3?0.87:0.79,i%2?1:-2,i%2?"WRKY":"MYB"])]);
      data.secondary=rows([["Source","Target","Weight"],...genes.flatMap((v,i)=>[[v,genes[(i+1)%18],0.8],[v,genes[(i+2)%18],i%2?0.27:0.62]])]);
    }
    return data;
  }

async function fixture(page,kind){
  await page.evaluate(async ([k,source])=>{
    await Research.accept(k,{...source,synthetic:true});
    document.querySelector("#rs-run").click();
  },[kind,example(kind)]);
  await page.waitForSelector("#rs-output .rs-kpi,#rs-status.rs-error");
  await page.waitForFunction(()=>!document.querySelector("#rs-run").disabled);
}
module.exports={legacy,fixture,example,history};
