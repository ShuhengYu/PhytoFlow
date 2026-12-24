"use strict";
// Prepare a reusable data-only ZIP locally. The same server-side contracts apply to either input route.
window.VariantProject=(()=>{
  const {tr:L,field,msg}=ComparativeUI;
  const LIMIT=512*1024**2;
  const table=Uint32Array.from({length:256},(_,n)=>{
    let c=n;
    for(let j=0;j<8;j++)c=(c>>>1)^((c&1)?0xedb88320:0);
    return c>>>0;
  });
  async function crc32(file){
    let sum=0xffffffff;
    for(let i=0;i<file.size;i+=2**20){
      const bytes=new Uint8Array(await file.slice(i,i+2**20).arrayBuffer());
      for(let j=0;j<bytes.length;j++)sum=(sum>>>8)^table[(sum^bytes[j])&255];
    }
    return (sum^0xffffffff)>>>0;
  }
  // Fixed ASCII entry names, single disk, stored entries. Reuse the original File blobs.
  async function archive(files,task){
    const body=[],directory=[];
    let offset=0,length=0;
    const little=(header,values)=>{
      const array=new Uint8Array(header),v=new DataView(array.buffer);
      let i=0;
      for(const [n,w=2] of values){if(w===4)v.setUint32(i,n,true);else v.setUint16(i,n,true);i+=w;}
      return array;
    };
    for(const [name,file] of Object.entries(files)){
      const label=new TextEncoder().encode(name);
      const n=file.size;
      if(n===0||offset+n+length>LIMIT)throw Error(L("请检查空文件或 512 MiB 上限","Check empty files or the 512 MiB limit"));
      const details=[[20],[0],[0],[0],[33],[await crc32(file),4],[n,4],[n,4],[label.length],[0]];
      body.push(little(30,[[0x04034b50,4],...details]),label,file);
      directory.push(little(46,[[0x02014b50,4],[20],...details,[0],[0],[0],[0,4],[offset,4]]),label);
      offset+=30+label.length+n;length+=46+label.length;
    }
    const count=directory.length/2;
    const end=little(22,[[0x06054b50,4],[0],[0],[count],[count],[length,4],[offset,4],[0]]);
    if(offset+length+end.length>LIMIT)throw Error(L("项目超过 512 MiB","Project exceeds 512 MiB"));
    return new File([...body,...directory,end],"PhytoFlow_"+task+"_inputs.zip",{type:"application/zip"});
  }
  const summary=k=>k==="sv"?
    L("仅解析已有 SV。用相同组装的 GFF3，按基因与转录本核对重叠。可选择下方文件或上传项目 ZIP。","Intersect existing SV calls with GFF3 from the same assembly. Select files below or upload a project ZIP."):
    L("每材料每已锚定位点一条明确的 CDS。只将编码序列、蛋白及需要比对的上游区连同临时编号交给比对程序。","One resolved CDS per anchored locus and accession. Only the nominated coding, protein and requested upstream sequences with temporary labels are sent for alignment.");
  const help=k=>k==="sv"?
    `<p>${L("ZIP 根目录使用 project.json、annotation.gff3 和 variants.vcf 或 variants.bed。注释与变异文件均可追加 .gz。","Place project.json, annotation.gff3 and variants.vcf or variants.bed at ZIP root. Annotation and variant files may have a .gz suffix.")}</p>
    <code>phytoflow.sv/1 · format, assembly, source</code>
    <pre class="cv-wrap">BED → chrom  start  end  svtype  [variant_id  chrom2  start2  length]
targets.tsv → gene_id  [family]
genotypes.tsv → variant_id  accession  gt  source
expression.tsv → accession  gene_id  sample_id  tissue  condition  unit  value  source</pre>
    <p>${L("BED 用 0 基半开区间，INS 取相同起止点，TRA 给两处断点。VCF 限单一 ALT，符号区间首个变异碱基是 POS+1。基因型表仅用于无样本列的文件。只比较同一组织、处理、单位和来源。","BED uses 0-based half-open spans. Use equal endpoints for INS and both points for TRA. One ALT per VCF record. Symbolic spans begin after POS. A genotype table requires a file without sample columns. Comparisons use a single tissue, condition, unit and source.")}</p>`:
    `<p>${L("根目录使用 project.json 和 sequences.tsv。也可将序列表换成 targets.tsv 和每份材料的 code.fna.gz、code.gff.gz。上游区按转录方向，以注释基因边界为准。","At ZIP root use project.json and sequences.tsv, or substitute targets.tsv plus code.fna.gz and code.gff.gz per accession. Orient upstream sequences by transcription at the annotated gene boundary.")}</p>
    <code>phytoflow.haplotype/1 · format, reference, source, species[] · code, species, accession, assembly_version, annotation_version</code>
    <pre class="cv-wrap">targets.tsv → code  locus_id  gene_id  transcript_id
sequences.tsv → code  locus_id  gene_id  transcript_id  cds  [protein  promoter]
motifs.tsv → motif_id  consensus  source
traits.tsv → code  trait  unit  value  source</pre>
    <p>${L("可选基序须有网址、DOI 或 PMID。未知填 NA。KW 要求各单倍型都有至少两份材料，两两 MW 要求对应两组各至少两份。表型检验仅供探索。","Optional motifs require a URL, DOI or PMID. Enter NA for missing. KW requires two observations per haplotype and MW two per compared group. Phenotype tests are exploratory.")}</p>`;
  function mount(root,update){
    let task="",prepared=null,serial=0;
    function reset(){serial++;prepared=null;root.replaceChildren();task="";}
    function setTask(next){
      if(task===next)return;
      reset();task=next;
      if(!["sv","haplotype"].includes(task))return;
      const sv=task==="sv";
      const txt=(k,label)=>field(label,`<input data-vin="${k}" type="text" maxlength="256">`);
      const pick=(k,label,formats=".tsv,.txt")=>field(label,`<input data-vin="${k}" type="file" accept="${formats}">`);
      root.innerHTML=`<details data-build>
        <summary>${L("从单个文件建立本地项目","Build a local project from individual files")}</summary>
        <p class="cv-caption">${sv?L("组装版本须与 VCF 的 ##reference 一致。请使用完全相同的序列和基因标识。","Match VCF ##reference and use identical sequence and gene identifiers."):
          L("简表模式使用 code 作为材料名，所有材料共用物种、组装及注释的版本说明。各材料版本不同或从基因组提取时请上传带 project.json 的 ZIP。","Here code is the accession name and versions are shared. For individual versions or genome extraction upload a ZIP with project.json.")}</p>
        <div class="cv-fields">${sv?pick("variants",L("变异 · VCF / BED","Variants · VCF / BED"),".vcf,.bed,.gz")+pick("annotation",L("参考注释 · GFF3","Reference · GFF3"),".gff,.gff3,.gz"):
          pick("sequences",L("编码序列表","Coding sequences"))+txt("reference",L("参考材料代码","Reference code"))+txt("species",L("物种","Species"))+txt("version",L("注释版本","Annotation version"))}
          ${txt("assembly",L("参考组装版本","Assembly version"))}${txt("source",L("数据来源","Data source"))}</div>
        <div class="cv-fields">${sv?pick("targets",L("目标基因 · 可选","Targets · optional"))+pick("genotypes",L("基因型 · 可选","Genotypes · optional"))+pick("expression",L("表达 · 可选","Expression · optional")):
          pick("motifs",L("基序定义 · 可选","Motifs · optional"))+pick("traits",L("材料表型 · 可选","Traits · optional"))}</div>
        <div class="cv-bar"><button type="button" data-make class="btn secondary small">${L("生成并选用项目","Build & select project")}</button>
        <button type="button" data-keep hidden class="btn secondary small">${L("保存输入 ZIP","Save input ZIP")}</button></div><div role="status" hidden data-built></div>
      </details>`;
      const el=name=>root.querySelector(`[data-vin="${name}"]`);
      const value=k=>{const x=el(k).value.trim();if(!x)throw Error(L("尚未填写字段","Missing field")+" · "+k);return x;};
      const file=k=>{const x=el(k).files[0];if(!x)throw Error(L("尚未选择文件","Missing file")+" · "+k);return x;};
      const build=root.querySelector("[data-make]"),keep=root.querySelector("[data-keep]"),status=root.querySelector("[data-built]");
      root.querySelector("[data-build]").oninput=()=>{
        serial++;build.disabled=false;keep.hidden=true;prepared=null;update(null);
        msg(status,L("填写后点击生成，原项目选择将清空。","Build after editing. The previous selection has been cleared."));
      };
      keep.onclick=async()=>{
        try{if(prepared)await Story.download(prepared,prepared.name);}catch(e){msg(status,e.message,"error");}
      };
      build.onclick=async()=>{
        const stamp=++serial;
        build.disabled=true;keep.hidden=true;prepared=null;update(null);
        msg(status,L("正在本机整理文件…","Preparing local files…"));
        try{
          const doc={format:"phytoflow."+task+"/1",source:value("source")},files={};
          if(sv){
            doc.assembly=value("assembly");
            const v=file("variants"),a=file("annotation"),match=v.name.match(/\.(vcf|bed)(\.gz)?$/i);
            if(!match||!/\.(gff3?)(\.gz)?$/i.test(a.name))throw Error(L("请检查 VCF、BED 或 GFF3 扩展名","Check VCF, BED or GFF3 extensions"));
            files["variants"+match[0].toLowerCase()]=v;
            files["annotation.gff3"+(/\.gz$/i.test(a.name)?".gz":"")]=a;
          }else{
            const v=files["sequences.tsv"]=file("sequences");
            const ref=value("reference"),species=value("species"),assembly=value("assembly"),annotation=value("version");
            const text=await ComparativeUI.read(v),rows=text.trimEnd().split(/\r?\n/),i=rows.shift().split("\t").indexOf("code");
            if(i<0||!rows.length||rows.length>2000)throw Error(L("检查 code 表头和 1–2,000 行记录","Check code header and 1–2,000 records"));
            const codes=[...new Set(rows.map(r=>r.split("\t")[i]))];
            if(!codes.includes(ref)||codes.some(x=>!x||!/^[A-Za-z][A-Za-z0-9_]{0,11}$/.test(x)))throw Error(L("请检查参考材料和 code 列","Check reference and code column"));
            doc.reference=ref;doc.species=codes.map(code=>({code,accession:code,species,assembly_version:assembly,annotation_version:annotation}));
          }
          if(stamp!==serial)return;
          for(const k of sv?["targets","genotypes","expression"]:["motifs","traits"]){
            if(el(k).files[0])files[k+".tsv"]=file(k);
          }
          files["project.json"]=new Blob([JSON.stringify(doc,null,2)]);
          const result=await archive(files,task);
          if(stamp!==serial)return;
          prepared=result;keep.hidden=false;update(prepared);
          msg(status,L("已选用本机项目。运行时将核验字段和坐标。","Local project selected. Fields and coordinates are checked on submission."));
        }catch(e){if(stamp===serial)msg(status,e.message,"error");}
        finally{if(stamp===serial)build.disabled=false;}
      };
    }
    return {setTask,reset};
  }
  return {help,summary,mount};
})();
