/* Stream one file at a time. Only sequence IDs and base counts leave this worker. */
"use strict";
const MAX = 300000;
self.onmessage = async ({data: files}) => {
  try {
    const header = "assembly\tsequence\tlength\tGC_bp\tACGT_bp\tN_bp\n";
    const rows = [], names = new Set();
    let chars = 0;
    for (const file of files) {
      const name = file.name.replace(/(?:\.(?:fai|fa|fna|fas|fasta))+$/i,"");
      if (!name || /[\t"\r\n]/.test(name) || names.has(name)) throw Error("Unique file names / 需不同文件名");
      names.add(name);
      const fai = /\.fai$/i.test(file.name);
      let id = "", len = 0, gc = 0, called = 0, n = 0;
      const emit = () => {
        if (!id || !len || /["\t]/.test(id)) throw Error("Invalid record / 无效序列 " + id.slice(0,40));
        const row = [name, id, len, ...(fai ? ["","",""] : [gc,called,n])].join("\t");
        chars += row.length;
        if (rows.length >= MAX || chars > 18000000) throw Error("Use a smaller index / 序列条目过多，请缩小输入");
        rows.push(row);
      };
      const readLine = line => {
        if (!line.trim()) return;
        if (fai) {
          const fields = line.split("\t");
          if (!/^[0-9]+$/.test(fields[1])) throw Error("Invalid .fai / 索引长度无效");
          id = fields[0]; len = Number(fields[1]); emit();
        } else if (line.startsWith(">")) {
          if (id) emit();
          id = line.slice(1).trim().split(/\s+/,1)[0];
          if (!id) throw Error("Empty FASTA ID / 序列名为空");
          len = gc = called = n = 0;
        } else {
          const s = line.toUpperCase().replace(/[ \t]/g, "");
          if (!id || /[^ACGTRYSWKMBDHVN]/.test(s)) throw Error("Expected DNA FASTA / 需要未压缩的核酸 FASTA");
          len += s.length;
          for (let i=0;i<s.length;i++) {
            switch(s[i]) {
            case "G": case "C": gc++; called++; break;
            case "A": case "T": called++; break;
            case "N": n++; break;
            }
          }
        }
      };
      const step = 1024*1024, decoder = new TextDecoder("utf-8",{fatal:true});
      let tail = "";
      for (let start=0;start<file.size;start+=step) {
        const buf = await file.slice(start,start+step).arrayBuffer();
        const pieces = (tail + decoder.decode(buf,{stream:true})).split(/\r\n?|\n/);
        tail = pieces.pop();
        for (const part of pieces) readLine(part);
        if (tail.length >= step) {
          if (fai || tail.startsWith(">")) throw Error("Line too long / 标题行过长");
          readLine(tail); tail = "";
        }
        if (start % (step * 8) === 0) postMessage({progress:file.name+" · "+Math.floor(start*100/file.size)+"%"});
      }
      readLine(tail + decoder.decode());
      if (!id) throw Error("Empty input / 空文件 " + file.name);
      if (!fai) emit();
    }
    postMessage({text:header+rows.join("\n")});
  } catch(err) { postMessage({error:err.message}); }
};
