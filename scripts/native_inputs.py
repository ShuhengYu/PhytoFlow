"""Use the desktop's real import paths for disposable compatibility inputs."""
from __future__ import annotations

import base64
import json


def open_fixture(js, legacy, name, control):
    """Deliver a File to the same DOM event handler used after choosing an archive."""
    payload = base64.b64encode((legacy / name).read_bytes()).decode("ascii")
    js("window.pfArchiveBytes=''; true")
    for offset in range(0, len(payload), 49152):
        js("window.pfArchiveBytes+=" + json.dumps(payload[offset:offset+49152]) + "; true")
    finish = """
        (()=>{
          const bytes=Uint8Array.from(atob(window.pfArchiveBytes),ch=>ch.charCodeAt(0));
          delete window.pfArchiveBytes;
          const f=new File([bytes],FILENAME,{type:"application/zip"});
          const target=CONTROL;
          if(target==="fit"){
            Research.accept("restore-fit",f);
          }else{
            const input=document.getElementById(target),dt=new DataTransfer();
            dt.items.add(f);
            input.files=dt.files;
            input.dispatchEvent(new Event("change",{bubbles:true}));
          }
          return true;
        })()
    """
    js(finish.replace("FILENAME",json.dumps(name)).replace("CONTROL",json.dumps(control)))


def start_matrix(js, legacy):
    fields=json.loads((legacy/"inputs.json").read_bytes())
    values = {
        "inp-matrix": fields["counts_matrix"],
        "inp-sample-sheet": fields["sample_sheet"],
        "inp-annot-table": fields["annotation_table"],
        "inp-ctrl":"Control", "inp-trt":"Treatment", "inp-job-name":"Desktop compatibility fixture",
    }
    js("""
    (()=>{
      const el=document.getElementById("inp-input-type");
      el.value="matrix";el.dispatchEvent(new Event("change",{bubbles:true}));
      for(const [k,v] of Object.entries(FIELDS)){
        const node=document.getElementById(k);
        node.value=v;node.dispatchEvent(new Event("input",{bubbles:true}));
      }
      document.getElementById("btn-run-job").click();
      return true;
    })()
    """.replace("FIELDS", json.dumps(values)))


def panfamily(js,legacy):
    inputs=json.loads((legacy/"panel.json").read_bytes())
    inputs["synthetic"]=True
    js("Research.accept('panfamily',"+json.dumps(inputs)+").then(()=>document.getElementById('rs-run').click()); true")
