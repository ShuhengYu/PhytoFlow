"""Input contracts shared by the validation API and locus analysis."""
from __future__ import annotations

import json
from pathlib import Path

MODULES = ("M1", "M2", "M3", "M4", "Evidence")
SCHEMA = {row["id"]:row for row in json.loads(Path(__file__).with_name("schema.json").read_bytes())}
LOCUS_FORMATS = {k:SCHEMA[k if k!="deg" else "linked_deg"] for k in
                 ("members", "loci", "depth", "expression", "deg")}
