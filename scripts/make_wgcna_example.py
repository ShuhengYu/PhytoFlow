"""Regenerate the offline WGCNA teaching case from deterministic synthetic observations."""
from __future__ import annotations

import argparse
import io
import math
import random
import tempfile
import zipfile
from pathlib import Path

from phytoflow.research import wgcna, fit_review


def example(engine):
    rng = random.Random(3107)
    n = 24
    samples = [f"S{i + 1:02d}" for i in range(n)]
    gradients = [(i % 8 - 3.5) / 3.5 for i in range(n)]
    design = ["sample\tcondition\tindex_value"]
    for i, sample in enumerate(samples):
        design.append(f"{sample}\t{['A', 'B', 'C'][i // 8]}\t{gradients[i]:.4f}")
    counts = ["\t".join(["gene_id", *samples])]
    patterns = [gradients, [-v for v in gradients],
                [float(i // 8 == 1) for i in range(n)], [float(i // 8 == 2) for i in range(n)]]
    for g in range(180):
        shift = rng.uniform(3.6, 6)
        strength = rng.uniform(0.7, 1.35)
        values = [round(math.exp(shift + strength * v + rng.gauss(0, 0.21))) for v in patterns[g % 4]]
        counts.append("\t".join([f"Demo{g + 1:03d}", *map(str, values)]))
    return wgcna.Fit(expression="\n".join(counts), traits="\n".join(design), target="index_value",
                     synthetic=True, min_size=18, max_genes=160, weight=0.14, power=6, edge_limit=650,
                     engine=engine)


def build(engine, path):
    with tempfile.TemporaryDirectory(prefix="demo-") as folder:
        case = Path(folder) / "case"
        case.mkdir()
        wgcna.prepare(example(engine), case)
        wgcna.invoke(engine, case, lambda stage: False)
        data = wgcna.package(case, True)
        check = case.parent / "check"
        check.mkdir()
        result = fit_review.restore(data, check)
        assert result["meta"]["synthetic"] and result["summary"]["modules"] >= 2
        print(result["summary"])
        # Use fixed ZIP timestamps. R and package versions stay in the archive.
        with zipfile.ZipFile(io.BytesIO(data)) as z, zipfile.ZipFile(path, "x") as out:
            for name in z.namelist():
                item = zipfile.ZipInfo(name, date_time=(2026, 1, 1, 0, 0, 0))
                out.writestr(item, z.read(name), compress_type=zipfile.ZIP_DEFLATED, compresslevel=8)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--engine", choices=["wsl", "native"], default="native")
    p.add_argument("output", type=Path)
    opts = p.parse_args()
    build(opts.engine, opts.output)
