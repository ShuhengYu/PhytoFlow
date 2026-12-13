"""Convert the reviewed Natural Earth physical land archive to offline vector rings."""

import hashlib
import itertools
import json
import struct
import sys
from pathlib import Path
from zipfile import ZipFile

URL = "https://naturalearth.s3.amazonaws.com/110m_physical/ne_110m_land.zip"
SHA = "1926c621afd6ac67c3f36639bb1236134a48d82226dc675d3e3df53d02d2a3de"


def convert(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA:
        raise ValueError("Unrecognised land data. Check the upstream version before updating.")
    with ZipFile(path) as zf:
        data = zf.read("ne_110m_land.shp")
        version = zf.read("ne_110m_land.VERSION.txt").decode().strip()
    polygons, pos = [], 100
    while pos < len(data):
        n = struct.unpack_from(">i", data, pos + 4)[0] * 2
        pos += 8
        if struct.unpack_from("<i", data, pos)[0] != 5:
            raise ValueError("Expected WGS84 polygons")
        parts, size = struct.unpack_from("<ii", data, pos + 36)
        offsets = (*struct.unpack_from(f"<{parts}i", data, pos + 44), size)
        coords = [
            [round(x, 5), round(y, 5)]
            for x, y in struct.iter_unpack("<dd", data[pos + 44 + 4 * parts : pos + n])
        ]
        polygons.append([coords[i:j] for i, j in itertools.pairwise(offsets)])
        pos += n
    out = Path(__file__).resolve().parents[1] / "phytoflow/charts/land_110m.json"
    meta = {
        "source": URL,
        "version": version,
        "sha256": SHA,
        "license": "Natural Earth, public domain",
        "terms": "https://www.naturalearthdata.com/about/terms-of-use/",
        "polygons": polygons,
    }
    out.write_text(json.dumps(meta, separators=(",", ":")) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    convert(Path(sys.argv[1]))
