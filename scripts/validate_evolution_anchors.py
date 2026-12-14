"""Independently compare every reference locus against a SQLite join on WGDI gene IDs.

Use a trusted native project (raw .collinearity and matching pairs.ks). All blocks
are used. The SQL operates on original directional rows and deduplicates by ID.
No chart implementation or rank-based joins are reused by the oracle.
"""

from __future__ import annotations

import argparse
import json
import math
import sqlite3
import sys
import time
from hashlib import sha256
from pathlib import Path

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from phytoflow.evolution import report
from phytoflow.evolution.models import RetentionQuery, View


def edges(data, reverse=False, own=False):
    for row in data.decode("utf-8-sig").splitlines():
        if not row.strip() or row.startswith("#"):
            continue
        a, _, b, *_ = row.split()
        if own:
            if a == b:
                continue
            yield min(a, b), max(a, b)
        else:
            yield (b, a) if reverse else (a, b)


def measures(data, column, window):
    if not data:
        return
    first, *rows = data.decode("utf-8-sig").splitlines()
    h = first.split("\t")
    i, j, k = [h.index(name) for name in ("id1", "id2", column)]
    for row in rows:
        if not row.strip():
            continue
        fields = row.split("\t")
        if len(fields) <= k:
            continue
        try:
            val = float(fields[k])
        except ValueError:
            continue
        if math.isfinite(val) and val >= 0:
            x, y = fields[i], fields[j]
            yield min(x, y), max(x, y), int(window[0] <= val <= window[1])


def oracle(own, cross, ks, method, window, reverse):
    db = sqlite3.connect(":memory:")
    try:
        db.executescript("""
            CREATE TABLE links (r TEXT, a TEXT, PRIMARY KEY(r,a)) WITHOUT ROWID;
            CREATE TABLE pairs (a TEXT, b TEXT, PRIMARY KEY(a,b)) WITHOUT ROWID;
            CREATE TABLE estimates (a TEXT, b TEXT, hit INTEGER, PRIMARY KEY(a,b)) WITHOUT ROWID;
        """)
        db.executemany("INSERT OR IGNORE INTO links VALUES (?,?)", edges(cross, reverse=reverse))
        db.executemany("INSERT OR IGNORE INTO pairs VALUES (?,?)", edges(own, own=True))
        db.executemany("INSERT OR IGNORE INTO estimates VALUES (?,?,?)", measures(ks, method, window))
        db.executescript("""
            CREATE TABLE matches AS
              SELECT x.r, x.a, y.a AS b, t.hit
              FROM links AS x JOIN links AS y ON x.r=y.r AND x.a<y.a
                JOIN pairs AS p ON p.a=x.a AND p.b=y.a
                LEFT JOIN estimates AS t ON t.a=x.a AND t.b=y.a;
            CREATE UNIQUE INDEX trace ON matches(r,a,b);
            CREATE TABLE triangles AS
              SELECT ab.r, MAX(COALESCE(ab.hit * ac.hit * bc.hit,0)) AS all_in
              FROM matches AS ab
                JOIN matches AS ac ON ab.r=ac.r AND ab.a=ac.a AND ab.b<ac.b
                JOIN matches AS bc ON ab.r=bc.r AND ab.b=bc.a AND ac.b=bc.b
              GROUP BY ab.r;
        """)
        return {
            r: tuple(values)
            for r, *values in db.execute("""
            SELECT x.r, x.n, COALESCE(y.m,0), COALESCE(y.known,0), COALESCE(y.hits,0),
                   z.r IS NOT NULL, COALESCE(z.all_in,0)
              FROM (SELECT r, COUNT(*) AS n FROM links GROUP BY r) x
              LEFT JOIN (SELECT r,COUNT(*) AS m, COUNT(hit) AS known,SUM(hit) AS hits
                         FROM matches GROUP BY r) y ON x.r=y.r
              LEFT JOIN triangles z ON z.r=x.r;
        """)
        }
    finally:
        db.close()


def verify(path, window, subset=()):
    data = path.read_bytes()
    start = time.monotonic()
    s = report.restore(data)
    projects = {p.name: p for p in s.study.project.pairs}
    sources = s.study.sources
    results = []
    for own, choices in s.retention_pairs.items():
        p = projects[own]
        if subset and p.left not in subset:
            continue
        for item in choices:
            cross = item["name"]
            q = projects[cross]
            if item["rank_only"] or any(s.samples[x].pair.source != "collinearity" for x in (own, cross)):
                continue
            query = RetentionQuery(own=own, cross=cross, subset="all")
            fresh = s.study.analyse(
                View(chart="retention", window=window, retention=query, outgroups=s.view.outgroups)
            )
            d = fresh.retention
            if d.problem:
                raise ValueError(d.problem)
            expect = oracle(
                sources[p.blocks].data,
                sources[q.blocks].data,
                sources[p.ks].data if p.ks else None,
                p.method,
                window,
                q.left == p.left,
            )
            actual = {
                d.refpos.genes[r.key]: (
                    len(r.targets),
                    len(r.edges),
                    r.estimated,
                    r.hits,
                    int(bool(r.triple)),
                    int(bool(r.in_window)),
                )
                for r in d.rows
            }
            if len(actual) != len(d.rows) or expect != actual:
                first = next((k for k in expect.keys() | actual.keys() if expect.get(k) != actual.get(k)), None)
                raise ValueError(f"{own} / {cross} mismatch at {first}: {expect.get(first)}, {actual.get(first)}")
            row = dict(
                own=own,
                cross=cross,
                reference=item["reference"],
                self_method=p.method,
                partial=d.sampled,
                reference_loci=len(expect),
                totals=dict(d.total),
                positions_linked=sum(v[1] for v in expect.values()),
            )
            results.append(row)
            print(own, cross, len(expect), d.total["linked"], d.total["hit"], d.total["tri_hit"], flush=True)
            del actual, expect, d, fresh
    if not results:
        raise ValueError("No matched native WGDI comparisons.")
    return dict(
        archive=path.name,
        sha256=sha256(data).hexdigest(),
        sqlite=sqlite3.sqlite_version,
        window=list(window),
        comparisons=len(results),
        locus_comparisons=sum(r["reference_loci"] for r in results),
        records=results,
        runtime_s=round(time.monotonic() - start, 3),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("project", type=Path)
    cli.add_argument("--window", nargs=2, type=float, required=True)
    cli.add_argument("--taxon", nargs="+", default=[])
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    stats = verify(args.project, args.window, args.taxon)
    args.output.write_text(json.dumps(stats, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(stats["comparisons"], stats["locus_comparisons"], "matched in", stats["runtime_s"], "s")
