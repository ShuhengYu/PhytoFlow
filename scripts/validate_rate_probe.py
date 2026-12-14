"""Recompute the order matrix from a trusted evolution project (standard library).

No PhytoFlow imports. Use validate_marker_modes.py to independently check the
input modes from the original ortholog_ks.tsv before auditing their order.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
from collections import Counter, defaultdict
from hashlib import sha256
from math import isclose
from pathlib import Path
from zipfile import ZipFile


def check(condition, msg):
    if not condition:
        raise ValueError(msg)


def rows(z, name):
    return list(csv.DictReader(io.StringIO(z.read("results/" + name + ".tsv").decode("utf-8-sig")), delimiter="\t"))


def before(a, b):
    return a < b and not isclose(a, b, rel_tol=1e-12, abs_tol=1e-12)


def verify(z):
    view = json.loads(z.read("project.json"))["view"]
    focus = view["rate_focal"]
    lo, hi = view["window"]
    parent = {r["clade"]: r["parent"] for r in rows(z, "branches")}
    path = [focus]
    while parent[path[-1]]:
        p = parent[path[-1]]
        check(set(path[-1].split("|")) < set(p.split("|")), "Wrong nesting")
        path.append(p)
    expected = {}
    excluded = 0
    for r in rows(z, "rates"):
        if r["focal"] != focus:
            continue
        b, o = r["sister"], r["local_outgroup"]
        step = next(i for i, n in enumerate(path) if b in n.split("|"))
        check(o not in path[step].split("|") and path[step] == r["MRCA_leafset"], "Wrong outgroup role")
        if r["qc"] != "ok":
            excluded += 1
            continue
        expected[b, o] = step
    check(expected, "No eligible trios")
    values = defaultdict(dict)
    original = {}
    for r in rows(z, "rate_draws"):
        if r["focal"] != focus:
            continue
        b, o = r["sister"], r["local_outgroup"]
        check((b, o) in expected and path[expected[b, o]] == r["MRCA_leafset"], "Unknown trio")
        j = int(r["draw"])
        check((b, o) not in values[j], "Duplicate draw")
        ab, ao, bo = (float(r[k]) if r[k] else None for k in ("AB", "AO", "BO"))
        for x, y, t in ((focus, b, ab), (focus, o, ao), (b, o, bo)):
            key = (j, *sorted((x, y)))
            check(original.setdefault(key, t) == t, "Mismatched mode for a shared pair and draw")
        if None in (ab, ao, bo):
            reason = "missing"
            adjusted = None
        else:
            components = (ab + ao - bo, ab + bo - ao, ao + bo - ab)
            reason = "negative" if min(components) < 0 else "ok"
            adjusted = components[0]
        check(
            r["status"] == reason and (float(r["adjusted"]) if r["adjusted"] else None) == adjusted,
            "Incorrect additive decomposition",
        )
        values[j][b, o] = reason, adjusted
    check(
        set(values) == set(range(1, 401)) and all(group.keys() == expected.keys() for group in values.values()),
        "Incomplete draw table",
    )
    entries = rows(z, "rate_probe")
    exported = {(r["omit_local_outgroup"], int(r["step"])): r for r in entries}
    omit = ["", *sorted({o for _, o in expected})]
    check(len(entries) == len(exported) == len(omit) * (len(path) - 1), "Wrong output dimensions")
    summary = []
    for out in omit:
        keep = {key: v for key, v in expected.items() if key[1] != out}
        limits = set(keep.values())
        lost = sorted(set(expected.values()) - limits)
        for i, ch in enumerate(path[:-1]):
            transitions = Counter()
            statuses = Counter()

            def grade(mapping, by_pair, *, i=i):
                if not mapping:
                    return "invalid", "no_data"
                if any(by_pair[key][0] == "missing" for key in mapping):
                    return "invalid", "missing"
                if any(by_pair[key][0] == "negative" for key in mapping):
                    return "invalid", "negative"
                labelled = defaultdict(set)
                for key, step in mapping.items():
                    x = by_pair[key][1]
                    if (step <= i and before(hi, x)) or (step > i and before(x, lo)):
                        return "conflict", ""
                    labelled[step].add("low" if before(x, lo) else "high" if before(hi, x) else "touch")
                if labelled[i] == {"low"} and labelled[i + 1] == {"high"}:
                    return "between", ""
                return "open", ""

            for draw in values.values():
                a, _ = grade(expected, draw)
                b, why = grade(keep, draw)
                statuses[b] += 1
                if why:
                    statuses[why] += 1
                if "invalid" not in (a, b):
                    transitions[a, b] += 1
            same = sum(v for (a, b), v in transitions.items() if a == b)
            paired = sum(transitions.values())
            row = exported[out, i]
            check(
                ch == row["branch"]
                and path[i + 1] == row["parent"]
                and row["focal"] == focus
                and (lo, hi) == (float(row["low"]), float(row["high"])),
                "Unexpected branch, focal taxon or window",
            )
            check(row["lost_steps"] == ",".join(map(str, lost)), "Changed loss of coverage")
            check(
                row["is_project_outgroup"] == (str(int(out in view["outgroups"])) if out else ""),
                "Project outgroup label mismatch",
            )
            result = dict(
                draws=400,
                used_trios=len(keep),
                flagged_trios=excluded,
                observed_nodes=len(limits),
                missing_draws=statuses["missing"],
                negative_draws=statuses["negative"],
                child_trios=list(keep.values()).count(i),
                parent_trios=list(keep.values()).count(i + 1),
                jointly_valid=paired,
                changed=paired - same,
            )
            normal = ("between", "open", "conflict")
            for k in (*normal, "invalid"):
                result[k] = statuses[k]
            for key, x in result.items():
                check(x == int(row[key]), (i, out, key, row[key], x))
            for a in normal:
                for b in normal:
                    check(transitions[a, b] == int(row[a + "_to_" + b]), "Transition table mismatch")
            summary.append(dict(branch=ch, omit=out, lost=lost, **result))
    return dict(
        focal=focus,
        window=[lo, hi],
        trios=len(expected),
        draws=len(values),
        edges=len(path) - 1,
        scenarios=len(omit),
        rows=len(summary),
        checked=summary,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("project", type=Path)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    with ZipFile(args.project) as z:
        audit = verify(z)
    audit["sha256"] = sha256(args.project.read_bytes()).hexdigest()
    if args.output:
        args.output.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf8")
    print({k: v for k, v in audit.items() if k != "checked"})
