"""The same matrix supports two different questions, with explicit missingness."""
import csv
import io
import itertools
import json
import zipfile

import pytest

from phytoflow.api.research import analyse
from phytoflow.research.genomes import panfamily
from phytoflow.research.tables import Inputs, Report


PRIMARY = ("Orthogroup\tOut\tA\tB\tC\tD\n"
           "g1\t0\t1\t0\t1\t2\n"
           "g2\t0\tNA\t0\t0\t1\n"
           "g3\t9\t0\tNA\t0\t0\n"
           "g4\t5\t0\t0\t0\t0\n"
           "gX\t1\t9\t9\t9\t9\n")
MAPPING = "family\tgroup_id\nF\tg1\nF\tg2\nG\tg3\nH\tg4\n"


def data(**kw):
    return Inputs(**dict(dict(primary=PRIMARY, secondary=MAPPING, exclude="Out", soft=0.75), **kw))


def test_censoring_and_outgroup_export():
    inp = data()
    res = panfamily(inp, Report())
    assert res["plot"]["materials"] == ["A", "B", "C", "D", "Out"]
    assert res["plot"]["heat"] == [
        ["F", "soft", [None, 0, 1, 3, 0], [1, 0, 1, 1, 0]],
        ["G", "uncertain", [0, None, 0, 0, 9], [0, None, 0, 0, 1]],
        ["H", "absent", [0, 0, 0, 0, 5], [0, 0, 0, 0, 1]]]
    assert res["rows"][0] == ["F", 2, "soft", 3, 4, 0, 1, 0, 3, 0, 1]
    assert res["metrics"]["incomplete"] == 2
    response = analyse("panfamily", inp.model_dump_json().encode(), True)
    with zipfile.ZipFile(io.BytesIO(response.body)) as z:
        def read(name):
            return list(csv.reader(io.StringIO(z.read(name + ".tsv").decode()), delimiter="\t"))
        assert read("family_copies")[1] == ["F", "NA", "0", "1", "3", "0"]
        assert read("family_presence")[2] == ["G", "0", "NA", "0", "0", "1"]
        assert read("family_material")[1] == ["F", "A", "ingroup", "1", "1", "1", "1", "NA"]
        assert len(read("group_status")) == 5
        assert read("locus_copies")[2] == ["F", "g2", "NA", "0", "0", "1", "0"]
        assert res["plot"]["loci"][0][1] == ["g2", "uncertain", [None, 0, 0, 1, 0]]
        assert json.loads(z.read("manifest.json"))["selection"]["outgroup"] == ["Out"]
        assert analyse("panfamily", z.read("inputs.json"), False) == res


@pytest.mark.parametrize("values", list(itertools.product(["NA", "0", "1", "2"], repeat=2)))
def test_presence_is_not_dosage(values):
    primary = "group_id\tX\tY\nx\t%s\tNA\ny\t%s\tNA" % values
    res = panfamily(data(primary=primary, secondary="group_id,family\nx,F\ny,F", exclude=""), Report())
    copies, presence = res["plot"]["heat"][0][2:]
    values_known = [int(v) for v in values if v != "NA"]
    assert res["plot"]["evidence"][0] == [[sum(v > 0 for v in values_known),
            2 - len(values_known), sum(values_known)], [0, 2, 0]]
    assert copies[0] == (None if "NA" in values else sum(map(int, values)))
    assert presence[0] == (1 if {"1", "2"}.intersection(values) else None if "NA" in values else 0)
    assert res["rows"][0][2] == "uncertain"
    if "NA" in values:
        assert res["rows"][0][7:9] == ["NA", "NA"]


@pytest.mark.parametrize("kw", [
    dict(secondary=MAPPING + "new\tg1\n"), dict(secondary=MAPPING + "F\tg1\n"),
    dict(secondary=MAPPING + "F\tg404\n"), dict(subset="g2"), dict(exclude="new"),
    dict(secondary=""), dict(primary=PRIMARY.replace("9\t9\t9\t9", "9\t9\t9\t-1")),
    dict(primary=PRIMARY.replace("gX", "g3")),
    dict(primary="group_id\tX\tY\tTotal\ng1\t1\t0\t5", secondary="family,group_id\nF,g1", exclude=""),
])
def test_ambiguous_selection_rejected(kw):
    with pytest.raises(ValueError):
        panfamily(data(**kw), Report())


def test_restore_typed_draft_ignores_output_tables_and_checks_identity():
    from phytoflow.api.research import restore_inputs

    inp = data(analysis="panfamily")
    raw = inp.model_dump_json().encode()
    assert restore_inputs(raw) == inp.model_dump()
    payload = analyse("panfamily", raw, True).body
    assert restore_inputs(payload) == inp.model_dump()
    with zipfile.ZipFile(io.BytesIO(payload)) as z:
        for patch in ({"analysis": "family"}, {"synthetic": True}, {"sha256": None}, {"sha256": "1" * 64}, {}):
            buf = io.BytesIO()
            with zipfile.ZipFile(buf, "w") as tmp:
                tmp.writestr("manifest.json", json.dumps({**json.loads(z.read("manifest.json")), **patch}))
                tmp.writestr("inputs.json", raw)
                tmp.writestr("family_summary.tsv", "untrusted text")
            if not patch:
                assert restore_inputs(buf.getvalue()) == inp.model_dump()
            else:
                with pytest.raises(ValueError):
                    restore_inputs(buf.getvalue())
    for bad in (b'{}', b'PKunknown', b'{"analysis":"rna","analysis":"family"}',
                b'{"analysis":"bad","primary":"a"}',
                b'{"analysis":"network","primary":"a","fit_origin":{"rule":"no"}}'):
        with pytest.raises(ValueError):
            restore_inputs(bad)
