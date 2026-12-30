"""The figure of a run: ltrvar_plot.py on the bundled example."""
import csv
import os
import re
import sys

import pytest

pytest.importorskip("matplotlib")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import ltrvar        # noqa: E402
import ltrvar_plot   # noqa: E402

EXAMPLE = os.path.join(ROOT, "example")


@pytest.fixture(scope="module")
def run_dir(tmp_path_factory):
    out = tmp_path_factory.mktemp("run")
    ltrvar.main([os.path.join(EXAMPLE, "elements.fa"), os.path.join(EXAMPLE, "elements.tsv"),
                 "-c", os.path.join(EXAMPLE, "elements.consensus_id0.90_cluster.tsv"),
                 "-c", os.path.join(EXAMPLE, "elements.consensus_id0.75_cluster.tsv"),
                 "-s", os.path.join(EXAMPLE, "strand.tsv"), "-o", str(out)])
    return str(out)


def numbers(prefix):
    with open(prefix + "_numbers.tsv") as fh:
        return {(r["panel"], r["item"]): r for r in csv.DictReader(fh, delimiter="\t")}


def test_figure_of_the_example(run_dir, tmp_path):
    prefix = str(tmp_path / "fig")
    assert ltrvar_plot.main([run_dir, "-o", prefix]) == 0
    for end in (".pdf", ".png", "_numbers.tsv"):
        assert os.path.getsize(prefix + end) > 0
    with open(prefix + ".pdf", "rb") as fh:
        assert len(re.findall(rb"/Type\s*/Page\b", fh.read())) == 2        # the figure, then the legend
    with open(prefix + ".png", "rb") as fh:
        assert fh.read(8) == b"\x89PNG\r\n\x1a\n"
    got = numbers(prefix)
    with open(os.path.join(run_dir, "spectrum.tsv")) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 24
    for r in rows:                                                         # every pooled count, as the table has it
        where = f"families of {r['group_size']} copies, {r['change']} at {'T' if r['site'] == '.' else r['site']}"
        for column in ("sites", "private", "inherited_distant", "double_hits_expected", "post", "post_maybe_backward"):
            entry = got[("spectrum", f"{where}: {column}")]
            assert float(entry["value"]) == float(r[column]) and entry["source"] == "spectrum.tsv"
    assert ("A", "family drawn") in got and ("B", "stretch drawn (consensus positions)") in got
    assert "8-20 copies" in got[("A", "screen: size rule applied")]["value"]   # no family of 12-20 copies here


def test_default_prefix_and_family(run_dir):
    assert ltrvar_plot.main([run_dir, "--family", "L2.4"]) == 0
    prefix = os.path.join(run_dir, "ltrvar_figure")
    assert os.path.exists(prefix + ".pdf") and os.path.exists(prefix + ".png")
    assert numbers(prefix)[("A", "family drawn")]["value"].startswith("L2.4, level 2")
    with pytest.raises(SystemExit) as err:
        ltrvar_plot.main([run_dir, "--family", "nope"])
    assert "ltrvar_plot: --family nope" in str(err.value)


def test_not_an_output_directory(run_dir, tmp_path):
    for name in os.listdir(run_dir):
        if name.endswith((".tsv", ".fa")) and name != "variants.tsv":
            os.symlink(os.path.join(run_dir, name), tmp_path / name)
    with pytest.raises(SystemExit) as err:
        ltrvar_plot.main([str(tmp_path)])
    assert str(err.value).startswith("ltrvar_plot: variants.tsv is missing")
    with pytest.raises(SystemExit) as err:
        ltrvar_plot.main([str(tmp_path / "absent")])
    assert "no such directory" in str(err.value)
