import json
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import experimental_qc as cli
from qc.agreement import methods
from qc.controls import measurement
from qc.core import Study, clr, corr, digest, frequencies, logfreq, metadata
from qc.similarity import pca
from qc.synonyms import variation

from examples.generate_qc import generate


@pytest.mark.parametrize("reps", [1, 2, 4])
def test_design(tmp_path, reps):
    p = tmp_path / "counts"
    s = Study(p, generate(p, reps))
    assert len(s.exp) == 6 * reps
    assert (
        s.m.loc[s.m.sample_type == "input", ["time", "replicate", "construct"]].isna().all().all()
    )
    assert np.isnan(s.dna[:, 3, 2]).all()
    assert np.array_equal(np.nansum(s.dna, axis=2), s.count)
    i = s.idx["North", "REP1", 4]
    j = s.idx["North", "REP1", 0]
    assert s.base[i] == j
    assert not s.eligible[i, 4] and s.eligible[i, 2] and s.count[i, 2] == 0
    assert s.change[i, 2] == pytest.approx(np.log2(0.5 * s.n[j] / (s.n[i] * (s.count[j, 2] + 0.5))))


@pytest.mark.parametrize(
    "bad", ["missing", "duplicate", "unexpected", "missing_input", "collision"]
)
def test_bad_design(bad):
    ids = ["A-REP1-T0", "A-REP1-T1", "lib"]
    cfg = {"input": "lib", "constructs": ["A"], "replicates": ["REP1"], "times": [0, 1]}
    invalid = {
        "missing": ids[1:],
        "duplicate": ids + ids[:1],
        "unexpected": ids + ["B-REP1-T2"],
        "missing_input": ids[:-1],
        "collision": ids + ["A-REP1-T01"],
    }
    with pytest.raises(ValueError):
        metadata(invalid[bad], cfg)


@pytest.mark.parametrize("change", ["count", "identity", "duplicate", "missing", "aggregation"])
def test_reject_corruption(tmp_path, change):
    p = tmp_path / "study"
    cfg = generate(p)
    path = p / "dna_counts.csv"
    a = pd.read_csv(path)
    if change == "count":
        a.loc[0, "read_count"] = -1
    elif change == "identity":
        a.loc[0, "peptide_id"] = "other"
    elif change == "duplicate":
        a = pd.concat([a, a.head(1)])
    elif change == "missing":
        a = a.iloc[1:]
    else:
        a.loc[[0, 3], ["read_count", "read_frequency"]] = a.loc[
            [3, 0], ["read_count", "read_frequency"]
        ].values
    a.to_csv(path, index=False)
    with pytest.raises(ValueError):
        Study(p, cfg)


def test_statistics():
    a = np.array([[0, 4, 6], [1, 1, 3], [8, 0, 1]])
    assert np.allclose(frequencies(a, a.sum(1)).sum(1), 1)
    assert logfreq(a, a.sum(1), 0.5)[0, 0] == pytest.approx(np.log2(0.05))
    assert np.isnan(corr([1, 1, 1], [1, 2, 3])) and np.isnan(corr([1, 2], [1, 2]))
    x = clr(a, 0.5)
    assert np.allclose(x.mean(1), 0)
    scores, frac, v = pca(x)
    assert np.allclose(scores, pca(x)[0])
    assert np.allclose(scores @ v, x - x.mean(0)) and np.isclose(frac.sum(), 1)
    assert pca(np.zeros((3, 4)))[0].shape == (3, 0)


def test_reference_pooling():
    n, n0 = np.array([100, 300]), np.array([100, 100])
    a, b = np.array([[4], [50]]), np.array([[2], [30]])
    x, y = logfreq(a, n, 0.5) - logfreq(b, n0, 0.5)
    z = methods(x, y, a, b, n, n0, 0.5)
    assert z["A"] == x and z["B"] == y and z["C"] == (x + y) / 2
    assert z["D"][0] == pytest.approx(np.log2(54.5 / 400 / (32.5 / 200)))
    assert not np.isclose(z["C"], z["D"])


def test_synonym_and_control_measures():
    a = variation(np.array([[0, 2, np.nan], [0, np.nan, np.nan]]))
    assert a["span"][0] == 2 and a["mad"][0] == 1 and np.isnan(a["span"][1])
    assert np.isclose(a["sd"][0], np.sqrt(2))
    t = measurement([5, 0], [20, 10], 1, 0, 0.5, 10)
    assert t["raw_fold"] == 0 and t["low_baseline"] and t["fold"] == pytest.approx(2 / 11)


def test_report(tmp_path):
    p, out = tmp_path / "counts", tmp_path / "report"
    generate(p, 2)
    before = {k: digest(k) for k in p.iterdir()}
    args = ["--input-dir", str(p), "--config", str(p / "qc_config.json"), "--output-dir", str(out)]
    cli.run(args)
    assert before == {k: digest(k) for k in p.iterdir()}
    assert len(json.loads((out / "run_parameters.json").read_text())["sections"]) == 5
    with zipfile.ZipFile(tmp_path / "report-review.zip") as z:
        assert z.testzip() is None and b"__DATA__" not in z.read("index.html")
        assert not any(name.endswith(("_counts.csv", ".gz")) for name in z.namelist())
    assert len(pd.read_csv(out / "05_controls/discrimination.csv")) == 6
    assert len(pd.read_csv(out / "04_synonyms/variation.csv.gz")) == 36
    with pytest.raises(ValueError, match="fresh"):
        cli.run(args)
