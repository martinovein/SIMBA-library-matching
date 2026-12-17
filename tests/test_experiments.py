import csv
import gzip
import json
from pathlib import Path
import sys
import zipfile

import pytest
from openpyxl import load_workbook

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from examples import generate as demo
import count_classic_fastq as classic
import count_nnk_fastq as nnk
from shared.fastq_io import discover
from shared.reference import load_classic
from shared.counting import Unexpected


@pytest.fixture
def experiment(tmp_path):
    root = tmp_path / "classic" / "new-study"
    demo.classic(root)
    return root


def run(root, out, *options):
    return classic.main(["--experiment-dir", str(root), "--output-dir", str(out), *options])


def read(path):
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def summary(out):
    return json.loads((out / "run_summary.json").read_text())


def test_complete_experiment(experiment, tmp_path):
    out = tmp_path / "out"
    assert run(experiment, out, "--dry-run") == 0
    assert not out.exists()
    assert run(experiment, out, "--threads", "2") == 0
    dna = read(out / "dna_counts.csv")
    pep = read(out / "peptide_counts.csv")
    assert [int(r["read_count"]) for r in dna] == [2, 1, 0, 0, 0, 0, 1, 1]
    assert [int(r["read_count"]) for r in pep] == [3, 0, 1, 1]
    assert [r["detected_synonym_count"] for r in pep] == ["2", "0", "1", "1"]
    assert pep[0]["peptide_id"].startswith("a") and pep[0]["annotation_group"] == "synthetic"
    assert float(dna[0]["read_frequency"]) == pytest.approx(2/3)
    for table in (dna, pep):
        for condition in ("sample_1-t0", "sample_2-t0"):
            assert sum(float(r["read_frequency"]) for r in table if r["condition"] == condition) == pytest.approx(1)
    assert len(read(out / "reference_library.csv")) == 4
    assert read(out / "condition_qc.csv")[0]["zero_count_dna_count"] == "2"
    assert "Insert_lengths" in load_workbook(out / "QC_report.xlsx", read_only=True).sheetnames
    assert not (out / "enrich2").exists()
    assert run(experiment, out) == 1
    extracted = tmp_path / "extracted" / "deep"
    extracted.mkdir(parents=True)
    with zipfile.ZipFile(experiment / "reads.zip") as archive:
        for name in archive.namelist():
            (extracted / Path(name).name).write_bytes(archive.read(name))
    other = tmp_path / "other"
    assert run(experiment, other, "--threads", "1", "--data-dir", str(extracted.parent)) == 0
    for name in ("dna_counts.csv", "peptide_counts.csv", "unexpected_sequences.csv"):
        assert (other / name).read_bytes() == (out / name).read_bytes()


def test_filtering_no_hits_and_top_n(experiment, tmp_path):
    out = tmp_path / "out"
    dna = demo.DNA[0]
    reads = (demo.record(dna[:-1]) + demo.record(dna).replace(demo.A.encode(), b"C" * 21)
             + demo.record(dna, "!" * 92) + demo.record("N" + dna[1:])
             + demo.record("C" * 54) * 2 + demo.record("A" * 54))
    (experiment / "reads.zip").unlink()
    demo.archive(experiment, {"keep.This_name-1": reads})
    assert run(experiment, out, "--unexpected-top-n", "1") == 0
    qc = read(out / "condition_qc.csv")[0]
    assert qc["condition"] == "keep.This_name-1"
    assert qc["qc_flags"] == "NO_MATCHED_READS"
    assert [qc[k + "_reads"] for k in ("total", "unexpected_length", "missing_anchor",
                                       "low_quality", "ambiguous_nucleotide", "unmatched")] == ["7","1","1","1","1","3"]
    for file in ("dna_counts.csv", "peptide_counts.csv"):
        assert all(r["read_frequency"] == "NA" for r in read(out / file))
    unexpected = read(out / "unexpected_sequences.csv")
    assert len(unexpected) == 1 and unexpected[0]["read_count"] == "2"
    assert float(unexpected[0]["unmatched_frequency"]) == pytest.approx(2/3)


@pytest.mark.parametrize("column,value,error", [
    ("A2", None, "Name"), ("B2", None, "Full sequence"), ("A3", "a"+"A"*17+"-1", "duplicate"),
    ("B3", demo.LEFT + demo.DNA[0] + demo.RIGHT, "Ambiguous"),
    ("A2", "M"*18+"-1", "translation")])
def test_bad_workbook(experiment, column, value, error):
    path = next(experiment.glob("*.xlsx"))
    book = load_workbook(path)
    book.active[column] = value
    book.save(path)
    with pytest.raises(ValueError, match=error):
        load_classic(path, None, None)


def test_same_amino_acids_separate_groups(experiment):
    path = next(experiment.glob("*.xlsx"))
    book = load_workbook(path)
    book.active.append(["A"*18+"-1", demo.LEFT + "GCG"*18 + demo.RIGHT])
    book.save(path)
    bundle = load_classic(path, None, None)
    assert len(bundle.groups) == 3 and len(bundle.warnings) == 2


@pytest.mark.parametrize("payload", [gzip.compress(b""), b"corrupt", gzip.compress(b"@read\nAAA\n+\n"),
                                     gzip.compress(demo.record(demo.DNA[0]))[:-5]])
def test_failed_condition(experiment, tmp_path, payload):
    out = tmp_path / "out"
    with zipfile.ZipFile(experiment / "reads.zip", "a") as z:
        z.writestr("run/bad.fastqsanger.gz", payload)
    assert run(experiment, out, "--threads", "1") == 1
    assert summary(out)["failed_conditions"] == 1
    assert len(list((out / "checkpoints").glob("*.json"))) == 2
    assert not (out / "dna_counts.csv").exists()
    assert run(experiment, out, "--resume") == 1
    assert summary(out)["reused_conditions"] == 2


def test_resume_validation_isolation(experiment, tmp_path):
    out = tmp_path / "out"
    assert run(experiment, out) == 0
    cp = next((out / "checkpoints").glob("*.json"))
    cp.unlink()
    assert run(experiment, out, "--resume") == 0
    assert summary(out)["reused_conditions"] == 1
    assert run(experiment, out, "--resume", "--min-base-quality", "15") == 1
    assert run(experiment, out, "--max-reads-per-file", "1") == 0
    assert summary(out / "validation" / "first-1")["status"] == "validation_complete"
    assert summary(out)["status"] == "complete"
    (experiment / "reads.zip").touch()
    assert run(experiment, out, "--resume") == 1


def test_independent_experiments_and_duplicates(experiment, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    second = experiment.parent / "other"
    demo.classic(second)
    for root in (experiment, second):
        assert classic.main(["--experiment-dir", str(root), "--threads", "1"]) == 0
        assert read(Path("outputs/classic") / root.name / "dna_counts.csv")[0]["experiment"] == root.name
    with zipfile.ZipFile(second / "reads.zip", "a") as z:
        z.writestr("other/sample_1-t0.fastqsanger.gz", b"")
    with pytest.raises(ValueError, match="duplicate"):
        discover(second)


def test_nnk_legacy_and_archive(tmp_path):
    root = tmp_path / "NNK" / "future"
    demo.nnk(root)
    out = tmp_path / "new"
    assert nnk.main(["--experiment-dir", str(root), "--output-dir", str(out)]) == 0
    totals = summary(out)["category_totals"]
    assert totals["mapped_nnk"] == 2 and totals["mapped_control"] == 1
    assert (out / "enrich2/P/sample.tsv").exists()
    with zipfile.ZipFile(root / "reads.zip") as z:
        (root / "sample.fastqsanger.gz").write_bytes(z.read(z.namelist()[0]))
    old = tmp_path / "legacy"
    assert nnk.main(["--workbook", str(next(root.glob("*.xlsx"))), "--data-dir", str(root),
                     "--output-dir", str(old)]) == 0
    for kind in ("dna", "protein", "fixed_control"):
        file = kind + "_counts_long.tsv"
        assert (old / file).read_bytes() == (out / file).read_bytes()


def test_spill_exact_ranking():
    unexpected = Unexpected()
    result = nnk.SampleResult(None, 0)
    unexpected.add("AAA", "forward")
    unexpected.flush()
    unexpected.add("AAA", "reverse_complement")
    unexpected.add("CCC", "forward")
    unexpected.collect(result, 1)
    unexpected.db.close()
    assert result.unexpected == {"AAA": 2}


def test_changed_book_and_force_protection(experiment, tmp_path):
    out = tmp_path / "out"
    assert run(experiment, out, "--threads", "1") == 0
    book = next(experiment.glob("*.xlsx"))
    wb = load_workbook(book)
    wb.active["C2"] = "changed"
    wb.save(book)
    assert run(experiment, out, "--resume") == 1
    assert run(experiment, out, "--force", "--threads", "1") == 0
    assert (next(tmp_path.glob("out.previous-*")) / "run_summary.json").is_file()
    assert run(experiment, experiment, "--force") == 1
    assert book.exists()


def test_selection_and_override(experiment, tmp_path):
    out = tmp_path / "out"
    path = next(experiment.glob("*.xlsx"))
    (experiment / "extra.xlsx").write_bytes(path.read_bytes())
    assert run(experiment, out, "--dry-run") == 1
    (experiment / "copy.zip").write_bytes((experiment / "reads.zip").read_bytes())
    assert run(experiment, out, "--workbook", str(path), "--dry-run") == 1
    (experiment / "sample.fastqsanger.gz").write_bytes(b"corrupt")
    assert run(experiment, out, "--workbook", str(path), "--archive",
               str(experiment / "reads.zip"), "--dry-run") == 0


def test_reverse_overhang_and_ambiguous_anchors(experiment, tmp_path):
    out = tmp_path / "out"
    dna = demo.DNA[0]
    seq = demo.A + dna + demo.B
    reads = b""
    for strand in [nnk.reverse_complement(seq), "A" + seq + "TT", demo.A + seq]:
        reads += f"@read\n{strand}\n+\n{'I' * len(strand)}\n".encode()
    (experiment / "reads.zip").unlink()
    demo.archive(experiment, {"condition": reads})
    assert run(experiment, out) == 0
    qc = read(out / "condition_qc.csv")[0]
    assert qc["matched_reads"] == "2"
    assert qc["reverse_complement_reads"] == qc["reads_with_external_bases"] == "1"
    assert qc["ambiguous_extraction_reads"] == "1"
