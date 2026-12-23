import csv
import gzip
import json
from pathlib import Path
import shutil
import sys
import zipfile

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from examples import generate as demo
import count_classic_fastq as classic
import count_nnk_fastq as nnk


@pytest.fixture
def study(tmp_path):
    folder = tmp_path / "classic" / "mixed inputs"
    demo.classic(folder)
    demo.pooled(folder)
    return folder


def run(folder, out, *options, script=classic):
    return script.main(["--experiment-dir", str(folder), "--output-dir", str(out),
                        "--threads", "1", *map(str, options)])


def table(out, name):
    with (out / f"{name}.csv").open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


RAW = ("--pooled-raw", "--insert-length", "54")


def test_pooled_two_lanes_and_defaults(study, tmp_path):
    split, raw = tmp_path / "split", tmp_path / "raw"
    assert run(study, split) == 0
    assert run(study, raw, *RAW, "--threads", 2) == 0
    for name in ("dna_counts", "peptide_counts"):
        assert table(split, name) == table(raw, name)
    assert [r["assigned_reads"] for r in table(raw, "barcode_coverage")] == ["4", "2"]
    assert [r["assigned"] for r in table(raw, "condition_input_qc")] == ["2", "2", "1", "1"]
    assert table(split, "read_accounting")[-1]["raw_reads"] == "NA"
    assert table(raw, "read_accounting")[-1]["raw_reads"] == "6"
    assert run(study, raw, *RAW, "--resume") == 0
    assert json.loads((raw / "run_summary.json").read_text())["reused_conditions"] == 2


def test_absolute_paths_single_input_and_duplicate(study, tmp_path):
    external = tmp_path / "elsewhere with spaces"
    external.mkdir()
    raw, book, codes = [Path(shutil.move(p, external)) for p in
                        (study / "lane 1.fastq.gz", next(study.glob("*.xlsx")), study / "barcodes.csv")]
    opts = (*RAW, "--raw-file", raw, "--workbook", book, "--barcodes", codes)
    out = tmp_path / "one"
    assert run(study, out, *opts) == 0
    assert table(out, "read_accounting")[-1]["assigned"] == "3"
    assert run(study, tmp_path / "dup", *opts, "--raw-file", raw) == 1
    assert run(study, tmp_path / "dup", *opts, "--raw-file",
               shutil.copy(raw, external / "copy.fastq.gz")) == 1


def test_archive_lanes_same_conditions(study, tmp_path):
    more = study / "a second.zip"
    with zipfile.ZipFile(more, "w") as archive:
        for i in (1, 2):
            archive.writestr(f"inner/sample_{i}-t0.fastqsanger.gz", gzip.compress(demo.record(demo.DNA[i])))
    out = tmp_path / "joint"
    assert run(study, out) == 0
    assert [r["assigned"] for r in table(out, "read_accounting")] == ["2", "6", "8"]
    assert [r["condition"] for r in table(out, "barcode_coverage")] == ["sample_1-t0", "sample_2-t0"]
    separate = []
    for i, path in enumerate([more, study / "reads.zip"]):
        dest = tmp_path / str(i)
        assert run(study, dest, "--archive", path) == 0
        separate.append(table(dest, "dna_counts"))
    for a, b, joint in zip(*separate, table(out, "dna_counts")):
        assert int(a["read_count"]) + int(b["read_count"]) == int(joint["read_count"])
    assert run(study, tmp_path / "duplicate", "--archive", more, "--archive", more) == 1


def raw_record(dna, forward="ACGTACGT", reverse="AGACCT"):
    seq = forward + demo.A + dna + demo.B + reverse + "GATTACA"
    return f"@read\n{seq}\n+\n{'I'*len(seq)}\n".encode()


def test_length_required_and_suggestion(study, tmp_path, capsys):
    out = tmp_path / "unused"
    with pytest.raises(SystemExit):
        run(study, out, "--pooled-raw")
    assert "--suggest-read-length" in capsys.readouterr().err
    (study / "lane 1.fastq.gz").write_bytes(gzip.compress(raw_record("A"*53)*3))
    assert run(study, out, "--pooled-raw", "--suggest-read-length") == 0
    data = json.loads(capsys.readouterr().out)
    assert data["combined"]["suggested_insert_length"] is None
    assert "inputs disagree" in data["combined"]["warnings"]
    assert data["inputs"]["lane 2.fastq.gz"]["suggested_insert_length"] == 54
    assert not out.exists()


def test_coverage_filters_and_accounting(study, tmp_path):
    with (study / "barcodes.csv").open("a") as f:
        f.write("absent,CCCCCCCC,CCCCCC\namb1,AAAAAAAA,AGACCT\namb2,AAAAAAAA,AGACCT\n")
    lane = study / "lane 1.fastq.gz"
    dna = demo.DNA[0]
    lane.write_bytes(gzip.compress(raw_record(dna)*99 + raw_record(dna[:-1]) +
                                   raw_record("C"*54, reverse="CGTACA") +
                                   raw_record(dna, "AAAAAAAA") + raw_record(dna, "GGGGGGGG")))
    out = tmp_path / "results"
    assert run(study, out, *RAW, "--raw-file", lane) == 0
    rows = table(out, "barcode_coverage")
    assert rows[1]["status"] == "WARNING" and rows[1]["fold_below_best"] == "100.0"
    assert rows[-1]["assigned_reads"] == "0"
    r = table(out, "read_accounting")[-1]
    assert [int(r[k]) for k in ("raw_reads", "assigned", "unassigned", "ambiguous_assignment",
                                "unexpected_length", "reaching_lookup", "matched", "unmatched")] == [
                                    103, 101, 1, 1, 1, 100, 99, 1]
    other = tmp_path / "relaxed"
    assert run(study, other, *RAW, "--raw-file", lane, "--coverage-fold", 101) == 0
    assert table(other, "barcode_coverage")[1]["status"] == "PASS"


def test_entirely_unassigned(study, tmp_path):
    lane = study / "lane 1.fastq.gz"
    lane.write_bytes(gzip.compress(raw_record(demo.DNA[0], "AAAAAAAA")))
    out = tmp_path / "none"
    assert run(study, out, *RAW, "--raw-file", lane) == 0
    assert all(r["assigned_fraction"] == "NA" and r["status"] == "WARNING"
               for r in table(out, "barcode_coverage"))
    assert all(r["read_frequency"] == "NA" for r in table(out, "peptide_counts"))


def test_nnk_raw_controls(tmp_path):
    root = tmp_path / "NNK" / "study"
    demo.nnk(root)
    (root / "barcodes.csv").write_text("condition,forward,reverse\nsample,ACGTACGT,AGACCT\n")
    (root / "lane.fastq.gz").write_bytes(gzip.compress(raw_record("GCTGCT") + raw_record("TTC")))
    out = tmp_path / "results-nnk"
    assert run(root, out, "--pooled-raw", "--insert-length", "6", "--insert-length", "3", script=nnk) == 0
    assert table(out, "read_accounting")[-1]["matched"] == "2"


def test_interrupted_lane_resume_preserves_unexpected(study, tmp_path, monkeypatch):
    from shared import pooled
    out = tmp_path / "interrupted"
    original = pooled.batches

    def interrupt(source, limit):
        if source.filename.startswith("lane 2"):
            raise KeyboardInterrupt
        return original(source, limit)

    monkeypatch.setattr(pooled, "batches", interrupt)
    assert run(study, out, *RAW) == 130
    assert (out / "checkpoints/pooled.sqlite").exists()

    def second_only(source, limit):
        assert source.filename.startswith("lane 2")
        return original(source, limit)

    monkeypatch.setattr(pooled, "batches", second_only)
    assert run(study, out, *RAW, "--resume") == 0
    assert table(out, "unexpected_sequences")[0]["read_count"] == "1"
    assert table(out, "read_accounting")[-1]["matched"] == "5"
    assert run(study, out, *RAW, "--resume", "--coverage-fold", "10") == 1


def test_absent_expected_split_member(study, tmp_path):
    import xml.etree.ElementTree as ET
    with (study / "barcodes.csv").open("a") as f:
        f.write("absent,CCCCCCCC,CCCCCC\n")
    out = tmp_path / "expected"
    assert run(study, out, "--barcodes", study / "barcodes.csv") == 0
    assert table(out, "barcode_coverage")[-1]["assigned_reads"] == "0"
    assert table(out, "condition_input_qc")[0]["assigned"] == "0"
    ET.parse(out / "barcode_coverage.svg")


def test_raw_without_metadata_can_only_suggest(study, tmp_path):
    (study / "barcodes.csv").unlink()
    next(study.glob("*.xlsx")).unlink()
    out = tmp_path / "missing"
    assert run(study, out, "--pooled-raw", "--suggest-read-length") == 0
    assert run(study, out, *RAW) == 1
    assert not out.exists()


def test_construct_workbook_with_auxiliary_headers(study, tmp_path):
    from openpyxl import Workbook
    path = next(study.glob("*.xlsx"))
    book = Workbook()
    sheet = book.active
    sheet.append([None, None, "Block A", "Block B"])
    sheet.append(["Name", "Full construct", "length", "length"])
    for i, dna in enumerate(demo.DNA[:3], 1):
        sheet.append([f"synthetic_variant_opt{i}", demo.LEFT + dna + demo.RIGHT])
    book.save(path)
    out = tmp_path / "construct"
    assert run(study, out, *RAW) == 0
    reference = table(out, "reference_library")
    assert len(reference) == 3 and reference[0]["source_row"] == "3"
    assert reference[0]["Full construct"] == demo.LEFT + demo.DNA[0] + demo.RIGHT
    assert reference[0]["amino_acid_sequence"] == "A" * 18
    assert table(out, "peptide_counts")[0]["peptide_id"] == "synthetic_variant"
    sheet["B4"] = demo.LEFT + demo.DNA[3] + demo.RIGHT
    book.save(path)
    assert run(study, tmp_path / "invalid", *RAW) == 1
