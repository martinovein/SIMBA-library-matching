import sys
from pathlib import Path
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from shared import barcodes, concordance, technical


@pytest.mark.parametrize("ext,body", [
    ("fasta", ">alpha 1_A-t0\n^ATCG...\nGCAA\n"),
    ("fa", ">alpha 1_A-t0\n^ATCG...GCAA\n"),
    ("tsv", "condition\tforward\treverse\nalpha 1_A-t0\tATCG\tGCAA\n"),
    ("csv", "condition,forward,reverse\nalpha 1_A-t0,ATCG,GCAA\n")])
def test_formats(tmp_path, ext, body):
    path = tmp_path / ("links." + ext)
    path.write_text(body)
    names, lookup = barcodes.load(barcodes.discover(tmp_path))
    assert names == ["alpha 1_A-t0"]
    assert barcodes.assign("ATCGTTAGGCAATTT", lookup, "TTAG")[1] == "assigned"
    assert barcodes.assign("ATCGTTAGTTGCTTT", lookup, "TTAG")[1] == "unassigned"
    assert barcodes.assign("AATCGTTAGGCAATTT", lookup, "TTAG")[1] == "unassigned"


@pytest.mark.parametrize("bad", ["", "^AC...TT", ">X\n", ">X\n^AN...TT", ">X\nAC...TT",
                                 ">X\n^AC...TT$", ">X\n^AC..TT", ">X\n^AC...TT\n>X\n^AG...TT"])
def test_malformed(tmp_path, bad):
    path = tmp_path / "test.fa"
    path.write_text(bad)
    with pytest.raises(ValueError):
        barcodes.load(path)


def test_duplicate_pairs_and_discovery(tmp_path):
    a = tmp_path / "one.fa"
    a.write_text(">one\n^AC...GT\n>two\n^AC...GT\n")
    names, lookup = barcodes.load(a)
    assert barcodes.validation(names, lookup)["duplicate_pairs"] == [["one", "two"]]
    assert barcodes.assign("ACAAAGT", lookup, "AAA")[1] == "ambiguous"
    (tmp_path / "other.fasta").write_text(a.read_text())
    with pytest.raises(ValueError, match="--barcodes"):
        barcodes.discover(tmp_path)


def test_outcomes():
    assert concordance.assignment(None, "b", observed=False) == "unable_to_compare"
    assert concordance.assignment("a", "b") == "different"
    assert concordance.assignment(None, None, ambiguous=True) == "ambiguous"
    assert concordance.contribution(("a", "x"), ("b", "x")) == "different_condition"
    assert concordance.contribution(("a", "x"), ("b", "y")) == "different_peptide"
    assert concordance.contribution(None, None) == "neither_matched"
    assert concordance.contribution(None, ("a", "x")) == "recovered"
    assert concordance.contribution(("a", "x"), None) == "lost"


def test_reconciliation():
    from collections import Counter
    m = concordance.compare(Counter(x=5), Counter(x=3, y=2), 10000)
    assert m["absolute_difference"] == 4 and m["weighted_agreement"] == .6
    with pytest.raises(ValueError):
        technical.breakdown(dict(unrecognized=1))


def test_verified_export_and_tamper(tmp_path):
    import count_classic_fastq as cli
    from examples import generate
    from verify_counts import verify
    root = tmp_path / "classic" / "example"
    generate.classic(root)
    generate.pooled(root, fasta=True)
    split, raw = tmp_path / "split", tmp_path / "raw"
    base = ["--experiment-dir", str(root), "--threads", "1", "--output-dir"]
    assert cli.main(base + [str(split)]) == 0
    assert cli.main(base + [str(raw), "--pooled-raw", "--insert-length", "54"]) == 0
    result = verify(raw, tmp_path / "verify", split)
    assert result["peptide"]["weighted_agreement"] == 1
    assert result["dna"]["absolute_difference"] == 0
    assert result["combined"]["matched"] == 5
    assert (raw / "barcode_validation.json").is_file()
    file = raw / "peptide_counts.csv"
    file.write_text(file.read_text().replace(",3,1.0,", ",4,1.0,"))
    with pytest.raises(ValueError):
        verify(raw, tmp_path / "broken")


def test_paired_subset_only_counts_observable_ids(tmp_path):
    import gzip
    import zipfile
    from argparse import Namespace
    from examples import generate
    from compare_read_ids import compare
    import json
    root = tmp_path / "classic" / "case"
    generate.classic(root)
    generate.pooled(root, fasta=True)
    raw = root / "unique.fastq.gz"
    reads = gzip.decompress((root / "lane 1.fastq.gz").read_bytes()).splitlines(True)
    reads[4] = b"@second\n"
    reads[8] = b"@third\n"
    raw.write_bytes(gzip.compress(b"".join(reads)))
    archive = root / "old.zip"
    with zipfile.ZipFile(archive, "w") as z:
        z.writestr("a/sample_1-t0.fastqsanger.gz", gzip.compress(generate.record(generate.DNA[0])))
        z.writestr("a/sample_2-t0.fastqsanger.gz", gzip.compress(
            generate.record(generate.DNA[3]).replace(b"@synthetic", b"@second")))
    out = tmp_path / "paired"
    compare(Namespace(experiment_dir=root, barcodes=None, workbook=None, insert_length=54,
                      raw_file=raw, archive=archive, skip=0, limit=3, member_limit=2, output_dir=out))
    report = json.loads((out / "comparison.json").read_text())
    assert report["assignments"] == {"same": 2, "unable_to_compare": 1}
    assert report["paired_effects"]["same"] == {"same_cell": 2}
