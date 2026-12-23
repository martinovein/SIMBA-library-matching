"""Create independent synthetic experiments for both entry points."""
import gzip
from pathlib import Path
import zipfile

from openpyxl import Workbook

LEFT = "A" * 10 + "TCAGCCTCTTCATCTGGC"
RIGHT = "GGTGGAGGATCCGGAGG" + "T" * 11
A = "TATGCAGCCTCTTCATCTGGC"
B = RIGHT[:17]
DNA = ["GCT" * 17 + codon for codon in ("GCT", "GCA", "GCC")] + ["TTC" * 18]


def record(dna, quality=None):
    seq = A + dna + B
    return f"@synthetic\n{seq}\n+\n{quality or 'I' * len(seq)}\n".encode()


def archive(folder, conditions):
    with zipfile.ZipFile(folder / "reads.zip", "x") as z:
        for name, reads in conditions.items():
            z.writestr(f"nested: synthetic/{name}.fastqsanger.gz", gzip.compress(reads, mtime=0))


def classic(folder):
    folder.mkdir(parents=True)
    wb = Workbook()
    ws = wb.active
    ws.title = "Sheet1"
    ws.append(["Name", "Full sequence", "group"])
    for i, dna in enumerate(DNA):
        peptide = "a" + "A" * 17 if i < 3 else "F" * 18
        ws.append([f"{peptide}-{i % 3 + 1}", LEFT + dna + RIGHT, "synthetic"])
    wb.save(folder / "library-description-classic.xlsx")
    archive(folder, {"sample_1-t0": record(DNA[0]) * 2 + record(DNA[1]) + record("C" * 54),
                     "sample_2-t0": record(DNA[3]) + record(DNA[2])})


def nnk(folder):
    folder.mkdir(parents=True)
    wb = Workbook()
    ws = wb.active
    ws.title = "NNK_library"
    ws.append(["parent_id", "oligo_id", "wt_peptide_aa", "wt_coding_dna", "nnk_coding_pattern",
               "randomized_position_aa", "fixed_5prime_sequence", "fixed_3prime_sequence"])
    ws.append(["P", "P-WT", "AA", "GCTGCT", "GCTGCT", "WT", LEFT, RIGHT])
    ws.append(["P", "P-1", "AA", "GCTGCT", "NNKGCT", 1, LEFT, RIGHT])
    ws = wb.create_sheet("Fixed_controls")
    ws.append(["control_id", "control_type", "peptide_aa", "coding_dna", "fixed_5prime_sequence",
               "fixed_3prime_sequence", "expected_function"])
    ws.append(["fixed", "negative", "F", "TTC", LEFT, RIGHT, "synthetic"])
    ws = wb.create_sheet("Samples")
    ws.append(["fastq_filename", "sample_id", "replicate", "bait", "time_hours", "is_common_input"])
    ws.append(["sample.fastqsanger.gz", "sample", "rep1", "synthetic", 0, False])
    wb.save(folder / "library-description-NNK.xlsx")
    archive(folder, {"sample": record("GCTGCT") * 2 + record("TTC")})


def pooled(folder, fasta=False):
    """Technical lanes sharing sample identities with the synthetic archive."""
    if fasta:
        (folder / "barcodes.fasta").write_text(
            ">sample_1-t0\n^ACGTACGT...AGACCT\n>sample_2-t0\n^ACGTACGT...CGTACA\n", encoding="ascii")
    else:
        (folder / "barcodes.csv").write_text(
            "condition,forward,reverse\nsample_1-t0,ACGTACGT,AGACCT\nsample_2-t0,ACGTACGT,CGTACA\n",
            encoding="ascii")
    for lane, reads in enumerate([[(0, DNA[0]), (1, DNA[3]), (0, "C"*54)],
                                  [(0, DNA[0]), (0, DNA[1]), (1, DNA[2])]], 1):
        with gzip.open(folder / f"lane {lane}.fastq.gz", "xt") as fh:
            for index, dna in reads:
                seq = "ACGTACGT" + A + dna + B + ("AGACCT", "CGTACA")[index] + "AGATCG"
                fh.write(f"@synthetic\n{seq}\n+\n{'I' * len(seq)}\n")


if __name__ == "__main__":
    classic(Path("tmp/classic/demo"))
    pooled(Path("tmp/classic/demo"), fasta=True)
    nnk(Path("tmp/NNK/demo"))
