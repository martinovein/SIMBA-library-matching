# SIMBA library matching and read quantification

Count demultiplexed single-end FASTQ reads against a reference workbook. The
classic workflow quantifies predefined DNA sequences and groups their counts
by original peptide entry. The NNK workflow expands single randomized codons
and counts variants and fixed controls. Both strict workflows use exact DNA
matching. This project stops at counts, within-condition frequencies and QC.

## Install and reproduce the examples

Use Python 3.10+ and PowerShell from the repository root. The requirements
install openpyxl for Excel and pytest for testing. ZIP, gzip and SQLite support
come from Python.

```powershell
python -m venv .venv
$py = ".\.venv\Scripts\python.exe"
& $py -m pip install -r requirements.txt
& $py -m pytest -q
& $py examples/generate.py
& $py scripts/count_classic_fastq.py --experiment-dir tmp/classic/demo --dry-run
& $py scripts/count_classic_fastq.py --experiment-dir tmp/classic/demo
& $py scripts/count_nnk_fastq.py --experiment-dir tmp/NNK/demo
```

The generator creates two fresh workbooks and nested ZIP/gzip datasets under
`tmp/`. Run it once per fresh workspace. It refuses to replace existing
example directories. The synthetic classic library intentionally includes a
one-synonym entry to demonstrate the warning.

| Example condition | DNA counts in workbook order | Peptide counts | Matched / total |
|---|---|---|---|
| classic sample_1-t0 | 2, 1, 0, 0 | 3, 0 | 3 / 4 |
| classic sample_2-t0 | 0, 0, 1, 1 | 1, 1 | 2 / 2 |
| NNK sample | 2 wild type and 1 control | Separate variant and control tables | 3 / 3 |

The first classic condition has DNA frequencies 2/3, 1/3, 0 and 0. Check
`outputs/classic/demo/` and `outputs/NNK/demo/`. The scripts share input,
extraction, counting, checkpoint and reporting code in `scripts/shared/`.
Tests in `tests/` use generated data only.

## Add an experiment

Create an arbitrary experiment directory immediately under `classic/` or
`NNK/`. Give each experiment its own Excel workbook and one sequencing source.

```text
data/
  classic/study-A/
    library-description-classic.xlsx
    reads.zip
  NNK/study-B/
    library-description-NNK.xlsx
    reads/
      sample.fastqsanger.gz
```

```powershell
& $py scripts/count_classic_fastq.py --experiment-dir data/classic/study-A --dry-run
& $py scripts/count_classic_fastq.py --experiment-dir data/classic/study-A --max-reads-per-file 1000 --threads 4
& $py scripts/count_classic_fastq.py --experiment-dir data/classic/study-A --threads 8
& $py scripts/count_nnk_fastq.py --experiment-dir data/NNK/study-B
```

The script checks its library design against the parent directory. The experiment
is the directory basename. Each gzip file holds one condition identified by
removing exactly `.fastqsanger.gz` from its basename. Punctuation and case are
preserved. Duplicate conditions within an experiment, including Windows case
collisions, are errors. Different experiments may use identical condition names.

Discovery searches the experiment root for a workbook and a ZIP, and searches
recursively for extracted FASTQs. ZIP members stream directly through gzip.
Internal folder names may differ from the archive stem. Unrelated archive files
are ignored with warnings. Use explicit overrides for multiple candidates.
Choose either archived or extracted input. Never combine both in one run.

Keep private inputs under `data/` and results under `outputs/`. Both are ignored
by Git. Treat custom output paths, logs and checkpoints as private too.

### Workbook formats

**Classic.** Exactly one sheet must have the headers `Name` and `Full sequence`.
Each name is a peptide sequence followed by a hyphen and a positive synonym
number, for example `aAAAAAAAAAAAAAAAAA-1`. The original case-sensitive prefix
identifies the peptide. The uppercase sequence validates translation. Each
oligonucleotide must contain two conserved 28-base flanks surrounding its
coding DNA (54 bases for an 18-residue peptide). Both flanks must be consistent
within the workbook. Additional named columns are retained with an
`annotation_` prefix. Synonym sets other than 1, 2, 3 are flagged and counted.
Missing values in required columns, duplicate names, translation errors and
ambiguous coding DNA mappings stop the run before counting. Supply a resolved
reference to continue. Identical translated peptides with distinct original
identifiers remain separate.

**NNK.** Supply the following worksheets and named fields. Save recalculated
formula values in Excel before use.

| Sheet | Fields |
|---|---|
| NNK_library | parent_id, oligo_id, wt_peptide_aa, wt_coding_dna, nnk_coding_pattern, randomized_position_aa, fixed_5prime_sequence, fixed_3prime_sequence |
| Fixed_controls | control_id, control_type, peptide_aa, coding_dna, fixed_5prime_sequence, fixed_3prime_sequence, expected_function |
| Samples | fastq_filename, sample_id, replicate, bait, time_hours, is_common_input |

Every FASTQ must join uniquely to the Samples manifest by exact filename.
Use a boolean common-input flag. A common input can have a nonnumeric time.
Each randomized oligo has one aligned NNK codon at its one-based amino acid
position. Expansion gives 32 codons. Repeated wild-type DNA within one parent
retains its design aliases and receives a single count. Cross-parent and
control DNA collisions are errors.

Legacy NNK invocation remains available for an explicit workbook and folder.

```powershell
& $py scripts/count_nnk_fastq.py --workbook library-description.xlsx --data-dir data --output-dir outputs/nnk_counting --threads 8
```

### Options and recovery

| Option | Meaning |
|---|---|
| `--experiment-dir` | Required for classic. Enables directory resolution for NNK |
| `--workbook`, `--archive`, `--data-dir` | Override the workbook or select one sequencing source |
| `--output-dir` | Override the production destination |
| `--threads` | Worker processes, 8 by default in directory mode and 1 in legacy mode |
| `--min-base-quality` | Minimum Phred+33 score at every coding base, default 20 |
| `--min-mean-quality` | Optional additional coding-region mean threshold |
| `--anchor5`, `--anchor3` | Exact retained anchors in forward orientation, each at least 12 ACGT bases |
| `--unexpected-top-n` | Exact unmatched sequence ranking per condition, default 100. Zero suppresses rows |
| `--dry-run` | Validate workbook, discovery and up to 100 records per condition without writing results |
| `--max-reads-per-file N` | Count only the first N records, in a separate validation tree |
| `--resume` | Reuse completed compatible condition checkpoints |
| `--force` | Preserve a managed previous run in a timestamped sibling directory and start fresh |
| `--verbose` | Include diagnostic tracebacks |
| NNK only | `--max-n` defaults to 0. Existing QC thresholds `--qc-min-mapping-rate` and `--qc-min-replicate-corr` remain available |

Production runs write to `outputs/<design>/<experiment>/`. Limited runs write to
`outputs/validation/<design>/<experiment>/first-N/` or to
`<custom-output>/validation/first-N/`. Their summary status is
`validation_complete`. Only a production summary with `status=complete`
indicates a complete experiment. A prefix check cannot certify the rest of a
gzip stream. Benchmark several worker counts on a representative read limit.
Process startup can dominate short runs.

After interruption, repeat the same command with `--resume`. Changing worker
count is safe. Run settings include the workbook SHA-256, software versions,
source filenames, sizes and timestamps, ZIP member names and CRCs, anchor and
quality settings, lengths and reporting limits. A changed signature prevents
reuse. Extracted files are identified by metadata, so use a fresh output after
replacing their content even if the size and timestamp were preserved.
Use a new output directory for older pipeline versions or changed settings.
Do not run two jobs against the same output directory concurrently.

Empty or corrupt inputs and malformed four-line records fail the condition.
Review `run_summary.json`, the log and the failure listing in `condition_qc.csv`.
Valid completed checkpoints survive failures. Correct the source and use a
fresh destination if its identity changed. A dry run with no compatible inserts
indicates that the retained flanks or reference may need review.

## Exact extraction and QC

The default 5' anchor is `TATGCAGCCTCTTCATCTGGC` for the supported fixed
5' flank ending in `TCAGCCTCTTCATCTGGC`. Otherwise the last 21 bases are used.
The 3' anchor defaults to the first 17 bases of the right flank, commonly
`GGTGGAGGATCCGGAGG`. Confirm these for each new experiment using a dry run.
Both orientations are checked. Reverse reads also reverse quality coordinates.
Accept exactly one orientation with a single ordered pair. Ignore exterior bases
and extract the intervening DNA. Require a reference length divisible by three.
A 53-base insert is rejected even when both anchors are exact. No approximate
assignment, correction, abundance filtering or pseudocounts are applied.

Classic terminal categories in processing order are malformed records, missing
anchors, ambiguous extraction, unexpected length, non-ACGT coding bases, low
quality, ambiguous reference, unmatched and matched. Reference ambiguity is
blocked during validation, so successful runs have zero ambiguous reference
reads. NNK retains its existing combined low-quality and excess-N category.
Only eligible exact matches increment integer counts.

## Outputs

Classic CSVs carry `library_type` and `experiment`. Condition-specific tables
also carry `condition`.

| File | Contents |
|---|---|
| reference_library.csv | Original Name and Full sequence, source sheet and row, peptide_id, amino_acid_sequence, synonym_id, dna_sequence, dna_length, translated_sequence, expected_synonym_count, mapping and validation status, messages and annotations |
| dna_counts.csv | One row per reference per condition including zeros, original Name, peptide and synonym identifiers, amino acid and DNA sequences, read_count, read_frequency, mapping_status and annotations |
| peptide_counts.csv | Counts summed by peptide_id, sequence, expected and detected synonym counts, frequency and annotations shared across synonyms |
| condition_qc.csv | Filename, processing time and status, terminal classifications, cumulative diagnostics, matching fractions, expected, detected and zero-count entries, coverage and flags |
| unexpected_sequences.csv | Eligible unmatched DNA, length, integer count, fraction of all unmatched reads, reason, rank and reporting method |
| QC_report.xlsx | Depth, matching and coverage charts, reference validation, condition QC, full and insert lengths, detected synonyms, DNA count bins and up to 50,000 unexpected rows |

At both count levels, `read_frequency` is the row count divided by all uniquely
matched reads in the same condition. Both levels sum to one within floating
point tolerance. Zero counts have frequency zero when there are matches.
With no matches all frequencies are `NA` and QC flags `NO_MATCHED_READS`.

Terminal counts sum to total processed reads. Valid structure, extraction,
orientation, exterior bases, expected length and quality pass counts are
overlapping diagnostics. Overall matching divides matched reads by all records.
Filtered matching divides by quality-passing eligible reads. Coverage divides
positive-count entries by all expected entries at that level. Undefined
fractions use `NA`. Unexpected sequences are ranked by descending exact count
then DNA text. Temporary SQLite storage bounds the in-memory counter.
The reporting limit never changes primary counts.

NNK retains wide CSV and long TSV raw counts for DNA, proteins and fixed
controls, mapping annotations, validated manifest, unexpected_sequences.tsv,
QC workbook and Enrich2-oriented counts. Configurations for 32 and 44 hours
require the corresponding time points including 0, 20 and 32. Enrich2 parser
compatibility remains unverified. The separate historical tolerant script
is outside both strict workflows.

Both workflows write atomic condition checkpoints, `run_parameters.json`,
`run_summary.json` and a log (`run.log` for classic, `pipeline.log` for NNK).
The metadata records thresholds, input identities, versions, Git revision when
available, UTC timestamps, duration and condition outcomes.
