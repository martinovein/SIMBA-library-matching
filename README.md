# SIMBA library matching and read quantification

Count pooled or demultiplexed single-end FASTQ reads against a reference workbook. The
classic workflow quantifies predefined DNA sequences and groups their counts
by original peptide entry. The NNK workflow expands single randomized codons
and counts variants and fixed controls. Both strict workflows use exact DNA
matching. This project stops at counts, within-condition frequencies and QC.

## Experimental QC from completed classic counts

The separate experimental QC command (0.4.0) reads completed classic production
exports from the existing 0.3.1 counter. It never opens sequencing files.
NumPy and SciPy provide matrix algebra, rank statistics and clustering.
Pandas reads count tables in chunks. Matplotlib renders offline SVG and PNG
figures. Install them with the updated requirements. From a fresh checkout
with a Python 3.10+ virtual environment, run this synthetic PowerShell example.

```powershell
python -m pip install -r requirements.txt
python examples/generate_qc.py outputs/demo-counts
python scripts/experimental_qc.py --input-dir outputs/demo-counts --config outputs/demo-counts/qc_config.json --output-dir outputs/experimental-qc/demo
Start-Process outputs/experimental-qc/demo/index.html
python -m pytest -q
```

For private experiments, pass a completed classic output directory and a
private JSON design file. Keep both and all reports under ignored `outputs/`.
Use a new report directory for each run. The command refuses existing destinations
or review archives. An interrupted directory can be incomplete. Confirm that
`run_parameters.json` exists and the adjacent review ZIP opens successfully.

The six inputs are `run_parameters.json`, `run_summary.json`, `condition_qc.csv`,
`reference_library.csv`, `dna_counts.csv` and `peptide_counts.csv`. The loader
checks run identity and completion, positive depth, unique mappings, complete
count grids, normalized frequencies and exact aggregation per peptide and sample.
It hashes all six files before and after the analysis.

Use the generated example config as a template. Supply `experiment`, `input`,
`constructs`, `replicates` and ascending integer `times` to validate the full
experimental design. Omitted axes are inferred from observed combinations,
so completely absent levels cannot then be detected. The default condition
format is `North-REP1-T0`. An optional Python regular expression `pattern`
must match the entire name and capture named groups `construct`, `replicate`
and `time`. The input library has its own identifier and no experimental labels.
Set `references` to two distinct construct names in A, B order.
Each control specifies `name`, amino acid `sequence`, `role` (positive or
negative), optional plotting `color` and optional peptide `id` to disambiguate
identical sequences. Omitting references or controls skips that section.
Repeat `--skip` with similarity, replicates, references, synonyms or controls
to omit further sections. Core integrity checks always run.

The defaults are `--pseudocount 0.5 --min-t0 10 --min-dna-t0 10`.
See [definitions and limitations](scripts/qc/methods.md) for all transformations,
denominators and masks. Exploratory changes are paired within construct and
replicate. Matching labels between reference series do not prove experimental
pairing. Avoid using agreement with a component to validate a combined reference.
No sample is removed and no interaction score is computed.

Start with `index.html`. Use the plot selectors, hover over PCA points and filter
the summary tables. CSV files retain full precision. The five numbered folders
contain sample geometry and ordered distance matrices, replicate comparisons,
reference sensitivity, DNA consistency and control trajectories.
Each PCA has separate scores and compressed loadings. Large detail tables use
gzip. `SUMMARY.md`, `coverage.csv`, `sample_metadata.csv` and `run_parameters.json`
record the overview and provenance. The adjacent `-review.zip` contains the
offline site, figures and uncompressed summary exports, including private
identifiers. Extract it before opening. It omits original count tables and
compressed details. Keep it private.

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
& $py scripts/count_classic_fastq.py --experiment-dir tmp/classic/demo --pooled-raw --suggest-read-length
& $py scripts/count_classic_fastq.py --experiment-dir tmp/classic/demo --pooled-raw --insert-length 54
& $py scripts/count_nnk_fastq.py --experiment-dir tmp/NNK/demo
```

The generator creates two fresh workbooks, two pooled technical lanes, a barcode map and nested ZIP/gzip datasets under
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
is the directory basename. Each split gzip file holds one condition identified by
removing exactly `.fastqsanger.gz` from its basename. Punctuation and case are
preserved. Duplicate conditions within one sequencing source, including Windows case
collisions, are errors. Different experiments may use identical condition names.

Discovery searches the experiment root for a workbook and ZIPs, and searches
recursively for extracted FASTQs. ZIP members stream directly through gzip.
Internal folder names may differ from the archive stem. Unrelated archive files
are ignored with warnings. Use explicit overrides for multiple candidates.
Choose either archived or extracted input. Never combine both in one run.

Keep private inputs under `data/` and results under `outputs/`. Both are ignored
by Git. Treat custom output paths, logs and checkpoints as private too.

## Technical lanes and pooled reads

Both strict scripts use the same condition-level matcher. The default split
workflow streams one condition from each selected archive into the same
counter. The pooled workflow assigns reads first, then passes the trimmed
sequence and corresponding quality slice into that matcher. The complete
condition identifier is the grouping key. Lane numbers never create or merge
biological replicates. Count tables, frequencies and the QC workbook use
combined counts. Technical QC retains the input breakdown.

### Select one workflow

* **Default split mode** ignores pooled FASTQs. It selects all root ZIPs
  with matching sets of condition filenames, or recursively discovers extracted
  `.fastqsanger.gz` files. Duplicate basenames within one source fail. The same
  basename in different archives contributes to one condition. Use repeated
  `--archive PATH` to select particular ZIPs, or `--data-dir DIR` to choose an
  extracted set. Ambiguous source types, repeated archives and identical
  archive manifests fail. Only put technical lanes for one experiment here.
* **Pooled mode** uses `--pooled-raw` and only top-level single-end
  `.fastq.gz` or `.fq.gz` files. It ignores split files, ZIPs and subdirectories.
  Use repeated `--raw-file PATH` for an explicit list. Automatic selection
  refuses paired R2 filenames. Do not select paired mates as lanes. Repeated
  files, links to the same file, duplicate basenames and renamed byte copies
  fail. The pipeline does not deduplicate individual reads across overlapping
  exports. Select independent sequencing inputs.
* **External files** can stay on other drives. All file options accept absolute
  paths including spaces. Keep the experiment directory for its design and name.
  Use that experiment's own `--workbook PATH`. No reference is shared between
  experiments. Use `--barcodes PATH` to select the barcode definition. The
  pooled workflow looks for exactly one definition at the experiment root.
  Candidates are FASTA files (`.fasta`, `.fa`, `.fna`), and CSV/TSV files with
  the required headers or "barcode" in the filename. If there are multiple
  candidates, select the authoritative file explicitly with `--barcodes`.

### Barcode definitions and filtering

The synthetic generator writes a UTF-8 linked-adapter FASTA. The full header
after `>` is the condition identifier, including internal spaces. Wrapped
sequence records are supported.

```text
>sample_1-t0
^ACGTACGT...AGACCT
>sample_2-t0
^ACGTACGT...CGTACA
```

The parser accepts this specific Cutadapt notation. The caret constrains the
forward barcode to the start, and the three dots separate the two barcode
sequences. Neither is DNA. A terminal dollar, IUPAC ambiguity codes, adapter
options and missing components are rejected. The exact matching rules below
apply independently of any historical Galaxy settings. The reader uppercases
DNA for comparison and never reverse-complements a supplied barcode.

Alternatively supply a UTF-8 CSV or TSV with a header. These are synthetic entries from
`examples/generate.py`.

```csv
condition,forward,reverse
sample_1-t0,ACGTACGT,AGACCT
sample_2-t0,ACGTACGT,CGTACA
```

Use the exact condition basename without the FASTQ suffix and both barcodes
**as sequenced in the forward read**. Convert primer-oriented metadata to the
verified read orientation before use. The loader requires one row per condition,
ACGT barcodes and a consistent length per side. Widths come from the table.
NNK samples must also match the workbook manifest. In split mode filenames
define the expected set by default. Supplying `--barcodes` explicitly declares
the expected set, permits absent members across lanes and counts absent
conditions as zero. Check for missing files before using this option. Unknown
conditions and physically empty FASTQs remain errors.

```text
original read
[forward barcode][5' anchor][coding insert][3' anchor][reverse barcode][possible tail]
                 |------- inter-barcode span --------|
                             |--insert--|
```

1. Match the forward barcode exactly at offset zero. Locate an exact 3′ anchor
   followed immediately by the matching reverse barcode. The barcode may be
   internal to the read. The anchor requirement prevents a short barcode
   occurring inside the insert from truncating the read. A damaged 3′ anchor
   can therefore prevent assignment. The upstream barcode search assumes R1
   orientation. No automatic reverse complementation of barcode definitions,
   approximate matching or correction is performed.
2. Zero matching pairs means unassigned. Multiple matching positions or a
   barcode pair shared by multiple conditions means ambiguous. Only a unique
   assignment enters coverage QC. Remove both barcodes and any trailing bases.
3. Apply the existing exact two-orientation extraction and Phred filtering.
   The mandatory **`--insert-length N`** counts bases strictly between the end
   of the 5′ anchor and the start of the 3′ anchor. Exclude both anchors,
   both barcodes and all exterior sequence. It is neither the original FASTQ
   length nor the complete PCR product length. The complete physical amplicon
   can include unsequenced primer regions. With 21 and 17 base anchors and
   a 54 base insert, the expected inter-barcode span is 92 bases, and the
   barcode-inclusive portion with 8 and 6 base barcodes is 106 bases.
   Repeat the option for distinct expected classes, for example
   `--insert-length 54 --insert-length 48` for an NNK design with controls.
   Values must exist in the experiment workbook. Other lengths fail the length
   check, even when they are frequent. No frameshift rescue is attempted.

### Suggest a length before counting

`--pooled-raw --suggest-read-length` reads the first 10,000 records **per file**
unless limited by `--max-reads-per-file`. This read-only JSON diagnostic needs
no barcode table or workbook. It uses the conserved default anchors described
below, or explicit overrides. It counts unique ordered anchor extractions in
either orientation, reports ambiguous and uninformative records separately,
and pools the histograms by read count. A tied mode has no suggestion. Warnings
mark fewer than 100 informative reads, under 10% informative reads, a runner-up
at least 80% as frequent as the mode, or disagreement between input modes.
A common deletion can dominate a prefix. Confirm the design against the
workbook before choosing a length. Suggestions never initiate a production run.
A pooled `--dry-run` with the length and metadata also checks barcode assignment
on up to 10,000 records per file.

### PowerShell examples

These commands assume local experiment folders and the corresponding reference
and barcode files. The HTS2 example uses a 144-base coding insert from the
200-base construct workbook. Run one production command per experiment and mode. Use
`--max-reads-per-file 1000` for a separate limited run.

```powershell
$py = ".\.venv\Scripts\python.exe"
$cli = "scripts/count_classic_fastq.py"
$h3 = "data/classic/HTS3"
$h2 = "data/classic/HTS2"

# Split inputs, including both compatible HTS2 ZIPs
& $py $cli --experiment-dir $h3
& $py $cli --experiment-dir $h2

# Advisory diagnostics for each experiment
& $py $cli --experiment-dir $h3 --pooled-raw --suggest-read-length
& $py $cli --experiment-dir $h2 --pooled-raw --suggest-read-length

# Pooled counting
& $py $cli --experiment-dir $h3 --pooled-raw --insert-length 54
$length2 = 144
& $py $cli --experiment-dir $h2 --pooled-raw --insert-length $length2

# Select external files and change the coverage warning threshold
$external = Read-Host "Absolute path to the study folder"
& $py $cli --experiment-dir $h2 --pooled-raw --insert-length $length2 `
  --raw-file "$external\lane 1.fastq.gz" --raw-file "$external\lane 2.fastq.gz" `
  --workbook "$external\library-description-classic.xlsx" `
  --barcodes "$external\barcodes.csv" --coverage-fold 50 --output-dir outputs/external-check

# Select split ZIPs explicitly instead
& $py $cli --experiment-dir $h2 --archive "$external\split 1.zip" `
  --archive "$external\split 2.zip" --workbook "$external\library-description-classic.xlsx" --dry-run
```

### Technical QC and recovery

Pooled results default to `outputs/pooled-raw/<design>/<experiment>/`.
Limited pooled runs use `outputs/validation/pooled-raw/<design>/<experiment>/first-N/`.
In split mode a read limit applies per member, in raw mode per original file.
Equal caps per split member conceal real coverage differences. Use complete
split counts to assess coverage. In both modes inspect the following files.

| File | Meaning |
|---|---|
| barcode_coverage.csv and .svg | Sorted assigned counts, share of all assignments, fraction of best, best divided by sample, threshold, status and reason. Chart uses log(1 + count) and marks zeros |
| condition_input_qc.csv | Assigned and downstream terminal counts per condition and sequencing input. Extracted directories form one logical input |
| read_accounting.csv | Per-input and combined raw, assigned, rejected, lookup, matched and unmatched counts |
| run_parameters.json and run_summary.json | Source identifiers, metadata checksums, mode, thresholds, selected lengths, completion status, combined accounting and warning list |
| barcode_validation.json | Validated barcode and pair counts, lengths, orientation and any shared pairs. Missing or malformed definitions and duplicate identifiers fail at load time |

Coverage uses **assigned reads before insert-length, coding quality and reference
checks**. In split mode only the records retained by the upstream demultiplexer
are observable. Raw, unassigned and ambiguous assignment counts are `NA` there.
A condition warns when its count times `--coverage-fold` (default 100, greater
than one) is at most the maximum, including equality. Zero assignments warn
without removing the sample. Undefined ratios are `NA`, including an entirely
unassigned experiment. Low match efficiency alone never triggers this warning.

For pooled data, raw = assigned + unassigned + ambiguous assignment. Assigned =
malformed + missing anchor + ambiguous extraction + unexpected length +
ambiguous base + low quality + reaching lookup. Reaching lookup = matched +
unmatched. These are nested totals. Corrupt or malformed inputs fail the run.
The downstream read-length histogram describes the trimmed inter-barcode
sequence. The condition processing time in pooled mode is accumulated matching
worker time. Use the run summary for elapsed wall time.

Split conditions run independently. Pooled files stream once in bounded batches
of 10,000 reads, with up to two pending batches per worker. One reader handles
gzip decompression. No intermediate FASTQs are needed. Worker settings trade
CPU time against memory and serialization overhead. Multi-input pooled runs
save an atomic SQLite snapshot between completed inputs including unmatched
counts. Resume rereads an interrupted input from its start. Leave space for
temporary SQLite files and the previous snapshot. Finished combined conditions
have the usual JSON checkpoints. Keep pooled, split and historical results in
separate directories.

### Independent verification

After running both synthetic example workflows, verify exported integers,
frequency denominators, complete reference blocks, synonymous sums, input
accounting and agreement between matrices. Choose a fresh destination.

```powershell
& $py scripts/verify_counts.py --pooled outputs/pooled-raw/classic/demo `
  --historical outputs/classic/demo --output-dir outputs/validation/demo-verify
```

Omit `--historical` for pooled verification alone. Compare complete matrices
only when their underlying inputs and reference definitions are comparable.
The verifier expects complete classic tables in condition blocks. It also
accepts explicitly limited runs for subset checks. A per-member limit in
split mode does not select the same reads as a pooled prefix.

For read-level validation, pair one original lane with its corresponding ZIP.
Use unique sequencing IDs. The following example paths denote user inputs.

```powershell
& $py scripts/compare_read_ids.py --experiment-dir data/classic/study-A `
  --raw-file "D:\study\lane.fastq.gz" --archive "D:\study\lane.zip" `
  --insert-length 54 --skip 0 --limit 100000 --member-limit 5000 `
  --output-dir outputs/validation/paired-A
```

This diagnostic uses the default strict Q20 classic matcher. It joins the first
whitespace-delimited FASTQ header token exactly, scans bounded prefixes of each
archive member and compares only observed pairs. Missing archive IDs have
unknown historical outcomes. Duplicate IDs in the comparison fail. The
comparison separates condition changes from recovered, lost or redirected
counts. Internal exact reverse-barcode occurrences at historical cut sites are
evidence of a possible mechanism and cannot establish historical intent.

Concordance reports count all cells for identity, increases and decreases.
Weighted agreement is one minus the sum of absolute differences divided by
the sum of both count totals. Shared zeros have no influence. Relative net
change and relative absolute difference use the historical total. Undefined
ratios are empty in CSV and null in JSON. Results describe counts without
downstream biological interpretation.

For performance measurements, compare worker counts on identical input
prefixes. Time a sustained middle portion separately from startup and final
reporting (`report_seconds`). Monitor aggregate working sets, including child
processes, and leave free space for growing SQLite spill files. A single
reader can limit throughput even with spare CPU cores. For pooled runs the
maximum work lost during counting is the entire current input, potentially
hours for a large lane. A single-input job has no intermediate lane boundary.
Use the same arguments with `--resume` after interruption.

### Workbook formats

**Classic.** Exactly one sheet must have a supported header in the first two
rows. With `Name` and `Full construct`, the case-sensitive identifier before
`_opt1`, `_opt2`, etc. is the peptide entry. The coding sequence supplies
the amino acid sequence. All synonyms must translate identically. Empty
auxiliary columns are ignored. A descriptive name does not independently
validate a mutation annotation.

With `Name` and `Full sequence`, each name is a peptide sequence followed by a hyphen and a positive synonym
number, for example `aAAAAAAAAAAAAAAAAA-1`. The original case-sensitive prefix
identifies the peptide. The uppercase sequence validates translation.

In both layouts each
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

Split production runs write to `outputs/<design>/<experiment>/`. Limited split runs write to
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
