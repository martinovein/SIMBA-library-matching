"""Stream complete classic tables from one checkpoint at a time."""
from collections import Counter
import math
import tempfile
import os

from openpyxl import Workbook
from openpyxl.cell import Cell
from openpyxl.chart import BarChart, Reference

from count_nnk_fastq import atomic_write_rows

KEY = ["library_type", "experiment", "condition"]
DNA = ["Name", "peptide_id", "amino_acid_sequence", "synonym_id", "dna_sequence"]
PEPTIDE = ["peptide_id", "amino_acid_sequence", "expected_synonym_count", "detected_synonym_count"]
COUNTS = ["read_count", "read_frequency", "mapping_status"]
UNEXPECTED = ["dna_sequence", "sequence_length", "read_count", "unmatched_frequency",
              "reason", "rank", "reporting_method"]


def failures(out, params, sources, summary):
    rows = []
    for src in sources.values():
        error = summary["failures"].get(src.condition, "")
        rows.append(dict(library_type=params["library_type"], experiment=params["experiment"],
                         condition=src.condition, fastq_filename=src.filename,
                         processing_status="failed" if error else "checkpointed", error=error))
    atomic_write_rows(out / "condition_qc.csv", rows, list(rows[0]))


def fraction(n, d):
    return n / d if d else "NA"


def qc(key, result, bundle):
    cats = Counter(result["category_counts"])
    total = result["total_reads"]
    matched = cats["mapped_nnk"]
    eligible = matched + cats["unexpected"]
    expected = eligible + cats["low_quality"] + cats["ambiguous_base"]
    extracted = expected + cats["invalid_length_frame"]
    counts = result["dna_counts"]
    row = dict(key, fastq_filename=result["sample"]["fastq_filename"], total_reads=total,
               valid_fastq_reads=total - cats["malformed"], extracted_reads=extracted,
               expected_length_reads=expected, quality_pass_reads=eligible,
               forward_reads=result["orientation_counts"].get("forward", 0),
               reverse_complement_reads=result["orientation_counts"].get("reverse_complement", 0),
               reads_with_external_bases=result["external"])
    terminal = dict(malformed_fastq_reads=cats["malformed"], missing_anchor_reads=cats["missing_flank"],
                    ambiguous_extraction_reads=cats["ambiguous"],
                    unexpected_length_reads=cats["invalid_length_frame"],
                    ambiguous_nucleotide_reads=cats["ambiguous_base"], low_quality_reads=cats["low_quality"],
                    ambiguous_reference_reads=0, unmatched_reads=cats["unexpected"], matched_reads=matched)
    if sum(terminal.values()) != total or sum(counts.values()) != matched:
        raise ValueError(f"QC conservation failed for {key}")
    row.update(terminal)
    row.update(overall_matching_fraction=fraction(matched, total),
               filtered_matching_fraction=fraction(matched, eligible))
    detected = Counter(sum(r["Name"] in counts for r in group) for group in bundle.groups.values())
    for name, size, hits in [("dna", len(bundle.rows), len(counts)),
                             ("peptide", len(bundle.groups), len(bundle.groups) - detected[0])]:
        row[f"expected_{name}_count"] = size
        row[f"detected_{name}_count"] = hits
        row[f"zero_count_{name}_count"] = size - hits
        row[f"{name}_coverage"] = hits / size
    row.update(processing_seconds=result["seconds"], processing_status="success",
               qc_flags="" if matched else "NO_MATCHED_READS")
    return row, detected


def classic(out, params, bundle, results):
    base = {k: params[k] for k in KEY[:2]}
    atomic_write_rows(out / "reference_library.csv", (dict(base, **r) for r in bundle.rows),
                      list(base) + list(bundle.rows[0]))
    metrics, raw, inserts, synonyms, distribution, unexpected = [], [], [], [], [], []
    for result in results():
        condition = result["condition"]
        key = dict(base, condition=condition)
        row, detected = qc(key, result, bundle)
        metrics.append(row)
        for group, values in ((raw, result["read_lengths"]), (inserts, result["insert_lengths"]),
                              (synonyms, detected)):
            group.extend((condition, int(k), v) for k, v in sorted(values.items(), key=lambda p: int(p[0])))
        bins = Counter(len(str(n)) for n in result["dna_counts"].values())
        bins[0] = row["zero_count_dna_count"]
        distribution.extend((condition, 10 ** (n - 1) if n else 0, 10 ** n - 1, count)
                            for n, count in sorted(bins.items()))
        ranked = sorted(result["unexpected"].items(), key=lambda item: (-item[1], item[0]))
        for rank, (seq, count) in enumerate(ranked, 1):
            unexpected.append(dict(key, dna_sequence=seq, sequence_length=len(seq), read_count=count,
                                   unmatched_frequency=count / row["unmatched_reads"], reason="no_exact_match",
                                   rank=rank, reporting_method="exact_top_n"))

    def rows(peptide):
        for result in results():
            counts = result["dna_counts"]
            matched = sum(counts.values())
            total = 0
            frequencies = []
            for group in bundle.groups.values():
                for ref in (group[:1] if peptide else group):
                    fields = PEPTIDE[:-1] if peptide else DNA + bundle.metadata
                    row = {k: ref[k] for k in fields}
                    if peptide:
                        values = [counts.get(r["Name"], 0) for r in group]
                        row["detected_synonym_count"] = sum(n > 0 for n in values)
                        count = sum(values)
                        for field in bundle.metadata:
                            if all(r[field] == ref[field] for r in group):
                                row[field] = ref[field]
                    else:
                        count = counts.get(ref["Name"], 0)
                    total += count
                    freq = fraction(count, matched)
                    if matched:
                        frequencies.append(freq)
                    yield dict(base, **row, condition=result["condition"], read_count=count,
                               read_frequency=freq, mapping_status="unique")
            if total != matched or (matched and not math.isclose(math.fsum(frequencies), 1)):
                raise ValueError("Reference counts or frequencies do not reconcile")

    for name, fields in (("dna", DNA), ("peptide", PEPTIDE)):
        atomic_write_rows(out / f"{name}_counts.csv", rows(name == "peptide"),
                          KEY + fields + COUNTS + bundle.metadata)
    atomic_write_rows(out / "condition_qc.csv", metrics, list(metrics[0]))
    atomic_write_rows(out / "unexpected_sequences.csv", unexpected, KEY + UNEXPECTED)
    wb = Workbook()
    wb.remove(wb.active)

    def sheet(name, headers, data):
        ws = wb.create_sheet(name)
        ws.append(headers)
        for values in data:
            cells = []
            for value in values:
                if isinstance(value, str) and value.startswith("="):
                    value = Cell(ws, value=value)
                    value.data_type = "s"
                cells.append(value)
            ws.append(cells)
        ws.freeze_panes = "B2"
        ws.auto_filter.ref = ws.dimensions
        return ws

    summary = sheet("Summary", ["condition", "total_reads", "matched_reads", "overall_matching_fraction",
                                "filtered_matching_fraction", "dna_coverage", "peptide_coverage"],
                    ([r[k] for k in ("condition", "total_reads", "matched_reads", "overall_matching_fraction",
                                     "filtered_matching_fraction", "dna_coverage", "peptide_coverage")]
                     for r in metrics))
    for title, start, end, pos in [("Read depth", 2, 3, "I2"), ("Matching", 4, 5, "I20"),
                                    ("Coverage", 6, 7, "I38")]:
        chart = BarChart()
        chart.title = title
        chart.add_data(Reference(summary, min_col=start, max_col=end, min_row=1,
                                 max_row=len(metrics) + 1), titles_from_data=True)
        chart.set_categories(Reference(summary, min_col=1, min_row=2, max_row=len(metrics) + 1))
        summary.add_chart(chart, pos)
    sheet("Parameters", ["parameter", "value"],
          ((k, str(v)) for k, v in params.items() if k not in ("inputs", "warnings")))
    sheet("Reference_validation", ["peptide_id", "expected_synonyms", "status", "detail"],
          ((name, len(g), g[0]["validation_status"], g[0]["validation_message"])
           for name, g in bundle.groups.items()))
    sheet("Condition_QC", list(metrics[0]), (r.values() for r in metrics))
    sheet("Read_lengths", ["condition", "length", "reads"], raw)
    sheet("Insert_lengths", ["condition", "length", "reads"], inserts)
    sheet("Synonym_coverage", ["condition", "detected_synonyms", "peptides"], synonyms)
    sheet("DNA_distribution", ["condition", "minimum", "maximum", "entries"], distribution)
    sheet("Unexpected", KEY + UNEXPECTED, ([r[k] for k in KEY + UNEXPECTED] for r in unexpected[:50000]))
    fd, tmp = tempfile.mkstemp(dir=out, suffix=".tmp")
    os.close(fd)
    wb.save(tmp)
    os.replace(tmp, out / "QC_report.xlsx")
    return {k: sum(row[k] for row in metrics)
            for k in ("total_reads", "matched_reads", "unmatched_reads", "quality_pass_reads")}
