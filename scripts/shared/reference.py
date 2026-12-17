"""Classic references retain the exact source identifiers and annotations."""
import re
from collections import defaultdict
from dataclasses import dataclass

from openpyxl import load_workbook


@dataclass
class Classic:
    rows: list
    groups: dict
    seq_to_variant: dict
    expected_lengths: list
    anchor5: str
    anchor3: str
    warnings: list
    metadata: list


def load_classic(path, anchor5, anchor3):
    from count_nnk_fastq import translate_dna, find_observed_anchor

    wb = load_workbook(path, read_only=True, data_only=True)
    rows, lookup, groups, warnings = [], {}, defaultdict(list), []
    names = set()
    flanks = None
    try:
        candidates = []
        for sheet in wb:
            headers = next(sheet.values, ())
            if {"Name", "Full sequence"} <= set(headers):
                candidates.append((sheet, headers))
        if len(candidates) != 1:
            raise ValueError("Expected one sheet with Name and Full sequence")
        sheet, headers = candidates[0]
        columns = [h for h in headers if h is not None]
        if len(columns) != len(set(columns)):
            raise ValueError("Duplicate column names")
        metadata = [h for h in columns if h not in ("Name", "Full sequence")]
        for number, values in enumerate(sheet.iter_rows(min_row=2, values_only=True), 2):
            if all(v is None for v in values):
                continue
            original = {h: v for h, v in zip(headers, values) if h is not None}
            name, full = original["Name"], original["Full sequence"]
            match = re.fullmatch(r"([a-zA-Z*]+)-([1-9][0-9]*)", str(name))
            if not match or name in names:
                raise ValueError(f"Row {number}: missing, invalid or duplicate Name {name!r}")
            names.add(name)
            peptide, synonym = match.groups()
            if not full or not re.fullmatch("[ACGTacgt]+", str(full)) or len(full) != 56 + 3 * len(peptide):
                raise ValueError(f"Row {number}: missing or invalid Full sequence / length")
            seq = full.upper()
            pair = seq[:28], seq[-28:]
            if flanks and pair != flanks:
                raise ValueError(f"Row {number}: inconsistent fixed flanks")
            flanks = pair
            dna = seq[28:-28]
            translated = translate_dna(dna)
            if translated != peptide.upper():
                raise ValueError(f"Row {number}: translation disagrees with Name")
            if dna in lookup:
                raise ValueError(f"Ambiguous DNA mapping: {lookup[dna]} and {name}")
            lookup[dna] = name
            row = dict(source_sheet=sheet.title, source_row=number, Name=name,
                       peptide_id=peptide, amino_acid_sequence=translated,
                       synonym_id=int(synonym), dna_sequence=dna, dna_length=len(dna),
                       translated_sequence=translated, mapping_status="unique",
                       validation_status="pass", validation_message="")
            row["Full sequence"] = full
            row.update({f"annotation_{h}": original[h] for h in metadata})
            rows.append(row)
            groups[peptide].append(row)
    finally:
        wb.close()
    if not rows:
        raise ValueError("Empty classic reference")
    for peptide, entries in groups.items():
        ids = sorted(r["synonym_id"] for r in entries)
        for row in entries:
            row["expected_synonym_count"] = len(ids)
            if ids != [1, 2, 3]:
                row.update(validation_status="warning", validation_message=f"Synonym IDs {ids}")
        if ids != [1, 2, 3]:
            warnings.append(f"{peptide}: synonym IDs {ids}")
    left, right = find_observed_anchor(*flanks, anchor5, anchor3)
    return Classic(rows, dict(groups), lookup, sorted(set(map(len, lookup))),
                   left, right, warnings, [f"annotation_{h}" for h in metadata])
