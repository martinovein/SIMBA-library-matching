"""Exact, strand-aware extraction and coding-region quality checks."""
from dataclasses import dataclass
import statistics

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


@dataclass
class Extraction:
    coding: str
    coding_qual: str
    orientation: str
    reason: str = ""


def reverse_complement(seq: str) -> str:
    return seq.translate(COMP)[::-1].upper()


def phred_scores(qual: str) -> list[int]:
    return [ord(ch) - 33 for ch in qual]


def find_one(seq: str, sub: str) -> int | None:
    first = seq.find(sub)
    if first < 0:
        return None
    second = seq.find(sub, first + 1)
    if second >= 0:
        return -2
    return first


def extract_orientation(seq: str, qual: str, anchor5: str, anchor3: str, orientation: str) -> Extraction | None:
    a5 = find_one(seq, anchor5)
    a3 = find_one(seq, anchor3)
    if a5 is None or a3 is None:
        return None
    if a5 == -2 or a3 == -2:
        return Extraction("", "", orientation, "multiple_anchor_matches")
    start = a5 + len(anchor5)
    if a3 < start:
        return Extraction("", "", orientation, "anchor_order")
    return Extraction(seq[start:a3], qual[start:a3], orientation)


def extract_read(seq: str, qual: str, anchor5: str, anchor3: str) -> Extraction | None:
    seq = seq.upper()
    fwd = extract_orientation(seq, qual, anchor5, anchor3, "forward")
    rc_seq = reverse_complement(seq)
    rc_qual = qual[::-1]
    rev = extract_orientation(rc_seq, rc_qual, anchor5, anchor3, "reverse_complement")
    valid = [x for x in [fwd, rev] if x is not None and not x.reason]
    if len(valid) == 1:
        return valid[0]
    if len(valid) > 1:
        return Extraction("", "", "ambiguous", "both_orientations")
    reasons = [x.reason for x in [fwd, rev] if x is not None and x.reason]
    if reasons:
        return Extraction("", "", "ambiguous", ";".join(reasons))
    return None


def classify_extracted(
    extraction: Extraction | None,
    min_base_quality: int,
    min_mean_quality: float | None,
    max_n: int,
    expected_lengths: set[int],
    seq_to_variant: dict[str, str],
    seq_to_control: dict[str, str],
) -> tuple[str, str | None, str | None]:
    if extraction is None:
        return "missing_flank", None, None
    if extraction.reason:
        return "ambiguous", None, None
    coding = extraction.coding.upper()
    if len(coding) not in expected_lengths or len(coding) % 3:
        return "invalid_length_frame", coding, None
    quals = phred_scores(extraction.coding_qual)
    if coding.count("N") > max_n or (quals and min(quals) < min_base_quality):
        return "low_quality", coding, None
    if min_mean_quality is not None and quals and statistics.fmean(quals) < min_mean_quality:
        return "low_quality", coding, None
    if coding in seq_to_variant:
        return "mapped_nnk", coding, seq_to_variant[coding]
    if coding in seq_to_control:
        return "mapped_control", coding, seq_to_control[coding]
    return "unexpected", coding, None
