"""Barcode coverage and mutually exclusive input accounting."""
from collections import Counter
import logging
import math
from xml.sax.saxutils import escape

from count_nnk_fastq import atomic_write_rows, atomic_write_text


def breakdown(categories):
    c = Counter(categories)
    assigned = sum(c.values())
    matched = c["mapped_nnk"] + c["mapped_control"]
    reaching = matched + c["unexpected"]
    rejected = dict(malformed=c["malformed"], missing_anchor=c["missing_flank"],
                    ambiguous_extraction=c["ambiguous"], unexpected_length=c["invalid_length_frame"],
                    ambiguous_base=c["ambiguous_base"], low_quality=c["low_quality"])
    if assigned != sum(rejected.values()) + reaching:
        raise ValueError("Assigned read categories do not reconcile")
    return dict(assigned=assigned, **rejected, reaching_lookup=reaching, matched=matched,
                unmatched=c["unexpected"])


def report(out, params, results, audit):
    base = {k: params[k] for k in ("library_type", "experiment", "input_mode")}
    details, coverage, accounting = [], [], []
    lanes = {}
    for result in results():
        combined = Counter()
        for lane, counts in result["by_input"].items():
            combined.update(counts)
            lanes.setdefault(lane, Counter()).update(counts)
            details.append(dict(base, condition=result["condition"], input=lane, **breakdown(counts)))
        if dict(combined) != result["category_counts"] or sum(combined.values()) != result["total_reads"]:
            raise ValueError(f"Input totals disagree for {result['condition']}")
        if (sum(result["dna_counts"].values()) != combined["mapped_nnk"] or
                sum(result["control_counts"].values()) != combined["mapped_control"]):
            raise ValueError(f"Reference counts disagree for {result['condition']}")
        coverage.append(dict(base, condition=result["condition"], assigned_reads=result["total_reads"]))
    total = sum(r["assigned_reads"] for r in coverage)
    best = max(r["assigned_reads"] for r in coverage)
    threshold = params["coverage_fold"]
    for row in coverage:
        n = row["assigned_reads"]
        reason = ("no assigned reads in experiment" if not best else
                  "zero assigned reads" if not n else
                  "low relative coverage" if n * threshold <= best else "")
        row.update(assigned_fraction=n/total if total else "NA", relative_to_best=n/best if best else "NA",
                   fold_below_best=best/n if n else "NA", fold_threshold=threshold,
                   status="WARNING" if reason else "PASS", reason=reason)
    coverage.sort(key=lambda r: (-r["assigned_reads"], r["condition"]))
    low = [r["condition"] for r in coverage if r["reason"]]
    logging.info("Assigned %d, best %d, coverage warnings %d/%d: %s",
                 total, best, len(low), len(coverage), ", ".join(low[:10]))
    all_counts, all_raw = Counter(), Counter()

    def account(label, counts, raw, scope):
        stages = breakdown(counts)
        if audit and raw.get("assigned", 0) != stages["assigned"]:
            raise ValueError(f"Barcode assignment mismatch for {label}")
        accounting.append(dict(base, scope=scope, input=label,
                               raw_reads=sum(raw.values()) if audit else "NA",
                               unassigned=raw.get("unassigned", 0) if audit else "NA",
                               ambiguous_assignment=raw.get("ambiguous", 0) if audit else "NA", **stages))

    if audit and (set(lanes) != set(audit) or any(set(c) - {"assigned","ambiguous","unassigned"}
                                                   for c in audit.values())):
        raise ValueError("Unexpected input or raw processing category")
    for lane, counts in lanes.items():
        raw = audit[lane] if audit else {}
        account(lane, counts, raw, "input")
        all_counts.update(counts)
        all_raw.update(raw)
    account("all", all_counts, all_raw, "combined")
    for filename, rows in (("barcode_coverage.csv", coverage), ("condition_input_qc.csv", details),
                           ("read_accounting.csv", accounting)):
        atomic_write_rows(out / filename, rows, list(rows[0]))
    coverage_chart(out, coverage, best, threshold)
    return dict(coverage_warnings=low, read_accounting=accounting[-1])


def coverage_chart(out, rows, best, threshold):
    """Keep numeric labels and a visible zero position on a log1p scale."""
    height = 100 + 22 * len(rows)
    start = max(270, 9 * max(len(row["condition"]) for row in rows) + 30)
    width = start + 710
    scale = 550 / math.log1p(max(1, best))
    cutoff = start + scale * math.log1p(best / threshold)
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        'font-family="Segoe UI, sans-serif" font-size="13" fill="#183449">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<text x="20" y="26" font-size="18" font-weight="bold">Assigned reads by condition</text>',
        f'<text x="20" y="50">Bar width uses log(1 + reads). Warning at or below '
        f'{best/threshold:,.2f} reads ({threshold:g}-fold below best).</text>']
    for i, row in enumerate(rows):
        y = 76 + 22*i
        color = "#bd4818" if row["reason"] else "#126c80"
        name, n = escape(row["condition"]), row["assigned_reads"]
        parts.append(f'<text x="{start-15}" y="{y+4}" text-anchor="end">{name}</text>')
        if n:
            parts.append(f'<rect x="{start}" y="{y-6}" width="{scale*math.log1p(n)}" '
                         f'height="12" fill="{color}"/>')
        else:
            parts.append(f'<circle cx="{start}" cy="{y}" r="5" fill="{color}"/>')
        parts.append(f'<text x="{start+570}" y="{y+4}" fill="{color}">{n:,}</text>')
    parts.append(f'<path d="M {cutoff} 60 V {height-20}" stroke="#9e3414" '
                 'stroke-width="2" stroke-dasharray="4 3"/></svg>')
    atomic_write_text(out / "barcode_coverage.svg", "\n".join(parts))
