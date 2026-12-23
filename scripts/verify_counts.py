"""Independently verify exported classic count matrices and technical accounting."""
import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
from statistics import median

from shared import concordance


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as fh:
        yield from csv.DictReader(fh)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table(out, filename, data):
    with (out / filename).open("x", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)


def matrices(folder):
    summary = json.loads((folder / "run_summary.json").read_text())
    require(summary["status"] in ("complete", "validation_complete"), "Incomplete run")
    refs = {r["Name"]: r["peptide_id"] for r in rows(folder / "reference_library.csv")}
    peptides = set(refs.values())
    qc = {r["condition"]: r for r in rows(folder / "condition_qc.csv")}
    totals = {k: int(r["matched_reads"]) for k, r in qc.items()}
    for k, r in qc.items():
        terminal = ("malformed_fastq", "missing_anchor", "ambiguous_extraction", "unexpected_length",
                    "ambiguous_nucleotide", "low_quality", "ambiguous_reference", "matched", "unmatched")
        require(sum(int(r[t+"_reads"]) for t in terminal) == int(r["total_reads"]), f"Terminal counts: {k}")
    result = {}
    grouped = defaultdict(Counter)
    for level, field, keys in [("dna", "Name", refs), ("peptide", "peptide_id", peptides)]:
        counts = defaultdict(Counter)
        previous = None
        seen = set()
        done = set()
        for r in rows(folder / f"{level}_counts.csv"):
            c, key, n = r["condition"], r[field], int(r["read_count"])
            if c != previous:
                require(previous is None or len(seen) == len(keys), "Incomplete reference block")
                require(c in totals and c not in done, "Repeated or unknown condition")
                previous = c
                done.add(c)
                seen.clear()
            require(key in keys and key not in seen and n >= 0, f"Bad {level} row {c}, {key}")
            seen.add(key)
            freq = r["read_frequency"]
            require(math.isclose(float(freq), n / totals[c], rel_tol=1e-12) if totals[c] else freq == "NA",
                    f"Frequency mismatch {c}, {key}")
            if n:
                counts[c][key] = n
            if level == "dna":
                require(refs[key] == r["peptide_id"], "Reference mismatch")
                if n:
                    grouped[c][refs[key]] += n
            else:
                require(grouped[c][key] == n, f"Peptide sum mismatch {c}, {key}")
        require(done == totals.keys() and len(seen) == len(keys), "Incomplete matrix")
        require(all(sum(counts[c].values()) == n for c, n in totals.items()), "Count mismatch")
        result[level] = counts
    require(sum(totals.values()) == summary["matched_reads"], "Run summary mismatch")
    return refs, qc, result


def accounting(folder, out, qc):
    params = json.loads((folder / "run_parameters.json").read_text())
    threshold = params["coverage_fold"]
    lanes = {}
    combined = Counter()
    for r in rows(folder / "condition_input_qc.csv"):
        lane, c = r["input"], r["condition"]
        lane_values = lanes.setdefault(lane, {})
        require(c in qc and c not in lane_values, "Duplicate or unknown condition")
        lane_values[c] = r
    stages = ("malformed", "missing_anchor", "ambiguous_extraction", "unexpected_length",
              "ambiguous_base", "low_quality", "matched", "unmatched")
    metrics = ("assigned", "reaching_lookup", *stages)
    by_condition = defaultdict(Counter)
    totals = {}
    coverage = {}
    for lane, values in lanes.items():
        require(values.keys() == qc.keys(), "Missing input condition")
        totals[lane] = Counter()
        coverage[lane] = {}
        for c, r in values.items():
            n = Counter({k: int(r[k]) for k in metrics})
            require(sum(n[k] for k in stages) == n["assigned"], "Input terminal counts")
            require(n["matched"] + n["unmatched"] == n["reaching_lookup"], "Lookup mismatch")
            totals[lane].update(n)
            combined.update(n)
            by_condition[c].update(n)
            coverage[lane][c] = n["assigned"]
    for c, n in by_condition.items():
        require(n["assigned"] == int(qc[c]["total_reads"]) and n["matched"] == int(qc[c]["matched_reads"]),
                f"Condition accounting mismatch {c}")
    raw = Counter()
    combined_raw = None
    for r in rows(folder / "read_accounting.csv"):
        n = {k: int(r[k]) for k in metrics}
        counts = {k: int(r[k]) for k in ("raw_reads", "unassigned", "ambiguous_assignment")}
        require(counts["raw_reads"] == n["assigned"] + counts["unassigned"] + counts["ambiguous_assignment"],
                "Raw count conservation failed")
        if r["scope"] == "combined":
            require(n == combined, "Combined stages mismatch")
            combined_raw = counts
        else:
            require(totals.pop(r["input"]) == n, "Input stages mismatch")
            raw.update(counts)
    require(not totals and combined_raw == raw, "Raw totals mismatch")
    combined_coverage = {c: n["assigned"] for c, n in by_condition.items()}
    stats = []
    for label, values in [*coverage.items(), ("combined", combined_coverage)]:
        a = list(values.values())
        lo, hi = min(a), max(a)
        stats.append(dict(input=label, assigned=sum(a), minimum=lo, maximum=hi, mean=sum(a)/len(a),
                          median=median(a), ratio=hi/lo if lo else None,
                          warnings=[k for k, v in values.items() if v*threshold <= hi],
                          zeros=[k for k, v in values.items() if not v]))
    if len(coverage) == 2:
        first, second = coverage.values()
        a, b = sum(first.values()), sum(second.values())
        differences = [dict(condition=c, first=first[c], second=second[c], delta=second[c]-first[c],
                            assigned_share_delta=second[c]/b-first[c]/a if a and b else None)
                       for c in sorted(qc)]
        table(out, "lane_differences.csv", differences)
    return dict(raw=raw, combined=combined, coverage=stats)


def verify(folder, out, historical=None):
    out.mkdir(parents=True, exist_ok=False)
    refs, qc, counts = matrices(folder)
    result = accounting(folder, out, qc)
    result.update(conditions=len(qc), dna_entries=len(refs), peptide_entries=len(set(refs.values())))
    if historical:
        old_refs, old_qc, old_counts = matrices(historical)
        require(old_refs == refs and old_qc.keys() == qc.keys(), "Incompatible matrices")
        for level, size in (("dna", len(refs)), ("peptide", len(set(refs.values())))):
            result[level] = concordance.matrices(out, level, sorted(qc), size, old_counts[level], counts[level])
    (out / "verification.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pooled", type=Path, required=True)
    parser.add_argument("--historical", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(verify(args.pooled, args.output_dir, args.historical), indent=2))
