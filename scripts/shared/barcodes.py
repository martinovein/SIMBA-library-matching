"""Exact barcode lookup and advisory insert-length measurements."""
from collections import Counter, defaultdict
import csv
from itertools import islice

from .fastq_io import records
from .extraction import extract_read


def load(path):
    if not path.is_file():
        raise ValueError("Missing barcode metadata. Supply --barcodes with condition,forward,reverse")
    with path.open(encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t" if path.suffix.lower() == ".tsv" else ",")
        if not {"condition", "forward", "reverse"} <= set(reader.fieldnames or []):
            raise ValueError("Expected condition,forward,reverse barcode columns in read orientation")
        return index(reader)


def index(rows):
    pairs = defaultdict(lambda: defaultdict(list))
    widths, names, seen = set(), [], set()
    for row in rows:
        name = row["condition"]
        f, r = ((row[k] or "").strip().upper() for k in ("forward", "reverse"))
        if not name or name.casefold() in seen or not f or not r or set(f + r) - set("ACGT"):
            raise ValueError(f"Invalid barcode or duplicate condition: {name}")
        seen.add(name.casefold())
        names.append(name)
        widths.add((len(f), len(r)))
        pairs[f][r].append(name)
    if len(widths) != 1:
        raise ValueError("Expected nonempty metadata with consistent barcode widths")
    fw, rw = widths.pop()
    return sorted(names), (fw, rw, {k: dict(v) for k, v in pairs.items()})


def assign(seq, lookup, right):
    fw, rw, pairs = lookup
    options = pairs.get(seq[:fw])
    if not options:
        return None, "unassigned"
    hits = []
    pos = seq.find(right, fw)
    while pos >= 0:
        end = pos + len(right)
        hits.extend((name, fw, end) for name in options.get(seq[end:end+rw], ()))
        pos = seq.find(right, pos + 1)
    if len(hits) == 1:
        return hits[0], "assigned"
    return None, "ambiguous" if hits else "unassigned"


def distribution(totals, histogram):
    count = totals["total"]
    informative = sum(histogram.values())
    top = histogram.most_common()
    warnings = []
    if informative < 100 or informative < count / 10:
        warnings.append("limited informative support")
    if len(top) > 1 and top[1][1] >= .8 * top[0][1]:
        warnings.append("competing lengths")
    suggestion = top[0][0] if top and (len(top) == 1 or top[0][1] > top[1][1]) else None
    return dict(total=count, informative=informative, informative_fraction=informative/count if count else None,
                ambiguous=totals["ambiguous"], uninformative=count-informative-totals["ambiguous"],
                insert_lengths=dict(top), suggested_insert_length=suggestion, warnings=warnings)


def suggest(raw, left, right, limit, lookup=None):
    inputs = {}
    all_totals, all_lengths = Counter(), Counter()
    for src in raw:
        totals, lengths = Counter(), Counter()
        for i, _, seq, _, qual, error in islice(records(src), limit):
            if error:
                raise ValueError(f"{src.filename} record {i}: {error}")
            totals["total"] += 1
            if lookup:
                _, category = assign(seq.upper(), lookup, right)
                totals["barcode_" + category] += 1
            ext = extract_read(seq, qual, left, right)
            if ext and ext.reason:
                totals["ambiguous"] += 1
            elif ext and ext.coding:
                lengths[len(ext.coding)] += 1
        inputs[src.filename] = distribution(totals, lengths)
        if lookup:
            if not totals["total"]:
                raise ValueError(f"Empty pooled input: {src.filename}")
            inputs[src.filename]["barcode_probe"] = {
                k: totals["barcode_" + k] for k in ("assigned", "ambiguous", "unassigned")}
            if not totals["barcode_assigned"]:
                inputs[src.filename]["warnings"].append("no barcode assignments in prefix")
        all_totals.update(totals)
        all_lengths.update(lengths)
    combined = distribution(all_totals, all_lengths)
    if len({r["suggested_insert_length"] for r in inputs.values()}) > 1:
        combined["warnings"].append("inputs disagree")
    return dict(advisory_only=True, inputs=inputs, combined=combined)
