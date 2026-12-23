"""Exact read-ID and sparse count comparisons for technical validation."""
from collections import Counter
import csv


def assignment(old, new, ambiguous=False, observed=True):
    if ambiguous:
        return "ambiguous"
    if not observed:
        return "unable_to_compare"
    if old and new:
        return "same" if old == new else "different"
    if old:
        return "historical_only"
    return "pooled_only" if new else "neither"


def contribution(old, new):
    """Keys are (condition, original peptide ID) or None for no contribution."""
    if old and new:
        if old[1] != new[1]:
            return "different_peptide"
        return "same_cell" if old == new else "different_condition"
    if old:
        return "lost"
    return "recovered" if new else "neither_matched"


def compare(old, new, size):
    """Weighted agreement is one minus L1 distance divided by combined mass."""
    if len(old.keys() | new.keys()) > size:
        raise ValueError("Counts exceed the expected matrix size")
    plus = new - old
    minus = old - new
    absolute = sum(plus.values()) + sum(minus.values())
    a, b = sum(old.values()), sum(new.values())
    return dict(cells=size, historical=a, pooled=b, historical_nonzero=len(old),
                pooled_nonzero=len(new), identical=size-len(plus)-len(minus),
                increased=len(plus), decreased=len(minus), absolute_difference=absolute,
                relative_net=(b-a)/a if a else None, relative_l1=absolute/a if a else None,
                weighted_agreement=1-absolute/(a+b) if a+b else None)


def matrices(out, tag, names, size, old, new):
    rows = []
    for condition in names:
        rows.append(dict(condition=condition, **compare(old[condition], new[condition], size)))
    with (out / f"{tag}_conditions.csv").open("x", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    def flatten(table):
        return Counter({(name, key): n for name in names for key, n in table[name].items() if n})
    return compare(flatten(old), flatten(new), len(names)*size)
