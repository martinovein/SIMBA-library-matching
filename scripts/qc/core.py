"""Validated classic count matrices. Axes are sample, peptide, synonym."""

import hashlib
import json
import re
from itertools import product

import numpy as np
import pandas as pd
from scipy.stats import rankdata


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024**2), b""):
            h.update(chunk)
    return h.hexdigest()


def metadata(ids, config):
    pattern = config.get("pattern", r"(?P<construct>.+)-(?P<replicate>REP\d+)-T(?P<time>\d+)")
    rows = []
    for name in ids:
        if name == config.get("input", "input-library"):
            rows.append((name, None, None, None, "input", None))
            continue
        match = re.fullmatch(pattern, name)
        require(match, f"Unparsed condition {name!r}. Check pattern or input name")
        c, r, t = match.group("construct", "replicate", "time")
        refs = config.get("references", [])
        rows.append(
            (
                name,
                c,
                r,
                int(t),
                "experimental",
                f"reference {refs.index(c) + 1}" if c in refs else "test",
            )
        )
    m = pd.DataFrame(
        rows, columns=["condition", "construct", "replicate", "time", "sample_type", "class"]
    )
    require(m.condition.is_unique, "Duplicate sample identifier")
    m["time"] = m.time.astype("Int64")
    e = m[m.sample_type == "experimental"]
    require(
        len(e) and not e.duplicated(["construct", "replicate", "time"]).any(),
        "Missing or duplicate experimental combinations",
    )
    axes = [
        config.get(key, sorted(e[col].unique().tolist()))
        for key, col in [
            ("constructs", "construct"),
            ("replicates", "replicate"),
            ("times", "time"),
        ]
    ]
    actual = set(e[["construct", "replicate", "time"]].itertuples(index=False, name=None))
    expected = set(product(*axes))
    require(
        expected == actual and all(len(set(a)) == len(a) for a in axes),
        f"Missing {expected - actual}, unexpected {actual - expected}, or duplicate design labels",
    )
    if config.get("input"):
        require(config["input"] in ids, "Missing input library")
    require(set(config.get("references", [])) <= set(axes[0]), "Unknown reference construct")
    require(axes[2] == sorted(axes[2]), "Times must be in ascending order, starting at baseline")
    return m, axes


def frequencies(counts, n):
    return counts / np.asarray(n).reshape((-1,) + (1,) * (counts.ndim - 1))


def logfreq(counts, n, p):
    return np.log2(frequencies(counts + p, n))


def clr(counts, p):
    logs = np.log(counts + p)
    return logs - logs.mean(axis=1, keepdims=True)


def corr(x, y, rank=False):
    x, y = np.asarray(x), np.asarray(y)
    mask = np.isfinite(x) & np.isfinite(y)
    x, y = x[mask], y[mask]
    if len(x) < 3 or not np.ptp(x) or not np.ptp(y):
        return np.nan
    if rank:
        x, y = rankdata(x), rankdata(y)
    return np.corrcoef(x, y)[0, 1]


def describe(a):
    a = np.asarray(a)
    a = a[np.isfinite(a)]
    q = np.percentile(a, [0, 25, 50, 75, 100]) if len(a) else [np.nan] * 5
    return {
        "n": len(a),
        "minimum": q[0],
        "q25": q[1],
        "median": q[2],
        "q75": q[3],
        "maximum": q[4],
        "iqr": q[3] - q[1],
        "mad": np.median(abs(a - q[2])) if len(a) else np.nan,
    }


def agreement(x, y):
    valid = np.isfinite(x) & np.isfinite(y)
    x, y = x[valid], y[valid]
    d = describe(x - y)
    return {
        "n": d["n"],
        "spearman": corr(x, y, True),
        "pearson": corr(x, y),
        "median_difference": d["median"],
        "mad": d["mad"],
        "iqr": d["iqr"],
        "median_absolute": np.median(abs(x - y)) if len(x) else np.nan,
    }


def save(path, data):
    frame = data if isinstance(data, pd.DataFrame) else pd.DataFrame(data)
    if not frame.empty:
        frame.to_csv(path, index=False, na_rep="NA")
    return frame


def read_matrix(path, m, ref, keys, check, config):
    values = np.full((len(m), len(ref)), -1, dtype=np.int64)
    fields = [
        "library_type",
        "experiment",
        "condition",
        keys,
        *check,
        "read_count",
        "read_frequency",
    ]
    for part in pd.read_csv(path, usecols=fields, chunksize=120000, dtype=str, na_filter=False):
        require(
            (part.library_type == "classic").all()
            and (part.experiment == config["experiment"]).all(),
            f"Mixed experiments in {path.name}",
        )
        i = pd.Index(m.condition).get_indexer(part.condition)
        j = ref.index.get_indexer(part[keys])
        require(i.min() >= 0 and j.min() >= 0, f"Unknown condition or feature in {path.name}")
        require(
            not part.duplicated(["condition", keys]).any() and np.all(values[i, j] == -1),
            f"Duplicate count cell in {path.name}",
        )
        for field in check:
            require(
                (ref[field].to_numpy()[j] == part[field].to_numpy()).all(), f"Inconsistent {field}"
            )
        require(
            part.read_count.str.fullmatch("[0-9]+").all(), "Counts must be nonnegative integers"
        )
        v = part.read_count.to_numpy(np.int64)
        require(
            (v >= 0).all()
            and np.allclose(
                v / m.matched_reads.to_numpy()[i],
                part.read_frequency.to_numpy(float),
                rtol=1e-10,
                atol=0,
            ),
            "Frequency mismatch",
        )
        values[i, j] = v
    require(
        (values >= 0).all() and (values.sum(1) == m.matched_reads).all(),
        f"Incomplete matrix or incorrect matched totals in {path.name}",
    )
    return values


class Study:
    def __init__(self, path, config, p=0.5, threshold=10, dna_threshold=10):
        self.p, self.threshold, self.dna_threshold = p, threshold, dna_threshold
        require(
            np.isfinite(p) and p > 0 and min(threshold, dna_threshold) >= 1, "Invalid thresholds"
        )
        params = json.loads((path / "run_parameters.json").read_text())
        summary = json.loads((path / "run_summary.json").read_text())
        require(
            summary["status"] == "complete"
            and summary["mode"] == "production"
            and not summary["failed_conditions"]
            and params["signature"] == summary["signature"],
            "Expected completed production results with matching signatures",
        )
        require(
            params["library_type"] == "classic"
            and params["experiment"] == config.get("experiment", params["experiment"]),
            "Wrong experiment or library",
        )
        self.config = dict(config, experiment=params["experiment"])
        self.signature = params["signature"]
        qc = pd.read_csv(path / "condition_qc.csv", keep_default_na=False, dtype={"condition": str})
        require(
            (qc.processing_status == "success").all() and (qc.matched_reads > 0).all(),
            "Failed or zero-depth condition. Resolve before fitting profiles",
        )
        require(
            len(qc) == params["conditions"] == summary["successful_conditions"]
            and qc.matched_reads.sum() == summary["matched_reads"],
            "QC total mismatch",
        )
        self.m, (self.cs, self.rs, self.ts) = metadata(qc.condition.tolist(), config)
        for k in (
            "matched_reads",
            "total_reads",
            "overall_matching_fraction",
            "filtered_matching_fraction",
            "dna_coverage",
            "peptide_coverage",
            "detected_dna_count",
            "detected_peptide_count",
            "qc_flags",
        ):
            if k in qc:
                self.m[k] = qc[k]
        self.refs = config.get("references", [])
        self.controls = config.get("controls", [])
        self.idx = {
            (r.construct, r.replicate, r.time): i
            for i, r in self.m.iterrows()
            if r.sample_type == "experimental"
        }
        self.exp = np.array(list(self.idx.values()))
        self.base = np.array(
            [self.idx.get((r.construct, r.replicate, self.ts[0]), i) for i, r in self.m.iterrows()]
        )
        self.n = self.m.matched_reads.to_numpy(np.int64)
        r = pd.read_csv(path / "reference_library.csv", dtype=str, na_filter=False)
        for table in (r, qc):
            for k, value in [("library_type", "classic"), ("experiment", params["experiment"])]:
                require(k not in table or (table[k] == value).all(), f"Inconsistent {k}")
        require(
            (r[["peptide_id", "Name", "synonym_id", "dna_sequence", "amino_acid_sequence"]] != "")
            .all()
            .all(),
            "Missing reference identity",
        )
        if "expected_synonym_count" in r:
            require(
                (
                    r.groupby("peptide_id").Name.transform("size")
                    == r.expected_synonym_count.astype(int)
                ).all(),
                "Reference synonym count mismatch",
            )
        require(
            r.Name.is_unique
            and r.dna_sequence.is_unique
            and not r.duplicated(["peptide_id", "synonym_id"]).any()
            and r.groupby("peptide_id").amino_acid_sequence.nunique().max() == 1
            and (r.mapping_status == "unique").all(),
            "Inconsistent or ambiguous references",
        )
        self.ref = r
        peptides = r.drop_duplicates("peptide_id").set_index("peptide_id")
        self.ids = peptides.index
        self.syns = sorted(r.synonym_id.unique(), key=int)
        self.count = read_matrix(
            path / "peptide_counts.csv",
            self.m,
            peptides,
            "peptide_id",
            ["amino_acid_sequence"],
            self.config,
        )
        dna = read_matrix(
            path / "dna_counts.csv",
            self.m,
            r.set_index("Name"),
            "Name",
            ["peptide_id", "synonym_id", "dna_sequence", "amino_acid_sequence"],
            self.config,
        )
        self.dna = np.full((*self.count.shape, len(self.syns)), np.nan)
        self.dna[
            :, self.ids.get_indexer(r.peptide_id), pd.Index(self.syns).get_indexer(r.synonym_id)
        ] = dna
        require(np.array_equal(np.nansum(self.dna, axis=2), self.count), "DNA-to-peptide mismatch")
        for label, x in [("dna", dna), ("peptide", self.count)]:
            k = f"detected_{label}_count"
            if k in self.m:
                require(((x > 0).sum(1) == self.m[k]).all(), "Detection mismatch")
        self.freq = frequencies(self.count, self.n)
        self.log = logfreq(self.count, self.n, p)
        self.change = self.log - self.log[self.base]
        self.eligible = self.count[self.base] >= threshold
        self.m["peptides_at_threshold"] = (self.count >= threshold).sum(1)
        self.m["dna_at_threshold"] = (dna >= dna_threshold).sum(1)
        self.m["label"] = [
            f"C{self.cs.index(r.construct) + 1:02d} {r.replicate} T{r.time}"
            if r.sample_type != "input"
            else "Input"
            for _, r in self.m.iterrows()
        ]

    def profiles(self):
        for t in self.ts:
            yield f"T{t}", t, self.log, np.ones_like(self.eligible)
        for t in self.ts[1:]:
            yield f"T{t}/T{self.ts[0]}", t, self.change, self.eligible

    def coverage(self, out):
        m = self.m
        save(out / "sample_metadata.csv", m)
        stats = []
        for t in [None] + self.ts:
            ix = m.index[m.time.isna() if t is None else m.time == t]
            if len(ix):
                stats.append(
                    {
                        "time": "input" if t is None else f"T{t}",
                        "samples": len(ix),
                        "median_detected": np.median((self.count[ix] > 0).sum(1)),
                        "median_eligible": np.median(m.peptides_at_threshold.iloc[ix]),
                        "all_eligible": (self.count[ix] >= self.threshold).all(axis=0).sum(),
                    }
                )
        save(out / "coverage.csv", stats)
