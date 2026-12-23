"""DNA-level diagnostics. Missing encodings remain NaN throughout."""

import warnings
from itertools import combinations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .core import agreement, describe, logfreq, save


def variation(x):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        med = np.nanmedian(x, 1)
        span = np.nanmax(x, 1) - np.nanmin(x, 1)
        sd = np.nanstd(x, axis=1, ddof=1)
        mad = np.nanmedian(abs(x - med[:, None]), 1)
    n = np.isfinite(x).sum(1)
    span[n < 2] = mad[n < 2] = np.nan
    return {
        "evaluable": n,
        "median": med,
        "sd": sd,
        "span": span,
        "mad": mad,
        "max_difference": span,
    }


def synonyms(s, out, report):
    levels = sorted({5, 10, 20, s.dna_threshold})
    log = logfreq(s.dna, s.n, s.p)
    changes = log - log[s.base]
    initial, details, pairs, retained, depth, omissions = [], [], [], [], [], []
    for i, row in s.m.iterrows():
        info = {
            "condition": row.condition,
            "construct": row.construct,
            "replicate": row.replicate,
            "time": row.time,
        }
        d = s.dna[i]
        if i == s.base[i]:
            with np.errstate(invalid="ignore"):
                share = d / s.count[i, :, None]
            maximum = np.max(np.where(np.isnan(share), -1, share), 1)
            maximum[maximum < 0] = np.nan
            init = pd.DataFrame(
                dict(
                    **info,
                    peptide_id=s.ids,
                    expected=np.isfinite(d).sum(1),
                    detected=(d > 0).sum(1),
                    largest_share=maximum,
                    **{"share_" + k: share[:, j] for j, k in enumerate(s.syns)},
                    **{f"at_{l}": (d >= l).sum(1) for l in levels},
                )
            )
            details.append(init)
            initial.append(
                dict(
                    **info,
                    missing=(init.detected < init.expected).mean(),
                    dominant=(init.largest_share.dropna() >= 0.8).mean(),
                    undetected=(init.detected == 0).sum(),
                    **describe(maximum),
                )
            )
            continue
        base = s.dna[s.base[i]]
        for k, name in enumerate(s.syns):
            now = s.count[i] - d[:, k]
            before = s.count[s.base[i]] - base[:, k]
            valid = before >= s.threshold
            shift = (
                np.log2((now + s.p) / s.n[i])
                - np.log2((before + s.p) / s.n[s.base[i]])
                - s.change[i]
            )
            omissions.append(dict(**info, omitted=name, **describe(abs(shift[valid]))))
        for l in levels:
            x = np.where(base >= l, changes[i], np.nan)
            stats = variation(x)
            n = stats["evaluable"]
            low = np.where(base >= l, base, np.inf).min(1)
            low[n == 0] = np.nan
            if l == s.dna_threshold:
                detail = pd.DataFrame(
                    dict(
                        **info,
                        peptide_id=s.ids,
                        min_initial=low,
                        **stats,
                        **{"change_" + k: x[:, j] for j, k in enumerate(s.syns)},
                    )
                )
                detail.to_csv(
                    out / "variation.csv.gz",
                    mode="a",
                    header=i == s.exp[s.base[s.exp] != s.exp][0],
                    compression={"method": "gzip", "compresslevel": 1},
                    index=False,
                    na_rep="NA",
                )
            for j, k in combinations(range(len(s.syns)), 2):
                result = agreement(x[:, j], x[:, k])
                pairs.append(
                    dict(
                        **info,
                        threshold=l,
                        pair=s.syns[j] + " vs " + s.syns[k],
                        fraction=result["n"] / len(n),
                        **result,
                    )
                )
            for k in range(len(s.syns) + 1):
                mask = n == k
                retained.append(
                    dict(
                        **info,
                        threshold=l,
                        evaluable=k,
                        peptides=mask.sum(),
                        fraction=mask.mean(),
                        median_sd=pd.Series(stats["sd"][mask]).median(),
                        median_mad=pd.Series(stats["mad"][mask]).median(),
                        **describe(stats["span"][mask]),
                    )
                )
            for a, b in [(0, 5), (5, 10), (10, 20), (20, 50), (50, 100), (100, np.inf)]:
                mask = (low >= a) & (low < b) & (n >= 2)
                depth.append(
                    dict(**info, threshold=l, min_depth=a, **describe(stats["span"][mask]))
                )
    representation = save(out / "representation.csv.gz", pd.concat(details))
    representation["absent"] = representation.detected < representation.expected
    representation["dominant"] = (representation.largest_share >= 0.8).where(
        representation.detected > 0
    )
    representation["sample_group"] = np.where(representation.time.isna(), "input", "baseline")
    report.table(
        out,
        "representation_summary",
        representation.groupby("sample_group")
        .agg(
            observations=("expected", "size"),
            missing_fraction=("absent", "mean"),
            dominant_fraction=("dominant", "mean"),
            median_max_share=("largest_share", "median"),
            **{f"mean_at_{l}": (f"at_{l}", "mean") for l in levels},
        )
        .reset_index(),
    )
    for name, rows in [
        ("initial", initial),
        ("synonym_pairs", pairs),
        ("retention", retained),
        ("by_depth", depth),
        ("omissions", omissions),
    ]:
        report.table(out, name, rows)
    if pairs:
        df = pd.DataFrame(pairs)
        fig, axes = plt.subplots(1, 2, figsize=(10, 4))
        for t, g in df.groupby("time"):
            for ax, k in zip(axes, ["spearman", "fraction"]):
                ax.plot(g.groupby("threshold")[k].median(), "o-", label=f"T{t}")
                ax.set(xlabel="Minimum baseline reads per DNA", ylabel="Median " + k, xticks=levels)
                ax.legend()
        fig.suptitle("Synonymous pairs  ·  agreement and retention")
        report.figure(fig, "synonyms")
