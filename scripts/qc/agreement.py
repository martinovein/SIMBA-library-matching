"""Replicate and reference comparisons. Equal labels do not imply pairing."""

from itertools import combinations, product

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .core import agreement, describe, save


def heat(report, name, frame, title):
    fig, ax = plt.subplots(
        figsize=(max(7, len(frame.columns) * 1.25), max(4, len(frame) * 0.35 + 2))
    )
    a = frame.to_numpy()
    im = ax.imshow(a, aspect="auto", cmap="viridis", vmin=min(0, frame.min().min()), vmax=1)
    ax.set_xticks(range(len(frame.columns)), frame.columns, rotation=35, ha="right")
    ax.set_yticks(range(len(frame)), frame.index)
    for (i, j), v in np.ndenumerate(a):
        if np.isfinite(v):
            ax.text(
                j,
                i,
                f"{v:.2f}",
                ha="center",
                va="center",
                color="white" if im.norm(v) < 0.55 else "black",
            )
    ax.set_title(title)
    fig.colorbar(im, ax=ax, label="Spearman ρ")
    report.figure(fig, name)


def replicates(s, out, report):
    pairs, summary, ranks = [], [], []
    for label, t, data, ok in s.profiles():
        for c in s.cs:
            info = {"construct": c, "profile": label}
            group = []
            for a, b in combinations(s.rs, 2):
                i, j = [s.idx[c, r, t] for r in (a, b)]
                mask = ok[i] & ok[j]
                x, y = data[i, mask], data[j, mask]
                report.scatter(f"{c} | {label} | {a} vs {b}", x, y)
                group.append(dict(**info, left=a, right=b, **agreement(x, y)))
            pairs.extend(group)
            if group:
                g = pd.DataFrame(group)
                summary.append(
                    dict(
                        **info,
                        median_rho=g.spearman.median(),
                        median_pearson=g.pearson.median(),
                        gap=g.spearman.max() - g.spearman.min(),
                        min_features=g.n.min(),
                    )
                )
                for r in s.rs:
                    vals = g.loc[(g.left == r) | (g.right == r), "spearman"]
                    ranks.append(
                        dict(**info, replicate=r, mean_rho=vals.mean(), comparisons=vals.count())
                    )
    frame = report.table(out, "pairs", pairs)
    if not frame.empty:
        rank = pd.DataFrame(ranks)
        rank["discordance_rank"] = rank.groupby(["construct", "profile"]).mean_rho.rank(
            method="min"
        )
        report.table(out, "discordance", rank)
        stats = report.table(out, "replicates", summary)
        heat(
            report,
            "replicates",
            stats.pivot(index="construct", columns="profile", values="median_rho"),
            "Median replicate agreement",
        )
        frame = frame.assign(pair=frame.left + " / " + frame.right)
        heat(
            report,
            "pairwise",
            frame.pivot(index=["construct", "profile"], columns="pair", values="spearman"),
            "Within-construct agreement",
        )


def methods(a, b, counts, base, n, n0, p):
    pooled = np.log2((counts.sum(0) + p) / sum(n)) - np.log2((base.sum(0) + p) / sum(n0))
    return {"A": a, "B": b, "C": (a + b) / 2, "D": pooled}


def references(s, out, report):
    cross, strata, differences, sensitivity, independent, estimates, depths = (
        [],
        [],
        [],
        [],
        [],
        [],
        [],
    )
    a, b = s.refs
    for label, t, data, ok in s.profiles():
        for r, q in product(s.rs, repeat=2):
            i, j = s.idx[a, r, t], s.idx[b, q, t]
            mask = ok[i] & ok[j]
            x, y = data[i, mask], data[j, mask]
            info = {"profile": label, "left": r, "right": q, "same_label": r == q}
            cross.append(dict(**info, **agreement(x, y)))
            report.scatter(f"{label} | A {r} vs B {q}", x, y, True)
            depth = s.count[s.base[[i, j]]][:, mask].min(0)
            for low, high in [(0, 10), (10, 30), (30, 100), (100, np.inf)]:
                z = (depth >= low) & (depth < high)
                strata.append(dict(**info, min_t0=low, **agreement(x[z], y[z])))
    frame = report.table(out, "cross", cross)
    report.table(out, "strata", strata)
    heat(
        report,
        "cross",
        frame.pivot(index=["profile", "left"], columns="right", values="spearman"),
        "Series A (rows) vs B (columns)",
    )
    for t in s.ts[1:]:
        profiles = {}
        for r in s.rs:
            ix = [s.idx[c, r, t] for c in s.refs]
            base = s.base[ix]
            valid = s.eligible[ix].all(0)
            ref = methods(*s.change[ix], s.count[ix], s.count[base], s.n[ix], s.n[base], s.p)
            profiles[r] = valid, ref
            info = {"time": t, "replicate": r}
            estimates.append(
                pd.DataFrame(
                    dict(**info, peptide_id=s.ids[valid], **{k: v[valid] for k, v in ref.items()})
                )
            )
            depths.append(
                dict(
                    **info,
                    A_fraction=s.n[ix[0]] / s.n[ix].sum(),
                    A_fraction_baseline=s.n[base[0]] / s.n[base].sum(),
                    **describe(abs(ref["C"] - ref["D"])[valid]),
                )
            )
            for l, h in combinations(ref, 2):
                differences.append(
                    dict(
                        **info,
                        methods=l + "-" + h,
                        **agreement(ref[l][valid], ref[h][valid]),
                        **{"diff_" + k: v for k, v in describe((ref[l] - ref[h])[valid]).items()},
                    )
                )
                for c in s.cs:
                    if c in s.refs:
                        continue
                    i = s.idx[c, r, t]
                    mask = valid & s.eligible[i]
                    x, y = [(s.change[i] - ref[k])[mask] for k in (l, h)]
                    sensitivity.append(
                        dict(
                            **info,
                            construct=c,
                            methods=l + "-" + h,
                            sign_flips=((x * y) < 0).sum(),
                            **agreement(x, y),
                        )
                    )
        for r, q in combinations(s.rs, 2):
            mr, u = profiles[r]
            mq, v = profiles[q]
            mask = mr & mq
            for k in u:
                for h in sorted({k, "A", "B"}):
                    independent.append(
                        dict(
                            time=t,
                            left=r,
                            right=q,
                            method=k,
                            other=h,
                            **agreement(u[k][mask], v[h][mask]),
                        )
                    )
    if estimates:
        save(out / "estimates.csv.gz", pd.concat(estimates))
    for name, rows in [
        ("methods", differences),
        ("subtraction", sensitivity),
        ("independent", independent),
        ("depth", depths),
    ]:
        report.table(out, name, rows)
