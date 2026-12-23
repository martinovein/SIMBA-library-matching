"""Sample geometry and clustering, with one shared feature mask per fit."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist, squareform
from scipy.stats import rankdata

from .core import clr, corr, save


def overview(s, m, x, f, report):
    fig, axes = plt.subplots(1, 3, figsize=(16, 6.8), layout="constrained")
    for ax, col in zip(axes, ["time", "construct", "replicate"]):
        labels = m[col].unique()
        for i, k in enumerate(labels):
            mask = m[col] == k
            for role, marker in [("test", "o"), ("reference 1", "s"), ("reference 2", "D")]:
                subset = mask & (m["class"] == role)
                if subset.any():
                    ax.scatter(
                        *x[subset.to_numpy(bool)].T,
                        marker=marker,
                        color=report.color(i),
                        edgecolors="white" if role == "test" else "black",
                        lw=0.6,
                        label=str(k),
                        alpha=0.85,
                        s=44,
                    )
        handles = dict(zip(*ax.get_legend_handles_labels()[::-1]))
        ax.legend(
            handles.values(),
            handles.keys(),
            loc="upper center",
            bbox_to_anchor=(0.5, -0.15),
            fontsize=9,
            ncol=2 if col == "construct" else 3,
            frameon=False,
        )
        ax.set(title=col.capitalize(), xlabel=f"PC1 ({f[0]:.1%})", ylabel=f"PC2 ({f[1]:.1%})")
    fig.suptitle("Global CLR  ·  square = reference A, diamond = reference B")
    report.figure(fig, "global_pca")


def pca(x):
    z = x - x.mean(axis=0)
    u, d, v = np.linalg.svd(z, full_matrices=False)
    k = (d > np.finfo(float).eps * max(x.shape) * d[0]).sum()
    v = v[:k]
    signs = np.sign(v[np.arange(k), np.argmax(abs(v), axis=1)])
    return u[:, :k] * (d[:k] * signs), d[:k] ** 2 / (d**2).sum(), v * signs[:, None]


def cluster(m, x, name, out, report):
    metrics = {"euclidean": pdist(x)}
    rank_neighbor = None
    if x.shape[1] >= 3 and np.ptp(x, axis=1).min() > 0:
        metrics["rank"] = np.clip(pdist(rankdata(x, axis=1), "correlation"), 0, 2)
    for metric, dist in metrics.items():
        key = name + "_" + metric
        order = leaves_list(linkage(dist, method="average", optimal_ordering=True))
        labels = m.condition.to_numpy()[order]
        a = squareform(dist)[np.ix_(order, order)]

        def export(y, suffix, labels=labels, key=key):
            pd.DataFrame(y, index=labels, columns=labels).to_csv(out / (key + suffix + ".csv"))

        export(a, "_distance")
        if metric == "rank":
            ranked = squareform(dist)
            np.fill_diagonal(ranked, np.inf)
            rank_neighbor = ranked.argmin(1)
            a = 1 - a
            export(a, "_similarity")
        fig, ax = plt.subplots(figsize=(11, 11) if len(order) > 50 else (8, 8))
        im = ax.imshow(a, cmap="viridis" if metric == "rank" else "magma_r")
        tick = np.arange(len(order))
        labels = m.label.to_numpy()[order]
        ax.set_yticks(tick, labels, fontsize=6.6 if len(order) > 50 else 9)
        ax.set_xticks(tick, labels, rotation=90, fontsize=6.6 if len(order) > 50 else 9)
        ax.tick_params(length=0)
        fig.colorbar(
            im, ax=ax, shrink=0.67, label="Spearman ρ" if metric == "rank" else "Euclidean distance"
        )
        ax.set_title(name + "  ·  average linkage  /  " + metric)
        report.figure(fig, key)
    return rank_neighbor


def similarity(s, out, report):
    sets = [("Global", s.exp), ("With_input", np.arange(len(s.m)))]
    sets += [
        (label.replace("/", "_"), s.m.index[s.m.time == t].to_numpy())
        for label, t, _, _ in s.profiles()
    ]
    fits, tech, grouping, variance = [], [], [], []
    for name, ix in sets:
        paired = "_" in name and name != "With_input"
        mask = s.eligible[ix].all(0) if paired else np.ones(len(s.ids), bool)
        info = {"profile": name, "samples": len(ix), "features": mask.sum()}
        if len(ix) < 2 or not mask.any():
            fits.append(dict(**info, status="insufficient"))
            continue
        x = s.change[ix][:, mask] if paired else clr(s.count[ix], s.p)
        m = s.m.iloc[ix].reset_index(drop=True)
        neighbors = cluster(m, x, name, out, report)
        scores_primary = pca(x)
        fits.append(
            dict(
                **info,
                status="fit",
                log_distance_rho=corr(pdist(x), pdist(s.log[ix]), True) if not paired else np.nan,
            )
        )
        for factor in ["time", "construct", "replicate"]:
            if m[factor].isna().any() or m[factor].nunique() < 2:
                continue
            z = x - x.mean(0)
            groups = m.groupby(factor).indices.values()
            between = sum(len(g) * np.sum(z[g].mean(0) ** 2) for g in groups)
            same = np.equal.outer(m[factor].to_numpy(), m[factor].to_numpy())
            score = pd.DataFrame(scores_primary[0][:, :2])
            shares = score.groupby(m[factor]).transform("mean").var() / score.var()
            d = squareform(pdist(x))
            np.fill_diagonal(d, np.inf)
            grouping.append(
                dict(
                    **info,
                    factor=factor,
                    groups=len(groups),
                    variance_fraction=between / (z * z).sum() if np.any(z) else np.nan,
                    nearest_same=same[np.arange(len(ix)), d.argmin(1)].mean(),
                    nearest_rank_same=same[np.arange(len(ix)), neighbors].mean()
                    if neighbors is not None
                    else np.nan,
                    **{f"PC{k + 1}_fraction": v for k, v in shares.items()},
                    random_same=(same.sum() - len(ix)) / (len(ix) * (len(ix) - 1)),
                )
            )
        for key, a in [(name, x)] + ([] if paired else [(name + "_log", s.log[ix])]):
            scores, frac, vectors = scores_primary if key == name else pca(a)
            if not len(frac):
                continue
            cols = [f"PC{i + 1}" for i in range(len(frac))]
            save(
                out / (key + "_scores.csv"),
                pd.concat([m, pd.DataFrame(scores, columns=cols)], axis=1),
            )
            save(
                out / (key + "_loadings.csv.gz"),
                pd.DataFrame(vectors.T, index=s.ids[mask], columns=cols).reset_index(),
            )
            variance.extend({"fit": key, "component": c, "fraction": f} for c, f in zip(cols, frac))
            for j in range(min(3, len(cols))):
                for col in [
                    "matched_reads",
                    "total_reads",
                    "overall_matching_fraction",
                    "dna_coverage",
                    "peptide_coverage",
                ]:
                    if col in m:
                        tech.append(
                            {
                                "fit": key,
                                "component": cols[j],
                                "metric": col,
                                "spearman": corr(scores[:, j], m[col], True),
                            }
                        )
            if len(frac) < 2:
                continue
            report.points[key] = {
                "rows": ix.tolist(),
                "xy": scores[:, :2].tolist(),
                "variance": frac[:2].tolist(),
            }
            if key == "Global":
                overview(s, m, scores[:, :2], frac, report)
                trajectories(s, m, scores[:, :2], frac, report)
    report.table(out, "fits", fits)
    report.table(out, "grouping", grouping)
    report.table(out, "technical", tech)
    v = save(out / "variance.csv", variance)
    if not v.empty:
        fig, ax = plt.subplots(figsize=(9, 5))
        for k, g in v.groupby("fit", sort=False):
            if not k.endswith("_log"):
                ax.plot(np.arange(1, min(15, len(g)) + 1), 100 * g.fraction[:15], ".-", label=k)
        ax.set(
            title="Explained variance · first 15 components",
            xlabel="Component",
            ylabel="Variance (%)",
        )
        ax.legend()
        report.figure(fig, "scree")


def trajectories(s, m, x, f, report):
    fig, axes = report.panels(len(s.cs) + 1)
    for j, c in enumerate(s.cs):
        for k, r in enumerate(s.rs):
            ids = m.index[(m.construct == c) & (m.replicate == r)]
            y = x[ids[np.argsort(m.time.iloc[ids].to_numpy())]]
            for ax in [axes[0], axes[j + 1]]:
                ax.plot(*y.T, color=report.color(k), alpha=0.45 if ax == axes[0] else 0.9, label=r)
                for l, pt in enumerate(y):
                    ax.scatter(*pt, marker="o^sDPv"[l % 6], color=report.color(k), s=30)
        axes[j + 1].set_title(c)
    axes[0].set_title("All constructs")
    axes[1].legend(fontsize=8)
    fig.supxlabel(f"Global CLR PC1 ({f[0]:.1%})")
    fig.supylabel(f"PC2 ({f[1]:.1%})")
    fig.suptitle(" → ".join(f"{'●▲■◆✚▼'[i % 6]} T{t}" for i, t in enumerate(s.ts)))
    report.figure(fig, "trajectories")
