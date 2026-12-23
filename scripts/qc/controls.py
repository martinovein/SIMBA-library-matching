"""Configured peptide controls and separate encoding trajectories."""

import numpy as np
import pandas as pd

from .core import agreement, describe, require, save


def measurement(x, n, i, j, p, threshold):
    change = np.nan if j is None else np.log2((x[i] + p) / n[i]) - np.log2((x[j] + p) / n[j])
    return {
        "count": int(x[i]),
        "frequency": x[i] / n[i],
        "cpm": x[i] / n[i] * 1e6,
        "low": x[i] < threshold,
        "low_baseline": None if j is None else x[j] < threshold,
        "log2_change": change,
        "fold": 2**change,
        "raw_fold": x[i] / n[i] / (x[j] / n[j]) if j is not None and x[j] > 0 else np.nan,
    }


def controls(s, out, report):
    peptide, dna, disc, refs, concordance = [], [], [], [], []
    require(len({c["name"] for c in s.controls}) == len(s.controls), "Repeated control name")
    for c in s.controls:
        ref = s.ref[s.ref.amino_acid_sequence == c["sequence"]]
        if "id" in c:
            ref = ref[ref.peptide_id == c["id"]]
        require(ref.peptide_id.nunique() == 1, f"Missing or ambiguous control {c['name']}")
        refs.append(
            ref.assign(control=c["name"])[
                ["control", "peptide_id", "amino_acid_sequence", "synonym_id", "Name"]
            ]
        )
        k = s.ids.get_loc(ref.peptide_id.iloc[0])
        for i, row in s.m.iterrows():
            j = None if row.sample_type == "input" else s.base[i]
            meta = {
                "control": c["name"],
                "role": c["role"],
                "condition": row.condition,
                "construct": row.construct,
                "time": row.time,
                "replicate": row.replicate,
            }
            peptide.append(
                dict(
                    **meta,
                    detected=(s.dna[i, k] > 0).sum(),
                    **measurement(s.count[:, k], s.n, i, j, s.p, s.threshold),
                )
            )
            for syn in ref.synonym_id:
                x = s.dna[:, k, s.syns.index(syn)]
                dna.append(
                    dict(**meta, synonym=syn, **measurement(x, s.n, i, j, s.p, s.dna_threshold))
                )
    save(out / "control_ids.csv", pd.concat(refs))
    pep = report.table(out, "controls", peptide)
    seq = report.table(out, "encodings", dna)
    for (name, t), g in seq[seq.time.isin(s.ts[1:])].groupby(["control", "time"]):
        z = g.pivot(index="condition", columns="synonym", values="log2_change")
        for i, a in enumerate(z.columns):
            for b in z.columns[i + 1 :]:
                concordance.append(
                    dict(
                        control=name,
                        time=t,
                        left=a,
                        right=b,
                        **agreement(z[a].to_numpy(), z[b].to_numpy()),
                    )
                )
    report.table(out, "encoding_agreement", concordance)
    for _, g in pep[pep.time.isin(s.ts[1:])].groupby("condition"):
        for a in g[g.role == "positive"].itertuples():
            for b in g[g.role == "negative"].itertuples():
                disc.append(
                    {
                        "condition": a.condition,
                        "construct": a.construct,
                        "replicate": a.replicate,
                        "time": a.time,
                        "positive": a.control,
                        "negative": b.control,
                        "ratio": a.fold / b.fold,
                        "log2_difference": a.log2_change - b.log2_change,
                        "above": a.fold > b.fold,
                        "raw_ratio": a.raw_fold / b.raw_fold if b.raw_fold > 0 else np.nan,
                        "low": a.low or b.low or a.low_baseline or b.low_baseline,
                    }
                )
    d = report.table(out, "discrimination", disc)
    if disc:
        report.table(
            out,
            "discrimination_summary",
            [
                dict(
                    time=t,
                    positive=a,
                    negative=b,
                    above=g.above.sum(),
                    exceptions=(~g.above).sum(),
                    **describe(g.ratio),
                )
                for (t, a, b), g in d.groupby(["time", "positive", "negative"])
            ],
        )
    report.table(
        out,
        "control_summary",
        [
            dict(control=c, time=t, raw_median=g.raw_fold.median(), **describe(g.fold))
            for (c, t), g in pep.groupby(["control", "time"])
        ],
    )
    for c in s.controls:
        name = c["name"]
        color = c.get("color", "C0")
        for metric, unit in [
            ("frequency", "Matched fraction"),
            ("fold", "Fold vs baseline"),
            ("log2_change", "Log₂ change"),
            ("synonyms", "DNA log₂ change"),
        ]:
            df = seq if metric == "synonyms" else pep
            df = df[(df.control == name) & df.time.notna()]
            fig, axes = report.panels(len(s.cs), share=False)
            for ax, construct in zip(axes, s.cs):
                g = df[df.construct == construct]
                for i, r in enumerate(s.rs):
                    h = g[g.replicate == r].sort_values("time")
                    if metric == "synonyms":
                        for j, (syn, v) in enumerate(h.groupby("synonym")):
                            ax.plot(
                                v.time,
                                v.log2_change,
                                ["-", "--", ":", "-."][j % 4],
                                marker="o^sDPv"[i % 6],
                                color=color,
                                alpha=0.72,
                                label=f"DNA {syn}" if i == 0 else None,
                            )
                    else:
                        ax.plot(
                            h.time,
                            h[metric],
                            marker="o^sDPv"[i % 6],
                            ls=["-", "--", ":", "-."][i % 4],
                            label=r,
                            color=color,
                            alpha=0.8,
                        )
                        if metric == "frequency":
                            ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
                ax.set_title(construct, fontsize=10)
                ax.set_xticks(s.ts)
                ax.grid(alpha=0.2)
            axes[0].legend(fontsize=8)
            fig.suptitle(
                name + "  ·  " + "   ".join(f"{'●▲■◆✚▼'[i % 6]} {r}" for i, r in enumerate(s.rs))
            )
            fig.supxlabel("Time")
            fig.supylabel(unit + "  ·  independent panel scales")
            report.figure(fig, f"control_{s.controls.index(c) + 1}_{metric}")
