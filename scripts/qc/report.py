"""Portable, offline review with linked tables and vector graphics."""

import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .core import save

SECTIONS = {
    "similarity": "Global similarity",
    "replicates": "Replicate agreement",
    "references": "Reference sensitivity",
    "synonyms": "Synonymous DNA",
    "controls": "Control trajectories",
}


class Report:
    palette = (
        "#1767ad",
        "#db6714",
        "#09836b",
        "#a34488",
        "#6258b3",
        "#886442",
        "#c82f44",
        "#388dae",
        "#797a12",
        "#475169",
        "#00605c",
        "#272727",
    )

    def color(self, i):
        return self.palette[i % len(self.palette)]

    def __init__(self, s, out):
        self.s, self.out = s, out
        self.points = {}
        self.sections = {}
        self.frames = {}
        (out / "figures").mkdir()
        plt.rcParams.update(
            {
                "svg.fonttype": "none",
                "axes.spines.top": False,
                "axes.spines.right": False,
                "font.size": 10,
                "axes.titlepad": 10,
                "axes.labelcolor": "#173950",
            }
        )

    def section(self, key):
        self.current = {
            "key": key,
            "title": SECTIONS[key],
            "tables": {},
            "figures": [],
            "scatter": {},
        }
        self.sections[key] = self.current
        path = self.out / f"{list(SECTIONS).index(key) + 1:02}_{key}"
        path.mkdir()
        return path

    def table(self, out, name, rows):
        f = save(out / (name + ".csv"), rows)
        if not f.empty:
            self.frames[name] = f
            self.current["tables"][name] = {
                "path": out.name + "/" + name + ".csv",
                "rows": json.loads(f.to_json(orient="records", double_precision=5)),
            }
        return f

    def panels(self, n, share=True):
        cols = min(3, n)
        rows = math.ceil(n / cols)
        fig, ax = plt.subplots(
            rows,
            cols,
            figsize=(cols * 4.4, rows * 3.1 + 0.5),
            squeeze=False,
            sharex=share,
            sharey=share,
            layout="constrained",
        )
        for a in ax.flat[n:]:
            a.remove()
        return fig, ax.flatten()[:n]

    def figure(self, fig, key):
        for ext in ("svg", "png"):
            fig.savefig(self.out / "figures" / (key + "." + ext), dpi=155, bbox_inches="tight")
        plt.close(fig)
        self.current["figures"].append(key)

    def scatter(self, name, x, y, extra=False):
        if not len(x):
            return
        dest = self.current["scatter"]

        def bins(a, b, shared):
            lim = [min(a.min(), b.min()), max(a.max(), b.max())]
            z, u, v = np.histogram2d(a, b, bins=55, range=[lim, lim] if shared else None)
            i, j = np.nonzero(z)
            return [u[0], u[-1], v[0], v[-1], np.column_stack([i, j, z[i, j]]).astype(int).tolist()]

        dest[name] = {"Pair": bins(x, y, True)}
        if extra:
            dest[name]["Difference vs mean"] = bins((x + y) / 2, x - y, False)
            h, e = np.histogram(x - y, 55)
            dest[name]["Difference distribution"] = [e[0], e[-1], 0, int(h.max()), h.tolist()]

    def overview(self):
        s = self.s
        lines = [
            (
                f"{len(s.m)} samples · {len(s.ids):,} peptides · {len(s.ref):,} DNA entries · "
                f"{s.n.sum():,} matched reads. All matrix totals reconcile."
            ),
            (
                f"{s.eligible[s.exp].all(0).sum():,} peptides meet the {s.threshold}-read minimum "
                "in every experimental baseline."
            ),
        ]
        for name, group, value in [
            ("grouping", "factor", "variance_fraction"),
            ("replicates", "profile", "median_rho"),
            ("cross", "profile", "spearman"),
            ("synonym_pairs", "time", "spearman"),
        ]:
            if name in self.frames:
                f = self.frames[name]
                if name == "grouping":
                    f = f[f.profile == "Global"]
                if name == "synonym_pairs":
                    f = f[f.threshold == s.dna_threshold]
                lines.append(
                    {
                        "grouping": "Global CLR variance by factor (separate fits)",
                        "replicates": "Median within-construct Spearman",
                        "cross": "Median cross-series Spearman, all labels",
                        "synonym_pairs": "Median DNA pair Spearman by post-baseline time",
                    }[name]
                    + " · "
                    + " / ".join(
                        f"{k} {x:.3f}"
                        for k, x in f.groupby(group, sort=False)[value].median().items()
                    )
                )
        if "discrimination_summary" in self.frames:
            for r in self.frames["discrimination_summary"].itertuples():
                lines.append(
                    f"T{r.time} · {r.positive} exceeded {r.negative} in {r.above}/{r.n} comparisons."
                )
        if "subtraction" in self.frames:
            sub = self.frames["subtraction"]
            for label, g in sub[sub.methods.isin(["A-B", "C-D"])].groupby(["time", "methods"]):
                lines.append(
                    f"T{label[0]} · {label[1]} reference sensitivity · median sample shift "
                    f"{g.median_absolute.median():.3f} log₂ units (absolute), "
                    f"median sign reversal {(g.sign_flips / g.n).median():.1%}."
                )
        if "discrimination" in self.frames:
            for r in self.frames["discrimination"].query("above == False").itertuples():
                lines.append(f"Review {r.condition} · {r.positive} / {r.negative} = {r.ratio:.3f}.")
        return lines

    def finish(self):
        lines = self.overview()
        base = Path(__file__).parent
        methods = (base / "methods.md").read_text(encoding="utf8")
        (self.out / "SUMMARY.md").write_text(
            "# Experimental QC\n\n" + "\n\n".join(lines) + "\n\n" + methods, encoding="utf8"
        )
        links = [p.relative_to(self.out).as_posix() for p in sorted(self.out.glob("*/*.csv"))]
        payload = {
            "summary": lines,
            "palette": self.palette,
            "samples": json.loads(self.s.m.to_json(orient="records", double_precision=12)),
            "experiment": self.s.config["experiment"],
            "sections": list(self.sections.values()),
            "points": self.points,
            "methods": methods,
            "links": links,
        }
        template = (base / "review.html").read_text(encoding="utf8")
        (self.out / "index.html").write_text(
            template.replace(
                "__DATA__", json.dumps(payload, allow_nan=False).replace("<", r"\u003c")
            ),
            encoding="utf8",
        )
