"""Simulate plates with an edge effect under four layouts and two analyses.
Writes figures/demo.png and results/summary.csv."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from plate import (plate_artefact, column_layout, checkerboard_layout,
                   random_layout, interior_only_mask, simulate_plate,
                   median_polish, ROWS, COLS)

SEED = 29
N_SIM = 500
TRUE_EFFECT = 0.4

LAYOUTS = {
    "columns (left vs right)": column_layout,
    "alternating columns": checkerboard_layout,
    "fully randomised": random_layout,
}


def analyse(values, design, mask=None, polish=False):
    v = values.copy()
    if polish:
        v, _ = median_polish(v)
    if mask is None:
        mask = np.ones_like(design, dtype=bool)
    a = v[(design == 0) & mask]
    b = v[(design == 1) & mask]
    return float(b.mean() - a.mean()), float(stats.ttest_ind(a, b).pvalue)


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(SEED)

    rows = []
    for layout_name, layout_fn in LAYOUTS.items():
        for analysis, kwargs in (("raw", {}),
                                 ("interior wells only",
                                  {"mask": interior_only_mask()}),
                                 ("median polish", {"polish": True})):
            null_p, est, eff_p = [], [], []
            for _ in range(N_SIM):
                design = layout_fn(rng)
                null_p.append(analyse(simulate_plate(rng, design, 0.0),
                                      design, **kwargs)[1])
                e, p = analyse(simulate_plate(rng, design, TRUE_EFFECT),
                               design, **kwargs)
                est.append(e)
                eff_p.append(p)
            rows.append(dict(layout=layout_name, analysis=analysis,
                             false_positive_rate=float(np.mean(np.array(null_p) < 0.05)),
                             mean_estimate=float(np.mean(est)),
                             bias=float(np.mean(est) - TRUE_EFFECT),
                             power=float(np.mean(np.array(eff_p) < 0.05))))
    df = pd.DataFrame(rows)
    df.to_csv("results/summary.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))

    ax = axes[0]
    im = ax.imshow(plate_artefact(), cmap="magma")
    ax.set_xticks(range(COLS), range(1, COLS + 1), fontsize=7)
    ax.set_yticks(range(ROWS), list("ABCDEFGH"), fontsize=7)
    ax.set_title("The plate artefact (no samples involved)")
    fig.colorbar(im, ax=ax, label="systematic offset")

    ax = axes[1]
    x = np.arange(len(LAYOUTS))
    width = 0.26
    for i, analysis in enumerate(["raw", "interior wells only", "median polish"]):
        sub = df[df.analysis == analysis].set_index("layout").reindex(LAYOUTS)
        ax.bar(x + (i - 1) * width, sub.false_positive_rate * 100, width,
               label=analysis)
    ax.axhline(5, color="k", ls="--", lw=1)
    ax.set_xticks(x, [k.replace(" (", "\n(") for k in LAYOUTS], fontsize=8)
    ax.set_ylabel("False positives (%)")
    ax.set_title("No real effect, 500 simulated plates")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, axis="y")

    ax = axes[2]
    for i, analysis in enumerate(["raw", "interior wells only", "median polish"]):
        sub = df[df.analysis == analysis].set_index("layout").reindex(LAYOUTS)
        ax.bar(x + (i - 1) * width, sub.mean_estimate, width, label=analysis)
    ax.axhline(TRUE_EFFECT, color="k", ls="--", lw=1, label=f"truth ({TRUE_EFFECT})")
    ax.set_xticks(x, [k.replace(" (", "\n(") for k in LAYOUTS], fontsize=8)
    ax.set_ylabel("Estimated effect")
    ax.set_title("Estimated effect size")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, axis="y")

    fig.suptitle("Edge effects are not noise: whether they bias you is a layout choice",
                 fontsize=13)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=130)

    print(df.to_string(index=False, float_format=lambda v: f"{v:.3f}"))


if __name__ == "__main__":
    main()
