"""Figure: networks flagged vs flags expected if every network were consistent."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
d = pd.read_csv(here / "results/network_results.csv")
d = d[d.status == "ok"]
L, T = d[d.df_inc > 0], d[d.df_inc == 0]
G = L[L.p_global.notna()]
rows = [("Residual rule,\nno loops", T.v02, T.fa_v02_t), ("Residual rule,\nloops", L.v02, L.fa_v02_t),
        ("Corrected local,\nloops", L.p_adj < .05, L.fa_local), ("Corrected global,\nloops", G.p_global < .05, G.fa_global)]
fig, ax = plt.subplots(figsize=(7, 3.8))
for i, (lab, x, p) in enumerate(rows[::-1]):
    n, pmf = len(x), np.array([1.0])
    for q in p:
        pmf = np.convolve(pmf, [1 - q, q])
    lo, hi = (100 * np.searchsorted(pmf.cumsum(), q) / n for q in (.025, .975))
    ax.plot([lo, hi], [i, i], color="#c9ced6", lw=9, solid_capstyle="butt", zorder=1,
            label="Expected by chance (95% range)" if i == 0 else None)
    ax.scatter(100 * x.mean(), i, s=65, color="#c2410c", zorder=3, label="Flagged in published data" if i == 0 else None)
    ax.text(100 * x.mean(), i + .27, f"{int(x.sum())}/{n}", ha="center", fontsize=9)
ax.set_yticks(range(4), [r[0] for r in rows[::-1]])
ax.set_ylim(-.5, 3.6)
ax.set_xlim(0, 60)
ax.set_xlabel("Networks flagged (%)")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, loc="lower right", fontsize=9)
fig.tight_layout()
fig.savefig(here.parents[1] / "paper/figures/fig_large_corpus.png", dpi=200)
