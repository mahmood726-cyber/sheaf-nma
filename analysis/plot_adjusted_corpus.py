"""Figure: chance of flagging a consistent network, v0.2 threshold vs corrected test."""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rows = [r for r in csv.DictReader(open("analysis/inconsistency_false_alarms/results/corpus_adjusted.csv"))
        if r["network"] != "parkinson"]  # same data as Franchini2012
rows.sort(key=lambda r: float(r["fa_v02_tau"]))
fig, ax = plt.subplots(figsize=(7, 4.6))
for i, r in enumerate(rows):
    a, b = 100 * float(r["fa_corrected_tau"]), 100 * float(r["fa_v02_tau"])
    ax.plot([a, b], [i, i], color="#c9ced6", lw=2, zorder=1)
    ax.scatter(b, i, s=55, color="#c2410c", zorder=2, label="v0.2 threshold" if i == 0 else None)
    ax.scatter(a, i, s=55, color="#1d4ed8", zorder=3, label="Corrected" if i == 0 else None)
ax.axvline(5, color="#555", lw=1, ls="--")
ax.text(6, -0.75, "5% target", fontsize=9, color="#555", va="center")
ax.set_yticks(range(len(rows)), [r["network"] + (" *" if int(r["v02_flagged_rows"]) else "") for r in rows])
ax.set_xlim(-2, 103)
ax.set_ylim(-1.2, len(rows) - 0.4)
ax.set_xlabel("Consistent simulated networks with at least one flag (%)")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, loc="lower right")
fig.tight_layout()
fig.savefig("paper/figures/fig_false_alarms.png", dpi=200)
