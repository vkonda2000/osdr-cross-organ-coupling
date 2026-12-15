"""Forest plot of per-cohort and pooled flight ICC and ΔICC from the registered primary run (values transcribed from
pilot/primary_run/confirm_primary.txt). Per-cohort intervals: estimate ± 1.645 × bootstrap SE (approximate 90%);
pooled: the 90% bootstrap percentile intervals printed by the run."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys
PRINT = "print" in sys.argv[1:]  # proposal version: larger text, note moved to the document caption
INK, INK2, GRID, BLUE, POOL = "#191919", "#666666", "#d9d9d9", "#257de0", "#1757ac"
rows = [  # name, flight, SE flight, delta, SE delta, weight share flight
    ("RR-1  (n 6/5, k 4)", 0.132, 0.209, -0.276, 0.355, "27%"),
    ("RR-3  (n 5/4, k 3)", -0.142, 0.090, 0.172, 0.355, "15%"),
    ("RR-10 WT  (n 5/5, k 3)", -0.147, 0.212, 0.006, 0.319, "15%"),
    ("MHU-3 Nrf2KO  (n 6/6, k 7)", -0.047, 0.086, -0.260, 0.162, "43%"),
]
pooled = ("Pooled, fixed weights", -0.029, (-0.182, 0.064), -0.166, (-0.406, 0.024))
plt.rcParams.update({"font.family": "serif", "font.size": 11.5 if PRINT else 8.5, "axes.edgecolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK, "axes.labelcolor": INK})
fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.6) if PRINT else (6.5, 2.3), sharey=True, gridspec_kw={"wspace": 0.15 if PRINT else 0.08})
ys = list(range(len(rows) + 1, 1, -1)); yp = 0.6
for ax, col, title in [(axes[0], 0, "Flight ICC" if PRINT else "Flight ICC (cross-organ coupling)"), (axes[1], 1, "ΔICC (flight − ground)" if PRINT else "ΔICC (flight − ground control)")]:
    ax.axvline(0, color=INK2, lw=0.8, zorder=1)
    for y, r in zip(ys, rows):
        est, se = (r[1], r[2]) if col == 0 else (r[3], r[4])
        ax.plot([est - 1.645 * se, est + 1.645 * se], [y, y], color=BLUE, lw=2, solid_capstyle="round", zorder=2)
        ax.plot(est, y, "o", ms=6, color=BLUE, mec="white", mew=1.5, zorder=3)
    est, (lo, hi) = (pooled[1], pooled[2]) if col == 0 else (pooled[3], pooled[4])
    ax.fill([lo, est, hi, est], [yp, yp + 0.28, yp, yp - 0.28], color=POOL, ec="none", lw=0, zorder=3)  # no white stroke: it clipped the interval ends
    ax.set_title(title, fontsize=12 if PRINT else 9, color=INK, loc="left")
    ax.grid(axis="x", color=GRID, lw=0.5); ax.set_axisbelow(True)
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
a = axes[0]
a.axvline(0.0342, color=INK, lw=0.8, ls=(0, (3, 2)), zorder=1)
a.axvline(0.20, color=INK2, lw=0.8, ls=(0, (1, 2)), zorder=1)
# short label "c" right of its line at the top (value given in the caption / note), clear of every other line
a.text(0.0342 + 0.012, 5.75, "c", fontsize=10.5 if PRINT else 7.5, color=INK, ha="left", va="bottom")
a.text(0.20 + 0.012, 5.75, "0.20", fontsize=10.5 if PRINT else 7.5, color=INK2, ha="left", va="bottom")
a.set_xlim(-0.55, 0.55); axes[1].set_xlim(-0.9, 0.9)
a.set_yticks(ys + [yp]); a.set_yticklabels([r[0] for r in rows] + [pooled[0]])
a.get_yticklabels()[-1].set_fontweight("bold"); a.set_ylim(0.0, 6.2)
if not PRINT: fig.text(0.01, -0.06, "Registered primary run (doi:10.17605/OSF.IO/684TA), outcome H2. Dots: per-cohort estimates, "
         "bars ± 1.645 bootstrap SE (approx. 90%).\nDiamonds: pooled estimate and 90% bootstrap percentile interval "
         "(approximate; enters no decision rule). n = complete flight/ground animals; k = organ blocks.\n"
         "Dashed line: critical value c = 0.034; dotted line: 0.20. Pooled flight ICC < c gives H2.", fontsize=7, color=INK2, va="top")
for ext in ("png", "pdf"):
    fig.savefig(f"figures/forest_primary{'_print' if PRINT else ''}.{ext}", dpi=300, bbox_inches="tight")
print("ok")
