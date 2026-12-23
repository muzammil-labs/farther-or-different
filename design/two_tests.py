"""One figure for both tests whose rules were public first: rain of 2024 and 2025 (design/run_d), and yearly mean temperature (design/run_c). Reads
saved results only.   python design/two_tests.py      Writes figures/paper_6_two_tests.png"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, f"{ROOT}/src")
from figures import BAND, BLUE, ORANGE, style
Z, RAIN, HEAT = 1.6448536, f"{ROOT}/design/run_d", f"{ROOT}/temperature/results"


def rows():
    """Gap of leave one out at the most remote places, foretold and found, in the order of the figure."""
    P = pd.read_csv(f"{RAIN}/past_waves.csv", dtype=dict(years=str)); P = P[(P.errors == "as found") & ~P.years.str.contains("and")]; V = pd.read_csv(f"{RAIN}/results/now/verdicts.csv", dtype=dict(years=str)); V = V[V.years.isin(["2024", "2025"])]; C = pd.read_csv(f"{HEAT}/c_verdicts.csv").set_index("prediction").loc["C2"]
    R = [(f"Rain {y}", f, g, s * abs(f), False) for y, f, g, s in P[["years", "foretold_remote", "gap_remote", "D2_se"]].values] + [(f"Rain {y}", f, g, s * abs(f), True) for y, f, g, s in V[["years", "foretold_remote", "gap_remote", "D2_se"]].values]
    return R + [("Temperature", C.foretold, C.gap, (C.high90 - C.low90) / 2 / Z * abs(C.foretold), True)]


def main():
    style(); R = rows(); fig, (l, r) = plt.subplots(1, 2, figsize=(7.2, 3.5), gridspec_kw=dict(wspace=0.36, width_ratios=[1.12, 1])); y = np.array([7.4, 6.4, 5.4, 4.4, 2.9, 1.9, 0.9]); ln = lambda v: np.log1p(np.array(v) / 100)
    l.axhspan(0.35, 3.65, color=BAND, lw=0, zorder=0); f, g, s = (np.array([q[i] for q in R], float) for i in (1, 2, 3)); c = [BLUE] * 6 + [ORANGE]
    l.hlines(y, g - Z * s, g + Z * s, color=c, lw=1.6, zorder=2); l.scatter(g, y, s=42, color=c, lw=0, zorder=4); l.scatter(f, y, s=44, marker="D", color="white", edgecolors="#111111", linewidths=1.3, zorder=3); l.axvline(0, color="#111111", lw=1)
    l.set_yticks(y, [q[0] for q in R]); l.set_xticks(ln([-60, -40, -20, 0]), ["\u221260%", "\u221240%", "\u221220%", "0"]); l.set(xlim=(ln(-62), 0.03), ylim=(0.35, 9.35)); l.tick_params(axis="y", length=0); l.set_xlabel("Promise of leave-one-out against the real error"); l.set_title("The most remote new places", fontsize=9)
    l.text(-0.02, 8.05, "had a part in finding the ratio", ha="right", va="center", fontsize=8, color="#444444"); l.text(-0.02, 3.35, "rules public first", ha="right", va="center", fontsize=8, color="#444444")
    l.scatter([], [], s=40, marker="D", color="white", edgecolors="#111111", linewidths=1.3, label="foretold"); l.scatter([], [], s=38, color="#555555", lw=0, label="found, 90% interval"); l.legend(loc="upper left", ncol=2, fontsize=8, handletextpad=0.1, columnspacing=0.9, borderaxespad=0.1)
    k, xl, yl = (0.7, 1, 1.5, 2, 3), np.array([0.62, 2.7]), (0.55, 3.4); r.set(xscale="log", yscale="log", xlim=xl, ylim=yl); r.axhline(1, color="#8A8A8A", lw=1, zorder=1); r.plot(xl, xl, color="#111111", lw=1, ls=(0, (4, 2)), zorder=1)
    for path, color, marker in ((f"{RAIN}/results/now/ten_groups.csv", BLUE, "o"), (f"{HEAT}/c_after_ten_groups.csv", ORANGE, "s")):
        G = pd.read_csv(path); r.errorbar(G.x, G.y, [G.y - G.low, G.high - G.y], fmt="none", ecolor=color, lw=1.3, zorder=2); r.scatter(G.x, G.y, s=28, marker=marker, color=color, lw=0, zorder=3)
    for axis in (r.xaxis, r.yaxis):
        axis.set_major_locator(matplotlib.ticker.FixedLocator(k)); axis.set_major_formatter(matplotlib.ticker.FixedFormatter([f"{v:g}\u00d7" for v in k])); axis.set_minor_locator(matplotlib.ticker.NullLocator())
    r.set_xlabel("Uncertainty that the map states at new\nplaces, against hidden stations"); r.set_ylabel("Real error against\nleave-one-out's promise"); r.set_title("All new places, in ten groups each", fontsize=9)
    r.text(2.62, 0.95, "leave-one-out, as it is", fontsize=8, color="#5A5A5A", ha="right", va="top"); r.text(2.62, 1.72, "as the\nratio says", fontsize=8, color="#111111", ha="right", va="top"); r.text(0.66, 2.75, "Temperature", fontsize=8.5, color=ORANGE, va="center"); r.text(0.66, 2.35, "Rain, 2024 and 2025", fontsize=8.5, color=BLUE, va="center")
    for ax, s, at in ((l, "a", -0.3), (r, "b", -0.22)):
        ax.text(at, 1.04, s, transform=ax.transAxes, fontsize=11, fontweight="bold")
    fig.savefig(f"{ROOT}/figures/paper_6_two_tests.png")
    for q in R:
        print(f"{q[0]:12s} foretold {100 * np.expm1(q[1]):+.1f}%  found {100 * np.expm1(q[2]):+.1f}% ({100 * np.expm1(q[2] - Z * q[3]):+.1f} to {100 * np.expm1(q[2] + Z * q[3]):+.1f})")


if __name__ == "__main__":
    main()
