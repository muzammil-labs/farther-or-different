"""One figure for run D: foretold against found in every year with the same rules, and how real errors grow with the stated uncertainty.
python design/run_d/figure.py      after `next_year.py open now`. Writes design/run_d/test_of_the_ratio.png"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import next_year as n
sys.path.insert(0, f"{HERE}/../../src")
from figures import BAND, BLUE, ORANGE, style
Z = 1.644854


def years():
    """Gap of leave one out at the most remote places: foretold, found and its 90% interval, for each year by itself."""
    P = pd.read_csv(f"{HERE}/past_waves.csv", dtype=dict(years=str)); P = P[(P.errors == "as found") & ~P.years.str.contains("and")]; V = pd.read_csv(f"{HERE}/results/now/verdicts.csv", dtype=dict(years=str)); V = V[V.years.isin(["2024", "2025"])]
    q = pd.concat([P.assign(new_to_us=False), V.assign(new_to_us=True)]); q["se"] = q.D2_se * q.foretold_remote.abs(); return q[["years", "new_to_us", "foretold_remote", "gap_remote", "se"]].reset_index(drop=True)


def groups(k=10):
    """New places of 2024 and 2025 in ten groups of equal size by stated uncertainty: real error over promise, with 90% intervals over 3-degree cells. And
    the fitted line, with the level of US1."""
    n.here(); W = [w for T in n.ROUNDS["now"] for w in n.state(T, True)]; D = pd.concat([pd.DataFrame(dict(net=w["net"], cell=w["new"]["cell"], e=w["new"]["e"], p=w["tests"]["leave 1 out"]["e"].mean(), x=w["new"]["u"] / w["tests"]["leave 1 out"]["u"].mean())) for w in W]); D["g"] = pd.qcut(D.x, k, labels=False); rows = []
    for _, q in D.groupby("g"):
        r = q.e.sum() / q.p.sum(); u = ((q.e - r * q.p) / q.p.sum()).groupby(q.cell).sum(); s = np.sqrt(len(u) / (len(u) - 1) * (u ** 2).sum()) / r; rows.append(dict(x=q.x.mean(), y=r, low=r * np.exp(-Z * s), high=r * np.exp(Z * s), places=len(q)))
    b = pd.read_csv(f"{HERE}/results/now/verdicts.csv").D1[0]; u = D[D.net == "US1"]; return pd.DataFrame(rows), b, u.e.sum() / (u.p * u.x ** b).sum()


def main():
    style(); Y, (G, b, level) = years(), groups(); G.to_csv(f"{HERE}/results/now/ten_groups.csv", index=False, float_format="%.4g"); fig, (l, r) = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw=dict(wspace=0.36, width_ratios=[1.12, 1])); x = np.array([0, 1, 2, 3, 4.4, 5.4])
    l.axvspan(3.7, 6.1, color=BAND, lw=0, zorder=0); l.errorbar(x, Y.gap_remote, Z * Y.se, fmt="none", ecolor=BLUE, lw=1.6, zorder=2); l.scatter(x, Y.gap_remote, s=42, color=BLUE, lw=0, zorder=4, label="Found, with 90% interval"); l.scatter(x, Y.foretold_remote, s=46, marker="D", color="white", edgecolors=ORANGE, linewidths=1.5, zorder=3, label="Foretold by the ratio")
    l.axhline(0, color="#111111", lw=1); t = (0, -20, -40, -60); l.set_yticks([np.log1p(v / 100) for v in t], ["0"] + [f"\u2212{-v}%" for v in t[1:]]); l.set_xticks(x, Y.years); l.set(xlim=(-0.6, 6.1), ylim=(np.log(0.36), 0.05)); l.set_ylabel("Promise of leave one out against\nthe real error"); l.set_title("The most remote new places", fontsize=9)
    l.text(1.5, -0.045, "had a part in\nfinding the ratio", ha="center", va="top", fontsize=8, color="#444444"); l.text(4.9, -0.045, "never read\nbefore", ha="center", va="top", fontsize=8, color="#444444"); l.legend(loc="lower left", borderaxespad=0.1, handletextpad=0.3, fontsize=8)
    k, lim = (0.5, 1, 2, 4), np.array([0.62, 3.1]); r.set(xscale="log", yscale="log", xlim=lim, ylim=(0.55, 4.0)); r.axhline(1, color="#8A8A8A", lw=1, zorder=1); r.plot(lim, lim, color="#111111", lw=1, ls=(0, (4, 2)), zorder=1); r.plot(lim, level * lim ** b, color=BLUE, lw=1, zorder=1); r.errorbar(G.x, G.y, [G.y - G.low, G.high - G.y], fmt="none", ecolor=BLUE, lw=1.4, zorder=2); r.scatter(G.x, G.y, s=30, color=BLUE, lw=0, zorder=3)
    for axis, k in ((r.xaxis, (0.7, 1, 1.5, 2, 3)), (r.yaxis, (0.6, 1, 1.5, 2, 3, 4))):
        axis.set_major_locator(matplotlib.ticker.FixedLocator(k)); axis.set_major_formatter(matplotlib.ticker.FixedFormatter([f"{v:g}\u00d7" for v in k])); axis.set_minor_locator(matplotlib.ticker.NullLocator())
    r.set_xlabel("Uncertainty that the map states at new\nplaces, against hidden stations"); r.set_ylabel("Real error against\nleave one out's promise"); r.set_title("2024 and 2025, in ten groups", fontsize=9)
    r.text(3.05, 0.95, "leave one out,\nuncorrected", fontsize=8, color="#5A5A5A", ha="right", va="top"); r.text(3.05, 1.78, "as the\nratio says", fontsize=8, color="#111111", ha="right", va="top"); r.text(1.95, 2.75, f"fitted: power {b:.2f}", fontsize=8, color=BLUE, ha="right", va="bottom")
    for ax, s in ((l, "a"), (r, "b")):
        ax.text(-0.19, 1.04, s, transform=ax.transAxes, fontsize=11, fontweight="bold")
    fig.savefig(f"{HERE}/test_of_the_ratio.png"); print(Y.round(3).to_string()); print(G.round(3).to_string()); print("power", round(b, 3), "level of US1", round(level, 3))


if __name__ == "__main__":
    main()
