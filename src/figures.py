"""Stage 8. Four figures from the saved results.   python src/figures.py"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ROOT, least, networks, saved
from gap import CELLS

BLUE, ORANGE, GREY, BAND = "#1F5F99", "#C4501B", "#8A8A8A", "#EDEDED"
ORDER = ["200 km blocks", "leave three out", "target weighting", "distance matching", "leave one out"]
LABEL = {"200 km blocks": "200 km blocks", "leave three out": "Leave three out", "target weighting": "Target weighting", "distance matching": "Distance matching", "leave one out": "Leave one out"}
COUNTRY = dict(US="United States", AS="Australia", BR="Brazil", CA="Canada", MX="Mexico", IN="India", SW="Sweden", SF="South Africa", GM="Germany", FI="Finland", RS="Russia", NO="Norway", CH="China")
look = lambda verdict: (BLUE, "o") if verdict.startswith(("right", "same", "slightly")) or "less than" in verdict else (GREY, "D") if verdict == "unclear" else (ORANGE, "s")


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.labelsize": 10, "axes.titlesize": 10, "axes.titlelocation": "left", "legend.fontsize": 9, "xtick.labelsize": 9, "ytick.labelsize": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.8, "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "axes.unicode_minus": True,
                         "patch.linewidth": 0.6, **{f"{t}tick.major.{k}": v for t in "xy" for k, v in (("size", 3.0), ("width", 0.6))}})


def percent_axis(ax, ticks, low, high):
    """Percent labels on a scale of log ratios, so that 'twice' and 'half' are equally far from zero."""
    ax.set_xticks([np.log1p(t / 100) for t in ticks]); ax.set_xticklabels(["0" if t == 0 else f"{t:+d}%".replace("-", "\u2212") for t in ticks]); ax.set_xlim(np.log1p(low / 100), np.log1p(high / 100))


def ground(ax):
    ax.axvspan(-np.log(1.1), np.log(1.1), color=BAND, lw=0, zorder=0); ax.axvline(0, color="#6B6B6B", lw=1, zorder=1)


def interval(ax, m, lo, hi, y, color, marker, size=52, lw=1.6, hollow=False):
    """A point with its interval; arrows where the interval leaves the panel."""
    a, b = ax.get_xlim(); ax.plot([max(lo, a), min(hi, b)], [y, y], color=color, lw=lw, solid_capstyle="butt", zorder=2)
    for out, x, mark in ((lo < a, a, "<"), (hi > b, b, ">")):
        if out:
            ax.scatter(x, y, marker=mark, s=16, color=color, lw=0, zorder=3, clip_on=False)
    ax.scatter(m, y, s=size, marker=marker, color="white" if hollow else color, edgecolors=color, linewidths=1.2 if hollow else 0, zorder=4)


logs = lambda q: tuple(np.log1p(q[k] / 100) for k in ("gap", "low", "high"))
signed = lambda x: "0%" if abs(x) < 0.05 else (f"{x:+.0f}%" if abs(x) >= 1 else f"{x:+.1f}%").replace("-", "\u2212")
tag = lambda ax, x, y, v, c: ax.text(x, y, signed(v), ha="center", va="bottom", fontsize=9, color=c, bbox=dict(fc=BAND if abs(x) < np.log(1.08) else "none", ec="none", pad=0.6), zorder=5)


def promise_against_truth():
    M = pd.read_csv(f"{ROOT}/results/main.csv").set_index("name"); fig, ax = plt.subplots(figsize=(6.2, 2.9)); percent_axis(ax, (-20, -10, 0, 10, 20, 30, 50), -20, 62); ground(ax)
    for y, t in enumerate(ORDER[::-1]):
        m, lo, hi = logs(M.loc[t]); c, k = look(M.verdict[t]); interval(ax, m, lo, hi, y, c, k); tag(ax, m, y + 0.26, M.gap[t], c)
    ax.set_yticks(range(5), [LABEL[t] for t in ORDER[::-1]]); ax.set_ylim(-0.6, 5.2); ax.set_xlabel("Promised error compared with the real error at new places")
    for x, s, ha in ((np.log(0.81), "too hopeful", "left"), (0, "right within 10%", "center"), (np.log(1.6), "too gloomy", "right")):
        ax.text(x, 4.95, s, ha=ha, va="center", fontsize=9, color="#444444", bbox=dict(fc=BAND if x == 0 else "none", ec="none", pad=1.5), zorder=5)
    ax.set_title(f"Real rain: two tests promise the real error, blocks overstate it by {M.gap['200 km blocks']:.0f}%"); return fig


def by_country():
    R = pd.read_csv(f"{ROOT}/results/main_by_country.csv"); M = pd.read_csv(f"{ROOT}/results/main.csv").set_index("name"); R = R[(R.part == "test") & (R.n >= least()) & (R.cells >= CELLS)]
    n = R.groupby("country").n.max().sort_values(); fig, axes = plt.subplots(1, 5, figsize=(7.2, 3.9), sharey=True, gridspec_kw=dict(wspace=0.09))
    for ax, t in zip(axes, ORDER):
        percent_axis(ax, (-40, 0, 70), -52, 108); ground(ax); q = R[R.name == t].set_index("country"); c, k = look(M.verdict[t])
        for y, land in enumerate(n.index, 1):
            g, s = q.gap[land], 1.96 * np.sqrt(q["var"][land]); interval(ax, g, g - s, g + s, y, c, k, size=20, lw=1.1)
        interval(ax, *logs(M.loc[t]), -0.35, "#111111", "D", size=30, lw=1.6); ax.axhline(0.35, color="#BDBDBD", lw=0.8); ax.set_title(LABEL[t], fontsize=9, loc="center"); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
    axes[0].set_yticks([-0.35, *range(1, len(n) + 1)], ["Average", *(f"{COUNTRY[c]} ({v / 1000:.1f}k)" if v >= 1000 else f"{COUNTRY[c]} ({v})" for c, v in n.items())]); axes[0].set_ylim(-1, len(n) + 0.7)
    axes[2].set_xlabel("Promised error compared with the real error at new places"); return fig


def three_groups():
    M = pd.read_csv(f"{ROOT}/results/main.csv").set_index("name"); _, g, X = networks()["AS"]; r = saved("new", "AS", 1971); f = g["first"].values; lat, lon = np.radians(g.lat.values), np.radians(g.lon.values)
    local = lambda c, s: 6371 * np.array([(lon[s] - lon[c]) * np.cos(lat[c]), lat[s] - lat[c]]); near = lambda q: np.linalg.norm(X[q["nbr"]] - X[q["st"]][:, None], axis=2)[:, [0, 2, 7]]
    st = r["new"]["st"][r["matched"]]; d = near(r["new"])[r["matched"]]; dr, dh = near(r["remote"])[r["remote"]["ix"][:, 0]], near(r["hidden"])[r["hidden"]["ix"][:, 0]]; m = r["hidden"]["m"][r["hidden"]["ix"][:, 0]]
    cost = np.abs(np.log(d / dr)).sum(1) + np.abs(np.log(d / dh)).sum(1) + 10 * ((d[:, 0] < 30) | (d[:, 0] > 50) | (d[:, 2] > 90) | (m < 6) | (m > 15)); j = int(cost.argmin()); a, b = r["remote"]["ix"][j, 0], r["hidden"]["ix"][j, 0]
    old = np.unique(np.concatenate([r["tests"]["leave one out"]["st"], r["new"]["nbr"].ravel(), r["remote"]["nbr"].ravel(), r["hidden"]["nbr"].ravel()])); s0, sr, sh = st[j], r["remote"]["st"][a], r["hidden"]["st"][b]
    hid = old[np.argsort(np.linalg.norm(X[old] - X[sh], axis=1))[1:m[j]]]; nb = r["new"]["nbr"][r["matched"]][j, :8]
    fig = plt.figure(figsize=(7.2, 4.7)); grid = fig.add_gridspec(1, 3, left=0.09, right=0.99, top=0.95, bottom=0.5, wspace=0.12); maps = [fig.add_subplot(grid[0, i]) for i in range(3)]; R = 105
    for i, (ax, c, eight, gone, title) in enumerate(zip(maps, (s0, sr, sh), (nb, r["remote"]["nbr"][a, :8], r["hidden"]["nbr"][b, :8]), ([], [], hid), (f"New station (opened {f[s0]})", f"Remote twin ({f[sr]})", f"Hidden twin ({f[sh]})"))):
        q = local(c, old); keep = (np.abs(q).max(0) < R * 0.97) & ~np.isin(old, gone) & ~np.isin(old, eight) & (old != c); ax.scatter(*q[:, keep], s=11, color=GREY, lw=0, zorder=2, label="Open station"); e = local(c, eight)
        for x in e.T:
            ax.plot([0, x[0]], [0, x[1]], color=BLUE, lw=0.8, zorder=1)
        ax.scatter(*e, s=18, marker="s", color=BLUE, lw=0, zorder=3, label="Its 8 nearest")
        if len(gone):
            ax.scatter(*local(c, gone), s=16, marker="x", color=ORANGE, linewidths=1, zorder=3, label="Hidden")
        ax.scatter(0, 0, s=85, marker="*", color="#111111", lw=0, zorder=4, label="To predict"); ax.set(xlim=(-R, R), ylim=(-R, R), aspect="equal", xticks=(-50, 0, 50), yticks=(-50, 0, 50)); ax.set_title(title, fontsize=9); ax.set_xlabel("km east", fontsize=9)
        if i:
            ax.set_yticklabels([])
    maps[0].set_ylabel("km north", fontsize=9); h, l = maps[2].get_legend_handles_labels(); maps[1].legend(h, l, loc="upper center", ncol=4, bbox_to_anchor=(0.5, -0.2), handletextpad=0.2, columnspacing=1.2)
    ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.37, right=0.99, top=0.27, bottom=0.05)[0]); percent_axis(ax, (-10, -5, 0, 5, 10), -14, 14); ground(ax)
    for y, (k, name) in enumerate((("remote vs hidden", "Remote against hidden twins"), ("new vs hidden", "New stations against hidden twins"), ("new vs remote", "New stations against remote twins"))):
        c, mark = look(M.verdict[k]); v = logs(M.loc[k]); interval(ax, *v, y, c, mark); tag(ax, v[0], y + 0.27, M.gap[k], c)
    ax.set_yticks(range(3), ("Remote twins against hidden twins", "New stations against hidden twins", "New stations against remote twins")); ax.set_ylim(-0.5, 2.8); ax.set_xlabel("Difference in the map's error")
    fig.text(0.0, 0.965, "a", fontsize=11, fontweight="bold"); fig.text(0.0, 0.27, "b", fontsize=11, fontweight="bold"); return fig


def gauge_and_age():
    S = pd.read_csv(f"{ROOT}/results/secondary.csv"); pick = lambda a: S[(S.analysis == a) & (S.part == "test")].set_index("name"); fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw=dict(wspace=0.12), sharey=True)
    kinds = [(a, [("main result", "New places", BLUE, "o", False), ("new gauges at old places", "New gauges at old places", ORANGE, "s", True)]),
             (b, [("year 1 to 3 after opening", "1 to 3 years after opening", BLUE, "o", False), ("same stations 3 years on", "4 to 6 years", "#5E8FBD", "D", False), ("same stations 6 years on", "7 to 9 years", GREY, "^", False)])]
    for ax, series in kinds:
        percent_axis(ax, (-20, 0, 20, 50), -28, 75); ground(ax); step = 0.23
        for i, (key, name, c, mark, hollow) in enumerate(series):
            T = pick(key)
            for y, t in enumerate(ORDER[::-1]):
                interval(ax, *logs(T.loc[t]), y + step * ((len(series) - 1) / 2 - i), c, mark, size=24, lw=1.2, hollow=hollow)
            ax.scatter([], [], s=24, marker=mark, color="white" if hollow else c, edgecolors=c, linewidths=1.2 if hollow else 0, label=name)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=1, handletextpad=0.2)
    a.set_yticks(range(5), [LABEL[t] for t in ORDER[::-1]]); a.set_ylim(-0.6, 4.6); a.set_title("New gauge or new place?"); b.set_title("The same stations, some years on"); b.tick_params(axis="y", length=0); b.spines["left"].set_visible(False)
    fig.text(0.51, 0.0, "Promised error compared with the real error", ha="center", va="center"); a.text(-0.48, 1.04, "a", transform=a.transAxes, fontsize=11, fontweight="bold"); b.text(-0.05, 1.04, "b", transform=b.transAxes, fontsize=11, fontweight="bold"); return fig


ALL = {"figure_1_promise_against_truth": promise_against_truth, "figure_2_by_country": by_country, "figure_3_three_groups": three_groups, "figure_4_gauge_and_age": gauge_and_age}


if __name__ == "__main__":
    matplotlib.use("Agg"); style(); os.makedirs(f"{ROOT}/figures", exist_ok=True)
    for name, draw in ALL.items():
        fig = draw(); fig.savefig(f"{ROOT}/figures/{name}.png"); plt.close(fig); print(name)
