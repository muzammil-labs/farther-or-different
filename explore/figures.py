"""Figures 1, 2, 3, 5 and 6 of the paper. Figure 4 is figures/figure_3_three_groups.png from src/figures.py.
python explore/figures.py   (after explore/three_uses.py and explore/other_rules.py)"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore"]
from figures import BAND, BLUE, COUNTRY, GREY, LABEL, ORANGE, ORDER, ground, interval, percent_axis, style
DARK, L = "#4A4A4A", np.log(1.1); lab = lambda t: "0" if t == 0 else f"{t:+d}%".replace("-", "\u2212"); ln = lambda v: np.log1p(np.asarray(v, float) / 100)
NAMES = {"leave one out": "leave 1 out", "leave three out": "leave 3 out"}; USES = {"all": (BLUE, "o", "Where stations opened later"), "remote": (ORANGE, "s", "The most remote of these"), "area": (DARK, "^", "The whole gauged area")}


def look(q):
    """Colour and marker by verdict: right within 10%, off, or unclear."""
    lo, hi, l9, h9 = ln([q.low, q.high, q.low90, q.high90]); return (BLUE, "o") if max(abs(l9), abs(h9)) < L else (ORANGE, "s") if lo > 0 or hi < 0 else (GREY, "D")


def idea():
    """The past as referee, and why the methods differ: how far hidden stations and places of use are from the nearest open gauge."""
    A, B = (pd.read_csv(f"{ROOT}/tool/example/{k}.csv") for k in ("stations", "places")); I = pd.read_csv(f"{ROOT}/results/exploratory_isolation.csv"); fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(width_ratios=(1.2, 1), wspace=0.2)); fig.subplots_adjust(left=0.03, right=0.955, top=0.88, bottom=0.37)
    a.scatter(A.lon, A.lat, s=2.6, color="#A6A6A6", lw=0, zorder=2, label=f"Open by 1974 ({len(A):,})"); a.scatter(B.lon, B.lat, s=15, color=BLUE, edgecolors="white", linewidths=0.4, zorder=3, label=f"Opened in 1975 to 1977 ({len(B)})"); a.set_aspect(1 / np.cos(np.radians(23.5)), anchor="W"); a.set_position([0.0, 0.205, 0.5, 0.715]); a.axis("off"); a.legend(loc="lower left", bbox_to_anchor=(-0.02, -0.03), handletextpad=0.2, borderaxespad=0, markerscale=1.7, fontsize=8.5)
    b.plot(I.km, 100 * I["new places"], color=BLUE, lw=2.2, zorder=3, label="Where stations opened later")
    for test, c, ls, name in (("hidden: leave 1 out", "#111111", (0, (3, 1.6)), "Hidden one at a time"), ("hidden: leave 3 out", GREY, (0, (3, 1.6)), "Hidden in threes"), ("hidden: 200 km blocks", ORANGE, (0, (3, 1.6)), "Hidden in 200 km blocks")):
        b.plot(I.km, 100 * I[test], color=c, lw=1.5, ls=ls, zorder=2, label=name)
    b.set(xscale="log", xlim=(2, 300), ylim=(0, 101)); b.set_xticks([3, 10, 30, 100, 300], ["3", "10", "30", "100", "300"]); b.xaxis.set_minor_locator(matplotlib.ticker.NullLocator()); b.set_yticks([0, 50, 100], ["0", "50%", "100%"]); b.set_xlabel("km to the nearest gauge the map may use"); b.set_ylabel("Share of places", labelpad=-1)
    fig.legend(*b.get_legend_handles_labels(), loc="lower center", ncol=2, bbox_to_anchor=(0.72, 0.0), columnspacing=1.4, handlelength=2.2, fontsize=8.5)
    for x, l, t in ((0.0, "a", "Going back in time: rain gauges in Mexico"), (0.545, "b", "How isolated are hidden stations?")):
        fig.text(x, 0.945, l, fontsize=11, fontweight="bold"); fig.text(x + 0.03, 0.945, t, fontsize=10)
    return fig


def three_uses():
    M = pd.read_csv(f"{ROOT}/results/main.csv").set_index("name"); U = pd.read_csv(f"{ROOT}/results/exploratory_uses.csv").set_index(["use", "setting"]); fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.75), sharey=True, gridspec_kw=dict(wspace=0.07)); order = ["leave one out", "leave three out", "200 km blocks", "distance matching", "target weighting"][::-1]
    for ax, (u, (_, _, title)), kind, letter in zip(axes, USES.items(), ("registered", "exploratory", "exploratory"), "abc"):
        percent_axis(ax, (-40, -20, 0, 50), -48, 66); ground(ax)
        for y, t in enumerate(order):
            q = M.loc[t] if kind == "registered" else U.loc[(u, NAMES.get(t, t))]; c, m = look(q) if kind != "registered" else {"right within 10%": (BLUE, "o"), "unclear": (GREY, "D")}.get(q.verdict, (ORANGE, "s")); interval(ax, *ln([q.gap, q.low, q.high]), y, c, m, size=42)
        ax.set_yticks(range(5), [LABEL[t] for t in order]); ax.set_ylim(-0.6, 4.6); ax.set_title(f"{title}\n({kind})", fontsize=9); ax.tick_params(axis="x", labelsize=8); ax.text(-0.02, 1.20, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", ha="right")
    axes[1].set_xlabel("Promised error against the real error"); return fig


def by_country():
    R = pd.read_csv(f"{ROOT}/results/exploratory_uses_registered_by_country.csv"); M = pd.read_csv(f"{ROOT}/results/exploratory_uses_registered.csv").set_index("test"); R = R[(R.n >= 20) & (R.cells >= 5)]; n = R.groupby("country").n.max().sort_values(); fig, axes = plt.subplots(1, 5, figsize=(7.2, 3.9), sharey=True, gridspec_kw=dict(wspace=0.09)); short = lambda k: f"{k / 1000:.1f}k" if k >= 1000 else str(k)
    for ax, t in zip(axes, ["leave one out", "leave three out", "200 km blocks", "distance matching", "target weighting"]):
        percent_axis(ax, (-30, 0, 50), -45, 90); ground(ax); q = R[R.test == t].set_index("country"); m = M.loc[t]
        for y, k in enumerate(n.index):
            h = 1.96 * np.sqrt(q.var2[k]); c = BLUE if abs(q.gap[k]) < L else ORANGE; interval(ax, q.gap[k], q.gap[k] - h, q.gap[k] + h, y + 1.4, c, "o" if c == BLUE else "s", size=20, lw=1.2)
        interval(ax, *ln([m.gap, m.low2, m.high2]), 0, "#111111", "D", size=34, lw=1.8); ax.axhline(0.72, color="#BDBDBD", lw=0.8); ax.set_title(LABEL[t], fontsize=9, loc="center"); ax.tick_params(axis="x", labelsize=8)
    axes[0].set_yticks([0, *np.arange(len(n)) + 1.4], ["Average", *[f"{COUNTRY[k]} ({short(v)})" for k, v in n.items()]]); axes[0].set_ylim(-0.7, len(n) + 1); axes[2].set_xlabel("Promised error against the real error at new places"); return fig


def one_number():
    U = pd.read_csv(f"{ROOT}/results/exploratory_uses.csv"); U = U[~U.setting.str.contains("corrected")]; T = pd.read_csv(f"{ROOT}/results/exploratory_uses_tenths.csv"); fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.35), gridspec_kw=dict(wspace=0.42))
    lo, hi = np.log1p(-0.45), np.log1p(0.95); t = (-40, -20, 0, 30, 80)
    a.set(xlim=(lo, hi), ylim=(lo, hi)); a.axhspan(-L, L, color=BAND, lw=0, zorder=0); a.set_xticks(ln(t), [lab(v) for v in t]); a.set_yticks(ln(t), [lab(v) for v in t]); a.plot([lo, hi], [lo, hi], color="#111111", lw=1, zorder=1)
    for u, (c, m, name) in USES.items():
        q = U[U.use == u]; hollow = u != "all"; a.scatter(q.rule, ln(q.gap), s=24, marker=m, color="white" if hollow else c, edgecolors=c, linewidths=1.1 if hollow else 0, zorder=3, label=name)
    a.set_xlabel("Uncertainty that the map states at\nhidden stations, against places of use"); a.set_ylabel("Promised error against the real error"); a.legend(loc="upper left", handletextpad=0.1, borderaxespad=0.1, fontsize=8); a.set_title("Every method, three uses of the map", fontsize=9)
    k = (0.5, 0.7, 1, 1.5, 2, 3); lim = (0.42, 3.4); b.set(xscale="log", yscale="log", xlim=lim, ylim=lim); b.plot(lim, lim, color="#111111", lw=1, zorder=1); b.errorbar(T.ratio, T.plain, np.c_[T.plain - T.plain_low, T.plain_high - T.plain].T, fmt="none", ecolor=BLUE, lw=1.2, zorder=2); b.scatter(T.ratio, T.plain, s=26, color=BLUE, lw=0, zorder=3)
    for ax in (b.xaxis, b.yaxis):
        ax.set_major_locator(matplotlib.ticker.FixedLocator(k)); ax.set_major_formatter(matplotlib.ticker.FixedFormatter([f"{v:g}\u00d7" for v in k])); ax.set_minor_locator(matplotlib.ticker.NullLocator())
    b.set_xlabel("Uncertainty that the map states at new\nplaces, against hidden stations"); b.set_ylabel("Real error against\nleave-one-out's promise"); b.set_title("Ten groups of new places", fontsize=9); b.text(2.3, 2.62, "as the map states", fontsize=8, color="#444444", ha="right", va="bottom")
    a.text(-0.2, 1.04, "a", transform=a.transAxes, fontsize=11, fontweight="bold"); b.text(-0.2, 1.04, "b", transform=b.transAxes, fontsize=11, fontweight="bold"); return fig


def single_maps():
    """The miss of a promise for one map, against what chance alone would give a perfect promise."""
    S = pd.read_csv(f"{ROOT}/results/exploratory_rules_single_maps.csv").set_index(["use", "rule"]); order = [("leave one out", "Leave one out"), ("distance matching", "Distance matching"), ("target weighting", "Target weighting"), ("profile, leave one out", "Error profile over distance"), ("ratio", "Ratio of stated uncertainty"), ("1 nearest", "Error of the nearest hidden station"), ("ratio, 30 nearest", "Ratio and the 30 nearest errors")][::-1]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.9), sharey=True, gridspec_kw=dict(wspace=0.08))
    for ax, (u, (_, _, title)), letter in zip(axes, USES.items(), "abc"):
        q = S.loc[u]; floor = q.root_mean_square["chance"]; ax.axvspan(0, floor, color=BAND, lw=0, zorder=0)
        for y, (r, _) in enumerate(order):
            c, m = (ORANGE, "s") if r == "leave one out" else (BLUE, "o"); ax.plot([floor, q.root_mean_square[r]], [y, y], color=c, lw=1.4, zorder=2); ax.scatter(q.root_mean_square[r], y, s=36, color=c, marker=m, lw=0, zorder=3)
        ax.set(xlim=(0, 57), ylim=(-0.6, len(order) - 0.4)); ax.set_xticks([0, 20, 40], ["0", "20%", "40%"]); ax.set_yticks(range(len(order)), [n for _, n in order]); ax.tick_params(labelsize=8.5); ax.set_title(f"{title}\n({int(q.maps.iloc[0])} maps)", fontsize=9); ax.text(-0.02, 1.2, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", ha="right")
    axes[0].text(0.6, -0.5, "chance", fontsize=8, color="#5A5A5A", va="bottom"); axes[1].set_xlabel("Miss of the promise for one map (root mean square)"); return fig


ALL = {"paper_0_idea": idea, "paper_1_three_uses": three_uses, "paper_2_by_country": by_country, "paper_4_one_number": one_number, "paper_5_single_maps": single_maps}


if __name__ == "__main__":
    matplotlib.use("Agg"); style()
    for name, draw in ALL.items():
        fig = draw(); fig.savefig(f"{ROOT}/figures/{name}.png"); plt.close(fig); print(name)
