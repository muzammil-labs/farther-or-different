"""Figure 3 of the paper, drawn again. src/figures.py rebuilt the list of old stations from the parts of a wave that are saved, and in the wave of the example that list lacks
279 of 6,304. So one hidden station was not drawn, and the nearest open one was marked as hidden. Only the drawing was wrong: checks/hidden_twins.py shows that in all waves
no hidden station helps to predict its twin. Here the list comes from the station files, as in the study. The rest is as in src/figures.py.
python explore/three_groups.py  ->  figures/paper_3_three_groups.png"""
import importlib.util
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, f"{ROOT}/src")
from common import has_total, networks, saved
from geometry import split_wave
spec = importlib.util.spec_from_file_location("study_figures", f"{ROOT}/src/figures.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
NET, T = "AS", 1971


def three_groups():
    M = pd.read_csv(f"{ROOT}/results/main.csv").set_index("name"); _, g, X = networks()[NET]; r = saved("new", NET, T); f = g["first"].values; lat, lon = np.radians(g.lat.values), np.radians(g.lon.values)
    local = lambda c, s: 6371 * np.array([(lon[s] - lon[c]) * np.cos(lat[c]), lat[s] - lat[c]]); near = lambda q: np.linalg.norm(X[q["nbr"]] - X[q["st"]][:, None], axis=2)[:, [0, 2, 7]]
    st = r["new"]["st"][r["matched"]]; d = near(r["new"])[r["matched"]]; dr, dh = near(r["remote"])[r["remote"]["ix"][:, 0]], near(r["hidden"])[r["hidden"]["ix"][:, 0]]; k = r["hidden"]["m"][r["hidden"]["ix"][:, 0]]
    cost = np.abs(np.log(d / dr)).sum(1) + np.abs(np.log(d / dh)).sum(1) + 10 * ((d[:, 0] < 30) | (d[:, 0] > 50) | (d[:, 2] > 90) | (k < 6) | (k > 15)); j = int(cost.argmin()); a, b = r["remote"]["ix"][j, 0], r["hidden"]["ix"][j, 0]
    old = split_wave(g, X, T, valid=has_total(g, T))[0]; s0, sr, sh = st[j], r["remote"]["st"][a], r["hidden"]["st"][b]; hid = old[np.argsort(np.linalg.norm(X[old] - X[sh], axis=1), kind="stable")[1:k[j]]]; nb = r["new"]["nbr"][r["matched"]][j, :8]
    assert not set(hid) & set(r["hidden"]["nbr"][b]) and sh not in hid
    fig = plt.figure(figsize=(7.2, 4.7)); grid = fig.add_gridspec(1, 3, left=0.09, right=0.99, top=0.95, bottom=0.5, wspace=0.12); maps = [fig.add_subplot(grid[0, i]) for i in range(3)]; R = 105
    for i, (ax, c, eight, gone, title) in enumerate(zip(maps, (s0, sr, sh), (nb, r["remote"]["nbr"][a, :8], r["hidden"]["nbr"][b, :8]), ([], [], hid), (f"New station (opened {f[s0]})", f"Remote twin ({f[sr]})", f"Hidden twin ({f[sh]})"))):
        q = local(c, old); keep = (np.abs(q).max(0) < R * 0.97) & ~np.isin(old, gone) & ~np.isin(old, eight) & (old != c); ax.scatter(*q[:, keep], s=11, color=m.GREY, lw=0, zorder=2, label="Open station"); e = local(c, eight)
        for x in e.T:
            ax.plot([0, x[0]], [0, x[1]], color=m.BLUE, lw=0.8, zorder=1)
        ax.scatter(*e, s=18, marker="s", color=m.BLUE, lw=0, zorder=3, label="Its 8 nearest")
        if len(gone):
            ax.scatter(*local(c, gone), s=16, marker="x", color=m.ORANGE, linewidths=1, zorder=3, label="Hidden with it")
        ax.scatter(0, 0, s=85, marker="*", color="#111111", lw=0, zorder=4, label="To predict"); ax.set(xlim=(-R, R), ylim=(-R, R), aspect="equal", xticks=(-50, 0, 50), yticks=(-50, 0, 50)); ax.set_title(title, fontsize=9); ax.set_xlabel("km east", fontsize=9)
        if i:
            ax.set_yticklabels([])
    maps[0].set_ylabel("km north", fontsize=9); h, l = maps[2].get_legend_handles_labels(); maps[1].legend(h, l, loc="upper center", ncol=4, bbox_to_anchor=(0.5, -0.2), handletextpad=0.2, columnspacing=1.2)
    ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.37, right=0.99, top=0.27, bottom=0.05)[0]); m.percent_axis(ax, (-10, -5, 0, 5, 10), -14, 14); m.ground(ax)
    for y, key in enumerate(("remote vs hidden", "new vs hidden", "new vs remote")):
        c, mark = m.look(M.verdict[key]); v = m.logs(M.loc[key]); m.interval(ax, *v, y, c, mark); m.tag(ax, v[0], y + 0.27, M.gap[key], c)
    ax.set_yticks(range(3), ("Remote twins against hidden twins", "New stations against hidden twins", "New stations against remote twins")); ax.set_ylim(-0.5, 2.8); ax.set_xlabel("Difference in the map's error")
    fig.text(0.0, 0.965, "a", fontsize=11, fontweight="bold"); fig.text(0.0, 0.27, "b", fontsize=11, fontweight="bold"); print(f"{len(old):,} old stations, {len(hid)} hidden with the twin"); return fig


if __name__ == "__main__":
    m.style(); three_groups().savefig(f"{ROOT}/figures/paper_3_three_groups.png")
