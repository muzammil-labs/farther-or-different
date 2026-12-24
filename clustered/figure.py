"""Figure for the harder test: every promise against the real error for maps from 100 stations. The four samples in 14 unread years, and the oldest stations.
python clustered/figure.py [GAPS.csv PICTURE.png]     Writes figures/paper_8_clustered.png. With a file of averages: a picture of these alone"""
import os
import sys
import importlib.util
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/.."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore"]
spec = importlib.util.spec_from_file_location("explore_figures", f"{ROOT}/explore/figures.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
ROWS = [("leave one out", "Leave one out"), ("ten random folds", "Ten random folds"), ("200 km blocks", "200 km blocks"), ("distance matching", "Distance matching"), ("matched folds", "Matched folds"), ("target weighting", "Target weighting"), ("target weighting, nine ways of hiding", "The same, nine ways of hiding"), ("weighting by sampling intensity", "Weighting by sampling intensity"), ("model with uneven variance", "Model with uneven variance"), ("profile over distance", "Error profile over distance"), ("ratio", "Ratio of stated uncertainty")]; DESIGNS = {"random": "\nRandom", "moderate": "Moderate\nclusters", "strong": "Strong\nclusters", "half": "Half of the\narea empty", "oldest": "The 100\noldest stations"}
LOOK = {"right within 10%": (m.BLUE, "o"), "too hopeful": (m.ORANGE, "s"), "too gloomy": (m.ORANGE, "s"), "unclear": (m.GREY, "D")}


def draw(*paths):
    T = pd.concat([pd.read_csv(p) for p in paths]); q = T[T.places == "all countries"].set_index(["way", "design"]); D = [d for d in DESIGNS if d in T.design.values]; fig, axes = plt.subplots(1, len(D), figsize=(7.2, 3.75), sharey=True, gridspec_kw=dict(wspace=0.08)); fig.subplots_adjust(left=0.27, right=0.99, top=0.88, bottom=0.145); y = {w: k + (0.55 if w != "ratio" else 0) for k, (w, _) in enumerate(ROWS[::-1])}
    for ax, d in zip(axes, D):
        m.percent_axis(ax, (-40, 0), -53, 27); m.ground(ax)
        for w, _ in ROWS:
            r = q.loc[(w, d)]; c, k = LOOK[r.verdict]; m.interval(ax, *m.ln([r.gap, r.low90, r.high90]), y[w], c, k, size=32)
        ax.set_yticks([y[w] for w, _ in ROWS], [n for _, n in ROWS]); ax.set_ylim(-0.6, len(ROWS) + 0.15); ax.axhline(0.78, color="#BDBDBD", lw=0.8); ax.set_title(DESIGNS[d], fontsize=9, loc="center"); ax.tick_params(axis="x", labelsize=8)
    axes[0].get_yticklabels()[-1].set_fontweight("bold"); fig.text(0.63, 0.015, "Promised error against the real error over the gauged area", ha="center", fontsize=9); return fig


if __name__ == "__main__":
    matplotlib.use("Agg"); m.style(); paths, to = ([sys.argv[1]], sys.argv[2]) if len(sys.argv) > 2 else ([f"{HERE}/results/unread_gaps.csv", f"{HERE}/results/oldest_gaps.csv"], f"{ROOT}/figures/paper_8_clustered.png"); draw(*paths).savefig(to); print("drawn from", *map(os.path.basename, paths))
