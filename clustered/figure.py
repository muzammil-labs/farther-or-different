"""Figure for the harder test: every promise against the real error for four samples of 100 stations.
python clustered/figure.py [gaps_1906_2023.csv]     Writes figures/paper_8_clustered.png"""
import os
import sys
import importlib.util
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/.."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore"]
spec = importlib.util.spec_from_file_location("explore_figures", f"{ROOT}/explore/figures.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
ROWS = [("leave one out", "Leave one out"), ("ten random folds", "Ten random folds"), ("200 km blocks", "200 km blocks"), ("distance matching", "Distance matching"), ("matched folds", "Matched folds"), ("target weighting", "Target weighting"), ("target weighting, nine ways of hiding", "The same, nine ways of hiding"), ("weighting by sampling intensity", "Weighting by sampling intensity"), ("model with uneven variance", "Model with uneven variance"), ("profile over distance", "Error profile over distance"), ("ratio", "Ratio of stated uncertainty")]; DESIGNS = {"random": "Random", "moderate": "Moderate clusters", "strong": "Strong clusters", "half": "Half of the area empty"}
LOOK = {"right within 10%": (m.BLUE, "o"), "too hopeful": (m.ORANGE, "s"), "too gloomy": (m.ORANGE, "s"), "unclear": (m.GREY, "D")}


def draw(path):
    T = pd.read_csv(path); q = T[T.places == "all countries"].set_index(["way", "design"]); fig, axes = plt.subplots(1, 4, figsize=(7.2, 3.6), sharey=True, gridspec_kw=dict(wspace=0.07)); fig.subplots_adjust(left=0.285, right=0.99, top=0.91, bottom=0.15); y = {w: k + (0.55 if w != "ratio" else 0) for k, (w, _) in enumerate(ROWS[::-1])}
    for ax, (d, title) in zip(axes, DESIGNS.items()):
        m.percent_axis(ax, (-40, 0), -53, 27); m.ground(ax)
        for w, _ in ROWS:
            r = q.loc[(w, d)]; c, k = LOOK[r.verdict]; m.interval(ax, *m.ln([r.gap, r.low90, r.high90]), y[w], c, k, size=34)
        ax.set_yticks([y[w] for w, _ in ROWS], [n for _, n in ROWS]); ax.set_ylim(-0.6, len(ROWS) + 0.15); ax.axhline(0.78, color="#BDBDBD", lw=0.8); ax.set_title(title, fontsize=9); ax.tick_params(axis="x", labelsize=8)
    axes[0].get_yticklabels()[-1].set_fontweight("bold"); fig.text(0.64, 0.02, "Promised error against the real error over the gauged area", ha="center", fontsize=9); return fig


if __name__ == "__main__":
    matplotlib.use("Agg"); m.style(); path = sys.argv[1] if len(sys.argv) > 1 else f"{HERE}/results/gaps_1906_2023.csv"; draw(path).savefig(sys.argv[2] if len(sys.argv) > 2 else f"{ROOT}/figures/paper_8_clustered.png"); print("drawn from", path)
