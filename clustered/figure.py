"""Figure for the harder test: every promise against the real error for maps from 100 stations. The four samples in 14 unread years, and the oldest stations.
Black ticks show what the ratio of each test foretells (clustered/foretell.py). The last three rows come from clustered/rivals.py and clustered/agree.py. Corrected means divided by the ratio; the form of the rules is in RESULTS-F.md.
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
AIMED, MODEL = "target weighting, nine ways of hiding, corrected", "plain error of the model, REML"
ROWS = [("leave one out", "Leave one out"), ("ten random folds", "Ten random folds"), ("200 km blocks", "200 km blocks"), ("distance matching", "Distance matching"), ("matched folds", "Matched folds"), ("target weighting", "Target weighting"), ("target weighting, nine ways of hiding", "The same, with buffers"), ("weighting by sampling intensity", "Weighting by sampling intensity"), ("model with uneven variance", "Model with uneven variance"), ("profile over distance", "Error profile over distance"), ("ratio", "Leave one out, corrected"), (AIMED, "With buffers, corrected"), (MODEL, "The model’s own error")]; DESIGNS = {"random": "\nRandom", "moderate": "Moderate\nclusters", "strong": "Strong\nclusters", "half": "Half of the\nnetwork empty", "oldest": "The 100\noldest stations"}
LOOK = {"right within 10%": (m.BLUE, "o"), "too hopeful": (m.ORANGE, "s"), "too gloomy": (m.ORANGE, "s"), "unclear": (m.GREY, "D")}


def draw(*paths):
    T = pd.concat([pd.read_csv(p) for p in paths]); T = T[T.places == "all countries"]; ours = len(paths) > 1; F = pd.read_csv(f"{HERE}/results/foretold.csv").set_index(["way", "design"]).foretold if ours else {}
    if ours:
        A, V = (pd.read_csv(f"{HERE}/results/{f}.csv") for f in ("agree", "rivals")); V = V[V.judged_on == "mean absolute error"]; T = pd.concat([T[T.way != "ratio"], V[V.way == "divided"].assign(way="ratio"), A[A.way == AIMED], V[V.way == MODEL]])
    rows = [r for r in ROWS if r[0] in T.way.values]; q = T.set_index(["way", "design"]); D = [d for d in DESIGNS if d in T.design.values]; fig, axes = plt.subplots(1, len(D), figsize=(7.2, 4.2), sharey=True, gridspec_kw=dict(wspace=0.08)); fig.subplots_adjust(left=0.27, right=0.99, top=0.885, bottom=0.135); last = ("ratio", AIMED, MODEL); y = {w: k + (0.55 if w not in last else 0) for k, (w, _) in enumerate(rows[::-1])}; line = max(y[w] for w in last if w in y) + 0.78
    for ax, d in zip(axes, D):
        m.percent_axis(ax, (-40, 0), -53, 27); m.ground(ax)
        for w, _ in rows:
            r = q.loc[(w, d)]; c, k = LOOK[r.verdict]; m.interval(ax, *m.ln([r.gap, r.low90, r.high90]), y[w], c, k, size=32)
            if (w, d) in getattr(F, "index", ()):
                ax.plot([m.ln(F[w, d])] * 2, [y[w] - 0.43, y[w] + 0.43], color="#111111", lw=1.5, zorder=1.5, solid_capstyle="butt")  # behind the mark and its interval, so that it hides neither
        ax.set_yticks([y[w] for w, _ in rows], [n for _, n in rows]); ax.set_ylim(-0.6, len(rows) + 0.15); ax.axhline(line, color="#BDBDBD", lw=0.8); ax.set_title(DESIGNS[d], fontsize=9, loc="center"); ax.tick_params(axis="x", labelsize=8)
    [t.set_fontweight("bold") for t, (w, _) in zip(axes[0].get_yticklabels(), rows) if w in last]; fig.text(0.63, 0.015, "Promised error against the real error over the gauged area", ha="center", fontsize=9); return fig


if __name__ == "__main__":
    matplotlib.use("Agg"); m.style(); paths, to = ([sys.argv[1]], sys.argv[2]) if len(sys.argv) > 2 else ([f"{HERE}/results/unread_gaps.csv", f"{HERE}/results/oldest_gaps.csv"], f"{ROOT}/figures/paper_8_clustered.png"); draw(*paths).savefig(to); print("drawn from", *map(os.path.basename, paths))
