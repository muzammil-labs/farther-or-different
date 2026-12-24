"""Figure for the environmental maps: what each fold test promises against the real error, for three uses of the map.
python environment/figure.py [folder with uses.csv]   (after environment/uses.py)   Writes figures/paper_7_environment.png"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/.."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore"]
import importlib.util
spec = importlib.util.spec_from_file_location("explore_figures", f"{ROOT}/explore/figures.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
ROWS = [("random", "Random folds"), ("weighting", "Random folds, weighted"), ("matching", "Matched folds"), ("blocks", "200 km blocks"), ("environment", "Folds of similar predictors"), ("nearby", "Errors of nearby stations")][::-1]; MAPS = {"forest": "Forest on environmental predictors", "kriged": "The same with kriged residuals"}


def draw(folder):
    U = pd.read_csv(f"{folder}/uses.csv").set_index(["map", "use", "method"]); fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.9), sharex=True, sharey=True, gridspec_kw=dict(wspace=0.07, hspace=0.30)); fig.subplots_adjust(left=0.235, right=0.985, top=0.885, bottom=0.145)
    for r, (map_, name) in enumerate(MAPS.items()):
        for ax, (use, (_, _, title)) in zip(axes[r], m.USES.items()):
            m.percent_axis(ax, (-40, 0, 60), -50, 105); m.ground(ax)
            for y, (t, _) in enumerate(ROWS):
                if (map_, use, t) in U.index and np.isfinite(U.gap[map_, use, t]):
                    q = U.loc[(map_, use, t)]; c, k = m.look(q); m.interval(ax, *m.ln([q.gap, q.low, q.high]), y, c, k, size=36)
                    if map_ == "kriged" and t != "nearby":
                        ax.plot([m.ln(q["rule"])] * 2, [y - 0.36, y + 0.36], color="#111111", lw=1.3, zorder=5)
                else:
                    ax.text(0.04, y, "not aimed here", fontsize=8, color="#6B6B6B", ha="center", va="center", transform=ax.get_yaxis_transform(), bbox=dict(fc="white", ec="none", pad=1.5)).set_x(0.5)
            ax.set_yticks(range(len(ROWS)), [n for _, n in ROWS]); ax.set_ylim(-0.6, len(ROWS) - 0.4); ax.tick_params(axis="x", labelsize=8)
            if r == 0:
                ax.text(0.5, 1.03, title, transform=ax.transAxes, fontsize=9, ha="center", va="bottom")
        y = axes[r, 0].get_position().y1 + (0.075 if r == 0 else 0.02); fig.text(0.012, y, "ab"[r], fontsize=11, fontweight="bold"); fig.text(0.04, y, name, fontsize=10)
    fig.text(0.61, 0.055, "Promised error against the real error", ha="center", fontsize=9); fig.text(0.61, 0.012, "Black ticks: what the ratio of stated uncertainties foretells", ha="center", fontsize=8, color="#444444"); return fig


if __name__ == "__main__":
    matplotlib.use("Agg"); m.style(); folder = sys.argv[1] if len(sys.argv) > 1 else f"{HERE}/results"; fig = draw(folder); fig.savefig(sys.argv[2] if len(sys.argv) > 2 else f"{ROOT}/figures/paper_7_environment.png"); print("drawn from", folder)
