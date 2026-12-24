"""How far each way of testing a map was off, against what the ratio said beforehand, in every check of the study at once.
(a) rain, sixteen ways and three uses of the map, exploratory; (b) the two trials on later data with rules made public first; (c) the third trial, nine ways and five
samples of 100 stations. The rules of the trials named leave one out only, the other ways were worked out with it; (d) maps from environmental data with kriged residuals.
python explore/foretold.py     (after explore/three_uses.py, design/run_d, temperature, clustered/foretell.py, environment/uses.py)
Writes results/foretold_pairs.csv, results/foretold_misses.csv and figures/paper_9_foretold.png"""
import importlib.util
import os
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/..")
spec = importlib.util.spec_from_file_location("study_figures", f"{ROOT}/src/figures.py"); m = importlib.util.module_from_spec(spec)
DARK, ln, pct = "#4A4A4A", lambda v: np.log1p(np.asarray(v, float) / 100), lambda v: 100 * np.expm1(v)
SAMPLES = {"random": "Random", "moderate": "Moderate clusters", "strong": "Strong clusters", "half": "Half of the network empty", "oldest": "Oldest stations"}


def collect():
    keep = ["check", "place", "way", "foretold", "found", "low90", "high90"]; out = []
    for check, path in (("rain, three uses", "results/exploratory_uses.csv"), ("temperature", "temperature/results/c_uses.csv")):
        q = pd.read_csv(f"{ROOT}/{path}"); q = q[~q.setting.str.contains("corrected")]; out.append(q.assign(check=check, place=q.use, way=q.setting, foretold=pct(q["rule"]), found=q.gap)[keep])
    q = pd.read_csv(f"{ROOT}/design/run_d/results/now/five_methods.csv"); out.append(q.assign(check="rain of 2024 and 2025", place=q.places, way=q.method)[keep])
    q = pd.read_csv(f"{ROOT}/clustered/results/foretold.csv"); out.append(q.assign(check="100 stations", place=q.design)[keep])
    q = pd.read_csv(f"{ROOT}/environment/results/uses.csv"); q = q[(q["map"] == "kriged") & (q.method != "nearby")]; out.append(q.assign(check="environmental map", place=q.use, way=q.method, foretold=q["rule"], found=q.gap)[keep]); return pd.concat(out, ignore_index=True)


def misses(R):
    f = lambda q: pd.Series(dict(pairs=len(q), typical_miss=np.sqrt(((q.found - q.foretold) ** 2).mean()), largest_miss=(q.found - q.foretold).abs().max(), mean_miss=(q.found - q.foretold).mean(), correlation=np.corrcoef(ln(q.found), ln(q.foretold))[0, 1]))
    G = {k: q for k, q in R.groupby("check", sort=False)}; c = G["100 stations"]; G["100 stations, without the error profile"] = c[c.way != "profile over distance"]; g = R.groupby(["check", "place"], sort=False)
    return pd.DataFrame({**{(k, "together"): f(q) for k, q in G.items()}, **{k: f(q) for k, q in g}}).T.rename_axis(["check", "place"]).reset_index()


def draw(R):
    uses = {"all": (m.BLUE, "o", "Where stations opened later"), "remote": (m.ORANGE, "s", "The most remote of these"), "area": (DARK, "^", "The whole gauged area")}; samples = dict(zip(SAMPLES, ((m.BLUE, "o"), ("#5E8FBD", "D"), (m.ORANGE, "s"), ("#7A2E0E", "v"), (DARK, "^"))))
    fig, axes = plt.subplots(2, 2, figsize=(6.4, 6.2), sharex=True, sharey=True, gridspec_kw=dict(wspace=0.07, hspace=0.17)); fig.subplots_adjust(left=0.125, right=0.985, top=0.955, bottom=0.09); ticks = (-50, -25, 0, 25, 60); lo, hi = ln(-52), ln(92)
    def points(ax, q, c, k, hollow=False, label=None):
        ax.errorbar(ln(q.foretold), ln(q.found), yerr=[ln(q.found) - ln(q.low90), ln(q.high90) - ln(q.found)], fmt="none", ecolor=c, elinewidth=0.8, alpha=0.4, zorder=2); ax.scatter(ln(q.foretold), ln(q.found), s=24, marker=k, facecolor="white" if hollow else c, edgecolor=c if hollow else "white", lw=1.1 if hollow else 0.5, zorder=3, label=label)
    for ax, title in zip(axes.flat, ("Rain, 16 ways of hiding, three uses", "Two trials with public rules", "Maps from 100 stations, nine methods", "Maps from environmental data")):
        ax.fill_between([lo, hi], [lo - np.log(1.1), hi - np.log(1.1)], [lo + np.log(1.1), hi + np.log(1.1)], color=m.BAND, lw=0, zorder=0); ax.plot([lo, hi], [lo, hi], color="#6B6B6B", lw=0.9, zorder=1); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal"); ax.set_title(title, fontsize=9, loc="left")
        for f in (ax.set_xticks, ax.set_yticks):
            f([float(ln(t)) for t in ticks], ["0" if t == 0 else f"{t:+d}%".replace("-", "\u2212") for t in ticks])
    a, b, c, d = axes.flat
    for u, (col, k, name) in uses.items():
        points(a, R[(R.check == "rain, three uses") & (R.place == u)], col, k, label=name); points(d, R[(R.check == "environmental map") & (R.place == u)], col, k)
        if u != "area":
            points(b, R[(R.check == "rain of 2024 and 2025") & (R.place == u)], col, k)
        points(b, R[(R.check == "temperature") & (R.place == u)], col, k, hollow=True)
    for s, (col, k) in samples.items():
        points(c, R[(R.check == "100 stations") & (R.place == s)], col, k, label=SAMPLES[s])
    a.legend(loc="lower right", fontsize=7.5, handletextpad=0.2, borderaxespad=0.2); c.legend(loc="lower right", fontsize=7.5, handletextpad=0.2, borderaxespad=0.2); b.scatter([], [], s=24, color=DARK, marker="o", label="Rain, 2024 and 2025"); b.scatter([], [], s=24, facecolor="white", edgecolor=DARK, marker="o", lw=1.1, label="Temperature, 1900 to 2023"); b.legend(loc="lower right", fontsize=7.5, handletextpad=0.2, borderaxespad=0.2)
    for ax, checks in zip(axes.flat, (["rain, three uses"], ["rain of 2024 and 2025", "temperature"], ["100 stations"], ["environmental map"])):
        q = R[R.check.isin(checks)]; ax.text(0.04, 0.95, f"{len(q)} pairs\ntypical difference {np.sqrt(((q.found - q.foretold) ** 2).mean()):.0f} points", transform=ax.transAxes, fontsize=7.5, va="top")
    for ax, t in zip(axes.flat, "abcd"):
        ax.text(-0.02, 1.02, t, transform=ax.transAxes, fontsize=11, fontweight="bold", ha="right", va="bottom")
    fig.text(0.55, 0.012, "Gap that the ratio foretells", ha="center", fontsize=9); fig.text(0.012, 0.52, "Gap found: promised error against real error", va="center", rotation=90, fontsize=9); return fig


if __name__ == "__main__":
    import sys
    sys.path[:0] = [f"{ROOT}/src"]; spec.loader.exec_module(m); matplotlib.use("Agg"); m.style(); R = collect(); R.to_csv(f"{ROOT}/results/foretold_pairs.csv", index=False, float_format="%.5g"); M = misses(R); M.to_csv(f"{ROOT}/results/foretold_misses.csv", index=False, float_format="%.4g"); print(M.round(2).to_string(index=False)); draw(R).savefig(f"{ROOT}/figures/paper_9_foretold.png")
