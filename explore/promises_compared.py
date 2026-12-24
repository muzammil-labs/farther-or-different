"""EXPLORATORY, 24 December 2026. Six promises for a kriged map, in every setting of the paper. A promise takes three parts: a level, a shape and a target. Leave one out as
it is lacks the target. Distance matching and target weighting aim at the target, by hiding and by weights. The model's own error, with a variogram fitted by restricted
maximum likelihood, takes its level from the model. Leave one out corrected with the variogram that makes the best map lacks the right shape. Corrected by the ratio it has all
three. Judged on mean absolute errors, and the four promises that do not aim also on root mean square errors. No number is worked out anew here.
python explore/promises_compared.py      (after explore/three_uses.py, explore/model_error.py rain, next and temperature, design/run_d, temperature and clustered/rivals.py)
Writes results/promises_compared.csv, results/promises_compared_summary.csv and figures/paper_10_promises_compared.png"""
import importlib.util
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = f"{HERE}/.."; sys.path.insert(0, f"{ROOT}/src")
spec = importlib.util.spec_from_file_location("study_figures", f"{ROOT}/src/figures.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
MAPS, AIMED, ALL = "leave one out, divided, variogram of the map", ("distance matching", "target weighting"), "all 13 settings"
WAYS = {"leave one out": "Leave one out\n(no target)", AIMED[0]: "Distance matching\n(aimed by hiding)", AIMED[1]: "Target weighting\n(aimed by weights)", "plain error of the model": "The model’s own error\n(level from the model)", MAPS: "Corrected, variogram\nof the map (wrong shape)", "leave one out, divided": "Leave one out, corrected\n(level, shape and target)"}
SETS = {"rain": ("Rain at new stations, 1900 to 2023", "o", "#1f5f99"), "next": ("Rain at new stations, 2024 and 2025", "s", "#c8511b"), "temperature": ("Temperature at new stations", "^", "#4b8b3b"), "samples": ("Rain, maps from 100 stations", "D", "#7a7a7a")}


def collect():
    rows, keep = [], ["gap", "low90", "high90"]
    for k in ("rain", "next", "temperature"):
        R = pd.read_csv(f"{ROOT}/results/model_error_{k}.csv"); R = R if k != "next" else R.drop(columns=keep, errors="ignore").rename(columns={"together": "gap", "together_low90": "low90", "together_high90": "high90"}); rows.append(R[R.way.isin(WAYS)].assign(setting=k))
    V = pd.read_csv(f"{ROOT}/clustered/results/rivals.csv"); name = {"leave one out": "leave one out", "divided": "leave one out, divided", "divided, variogram of the map": MAPS, "plain error of the model, REML": "plain error of the model"}; V = V[V.way.isin(name)]; rows.append(V.assign(setting="samples", use=V.design, way=V.way.map(name)))
    for k, path in (("rain", "results/exploratory_uses.csv"), ("temperature", "temperature/results/c_uses.csv")):                          # the aimed tests, for mean absolute errors
        q = pd.read_csv(f"{ROOT}/{path}"); rows.append(q[q.setting.isin(AIMED)].rename(columns={"setting": "way"}).assign(setting=k, judged_on="mean absolute error"))
    q = pd.read_csv(f"{ROOT}/design/run_d/results/now/five_methods.csv"); rows.append(q[q.method.isin(AIMED)].assign(setting="next", use=q.places, way=q.method, gap=q.found, judged_on="mean absolute error"))
    q = pd.concat([pd.read_csv(f"{ROOT}/clustered/results/{f}_gaps.csv") for f in ("unread", "oldest")]); q = q[(q.places == "all countries") & q.way.isin(AIMED)]; rows.append(q.assign(setting="samples", use=q.design, judged_on="mean absolute error"))
    return pd.concat(rows)[["setting", "use", "judged_on", "way", *keep]]


def summary(T):
    f = lambda q: pd.Series(dict(settings=len(q), lowest=q.gap.min(), highest=q.gap.max(), typical_factor=np.exp(np.sqrt((np.log1p(q.gap / 100) ** 2).mean())))); g = lambda q, label: q.groupby(["way", "judged_on"], sort=False)[["gap"]].apply(f).reset_index().assign(settings_used=label); return pd.concat([g(T, ALL), g(T[T.use != "half"], "without the half-empty network")])


if __name__ == "__main__":
    T = collect(); T.to_csv(f"{ROOT}/results/promises_compared.csv", index=False, float_format="%.5g"); S = summary(T); assert (S[S.settings_used == ALL].settings == 13).all(); S.to_csv(f"{ROOT}/results/promises_compared_summary.csv", index=False, float_format="%.4g"); print(S.round(3).to_string(index=False))
    m.style(); n = len(WAYS); fig, a = plt.subplots(figsize=(6.6, 4.5)); a.axvspan(100 / 1.1 - 100, 10, color="#ececec", zorder=0); a.axvline(0, color="#777777", lw=0.9, zorder=1); shift = dict(zip(SETS, (0.13, 0.045, -0.045, -0.13)))
    for i, w in enumerate(WAYS):
        measures = [x for x in ("mean absolute error", "root mean square") if ((T.way == w) & (T.judged_on == x)).any()]
        for j, measure in enumerate(measures):
            y = n - 1 - i + (0 if len(measures) == 1 else (0.2, -0.2)[j])
            for k, (label, mark, colour) in SETS.items():
                x = T[(T.way == w) & (T.judged_on == measure) & (T.setting == k)].gap; a.plot(x, np.full(len(x), y + shift[k] * 0.8), mark, ms=5, mfc=colour if not j else "white", mec=colour, mew=1.1, ls="none", zorder=3, clip_on=False)
        if i:
            a.axhline(n - 1 - i + 0.5, color="#d0d0d0", lw=0.7)
        s = S[(S.way == w) & (S.judged_on == "mean absolute error") & (S.settings_used == ALL)].typical_factor.iloc[0]; a.text(30, n - 1 - i, f"{s:.2f}", ha="center", va="center", fontsize=8.5)
    a.text(30, n - 0.42, "typical\nfactor", ha="center", va="bottom", fontsize=7.5, color="#444444"); a.set_yticks([n - 1 - i for i in range(n)], list(WAYS.values())); a.set_ylim(-0.5, n - 0.5); a.set_xlim(-50, 25); a.set_xticks([-40, -30, -20, -10, 0, 10, 20], ["−40", "−30", "−20", "−10", "0", "+10", "+20"]); a.set_xlabel("Promised error against real error, %"); a.tick_params(axis="y", length=0)
    h = [plt.Line2D([], [], ls="none", marker=k, ms=5, mfc=c, mec=c, label=l) for l, k, c in SETS.values()] + [plt.Line2D([], [], ls="none", marker="o", ms=5, mfc="#444444", mec="#444444", label="Mean absolute error"), plt.Line2D([], [], ls="none", marker="o", ms=5, mfc="white", mec="#444444", label="Root mean square error")]; fig.legend(handles=h, loc="lower center", ncol=3, frameon=False, fontsize=7, handletextpad=0.3, columnspacing=1.2, bbox_to_anchor=(0.54, -0.01)); fig.subplots_adjust(left=0.24, right=0.9, top=0.93, bottom=0.215); fig.savefig(f"{ROOT}/figures/paper_10_promises_compared.png", dpi=300)
