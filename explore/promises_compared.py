"""EXPLORATORY, 24 December 2026. The promises that can be made for a kriged map, in every setting of the paper. A promise takes three parts: a level, a shape and a target. Leave
one out as it is lacks the target. Distance matching, target weighting (of the errors of leave one out, or of nine ways of hiding: buffered) and the error profile aim at the target
by distance. The model's own error, with a variogram fitted by restricted maximum likelihood, takes its level from the model. Leave one out corrected with the variogram that makes
the best map lacks the right shape. Corrected by the ratio it has all three. Judged on mean absolute errors, and four promises also on root mean square errors. The five samples of
temperature were added after the fourth trial, buffered target weighting and the error profile after a strict reader of draft 13 (explore/closest_rivals.py).
No number is worked out anew here, except leave one out with the variogram of the map for the samples of temperature, on mean absolute errors only.
python explore/promises_compared.py      (after explore/three_uses.py, explore/model_error.py and explore/closest_rivals.py for rain, next and temperature, design/run_d, temperature, clustered/)
Writes results/promises_compared.csv, results/promises_compared_summary.csv and figures/paper_10_promises_compared.png"""
import importlib.util
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = f"{HERE}/.."; sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/clustered"]
spec = importlib.util.spec_from_file_location("study_figures", f"{ROOT}/src/figures.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
MAPS, AIMED, ALL = "leave one out, divided, variogram of the map", ("distance matching", "target weighting"), "all 18 settings"; NINE, PROFILE = ("target weighting, nine ways of hiding", "profile over distance"); BUFFERED, CURVE, BOTH = "target weighting, buffered", "error profile", "target weighting, buffered, divided"
WAYS = {"leave one out": "Leave one out", AIMED[0]: "Distance matching", AIMED[1]: "Target weighting", CURVE: "Error profile\nover distance", BUFFERED: "Target weighting,\nbuffered", "plain error of the model": "The model’s own error", "leave one out, divided": "Leave one out,\ncorrected", BOTH: "Target weighting,\nbuffered, corrected"}
TOLD = [*WAYS, MAPS]                                                   # the last one is in the tables only
SETS = {"rain": ("Rain at new stations, 1900 to 2023", "o", "#1f5f99"), "next": ("Rain at new stations, 2024 and 2025", "s", "#c8511b"), "temperature": ("Temperature at new stations", "^", "#4b8b3b"), "samples": ("Rain, maps from 100 stations", "D", "#7a7a7a"), "warm": ("Temperature, maps from 100 stations", "v", "#8a5fa8")}


def collect():
    rows, keep = [], ["gap", "low90", "high90"]
    for k in ("rain", "next", "temperature"):
        R = pd.read_csv(f"{ROOT}/results/model_error_{k}.csv"); R = R if k != "next" else R.drop(columns=keep, errors="ignore").rename(columns={"together": "gap", "together_low90": "low90", "together_high90": "high90"}); rows.append(R[R.way.isin(TOLD)].assign(setting=k)); Q = pd.read_csv(f"{ROOT}/results/closest_rivals_{k}.csv"); rows.append(Q[Q.way.isin((BUFFERED, CURVE, BOTH))].assign(setting=k, judged_on="mean absolute error"))
    V = pd.read_csv(f"{ROOT}/clustered/results/rivals.csv"); name = {"leave one out": "leave one out", "divided": "leave one out, divided", "divided, variogram of the map": MAPS, "plain error of the model, REML": "plain error of the model"}; V = V[V.way.isin(name)]; rows.append(V.assign(setting="samples", use=V.design, way=V.way.map(name)))
    for k, path in (("rain", "results/exploratory_uses.csv"), ("temperature", "temperature/results/c_uses.csv")):                          # the aimed tests, for mean absolute errors
        q = pd.read_csv(f"{ROOT}/{path}"); rows.append(q[q.setting.isin(AIMED)].rename(columns={"setting": "way"}).assign(setting=k, judged_on="mean absolute error"))
    q = pd.read_csv(f"{ROOT}/design/run_d/results/now/five_methods.csv"); rows.append(q[q.method.isin(AIMED)].assign(setting="next", use=q.places, way=q.method, gap=q.found, judged_on="mean absolute error"))
    q = pd.concat([pd.read_csv(f"{ROOT}/clustered/results/{f}_gaps.csv") for f in ("unread", "oldest")]); q = q[(q.places == "all countries") & q.way.isin(AIMED)]; rows.append(q.assign(setting="samples", use=q.design, judged_on="mean absolute error"))
    new = {NINE: BUFFERED, PROFILE: CURVE, NINE + ", corrected": BOTH}; q = pd.read_csv(f"{ROOT}/clustered/results/agree.csv"); q = q[q.way.isin(new)]; rows.append(q.assign(setting="samples", use=q.design, way=q.way.map(new), judged_on="mean absolute error"))
    q = pd.read_csv(f"{ROOT}/clustered/results/warm_gaps.csv"); name = {"leave one out": "leave one out", "leave one out, corrected": "leave one out, divided", "plain error of the model, REML": "plain error of the model", **{w: w for w in AIMED}, **new}; squares = {"leave one out, squares": "leave one out", "divided, squares": "leave one out, divided", "plain error of the model, REML, squares": "plain error of the model"}
    for names, judged in ((name, "mean absolute error"), (squares, "root mean square")):
        k = q[q.way.isin(names)]; rows.append(k.assign(setting="warm", use=k.design, way=k.way.map(names), judged_on=judged))
    from compare import average; M = pd.read_csv(f"{ROOT}/clustered/results/warm_maps.csv"); M["corrected"] = M["leave one out"] / M["leave one out: variogram of the map"]; rows.append(pd.DataFrame([dict(setting="warm", use=d, judged_on="mean absolute error", way=MAPS, **average(g, "corrected")) for d, g in M.groupby("design", sort=False)]))
    return pd.concat(rows)[["setting", "use", "judged_on", "way", *keep]]


def summary(T):
    f = lambda q: pd.Series(dict(settings=len(q), lowest=q.gap.min(), highest=q.gap.max(), typical_factor=np.exp(np.sqrt((np.log1p(q.gap / 100) ** 2).mean())))); g = lambda q, label: q.groupby(["way", "judged_on"], sort=False)[["gap"]].apply(f).reset_index().assign(settings_used=label); return pd.concat([g(T, ALL), g(T[T.use != "half"], "without the half-empty networks")])


if __name__ == "__main__":
    T = collect(); T.to_csv(f"{ROOT}/results/promises_compared.csv", index=False, float_format="%.5g"); S = summary(T); k = S[S.settings_used == ALL].set_index(["way", "judged_on"]).settings; assert k.pop((MAPS, "root mean square")) == 13 and (k == 18).all() and len(k) == 12; S.to_csv(f"{ROOT}/results/promises_compared_summary.csv", index=False, float_format="%.4g"); print(S.round(3).to_string(index=False))
    m.style(); n = len(WAYS); fig, a = plt.subplots(figsize=(6.6, 5.6)); a.axvspan(100 / 1.1 - 100, 10, color="#ececec", zorder=0); a.axvline(0, color="#777777", lw=0.9, zorder=1); shift = dict(zip(SETS, (0.17, 0.085, 0, -0.085, -0.17)))
    for i, w in enumerate(WAYS):
        measures = [x for x in ("mean absolute error", "root mean square") if ((T.way == w) & (T.judged_on == x)).any()]
        for j, measure in enumerate(measures):
            y = n - 1 - i + (0 if len(measures) == 1 else (0.2, -0.2)[j])
            for k, (label, mark, colour) in SETS.items():
                x = T[(T.way == w) & (T.judged_on == measure) & (T.setting == k)].gap; a.plot(x, np.full(len(x), y + shift[k] * 0.8), mark, ms=5, mfc=colour if not j else "white", mec=colour, mew=1.1, ls="none", zorder=3, clip_on=False)
        if i:
            a.axhline(n - 1 - i + 0.5, color="#d0d0d0", lw=0.7)
        s = S[(S.way == w) & (S.judged_on == "mean absolute error") & (S.settings_used == ALL)].typical_factor.iloc[0]; a.text(30, n - 1 - i, f"{s:.2f}", ha="center", va="center", fontsize=8.5)
    a.text(30, n - 0.42, "typical\nfactor", ha="center", va="bottom", fontsize=7.5, color="#444444"); a.set_yticks([n - 1 - i for i in range(n)], list(WAYS.values())); a.set_ylim(-0.5, n - 0.5); a.set_xlim(-61, 25); a.set_xticks([-60, -40, -20, 0, 20], ["−60", "−40", "−20", "0", "+20"]); a.set_xlabel("Promised error against real error, % (linear scale)"); a.tick_params(axis="y", length=0)
    h = [plt.Line2D([], [], ls="none", marker=k, ms=5, mfc=c, mec=c, label=l) for l, k, c in SETS.values()] + [plt.Line2D([], [], ls="none", marker="o", ms=5, mfc="#444444", mec="#444444", label="Mean absolute error"), plt.Line2D([], [], ls="none", marker="o", ms=5, mfc="white", mec="#444444", label="Root mean square error")]; fig.legend(handles=h, loc="lower center", ncol=3, frameon=False, fontsize=7, handletextpad=0.3, columnspacing=1.2, bbox_to_anchor=(0.54, -0.01)); fig.subplots_adjust(left=0.24, right=0.9, top=0.94, bottom=0.21); fig.savefig(f"{ROOT}/figures/paper_10_promises_compared.png", dpi=300)
