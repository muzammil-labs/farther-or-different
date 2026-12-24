"""Fills the tables of source.md from results/*.csv, writes draft.md (to read on GitHub), then paper.tex and paper.pdf.
python paper/build.py"""
import os
import re
import subprocess
import sys
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(HERE, "..", "results")
TESTS = ["leave one out", "leave three out", "200 km blocks", "distance matching", "target weighting"]; PAIRS = ["new vs remote", "new vs hidden", "remote vs hidden"]
HEAD = {"leave one out": "Leave one out", "leave three out": "Leave three out", "200 km blocks": "200 km blocks", "distance matching": "Distance matching", "target weighting": "Target weighting"}
PAIR = {"new vs remote": "New stations against remote twins", "new vs hidden": "New stations against hidden twins", "remote vs hidden": "Remote twins against hidden twins"}
COUNTRY = dict(US="United States", AS="Australia", BR="Brazil", CA="Canada", MX="Mexico", IN="India", SW="Sweden", SF="South Africa", GM="Germany", FI="Finland", RS="Russia", NO="Norway", CH="China", VE="Venezuela", JA="Japan", ID="Indonesia")
csv = lambda name, **k: pd.read_csv(f"{R}/{name}.csv", **k)
num = lambda v, d=0: f"{abs(v):.{d}f}" if round(v, d) == 0 else f"{v:.{d}f}".replace("-", "−")
pct = lambda v, d=0: num(v, d) + "%"
span = lambda a, b, d=1: f"{num(a, d)} to {num(b, d)}%"
WORD = {"right within 10%": "Right within 10%", "too gloomy": "Too high", "too hopeful": "Too low", "unclear": "Unclear"}
cell = lambda r, d=0: f"{num(r.gap, d)} ({num(r.low)}, {num(r.high)})"


def pipe(rows, head, widths=None, align=None):
    """A pipe table. widths are relative; align is one letter a column."""
    n = len(head); widths = widths or [10] * n; align = align or "l" + "r" * (n - 1); rule = [(":" if a == "c" else "") + "-" * w + (":" if a in "cr" else "") for a, w in zip(align, widths)]
    return "\n".join("| " + " | ".join(str(c) for c in r) + " |" for r in (head, rule, *rows))


def main():
    M = csv("main"); M = M[M.part == "test"].rename(columns={"name": "name_"}); B = csv("exploratory_uses_registered", index_col=0)
    return "**Table ⟦T_main⟧.** Promised error against real error where stations opened later, averaged over 13 countries with 35,444 new stations. Below zero the promise is too low, above zero too high. The second interval was not planned. It also counts differences between years. Countries then get other weights, so its centre lies up to 1 point from the gap. The last column is the 99% interval for one more country (Higgins et al., 2009).\n\n" + pipe([(HEAD[r.name_], pct(r.gap, 1), span(r.low, r.high), span(B.low2[r.name_], B.high2[r.name_]), WORD[r.verdict], num(r.spread, 0) + " points", span(r.next_low, r.next_high, 0)) for r in M.itertuples()], ("Method", "Gap", "99% interval, as registered", "Counting years, not planned", "Verdict", "Spread between countries", "One more country"), (20, 8, 16, 16, 19, 12, 13), "lrrrlrr")


def corrected():
    """Leave one out divided by its ratio, at the three uses of the main study, from explore/model_error.py."""
    M = csv("model_error_rain"); return M[(M.judged_on == "mean absolute error") & (M.way == "leave one out, divided")].set_index("use")


def uses():
    U = csv("exploratory_uses").set_index(["use", "setting"]); X = corrected()
    for u in X.index:
        U.loc[(u, "leave one out, corrected"), ["gap", "low", "high"]] = X.loc[u, ["gap", "low", "high"]].values
    rows = []; f = lambda u, t: (f"{num(U.gap[u, t])} ({num(U.low[u, t])}, {num(U.high[u, t])})", num(100 * np.expm1(U.rule[u, t])) if "corrected" not in t else "–")
    for t, label in [("leave 1 out", "Leave one out"), *[(f"leave {m} out", f"Leave {w} out") for m, w in ((2, "two"), (3, "three"), (4, "four"), (6, "six"), (8, "eight"), (12, "12"), (20, "20"), (40, "40"))], *[(f"{k} km blocks",) * 2 for k in (25, 50, 100, 200, 400)], ("distance matching", "Distance matching"), ("target weighting", "Target weighting"), ("leave one out, corrected", "Leave one out, corrected")]:
        rows.append((label, *f("all", t), *f("remote", t), *f("area", t)))
    return "**Table ⟦T_uses⟧.** Exploratory. Every method for three uses of the map: the gap in percent with its 99% interval, and beside it what the uncertainty ratio foretells. The errors are those of the registered map. The averages are over 13 countries, and over 11 for the most remote places. Groups count the station itself. The last three rows are aimed at the places of use.\n\n" + pipe(rows, ("Method", "Where stations opened later", "Fore-told", "The most remote of these", "Fore-told", "The whole gauged area", "Fore-told"), (22, 21, 7, 21, 7, 21, 7), "lrrrrrr")


WAYS = [("leave one out", "Leave one out, as it is"), ("distance matching", "Distance matching"), ("target weighting", "Target weighting"), ("profile, leave one out", "Error profile over distance"), ("profile, nine ways of hiding", "The same, from nine ways of hiding"), ("8 nearest", "Errors of the 8 nearest hidden stations"), ("1 nearest", "Error of the nearest hidden station"), ("30 nearest", "Errors of the 30 nearest"), ("ratio", "Leave one out, corrected by the ratio"), ("ratio, 30 nearest", "Combined: the 30 nearest errors and the correction")]


def rules():
    A = csv("exploratory_rules").set_index(["use", "rule"]); U = ("all", "remote", "area"); X = corrected()
    for u in U:
        A.loc[(u, "ratio"), ["gap", "low", "high", "country_miss"]] = X.loc[u, ["gap", "low", "high", "off_in_a_country"]].values
    rows = [(label, *[f"{num(A.gap[u, r])} ({num(A.low[u, r])}, {num(A.high[u, r])})" for u in U], *[num(A.country_miss[u, r]) for u in U]) for r, label in WAYS] + [("Chance alone", "–", "–", "–", *[num(A.country_chance[u, WAYS[-1][0]]) for u in U])]
    return "**Table ⟦T_rules⟧.** Exploratory. Ways to carry the errors of hidden stations to the places of use. None uses a new station. First the gap in percent, averaged over countries, with its 99% interval. Then the mean absolute gap of the countries. A promise of 0.72 of the real error is off by a factor of 1.39, which counts as 39% here and as a gap of −28% elsewhere. The last row is what chance alone would give there, since each real error comes from a sample of places.\n\n" + pipe(rows, ("Way", "Where stations opened later", "Most remote", "Whole gauged area", "Mean absolute gap of countries: opened later", "Most remote", "Whole area"), (34, 17, 20, 18, 12, 9, 9))


def predictions():
    """Every prediction of the four trials with public rules, and what came of it."""
    D = pd.read_csv(f"{HERE}/../design/run_d/results/now/verdicts.csv").iloc[0]; C = pd.read_csv(f"{HERE}/../temperature/results/c_verdicts.csv").set_index("prediction"); V = pd.read_csv(f"{HERE}/../clustered/results/unread_verdicts.csv"); T = pd.concat([pd.read_csv(f"{HERE}/../clustered/results/{f}_gaps.csv") for f in ("unread", "oldest")]).query("places == 'all countries'").set_index(["way", "design"]); z, e = 1.6448536, lambda v: 100 * np.expm1(v)
    low = lambda g, a, b: f"{num(-e(g))}% too low ({num(-e(b))} to {num(-e(a))}%)"; power = lambda x, a, b: f"{x:.2f} ({a:.2f} to {b:.2f})"; left = lambda x, a, b: f"{num(e(x))}% ({num(e(a))} to {num(e(b))}%)"; gap = lambda w, d, k=("low90", "high90"): f"{num(T.gap[w, d])}% ({num(T[k[0]][w, d])} to {num(T[k[1]][w, d])}%)"; word = lambda v: v[0].upper() + v[1:]; c = lambda k: (C.value[k], C.low90[k], C.high90[k]); held = lambda k: "Holds" if (V[V.prediction == k].outcome == "holds").all() else "See Appendix F"
    half = z * D.D2_se * abs(D.foretold_remote); g = C.loc["C2"]; h = (g.high90 - g.low90) / 2 * abs(g.foretold); r, l = "ratio", "leave one out"; worst = lambda w: max(abs(np.log1p(T.gap[w, d] / 100)) for d in ("random", "moderate", "strong", "half")); others = [w for w in T.index.levels[0] if w not in ("ratio", "ratio, aimed", "ratio, variogram of the map", "combined")]; assert len(others) == 10; near = min(others, key=worst)
    rows = [("**Rain of 2024 and 2025**", "", ""), ("Errors grow with $u$ to the power 1 (±0.5)", power(D.D1, D.D1 - z * D.D1_se, D.D1 + z * D.D1_se), word(D.D1_verdict)), (f"Most remote places: leave-one-out {num(-e(D.foretold_remote))}% too low (share found ±0.5)", low(D.gap_remote, D.gap_remote - half, D.gap_remote + half) + f"; share {power(D.D2, D.D2 - z * D.D2_se, D.D2 + z * D.D2_se)}", word(D.D2_verdict)), ("All new stations: nothing left after the correction (±15%)", left(D.D3, D.D3 - z * D.D3_se, D.D3 + z * D.D3_se), word(D.D3_verdict)),
            ("**Yearly temperature**", "", ""), ("Errors grow with $u$ to the power 1 (±0.5)", power(*c("C1")), word(C.verdict.C1)), (f"Most remote places: leave-one-out {num(-e(g.foretold))}% too low (share found ±0.6)", low(g.gap, g.gap - h, g.gap + h) + f"; share {power(*c('C2'))}", word(C.verdict.C2)), ("All new stations: nothing left after the correction (±10%)", left(*c("C3")), word(C.verdict.C3)),
            ("**Rain, maps from 100 stations, 14 unread years**", "", ""), ("Corrected leave-one-out right within 10% for random, moderate and strong samples", ", ".join(f"{num(T.gap[r, d])}%" for d in ("random", "moderate", "strong")), held("F1")), ("The same within a factor of 1.2 with half of the network empty", gap(r, "half"), held("F2")), ("Its largest gap is smaller than that of each of ten published ways", f"A factor of {np.exp(worst(r)):.2f}, next {np.exp(worst(near)):.2f}", held("F3")), ("With the variogram of the map it is too low for strong samples and with half empty", f"{num(T.gap['ratio, variogram of the map', 'strong'])}% and {num(T.gap['ratio, variogram of the map', 'half'])}%", held("F4")),
            ("**Rain, maps from the 100 oldest stations, 56 years**", "", ""), ("Corrected leave-one-out within a factor of 1.2", gap(r, "oldest"), held("F5")), ("Leave-one-out itself is too low, and further off", gap(l, "oldest"), held("F6"))]
    G = pd.read_csv(f"{HERE}/../clustered/results/warm_gaps.csv").set_index(["way", "design"]); w = pd.read_csv(f"{HERE}/../clustered/results/warm_verdicts.csv"); w = w[w.prediction != "setting"].outcome.str.capitalize().tolist(); g4 = lambda k, d: f"{num(G.gap[k, d])}% ({num(G.low90[k, d])} to {num(G.high90[k, d])}%)"; near3 = lambda k: ", ".join(f"{num(G.gap[k, d])}%" for d in ("random", "moderate", "strong")); a4, b4 = "leave one out, corrected", "target weighting, nine ways of hiding, corrected"; assert len(w) == 11 and w[:3] == w[5:8] == ["Holds"] * 3
    rows += [("**Yearly temperature, maps from 100 stations, 42 years**", "", ""), ("Corrected leave-one-out right within 10% for random, moderate and strong samples", near3(a4), w[0]), ("The same within a factor of 1.2 with half of the network empty", g4(a4, "half"), w[3]), ("The same within a factor of 1.2 for the 100 oldest stations", g4(a4, "oldest"), w[4]), ("Target weighting with buffers, corrected: right within 10% for the first three samples", near3(b4), w[5]), ("The same within a factor of 1.2 with half of the network empty", g4(b4, "half"), w[8]), ("The same within a factor of 1.2 for the 100 oldest stations", g4(b4, "oldest"), w[9]), ("For one map, each of eight methods is nearer to the truth once corrected", "Eight of eight", w[10])]
    return "**Table ⟦T_predictions⟧.** Every prediction of the four trials and what was found, with 90% intervals. The predictions were public before the values that decide them were read, with two exceptions: 42 of the 56 years of the oldest rain stations had been read for the main study, and the temperatures of the fourth trial for the second. In brackets behind a prediction is the band in which the interval had to lie. The share is what was found over what was foretold, both as logarithms. For rain maps from 100 stations the predictions on corrected leave-one-out were made with and without the United States, and held in both. There the correction has the form of the rules, which differs from that of Section 4.2 by about 1 point.\n\n" + pipe(rows, ("Prediction", "Found", "Verdict"), (60, 30, 10), "lll")


def trials():
    """The four trials in short: leave one out as it is and corrected."""
    D = pd.read_csv(f"{HERE}/../design/run_d/results/now/verdicts.csv").iloc[0]; C = pd.read_csv(f"{HERE}/../temperature/results/c_verdicts.csv").set_index("prediction"); X = csv("promises_compared").query("judged_on == 'mean absolute error'").set_index(["way", "setting", "use"]).gap; e = lambda v: 100 * np.expm1(v); L, K = "leave one out", "leave one out, divided"; many = lambda w, k, D: ", ".join(num(X[w, k, d]) for d in D[:-1]) + f" and {num(X[w, k, D[-1]])}%"; four, three = ("random", "moderate", "strong", "half"), ("random", "moderate", "strong")
    left = lambda g, f: num(100 * np.expm1(g - f)) + "%"; g = C.loc["C2"]
    rows = [("Rain of 2024 and 2025, most remote places", "Years not read before", f"{num(e(D.gap_remote))}% ({num(e(D.foretold_remote))}% foretold)", left(D.gap_remote, D.foretold_remote), "All three predictions held"),
            ("Yearly temperature, most remote places", "Another quantity", f"{num(e(g.gap))}% ({num(e(g.foretold))}% foretold)", left(g.gap, g.foretold), "One held, two stayed open"),
            ("Rain, maps from 100 stations: random, moderate and strong clusters, half empty", "14 unread years, small samples", many(L, "samples", four), many(K, "samples", four), "All held, as was nearly certain"),
            ("– from the 100 oldest stations", "14 of 56 years unread", f"{num(X[L, 'samples', 'oldest'])}%", f"{num(X[K, 'samples', 'oldest'])}%", "Held"),
            ("Temperature, maps from 100 stations: random, moderate and strong clusters", "Small samples of another quantity", many(L, "warm", three), many(K, "warm", three), "Held"),
            ("– half empty", "", f"{num(X[L, 'warm', 'half'])}%", f"{num(X[K, 'warm', 'half'])}%", "Open"), ("– from the 100 oldest stations", "", f"{num(X[L, 'warm', 'oldest'])}%", f"{num(X[K, 'warm', 'oldest'])}%", "Open")]
    return "**Table ⟦T_trials⟧.** The four trials in short: average gap of leave-one-out as it is and once divided by its ratio, and what came of the predictions by the rules. “Open” means that the interval did not lie inside the limits, but did not rule them out either. No prediction failed.\n\n" + pipe(rows, ("Trial", "What was new", "Leave-one-out", "Corrected", "By the rules"), (36, 20, 24, 18, 20), "lllll")


def nine():
    """Tests as they are, corrected, and the model's own error, on the maps from 100 stations: averages, and the root mean square gap of single maps."""
    f = f"{HERE}/../clustered/results/"; A = pd.read_csv(f + "agree.csv").set_index(["way", "design"]).gap; G = pd.read_csv(f + "agree_range.csv").set_index(["promises", "design"]); V = pd.read_csv(f + "rivals.csv").query("judged_on == 'mean absolute error'").set_index(["way", "design"]).gap; O = pd.read_csv(f + "one_map.csv"); O = O[O.judged_on == "mean absolute error"]; miss = O.set_index(["way", O.state.fillna("")])["all five"]; D = ("random", "moderate", "strong", "half", "oldest"); rows = []
    for w, label in (("leave one out", "Leave one out"), ("distance matching", "Distance matching"), ("target weighting, nine ways of hiding", "Target weighting, with buffers")):
        rows += [(label, *[num(A[w, d]) for d in D], f"{miss[w, 'as it is']:.2f}"), ("– corrected", *[num(A[w + ", corrected", d]) for d in D], f"{miss[w, 'corrected']:.2f}")]
    for k, label, state in (("as they are", "Nine methods, lowest to highest", "as it is"), ("corrected", "– corrected", "corrected")):
        q = miss[miss.index.get_level_values(1) == state].drop("the test whose ratio is nearest to 1", errors="ignore"); assert len(q) == 9, q; rows.append((label, *[f"{num(G.lowest[k, d])} to {num(G.highest[k, d])}" for d in D], f"{q.min():.2f} to {q.max():.2f}"))
    w = "plain error of the model, REML"; rows.append(("The model's own error", *[num(V[w, d]) for d in D], f"{miss['rivals: ' + w, '']:.2f}"))
    return "**Table ⟦T_nine⟧.** Exploratory. Maps from 100 stations: average gaps in percent, for mean absolute errors. The last column is the root mean square gap of single maps as a factor, over all five samples with equal weight. “To” joins the lowest and the highest of nine methods. Intervals are in Tables ⟦T_clustered⟧ and ⟦T_rivals⟧.\n\n" + pipe(rows, ("Promise", "Random", "Moderate clusters", "Strong clusters", "Half empty", "Oldest stations", "Single maps"), (32, 12, 12, 12, 12, 12, 14))


def clustered():
    """The third trial: every promise for maps from 100 stations, in the 14 unread years and for the oldest stations."""
    f = f"{HERE}/../clustered/results/"; T = pd.concat([pd.read_csv(f + "unread_gaps.csv"), pd.read_csv(f + "oldest_gaps.csv")]); q = T[T.places == "all countries"].set_index(["way", "design"]); D = ("random", "moderate", "strong", "half", "oldest"); star = {"right within 10%": "", "too hopeful": "*", "too gloomy": "*", "unclear": ""}
    names = [("leave one out", "Leave one out"), ("ten random folds", "Ten random folds"), ("200 km blocks", "200 km blocks"), ("distance matching", "Distance matching"), ("matched folds", "Matched folds"), ("target weighting", "Target weighting"), ("target weighting, nine ways of hiding", "The same, with buffers"), ("weighting by sampling intensity", "Weighting by intensity"), ("model with uneven variance", "Uneven variance"), ("profile over distance", "Error profile"), ("ratio", "Leave one out, corrected†"), ("ratio, variogram of the map", "The same, map's variogram†"), ("combined", "Combined way")]
    text = lambda q, w: [f"{num(q.gap[w, d])} ({num(q.low90[w, d])}, {num(q.high90[w, d])}){star[q.verdict[w, d]]}" for d in D]; A, V = pd.read_csv(f + "agree.csv").set_index(["way", "design"]), pd.read_csv(f + "rivals.csv").query("judged_on == 'mean absolute error'").set_index(["way", "design"]); own = {"ratio": "divided", "ratio, variogram of the map": "divided, variogram of the map"}
    rows = [(label, *(text(V, own[w]) if w in own else text(q, w))) for w, label in names]; rows += [("With buffers, corrected†", *text(A, "target weighting, nine ways of hiding, corrected")), ("The model's own error†", *text(V, "plain error of the model, REML"))]
    return "**Table ⟦T_clustered⟧.** Maps made from 100 stations: the gap in percent with its 90% interval. The first four samples are averaged over 12 countries in 14 years not read before, the oldest stations over 18 countries in 56 years. A star marks a promise that is too low or too high (99% interval). A dagger marks what was worked out after the trial. The correction in the form of the rules is in Tables ⟦T_predictions⟧ and ⟦T_rivals⟧.\n\n" + pipe(rows, ("Way", "Random", "Moderate clusters", "Strong clusters", "Half empty", "Oldest stations"), (24, 20, 20, 20, 20, 20))


def warm():
    """The fourth trial: every test on maps of temperature from 100 stations, as it is and corrected."""
    q = pd.read_csv(f"{HERE}/../clustered/results/warm_gaps.csv").set_index(["way", "design"]); D = ("random", "moderate", "strong", "half", "oldest"); star = {"right within 10%": "", "too hopeful": "*", "too gloomy": "*", "unclear": ""}; text = lambda w: [f"{num(q.gap[w, d])} ({num(q.low90[w, d])}, {num(q.high90[w, d])}){star[q.verdict[w, d]]}" for d in D]
    names = [("leave one out", "Leave one out"), ("ten random folds", "Ten random folds"), ("200 km blocks", "200 km blocks"), ("distance matching", "Distance matching"), ("matched folds", "Matched folds"), ("target weighting", "Target weighting"), ("target weighting, nine ways of hiding", "The same, with buffers"), ("weighting by sampling intensity", "Weighting by intensity"), ("profile over distance", "Error profile")]
    rows = [r for w, label in names for r in ((label, *text(w)), ("– corrected", *text(w + ", corrected")))] + [("Leave one out, corrected with REML", *text("divided, REML")), ("The model's own error", *text("plain error of the model, REML"))]
    return "**Table ⟦T_warm⟧.** Maps of yearly temperature made from 100 stations: the gap in percent with its 90% interval. The first four samples are averaged over 7 countries, the oldest stations over 11, in 42 years. A star marks a promise that is too low or too high (99% interval). The rules made predictions for leave-one-out and for target weighting with buffers, both corrected.\n\n" + pipe(rows, ("Way", "Random", "Moderate clusters", "Strong clusters", "Half empty", "Oldest stations"), (24, 20, 20, 20, 20, 20))


def rivals():
    """The closest rivals of the correction, on the maps from 100 stations."""
    V = pd.read_csv(f"{HERE}/../clustered/results/rivals.csv").set_index(["judged_on", "way", "design"]); O = pd.read_csv(f"{HERE}/../clustered/results/one_map.csv"); O = O[O.way.str.startswith("rivals: ")]; O = O.assign(way=O.way.str[8:]).set_index(["judged_on", "way"])["all five"]; D = ("random", "moderate", "strong", "half", "oldest"); rows = []
    for j, ways in (("root mean square", ("leave one out", "divided", "divided, REML", "divided, variogram of the map", "corrected", "Pronzato and Rendas", "Pronzato and Rendas, REML", "Pronzato and Rendas, variogram of the map", "plain error of the model, REML")), ("mean absolute error", ("leave one out", "divided", "divided, REML", "divided, variogram of the map", "corrected", "plain error of the model, REML"))):
        rows.append((f"**{'Root mean square' if j.endswith('square') else 'Mean absolute'}**", *[""] * 6)); names = {"leave one out": "Leave one out", "divided": "– corrected", "divided, REML": "– with REML", "divided, variogram of the map": "– with the map's", "corrected": "– form of the rules", "Pronzato and Rendas": "Pronzato, Rendas", "Pronzato and Rendas, REML": "– with REML", "Pronzato and Rendas, variogram of the map": "– with the map's", "plain error of the model, REML": "Model's own error"}
        rows += [(names[w], *[f"{num(V.gap[j, w, d])} ({num(V.low90[j, w, d])}, {num(V.high90[j, w, d])})" for d in D], f"{O[j, w]:.2f}") for w in ways]
    return "**Table ⟦T_rivals⟧.** Exploratory. The correction and its closest rivals on maps from 100 stations, for root mean square and for mean absolute errors: the gap in percent with its 90% interval, and the root mean square gap of single maps as in Table ⟦T_nine⟧. The correction and the weights of Pronzato and Rendas (2024) use the second variogram, unless they are marked with REML or with the map's variogram. The model's own error uses REML. The form of the rules is explained above.\n\n" + pipe(rows, ("Promise", "Random", "Moderate clusters", "Strong clusters", "Half empty", "Oldest stations", "Single maps"), (17, 20, 20, 20, 20, 20, 8))


def promises(part="aimed"):
    """The numbers behind the figure of all promises. part: the published methods, those that use the model, or root mean square errors."""
    j = "root mean square" if part == "squares" else "mean absolute error"; T = csv("promises_compared").set_index(["judged_on", "way", "setting", "use"]); base, own, maps, cut, both = {"leave one out": "Leave one out"}, {"plain error of the model": "The model's own error"}, {"leave one out, divided, variogram of the map": "Corrected, variogram of the map"}, {"leave one out, divided": "Leave one out, corrected"}, {"target weighting, buffered, divided": "Target weighting with buffers, corrected"}
    W = {"aimed": base | {"distance matching": "Distance matching", "target weighting": "Target weighting", "error profile": "Error profile", "target weighting, buffered": "Target weighting with buffers"}, "model": own | maps | cut | both, "squares": base | own | maps | cut}[part]; factor = lambda gap: f"{np.exp(np.sqrt((np.log1p(gap / 100) ** 2).mean())):.2f}"
    label = {"rain": dict(all="Rain: opened later", remote="Rain: most remote", area="Rain: whole area"), "next": dict(all="2024 and 2025: opened later", remote="2024 and 2025: most remote"), "temperature": dict(all="Temperature: opened later", remote="Temperature: most remote", area="Temperature: whole area"), "samples": dict(random="100 stations: random", moderate="100 stations: moderate clusters", strong="100 stations: strong clusters", half="100 stations: half empty", oldest="100 oldest stations"), "warm": dict(random="100 thermometers: random", moderate="100 thermometers: moderate clusters", strong="100 thermometers: strong clusters", half="100 thermometers: half empty", oldest="100 oldest thermometers")}
    rows = [(text, *[f"{num(T.gap[j, w, k, u])} ({num(T.low90[j, w, k, u])}, {num(T.high90[j, w, k, u])})" if (j, w, k, u) in T.index else "–" for w in W]) for k, q in label.items() for u, text in q.items()]; q = {w: T.loc[(j, w)].gap for w in W}
    rows += [("Typical factor", *[factor(g) for g in q.values()]), ("– without the half-empty networks", *[factor(g[g.index.get_level_values("use") != "half"]) for g in q.values()])]
    head = {"aimed": "**Table ⟦T_promises⟧.** Exploratory. The numbers behind Figure ⟦F_promises⟧ for mean absolute errors, published methods: the gap in percent with its 90% interval. Averages are over 13 countries for rain (11 at the most remote places), 9 for temperature (7), 12 for the rain maps from 100 stations (18 for the oldest stations), and 7 for those of temperature (11). For the rain of 2024 and 2025 all waves are taken together.",
            "model": "**Table ⟦T_promisesmodel⟧.** Exploratory. The same for promises that use the uncertainty stated by the model.", "squares": "**Table ⟦T_promisessquares⟧.** Exploratory. The same for root mean square errors. The methods that aim by distance were not worked out for these. A dash marks what is missing, and the typical factor there is over 13 settings."}[part]
    return head + "\n\n" + pipe(rows, ("Setting", *W.values()), (24, *[20] * 5) if len(W) == 5 else (32, *[17] * len(W)))


def twins():
    M = csv("main").rename(columns={"name": "name_"}); M = M[M.part != "test"]
    return "**Table ⟦T_twins⟧.** The map's error in one group against another, averaged over 11 countries with 19,350 matched new stations.\n\n" + pipe([(PAIR[r.name_], pct(r.gap, 1), span(r.low, r.high), r.verdict[0].upper() + r.verdict[1:], num(r.spread, 0) + " points") for r in M.itertuples()], ("Pair", "Difference", "98.3% interval", "Verdict", "Spread between countries"), (34, 10, 18, 10, 16), "lrrlr")


def wide(names, S, cols, head, first="Analysis", d=0, mark=None):
    rows = []
    for key, label in names:
        q = S[S.analysis == key].set_index("name"); r = [label]
        for c in cols:
            r.append("–" if c not in q.index else cell(q.loc[c], d) + ("*" if mark is not None and str(q.verdict[c]) != str(mark[c]) else ""))
        k = q.loc[[c for c in cols if c in q.index]]; rows.append(r + [f"{int(k.countries.max())}", f"{int(k.stations.max()):,}"])
    return pipe(rows, (first, *head, "Countries", "Stations"), (18 if len(cols) > 3 else 30, *[23 if len(cols) > 3 else 19] * len(cols), 11, 10))


SEC = [("main result", "All new places"), ("remote new stations only", "Most remote new places"), ("new gauges at old places", "New gauges at old places"), ("year 1 to 3 after opening", "Stations followed for 6 years: at first"), ("same stations 3 years on", "– 3 years later"), ("same stations 6 years on", "– 6 years later"), ("kriging with a trend on elevation", "Kriging with a trend on elevation")]
ROB = [("main result", "As registered"), ("RMSE instead of mean error", "Root mean square instead of mean error"), ("rain in mm, not logs", "Rain in mm instead of logs"), ("spatial check obeyed", "Spatial quality check obeyed"), ("long-record checks ignored", "Outlier checks ignored"), ("330 days", "At least 330 days"), ("360 days", "At least 360 days"), ("all operators as one network", "All operators as one network"), ("waves from 1956 only", "From 1956 only")]


def secondary():
    S = csv("secondary"); return "**Table ⟦T_secondary⟧.** Planned secondary analyses. Gap in percent with its registered 99% interval.\n\n" + wide(SEC, S, TESTS, [HEAD[t] for t in TESTS])


def robust():
    S = csv("secondary"); m = S[S.analysis == "main result"].set_index("name").verdict; return "**Table ⟦T_robust⟧.** The five methods under each pre-registered check. Gap in percent with its 99% interval. A star marks a verdict that differs from the registered analysis.\n\n" + wide(ROB, S, TESTS, [HEAD[t] for t in TESTS], "Check", 1, m)


def robusttwins():
    S = csv("secondary"); m = S[S.analysis == "main result"].set_index("name").verdict; more = [("calipers halved", "Limits for twins halved"), ("twins from anywhere in the network", "Twins from anywhere in the network"), ("twins within 200 m of elevation", "Twins within 200 m of elevation"), *SEC[1:]]
    S = S.assign(verdict=S.verdict.where(S.verdict.notna(), S.name.map(m))); return "**Table ⟦T_robusttwins⟧.** The three groups under each check. Difference in percent with its 98.3% interval, stars as in Table ⟦T_robust⟧. The last eight rows were planned secondary analyses without verdicts, the last six those of Table ⟦T_secondary⟧.\n\n" + wide(ROB + more, S, PAIRS, ["New against remote", "New against hidden", "Remote against hidden"], "Check", 1, m)


LIST = [
    ("Years read", "Every third, 1900 to 2023", "42 files show every opening within three years, at a third of the download", "Not varied"),
    ("Days covered", "350", "Loses at most two weeks", "330, 360 (Table ⟦T_robust⟧)"),
    ("Predicted value", "ln(mm + 10)", "Rain errors grow with the amount. The 10 keeps deserts in range", "mm (Table ⟦T_robust⟧); + 1, + 50"),
    ("Same place", "1 km", "Two gauges this close measure the same place", "0.2, 3 km"),
    ("Moved gauge", "5 km and one year", "A typical station move", "1, 10 km"),
    ("Wave size", "40 old, 12 new", "Enough to choose a variogram and average an error", "20 and 6; 100 and 30"),
    ("Archive rule", "Two thirds in one year", "An archive starts all at once", "None; one half"),
    ("Neighbours in the map", "16", "A common choice in local kriging", "8, 32"),
    ("Variogram", "Best of 9", "Covers short to long range", "1 fixed; best of 42; 1,000 stations for the choice"),
    ("Test stations a wave", "3,000", "Computing time", "1,000; two other random samples"),
    ("Leave three out", "3", "Advised by its authors", "1 to 40 (Table ⟦T_uses⟧)"),
    ("Blocks", "200 km", "A common size", "25 to 400 km (Table ⟦T_uses⟧); grid moved by half a block"),
    ("Target weighting", "Distance and elevation in fifths", "Both are known everywhere", "Thirds; tenths; distance only"),
    ("Twins", "3 of each kind within 500 km", "Same region, less noise", "1, 10; 250 km; anywhere (Table ⟦T_robusttwins⟧)"),
    ("Limits for twins", "0.20 for log distance, 0.29 for one-sidedness", "A fifth of a log unit is about 20% in distance", "Halved (Table ⟦T_robusttwins⟧); doubled"),
    ("Variance cells", "3 by 3 degrees", "About the reach of the errors", "1, 6 degrees"),
    ("Country counts", "20 new stations in 5 cells", "Fewer give no usable variance", "10; 100"),
    ("Verdict margin", "10%", "A judgement: less than the gap between leave-one-out and blocks in simulations", "5% (Section 3.3)"),
]


def parameters():
    a = "**Table ⟦T_parameters⟧.** Every fixed number, why it was chosen, and what else was tried. Values without a table or section were tried after the opening and are in Table ⟦T_sweep⟧.\n\n" + pipe(LIST, ("Parameter", "Value", "Reason", "Also tried"), (16, 20, 34, 30), "llll")
    f = f"{R}/parameters.csv"
    if not os.path.exists(f):
        return a + "\n\n(Table ⟦T_sweep⟧ follows when the sweep has finished.)"
    P = pd.read_csv(f); V = {}; order = list(dict.fromkeys(P.setting))
    base = P[P.setting == "as registered"].set_index("name").verdict; rows = []
    for s in order:
        q = P[P.setting == s].set_index("name"); t = s.replace("calipers", "limits for twins"); r = [t[0].upper() + t[1:] if not t.startswith("ln") else t]
        for c in TESTS + PAIRS:
            r.append("–" if c not in q.index or pd.isna(q.gap[c]) else num(q.gap[c], 1) + ("*" if str(q.verdict[c]) != str(base[c]) else ""))
        rows.append(r + [f"{int(q.countries[TESTS[0]])}", f"{int(q.new_stations.iloc[0]):,}"])
    return a + "\n\n**Table ⟦T_sweep⟧.** Exploratory. One change at a time, with the registered value in brackets where a setting is named. Gaps in percent; a star marks a verdict that differs from the registered analysis. The last three gaps are new against remote twins, new against hidden twins, and remote against hidden twins. A dash means not worked out. Stations are all new stations, also those in countries with too few of them to count.\n\n" + pipe(rows, ("Setting", "Leave one out", "Leave three out", "200 km blocks", "Distance matching", "Target weighting", "New, remote", "New, hidden", "Remote, hidden", "Countries", "Stations"), (50, 8, 8, 9, 11, 11, 9, 9, 10, 12, 10))


def countries():
    B = csv("main_by_country"); P = B.assign(gap=100 * np.expm1(B.gap)).pivot(index="country", columns="name", values="gap"); C = csv("countries_new", index_col=0); rows = []
    for c in C.index[C.tests]:
        rows.append((COUNTRY[c], C.waves[c], f"{C.new[c]:,}", f"{C.matched[c]:,}", *[num(P[t][c]) for t in TESTS], *[num(P[t][c]) if C.groups[c] else "–" for t in PAIRS]))
    return "**Table ⟦T_countries⟧.** Gaps by country in percent. Matched stations have twins of both kinds. A dash marks countries with too few of them.\n\n" + pipe(rows, ("Country", "Waves", "New", "Matched", "Leave one out", "Leave three out", "200 km blocks", "Distance matching", "Target weighting", "New, remote", "New, hidden", "Remote, hidden"), (20, 8, 9, 10, 8, 8, 9, 11, 11, 9, 9, 10))


def bycountry():
    """Leave one out in every country for the three uses, before and after the correction."""
    B = csv("exploratory_uses_by_country"); q = B[(B.setting == "leave 1 out") & (B.n >= 20) & (B.cells >= 5)].set_index(["country", "use"]); e = lambda v: 100 * np.expm1(v); C = csv("countries_new", index_col=0); USE = ("all", "remote", "area"); rows = []; assert len(q) == 37
    for c in C.index[C.tests]:
        rows.append((COUNTRY[c], *[x for u in USE for x in ((num(e(q.gap[c, u])), num(e(q["rule"][c, u])), num(e(q.gap[c, u] - q["rule"][c, u]))) if (c, u) in q.index else ("–",) * 3)]))
    size = lambda u, v: num(e(v.xs(u, level="use").abs().mean())); rows.append(("**Mean absolute gap**", *[x for u in USE for x in (size(u, q.gap), "", size(u, q.gap - q["rule"]))]))
    return "**Table ⟦T_bycountry⟧.** Exploratory. Leave-one-out by country for the three uses of Section 4.1, in percent: its gap, what the ratio foretold, and what is left once the promise is divided by the ratio. A dash marks countries with fewer than 20 of the most remote stations.\n\n" + pipe(rows, ("Country", "Opened later: gap", "Fore-told", "Left", "Most remote: gap", "Fore-told", "Left", "Whole area: gap", "Fore-told", "Left"), (22, 11, 7, 6, 11, 7, 6, 11, 7, 6))


def tests():
    """The two trials of Section 5.1, from the saved results of runs C and D."""
    D = pd.read_csv(f"{HERE}/../design/run_d/results/now/verdicts.csv").iloc[0]; C = pd.read_csv(f"{HERE}/../temperature/results/c_verdicts.csv").set_index("prediction"); A = pd.read_csv(f"{HERE}/../temperature/results/c_after_saved_promises.csv").set_index(["places", "way"]); O = pd.read_csv(f"{HERE}/../design/run_d/results/now/other_ways.csv").set_index(["places", "way"]); N = pd.read_csv(f"{HERE}/../design/run_d/results/now/stations.csv").set_index("places"); z = 1.6448536; e = lambda v: 100 * np.expm1(v); word = lambda v: ", " + v
    plain = lambda x, a, b, w: f"{num(x, 2)} ({num(a, 2)} to {num(b, 2)}){word(w)}"; level = lambda x, a, b, w="": f"{num(x)}% ({num(a)} to {num(b)}%)" + (word(w) if w else ""); d = lambda k: (D[k], D[k] - z * D[f"{k}_se"], D[k] + z * D[f"{k}_se"], D[f"{k}_verdict"]); c = lambda k: (C.value[k], C.low90[k], C.high90[k], C.verdict[k]); half = z * D.D2_se * abs(D.foretold_remote); g, G = C.loc["C2"], C.loc["C3"]; h, H = (g.high90 - g.low90) / 2 * abs(g.foretold), (G.high90 - G.low90) / 2; q, Q = A.loc["remote"], A.loc["all"]; way = "30 nearest, with the ratio (the combined way)"; there = lambda A, B, x: level(e(x), e(x - A), e(x + B))
    rows = [("Growth: power of the stated uncertainty (named: 1)", plain(*d("D1")), plain(*c("C1"))), ("Most remote places: share of the foretold gap (named: 1)", plain(*d("D2")), plain(*c("C2"))), ("Level: gap over all new stations that is left after the correction (named: 0%)", level(e(D.D3), e(D.D3 - z * D.D3_se), e(D.D3 + z * D.D3_se), D.D3_verdict), level(e(C.value.C3), e(C.low90.C3), e(C.high90.C3), C.verdict.C3)),
            ("Leave-one-out at the most remote places: foretold", f"{num(e(D.foretold_remote))}%", f"{num(e(g.foretold))}%"), ("– found", level(e(D.gap_remote), e(D.gap_remote - half), e(D.gap_remote + half)), level(e(g.gap), e(g.gap - h), e(g.gap + h))), ("– left after the correction", f"{num(e(D.gap_remote - D.foretold_remote))}%", f"{num(e(g.gap - g.foretold))}%"),
            ("– left in the combined way", f"{num(O.both_years['most remote', way])}%*", level(q.gap["combined way"], q.low90["combined way"], q.high90["combined way"])),
            ("Leave-one-out over all new stations: foretold", f"{num(e(D.foretold_all))}%", f"{num(e(G.foretold))}%"), ("– found", there(z * D.D3_se, z * D.D3_se, D.gap_all), there(H, H, G.gap)), ("– left in the combined way", f"{num(O.both_years['all new places', way])}%*", level(Q.gap["combined way"], Q.low90["combined way"], Q.high90["combined way"])),
            ("Values at new stations", f"{int(D.new):,}, from {N.stations['all']:,} stations", f"{int(C.stations.C1):,}, one a station"), ("– at the most remote ones", f"{int(D.remote):,}, from {N.stations['remote']:,} stations", f"{int(C.stations.C2):,}, one a station")]
    return "**Table ⟦T_tests⟧.** The first two trials side by side. Estimates with 90% intervals, and the verdicts. The bands around the named values were ±0.5, ±0.5 and ±15% for rain, and ±0.5, ±0.6 and ±10% for temperature. With the bands of the other trial, two predictions would hold in each. A star marks what the rules had not named.\n\n" + pipe(rows, ("", "Rain of 2024 and 2025", "Temperature, 1900 to 2023"), (54, 26, 30), "lll")


def five():
    """All five methods in both trials: what the ratio foretold, and what was found."""
    D = pd.read_csv(f"{HERE}/../design/run_d/results/now/five_methods.csv").set_index(["places", "method"]); C = pd.read_csv(f"{HERE}/../temperature/results/c_uses.csv").set_index(["use", "setting"]); names = {"leave 1 out": "Leave one out", "leave 3 out": "Leave three out", "200 km blocks": "200 km blocks", "distance matching": "Distance matching", "target weighting": "Target weighting"}; rows = []
    for t, label in names.items():
        a = [f"{num(D.found[u, t])} ({num(D.low90[u, t])}, {num(D.high90[u, t])})" for u in ("all", "remote")] + [f"{num(C.gap[u, t])} ({num(C.low90[u, t])}, {num(C.high90[u, t])})" for u in ("all", "remote", "area")]; b = [num(D.foretold[u, t]) for u in ("all", "remote")] + [num(100 * np.expm1(C.rule[u, t])) for u in ("all", "remote", "area")]; rows += [(label, *a), ("– foretold", *b)]
    return "**Table ⟦T_five⟧.** All five methods in both trials: the gap in percent with its 90% interval, and below it what the ratio foretold. For rain all waves are taken together, and only leave-one-out was named in the rules. For temperature the averages are over 9 countries, and over 7 for the most remote places, with the weights of Table ⟦T_uses⟧. They were announced without a verdict, and the ratios were saved before the opening.\n\n" + pipe(rows, ("Method", "Rain 2024 and 2025: all new stations", "Rain 2024 and 2025: most remote", "Temperature: where stations opened later", "Temperature: most remote", "Temperature: whole gauged area"), (25, 18, 18, 18, 18, 18), "l" + "r" * 5)


def environment():
    """Both environmental maps: every fold test, three uses, and what the ratio foretells."""
    U = pd.read_csv(f"{HERE}/../environment/results/uses.csv").set_index(["map", "use", "method"]); names = [("random", "Random folds"), ("weighting", "The same, weighted"), ("matching", "Matched folds"), ("blocks", "200 km squares"), ("environment", "Similar predictors"), ("free", "Free errors"), ("nearby", "Nearby errors")]; rows = []; ok = lambda m, u, t: (m, u, t) in U.index and np.isfinite(U.gap[m, u, t])
    for t, label in names:
        rows.append((label, *[f"{num(U.gap[m, u, t])} ({num(U.low[m, u, t])}, {num(U.high[m, u, t])})" if ok(m, u, t) else "–" for m in ("forest", "kriged") for u in ("all", "remote", "area")]))
        if t != "nearby":
            rows.append(("– foretold", *[num(U["rule"][m, u, t]) if ok(m, u, t) else "–" for m in ("forest", "kriged") for u in ("all", "remote", "area")]))
    return "**Table ⟦T_environment⟧.** Two maps made from environmental predictors: the gap in percent with its 99% interval, and below it what the ratio foretells from the forest's residuals. The averages are over 10 countries with 21,193 new stations, and over 8 for the most remote places. Folds were matched to the new places, not to the whole area. Free errors are the forest's out-of-bag errors, for the second map after kriging the residuals of the other stations.\n\n" + pipe(rows, ("Method", "Forest: opened later", "Forest: most remote", "Forest: whole area", "Kriged residuals: opened later", "Kriged residuals: most remote", "Kriged residuals: whole area"), (19, 17, 22, 20, 17, 22, 19), "l" + "r" * 6)


TABLES = dict(predictions=predictions, nine=nine, rivals=rivals, warm=warm, promises=promises, promisesmodel=lambda: promises("model"), promisessquares=lambda: promises("squares"), trials=trials, clustered=clustered, environment=environment, five=five, tests=tests, main=main, twins=twins, uses=uses, rules=rules, secondary=secondary, robust=robust, robusttwins=robusttwins, parameters=parameters, countries=countries, bycountry=bycountry)


# ---------------------------------------------------------------- LaTeX
PRE = r"""\documentclass[11pt]{article}
\usepackage[a4paper,margin=2.4cm]{geometry}
\usepackage[T1]{fontenc}\usepackage[utf8]{inputenc}\usepackage{lmodern}
\usepackage{amsmath,amssymb,textcomp}
\usepackage{booktabs,longtable,array,calc,graphicx,float}
\usepackage[font=small,labelfont=bf,labelsep=period,justification=raggedright,singlelinecheck=false]{caption}
\usepackage{xurl}\usepackage[colorlinks=true,urlcolor=blue,citecolor=blue,linkcolor=blue]{hyperref}
\usepackage{microtype}
\setkeys{Gin}{keepaspectratio}
\providecommand{\tightlist}{\setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}
\providecommand{\pandocbounded}[1]{#1}
\emergencystretch=3em\setlength{\parskip}{0.5em}\setlength{\parindent}{0pt}
\usepackage{newunicodechar}
\newunicodechar{°}{\ensuremath{^\circ}}\newunicodechar{×}{\ensuremath{\times}}
\newunicodechar{−}{\ensuremath{-}}\newunicodechar{≤}{\ensuremath{\le}}\newunicodechar{≥}{\ensuremath{\ge}}
\setcounter{secnumdepth}{0}
\renewcommand{\topfraction}{0.9}\renewcommand{\bottomfraction}{0.8}\renewcommand{\textfraction}{0.06}\renewcommand{\floatpagefraction}{0.86}
"""


def authors_year(ref):
    """First author's family name and year of a reference, and the ways the text may cite it."""
    y = re.search(r"\((\d{4})\)", ref).group(1); names = ref[:ref.index(f"({y})")]; fam = re.findall(r"([^,&]+?), (?:[A-ZÉ][.-]*[ -]?)+", names.replace("&", "")); fam = [f.strip(" ,.") for f in fam if len(f.strip(" ,.")) > 1]; first = fam[0]
    who = first if len(fam) == 1 else f"{first} and {fam[1]}" if len(fam) == 2 else f"{first} et al."; return first, y, who


def link(text, refs):
    keys, unused = {}, []
    for r in refs:
        first, y, who = authors_year(r); key = "ref-" + re.sub(r"[^a-z]", "", first.lower().replace("ó", "o").replace("à", "a")) + y; keys[r] = key; n = 0
        for a, b in ((f"{who}, {y}", f"[{who}, {y}](#{key})"), (f"{who} ({y})", f"[{who} ({y})](#{key})")):
            n += text.count(a); text = text.replace(a, b)
        if not n:
            unused.append((who, y))
    left = [m for m in re.findall(r"(?<!\[)\b[A-ZÀ-Þ][\w-]+(?: et al\.| and [A-ZÀ-Þ][\w-]+)?,? \(?(?:19|20)\d{2}\)?(?!\]| to )", text)]
    return text, keys, unused, left


def pandoc(text):
    t = subprocess.run(["pandoc", "-f", "markdown+pipe_tables+table_captions+tex_math_dollars-smart-auto_identifiers", "-t", "latex", "--wrap=preserve", "--columns=40", "--shift-heading-level-by=-1"], input=text, capture_output=True, text=True, check=True).stdout
    return t


def whole(tex):
    """pandoc's longtables as plain tables that never break across pages. Longtables and floats on one page can overlap."""
    t = re.compile(r"\\begin\{longtable\}\[\]\{@\{\}\n(.*?)@\{\}\}\n\\caption\{(.*?)\}\\tabularnewline\n(.*?)\\endfirsthead\n.*?\\endlastfoot\n(.*?)\\end\{longtable\}", re.S)
    out = t.sub(lambda m: "\\noindent\\begin{minipage}{\\textwidth}\\captionof{table}{" + m[2] + "}\\vspace{-0.3em}\\footnotesize\\setlength{\\tabcolsep}{3.5pt}\n\\begin{tabular}{@{}\n" + m[1] + "@{}}\n" + m[3] + m[4] + "\\bottomrule\n\\end{tabular}\\vspace{0.5em}\\end{minipage}\n", tex); assert "longtable" not in out; return out


def latex(draft):
    body, refs = draft.split("\n## References\n"); front, rest = body.split("\n## 1. Introduction\n", 1); title = re.match(r"# (.*)", front).group(1); byline = front.split("\n")[2]; abstract = front.split("\n## Abstract\n", 1)[1]; rest = "## 1. Introduction\n" + rest
    items = [l[2:].strip() for l in refs.strip().split("\n") if l.startswith("- ")]; rest, keys, unused, left = link(rest, items); print("references:", len(items), "| never cited:", unused, "| cited but not listed:", left)
    rest = re.sub(r"!\[[^\]]*\]\(([^)]+)\)\n\n\*\*Figure (\d+)\.\*\* (.*?)\n", lambda m: f"![{m.group(3)}]({m.group(1)}){{width={WIDTH[os.path.basename(m.group(1))]}}}\n", rest)
    rest = re.sub(r"\*\*Table \d+\.\*\* ([^\n]*)\n\n((?:\|[^\n]*\n?)+)", lambda m: f"{m.group(2).rstrip()}\n\n: {m.group(1)}\n\n", rest)
    refs = "\n\n".join(f"[]{{#{keys[r]}}}{r}" for r in items); t = whole(pandoc(rest)).replace("\\begin{figure}", "\\begin{figure}[htbp]")
    name, place, mail, state = re.match(r"([^,]+), (.*?) \(([^)]+)\)\. (.*)", byline).groups()
    bib = pandoc("## References\n\n") + "{\\small\\raggedright\\everypar{\\hangindent=1.2em\\hangafter=1}\n" + pandoc(refs) + "\\par}\n"
    t = PRE + f"\\hypersetup{{pdftitle={{{title}}},pdfauthor={{{name}}}}}\n\\title{{{title}}}\n\\author{{{name}\\\\{place}\\\\\\texttt{{{mail}}}}}\n\\date{{{state}}}\n\\begin{{document}}\n\\maketitle\n\\begin{{abstract}}\n" + pandoc(abstract) + "\\end{abstract}\n" + t + bib + "\\end{document}\n"
    open(f"{HERE}/paper.tex", "w").write(t)
    for _ in range(3):
        p = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "paper.tex"], cwd=HERE, capture_output=True, text=True, errors="replace")
        assert p.returncode == 0, p.stdout[-2500:]
    log = p.stdout; print("overfull boxes over 5 pt:", [m for m in re.findall(r"Overfull \\hbox \(([\d.]+)pt", log) if float(m) > 5], "| undefined:", len(re.findall("undefined", log)), "|", re.search(r"Output written on paper.pdf \((\d+) pages", log).group(0))
    try:                                                                    # a figure that runs off its page gives no warning in LaTeX
        import pdfplumber
        with pdfplumber.open(f"{HERE}/paper.pdf") as d:
            off = [(k + 1, round(i["bottom"])) for k, q in enumerate(d.pages) for i in q.images if i["bottom"] > q.height - 50 or i["top"] < 30 or i["x1"] > q.width - 30]; assert not off, f"figure off the page: {off}"; print("figures inside their pages:", sum(len(q.images) for q in d.pages))
    except ImportError:
        print("pdfplumber is missing: look at every figure by eye")
    for e in ("aux", "log", "out"):
        os.path.exists(f"{HERE}/paper.{e}") and os.remove(f"{HERE}/paper.{e}")


def figures_9_and_10():
    """From explore/figures.py: the second panel of one_number on its own, and single_maps, both with the words that the paper uses."""
    import importlib.util
    import matplotlib
    matplotlib.use("Agg"); spec = importlib.util.spec_from_file_location("explore_figures", f"{HERE}/../explore/figures.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); m.style()
    fig = m.one_number(); axes = fig.axes; fig.delaxes(axes[0]); a = axes[1]; a.set_position([0.3, 0.2, 0.42, 0.7]); [t.remove() for t in list(a.texts) if t.get_text() in "ab"]; a.set_title(""); a.set_xlabel("Stated uncertainty at new places,\nagainst hidden stations"); [t.set_text("in proportion") for t in a.texts if t.get_text() == "as the map states"]; fig.savefig(f"{HERE}/figure_9.png")
    read, X = m.pd.read_csv, corrected().off_for_one_map

    def one_form(path, *more, **words):
        S = read(path, *more, **words)
        if str(path).endswith("exploratory_rules_single_maps.csv"):
            k = S.rule == "ratio"; S.loc[k, "root_mean_square"] = 100 * np.log1p(X[S.use[k]].values / 100)
        return S
    m.pd.read_csv = one_form
    try:
        fig = m.single_maps()
    finally:
        m.pd.read_csv = read
    axes = fig.axes; words = {"Ratio of stated uncertainty": "Leave one out, corrected", "Ratio and the 30 nearest errors": "Combined way"}; labels = [t.get_text() for t in axes[0].get_yticklabels()]; assert set(words) <= set(labels), labels; axes[0].set_yticks(axes[0].get_yticks(), [words.get(t, t) for t in labels]); at = [100 * np.log(v) for v in (1, 1.2, 1.5)]; [x.set_xticks(at, ["1", "1.2", "1.5"]) for x in axes]; axes[1].set_xlabel("How far a promise for one map is off, as a factor (root mean square)"); fig.savefig(f"{HERE}/figure_10.png")


WIDTH = {"figure_9.png": "50%", "paper_9_foretold.png": "88%", "paper_10_promises_compared.png": "88%", "paper_8_clustered.png": "100%", "paper_0_idea.png": "100%", "paper_1_three_uses.png": "100%", "paper_2_by_country.png": "100%", "paper_3_three_groups.png": "96%", "paper_4_one_number.png": "96%", "figure_10.png": "100%", "paper_6_two_tests.png": "100%", "paper_7_environment.png": "100%", "paper_11_arabia.png": "92%"}

def sweep():
    """One paragraph on the 30 exploratory changes of single parameters."""
    if not os.path.exists(f"{R}/parameters.csv"):
        return "(The outcome of this sweep follows.)"
    P = pd.read_csv(f"{R}/parameters.csv"); base = P[P.setting == "as registered"].set_index("name"); Q = P[P.setting != "as registered"]; n = Q.setting.nunique(); t = Q[Q.name.isin(TESTS)]; moved = {k: [(r.setting, r.gap) for r in t[t.name == k].itertuples() if str(r.verdict) != str(base.verdict[k])] for k in TESTS}; print("sweep:", n, "settings; changed verdicts:", moved, "; twins:", [(r.setting, r.name_, round(r.gap, 1), r.verdict) for r in Q[Q.name.isin(PAIRS)].rename(columns={"name": "name_"}).itertuples() if str(r.verdict) != str(base.verdict[r.name_])]); print(t.groupby("name").gap.agg(["min", "max"]).round(1).to_string())
    return open(f"{HERE}/sweep.txt").read().strip() if os.path.exists(f"{HERE}/sweep.txt") else "(The outcome of this sweep follows.)"


def number(s):
    """Tables and figures are named by keys such as ⟦T_uses⟧. They get their numbers in the order in which their captions stand."""
    for kind, word in (("T", "Table"), ("F", "Figure")):
        order = re.findall(rf"^\*\*{word} ⟦{kind}_(\w+)⟧\.\*\*", s, re.M); assert len(order) == len(set(order)), order
        for i, k in enumerate(order, 1):
            s = s.replace(f"⟦{kind}_{k}⟧", str(i))
    left = re.findall(r"⟦\w+⟧", s); assert not left, f"no caption for {sorted(set(left))}"; return s


if __name__ == "__main__":
    s = open(f"{HERE}/source.md").read().replace("{{SWEEP}}", sweep()); s = number(re.sub(r"\{\{TABLE (\w+)\}\}", lambda m: TABLES[m.group(1)](), s)); open(f"{HERE}/draft.md", "w").write(s); words = len(re.findall(r"\w+", s.split("## Appendix A")[0])); print("draft.md:", words, "words before the appendices")
    if "--draft" not in sys.argv:
        figures_9_and_10(); latex(s)
