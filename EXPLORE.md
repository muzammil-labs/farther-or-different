# After the opening

This file refers to sections, tables and figures of a paper in preparation, which is not in the repository yet.

What was done after the true errors were opened on 23 December 2026 at 17:32 IST. All of it is exploratory: it was not planned, and it uses the data that the main result uses. The registered results are in RUN-B.md and do not change.

## 1. First look: one rule (evening of 23 December)

`explore/stations.py`, `explore/findings.py`

- Every test's gap follows one number: the uncertainty that the map states at the hidden stations, divided by that at the new places. Over 28 settings the correlation is 0.999.
- With the registered variograms the gap grows with the power 1.3 of this number. The power was measured on old stations.
- A first set of error bars and of promises for single places used that power. Section 3 below replaces them.

## 2. An independent review

A separate Claude instance read the repository, not our discussions. It rebuilt the study from the yearly totals with its own code and new random samples: the same 278 waves, 35,478 stations and five verdicts. It found no coding error. Its points, and what was done:

| Point | Answer |
| --- | --- |
| New stations open among old ones (16 km from the nearest, 34 km for random points of the gauged area), so "right" there says little about whole maps | Every method is now judged for three uses of the map. This became Section 4 of the paper |
| "Blocks overstate by 30%" describes the number 200: with 25 km blocks the gap is +2% | Blocks of 25 to 400 km are in Table 4 of the paper. The headline names the size |
| All tests share one real error, so the 28 settings on one line are one test of the level, not 28 | Said in the paper. Ten groups of new places, each with its own truth, now test the rule |
| Averages hide single maps | Figure 6 and Section 4.3 of the paper |
| "Only farther away" covers the 55% of new stations that have look-alikes | A promise from nearby old stations is right for the others too: −3.2% (98.3% interval −10.1 to 4.3%) |
| The registered variance leaves out differences between years | Correct. Intervals that count them are given beside the registered ones. No verdict changes |
| Figure 1 called two tests right, the table three | One wording: three tests were right within 10% |
| The seal rests on trust, as the archive is public | Said in the paper |
| A 5% margin | Leave-one-out would fail, distance matching and target weighting would pass |
| Prior work: Wang 2016, Daly 2017, Zidek 2014, Stock 2025 | Read and cited |

Its scores: overall 5 of 10, rigour 7, novelty 6, impact 5, clarity 6. It expected about 7 overall if every test were reported for the whole gauged area as well, which is now done. The scores were not asked for again.

## 3. Three uses of a map, and one ratio

`explore/targets.py`, `explore/three_uses.py`, `explore/variograms.py`, `explore/forest_uses.py`, `explore/figures.py`

Gap in percent, with 99% intervals that count differences between years:

| Test | Where stations opened later | The most remote of these | The whole gauged area |
| --- | --- | --- | --- |
| Leave one out | −4 (−10 to 2) | −29 (−43 to −11) | −13 (−24 to 0) |
| Leave three out | +9 (3 to 16) | −21 (−36 to −3) | −1 (−13 to 13) |
| 200 km blocks | +30 (13 to 48) | −4 (−21 to 16) | +19 (8 to 31) |
| Distance matching, aimed at the use | −1 (−7 to 6) | −7 (−23 to 13) | −5 (−14 to 6) |
| Target weighting, aimed at the use | −1 (−7 to 5) | −5 (−15 to 5) | −5 (−11 to 2) |

- **The ratio.** The gap equals the uncertainty that the map states at the hidden stations over that at the places of use: 48 cases, typical miss 2%, largest 6%.
- **The variogram behind it is chosen on old stations only:** the one that best foretells their errors with 1 to 20 hidden together. At new stations the real error then grows with the power 1.03 of the stated uncertainty (95% interval 0.82 to 1.24), and at equal uncertainty it is 1.6% above leave-one-out's promise (−1.8 to 5.2%). Four other ways of choosing on old stations give powers of 0.89 to 1.07.
- **With the variogram of the map itself** the power is 1.31 (0.70 to 1.93), and the 48 cases miss by 5% typically and 13% at most.
- **Country by country,** gap minus ratio averages to within 2% for the five registered tests where stations opened later and over the whole gauged area, with 90% intervals inside ±10%. At the most remote places the averages are within 4% and the intervals reach ±13%.
- **The random forest behaves in the same way:** random folds −3, −26 and −12%, 200 km folds +29, 0 and +20%, random folds with target weighting −1, −4 and −5%.
- **Error bars:** a 90% range from leave-one-out errors, scaled by stated uncertainty, holds for 88 to 89% of the places in all three uses. Without scaling it holds for 88, 80 and 86%.

### What was wrong at first

Our first version of this section said that the ratio needs variograms with long ranges (450 to 4,050 km), and that then "nothing is fitted". A second Claude instance audited the code and recomputed the results with its own. The numbers were right. Two statements were not:

1. **The long ranges were not the reason.** That family also had smaller nugget shares (0.02 to 0.3 instead of 0.1 to 0.6). The audit separated the two: with long ranges and the registered nuggets the power gets worse (1.43), with short ranges and the small nuggets it is 1.08. A large nugget share makes the stated uncertainty grow too slowly away from the stations.
2. **It was a choice made with the results in view.** The family was picked from four because its power came out at 1.

The choice on old stations, described above, replaced it. It uses no new station and does as well. `explore/variograms.py` has all versions side by side, and `results/exploratory_first_variograms.csv` keeps the first choice.

## 4. Every parameter

`explore/parameters.py` changes each fixed number of the design that no registered check varied, one at a time, on changed copies of `src/`: 30 changes in all. The results are in `results/parameters.csv` and in Tables 10 and 11 of the paper.

- **No verdict for the five tests changed.** Leave one out stayed between −4.2 and −2.6%, leave three out between 7.9 and 10.1%, 200 km blocks between 26.4 and 34.7%, distance matching between −0.5 and 1.0%, target weighting between −1.3 and 0.4%.
- **Two of the 14 changes run for the look-alikes mattered there.** With ten twins instead of three, new stations against hidden twins became unclear (−3.8%). With twins from within 250 km, remote twins had 4.3% less error than hidden twins.

## 5. Published ways to correct a test, on the same truths

`explore/other_rules.py`, `results/exploratory_rules*.csv`

A second search for prior work, on what was found after the opening, turned up close neighbours. They are now cited, and those that can be computed from the same errors were compared with the ratio.

| Claim | Closest work | What is left |
| --- | --- | --- |
| A test is right for one set of places only | [Rabinowicz and Rosset 2022](https://doi.org/10.1080/01621459.2020.1801451) give the condition; [Burt et al. 2025](https://proceedings.mlr.press/v258/burt25a.html) treat validation and use at different places | A measurement on places that were gauged later |
| The ratio of stated uncertainties corrects a test | [Cressie 1993](https://doi.org/10.1002/9781119115151) and [Bachoc 2013](https://doi.org/10.1016/j.csda.2013.03.016): leave-one-out errors over stated uncertainty give the scale of a variogram. Rabinowicz and Rosset correct with covariances. [de Bruin et al. 2022](https://doi.org/10.1016/j.ecoinf.2022.101665) model the error with the density of samples | The rule is not new. The check on places gauged later is what we found nowhere else |
| One promise per place | [Meyer and Pebesma 2021](https://doi.org/10.1111/2041-210X.13650), [Brenning 2023](https://doi.org/10.1080/13658816.2022.2131789) and [Etherington 2020](https://doi.org/10.7717/peerj-cs.282) read errors from a curve over distance or dissimilarity | The comparison on real new places |
| Scaled error bars | [Jaber et al. 2025](https://doi.org/10.1615/JMachLearnModelComput.2025054687) scale conformal intervals of Gaussian processes in the same way | The check |

- **Averages.** Error profiles over distance do as well as the ratio: −1, +6 and −2% for the three uses, against −1, −3 and −1%. The settings of the published ways were fixed before the comparison was run. Two other ways of drawing the profile stay within 7%.
- **After Rabinowicz and Rosset.** They add a difference of expected squared errors to the cross-validated one. For kriging, with the sill taken from the same errors, this is the ratio of mean kriging variances. It moves the gaps in root mean square error from −3, −27 and −12% to 0, +2 and +1%. Their derivation is for new points spread like the old ones.
- **Typical country,** whatever the sign: leave one out is off by 10, 39 and 14% for the three uses. The 30 nearest errors with the ratio are off by 5, 12 and 8%. Chance alone would give 6, 11 and 9%.
- **Single maps.** Leave one out misses by 16, 51 and 35% (root mean square), the combined way by 12, 28 and 19%. Even a promise that is right at every place would miss by about 9, 13 and 18%. The errors of the 1 or 8 nearest hidden stations, without the ratio, do as well for single maps. The ratio helps on average at the most remote places, where these nearest errors promise 9 and 15% too little. The maps come from ten networks (six at the most remote places). The gains of 4, 24 and 16 points have 95% intervals of −2 to 10, −15 to 62 and 5 to 26, so only the last is clearly above zero.
- **The tool** uses the combined way. Its ranges are multiples of the usual distance between stations, so that the size of a network does not matter. The first audit had shown that ranges in km fail on a map ten times smaller. The check that it prints now judges each fifth of the stations by a variogram that the others chose. On made-up maps it is right on average with 200 stations or more, and about 5% too hopeful with 40.

### Second round of the audit

The same auditor then checked the new version with its own code and random samples. The choice of the variogram is blind to new stations: it did not move when the new readings were scrambled. Its averages agreed with ours to within about 2 points, and its single maps to within 2. It found:

| Point | What was done |
| --- | --- |
| The first chance band for single maps (10, 14 and 17%) drew whole cells again, so it counted regional differences that a good promise can foresee | Replaced by the scatter of the errors around the combined promise: 9, 13 and 18% |
| Intervals from drawing 10 or 6 networks again are too narrow | Replaced by leaving out one network at a time. Two of the three gains no longer exclude zero |
| The plain mean of the 30 nearest errors was run but not shown | Now in Table 5. It repairs little more than a third, which is the case for the ratio |
| The power of 1 is an average. Single countries range from 0.3 to 1.9 | Said in Section 4.2. In Brazil it is clearly below 1 (0.5, standard error 0.2) |
| The tool judged its variogram on the errors that chose it | Now on other stations |

### A reader who argued for rejection

A third instance read only the paper, twice. Its strongest points, and what was done:

| Point | Answer |
| --- | --- |
| New stations open as far from the nearest gauge as old ones, so the registered result could be foreseen | Said in Section 3.1. What the check adds is that new places are not harder in another way, by more than about 7% |
| The truth of the whole gauged area is weighted, not observed | Said in the abstract, Section 4.1 and the limits |
| "No fitting" rests on a choice made afterwards | The choice on old stations replaced it |
| Signed averages let errors cancel | Misses in a typical country are now in Table 5, with chance beside them |
| Single maps have no noise floor, and the corrections do not help there | Figure 6. Where stations opened later, only errors from nearby help. Farther out all corrections do |
| On single maps the ratio does not beat the published nearest-station error | True, and now said in Section 4.3 |
| Rain maps from location alone are not what the dispute is about | Said in the limits |
| Missing neighbours | Brus 2011, McBratney 1981, Hofstra 2009 and McGrath 2024 are cited. The correction of Rabinowicz and Rosset was run |

What it still holds against the paper: one quantity, one kind of map, and everything beyond the registered result was thought of after the opening. Only new data can answer that.

### A new reader, after both tests

Another instance read the third draft with the two tests of section 6 in it, and nothing else. Its strongest points, and what was done on 24 December:

| Point | Answer |
| --- | --- |
| "Holds" sounds like "equal". In four of the six predictions the interval leaves out the named value, and the two tests have different bands | Said in Section 5 and Table 6. With the bands exchanged, each test would have two predictions that hold |
| Over all new places the ratio made the promise for the unread rain worse | True: from 3% too low to 7% too high. Now in the table and the text |
| The faster growth is read off all places, but only the last of ten groups lifts it | Checked and true. Without that tenth the power is 1.06 for rain and 0.95 for temperature |
| Many places of the tests had been in the main study | Counted: 924 of 2,390 stations for rain, 67% for temperature. The count also showed that the 3,359 "stations" of the rain test were values |
| New thermometers were harder to map only against remote look-alikes | Both comparisons are now given together |
| Temperature was tested for the whole gauged area, but the outcome was not told | Now told, with the expectation that turned out wrong ([RESULTS-C.md](design/run_c/RESULTS-C.md)) |
| Only leave one out was tested | The gaps of all five methods are now listed for both tests |
| Distances nearly decide the comparison of the methods beforehand | Said in Section 3.1. What the opening could show is that new places are like old ones, and the abstract now starts with that |

What it still holds against the paper: the maps use little more than location. No map made from environmental predictors was tested.

## 6. What would confirm it

Data that had no part in finding it, with the rules made public first.

- **Rain of 2024 and 2025** ([RESULTS-D.md](design/run_d/RESULTS-D.md)): done on 24 December 2026. All three predictions held, on 3,359 values from 2,390 new stations. At the most remote places the ratio foretold a gap of 39%, and 42% was found. Errors grew faster than it says, mostly at the least certain tenth of the places.
- **Yearly mean temperature** ([RESULTS-C.md](design/run_c/RESULTS-C.md)): done on 24 December 2026, at 12,969 new stations. The ratio is supported, but not settled. It foretold a gap of 22% at the most remote places, and 31% was found. New thermometers had 8% larger errors than equally remote old ones, but no more than old ones whose neighbours were hidden.
