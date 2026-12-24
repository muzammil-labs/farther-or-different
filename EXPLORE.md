# After the opening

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
| "Blocks overstate by 30%" describes the number 200: with 25 km blocks the gap is +2% | Blocks of 25 to 400 km are in Appendix D of the paper. The headline names the size |
| All tests share one real error, so the 28 settings on one line are one test of the level, not 28 | Said in the paper. Ten groups of new places, each with its own truth, now test the rule |
| Averages hide single maps | Appendix D of the paper |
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
| The plain mean of the 30 nearest errors was run but not shown | Now in Appendix D. It repairs little more than a third, which is the case for the ratio |
| The power of 1 is an average. Single countries range from 0.3 to 1.9 | Said in Appendix D. In Brazil it is clearly below 1 (0.5, standard error 0.2) |
| The tool judged its variogram on the errors that chose it | Now on other stations |

### A reader who argued for rejection

A third instance read only the paper, twice. Its strongest points, and what was done:

| Point | Answer |
| --- | --- |
| New stations open as far from the nearest gauge as old ones, so the registered result could be foreseen | Said in Section 3.1. What the check adds is that new places are not harder in another way, by more than about 7% |
| The truth of the whole gauged area is weighted, not observed | Said in Section 4.1 and the limits |
| "No fitting" rests on a choice made afterwards | The choice on old stations replaced it |
| Signed averages let errors cancel | Mean absolute gaps of the countries are now in Appendix D, with chance beside them |
| Single maps have no noise floor, and the corrections do not help there | Shown in Appendix D. Where stations opened later, only errors from nearby help. Farther out all corrections do |
| On single maps the ratio does not beat the published nearest-station error | True, and now said in Appendix D |
| Rain maps from location alone are not what the dispute is about | Said in the limits |
| Missing neighbours | Brus 2011, McBratney 1981, Hofstra 2009 and McGrath 2024 are cited. The correction of Rabinowicz and Rosset was run |

What it still holds against the paper: one quantity, one kind of map, and everything beyond the registered result was thought of after the opening. Only new data can answer that.

### A new reader, after both tests

Another instance read the third draft with the two tests of section 6 in it, and nothing else. Its strongest points, and what was done on 24 December:

| Point | Answer |
| --- | --- |
| "Holds" sounds like "equal". In four of the six predictions the interval leaves out the named value, and the two tests have different bands | Said in Section 5 and Appendix F. With the bands exchanged, each test would have two predictions that hold |
| Over all new places the ratio made the promise for the unread rain worse | True: from 3% too low to 7% too high. Now in the table and the text |
| The faster growth is read off all places, but only the last of ten groups lifts it | Checked and true. Without that tenth the power is 1.06 for rain and 0.95 for temperature |
| Many places of the tests had been in the main study | Counted: 924 of 2,390 stations for rain, 67% for temperature. The count also showed that the 3,359 "stations" of the rain test were values |
| New thermometers were harder to map only against remote look-alikes | Both comparisons are now given together |
| Temperature was tested for the whole gauged area, but the outcome was not told | Now told, with the expectation that turned out wrong ([RESULTS-C.md](design/run_c/RESULTS-C.md)) |
| Only leave one out was tested | The gaps of all five methods are now listed for both tests |
| Distances nearly decide the comparison of the methods beforehand | Said in Section 3.1. What the opening could show is that new places are like old ones |

What it still holds against the paper: the maps use little more than location. No map made from environmental predictors was tested.

## 6. What would confirm it

Data that had no part in finding it, with the rules made public first.

- **Rain of 2024 and 2025** ([RESULTS-D.md](design/run_d/RESULTS-D.md)): done on 24 December 2026. All three predictions held, on 3,359 values from 2,390 new stations. At the most remote places the ratio foretold a gap of 39%, and 42% was found. Errors grew faster than it says, mostly at the least certain tenth of the places.
- **Yearly mean temperature** ([RESULTS-C.md](design/run_c/RESULTS-C.md)): done on 24 December 2026, at 12,969 new stations. The ratio is supported, but not settled. It foretold a gap of 22% at the most remote places, and 31% was found. New thermometers had 8% larger errors than equally remote old ones, but no more than old ones whose neighbours were hidden.

## 7. A rule that decides more than any other (24 December, afternoon)

`explore/growing.py` → `results/growing_networks.csv`, `results/growing_networks_averages.csv`

A strict reader of the sixth draft pointed out that the text did not name one registered rule: a wave counts only with no more new stations than old ones. It left out three waves with 4,473 new stations, all of volunteer networks that grew fast: the United States with cut-off years 2004 (474 old stations, 1,929 new) and 2007 (2,087 and 2,430), and Canada with 2013 (67 and 114). There the median new station opened 36 to 104 km from the nearest old one, while the old ones lay 9 to 36 km apart.

We ran the same code on them. Gaps in percent, and in brackets what the ratio foretells (section 8):

| Test | United States 2004 | United States 2007 | Canada 2013 |
| --- | --- | --- | --- |
| Leave one out | −40 (−47) | −42 (−35) | −55 (−31) |
| Leave three out | −29 (−37) | −29 (−24) | −34 (−7) |
| 200 km blocks | −3 (−13) | −10 (0) | −31 (−8) |
| Distance matching | −3 (−8) | −22 (−11) | −23 (−3) |
| Target weighting | −10 (−4) | −18 (−6) | −45 (1) |

With these waves the average of leave one out becomes −5% (99% interval −13 to 4%), and its verdict unclear. The other four verdicts and those of the look-alikes stay. Corrected by the ratio, leave one out would have been 14% too high, 10% too low and 35% too low in the three waves. So the registered result for leave one out holds for networks that grow among their own stations. The rule was fixed for another reason, before any rain was opened, and the registered result does not change.

## 8. The ratio of any test

`clustered/foretell.py`, `clustered/agree.py`, `clustered/one_map.py`, `explore/foretold.py` → `clustered/results/foretold.csv`, `agree.csv`, `agree_range.csv`, `one_map.csv`, `results/foretold_pairs.csv`, `figures/paper_9_foretold.png`

The ratio of sections 3 to 6 was made for leave one out. It works for any test that averages errors, weighted or not: put the uncertainty that the map states through the test in place of the errors, and divide the outcome by the mean stated uncertainty at the places of use. It foretells how far the test is off, and dividing the promise by it corrects the test.

![What the ratio foretells against the gap found, in four checks](figures/paper_9_foretold.png)

| Check | Pairs of a test and a use | Typical difference (root mean square) | Largest |
| --- | --- | --- | --- |
| Rain, 16 ways of hiding stations and three uses | 48 | 2 points | 7 |
| Rain of 2024 and 2025, five tests and two uses | 10 | 6 | 9 |
| Temperature, 16 ways and three uses | 48 | 6 | 16 |
| Maps from 100 stations, nine tests and five samples | 45 | 3 | 7 |
| Maps from environmental data with kriged residuals | 17 | 7 | 15 |

- On the maps from 100 stations every one of the nine tests came nearer to the truth once corrected: within 8% on average, against up to 44% as they are, and closer for one map. That the corrected tests agree with each other is no proof of anything. The variogram behind the ratio is chosen so that errors are proportional to it.
- It helps to aim a test at the places of use first. Target weighting from nine ways of hiding, corrected, was within 2% for all five samples ([RESULTS-F.md](clustered/RESULTS-F.md)). That was seen in the results, so it needed a trial of its own ([rules](clustered/PREREGISTRATION-G.md)). On temperature it was off by −4, −3, −1, −8 and −9%, and corrected leave one out by −1, 0, 2, −11 and −13% ([results](clustered/RESULTS-G.md)).
- In single countries the correction is less sure (`results/exploratory_uses_by_country.csv`). For the three uses of section 3 it brought leave one out nearer to the truth in 8 of 13, 9 of 11 and 6 of 13 countries. The mean absolute gap of the countries went from 10 to 8%, from 39 to 16% and from 14 to 9%. In Brazil it made things worse in all three.
- All of this was thought of after the outcomes were known. The rules had named leave one out only.

## 9. Closest rivals: does it take a second variogram, or hidden stations at all?

`clustered/rivals.py`, `explore/model_error.py`, `explore/promises_compared.py` → `clustered/results/rivals.csv`, `results/model_error_*.csv`, `results/promises_compared.csv`, `figures/paper_10_promises_compared.png`

A reader of the seventh draft named work that comes close to the ratio, and asked for a comparison. We made it on the same maps and at the same new stations, with everything fixed before the first run.

- **The second variogram is not special.** A variogram fitted to the values of the stations by restricted maximum likelihood (REML), the textbook way, gives nearly the same ratio. Real errors at new stations grew with the power 1.0 of its uncertainty (95% interval 0.7 to 1.3). Only the variogram that makes the best map is wrong for this use, as its nugget share is at least 0.1.
- **The model's own error** is the mean kriging standard deviation at the places of use, times the scale of the REML variogram. No station is hidden for it. For root mean square errors at the new stations of the main study it was 1, 3 and 2% too high for the three uses of section 3. For mean absolute errors it was 11 to 13% too high, because rain errors have longer tails than a normal distribution. For temperature it was 5 to 14% too low for root mean square errors.
- **Pronzato and Rendas (2024)** weight the squared leave-one-out errors so that they give the best linear estimate of the squared error at the places of use, if the model is right. On maps from 100 stations this did as well as the ratio.

**Six promises compared.** A promise needs a level (how large errors are at all), a shape (how they grow away from the stations) and a target (where the map is used). `explore/promises_compared.py` puts six promises side by side in all 18 settings: three uses for the rain of the main study and for temperature, two for the rain of 2024 and 2025, and five samples of 100 stations each for rain and for temperature. The last five were added after the [fourth trial](clustered/RESULTS-G.md). A strict reader of the ninth draft asked for the two tests that aim at the places of use.

![Six promises for a kriged map in 18 settings](figures/paper_10_promises_compared.png)

| Promise | How it stands to the three parts | Lowest and highest average gap | Typical factor | The same without the half-empty networks |
| --- | --- | --- | --- | --- |
| Leave one out as it is | No target | −56 to −3% | 1.38 | 1.26 |
| Distance matching | Aimed at the target by hiding | −30 to 6% | 1.12 | 1.07 |
| Target weighting | Aimed at the target by weights | −51 to 2% | 1.22 | 1.06 |
| The model's own error, REML | Level from the model | −16 to 19% | 1.09 | 1.08 |
| Leave one out, corrected with the variogram of the map | Wrong shape | −32 to 6% | 1.14 | 1.08 |
| Leave one out, divided by its ratio | All three | −13 to 7% | 1.06 | 1.05 |

These are average gaps for mean absolute errors. The typical factor is the root mean square of their logarithms. Judged on root mean square errors, the four promises that do not aim were typically off by 1.39, 1.09, 1.10 (13 settings only) and 1.05 (`results/promises_compared_summary.csv`). So aiming a test does nearly as well as correcting it, except where hardly any hidden station is as remote as the places of use.

The settings share stations and maps, and the ratio was found on the first of them. They do not count the three waves of section 7. With all stations taken together instead of averages over countries, the corrected test was 7 to 12% too low for temperature.

**Earlier work.** Pronzato and Rendas (2024, doi 10.1137/23M1615917) come closest. They derive how far leave one out is off, for squared errors, if the model is right: by the difference between the mean kriging variances at the hidden stations and at the places of use. They also mention two estimates, without giving numbers, that are the squared form of the correction here for leave one out, and the model's own error. Delrieu et al. (2014, doi 10.1016/j.advwatres.2014.06.005) set the level of the kriging error of rain maps by cross-validation. Salazar et al. (2022, doi 10.1016/j.petrol.2021.109885) choose test wells whose kriging variances are spread like those of the planned use, and judge other splits by that.

The pre-registration says that nobody had checked these tests at places measured later. That was too strong. Aelion et al. (2009, doi 10.1021/es803322w) checked a kriged map of metals in soil, and leave one out, with 15 samples taken a year later between the points of their grid. Tziachris et al. (2023, doi 10.3390/w15122278) tried models of groundwater, chosen by random or by block folds, on wells of another year and of another region. Lark (2000, doi 10.1046/j.1365-2389.2000.00280.x), Schmidt et al. (2014, doi 10.1016/j.geoderma.2014.05.013) and Knibbs et al. (2016, doi 10.1021/acs.est.6b03428) checked maps of soil and air with separate samples. We know of no study that asks which of several ways of hiding stations promises the error found where stations opened later. What is added here is that check, at many places, and one ratio for any way of hiding stations, weighting them and averaging errors.

## 10. An example from places alone: Saudi Arabia and Oman

`explore/arabia.py` → `results/arabia.csv`, `arabia_networks.csv`, `arabia_most_frequent.csv`, `figures/paper_11_arabia.png`

The ratio needs places only. So it can be worked out where nothing can be checked: for the 26 public gauges of Saudi Arabia and the 27 of Oman that have reported rain in 2023 or later. No rain value is read. The variogram cannot be chosen without rain, so all those of the 278 waves are tried.

![By what factor the promise of leave one out would have to be multiplied](figures/paper_11_arabia.png)

- For Saudi Arabia as a whole leave one out would be about right, with a factor of 0.97 to 1.03. At the tenth of the country farthest from any gauge the error would be 1.9 times the promise, and 1.0 to 2.1 times under the other variograms.
- For Oman, whose gauges lie closer together than its places lie to them, the factor is 1.16 (1.01 to 1.24).

These are forecasts, not results. Too few stations have opened there later to check them.

## 11. A fault in a drawing

The strict reader of the ninth draft saw that `figures/figure_3_three_groups.png` marks one station both as hidden and as one of the eight that predict the twin. Only the drawing was wrong. `src/figures.py` rebuilt the list of old stations from the parts of a wave that are saved, and there that list lacks 279 of 6,304. So one hidden station was not drawn, and the nearest open one was marked in its place. `explore/three_groups.py` draws it from the station files: `figures/paper_3_three_groups.png`. The study itself used the full list. `checks/hidden_twins.py` looked at all 50,858 hidden twins, and none was predicted with a station that should be hidden.

## 12. The last reader before the preprint (24 December, evening)

`explore/one_variogram.py`, `explore/closest_rivals.py`, `explore/without_look_alikes.py`, `checks/by_yourself.py`

A tenth strict reader, again a separate Claude instance, built the maps again from the benchmark and got the paper's numbers. Its main points, and what was done:

| Point | Answer |
| --- | --- |
| The correction needs a second variogram, chosen for this purpose | It needs a variogram that fits errors near and far, but not two of them. With this variogram for the map as well, the real errors change by −0.9 to 0.0% for the three uses of rain and by −3.1 to −0.2% for maps from 100 stations, and the corrected promise is as good (`results/one_variogram_*.csv`) |
| The best rivals are missing from the comparison of promises | Target weighting with buffers, the form that Brenning and Suesse (2026) propose, and the error profile are now worked out in all 18 settings (`results/closest_rivals_*.csv`) |
| Aiming first and correcting then is not shown to help | It helps only where the ratio is far from 1. With buffers, target weighting is typically off by 1.10, and by 1.05 without the two half-empty networks. Corrected it is off by 1.04 in both cases. Its ratio lay between 0.92 and 1.06 in the 16 settings where it was at most 9% off, and was 0.84 and 0.78 in the two where it was 16 and 28% too low |
| “13 to 39% larger errors” of new stations without look-alikes mixes countries and distances | Compared within the same map and the same class of distance they are 16% larger (95% interval 7 to 25%), averaged over 12 countries (`results/exploratory_without_twins.csv`) |
| `results/without_twins_by_country.csv` compared sums of errors, not means | Right. This was a fault in `src/secondary.py`. Code and table are corrected. No text had quoted the table |
| Panel (a) of the figure on three uses said “registered” and showed the averages that count differences between years (−3.8, −0.6 and −1.1% instead of −3.4, 0.1 and −0.3%) | Corrected. The verdicts are the same |
| Others cannot repeat the trials, because NOAA's files change every day | The yearly values behind the study and all four trials are in [`values/`](values/README.md) |
| Commit times come from the author's computer | GitHub logs each push with its own clock, on the Activity page of the repository. A copy is in `checks/github_pushes.csv` |
