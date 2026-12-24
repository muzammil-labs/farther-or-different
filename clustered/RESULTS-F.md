# The third trial: what came out

**24 December 2026.** The [rules](PREREGISTRATION-F.md), which call it a test, and all code became public at 12:05 India time. The 14 yearly files were read between 12:05 and 12:09. The trial ran once, from 12:09 to 12:13. Nothing was changed in between or since.

- **First part,** small and clustered samples in 14 unread years: 2,064 maps in 14 countries, of which 12 count.
- **Second part,** maps from the 100 oldest stations of each network, tried in no year before: 649 maps in 18 countries, from 56 years.

## In short

All 14 verdicts of the six predictions hold. The ratio was 2 to 5% too low on average, for every kind of sample. Leave one out was 11 to 44% too low, and 15% for the oldest stations.

| | Prediction | Outcome | Found, with 90% intervals |
| --- | --- | --- | --- |
| F1 | Random, moderate and strong samples: the ratio is right within 10% | holds, six of six | −4% (−6 to −1), −4% (−5 to −2), −2% (−5 to 1). Without the United States −3% each |
| F2 | Half: within a factor of 1.2 | holds, two of two | −5% (−12 to 2). Without the United States −4% (−11 to 4) |
| F3 | Smallest largest gap of all ways | holds | A factor of 1.05. Next: profile over distance, 1.12 |
| F4 | With the variogram of the map, too hopeful for strong and half | holds, two of two | −12% (−17 to −7), −23% (−29 to −15) |
| F5 | Oldest: within a factor of 1.2 | holds, two of two | −5% (−10 to 1). Without the United States −4% (−10 to 2) |
| F6 | Oldest: leave one out too hopeful, and further off than the ratio | holds | −15% (−23 to −7) against −5% |

## Every way

Gap in percent with its 90% interval, averaged over 12 countries for the first four samples and 18 for the oldest stations. No mark: right within 10%. Star: too hopeful. Question mark: unclear.

| Way | Random | Moderate | Strong | Half | Oldest |
| --- | --- | --- | --- | --- | --- |
| Leave one out | −11 (−14 to −7) * | −13 (−17 to −9) * | −34 (−40 to −28) * | −44 (−49 to −37) * | −15 (−23 to −7) * |
| Ten random folds | −9 (−13 to −5) * | −12 (−16 to −8) * | −33 (−39 to −27) * | −43 (−48 to −37) * | −14 (−21 to −6) * |
| 200 km blocks | 2 (−2 to 6) | 1 (−4 to 6) | −15 (−21 to −7) * | −32 (−39 to −25) * | 0 (−9 to 11) ? |
| Distance matching | −4 (−7 to 0) | −4 (−6 to −1) | −5 (−7 to −2) | −19 (−24 to −13) * | −5 (−10 to 1) ? |
| Matched folds | −5 (−9 to −2) | −6 (−9 to −2) | −6 (−8 to −4) | −23 (−28 to −17) * | −7 (−13 to −1) ? |
| Target weighting | −3 (−5 to −1) | −4 (−6 to −2) | −8 (−13 to −4) * | −34 (−38 to −29) * | −6 (−10 to −1) ? |
| Target weighting, nine ways of hiding | 1 (−3 to 4) | 1 (−2 to 3) | 0 (−4 to 3) | −16 (−21 to −10) * | 0 (−5 to 6) |
| Weighting by sampling intensity | 2 (0 to 5) | 1 (−2 to 3) | −20 (−25 to −14) * | −40 (−44 to −35) * | −2 (−8 to 3) |
| Model with uneven variance | 10 (4 to 17) ? | 8 (1 to 15) ? | −13 (−20 to −6) * | −30 (−35 to −26) * | 5 (−2 to 12) ? |
| Profile over distance | −11 (−15 to −6) * | −9 (−13 to −5) * | −8 (−10 to −5) * | −2 (−9 to 5) | −9 (−16 to −2) ? |
| **Ratio** | −4 (−6 to −1) | −4 (−5 to −2) | −2 (−5 to 1) | −5 (−12 to 2) ? | −5 (−10 to 1) ? |
| Ratio, variogram of the map | −6 (−9 to −3) | −6 (−8 to −3) | −12 (−17 to −7) * | −23 (−29 to −15) * | −7 (−13 to −1) ? |
| Ratio, aimed | −3 (−6 to 1) | −2 (−5 to 1) | −2 (−5 to 2) | −9 (−16 to −1) ? | −4 (−10 to 1) ? |
| Combined | −6 (−9 to −3) | −6 (−7 to −4) | −4 (−7 to −1) | −10 (−18 to −1) ? | −6 (−10 to −3) ? |

How far off, whatever the sign, in a typical country / for one map (root mean square), in percent:

| Way | Random | Moderate | Strong | Half | Oldest |
| --- | --- | --- | --- | --- | --- |
| Leave one out | 13 / 22 | 15 / 26 | 53 / 71 | 75 / 110 | 20 / 51 |
| Target weighting, nine ways of hiding | 5 / 17 | 4 / 18 | 6 / 25 | 20 / 53 | 9 / 25 |
| Profile over distance | 14 / 25 | 11 / 24 | 9 / 26 | 11 / 46 | 19 / 34 |
| **Ratio** | 6 / 16 | 4 / 16 | 6 / 23 | 12 / 52 | 11 / 27 |

## What the predictions do not say

- **The oldest stations are no triumph of the ratio.** By the 10% limit of the main study it is unclear there. Target weighting from nine ways of hiding (0%) and weighting by sampling intensity (−2%) came closer and are right within 10%.
- **Single countries differ** (`results/oldest_by_country.csv`). For the oldest stations the ratio was off by 11% in a typical country, leave one out by 20%. The two worst were Australia (ratio 32% too low, leave one out 57%) and South Africa (ratio 31% too high, leave one out 5% too low). In 14 of 18 countries the ratio was nearer than leave one out.
- **Single maps differ more.** The promise was off by 16 to 52% with the ratio (root mean square).
- **The second part used years that were open.** Of the 56 years of the oldest stations, 42 had been read for the main study, though never for such maps. In the 14 unread years alone (162 maps, 14 countries) leave one out was 19% too low (90% interval −27 to −9) and the ratio 6% (−12 to 0).
- **“Half of the network” is not half of the area.** When 100 stations come from one half of the network, the other half covers 25 to 89% of the gauged area, and 55% on average.
- **The oldest sample is partly chance.** Where many stations opened in the same year, a draw decides. That holds for 22% of the stations of the maps, and for nearly all in India and Japan, where the records of most stations start in the same year. On average 85% of the stations that check a map opened in a later year than the last of its 100.
- **No way was best everywhere.** Target weighting from nine ways of hiding was within 1% for four of the five samples, but 16% too hopeful with half of the network empty. There only the profile over distance (−2%) and the ratio (−5%) stayed close.

## Looked at afterwards: the ratio of every test, and the closest rivals

The rules named the ratio for leave one out only. The same can be done for any test that averages errors: put the stated uncertainty through it in place of the errors, and divide the outcome by the mean stated uncertainty at the places of use (`foretell.py`, `agree.py`). Nothing was changed or tuned for this, but it was thought of after the outcome was known. All promises were worked out again on the way and agree with the trial.

What each ratio foretells, and in brackets what was found, in percent:

| Way | Random | Moderate | Strong | Half | Oldest |
| --- | --- | --- | --- | --- | --- |
| Leave one out | −7 (−11) | −10 (−13) | −33 (−34) | −39 (−44) | −12 (−15) |
| Ten random folds | −6 (−9) | −9 (−12) | −32 (−33) | −39 (−43) | −10 (−14) |
| 200 km blocks | 6 (2) | 3 (1) | −12 (−15) | −28 (−32) | 2 (0) |
| Distance matching | −1 (−4) | −2 (−4) | −3 (−5) | −13 (−19) | −3 (−5) |
| Matched folds | −2 (−5) | −3 (−6) | −3 (−6) | −18 (−23) | −4 (−7) |
| Target weighting | −1 (−3) | −1 (−4) | −5 (−8) | −33 (−34) | −4 (−6) |
| Target weighting, nine ways of hiding | 2 (1) | 2 (1) | 0 (0) | −15 (−16) | 1 (0) |
| Weighting by sampling intensity | 4 (2) | 1 (1) | −20 (−20) | −36 (−40) | 0 (−2) |
| Profile over distance | −4 (−11) | −4 (−9) | −4 (−8) | −9 (−2) | −4 (−9) |

- Over the 45 pairs the typical difference (root mean square) is 3 points and the largest 7.
- Divided by its ratio, each test is within 8% on average for every sample, and taken over the five samples each is nearer to the truth for one map (`one_map.py`).
- **Target weighting from nine ways of hiding,** corrected, was off by −2, −1, 0, 0 and −1%: aim first, then correct.
- **Letting the ratio choose the test** is no substitute. The promise of the test whose ratio is nearest to 1, as it is, was off by −3, −2, −2, −3 and −2%. But with half of the network empty that rests on the error profile, and without it the choice gives −15%.

`rivals.py` compares the correction with its closest rivals on the same maps. The gaps, in percent:

| Promise | Random | Moderate | Strong | Half | Oldest |
| --- | --- | --- | --- | --- | --- |
| **Mean absolute error** |  |  |  |  |  |
| Leave one out | −11 | −13 | −34 | −44 | −15 |
| – divided by its ratio, second variogram | −3 | −3 | −2 | −5 | −4 |
| – divided by its ratio, REML | −3 | −3 | −1 | −6 | −3 |
| – divided by its ratio, variogram of the map | −5 | −5 | −11 | −22 | −7 |
| The model's own error, REML | 5 | 6 | 9 | 1 | 5 |
| **Root mean square error** |  |  |  |  |  |
| Leave one out | −12 | −14 | −33 | −44 | −15 |
| – divided by its ratio, second variogram | −4 | −3 | −1 | 1 | −3 |
| Pronzato and Rendas (2024), second variogram | −5 | −4 | −2 | −1 | −4 |
| The model's own error, REML | −5 | −4 | 0 | −1 | −2 |

So with 100 stations it makes little difference whether the scale comes from hidden stations or from the model, and whether the variogram is chosen by hiding stations or by restricted maximum likelihood. The variogram that makes the best map is the one that fails. At real new stations the model's own error was less reliable ([EXPLORE.md](../EXPLORE.md), section 9).

## A recount

`checks/recount_clustered.py` shares no code with the trial. For 60 maps from the oldest stations it built the sample, the map, the promise of leave one out and the real error again. The number of stations agrees in all 60. In the 7 maps where no draw was needed, leave one out agrees to 0.1% and the real error to 3%, which is the noise of its 1,500 random places. In the other 53 the recount drew other stations of the same opening year, so they cannot agree. Plain means over countries, without the weights of the trial, give the same picture for both parts.

All numbers are in `results/`: `unread_maps.csv`, `unread_gaps.csv`, `oldest_maps.csv`, `oldest_gaps.csv`, `oldest_by_country.csv`, `unread_verdicts.csv`, and the sizes, dates and checksums of the files in `unread_sources.csv`.

![Promised error against the real error for maps from 100 stations](../figures/paper_8_clustered.png)

The picture was drawn after the trial. In its last three rows, corrected means that the promise is divided by the ratio of the test. The form that the rules name is in the first table above. It differs by about 1 point. The rules did not name the last two rows, target weighting from nine ways of hiding, corrected, and the model's own error.
