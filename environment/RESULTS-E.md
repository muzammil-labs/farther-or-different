# Maps made from environmental predictors: what was found

**24 December 2026.** The maps and their fold tests ran from 06:14 to 07:17 India time. [PLAN-E.md](PLAN-E.md), with all rules and expectations, was written at 06:19 and completed at 06:34. The first look at an error was at 07:17. The plan was not public then, so this order rests on our word. The rain at the new stations was known since 23 December.

143 waves since 1956, 21,193 new stations in ten countries (eight for the most remote places). Gaps are promised error against real error in percent, averaged over countries, with 99% intervals.

## In short

- **Where stations opened later, random folds were right** for both maps: −3%, and within 10% in each of the ten countries. Folds of 200 km squares were 22 and 24% too gloomy, folds of similar predictors 45 and 48%.
- **At the most remote places random folds were 31 and 30% too hopeful.** Squares (−14 and −12%) and matched folds (−17 and −16%) were still too hopeful there, though the second map leaves this unclear. Weighted random folds were −5 and −4% off.
- **Of the 20 expectations, 16 came true, 4 stayed unclear, none was wrong.**
- **Both maps are serious ones.** At new stations the forest had the same error as plain kriging (0%, −5 to 5%), and with kriged residuals 6% less (2 to 9%).

## The expectations

| | Expectation | Forest | Forest and kriging |
| --- | --- | --- | --- |
| E1 | Random folds right where stations opened later | yes, −3% (−6 to 1) | yes, −3% (−8 to 1) |
| E2 | 200 km squares too gloomy there | yes, 22% (15 to 28) | yes, 24% (15 to 34) |
| E2 | Similar predictors too gloomy there | yes, 45% (26 to 67) | yes, 48% (27 to 72) |
| E3 | Matching right there | yes, −3% (−6 to 1) | yes, −3% (−8 to 3) |
| E3 | Weighting right there | yes, −3% (−6 to 1) | yes, −2% (−7 to 2) |
| E4 | Random folds too hopeful at the most remote places | yes, −31% (−43 to −16) | yes, −30% (−44 to −13) |
| E5 | The ratio foretells the gap of random folds where stations opened later | | yes, 0% foretold, −3% found |
| E5 | The same over the whole gauged area | | unclear, −10% foretold, −13% found |
| E6 | Smaller real error than plain kriging at the most remote places | unclear, −1% (−17 to 19) | unclear, −6% (−19 to 9) |
| E7 | Errors of nearby stations right where stations opened later | yes, −3% (−7 to 0) | yes, −2% (−7 to 4) |
| E7 | The same over the whole gauged area | unclear, −6% (−13 to 1) | yes, 0% (−8 to 7) |

## What the plan did not name

- **The ratio falls short at the most remote places,** as in the two tests on other data: 21% foretold and 30% found for random folds of the second map. Errors of nearby stations, scaled with the ratio, were 5% too low there (−17 to 8%).
- **Stations that are remote by nature stand in better than stations made remote by hiding.** That is what weighting uses, and squares and matched folds do not.
- **How unlike are hidden and new stations in their predictors?** (`unlike.py`, no rain is read.) Mean distance to the nearest station that the map may use, hidden stations against places of use, with 99% intervals: random folds 0.93 (0.83 to 1.05), 200 km squares 1.45 (1.26 to 1.66), similar predictors 2.15 (1.81 to 2.54). Against the most remote places: random folds 0.62 (0.50 to 0.78), matched folds 0.92 (0.71 to 1.19), squares 0.98 (0.77 to 1.25), similar predictors 1.51 (1.15 to 1.99).
- **Root mean square errors** (`uses.py squares`) give the same picture: random folds −3 and −4% where stations opened later and −26 and −27% at the most remote places, squares 19 and 20%, similar predictors 42 and 45%.
- A second count from the saved errors, with separate code and plain means over countries, gives −2% for random folds, 19 and 21% for squares, 42 and 45% for similar predictors, and −30 and −29% for random folds at the most remote places.

All numbers are in `results/`: `uses.csv`, `by_country.csv`, `foretold.csv`, `accuracy.csv`, `expectations.csv`, `unlike.csv`, `squares.csv`.

![What each fold test promises against the real error](../figures/paper_7_environment.png)
