# Maps made from environmental predictors: what is fixed before any result is looked at

**Written on 24 December 2026 at 06:19 India time, while the maps were being computed, and completed at 06:34. No error of these maps had been looked at.**

## Why

A strict reader of the draft raised one objection that the study could not answer: much of the dispute about map validation is about maps made from environmental predictors, such as satellite images and climate models, and none was tested. A forest on position, height and the eight nearest gauges was (`src/secondary.py`), but it still leans on neighbours.

## What is new and what is not

- **Not new:** the stations, the cut-off years and the rain. These are the waves since 1956 of the main study. Their rain was opened on 23 December, and the error of the kriged map at these stations is known.
- **New:** two other maps. Nobody has seen their errors, neither at old nor at new stations.

So this is an exploratory analysis with rules fixed beforehand. It is not a test on unread rain.

## The maps

1. **Forest:** a random forest on 25 predictors that have seen no rain gauge: height and seven measures of the terrain and the sea (AWS Terrain Tiles), ten of the climate 1990 to 2019 (ERA5), two of greenness seen from satellites (NOAA AVHRR, 2003), and five of the weather of the year (NCEP/NCAR reanalysis 1). It gets no coordinates and no value of a neighbour. Settings as in the main study: 200 trees, at least 5 stations in a leaf, a third of the predictors at each split, at most 3,000 stations for a tree. Nothing is tuned.
2. **Forest and kriging:** the same, with its out-of-bag residuals kriged from the 16 nearest stations. This is common practice for climate maps.

One caution: from 2009 on, ERA5 takes in a rain analysis for the United States that uses gauges. Its climate from 1990 to 2019 may hold a trace of them.

## The tests

Ten folds each, with everything fitted again without the fold: random stations; squares of 200 km; ten clusters of similar predictors; clusters matched to the nearest distances of the new places (kNNDM). Errors of the random folds are also weighted by nearest distance and height, as in target-weighted cross-validation. And the errors that come for free: out of the bag, and leave one out on the residuals.

One more promise takes the errors of the random folds at the 30 stations nearest to each place of use. For the second map they are scaled with the stated uncertainty, as in the combined way of the paper. Matching is not aimed at the whole gauged area, where it would need a sample of its own.

The comparison with the real error, the three uses of a map, the averages over countries and the intervals are those of `explore/three_uses.py`. For the second map the ratio of stated uncertainties is worked out as in the paper, on its residuals. `uses.py` does all of this.

**Rules.** A promise is right if the 90% interval of its average gap lies within a factor of 1.1. It is too hopeful or too gloomy if the 99% interval excludes zero and it is not right. The ratio foretells a gap if gap minus foretold gap passes the same rule. One map has smaller errors than another if the 99% interval of their ratio excludes 1. Everything else is unclear.

## What we expect

| | Expectation |
| --- | --- |
| E1 | Where stations opened later, random folds are right, for both maps |
| E2 | There, folds of 200 km squares and of similar predictors are too gloomy, for both maps |
| E3 | There, matching and weighting are right, for both maps |
| E4 | At the most remote places, random folds are too hopeful, for both maps |
| E5 | For forest and kriging, the ratio foretells the gap of random folds where stations opened later and over the gauged area |
| E6 | At the most remote places both maps have smaller real errors than plain kriging |
| E7 | The errors of nearby stations are right where stations opened later and over the gauged area, for both maps |

The reasons are those of the paper: a new place has the error of an old one in the same surroundings, so what counts is how isolated the hidden stations are, compared with the places of use. If a forest fails in new kinds of environment and not only far from stations, E1 and E3 should fail, and folds of similar predictors should come closest to the truth. That is what many users of these maps fear.

Every outcome is reported, also those that go against the table. `results/expectations.csv` will hold a yes, a no or an unclear for every line.

## Changes before the first look

06:34: the exact rules, the promise from nearby stations and E7 were added, and the code of the comparison was tried on made-up errors that had replaced the real ones. The maps themselves were not changed.
