# Pre-registration: farther away, or different?

**Five map tests against stations that opened later**

Author: Mohammed Muzammil. Version 1.0, 23 December 2026. Written before any rainfall value was opened for this study.

## 1. Question

Maps are made from stations and used at places without stations. To say how wrong a map is there, people hide stations and predict them from the rest. Five such tests are in use, and they can disagree. On one map of German air pollution, weighted tests gave errors 15–35% lower than the others (Brenning and Suesse 2026). Nobody could check which was right, because the true error was unknown.

Other fields have checked their tests against later data, with different answers:

| Field | Random hiding | Hiding whole groups or blocks |
| --- | --- | --- |
| Drug molecules (Sheridan 2013) | Too hopeful | Too gloomy |
| Two species (Koldasbayeva and Zaytsev 2025) | Too hopeful | About right |
| Two minerals in Quebec (Vallabha Reddy 2026) | Not the main comparison | Too hopeful for graphite, closer for nickel |

As far as our searches show, nobody has checked these tests for maps of a measured quantity, at places measured later.

For rain, the truth is known at one kind of unmeasured place: where a station opened later. So each test first writes down the error it promises at those places, using old stations only. Then the true error is opened.

> **Main question.** Which tests promise the error that is really found at new places?
>
> **Second question.** Are new places only farther from other stations, or different?

No answer is favoured. Every outcome will be reported.

## 2. What has already been seen

- **Seen:** GHCN-Daily station lists (places, elevations, first and last year of rain records; files dated 11 December 2026), the format notes, and the sizes of the yearly files.
- **Seen:** the order in which stations opened, earlier versions of this design, and simulations with made-up rain on the real station maps (`design/`).
- **Not seen:** any rainfall value, total, average or map from these networks.

The design changed four times before any value was opened. Matching on nearest distance only gave a false gap in simulations. Comparing with hidden stations only could not tell "new" from "another region", as an AI reviewer pointed out, so old stations that are already remote were added. Matching across a whole network understated each country's uncertainty, so matches must now be within 500 km. Last, the same reviewer pointed out that the tests people use were only a side result. They are now the main one.

## 3. Data

GHCN-Daily yearly files for 42 years: 1900, 1903, ..., 2023. Elements `PRCP`, `MDPR` and `DAPR` (daily rain, multi-day totals and the days they cover).

| Values dropped | Reason |
| --- | --- |
| Source flag `S` or `2` anywhere, `W` outside the US | Built from synoptic reports, which can record rainy days as zero (GHCN-Daily notes; Gómez Osorio 2026, doi 10.31223/x5gr8c) |
| Measurement flags `P`, `H` and `I` | A zero written where no amount was read, such as "missing presumed zero" |
| Any quality flag except `S` | Failed a quality check |

The spatial check (quality flag `S`) is **ignored**, so values that failed it are kept. It compares a station with its neighbours, so it cleans stations with close neighbours better than remote ones. Obeying it is a robustness check.

**Yearly total.** Sum of daily and multi-day amounts, scaled to a full year. A station-year counts with at least 350 days covered and a total above zero. The map predicts `y = ln(total in mm + 10)`.

## 4. Stations

- **Network:** a country's gauges, split by operator in the US and Canada (third letter of the station code).
- **Wave:** a cut-off year T = 1896, 1899, ..., 2019. Every value in a wave comes from the single year T + 4.
- **Old stations:** opened by T, with a valid total for T + 4. Where several lie within 1 km of each other, only the first to open is kept.
- **New stations:** opened in T + 1 to T + 3, with a valid total for T + 4. Each station is new in one wave only.
- **Moves removed:** a new station within 1 km of any earlier station of its network, or within 5 km of one that closed within a year of its opening.
- **A wave counts** with at least 40 old and 12 new stations, no more new than old, and no single opening year holding over two thirds of the new ones. That last pattern means an archive starting, not stations opening.

Opening year is the first year of rain records in the station list.

## 5. The map

Ordinary kriging of `y` from the 16 nearest old stations, with an exponential variogram. The range (50, 150 or 450 km) and nugget share (0.1, 0.3 or 0.6) are chosen once per wave by leaving out up to 200 random old stations. New stations are never used as neighbours. The error at a station is |y − predicted y|.

One simple map is used on purpose. The question is whether tests judge a map correctly, not which map is best. Richer maps are secondary (section 12).

## 6. The five tests

Each uses the same random sample of up to 3,000 old stations per wave, and the same map settings.

| Test | How it promises an error | Source |
| --- | --- | --- |
| **Leave one out** | Hide one station, predict it from the rest | The everyday test |
| **Leave three out** | Hide a station and its 2 nearest | Leave-group-out in KAUST's R-INLA, with 3 level sets as its authors suggest (Liu, van Niekerk and Rue 2025) |
| **200 km blocks** | Hide everything in the station's 200 km square | Block cross-validation (Roberts et al. 2017) |
| **Distance matching** | Remove nearest neighbours until nearest distances are spread like those of the new places | The rule of NNDM (Milà et al. 2022) |
| **Target weighting** | Leave one out, then weight the errors so that nearest distance and elevation are spread like those of the new places (raking on five equal groups each) | Target-weighted cross-validation (Brenning and Suesse 2026) |

A mapmaker would aim the last two tests at the whole map. Here they are aimed at the places that can be checked.

**Promised error** is the test's mean error in a wave. Waves are averaged by their number of new stations. **Real error** is the mean error at all new stations.

## 7. Main outcomes

For each test and country, over all its new stations:

> ln(promised error / real error)

Its variance allows for nearby stations (3-degree cells, pooled over waves). Countries are combined with a random-effects mean (Paule-Mandel) and a Hartung-Knapp interval, never narrower than the plain one. A country counts with at least 20 new stations in at least 5 cells.

| Verdict | Rule |
| --- | --- |
| **Too hopeful** | The 99% interval lies below zero |
| **Too gloomy** | The 99% interval lies above zero |
| **Right within 10%** | The 90% interval lies inside ±ln 1.1 |
| **Unclear** | None of these |
| **Not enough data** | Fewer than 6 countries |

A test can be both "too hopeful" and "right within 10%". It is then called slightly too hopeful. The same holds for "too gloomy". The 99% intervals keep the chance of any false "too hopeful" or "too gloomy" among the five tests at 5%.

±10% is a judgement. It is smaller than the difference between leave one out and 200 km blocks in section 11 (14%).

Verdicts are about the average over countries. The spread between countries, and the interval for one more country, are reported beside them.

If fewer than 10 countries qualify, the minimum per country becomes 10 new stations. This is decided from counts alone, before errors are computed.

## 8. Why: farther away, or different?

Three groups of places in the same region, year and map, with the same surroundings:

| Group | What it is |
| --- | --- |
| **New** | New stations, as above |
| **Remote twins** | Old stations that already have such surroundings |
| **Hidden twins** | Old stations hidden with their neighbours until they look the same |

- **Surroundings:** log distance to the 1st, 3rd and 8th nearest open station, and one-sidedness (length of the mean direction to the 8 nearest; 0 = surrounded, 1 = all on one side).
- **Hidden twin:** an old station hidden with its m − 1 nearest neighbours, m from 2 to 200 in 16 steps.
- **Match:** the 3 different old stations of each kind, from the same network and wave and within 500 km, closest in surroundings. Each log distance must agree within 0.20 and one-sidedness within 0.29. Twins are chosen from places and dates only, before any error is computed.
- A new station without 3 twins of each kind is left out of this part, counted and described.

For each pair of groups, the gap is the log ratio of their mean errors, combined over countries as in section 7 with 98.3% intervals. A pair is **different** if that interval excludes zero, **same** if the 90% interval lies inside ±ln 1.1, both ("different by less than 10%"), or **unclear**. A country counts with at least 20 matched new stations in at least 5 cells.

| Result | Reading |
| --- | --- |
| All three pairs same | New places are only farther away |
| New differs from both twins, twins same | New places are different, in a way their surroundings do not show |
| Hidden twins differ from both others, new and remote same | Hiding neighbours does not imitate a remote place |
| Remote twins differ from both others, new and hidden same | Old remote stations are not like new ones |
| Only one pair differs | Its size is reported, with no reading beyond it |
| All three differ | Order and sizes are reported |
| Any pair unclear | No claim about that pair |

"Different by less than 10%" counts as different and is called small.

## 9. Placebo and gate, run before the true errors are opened

A random fifth of the old stations is played as new, in every wave. They are removed from the map and never used by the tests. For them, leave one out should promise the right error, and remote twins should have the same error. Both true gaps are zero.

**Gate:** the true errors are opened only if both gaps have a 95% interval that includes zero, or are below 2%. Otherwise the method is repaired on old stations only and the change is logged as an amendment. If two repairs fail, the study stops and says so.

## 10. Order of work

1. Freeze this document and the code in `src/`. Its tests pass on made-up rain.
2. Build yearly totals. Totals of new stations go to a sealed file: only counts, days covered and a checksum are printed.
3. Choose stations, twins and test neighbours. Save them with a balance table.
4. Run the placebo and apply the gate.
5. Save the five promises for every country and wave, with a checksum.
6. Open the sealed file once. Report the main outcomes, then the three groups.
7. Secondary results and robustness checks.

Totals 3 and 6 years after opening belong to stations that are "old" by then, so they are not sealed. Until step 6, no error may be reported by the age of a station.

Where this text is silent, the code in `src/` decides.

## 11. What the design can detect

**From places and dates alone,** before losses to missing days: 22 networks in 18 countries, 308 waves and 67,708 new stations. The typical new station opened 13 km from the nearest open one. Fourteen countries have enough of them: the United States, Australia, Canada, Brazil, Mexico, India, South Africa, Sweden, Germany, Finland, Russia, Norway, China and Venezuela. For the three groups, 58% of new stations have twins of both kinds (49% of remote ones), in 12 countries. After matching, the groups differ by at most 0.03 standard deviations on each of the four measures.

**With made-up rain** on these real station maps, 200 worlds per case. Some regions are harder to map than others, and 1 gauge in 200 is plainly wrong. At most 300 new and 400 old stations a wave were used, to save time.

Promised error against real error, average over the worlds:

| Test | New places only farther away | New places also 10% worse | 15% worse |
| --- | --- | --- | --- |
| Leave one out | −2% | −11% | −15% |
| Leave three out | +3% | −6% | −11% |
| 200 km blocks | +12% | +2% | −2% |
| Distance matching | −1% | −10% | −14% |
| Target weighting | −1% | −10% | −14% |

So the five tests cannot all be right, and which one is right depends on the truth. If new places are only farther away, blocks are too gloomy. If new places are 10 to 15% worse, blocks look right and the others are too hopeful.

How often the verdicts come out:

| Truth | Verdict | Countries agree | Countries vary by 10% |
| --- | --- | --- | --- |
| Only farther away | Distance matching right; target weighting right | 99%; 99% | 72%; 64% |
| Only farther away | Blocks too gloomy | 89% | 46% |
| 10% worse | Leave one out, distance matching, target weighting too hopeful | 98% or more each | 68%, 58%, 62% |
| 15% worse | The same three too hopeful | 100% each | 94%, 91%, 90% |
| Only farther away | All three pairs of groups same (any false "different") | 96% (2%) | 56% (4.5%) |
| 15% worse | New differs from both twins, twins same | 99% | 81% |

If places with few gauges are up to 45% harder, whether their gauge is old or new, remote twins still match new stations (−0.5%), while hidden twins come out 4% too easy (found in 70%).

Percentages carry a simulation error of up to 3.5 points.

**If 40% of the stations are lost to missing days,** 13 countries remain for the tests and 10 for the groups. With countries that vary, new places 15% worse are then found in 79 to 86% of 100 worlds.

**The gate.** In 100 worlds each, the placebo gap averaged −0.4% for leave one out and 0.2% for remote twins. A sound method passed the gate in at least 99%, also where places with few gauges are harder.

**New gauges at old places** (section 12.2) are a coarse control: 3,122 gauges in 7 countries, with intervals of about ±12 to ±14%. They can only show large effects.

So the design gives a clear answer if countries agree. If the truth differs widely between countries, it finds a gap of 15% in most cases but often misses one of 10%.

## 12. Secondary results, in this order

None of these carries a verdict.

1. **Remote new stations only:** those whose nearest open station is beyond the 90th percentile of the old stations' own nearest distances. Distance matching and target weighting are aimed at these places.
2. **New gauge or new place?** Some new gauges replaced one within 5 km that had just closed: a new gauge at an old place. If they show the same gaps, the gauge or its record explains them, not the place.
3. **Ageing:** the same new stations 3 and 6 years on, with the map still built from stations open at T.
4. **Twins from anywhere in the network,** and twins that also match within 200 m of elevation. A gap that appears only without the 500 km rule comes from the region. One that disappears with elevation comes from terrain.
5. **Richer maps:** kriging with a trend on elevation, for all five tests. A random forest on position, elevation and the 8 nearest values, tested by ten random folds and by ten folds of 200 km blocks.
6. **Block size:** 100 and 400 km.
7. **New stations without twins:** how many, how remote, and their error.

## 13. Robustness checks, fixed now

RMSE instead of mean error; rain in mm instead of logs; obeying the spatial flag; also keeping values that failed only the outlier checks that need long records (flags `G` and `O`); 330 and 360 days instead of 350; calipers halved; all operators of a country as one network; waves from 1956 only; each country left out in turn.

## 14. Limits

- The claim covers places where someone later chose to measure rain. It does not cover the whole map.
- It covers yearly rain in the countries that qualify.
- An opening year can be the first digitised year, above all before 1956.
- Twins match on surroundings and region, not on climate or terrain. The typical twin is 290 km away and differs by about 145 m in elevation.
- New stations in the densest places and beyond the most remote old station rarely have twins. Section 8 does not speak for them. Section 7 does.

## 15. Closest earlier work

- **Later data against tests, in other fields:** Sheridan 2013 (doi 10.1021/ci400084k) on molecules; Koldasbayeva and Zaytsev 2025 (arXiv 2502.03480) on two species; Vallabha Reddy 2026 (doi 10.31223/x5sv4p) on two minerals.
- **Tests of maps, checked on simulations:** Meyer and Pebesma 2021 (doi 10.1111/2041-210X.13650), Milà et al. 2022 (doi 10.1111/2041-210X.13851), Linnenbrink et al. 2024 (doi 10.5194/gmd-17-5897-2024), Brenning and Suesse 2026 (arXiv 2603.29981).
- **Sources of the other tests:** Roberts et al. 2017 (doi 10.1111/ecog.02881), Liu, van Niekerk and Rue 2025 (arXiv 2210.04482).

## 16. Changes

Any change after this version is a numbered amendment with its date, its reason, and whether sealed values had been opened.

## 17. Use of AI

Claude (Anthropic) helped search the literature, design the study and write code and text, under the author's direction. The author is responsible for the content.
