# Pre-registration: farther away, or different?

**Testing maps at stations that opened later**

Author: Mohammed Muzammil. Version 1.0, 23 December 2026. Written before any rainfall value was opened for this study.

## 1. Question

A map is tested by hiding stations and predicting them from the others. Current methods treat a place nobody has measured as if it were a hidden station at the same distance from the network. We ask whether that is true.

> When a new station opens, is the map's error there larger (or smaller) than at an old station whose surroundings were cleared to look the same?

- If not, unmeasured places are **only farther away**, and hidden stations can stand in for them.
- If so, unmeasured places are **different**, and no test on existing stations alone can show the full error.

No answer is favoured. Both directions will be reported.

## 2. What has already been seen

- **Seen:** GHCN-Daily station lists (places, elevations, first and last year of rain records; file dated 11 December 2026), the format notes, and the sizes of the yearly files.
- **Seen:** the order in which stations opened in 31 station networks, and several earlier versions of this design. Three designs were scored by an AI reviewer before this one was chosen.
- **Seen:** simulations with made-up values on the real station maps (`design/`).
- **Not seen:** any rainfall value, total, average or map from these networks.

The first version matched on nearest distance alone. The simulations showed that this produces a false gap (section 11), so it was replaced by the matching in section 6 before any data were opened.

## 3. Data

GHCN-Daily yearly files for 22 years: 1960, 1963, ..., 2023. Elements `PRCP`, `MDPR` and `DAPR` (daily rain, multi-day totals and the days they cover).

**Values dropped**

| Rule | Reason |
| --- | --- |
| Source flag `S` or `2` anywhere, `W` outside the US | Built from synoptic reports, which can record rainy days as zero (GHCN-Daily notes; Gómez Osorio 2026, EarthArXiv x5gr8c) |
| Measurement flag `P` | "Missing presumed zero" |
| Any quality flag except `S` | Failed a quality check |

The spatial check (quality flag `S`) is **ignored**, so values that failed it are kept. It compares a station with its neighbours, so it cleans old stations with close neighbours and cannot clean remote new ones. Obeying it would favour the hidden stations. The usual rule is a robustness check.

**Yearly total.** Sum of daily and multi-day amounts, scaled to a full year. A station-year counts if at least 350 days are covered and the total is above zero. The model target is `y = ln(total in mm + 10)`.

## 4. Networks, waves, old and later stations

- **Network:** a country's gauges, split by operator in the US and Canada (third letter of the station code).
- **Wave:** a cut-off year T = 1956, 1959, ..., 2019. Every value in a wave comes from the single year T + 4.
- **Old stations:** opened by T, with a valid total for T + 4.
- **Later stations:** opened in T + 1 to T + 3, with a valid total for T + 4. Each station is "later" in one wave only.
- **Likely moves dropped:** a later station within 1 km of any station of that network that opened earlier, or within 5 km of one that closed within a year of its opening.
- **A wave counts** with at least 60 old and 20 later stations, and no more later than old stations.
- Stations without an elevation are dropped.
- **If fewer than 8 countries qualify,** the minimums become 40 old and 12 later stations. This is decided from counts alone, before twins are chosen. Nothing else changes.

Opening year is the first year of rain records in the station list.

## 5. Models

Both predict `y`. Settings are fixed here and not tuned later.

1. **Kriging.** A linear trend on elevation and position (east, north), then ordinary kriging of the residuals from the 16 nearest open stations. Exponential variogram with nugget; range from {25, 50, 100, 200, 400, 800} km and nugget share from {0.05, 0.1, 0.2, 0.35, 0.5, 0.7}, chosen once per wave by leave-one-out squared error on at most 1,000 old stations. For a hidden station the trend is refitted without the hidden stations.
2. **Random forest.** 200 trees, each grown on at most 3,000 random rows, minimum leaf 5, one third of features per split. Features: position, elevation, and the value and log distance of the 8 nearest open stations. Hidden stations are removed from the training rows and from the neighbour lists. **The same fitted forest predicts a later station and its twin.** At most 300 later stations per network and wave, 2 twins each, drawn at random (seed 20261223).

## 6. Hidden twins

A twin is an old station that is hidden together with its m − 1 nearest neighbours (m from 1 to 60). It is chosen from places and dates only, before any error is computed.

- **Surroundings:** log distance to the 1st, 3rd and 8th nearest open station, and one-sidedness (length of the mean direction to the 8 nearest; 0 = surrounded, 1 = all on one side).
- **Match:** up to 5 different old stations from the same network and wave, nearest in surroundings. Each log distance must agree within 0.20 and one-sidedness within 0.29.
- A later station with fewer than 3 such twins is **unmatched**. It is left out of the main outcomes and counted.

## 7. The gap

The error at a station is |y − predicted y|. For each country:

> gap = ln(mean error at later stations) − ln(mean error at their twins)

pooled over its networks and waves, and averaged over the two models. A gap of 0.10 means errors about 10% larger. Its variance allows for clusters of nearby stations (3-degree cells within a wave).

Countries are combined with a random-effects mean (Paule-Mandel) and a Hartung-Knapp interval. A country counts with at least 20 matched later stations in at least 5 clusters.

## 8. Main outcomes and how they are judged

| | Stations | Needs |
| --- | --- | --- |
| **A** | All matched later stations | 8 countries |
| **B** | Far ones: nearest open station beyond the 90th percentile of the old stations' own nearest distances | 5 countries |

Each outcome gets one of these verdicts:

- **Different:** the 97.5% interval excludes zero. Direction and size are reported.
- **Only farther:** the 90% interval lies inside ±10%.
- **Different, but by less than 10%:** both hold.
- **Unclear:** neither holds.
- **Not enough data:** too few countries.

±10% was chosen because smaller differences in error are common between ordinary mapping methods and would rarely change how a map is used.

## 9. Placebo, run first

One fifth of the old stations, drawn at random, are played as if they were new. They are removed before the variogram, trend and forests are fitted, and get twins from the rest. Because they are drawn at random, the true gap is zero.

**Gate:** later stations are opened only if the placebo's 95% interval includes zero, or its size is below 2%. If not, the method is repaired on old stations only and the change is logged as an amendment. If two repairs fail, the study stops and that is reported.

**Positive control, reported before unsealing, no gate.** Old stations in the top fifth by elevation are played as new, with twins from the rest. Mountains are known to be harder to map, so a working test should find a gap. If it does not, a verdict of "only farther" will be reported as weak.

## 10. Order of work

1. Build yearly totals. Totals of later stations go to a sealed file: only its row count and checksum are printed.
2. Choose twins and save them with a balance table.
3. Test the code on made-up fields with a known gap of 0% and 15%.
4. Run the placebo and the positive control. Apply the gate.
5. Freeze the code (tag `v1.0-frozen`).
6. Open the sealed file once and run outcomes A and B.
7. Secondary results and robustness checks.

## 11. What the design can detect

Made-up rain on the real station maps: 200 worlds, 14 countries (13 with enough matched stations, 8 for far stations), at most 600 later stations per wave, kriging only. Some regions are harder than others, and 1 gauge in 200 is plainly wrong. Code and output: `design/`.

| | A: all matched | B: far | Placebo |
| --- | --- | --- | --- |
| Gap reported when there is none | −0.1% | −0.3% | +0.1% |
| False alarms (97.5% interval; at most 2.5% expected) | 1.5% | 1.0% | 1.0% |
| Finds a 10% gap | 86% | 64% | |
| Finds a 15% gap | 97% | 88% | |
| Rules out ±10% when there is no gap | 92% | 76% | |
| Later stations with enough twins | 86% | 86% | |

**Why not match on nearest distance alone,** as current methods do? In the same worlds it reported a false gap of +2.2% for all stations and +4.0% for far ones, and raised false alarms in 10.5% and 7.0% of runs. Later stations with the same nearest distance have thinner surroundings: their 8th neighbour is 0.7 standard deviations farther away than their twins' (1.1 for far stations). With the matching in section 6 the difference is at most 0.05.

The real data will lose stations to missing days, so these figures are upper limits.

## 12. Secondary results, in this order

1. **Spread between countries,** with the interval to expect for a new country.
2. **From promise to reality.** Error at an ordinary hidden station, then at twins matched on nearest distance only, then on surroundings, then the error expected from everything a mapmaker could know beforehand (surroundings, elevation, elevation gap to neighbours, predicted rain, spread among neighbours; gradient boosting fitted to hidden stations only), then the real error.
3. **New, or just remote?** Old stations that are naturally far from everything, against twins cleared to look the same. If they show the same gap as outcome B, remoteness explains it, not newness.
4. **Ageing.** The same later stations 3 and 6 years on, with the map still built from stations open at T. A gap that fades points to start-up problems, not places.
5. **Common tests against reality:** leave-one-out, leave-group-out with 3 hidden, 200 km blocks, and matching to the whole map.
6. **Unmatched later stations:** how many, and their error.

These carry no verdict.

## 13. Robustness checks, fixed now

RMSE instead of mean error; rain in mm instead of logs; obeying the spatial flag; all operators of a country as one network; 330 and 360 days instead of 350; caliper 0.10 and 0.30; each country left out in turn; each model alone; waves dropped when over half of a network's openings in the past ten years fall in one year (an archive starting, not stations opening).

## 14. Limits

- The claim covers places where someone later chose to measure rain. It does not cover the whole map.
- It covers yearly rain in the countries that qualify.
- An opening year can be the first digitised year.
- Later stations are new as well as elsewhere. Sections 12.3 and 12.4 separate the two as far as the data allow.

## 15. Changes

Any change after this version is written as a numbered amendment with its date, reason, and whether sealed values had been opened.

## 16. Use of AI

Claude (Anthropic) helped search the literature, design the study and write code and text, under the author's direction. The author is responsible for the content.
