# Pre-registration: farther away, or different?

**Which map tests tell the truth at stations that opened later?**

Author: Mohammed Muzammil. Version 1.0, 23 December 2026. Written before any rainfall value was opened for this study.

## 1. Question

Maps made from stations must be tested at places without stations. Two kinds of test imitate such places:

- **Hide neighbours.** Hide a station together with those around it, then predict it. Blocks, buffers, distance matching and leave-group-out do this.
- **Use stations that are already remote.** Predict each station from the others, and give more weight to those whose surroundings look like the unmeasured places. Weighted cross-validation does this.

The two can disagree. On one map of German air pollution, weighted tests gave errors 15–35% lower than the others (Brenning and Suesse 2026, arXiv 2603.29981). Nobody could check which was right, because the true error was unknown.

The true error is known at one kind of unmeasured place: where a station opened later. We compare three groups of places in the same year, on the same map, with the same surroundings:

| Group | What it is |
| --- | --- |
| **New** | Stations that opened after the map's stations were fixed |
| **Remote twins** | Old stations that already have such surroundings |
| **Hidden twins** | Old stations hidden with their neighbours until they look the same |

> If unmeasured places are only farther away, the map's error is the same in all three groups.

No answer is favoured. Every outcome will be reported.

## 2. What has already been seen

- **Seen:** GHCN-Daily station lists (places, first and last year of rain records; files dated 11 December 2026), the format notes, and the sizes of the yearly files.
- **Seen:** the order in which stations opened, several earlier versions of this design, and simulations with made-up rain on the real station maps (`design/`).
- **Not seen:** any rainfall value, total, average or map from these networks.

Two earlier versions were replaced before any value was opened. The first matched on nearest distance only and gave a false gap in simulations. The second used hidden twins only. An AI reviewer pointed out that a gap could then mean regional difference, so remote twins were added.

## 3. Data

GHCN-Daily yearly files for 42 years: 1900, 1903, ..., 2023. Elements `PRCP`, `MDPR` and `DAPR` (daily rain, multi-day totals and the days they cover).

| Values dropped | Reason |
| --- | --- |
| Source flag `S` or `2` anywhere, `W` outside the US | Built from synoptic reports, which can record rainy days as zero (GHCN-Daily notes; Gómez Osorio 2026, EarthArXiv x5gr8c) |
| Measurement flags `P`, `H` and `I` | A zero written where no amount was read, such as "missing presumed zero" |
| Any quality flag except `S` | Failed a quality check |

The spatial check (quality flag `S`) is **ignored**, so values that failed it are kept. It compares a station with its neighbours, so it cleans stations with close neighbours better than remote ones. Obeying it is a robustness check.

**Yearly total.** Sum of daily and multi-day amounts, scaled to a full year. A station-year counts with at least 350 days covered and a total above zero. The map predicts `y = ln(total in mm + 10)`.

## 4. Stations

- **Network:** a country's gauges, split by operator in the US and Canada (third letter of the station code).
- **Wave:** a cut-off year T = 1896, 1899, ..., 2019. Every value in a wave comes from the single year T + 4.
- **Old stations:** opened by T, with a valid total for T + 4.
- **New stations:** opened in T + 1 to T + 3, with a valid total for T + 4. Each station is new in one wave only.
- **Moves removed:** a new station within 1 km of any earlier station of its network, or within 5 km of one that closed within a year of its opening.
- **A wave counts** with at least 40 old and 12 new stations, no more new than old, and no single opening year holding over two thirds of the new ones. That last pattern means an archive starting, not stations opening.

Opening year is the first year of rain records in the station list.

## 5. The map

Ordinary kriging of `y` from the 16 nearest old stations, with an exponential variogram. The range (50, 150 or 450 km) and nugget share (0.1, 0.3 or 0.6) are chosen once per wave by leave-one-out squared error on up to 200 random old stations. New stations are never used as neighbours.

One simple map is used on purpose. The question is whether tests judge a map correctly, not which map is best. Two richer maps are secondary (section 12).

## 6. Twins

Twins are chosen from places and dates only, before any error is computed.

- **Surroundings:** log distance to the 1st, 3rd and 8th nearest open station, and one-sidedness (length of the mean direction to the 8 nearest; 0 = surrounded, 1 = all on one side).
- **Remote twin:** an old station as it stands, predicted from the others.
- **Hidden twin:** an old station hidden with its m − 1 nearest neighbours, m from 2 to 200 in 16 steps.
- **Match:** the 3 different old stations of each kind, from the same network and wave, closest in surroundings. Each log distance must agree within 0.20 and one-sidedness within 0.29.
- A new station without 3 twins of each kind is **unmatched**. It is left out of the main outcomes, counted, and described.

Tests in use match less closely than this, often on nearest distance alone. Matching on four measures gives each kind of test its best chance.

## 7. The three gaps

The error at a station is |y − predicted y|. For each country, pooled over networks and waves:

> gap = ln(mean error in one group) − ln(mean error in the other)

A gap of 0.10 means errors about 10% larger. Its variance allows for nearby stations (3-degree cells, pooled over waves) and for twins used more than once. Countries are combined with a random-effects mean (Paule-Mandel) and a Hartung-Knapp interval, never narrower than the plain one. A country counts with at least 20 matched new stations in at least 5 cells.

## 8. Main outcomes

Three gaps, over all matched new stations:

1. **New against remote twins** judges tests that weight.
2. **New against hidden twins** judges tests that hide.
3. **Remote against hidden twins** asks whether hiding neighbours can imitate a remote place. It uses old stations only.

| Verdict | Rule |
| --- | --- |
| **Different** | The 98.3% interval excludes zero |
| **Same** | The 90% interval lies inside ±ln 1.1 (about ±10%) |
| **Different, but by less than 10%** | Both hold |
| **Unclear** | Neither holds |
| **Not enough data** | Fewer than 6 countries |

The 98.3% intervals keep the chance of any false "different" among the three at 5%. ±10% is below the smallest disagreement in the German example.

**How they are read together**

| Result | What will be claimed |
| --- | --- |
| All three same | At matched stations, surroundings are all that matters. Both kinds of test were right |
| New = remote, hidden differs | Hiding neighbours misleads. Use stations that are already remote |
| New = hidden, remote differs | Already remote stations mislead. Hide neighbours |
| Remote = hidden, new differs | New stations differ in a way their surroundings do not show. Neither kind of test catches it |
| All three differ | The order and size of the errors |
| Any "unclear" | No claim about that pair |

Every claim is about the average over countries, at new stations that have twins. A "same" verdict does not mean a test is right in each country, so the spread between countries and the interval for a further country are reported beside it.

If fewer than 10 countries qualify, the minimum per country becomes 10 matched new stations. This is decided from counts alone, before errors are computed.

## 9. Placebo, run before the sealed values are opened

A random fifth of the old stations is played as new, in every wave. They are removed from the map and get twins from the rest. Placebo and remote twins are the same kind of station, so their true gap is zero.

**Gate:** the sealed values are opened only if the 95% interval of the placebo against its remote twins includes zero, or its size is below 2%. Otherwise the method is repaired on old stations only and the change is logged as an amendment. If two repairs fail, the study stops and says so.

The placebo against its hidden twins is reported but has no gate. It is not zero if remote places are harder to map.

## 10. Order of work

1. Build yearly totals. Totals of new stations go to a sealed file: only its row count and checksum are printed.
2. Choose twins and save them with a balance table.
3. Pass the tests on made-up rain (`tests/`).
4. Run the placebo and apply the gate. Run main outcome 3, which needs old stations only.
5. Freeze the code.
6. Open the sealed file once. Run main outcomes 1 and 2.
7. Secondary results and robustness checks.

The code in `src/` is the code used for section 11. Where this text is silent, that code decides.

## 11. What the design can detect

**From places and dates alone,** before losses to missing days: 22 networks in 18 countries, 308 waves and 67,708 new stations. Of these, 81% have twins of both kinds, and 13 countries have at least 20 such stations. After matching, the groups differ by at most 0.02 standard deviations on each of the four measures. Most unmatched stations lie in the densest quarter of the network (50% matched) or beyond its most remote station (38% matched).

**With made-up rain** on these real station maps, 200 worlds per row. Some regions are harder to map than others, and 1 gauge in 200 is plainly wrong. At most 300 new stations a wave were used, to save time.

| Truth in the made-up worlds | What the design reports |
| --- | --- |
| No gap | "Same" for all three pairs in 94%. Any false "different" in 3.5%. Average gaps within 0.3% of zero |
| No gap on average, but countries vary by 10% | "Same" for all three in 48%. Any false "different" in 6% |
| New stations 10% worse | Found in 98% or more |
| New stations 10% worse, countries vary by 10% | Found in 51% (against remote twins) and 55% (against hidden twins) |
| New stations 15% worse, countries vary by 10% | Found in 90% and 88% |
| Places with few gauges up to 45% harder, whether their gauge is old or new | New and remote twins agree (−0.7%). Hidden twins come out about 4% too easy, found in 77% |

Percentages carry a simulation error of up to 3.5 points. Losing 40% of the stations leaves 11 countries and changes these figures little: a 15% gap with varying countries is found in 82% and 91% of 100 worlds.

**The gate.** In 100 worlds each, the placebo against remote twins averaged 0.1%, or 0.2% where places with few gauges are harder. A sound method passed the gate in at least 99%.

So the design gives a clear answer if countries agree. If gaps differ widely between countries, it will find a gap of 15% but often miss one of 10%.

## 12. Secondary results, in this order

None of these carries a verdict.

1. **Closer twins:** twins within 500 km, and within 500 km and 200 m of elevation. A gap that disappears here comes from the region, not from being new or hidden.
2. **New gauge or new place?** Some new gauges replaced one within 5 km that had just closed: a new gauge at an old place. If they show the same gap as new stations, the gauge or its record explains it, not the place.
3. **Ageing:** the same new stations 3 and 6 years on, with the map still built from stations open at T.
4. **Far stations:** the three gaps where the nearest open station is beyond the 90th percentile of the old stations' own nearest distances.
5. **Tests people use, against the truth:** leave-one-out, leave-group-out with 3 hidden, 200 km blocks, distance matching. Ratio of real error to promised error, by country.
6. **Richer maps:** kriging with a trend on elevation, and a random forest on position, elevation and the 8 nearest values.
7. **Unmatched new stations:** how many, how remote, and their error.

## 13. Robustness checks, fixed now

RMSE instead of mean error; rain in mm instead of logs; obeying the spatial flag; also keeping values that failed only the outlier checks that need long records (flags `G` and `O`); 330 and 360 days instead of 350; calipers halved; all operators of a country as one network; waves from 1956 only; each country left out in turn.

## 14. Limits

- The claim covers places where someone later chose to measure rain. It does not cover the whole map.
- It covers yearly rain in the countries that qualify.
- An opening year can be the first digitised year.
- Twins are matched on surroundings, not on climate. The typical twin is about 1,150 km from its new station. Section 12.1 repeats the comparison with twins within 500 km, which 56% of new stations have.

## 15. Closest earlier work

- **The assumption tested here** is stated, and checked on simulations, by Meyer and Pebesma (2021, doi 10.1111/2041-210X.13650), Milà et al. (2022, doi 10.1111/2041-210X.13851) and Linnenbrink et al. (2024, doi 10.5194/gmd-17-5897-2024).
- **Mineral finds.** In Quebec, tests that hide 50 km blocks overrated how well models ranked later graphite finds, which lay far from earlier ones (Vallabha Reddy 2026, EarthArXiv x5sv4p). Surroundings were not matched.
- **Drug molecules.** Cross-validation errors, sorted by similarity to the training set, predicted the errors of molecules tested later (Sheridan 2012, doi 10.1021/ci300004n). That is the weighting idea, outside maps.

As far as our searches show, no study has compared either kind of map test with the error at matched stations that opened later.

## 16. Changes

Any change after this version is a numbered amendment with its date, its reason, and whether sealed values had been opened.

## 17. Use of AI

Claude (Anthropic) helped search the literature, design the study and write code and text, under the author's direction. The author is responsible for the content.
