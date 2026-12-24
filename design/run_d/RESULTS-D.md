# Run D: the rain of 2024 and 2025

**24 December 2026.** Rules and code were public at 04:24 (India time), the promises at 04:26, and the true errors were opened once, after that. Nothing was changed in between.

## Outcome

3,359 values at 2,390 new stations, in 6 waves (US1, USC and CA1 in both years). 969 stations are new in both years. 553 of the values, from 413 stations, are among the most remote.

*Corrected on 24 December 2026: the first version of this page called the 3,359 values stations. No result changes. The intervals treat all values of a 3-degree cell as one group, so a station that counts in both years is not taken for two.*

| | Named in advance | Found | 90% interval | Band | Verdict |
| --- | --- | --- | --- | --- | --- |
| **D1, growth** | Power 1 | 1.31 | 1.22 to 1.41 | 0.5 to 1.5 | holds |
| **D2, most remote** | Share 1 | 1.09 | 0.84 to 1.35 | 0.5 to 1.5 | holds |
| **D3, level** | 0% | +7% | +2 to +12% | ±15% | holds |

**The reading fixed in advance:** the ratio foretells how errors grow with isolation, in years that had no part in finding it. New places are as hard to map as old ones.

**In plain numbers.** At the most remote places leave one out was foretold to be 38.7% too hopeful. It was 41.5% too hopeful. Corrected by the ratio, it would have been 4.5% off.

![Foretold and found gap of leave one out at the most remote places in six years, and real errors of ten groups of new places against the uncertainty that the map states](test_of_the_ratio.png)

Left: every year under the same rules. Only 2024 and 2025 had no part in finding the ratio. Right: the new places of these two years, sorted by the uncertainty that the map states there. Intervals are 90% and count 3-degree cells.

## What is not as foretold

- **Errors grew faster than the ratio says.** The interval for the power leaves out 1. All six years under these rules lie above 1 (1.12, 1.26, 1.18, 1.11, 1.29, 1.35). So in this network the ratio corrects a little too little at the most isolated places.
- **The level is not exact either.** Over all new places together, the corrected promise was 7% too high.

## Reported without a verdict

| | New values | Most remote | Foretold | Found | D1 | D2 | D3 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2024 | 1,746 | 278 | −41% | −43% | 1.29 (1.18 to 1.40) | 1.07 (0.81 to 1.34) | +6% |
| 2025 | 1,613 | 275 | −36% | −39% | 1.35 (1.22 to 1.47) | 1.12 (0.74 to 1.50) | +8% |
| Opened after 2022 | 1,774 | 319 | −39% | −43% | 1.35 (1.23 to 1.47) | 1.12 (0.78 to 1.46) | +6% |

## Not announced in the rules: other ways

These ways were public in `EXPLORE.md` before the two years were read, but the rules of run D did not name them. So this table is a hint, not a test (`other_ways.py`). It gives the promise against the real error.

| | Most remote | All new places |
| --- | --- | --- |
| Leave one out as it is | −42% | −3% |
| With the ratio | −6% | +5% |
| Errors of the 30 nearest stations | −39% | −11% |
| The 30 nearest, with the ratio: the combined way, used by the tool | −3% | −2% |

The second row differs a little from the 4.5% above, because the paper's version of the ratio averages error over uncertainty station by station.

## Not announced: what a reader asked for

A separate Claude instance that read the draft of the paper strictly asked for these on the same day (`other_ways.py`, files `other_checks.csv`, `five_methods.csv`, `stations.csv`).

- **Over all new places the correction did not help.** Leave one out was 3% too hopeful as it was. The ratio foretold 9%, so after the correction it was 7% too high.
- **The faster growth comes mostly from the least certain tenth of the places.** Without it the power is 1.06 (0.87 to 1.26).
- **With the variogram of the map itself** the power would be 1.73, the share 1.37 and the level +6%. The variogram chosen for the uncertainty did better on growth and share.
- **Old and new places.** 924 of the 2,390 stations had also been new in the rain study, in the year 2023. Those that opened after 2022 are in the table above: nothing had been read from them, and they give the same picture.
- **All five methods.** Gap in percent with its 90% interval, and what the ratio foretells:

| | All new places | Foretold | Most remote | Foretold |
| --- | --- | --- | --- | --- |
| Leave one out | −3 (−7 to 2) | −9 | −42 (−48 to −34) | −39 |
| Leave three out | 17 (11 to 23) | 8 | −30 (−38 to −20) | −28 |
| 200 km blocks | 68 (57 to 80) | 62 | 2 (−10 to 16) | 9 |
| Distance matching | 6 (1 to 11) | −2 | −9 (−20 to 3) | −7 |
| Target weighting | 2 (−3 to 7) | −2 | −5 (−16 to 8) | −7 |

## A separate recount

`recount.py` shares no code with the study. It gives the same waves, stations, variograms and all twelve numbers, to five decimals. It also tests all old stations instead of the 3,000 that were drawn at random for each large wave. Then the power is 1.31, the share 1.07 and the level +8%, and all three still hold.

One more thing came out of a slip in the first version of the recount. It chose the variogram of the maps from the first 200 stations of the list, which lie close together, and not from 200 random ones. With those maps the level was +11%, with an interval up to 16%, just outside the band. Growth and share still held (1.29 and 0.98). So the level depends on the map more than the growth does.

## Limits

Ninety-three percent of these values come from one volunteer network in the United States. The archive was public before the rules were, so for these two years the order of work rests on the public commits and on our word. The year 2026 will not need that.
