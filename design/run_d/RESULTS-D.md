# Run D: the rain of 2024 and 2025

**24 December 2026.** Rules and code were public at 04:24 (India time), the promises at 04:26, and the true errors were opened once, after that. Nothing was changed in between.

## Outcome

3,359 new stations in 6 waves (US1, USC and CA1 in both years), 553 of them among the most remote.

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

- **Errors grew faster than the ratio says.** The interval for the power leaves out 1. All six years of this kind since 2014 lie above 1 (1.12, 1.26, 1.18, 1.11, 1.29, 1.35). So in this network the ratio corrects a little too little at the most isolated places.
- **The level is not exact either.** Over all new places together, the corrected promise was 7% too high.

## Reported without a verdict

| | New stations | Most remote | Foretold | Found | D1 | D2 | D3 |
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

## A separate recount

`recount.py` shares no code with the study. It gives the same waves, stations, variograms and all twelve numbers, to five decimals. It also tests all old stations instead of the 3,000 that were drawn at random for each large wave. Then the power is 1.31, the share 1.07 and the level +8%, and all three still hold.

One more thing came out of a slip in the first version of the recount. It chose the variogram of the maps from the first 200 stations of the list, which lie close together, and not from 200 random ones. With those maps the level was +11%, with an interval up to 16%, just outside the band. Growth and share still held (1.29 and 0.98). So the level depends on the map more than the growth does.

## Limits

Ninety-three percent of these stations belong to one volunteer network in the United States. The archive was public before the rules were, so for these two years the order of work rests on the public commits and on our word. The year 2026 will not need that.
