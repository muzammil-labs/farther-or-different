# Run C: yearly mean temperature

**24 December 2026.** Rules and code were public at 04:24 (India time), Amendment 1 and the promises at 05:10. After that the true errors were opened, once.

## Outcome

12,969 new stations in 174 waves and 9 countries, 1,666 of them among the most remote.

| | Named in advance | Found | 90% interval | Band | Verdict |
| --- | --- | --- | --- | --- | --- |
| **C1, growth** | Power 1 | 1.31 | 1.19 to 1.43 | 0.5 to 1.5 | holds |
| **C2, most remote** | Share 1 | 1.51 | 0.98 to 2.04 | 0.4 to 1.6 | unclear |
| **C3, level** | 0% | −7% | −11 to −4% | ±10% | unclear |

**The reading fixed in advance:** about the ratio, *supported, not settled*. About the level, no claim.

**In plain numbers.** At the most remote places leave one out was foretold to be 22% too hopeful. It was 31% too hopeful (22 to 40%). Over all new places 2% was foretold, and 9% was found.

![Foretold and found gap of leave one out at the most remote places, for rain and temperature, and real errors of ten groups of new places against the uncertainty that the map states](../../figures/paper_6_two_tests.png)

## What this says

- **The ratio points the right way, but not far enough.** It explains two thirds of the gap at the most remote places.
- **Errors grew faster than the ratio says,** with the power 1.31. On the unread rain of 2024 and 2025 it was also 1.31. Both rest mostly on stations in the United States.
- **New stations may be a little harder to map than old ones.** With the ratio the promise was still 7% too low, and equally remote old stations had smaller errors (see the look-alikes below). But by the rules the level stayed unclear, and against old stations whose neighbours were hidden there was no difference to speak of. On rain neither comparison showed a difference.

## Promises that were saved before the opening, without a verdict

All waves together, promise against the real error, with 90% intervals (`temperature/explore/after_opening.py`):

| | Most remote | All new places |
| --- | --- | --- |
| Leave one out as it is | −31% (−40 to −21) | −9% (−13 to −5) |
| Leave one out with the ratio | −12% (−20 to −3) | −7% (−11 to −3) |
| Combined way: errors of the 30 nearest hidden stations, with the ratio | −7% (−15 to +1) | −5% (−9 to −1) |

## The expectation for the whole gauged area was wrong

Before the reading, `PREREGISTRATION-C.md` said from distances alone that leave one out should be right for the whole gauged area, unlike for rain. It was 11% too hopeful there (99% interval −21 to 0%), nearly as much as for rain (13%). The ratio, saved before the opening with the variograms that the old stations chose, foretold a gap of 5%.

## Averages over countries, without a verdict

Here every country counts the same, and the United States does not decide. Five methods, 99% intervals: leave one out −5% (−12 to +3), leave three out +3% (−6 to +13), 200 km blocks +6% (−2 to +15), distance matching −3% (−10 to +5), target weighting −2% (−9 to +6).

**Three uses of a map.** Gap in percent with its 99% interval, and what the saved ratio foretold. The first column uses intervals that also count differences between years, so it differs from the line above by up to a point.

| | Where stations opened later | Foretold | Most remote (7 countries) | Foretold | Whole gauged area | Foretold |
| --- | --- | --- | --- | --- | --- | --- |
| Leave one out | −4 (−11 to 3) | 0 | −17 (−48 to 31) | −19 | −11 (−21 to 0) | −5 |
| Leave three out | 4 (−5 to 13) | 7 | −12 (−42 to 36) | −14 | −4 (−13 to 6) | 1 |
| 200 km blocks | 7 (−1 to 15) | 12 | −7 (−42 to 48) | −10 | 0 (−11 to 11) | 7 |
| Distance matching | −2 (−9 to 5) | 1 | −5 (−33 to 34) | −4 | −8 (−16 to 2) | −2 |
| Target weighting | −2 (−9 to 6) | 0 | 0 (−23 to 31) | −4 | −6 (−14 to 2) | −2 |

The power averages 1.07 (95% interval 0.68 to 1.46) over the nine countries. Only the United States (1.34) and Canada (1.33) are known well. With all waves together it is 1.34 (90% interval 1.26 to 1.43) at places that were on the rain study's list of new stations of the same year, 1.04 (0.67 to 1.42) at the other 2,882, and 0.78 (0.42 to 1.15) outside North America.

**Other ways to correct a test.** In a typical country leave one out was off by 7%, 35% and 11% for the three uses, whatever the sign. The combined way was off by 8%, 19% and 11%, and chance alone gives 8%, 14% and 10%. The other published ways were off by 16 to 28% at the most remote places. So there was something to correct only there.

**Single maps.** Leave one out missed by 22%, 65% and 30% (root mean square), the combined way by 12%, 21% and 19%, and chance gives 8%, 16% and 15%. These are 43 maps from five networks, and 11 maps from three networks at the most remote places.

**Ranges.** A range that covers 90% of the leave-one-out errors covered 87%, 84% and 86% of the errors at the places of use. Scaled by the stated uncertainty it covered 85%, 90% and 82%. On rain the scaling had brought all three to 88 or 89%. Here it helped only at the most remote places.

**Look-alikes** (7 countries, 98.3% intervals). New stations had 8% larger errors than old stations that lie equally remote (1 to 14%). Against old stations whose neighbours were hidden the difference was 1% (−5 to 8%). By the reading of the rain study: old remote stations are not like new ones. On rain, the three groups did not differ. Remote and hidden look-alikes also differed from each other here, by 5% (0.8 to 9.4%).

## Not announced: where the ratio falls short

A hint, not a test. Promise with the ratio against the real error at the most remote places: cooperative stations of the United States −25%, Canada −13%, airports and weather offices −17%, snow stations −12%, fire-weather stations −3%, Mexico +4%, all other countries +17%. So the shortfall comes mostly from one old network. With errors from nearby stations it shrinks to −10% there.

## Not announced: what a reader asked for

A separate Claude instance that read the draft of the paper strictly asked for these on the same day (`after_opening.py`, `c_after_checks.csv`, `c_after_places.csv`).

- **The faster growth comes mostly from the least certain tenth of the places.** Without it the power is 0.95 (90% interval 0.61 to 1.29).
- **With the variogram of the map itself** the power would be 1.43, the share 1.66 and the level −8%. The variogram chosen for the uncertainty did a little better. In the averages over countries it did not: over 16 methods and three uses the gap missed the ratio by 5% typically, and by 4% with the map's own variogram.

## A separate recount

`temperature/recount.py` shares no code with the study. Before the opening it gave the same 174 waves, stations, promises and foretold gaps. After it, it gave all three numbers and their intervals, to four decimals.

## Limits

- Nine in ten new stations are in the United States, Canada and Mexico, and more than half in the United States.
- 67% of them are among the 35,478 stations that count in the rain study, and 78% were on its list of new stations of the same year. This is a test on another quantity more than on other places.
- The gate failed on the first draw of the placebo. [Amendment 1](AMENDMENT-C1.md) says how that was settled before the opening.
