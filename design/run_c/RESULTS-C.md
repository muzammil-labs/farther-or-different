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
- **New stations were harder than old ones.** At the same stated uncertainty their errors were 8% larger. On rain this was not so.

## Promises that were saved before the opening, without a verdict

All waves together, promise against the real error, with 90% intervals (`temperature/explore/after_opening.py`):

| | Most remote | All new places |
| --- | --- | --- |
| Leave one out as it is | −31% (−40 to −21) | −9% (−13 to −5) |
| Leave one out with the ratio | −12% (−20 to −3) | −7% (−11 to −3) |
| Combined way: errors of the 30 nearest hidden stations, with the ratio | −7% (−15 to +1) | −5% (−9 to −1) |

## Averages over countries, without a verdict

Here every country counts the same, and the United States does not decide. Five methods, 99% intervals: leave one out −5% (−12 to +3), leave three out +3% (−6 to +13), 200 km blocks +6% (−2 to +15), distance matching −3% (−10 to +5), target weighting −2% (−9 to +6).

The power averages 1.07 (95% interval 0.68 to 1.46) over the nine countries. Only the United States (1.34) and Canada (1.33) are known well.

**Look-alikes** (7 countries, 98.3% intervals). New stations had 8% larger errors than old stations that lie equally remote (1 to 14%). Against old stations whose neighbours were hidden the difference was 1% (−5 to 8%). By the reading of the rain study: old remote stations are not like new ones. On rain, the three groups did not differ.

## Not announced: where the ratio falls short

A hint, not a test. Promise with the ratio against the real error at the most remote places: cooperative stations of the United States −25%, Canada −13%, airports and weather offices −17%, snow stations −12%, fire-weather stations −3%, Mexico +4%, all other countries +17%. So the shortfall comes mostly from one old network. With errors from nearby stations it shrinks to −10% there.

## A separate recount

`temperature/recount.py` shares no code with the study. Before the opening it gave the same 174 waves, stations, promises and foretold gaps. After it, it gave all three numbers and their intervals, to four decimals.

## Limits

- Nine in ten new stations are in the United States, Canada and Mexico, and more than half in the United States.
- 78% of them were also new stations in the rain study. This is a test on another quantity, not on other places.
- The gate failed on the first draw of the placebo. [Amendment 1](AMENDMENT-C1.md) says how that was settled before the opening.
