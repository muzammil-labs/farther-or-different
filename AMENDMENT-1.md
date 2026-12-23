# Amendment 1: moved gauges

**Date:** 23 December 2026, 17:06 IST. **No rainfall at a new station had been opened, shown, averaged or used.** It is sealed in the files listed in `results/checksums.txt`, unchanged since 16:35 IST that day.

## Reason

Section 4 of the pre-registration removes a new station that opened within 1 km of any earlier station of its network, or within 5 km of one that closed within a year of its opening. The code was narrower. For the first rule it looked only at stations open by the cut-off year T. For the second it looked only at the nearest closed one. A second program, written from the text alone, found this after Run A.

## Change

`split_wave` in `src/geometry.py` now follows the text. The text of the pre-registration does not change. The same reading holds for new gauges at old places (section 12.2).

Stages 2 to 5 were done again. Stage 1 is not affected.

## Effect, seen on places, dates and old stations only

| | Run A | After the amendment |
| --- | --- | --- |
| New stations | 36,133 | 35,478 |
| Waves | 278 | 278 |
| Countries for the tests, for the look-alikes | 13, 11 | 13, 11 |
| New gauges at old places | 1,909 | 2,270 |
| Largest imbalance between twins and new stations | 0.029 SD | 0.029 SD |

RESULTS

## Two details the text leaves open, settled now

1. **Multi-day totals.** One that overlaps a daily amount or another multi-day total is left out, so that no rain is counted twice (3,368 of 1,000,862).
2. **Target weighting.** If no old station of a wave is like the target on both measures, no weights exist. That wave is then left out for this test. It happens only in small side checks.
