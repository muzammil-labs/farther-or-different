# Run A: record

23 December 2026. Stages 1 to 5 of `PLAN.md`. **No rainfall at a new station has been shown, averaged or used.** It is in `data/sealed/`, listed by checksum in `results/checksums.txt`.

| Stage | Result |
| --- | --- |
| 1. Yearly totals | 42 files, 4.71 GB, 355 million rain rows. 688,094 full totals of old stations in the open, 57,157 of new stations sealed |
| 2. Stations and twins | 36,133 new stations in 278 waves. 13 countries for the five tests, 11 for the look-alikes. 55% have twins of both kinds (38% of remote ones). Twins match within 0.03 standard deviations |
| 3. Tests | 18 pass. Made-up rain on these stations gives the table of section 11 within 1 point |
| 4. Placebo and gate | **Passed.** Leave one out −0.4% (95% interval −1.1 to 0.4%), remote twins 0.6% (−0.4 to 1.6%) |
| 5. Promises | Saved in `results/promises.csv`, SHA-256 `356e892c...` in `results/promises.sha256` |

Compared with leave one out, the average promise is 13% higher for leave three out, 33% for 200 km blocks, 4% for distance matching and 4% for target weighting.

## Independent checks

- `checks/recount.py` rebuilds yearly totals from the per-station files: 188 of 188 random station-years agree exactly.
- `checks/second_count.py` rebuilds stations, map and promises from the text alone. In 20 waves with five tests each, 99 of 100 promises agree within 0.1%. The last differs by 0.35%, from gauges at equal distances.

## What did not go as written

1. **Text and code differ on moves.** Section 4 removes a new station that opened within 1 km of *any* earlier station, or within 5 km of *any* that closed within a year of its opening. The code looks at stations open by T for the first, and only at the *nearest* closed one for the second. It keeps 655 stations (1.8%, or 4.2% in the US) that the text removes. In a trial copy that follows the text, 35,478 new stations remain in the same 278 waves and 13 countries, and no country's promise moves by more than 1.4%. The gate does not depend on this rule. **Fixed the same day in [Amendment 1](AMENDMENT-1.md),** before any sealed value was opened. The numbers on this page are those before the fix.
2. **Multi-day totals that overlap another amount** are left out, so that no rain is counted twice (3,368 of 1,000,862). The text does not say.
3. **Target weighting fails in one wave of a side check** (section 12.2, Canada 1941, one new station): no old station is like it. That wave should be left out for that test.

Norway's 33 matched stations balance less well (0.12 standard deviations on one measure). China has one wave with 37 new stations, and Russia has 84.
