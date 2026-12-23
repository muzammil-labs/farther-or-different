# Run B: record

23 December 2026. Stages 6 to 8 of `PLAN.md`. The sealed files were opened once, at 17:32:21 IST, with the code of commit `934e043`. That commit was public before the opening, and the five promises had been public since 17:19:58 IST.

## Main outcomes

**Promised error against real error at 35,478 new stations.** Average over 13 countries, which hold 35,444 of them.

| Test | Gap | 99% interval | Verdict | Spread between countries | One more country |
| --- | --- | --- | --- | --- | --- |
| Leave one out | −3.4% | −9.7% to +3.3% | Right within 10% | 6% | −21% to +19% |
| Leave three out | +9.5% | +3.0% to +16.5% | Too gloomy | 5% | −9% to +31% |
| 200 km blocks | +29.6% | +13.5% to +48.1% | Too gloomy | 14% | −17% to +103% |
| Distance matching | +0.1% | −7.0% to +7.8% | Right within 10% | 7% | −21% to +26% |
| Target weighting | −0.3% | −6.9% to +6.9% | Right within 10% | 6% | −19% to +23% |

**The look-alikes.** Average over 11 countries.

| Pair | Gap | 98.3% interval | Verdict | Spread between countries | One more country |
| --- | --- | --- | --- | --- | --- |
| New vs remote twins | +2.0% | −2.8% to +7.0% | Same | 4% | −10% to +15% |
| New vs hidden twins | 0.0% | −4.7% to +5.0% | Same | 4% | −11% to +12% |
| Remote vs hidden twins | −2.7% | −5.9% to +0.7% | Same | 2% | −8% to +3% |

All three pairs are the same. By section 8 the reading is: **new places are only farther away.**

## Secondary results (section 12)

These carry no verdict. Intervals: 99% for tests, 98.3% for pairs.

**Tests**

| | Leave one out | Leave three out | 200 km blocks | Distance matching | Target weighting | Countries |
| --- | --- | --- | --- | --- | --- | --- |
| Remote new stations only | −28% (−43% to −9%) | −19% (−35% to +1%) | −2% (−20% to +20%) | −4% (−22% to +18%) | −2% (−13% to +10%) | 11 |
| New gauges at old places | +5% (−16% to +31%) | +20% (−7% to +54%) | +55% (+7% to +125%) | +10% (−12% to +37%) | +7% (−17% to +36%) | 7 |
| Year 1 to 3 after opening | −2% (−10% to +7%) | +11% (+2% to +21%) | +31% (+11% to +53%) | +2% (−6% to +11%) | +2% (−5% to +9%) | 13 |
| Same stations 3 years on | −3% (−10% to +5%) | +9% (0% to +20%) | +27% (+6% to +53%) | +1% (−5% to +8%) | 0% (−4% to +5%) | 13 |
| Same stations 6 years on | −5% (−14% to +5%) | +7% (−4% to +19%) | +25% (+4% to +51%) | −1% (−9% to +8%) | −2% (−9% to +6%) | 13 |
| Kriging with a trend on elevation | −4% (−11% to +3%) | +8% (+2% to +15%) | +27% (+9% to +47%) | −1% (−8% to +7%) | −1% (−7% to +5%) | 13 |

**Look-alikes**

| | New vs remote | New vs hidden | Remote vs hidden | Countries |
| --- | --- | --- | --- | --- |
| Remote new stations only | +1% (−7% to +10%) | +2% (−7% to +12%) | −3% (−20% to +17%) | 9 |
| New gauges at old places | +1% (−18% to +24%) | −2% (−16% to +13%) | −3% (−11% to +6%) | 6 |
| Year 1 to 3 after opening | +2% (−3% to +7%) | −2% (−7% to +3%) | −3% (−7% to +1%) | 11 |
| Same stations 3 years on | +2% (−1% to +6%) | +1% (−3% to +5%) | −4% (−12% to +6%) | 11 |
| Same stations 6 years on | +4% (−2% to +10%) | −1% (−10% to +9%) | −2% (−10% to +7%) | 11 |
| Twins from anywhere in the network | 0% (−5% to +6%) | −3% (−8% to +3%) | −3% (−7% to +2%) | 12 |
| Twins within 200 m of elevation | 0% (−5% to +5%) | −2% (−7% to +3%) | −2% (−6% to +2%) | 11 |
| Kriging with a trend on elevation | +2% (−3% to +8%) | +1% (−3% to +4%) | −3% (−6% to 0%) | 11 |

**Block size:** 100 km blocks +15% (+4% to +27%); 200 km blocks +30% (+13% to +48%); 400 km blocks +48% (+22% to +79%).

**Random forest:** ten random folds −2% (−9% to +4%); ten folds of blocks +29% (+11% to +49%). 13 countries.

**New stations without twins:** 16,101. Most lie under 5 km or over 50 km from the nearest open station:

| Nearest open station | With twins | Mean error | Without twins | Mean error |
| --- | --- | --- | --- | --- |
| Under 5 km | 654 | 0.086 | 3,428 | 0.097 |
| 5-10 km | 3,784 | 0.103 | 2,875 | 0.121 |
| 10-20 km | 7,542 | 0.117 | 3,015 | 0.152 |
| 20-50 km | 6,643 | 0.140 | 3,482 | 0.186 |
| Over 50 km | 754 | 0.176 | 3,301 | 0.245 |

Errors are in log units, so 0.1 is about 10% of the yearly rain.

## Robustness (section 13)

A verdict is shown only where it differs from the main one.

**Tests**

| | Leave one out | Leave three out | 200 km blocks | Distance matching | Target weighting | Countries |
| --- | --- | --- | --- | --- | --- | --- |
| Rain in mm, not logs | −7% (−14% to +1%), **unclear** | +6% (−2% to +15%), **unclear** | +29% (+15% to +45%) | −4% (−11% to +4%) | −4% (−10% to +2%) | 13 |
| Spatial check obeyed | −3% (−10% to +3%) | +10% (+3% to +16%) | +30% (+14% to +48%) | 0% (−7% to +8%) | 0% (−7% to +7%) | 13 |
| Long-record checks ignored | −3% (−10% to +3%) | +10% (+3% to +17%) | +30% (+14% to +48%) | 0% (−7% to +8%) | 0% (−7% to +7%) | 13 |
| 330 days | −4% (−9% to +2%) | +8% (+2% to +15%) | +28% (+12% to +47%) | −1% (−7% to +6%) | −1% (−7% to +5%) | 13 |
| 360 days | −3% (−9% to +3%) | +10% (+4% to +17%) | +31% (+18% to +47%) | +1% (−7% to +8%) | 0% (−7% to +8%) | 13 |
| All operators as one network | −2% (−7% to +5%) | +11% (+4% to +19%) | +32% (+14% to +52%) | +2% (−5% to +9%) | +1% (−6% to +7%) | 13 |
| RMSE instead of mean error | −3% (−11% to +5%) | +10% (+3% to +17%) | +29% (+15% to +44%) | +1% (−7% to +9%) | +1% (−8% to +9%) | 13 |
| Waves from 1956 only | −4% (−9% to +2%) | +10% (+3% to +17%) | +40% (+25% to +57%) | 0% (−6% to +6%) | −1% (−7% to +5%) | 10 |

**Look-alikes**

| | New vs remote | New vs hidden | Remote vs hidden | Countries |
| --- | --- | --- | --- | --- |
| Rain in mm, not logs | +6% (0% to +11%), **different by less than 10%** | −1% (−4% to +2%) | −6% (−11% to −1%), **different** | 11 |
| Spatial check obeyed | +2% (−3% to +7%) | 0% (−5% to +5%) | −3% (−6% to +1%) | 11 |
| Long-record checks ignored | +2% (−3% to +7%) | 0% (−5% to +5%) | −3% (−6% to +1%) | 11 |
| 330 days | +3% (−2% to +8%) | +1% (−5% to +8%) | −1% (−9% to +7%) | 11 |
| 360 days | +2% (−2% to +7%) | −1% (−7% to +5%) | −3% (−7% to +2%) | 11 |
| Calipers halved | −3% (−19% to +16%), **unclear** | −9% (−23% to +6%), **unclear** | −6% (−10% to −2%), **different by less than 10%** | 10 |
| All operators as one network | +2% (−3% to +7%) | 0% (−5% to +5%) | −2% (−5% to 0%) | 11 |
| RMSE instead of mean error | +3% (−4% to +10%) | −1% (−8% to +6%) | −3% (−7% to +2%) | 11 |
| Waves from 1956 only | +1% (−7% to +8%) | −5% (−16% to +8%), **unclear** | −4% (−10% to +3%) | 10 |

**Leaving out one country at a time** changes these verdicts: remote vs hidden without FI, different by less than 10% (−3%, −6% to 0%); remote vs hidden without GM, different by less than 10% (−3%, −5% to 0%).

## Figures

| File | What it shows |
| --- | --- |
| `figures/figure_1_promise_against_truth.png` | The five tests, average over countries |
| `figures/figure_2_by_country.png` | The same by country |
| `figures/figure_3_three_groups.png` | A new station and its two look-alikes, and the three gaps |
| `figures/figure_4_gauge_and_age.png` | New gauge or new place, and the same stations some years on |

## Independent checks

- `checks/third_count.py` calculates the main outcomes again with separate code: 8 of 8 verdicts agree, and every mean and limit within 0.001 points. In 25 random waves it rebuilds the real error from the rain totals, within 0.001%.
- The code of stages 6 and 7 was rehearsed on made-up rain with known answers, and tested against direct calculations, before anything was opened.

## What did not go as written

1. **Target weighting** had no weights in one wave of the new gauges at old places and in one wave of the remote new stations, each with one new station. Both were left out for that test, as Amendment 1 says.
2. **The code of stages 6 and 7** was written, rehearsed and made public after the promises and before the opening. The plan did not ask for the rehearsal.

Nothing was changed after the opening.
