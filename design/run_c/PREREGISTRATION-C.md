# Pre-registration C: does the ratio foretell the error of a temperature map?

**Final version of 24 December 2026, binding.** Author: Mohammed Muzammil. Made public before any temperature value is read. From here on, every change is a public amendment. Section 10 lists what changed since draft 1.

## 1. Question

On yearly rain we found, after the true errors were known, that one ratio says how far a test of a map is off: how uncertain the map is at the hidden stations, against how uncertain it is where it will be used. A finding made after the opening can be an accident of one data set.

> **Question.** For yearly mean temperature, does the error at new places grow with their isolation as the ratio says, and is it right on the whole, if every choice is made on old stations and written down before the truth is opened?

## 2. What has been seen

- **Seen:** all results on rain, and the station lists of 11 December 2026. The lists are in `data_meta/`, and the code stops if others are used. `from_the_lists.py`, `look_alikes.py` and `foretold_together.py` make every number in this section and in section 5.
- **Stations.** 40,185 stations have daily maximum and minimum temperature and a known elevation. They give 210 waves (a network and a cut-off year) with 24,376 new stations: United States 13,188, Canada 4,860, Mexico 4,000, Australia 763, Germany 626, Russia 362, Sweden 351, Finland 97, China 45, Norway 36, Brazil 33, and a few elsewhere.
- **What will be left.** On rain, 56% of the new stations and 75% of the old ones had a full year. With the same losses, drawn at random five times, 13,300 to 13,600 new stations remain in about 170 waves and 9 to 11 countries.
- **Same places, another quantity.** 72% of these new stations were also new in the same wave of the rain study. This study tests the ratio on another quantity. It is not a test on other places.
- **New and old lie alike.** Averaged over waves, the typical new station is 28 km from the nearest old one, and so is the typical old one. New stations differ in height from their neighbours about as much as old ones do (60 m in the United States, 132 m in Mexico). The exceptions are China (193 against 110 m) and Finland (32 against 24 m).
- **Not seen:** any temperature value, mean or map from these networks. One exception is known: an earlier study of electricity demand by the same author used hourly temperatures of 13 US airports from 2018 to 2024. All of them are old stations, and no map was made from them.
- **No later wave.** The next cut-off year, 2022 with the values of 2026, has no network with enough new thermometers. For rain it has 3,490 new stations (`design/run_d/`).

## 3. Data

- GHCN-Daily yearly files for the same 42 years (1900, 1903, ..., 2023), elements `TMAX` and `TMIN`.
- The synoptic reports are dropped as for rain: source flags `S` and `2` anywhere, `W` outside the United States. The archive's own notes warn that they can differ from true daily values.
- Values that failed a quality check are dropped. The spatial check is ignored, as for rain. No measurement flag leads to a drop. Values made from the highest and lowest hourly reading (flag `H`) are kept: what the maximum loses, the minimum gains, so their mean hardly changes.
- A day counts if it has both values, a month with at least 25 such days, a year with all 12 months. The map predicts the mean of the 12 monthly means of (maximum + minimum) / 2, in °C.
- A station opens in the first year that has both elements. Stations without an elevation are left out (467).

## 4. Stations, map and what is compared

**Stations.** Networks, waves, old and new stations, moved gauges and look-alikes follow the rain study with its Amendment 1. Waves of countries with fewer than 10 new stations, or with new stations in fewer than 5 cells of 3 by 3 degrees, are left out. On rain the limit was 20 stations.

**Map.** Kriging of what a simple trend leaves over: a plane in latitude and longitude plus a straight line on elevation, fitted by least squares to the old stations. Temperature falls with height and towards the poles, and nobody would map it without that. For every hidden station the trend is fitted without the stations that its test hides (`temperature/src/trend.py`). The variogram is chosen once per wave as for rain: smallest leave-one-out error among ranges of 50, 150 and 450 km and nugget shares of 0.1, 0.3 and 0.6, on up to 200 old stations.

**Uncertainty.** The kriging uncertainty of the map's own weights. The uncertainty of the trend is not counted. Its variogram is chosen separately, on old stations only, with `chosen_on_old_stations`: ranges of 50 to 4,050 km and nugget shares of 0.001 to 0.8, the best log score for the errors of old stations with 1 to 20 of them hidden together.

**What is compared.** The error that leave one out promises, and the real error at new stations: at all of them, and at the most remote ones. A new station is among the most remote if it is farther from the nearest old one than 90% of the old stations are from theirs. All waves are taken together, each with the weight of its new stations. Variances count 3-degree cells and waves (`two_way`).

## 5. Written down before the opening

For every wave, use and test: the promise, the mean uncertainty at the hidden stations, and the mean uncertainty at the places of use. From these follows the **foretold gap** of leave one out for all waves together: ln(sum of promises / sum of promises times uncertainty at the places over uncertainty at the hidden stations). All of it goes into a file with a checksum, which is pushed before the seal is opened. The seal cannot be opened without it.

Places alone already bound the foretold gaps. With all waves together, leave one out is foretold to be 1% too hopeful for all new places (1 to 3%) and 24% too hopeful at the most remote ones (4 to 39%). The brackets span 16 variograms, from rough to smooth fields. With 2 of the 16 the gap at the most remote places would be below 10%, and C2 would get no verdict.

The table gives averages over countries for all five tests, in percent: the median, with the lowest and highest in brackets.

| Test | Where stations opened later | Most remote | Gauged area |
| --- | --- | --- | --- |
| Leave one out | 0 (0 to 0) | −21 (−34 to −3) | 0 (−1 to 1) |
| Leave three out | 10 (−1 to 21) | −14 (−20 to −3) | 11 (−2 to 21) |
| 200 km blocks | 14 (1 to 33) | −6 (−11 to −2) | 15 (0 to 32) |
| Distance matching | 2 (0 to 5) | −3 (−5 to −2) | 3 (−1 to 6) |
| Target weighting | 0 (−1 to 0) | −5 (−7 to −1) | 0 (−1 to 0) |

So temperature should not simply repeat rain. On rain, leave one out was 13% too hopeful for the gauged area. Here it should be right, because old thermometers lie about as far from each other as that area lies from them. At the most remote places it should be too hopeful by a fifth to a quarter.

## 6. Predictions

| | Prediction | Named in advance | Band |
| --- | --- | --- | --- |
| **C1, growth** | Real errors at new places grow with the stated uncertainty to the power 1. One power for all countries, each with a level of its own | Power: 1 | ±0.5 |
| **C2, most remote** | Leave one out is as much too hopeful at the most remote places as the ratio foretells | Share of the foretold gap that is found: 1 | ±0.6 |
| **C3, level** | Corrected by the ratio, leave one out is right for all new places together | Gap minus foretold gap: 0 | ±10% |

- **Holds:** the 90% interval lies inside the band.
- **Fails:** the estimate lies outside the band, and a wide interval excludes the named value (97.5% for C1 and C2, 95% for C3).
- **Unclear:** anything else.
- **No verdict:** fewer than 1,000 new stations, for C2 fewer than 100 of the most remote ones or a foretold gap below 10%.

10% means a factor of 1.1 either way. **C1 and C2 test the ratio.** If it is useless, the power and the share are 0. C3 tests whether new places are on the whole as hard to map as old ones. It would hold even if the ratio were useless, because old and new thermometers are equally isolated.

### Rehearsal

Before any temperature is read, `temperature/rehearse.py` plays the study on made-up temperature at the real station places: 200 worlds of one kind and 50 each of two harder kinds. All maps there share one variogram, where the real run chooses one for each wave. In three test worlds that moved C1 and C2 by at most 0.06 and C3 by at most 0.4%. Between worlds they vary by 0.22, 0.30 and 5%. Countries differ in them as they did on rain, by 7% in the level of the gaps and by 0.22 in the power. Four random draws decide which stations have a full year. The bands follow a fixed rule. Each is the narrowest that holds in at least 80% of the worlds in which the prediction is true (of ±0.3, 0.4, 0.5, 0.6 and 0.75, or ±10, 12.5, 15 and 20%). A prediction counts only if it then holds in at most 10% of the worlds that it has to rule out: a useless ratio for C1 and C2, and new places that are 15% harder to map for C3.

How often each prediction holds, in percent of the worlds. Where it is false, the share of worlds in which it fails is in brackets.

| Made-up truth | C1, growth | C2, most remote | C3, level |
| --- | --- | --- | --- |
| Everything is as predicted | 92 | 80 | 88 |
| The same, with smoother fields than the map assumes | 90 | 74 | 84 |
| The same, with an uneven effect of height | 92 | 88 | 90 |
| The ratio is useless: errors do not grow with uncertainty | 0 (99.5) | 1 (90) | 87 |
| The ratio is half as strong | 22 (58) | 42 (35) | 88 |
| New places are 15% harder to map | 92 | 37 (41) | 9 (85) |

So a useless ratio is caught, and a ratio of half the strength often is not. C2 also moves with the level. If C3 fails, C1 alone speaks for the growth.

**What the rehearsal changed.** Draft 2 averaged over countries. That cannot give an answer here, because about ten countries are too few: in worlds where everything is as predicted, the main prediction of draft 2 would have held in only 22% of the cases at ±10%, and the power in 46% at ±0.5. So all waves are taken together.

**On rain** all three would have held (`temperature/on_rain.py`): power 1.03 (90% interval 0.95 to 1.11), share 0.99 (0.76 to 1.23), level −1.2% (−3.7 to +1.3%). Leave one out was foretold to be 31.4% too hopeful at the most remote places, and it was 31.3%.

**Reported without a verdict:** the five tests of the rain study for three uses of a map, country by country; look-alikes; the power by country, outside North America, and at places that were and were not new stations in the rain study; ranges; single maps; and other published ways to correct a test.

## 7. How the outcome will be read

| About the ratio | Reading, fixed now |
| --- | --- |
| C1 and C2 hold | The ratio foretells how errors grow with isolation for a second quantity, on largely the same places |
| One of them holds, the other is unclear or has no verdict | Supported, not settled |
| C1 fails, or C2 fails while C3 does not | The ratio does not carry over to temperature |
| C2 and C3 both fail | C2 also moves with the level, so C1 alone decides. If it holds: supported, not settled |
| Anything else | No answer. The networks are too thin |

| About the level | Reading, fixed now |
| --- | --- |
| C3 holds | New places are as hard to map as old ones. This says nothing for the ratio |
| C3 fails | New places differ from old ones for temperature. The look-alikes show whether their surroundings explain it |
| C3 is unclear | No claim |

`verdicts.py` prints the reading, so no words are chosen after the opening. In the made-up worlds of section 6 the readings about the ratio came out this often, in percent (`temperature/rehearse.py readings`):

| Made-up truth | Foretells the growth | Supported, not settled | Does not carry over | No answer |
| --- | --- | --- | --- | --- |
| Everything is as predicted | 78.5 | 15 | 2 | 4.5 |
| The same, with smoother fields than the map assumes | 68 | 28 | 2 | 2 |
| The same, with an uneven effect of height | 86 | 8 | 2 | 4 |
| New places are 15% harder to map | 35.5 | 57 | 2 | 5.5 |
| The ratio is half as strong | 17.5 | 16 | 58.5 | 8 |
| The ratio is useless | 0 | 0 | 99.5 | 0.5 |

## 8. Placebo, gate and order of work

A random fifth of the old stations is played as new, as for rain. The seal is opened only if leave one out promises their error, and remote look-alikes share it, with 95% intervals that include zero or gaps below 2%. In made-up worlds a sound method passed in 299 of 300 cases (`temperature/rehearse_gate.py`). If the gate fails, the method is repaired on old stations only, and the change is published as an amendment. If two repairs fail, the study stops and says so.

1. Write the code (`PLAN-C.md`), test it on made-up files, rehearse, and settle the bands. Done, see section 6.
2. Push the final version of this file and the code. Done with this commit.
3. Read the yearly files (`temperature/src/totals.py`). Values of new stations go straight to sealed files. Three years later the same stations count as old, and their later values are in the open, as for rain. Until the opening, no error may be reported by the age of a station.
4. Choose stations, run the placebo, save promises and foretold gaps with a checksum (`prepare.py`, `placebo.py`, `promise.py`, `explore/targets.py`, `foretold.py`), and push them after the author's yes.
5. Open the seal once (`src/main.py --open`). `verdicts.py` prints all three verdicts. Every result is reported.

## 9. Known risks

- **Mostly North America.** Nine in ten new stations are in the United States, Canada and Mexico. The verdicts speak mainly for them.
- **Stations' own errors.** Changes in the hour of reading and city warming add errors that no map can foresee. They raise the error at hidden and new stations alike, and act like a nugget.
- **Uneven height effect.** Temperature does not fall with height at the same rate everywhere. The stated uncertainty knows distances, not heights. Where new stations differ from their neighbours in height more than old ones do, as in China, the ratio can fail for that reason. One kind of made-up world has this fault.
- **Errors in °C** do not grow with the mean, so no logarithm is taken.
- **A thin seal.** The pattern of mean temperature hardly changes from year to year. So the later, open values of a sealed station would let someone guess its error before the opening. The order protects the study, not the seal alone: rules, bands and code are public before any value is read, and after that every change is a public amendment.

## 10. Changes since draft 1

Draft 1 is in the public history of 23 December 2026. No temperature value had been read for any draft. In between, the station lists were looked at more closely, an independent reviewer read draft 2, and the study was rehearsed on made-up temperature.

- **The predictions were rebuilt.** The reviewer showed that the main prediction could hardly fail: in six of its ten cases the ratio foretells almost nothing, so it tested the level and not the ratio. Growth now comes first, with a prediction for the most remote places that a useless ratio would fail. Predictions that repeated others lost their verdict.
- **All waves are taken together,** because the rehearsal showed that averages over about ten countries would mostly stay unclear.
- **One rule replaces several,** and the bands come from the rehearsal, which has worlds in which the ratio is useless.
- "Only the level is confirmed" now has a reading of its own.
- The trend has latitude and longitude as well as elevation.
- A country needs 10 new stations, not 20. Places alone show that few countries keep 20.
- A fresh reader checked draft 3 against the code. After that the readings in section 7 no longer overlap, the station lists are fixed, and the limits of the seal are named.
- `verdicts_on_rain.py` in this folder belongs to draft 2. `temperature/on_rain.py` replaces it.
