# Pre-registration C: does the rule hold for temperature?

**DRAFT 1 of 23 December 2026, public but not binding.** Author: Mohammed Muzammil. The binding version will be a later commit named "Pre-registration C, final", pushed before any temperature value is read.

## 1. Question

On yearly rain we found, after the true errors were known, that on average every test of a map is wrong by the same rule: by the factor between the uncertainty that the map states at the hidden stations and at the places where it is used. A finding made after the opening can be an accident of one data set.

> **Question.** Does the rule hold for yearly mean temperature, with every choice made on old stations?

## 2. What has been seen

- **Seen:** all results on rain. From the station lists: 40,673 stations with daily maximum and minimum temperature, 210 waves, 24,366 new stations, and 11 countries with enough of them (United States, Canada, Mexico, Australia, Germany, Russia, Sweden, Finland, China, Norway, Brazil).
- **Not seen:** any temperature value, mean or map from these networks.

## 3. Data

- GHCN-Daily yearly files for the same 42 years (1900, 1903, ..., 2023), elements `TMAX` and `TMIN`.
- Values that failed a quality check are dropped. The spatial check is ignored, as for rain. The two collections of synoptic reports (source flags `S` and `2`) are dropped, as for rain.
- A day counts if it has both values, a month with at least 25 such days, a year with all 12 months.
- The map predicts the mean of the 12 monthly means of (maximum + minimum) / 2, in °C.

## 4. Stations and map

Networks, waves, old and new stations, moved gauges and look-alikes follow the rain study, with its Amendment 1. The opening year is the first year with both elements.

The map is kriging of what a straight line on elevation leaves over (`trend_errors` in `src/secondary.py`), because temperature falls with height. Its variogram is chosen once per wave as for rain: smallest leave-one-out error among ranges of 50, 150 and 450 km and nugget shares of 0.1, 0.3 and 0.6, on up to 200 old stations.

The variogram behind the stated uncertainty is chosen separately, on old stations only, with `chosen_on_old_stations` in `explore/three_uses.py`: ranges of 50 to 4,050 km and nugget shares of 0.001 to 0.8, the best log score for the errors of old stations with 1 to 20 of them hidden together. It is fixed and saved with the promises, before the opening.

## 5. Predictions, fixed now

The five tests are those of the rain study. The three uses of the map are where stations opened later, the most remote of these places, and the whole gauged area within reach of the new stations (`explore/targets.py`). Intervals count differences between waves (`two_way` in `explore/three_uses.py`).

| | Prediction | Holds if | Fails if |
| --- | --- | --- | --- |
| **C1, main** | The rule: gap = ln(uncertainty at the hidden stations / uncertainty at the places of use), for the five tests, where stations opened later and over the whole gauged area | In all 10 cases the 90% interval of gap minus rule lies inside ±ln 1.1 | In any case the 99.5% interval excludes zero and the miss is over 10% |
| **C2** | At new places the real error grows in proportion to the stated uncertainty (`new_stations` in `explore/variograms.py`) | The 95% interval of the power lies between 0.7 and 1.3, and at equal uncertainty the real error is within 10% of leave-one-out's promise | The interval of the power excludes 1, or the level is off by more than 10% with an interval that excludes zero |
| **C3** | Where stations opened later, leave-one-out, distance matching and target weighting are right within 10%, groups of three and 200 km blocks too gloomy | All five verdicts come out | Fewer than four do |
| **C4** | New places have the same error as old look-alikes | All three pairs of look-alikes are the same | Any pair is different by more than 10% |
| **C5** | Ranges for 90% from leave-one-out errors, scaled by stated uncertainty, hold for 85 to 95% of the places in all three uses. Plain ones hold for less than 85% at the most remote places | Both | Either is missed by more than 5 points |
| **C6** | The combined way (`ratio, 30 nearest` in `explore/other_rules.py`: errors of the 30 nearest hidden stations, carried by the stated uncertainty) is right within 10% on average for all three uses | All three 90% intervals lie inside ±ln 1.1 | Any 99% interval excludes zero |
| **C7** | Single maps of the whole gauged area, with at least 100 new stations: the combined way misses less than leave-one-out (root mean square, `single` in `explore/other_rules.py`) | It does, and the 95% interval of the difference, leaving out one network at a time, excludes zero | It misses more |
| **C8** | Against the best published way: at the most remote places the errors of the 8 nearest hidden stations alone are too hopeful, and the combined way is not | The 99% interval of the first lies below zero, and the 90% interval of the second inside ±ln 1.1 | The 99% interval of the combined way excludes zero, or the 90% interval of the 8 nearest lies inside ±ln 1.1 |

On rain, all eight would have come out as "holds": the largest 90% limit of C1 was 8.6%, the power in C2 was 1.03 (0.82 to 1.24), the 90% limits of C6 reached 7.4%, in C7 the combined way missed by 16 points less (5 to 26), and in C8 the 8 nearest errors were 15% too hopeful (−25 to −5%). At the most remote places the intervals of C1 were too wide for a verdict on rain (up to ±13%), so the rule is reported there without one. On single maps the combined way did no better than the nearest errors on rain, so no gain over them is predicted there.

**Power first.** The rehearsal in section 7 shows how often a true rule would be called right. If C1 comes out right in fewer than 80% of the made-up worlds, its margin is widened before this file is pushed, and the reason is written here.

Anything between "holds" and "fails" is called unclear. Every result is reported.

## 6. Placebo and gate

As for rain: a random fifth of the old stations is played as new. The seal is opened only if leave-one-out promises their error with a 95% interval that includes zero, or misses it by less than 2%.

## 7. Order of work

1. Adapt stage 1 to temperature. Test it on made-up files. Rehearse everything with made-up temperature on the real station maps, and write here how often each prediction would hold if it is true, and if new places were 15% harder.
2. Push this file and the code.
3. Read the yearly files. Values of new stations go straight to sealed files.
4. Choose stations and look-alikes, run the placebo, save all promises with a checksum, push them.
5. Open the seal once. Report every result.

## 8. Known risks

- Temperature networks are thinner than rain networks. Norway (36 new stations) and Brazil (33) may drop out. If fewer than 10 countries qualify, the minimum becomes 10 new stations per country, decided from counts alone.
- Changes in the hour of reading and city warming add station errors that no map can predict. They raise the error at hidden and new stations alike.
- Errors in °C do not grow with the mean, so no logarithm is taken.
