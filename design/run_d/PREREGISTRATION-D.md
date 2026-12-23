# Pre-registration D: three years of rain that we have not read

**Final version of 24 December 2026, binding.** Author: Mohammed Muzammil. Made public before any of the three years is read. From here on, every change is a public amendment.

## 1. Question

The rain study read every third year, the last one 2023. After the true errors were known, we found that one ratio says how far leave one out is off: how uncertain the map is at the hidden stations, against how uncertain it is where it will be used. That finding needs years that had no part in it.

> **Question.** In 2024, 2025 and 2026, do errors at new gauges grow with isolation as the ratio says, and is leave one out as much too hopeful at the most remote ones as it foretells?

## 2. What has been seen

- **Seen:** the results up to 2023, and the station lists of 11 December 2026. The lists are in `data_meta/`, and the code stops if others are used.
- **Not seen:** any rain of 2024, 2025 or 2026. The archive is public, so for 2024 and 2025 this rests on our word. For 2026 it does not have to: the year is not over when these rules become public. Most of its days are already in the archive, but no yearly total exists.
- **Stations.** The lists give 4,134 new stations for 2024, 4,034 for 2025 and 3,490 for 2026. More than nine in ten belong to US1, the volunteer network of the United States. The others are in the cooperative network of the United States, in Canada and in Puerto Rico. In 2023, 40% of such stations had a full year.
- **New to this study.** New stations of 2024 opened between 2021 and 2023, those of 2025 between 2022 and 2024. Stations that opened up to 2022 could already be new stations in the year 2023 of the rain study. For those that opened later, no value of any year was read.

## 3. Method

The method is not changed. Stations, map and leave one out follow the rain study with its Amendment 1 (`src/`), and the stated uncertainty follows `chosen_on_old_stations` in `explore/three_uses.py`. Cut-off years are 2020, 2021 and 2022, and the values come four years later. A place is among the most remote if it is farther from the nearest gauge than 90% of the old stations are from theirs. All waves are taken together, because nearly all stations are in one country. Variances count 3-degree cells and waves. One detail is needed for 2026: the lists end in that year, so a gauge whose last year is 2026 counts as still open, not as closed. `design/run_d/next_year.py` holds the few lines that are new. Run on 2020 and 2023, it gives the known numbers exactly.

## 4. Predictions

Two rounds, each with its own verdicts: 2024 and 2025 together now, and 2026 later.

| | Prediction | Named in advance | Holds if the 90% interval lies in |
| --- | --- | --- | --- |
| **D1, growth** | Real errors at new places grow in proportion to the stated uncertainty | Power: 1 | 0.5 to 1.5 |
| **D2, most remote** | Leave one out is too hopeful at the most remote places, by as much as the ratio foretells | Share of the foretold gap that is found: 1 | 0.5 to 1.5 |
| **D3, level** | Corrected by the ratio, leave one out is right for all new places together | Gap minus foretold gap: 0 | ±15% |

A prediction fails if its estimate lies outside this range and a wide interval excludes the named value (97.5% for D1 and D2, 95% for D3). Anything else is unclear. 15% means a factor of 1.15 either way. D1 fits one power for all networks, each with a level of its own. D2 needs 100 of the most remote stations and a foretold gap of at least 10%, otherwise it gets no verdict. These are the three predictions of the temperature study, with bands set by what past years of rain would have given.

**The gap in numbers.** From places alone, with the variograms of 2023, the ratio foretells for US1 that leave one out will be about 38% too hopeful at the most remote places in 2024, 36% in 2025 and 34% in 2026. The typical place of this kind is 33 km from the nearest gauge, and the typical hidden station is 7 km from its neighbour. If the ratio were useless, the power and the share would be 0.

**Could it fail?** The same rules on past years, with the same three regions (`next_year.py past`, `past_waves.csv`):

| Year | New stations | Most remote | Foretold | Found | D1, power | D2, share | D3, level |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2014 | 1,330 | 256 | −40% | −43% | holds, 1.12 | holds, 1.10 | holds, −1% |
| 2017 | 1,208 | 179 | −39% | −44% | holds, 1.26 | unclear, 1.16 | holds, +4% |
| 2020 | 1,579 | 207 | −39% | −39% | holds, 1.18 | holds, 0.98 | holds, +5% |
| 2023 | 1,666 | 223 | −40% | −36% | holds, 1.11 | holds, 0.87 | holds, +6% |

Any two of these years in a row, taken together, would have held on all three. If their errors had not grown with the stated uncertainty, D1 and D2 would have failed each time. One year alone, as in the round of 2026, can stay unclear. These years had a part in finding the ratio. So the table shows what the rules can detect, not that the ratio is right.

**Reported as numbers, without a verdict:** each year by itself, and stations that opened after 2022.

**How the outcome will be read**

| About the ratio | Reading, fixed now |
| --- | --- |
| D1 and D2 hold | The ratio foretells how errors grow with isolation, in years that had no part in finding it |
| One of them holds, the other is unclear or has no verdict | Supported, not settled |
| D1 fails, or D2 fails while D3 does not | The ratio fitted the years in which it was found and does not carry over to new ones |
| D2 and D3 both fail | D2 also moves with the level, so D1 alone decides. If it holds: supported, not settled |
| Anything else | No answer from this round |

| About the level | Reading, fixed now |
| --- | --- |
| D3 holds | New places are as hard to map as old ones. This says nothing for the ratio |
| D3 fails | New places differ from old ones in these years |
| D3 is unclear | No claim |

The code prints the reading, so no words are chosen after the opening.

## 5. Order of work

1. Push the final version of this file and the code, before 31 December 2026. Done with this commit.
2. Read 2024 and 2025 once. Rain of new stations goes straight to sealed files. Until the opening, no error may be reported by the age of a station.
3. Push the promises and foretold gaps, made from old stations only.
4. Open the sealed files once. Every result is reported.
5. The same for 2026, read once between 1 and 15 February 2027, when late reports are in.

## 6. What it cannot show

Nearly all of these gauges belong to one volunteer network in one country. If the predictions hold, the ratio works there in years that had no part in finding it. Other quantities and countries are the subject of the temperature study (`design/run_c/`).
