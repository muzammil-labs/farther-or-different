# Farther away, or different?

**Five map tests against stations that opened later.** A pre-registered study of yearly rain in 18 countries, 1900 to 2023.

**Status, 23 December 2026:** the five tests have made their promises, and the gate passed ([RUN-A.md](RUN-A.md)). One mismatch between text and code was fixed ([Amendment 1](AMENDMENT-1.md)). The rain at new stations is still sealed.

Maps are made from stations and used at places without stations. To say how wrong a map is there, people hide stations and predict them from the rest. Five such tests are in use, and they can disagree. Here each test first writes down the error it promises at places where stations opened later. Then the true error is opened.

![What five tests promise, on made-up rain, if new places are only farther away and if they are also harder to map](design/five_tests_two_truths.png)

To see why a test is right or wrong, every new station is also compared with old look-alikes: some that are already remote, and some whose neighbours are hidden.

![A new station, its remote twin and its hidden twin on a real map of Australian rain gauges](design/three_groups_idea.png)

| File | What it is |
| --- | --- |
| [PREREGISTRATION.md](PREREGISTRATION.md) | Question, data, rules and verdicts, fixed before the data are opened |
| [AMENDMENT-1.md](AMENDMENT-1.md) | The one change since, made before anything sealed was opened |
| [PLAN.md](PLAN.md) | How it is carried out, stage by stage |
| `src/geometry.py` | Stations, cut-off years and look-alikes, from places and dates only |
| `src/maptests.py` | The five tests |
| `src/gap.py` | The map, the comparisons, the average over countries and the verdicts |
| `src/totals.py`, `prepare.py`, `placebo.py`, `promise.py` | Stages 1 to 5, with `common.py` |
| `results/` | Counts, balance, placebo and the saved promises |
| `checks/` | Two independent recounts |
| `design/` | Design check on made-up rain, with its results |
| `tests/` | Checks for leaks, matching, weights and verdicts |

## Run the design check

```
pip install numpy pandas scipy pytest
cd data_meta
curl -O https://www.ncei.noaa.gov/pub/data/ghcn/daily/ghcnd-inventory.txt
curl -O https://www.ncei.noaa.gov/pub/data/ghcn/daily/ghcnd-stations.txt
cd ..
python -m pytest -q
python design/simulate.py --runs 200
```

NOAA updates its lists, so counts can differ slightly from the lists of 11 December 2026 used here.

## Data, licence and use of AI

Data: NOAA GHCN-Daily (Menne et al. 2012, doi 10.7289/V5D21VHZ). Code: MIT. Text and figures: CC BY 4.0. Claude (Anthropic) helped with the literature search, design, code and text, under the author's direction. The author is responsible for the content.

Mohammed Muzammil, mohdmuzammil.dev@gmail.com
