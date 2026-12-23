# Farther away, or different?

**Five map tests against stations that opened later.** A pre-registered study of yearly rain, 1900 to 2023, at 35,478 new stations in 15 countries. Thirteen have enough stations to count.

**Status, 23 December 2026:** the true errors have been opened once ([RUN-B.md](RUN-B.md)). Where stations opened later, leave one out, distance matching and target weighting were right within 10%. Leave three out promised 10% too much and 200 km blocks 30% too much. The 55% of new places that have old look-alikes in the same surroundings had the same error as these. One mismatch between text and code was fixed before the opening ([Amendment 1](AMENDMENT-1.md)).

**After the opening** ([EXPLORE.md](EXPLORE.md), exploratory): which test is right depends on where the map is used. On average, one ratio says so in advance: how uncertain the map says it is at the hidden stations, compared with the places of use. A paper is in preparation. Nothing here is peer reviewed.

**Tested on years not read before** ([RESULTS-D.md](design/run_d/RESULTS-D.md)): the ratio was found after the opening, so its rules were made public before the rain of 2024 and 2025 was read. At the most remote places leave one out was foretold to be 39% too hopeful, and it was 42%. All three predictions held. Errors grew faster than the ratio says (power 1.31 instead of 1), and nearly all of these gauges are in the United States.

**Tested on temperature** ([RESULTS-C.md](design/run_c/RESULTS-C.md)): again with rules and promises made public first, at 12,969 new stations. One of three predictions held, and two stayed unclear. The ratio foretold a gap of 22% at the most remote places, and 31% was found. So for temperature it is supported, but not settled.

Maps are made from stations and used at places without stations. To say how wrong a map is there, people hide stations and predict them from the rest. Five such tests are in use, and they can disagree. Here each test first writes down the error it promises at places where stations opened later. Then the true error is opened.

![What five tests promise against the real error, for three uses of the map](figures/paper_1_three_uses.png)

Before the data were opened, made-up rain showed that the answer could have gone either way:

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
| [RUN-A.md](RUN-A.md), [RUN-B.md](RUN-B.md) | What was found, step by step |
| `src/main.py`, `secondary.py`, `figures.py` | Stages 6 to 8, with `opened.py` |
| `results/` | Counts, balance, placebo, the saved promises and all results |
| `checks/` | Three recounts, written apart from the main code |
| [EXPLORE.md](EXPLORE.md), `explore/` | Everything done after the opening, with its code |
| [`tool/map_error.py`](tool/map_error.py) | One file: how wrong is your station map where you will use it? |
| [`design/run_c/`](design/run_c/RESULTS-C.md), `temperature/` | A pre-registered test of the ratio on yearly temperature, with [one amendment](design/run_c/AMENDMENT-C1.md): supported, not settled. 22% foretold, 31% found |
| [`design/run_d/`](design/run_d/RESULTS-D.md) | A pre-registered test on rain that nobody in this study had read. In 2024 and 2025 the ratio held: 39% foretold, 42% found. 2026 follows in February 2027 |
| `design/` | Design check on made-up rain, with its results |
| `data_meta/` | NOAA's station lists of 11 December 2026, and its notes on the files |
| `tests/` | Checks for leaks, matching, weights and verdicts |

## Use the tool

```
python tool/map_error.py tool/example/stations.csv tool/example/places.csv --log 10
```

The first file has columns lon, lat, value. The second has lon, lat: the places where you will use the map. It prints what each way of hiding stations promises, corrects it for these places, and writes the error to expect at each of them. The example is Mexico in 1978: rain at 2,251 stations open by 1974, and 212 places where stations opened in the next three years. Hiding 1 to 20 stations promises errors from 0.20 to 0.32. After the correction all eight promises are 0.20 to 0.21, and the error found was 0.22. The method is exploratory. It needs at least 37 stations and works best with 200 or more.

## Run the design check

```
pip install -r requirements.txt
gunzip -k data_meta/*.gz
python -m pytest -q
python -m pytest -q temperature/tests
python design/simulate.py --runs 200
```

The station lists are those of 11 December 2026. NOAA updates them every day, so the ones used here are part of the repository.

## Data, licence and use of AI

Data: NOAA GHCN-Daily (Menne et al. 2012, doi 10.7289/V5D21VHZ). Code: MIT. Text and figures: CC BY 4.0. Claude (Anthropic) helped with the literature search, design, code and text, under the author's direction. The author is responsible for the content.

Mohammed Muzammil, mohdmuzammil.dev@gmail.com
