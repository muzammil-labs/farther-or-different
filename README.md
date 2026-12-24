# Farther away, or different?

**Five map tests against stations that opened later.** A pre-registered study of yearly rain, 1900 to 2023, at 35,478 new stations in 15 countries. Thirteen have enough stations to count.

**Status, 23 December 2026:** the true errors have been opened once ([RUN-B.md](RUN-B.md)). Where stations opened later, leave one out, distance matching and target weighting were right within 10%. Leave three out promised 10% too much and 200 km blocks 30% too much. The 55% of new places that have old look-alikes in the same surroundings had the same error as these. One mismatch between text and code was fixed before the opening ([Amendment 1](AMENDMENT-1.md)).

**After the opening** ([EXPLORE.md](EXPLORE.md), exploratory): which test is right depends on where the map is used. On average, one ratio says so in advance: how uncertain the map says it is at the hidden stations, compared with the places of use. A paper is in preparation. Nothing here is peer reviewed.

**Tested on years not read before** ([RESULTS-D.md](design/run_d/RESULTS-D.md)): the ratio was found after the opening, so its rules were made public before the rain of 2024 and 2025 was read. At the most remote places leave one out was foretold to be 39% too hopeful, and it was 42%. All three predictions held. Errors grew faster than the ratio says (power 1.31 instead of 1), and nearly all of these gauges are in the United States.

**Tested on temperature** ([RESULTS-C.md](design/run_c/RESULTS-C.md)): again with rules and promises made public first, at 12,969 new stations. One of three predictions held, and two stayed unclear. The ratio foretold a gap of 22% at the most remote places, and 31% was found. So for temperature it is supported, but not settled.

**A third trial, with the rules public first: small and clustered samples** ([rules](clustered/PREREGISTRATION-F.md), [results](clustered/RESULTS-F.md)). Maps are made from only 100 stations of a network and checked at all others. In 14 rain years that the study had not read, leave one out divided by its ratio was 2 to 5% too low on average, with random stations, moderate and strong clusters, or half of the network empty. As it is, it was 11 to 44% too low. The same maps from the 100 oldest stations of each network, tried in no year before, gave −5% with the ratio and −15% without, over 18 countries. All 14 verdicts held. For the oldest stations two published ways came closer, and for one map every promise is rough.

**A fourth trial, on temperature** ([rules](clustered/PREREGISTRATION-G.md), [results](clustered/RESULTS-G.md)): the same five kinds of sample for yearly mean temperature, again with the rules and the code public first. For random, moderate and strong samples, leave one out was 5, 8 and 25% too low, and −1, 0 and +2% off once divided by its ratio. With half of the network empty, 56% too low became 11% (90% interval −27 to 8%), and for the 100 oldest stations 21% became 13% (−19 to −7%). Of ten verdicts seven hold, three are unclear and none fails. By the rules the question therefore stays open for temperature, and the advice to correct rests on rain.

**The ratio for any test, and its closest rivals** ([EXPLORE.md](EXPLORE.md), sections 8 and 9, exploratory). The ratio can be worked out for every way of testing that averages errors. For nine ways and five kinds of sample the gaps differed from what it foretold by 3 points typically, and each way came nearer to the truth once divided by it. A promise needs a level (how large errors are), a shape (how they grow away from the stations) and a target (where the map is used). In 13 settings leave one out, which has no target, was typically off by a factor of 1.33. Divided by its ratio it has all three, and was off by 1.04. Distance matching (1.08) and target weighting (1.13), which aim at the places of use, did nearly as well except where half of a network was empty. The error that the map's own model states takes its level from the model (1.09). Leave one out corrected with the variogram that makes the best map has the wrong shape (1.11). These are averages over countries. In single countries the division brought leave one out nearer to the truth in 23 of 37 cases. The idea has forerunners, which are named there.

**Where the main result is fragile** ([EXPLORE.md](EXPLORE.md), section 7): a rule fixed beforehand left out three waves with more new than old stations. There leave one out promised 40 to 55% too little. With them its verdict would be unclear. The other verdicts would stay.

**Maps made from environmental data** ([RESULTS-E.md](environment/RESULTS-E.md)): a random forest on terrain, climate, satellite and weather-model data, alone and with kriged residuals, shows the same picture at 21,193 new stations. Where stations opened later, random folds were right (3% too hopeful), 200 km squares 22 to 24% and folds of similar predictors 45 to 48% too gloomy. At the most remote places random folds were 30% too hopeful.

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
| `checks/` | Recounts, written apart from the main code, and a look at stations with gaps |
| [EXPLORE.md](EXPLORE.md), `explore/` | Everything done after the opening, with its code |
| [`tool/map_error.py`](tool/map_error.py) | One file: how wrong is your station map where you will use it? |
| [`design/run_c/`](design/run_c/RESULTS-C.md), `temperature/` | A pre-registered test of the ratio on yearly temperature, with [one amendment](design/run_c/AMENDMENT-C1.md): supported, not settled. 22% foretold, 31% found |
| [`design/run_d/`](design/run_d/RESULTS-D.md) | A pre-registered test on rain that nobody in this study had read. In 2024 and 2025 the ratio held: 39% foretold, 42% found. 2026 follows in February 2027 |
| [`benchmark/`](benchmark/README.md) | The 278 waves as two small files, and a script that scores any way of judging a map |
| [`clustered/`](clustered/RESULTS-F.md) | The third trial, with small and clustered samples and the oldest stations: rules, code, what 42 years read before had shown, and results. Also the [fourth](clustered/RESULTS-G.md), the same on temperature |
| [`environment/`](environment/RESULTS-E.md) | Two maps made from height, climate-model and satellite data, with [rules and expectations](environment/PLAN-E.md) written down before the first look: 16 of 20 came true, 4 unclear |
| `design/` | Design check on made-up rain, with its results |
| `data_meta/` | NOAA's station lists of 11 December 2026, and its notes on the files |
| `tests/` | Checks for leaks, matching, weights and verdicts |

## Use the tool

```
python tool/map_error.py tool/example/stations.csv tool/example/places.csv --log 10
```

The first file has columns lon, lat, value. The second has lon, lat: the places where you will use the map. It prints what each way of hiding stations promises, corrects it for these places, and writes the error to expect at each of them. The example is Mexico in 1978: rain at 2,251 stations open by 1974, and 212 places where stations opened in the next three years. Hiding 1 to 20 stations promises errors from 0.20 to 0.32. After the correction all eight promises are 0.20 to 0.21, and the error found was 0.22. As a second opinion the tool prints the error that the model states by itself, without hiding any station: 0.24 here. The method is exploratory. It needs at least 37 stations and works best with 200 or more.

## Check it yourself, in a quarter of an hour

No person has checked this code yet, only separate Claude instances. If you do, please write to mohdmuzammil.dev@gmail.com, whatever you find.

```
pip install -r requirements.txt
gunzip -k data_meta/*.gz
python -m pytest -q                      # leaks, matching, weights and verdicts
python benchmark/score.py                # a minute: 278 maps, four tests and the real errors, from the data. Leave one out −4.0%, 200 km squares 31.5%
python clustered/compare.py clustered/results/maps_1906_2023.csv      # the averages of the harder test, from its 2,112 maps
```

More tests are in `temperature/tests`. The design check on made-up rain is `python design/simulate.py --runs 200` and takes longer. The whole study starts from NOAA's files with `src/totals.py` and goes on with `prepare.py`, `placebo.py`, `promise.py`, `main.py --open`, `secondary.py` and `figures.py`, in this order. [RUN-A.md](RUN-A.md) and [RUN-B.md](RUN-B.md) record what came out.

The station lists are those of 11 December 2026. NOAA updates them every day, so the ones used here are part of the repository.

## Data, licence and use of AI

Data: NOAA GHCN-Daily (Menne et al. 2012, doi 10.7289/V5D21VHZ). Code: MIT. Text and figures: CC BY 4.0. Claude (Anthropic) helped with the literature search, design, code and text, under the author's direction. The author is responsible for the content.

Mohammed Muzammil, mohdmuzammil.dev@gmail.com
