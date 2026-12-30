# Which cross-validation gets a map's error right?

Maps are made from stations and used at places without stations. Cross-validation is the usual way to say how wrong they are there: hide stations, predict them from the rest, average the errors. The ways of hiding disagree. This study checks five of them against history. A map made from the rain gauges of a past year is checked where gauges opened soon after: at 35,478 places in 15 countries, from 1900 to 2023.

**Paper:** [PDF](paper/paper.pdf) ([text](paper/draft.md)). A preprint, not peer reviewed. DOI (all versions): [10.5281/zenodo.25711760](https://doi.org/10.5281/zenodo.25711760)
**Author:** Mohammed Muzammil, Lords Institute of Engineering and Technology, Hyderabad (mohdmuzammil.dev@gmail.com) · ORCID [0009-0003-6272-1575](https://orcid.org/0009-0003-6272-1575)

**Rules:** [PREREGISTRATION.md](PREREGISTRATION.md), public before the rain of the new stations was opened. The repository's Activity page shows when each version became public.

![Promised error against real error for five methods and three uses of a map](figures/paper_1_three_uses.png)

## What came out

1. **Three of five methods were right, on average over countries.** Leave one out (−3%), distance matching (0%) and target weighting (0%) promised the right error within 10%. Blocks of 200 km promised 30% too much ([RUN-B.md](RUN-B.md)).
2. **Far from the stations leave one out fails.** At the most remote new places it promised 28% too little.
3. **One ratio foretells how far a method is off:** how uncertain the map says it is at the hidden stations, against where it will be used. Dividing by it corrects the promise. This was found after the opening, so it was put to four trials with rules made public first:

| Trial | Leave one out | Divided by its ratio | By the rules |
| --- | --- | --- | --- |
| Rain of 2024 and 2025, most remote places ([rules](design/run_d/PREREGISTRATION-D.md), [results](design/run_d/RESULTS-D.md)) | −42% (−39% foretold) | −5% | All 3 predictions held |
| Yearly temperature, most remote places ([rules](design/run_c/PREREGISTRATION-C.md), [results](design/run_c/RESULTS-C.md)) | −31% (−22% foretold) | −12% | 1 of 3 held, 2 stayed open |
| Rain, maps from only 100 stations ([rules](clustered/PREREGISTRATION-F.md), [results](clustered/RESULTS-F.md)) | −11 to −44% | −2 to −5% | All 14 verdicts held, as earlier years had made nearly certain |
| Temperature, maps from only 100 stations ([rules](clustered/PREREGISTRATION-G.md), [results](clustered/RESULTS-G.md)) | −5 to −56% | −13 to 2% | 7 of 10 verdicts held, 3 stayed open |

4. **What to do** (exploratory, 18 settings). Aim the method at the places of use, by weighting the errors of buffers of many sizes. Then look at its ratio. In 16 settings it was close to 1, and the method was at most 9% off. In the two others, networks with one half empty, the ratio was 0.84 and 0.78. There dividing by it cut the gaps from 16 to 0% and from 28 to 8%.

**Where this is weak.** These are averages: single countries and single maps scatter far more. Three fast-growing volunteer networks were left out by a rule fixed beforehand, and with them the verdict on leave one out would be unclear. All data come from one archive. On 30 December 2026 I reran `checks/by_yourself.py` on my own computer, and all twelve numbers in the paper's exploratory Table 13 agreed within the script's tolerance of four points. No one else has checked the code yet, only separate Claude instances. Everything done after the opening is in [EXPLORE.md](EXPLORE.md), with what went wrong.

## Check it on your own computer

You need Python. The first command installs three packages, the second takes three to ten minutes. It makes all 278 maps again and prints what it finds beside the numbers of the paper.

```
pip install numpy pandas scipy
python checks/by_yourself.py
```

If you do, please write to mohdmuzammil.dev@gmail.com, whatever you find. The other checks need the versions in `requirements.txt`: unpack the station lists with `gunzip -k data_meta/*.gz` and run `python -m pytest -q`. The yearly values behind the study and all trials are in [`values/`](values/README.md). The whole study starts from NOAA's files with `src/totals.py` and goes on with `prepare.py`, `placebo.py`, `promise.py`, `main.py --open`, `secondary.py` and `figures.py`, in this order.

## Use it on your own map

```
python tool/map_error.py tool/example/stations.csv tool/example/places.csv --log 10
```

The first file has columns lon, lat, value. The second has lon, lat: the places where you will use the map. The tool prints what each way of hiding stations promises, corrects it for these places, and writes the error to expect at each of them. The example is Mexico in 1978: rain at 2,251 stations open by 1974, and 212 places where stations opened in the next three years. Hiding 1 to 20 stations promises errors from 0.20 to 0.32. After the correction all eight promises are 0.20 to 0.21, and the error found was 0.22. It needs at least 37 stations and works best with 200 or more.

To try a method of your own on the 278 maps, see [`benchmark/`](benchmark/README.md).

## What is where

| Folder or file | What it holds |
| --- | --- |
| [PREREGISTRATION.md](PREREGISTRATION.md), [AMENDMENT-1.md](AMENDMENT-1.md), [PLAN.md](PLAN.md) | The rules of the main study, the one change made before the opening, and how it was carried out |
| [RUN-A.md](RUN-A.md), [RUN-B.md](RUN-B.md), `results/` | What was found, step by step, and all result tables |
| `src/` | The code of the main study: stations and look-alikes (`geometry.py`), the five methods (`maptests.py`), the map and the verdicts (`gap.py`), and the stages in their order |
| [EXPLORE.md](EXPLORE.md), `explore/` | Everything done after the opening, with its code |
| [`design/run_d/`](design/run_d/RESULTS-D.md) | First trial: rain of 2024 and 2025. The year 2026 follows in February 2027 |
| [`design/run_c/`](design/run_c/RESULTS-C.md), `temperature/` | Second trial: yearly temperature, with [one amendment](design/run_c/AMENDMENT-C1.md) |
| [`clustered/`](clustered/RESULTS-F.md) | Third and [fourth](clustered/RESULTS-G.md) trial: maps from only 100 stations |
| [`environment/`](environment/RESULTS-E.md) | Maps made from height, climate-model and satellite data, with [expectations](environment/PLAN-E.md) written down before the first look: 16 of 20 came true, 4 stayed unclear |
| [`benchmark/`](benchmark/README.md), [`tool/`](tool/map_error.py), [`values/`](values/README.md) | The 278 maps as a benchmark, the tool, and the yearly values behind the study and its trials |
| `checks/`, `tests/` | Recounts written apart from the main code, GitHub's log of pushes, and tests for leaks, matching, weights and verdicts |
| `design/`, `data_meta/` | The design check on made-up rain, and NOAA's station lists of 11 December 2026 |
| `paper/` | The preprint, and the script that fills its tables from the results |

## Data, licence and use of AI

Data: NOAA GHCN-Daily (Menne et al. 2012, doi 10.7289/V5D21VHZ). Code: MIT. Text, figures and tables: CC BY 4.0.

I chose the question, set the goals and priorities, approved the design and each stage, decided what was made public and when the sealed files were opened, and I am responsible for the content. I used Claude (Anthropic) as an assistant for the literature search, the code, the analyses, the figures and the drafting. Separate Claude instances checked the work, and two of them rebuilt the main results with their own code (Appendix H of the paper). None of this is peer review by people.

Mohammed Muzammil, mohdmuzammil.dev@gmail.com

## How to cite

Muzammil, M. (2026). *Which cross-validation gets a map's error right? Five methods checked where 35,478 rain gauges opened later.* Preprint, Zenodo. https://doi.org/10.5281/zenodo.25711760

GitHub's "Cite this repository" button gives the same entry in APA and BibTeX.
