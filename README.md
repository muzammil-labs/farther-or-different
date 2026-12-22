# Farther away, or different?

**Which map tests tell the truth at stations that opened later?** A pre-registered study of yearly rain in 18 countries, 1900 to 2023.

**Status, 23 December 2026:** the design is finished and tested on made-up rain. No rainfall value has been opened.

![A new station, its remote twin and its hidden twin on a real map of Australian rain gauges](design/three_groups_idea.png)

Maps are tested by hiding stations and predicting them from the rest. Some tests also hide a station's neighbours. Others give more weight to stations that are already remote. Both assume that a place nobody has measured is like an old station with the same surroundings. We check that where the truth became known: at stations that opened later.

| File | What it is |
| --- | --- |
| [PREREGISTRATION.md](PREREGISTRATION.md) | Question, data, rules and verdicts, fixed before the data are opened |
| [PLAN.md](PLAN.md) | How it is carried out, stage by stage |
| `src/geometry.py` | Chooses stations and twins from places and dates |
| `src/gap.py` | The map, the three gaps and the average over countries |
| `design/` | Design check on made-up rain, with its results |
| `tests/` | Checks for leaks, matching and weights |

## Run the design check

```
pip install numpy pandas scipy pytest
cd data_meta && curl -O https://www.ncei.noaa.gov/pub/data/ghcn/daily/ghcnd-inventory.txt && cd ..
python -m pytest -q
python design/simulate.py --runs 200
```

NOAA updates the station list, so counts can differ slightly from the list of 11 December 2026 used here.

## Data, licence and use of AI

Data: NOAA GHCN-Daily (Menne et al. 2012, doi 10.7289/V5D21VHZ). Code: MIT. Text and figures: CC BY 4.0. Claude (Anthropic) helped with the literature search, design, code and text, under the author's direction. The author is responsible for the content.

Mohammed Muzammil, mohdmuzammil.dev@gmail.com
