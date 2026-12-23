# Implementation plan

For the coding model. Read `PREREGISTRATION.md` first: it decides what is done. This file decides how.

**The main analysis is already written and tested on made-up rain.** The real run calls the same functions with real rain in place of `field()` in `design/simulate.py`.

| File | What it holds |
| --- | --- |
| `src/geometry.py` | Stations, waves, twins |
| `src/maptests.py` | The five tests: which neighbours, which weights |
| `src/gap.py` | The map, `prepare_wave`, `errors`, `promised`, `three_groups`, `conclude`, `gate` |
| `design/simulate.py` | How they fit together |

## Paste to start

**Run A**

```
Run A. In /home/claude/farther, read PREREGISTRATION.md, PLAN.md, src/geometry.py, src/maptests.py, src/gap.py and design/simulate.py.
Then do stages 1 to 5 of PLAN.md in order: one script per stage, one local commit per stage.
Obey the hard rules. No rainfall amount of a new station may be printed, plotted or averaged, and nothing in src/geometry.py, src/maptests.py or src/gap.py may change.
Stop at the first check that fails and tell me what failed.
After stage 5, stop and report what PLAN.md asks for. Do not start Run B. Do not push or publish.
```

**Run B,** only after the results of Run A were read and approved

```
Yes to three things, in this order, in /home/claude/farther:
1. Apply proposed_amendment_1.patch to src/geometry.py. Write AMENDMENT-1.md with the date, the reason, and that no sealed value had been opened. Redo stages 2 to 5 of PLAN.md. Stop if a check or the gate fails.
2. Push all commits to my public GitHub repository muzammil-labs/farther-or-different, so the five promises are public before the truth is opened.
3. Run B: check the gate and all checksums, then do stages 6 to 8 of PLAN.md in order. Open the sealed files once.
Report every result, wanted or not, and stop. No paper text. Do not push the results of Run B.
```

## Hard rules

1. Before stage 6, never print, plot, average or save outside `data/sealed/` any rainfall amount of a new station. Counts, days covered and checksums are fine.
2. Before stage 6, report no error by the age of a station.
3. Do not change `PREREGISTRATION.md` or the three files in `src/` named above. If something cannot be followed, stop and report.
4. One script per stage. Each can be restarted, and prints at most 15 lines.
5. No figure before stage 8. No paper text at all.
6. Commit locally after each stage. Do not push, tag a release or publish.

## Run A: stages 1 to 5, then stop

### Stage 1. Yearly totals (`src/totals.py`)

- 42 files, 4.7 GB in all: `https://noaa-ghcn-pds.s3.amazonaws.com/csv.gz/by_year/{year}.csv.gz` for 1900, 1903, ..., 2023. Stream `curl | zcat | mawk`, two years at a time. Never save a file.
- Rows: `ID,DATE,ELEMENT,VALUE,M,Q,S,TIME`. A header line may be present. Amounts are tenths of a millimetre.
- Keep `PRCP`, `MDPR`, `DAPR`. Join `MDPR` to `DAPR` by station and date. Drop either one without the other. A multi-day total stays in the year it was read.
- Drop the flags listed in section 3. Make three sets of totals per station and year: main rules; obeying flag `S`; also ignoring flags `G` and `O`.
- **Seal while reading.** Before the first download, list every station whose first year is T + 1, T + 2 or T + 3 for file year T + 4. Rows for these go straight to `data/sealed/{year}.csv`. The open file gets only their days covered and whether the total is above zero.
- Record each file's size, date and SHA-256 in `results/sources.csv`. Then set `data/sealed/` read-only and record its checksum.
- **Check:** station-years per file, share with 350 days, number sealed. No amounts.

### Stage 2. Stations, tests and twins (`src/prepare.py`)

- For each network and wave call `prepare_wave` with `valid` = days and total rule met in year T + 4, no caps on stations, `cap_test=3000`, `lean=True` (saves space: `errors(row, y, X)` then makes the weights), and `rng = np.random.default_rng([20261223, network number, T])`. Networks are numbered in alphabetical order.
- Run it for `kind` = `new`, `swap` and `placebo`. Save each result.
- If fewer than 10 countries have 20 new stations in 5 cells, use 10 instead of 20 everywhere, passed as an argument, and say so. Do not edit the constant.
- **Check:** countries and waves; new stations and share with twins, by how remote they are; balance (the mean difference in each of the four measures must be under 0.1 standard deviations, or stop); how many different old stations serve as twins.

### Stage 3. Tests (`tests/`)

`python -m pytest -q` must pass. Add two tests on the real station set:

1. No sealed station-year appears in any open file, and no script before stage 6 opens `data/sealed/`.
2. With made-up rain on the real, reduced station set (20 worlds), the averages in the first table of section 11 come out within 3 points.

### Stage 4. Placebo and gate (`src/placebo.py`)

`promised` for leave one out and `three_groups` for new against remote, both on the placebo. Then `gate`. Report both gaps by country and overall, with 95% intervals.

### Stage 5. The five promises (`src/promise.py`)

Mean promised error for every test, network and wave, saved to `results/promises.csv` with its SHA-256. Commit it. This is what the tests say before anyone looks.

**Stop and report:** counts by country, share with twins, balance, tests, placebo and gate, how far the five promises differ from each other, run time, anything that did not go as written.

## Run B: stages 6 to 8, only after a go

### Stage 6. Main outcomes (`src/main.py`)

Check the gate, the commit and both checksums. Tag `v1.0-frozen` locally. Open the sealed files once. Write `results/main.csv`: the five tests with ratio, interval, verdict, spread and the interval for one more country, then the three groups in the same form. Write the same by country.

### Stage 7. Secondary results and robustness (`src/secondary.py`)

In the order of sections 12 and 13. Settings the pre-registration leaves to this plan:

- **Remote new stations:** call `five_tests` again with only those stations as the target.
- **Elevation trend:** one straight line per wave, fitted without the hidden stations by updating `X'X` and `X'y`, never by refitting. Krige what is left over. Stations without an elevation are left out.
- **Forest:** 200 trees, leaves of at least 5, a third of the features per split, at most 3,000 rows per tree. Ten random folds and ten folds of whole 200 km squares. Neighbour values never come from the held-out fold.
- **Fixed on 23 December, before opening** (`src/secondary.py`, rehearsed on made-up rain with known answers):
  - Intervals use the levels of the main outcomes: 99% for tests, 98.3% for pairs. Results of section 12 carry no verdict.
  - Ageing uses the stations with a valid total in all three years, in waves that count in all three.
  - Both richer maps use only stations with an elevation. Folds of squares: squares in random order, each to the smallest fold so far. A fold is predicted if at least 40 stations are left to learn from.
  - Twins within 200 m of elevation: a station without an elevation has no such twin.
  - One network per country changes only the United States and Canada. The other countries keep their main result.
  - RMSE: half the log ratio of mean squared errors.
  - New stations without twins: their mean error against that of the matched ones, by country.
- Two workers, one thread each. Save after every network and wave.

### Stage 8. Figures (`src/figures.py`)

1. Promise against truth: the five tests, average over countries with intervals.
2. The same by country.
3. The three groups: one real station map, and the three gaps.
4. New gauge or new place, and ageing.

**Stop and report.**

## Who does what

| Step | Model | Why |
| --- | --- | --- |
| Runs A and B | Sonnet | Clear instructions, mostly reading files and calling finished code |
| Reading the results, writing | Opus | Judgement |
| Independent review | Once, after Run B | The point where it can still change the paper |
