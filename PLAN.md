# Implementation plan

For the coding model. Read `PREREGISTRATION.md` first: it decides what is done. This file decides how.

**The main analysis is already written.** `src/geometry.py` chooses stations and twins. `src/gap.py` holds the map, the gaps and the country average. `design/simulate.py` shows how they fit together. The real run calls the same functions with real rain in place of `field()`.

## Hard rules

1. Before stage 6, never print, plot, average or save outside `data/sealed/` any rainfall amount of a new station. Counts, days covered and checksums are fine.
2. Do not change `PREREGISTRATION.md`, or any constant in `src/geometry.py` and `src/gap.py`. If one cannot be followed, stop and report.
3. One script per stage. Each can be restarted, and prints at most 15 lines.
4. No figure before stage 8. No paper text at all.
5. Commit locally after each stage. Do not push, tag a release or publish.

## Run A: stages 1 to 5, then stop

### Stage 1. Yearly totals (`src/totals.py`)

- 42 files, 4.7 GB in all: `https://noaa-ghcn-pds.s3.amazonaws.com/csv.gz/by_year/{year}.csv.gz` for 1900, 1903, ..., 2023. Stream `curl | zcat | mawk`, two years at a time. Never save a file.
- Rows: `ID,DATE,ELEMENT,VALUE,M,Q,S,TIME`. A header line may be present. Amounts are tenths of a millimetre.
- Keep `PRCP`, `MDPR`, `DAPR`. Join `MDPR` to `DAPR` by station and date. Drop either one without the other.
- Drop measurement flags `P`, `H`, `I` and the source flags in section 3. A multi-day total whose days run past 1 January stays in the year it was read.
- Three sets of totals per station and year: main rules; obeying flag `S`; also ignoring flags `G` and `O`.
- **Seal while reading.** Before the first download, list every station whose first year is T + 1, T + 2 or T + 3 for file year T + 4. Rows for these go straight to `data/sealed/{year}.csv`. The open file gets only their days covered and whether the total is above zero.
- Record each file's size, date and SHA-256 in `results/sources.csv`. Then set `data/sealed/` read-only and record its checksum.
- **Check:** station-years per file, share with 350 days, number sealed. No amounts.

### Stage 2. Stations and twins (`src/prepare.py`)

- For each network and wave call `prepare_wave` with `valid` = days and total rule met in year T + 4, no caps, and `rng = np.random.default_rng([20261223, network number, T])`. Networks are numbered in alphabetical order.
- Run it for `kind` = `new`, `swap` and `placebo`. Save each result.
- **Check:** countries, waves, share matched by how remote the new station is, and balance. The mean difference in each of the four measures must be under 0.1 standard deviations, or stop. Also report how many different old stations serve as twins, and their effective number.

### Stage 3. Tests (`tests/test_design.py`)

1. Adding 1,000 to a hidden station's value changes no prediction for its twin.
2. Twins are identical when all values are shuffled.
3. No sealed station-year appears in any open file.
4. Made-up rain on the real, reduced station set: with no gap, all three gaps are 0 ± 2%. With 15% larger errors at new stations, gaps 1 and 2 are 15 ± 4%.
5. Kriging weights match a direct solution on 200 random cases to 1e-5.

### Stage 4. Placebo and gate (`src/placebo.py`)

Both placebo gaps, by country and overall, with 95% intervals. Apply the gate.

### Stage 5. Main outcome 3 (`src/main.py --old`)

Remote against hidden twins, by country and overall, with its verdict.

**Stop and report:** counts by country, share matched, balance, tests, placebo, outcome 3, run time, anything that did not go as written.

## Run B: stages 6 to 8, only after a go

### Stage 6. Main outcomes 1 and 2 (`src/main.py --all`)

Check that the gate passed, everything is committed and the sealed checksum matches. Tag `v1.0-frozen` locally. Open the sealed files once. Write `results/main.csv` with the three gaps, intervals, verdicts, spread between countries and the interval for a further country.

### Stage 7. Secondary results and robustness (`src/secondary.py`)

In the order of sections 12 and 13. Settings the pre-registration leaves to this plan:

- **Tests people use** (12.5), on at most 3,000 old stations a wave: leave-one-out; leave-group-out (a station and its 2 nearest); blocks (everything in the same 200 km grid square); distance matching (as hidden twins, matched on the nearest distance alone). Promised error is averaged over waves with the number of new stations as weight.
- **Elevation trend** (12.6): one straight line per wave, fitted without the hidden stations by updating `X'X` and `X'y`, never by refitting. Krige what is left over.
- **Forest** (12.6): 200 trees, leaves of at least 5, a third of the features per split, at most 3,000 rows per tree, at most 100 new stations a wave. Pack twins into groups whose hidden sets do not overlap and cover at most a tenth of the old stations, and grow one forest per group. The same forest predicts the new stations matched to that group.
- Two workers, one thread each. Save after every network and wave.

### Stage 8. Figures (`src/figures.py`)

1. The three groups on a real station map.
2. The three gaps by country, with the average.
3. Tests people use, against the truth.
4. New gauge or new place, and ageing.

**Stop and report.**

## Who does what

| Step | Model | Why |
| --- | --- | --- |
| Runs A and B | Sonnet | Clear instructions, mostly reading files and calling finished code |
| Reading the results, writing | Opus | Judgement |
| Independent review | Once, after Run B | The point where it can still change the paper |
