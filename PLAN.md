# Implementation plan

For the coding model. Read `PREREGISTRATION.md` first: it decides what is done. This file decides how.

## Hard rules

1. Never print, plot or summarise a later station's rainfall before stage 5. Print counts and checksums only.
2. Never change a setting in `PREREGISTRATION.md`. If one cannot be followed, stop and report.
3. One script per stage, each restartable, each writing a short log. Print at most 15 lines per stage.
4. No figure or paper text until stage 7.
5. Local commits only. Do not push, tag a release or publish.

## Layout

```
src/01_totals.py      yearly files -> station-year totals
src/02_split.py       open stations / sealed later stations
src/03_twins.py       twins from places and dates only
src/models.py         kriging and forest
src/gap.py            gap, country variance, overall mean
src/04_placebo.py     placebo, positive control, gate
src/05_unseal.py      main outcomes A and B, run once
src/06_secondary.py   section 12 and 13 of the pre-registration
src/07_figures.py
tests/
data/                 git-ignored
results/              csv and logs
```

## Run A: stages 1 to 4, then stop

### Stage 1. Yearly totals

- Stream each of the 22 files: `curl | zcat | mawk`, one pass, nothing saved but the totals. About 6 seconds of download per file; run two at a time.
- Row format: `ID,DATE,ELEMENT,VALUE,MFLAG,QFLAG,SFLAG,OBSTIME`. Keep `PRCP`, `MDPR`, `DAPR`. Pair `MDPR` with `DAPR` by station and date; drop either without the other.
- Write per station-year: total and days covered under the main rules, and again obeying the spatial flag (robustness).
- **Check:** station-years per file and share kept. No values.

### Stage 2. Split and seal

- Build networks and waves from the station list plus valid totals.
- Sealed set = (later station, year T + 4) pairs. Write them to `data/sealed/`, record the SHA-256, delete them from every other file, and set the file read-only.
- **Check:** no sealed pair appears in the open table. Countries, waves, old and later counts. Apply the country fallback rule here if needed.

### Stage 3. Twins

- Start from `design/geometry.py` (already tested). Two changes: old stations are those with a valid total, and the pool uses all of them, not a sample.
- Use `float32` arrays and a KD-tree on the scaled surroundings.
- Save twin lists and the balance table before any model is fitted.
- **Check:** share matched, for all and far. Balance within 0.1 standard deviations on all four measures, or stop.

### Stage 4. Models, tests, placebo

**Kriging, fast.** Everything is a small batched solve; no refits.
- Trend without the hidden stations: with `A = X'X` and `b = X'y`, solve `(A - Xh'Xh) beta = b - Xh'yh` for each twin.
- Neighbours are ranks m to m + 15 in the sorted neighbour list. Stack the 17 x 17 systems and call `numpy.linalg.solve` once per block of 5,000.

**Forest, fast.**
- Pack twins into folds whose hidden sets do not overlap and together cover at most 10% of old stations.
- One forest per fold predicts its twins and the later stations paired with them.
- Two workers with `joblib`, one thread each. Save after every network and wave.

**Tests that must pass**
1. Adding 1,000 to a hidden station's value changes nothing in its twin's prediction.
2. Twin lists are identical when all values are shuffled.
3. Made-up fields: a true gap of 0% gives 0 ± 2%, and 15% gives 15 ± 4%.
4. Kriging matches a slow direct version on 200 random cases to 1e-6.

**Then:** placebo, positive control, gate.

**Stop and report:** counts by country, share matched, balance, tests, placebo with interval, positive control, run time.

## Run B: stages 5 to 7, only after a go

5. Check that the gate passed, the code is committed and the sealed checksum matches. Tag `v1.0-frozen` locally. Open the sealed file once. Write `results/main.csv` with outcomes A and B and their verdicts.
6. Secondary results and robustness, in the order of the pre-registration. Two workers.
7. Four figures: the twin idea on a real map; gaps by country (A and B); from promise to reality; common tests against reality.

**Stop and report.** Interpretation, writing and the independent check of the results are done on Opus.

## Who does what

| Step | Model | Why |
| --- | --- | --- |
| Runs A and B | Sonnet | Long coding, clear instructions |
| Reading the results, draft | Opus | Judgement |
| Independent review | Once, after Run B | One review at a point where it can change something |
