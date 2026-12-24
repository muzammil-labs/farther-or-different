# Rules of the third test: 14 unread years, and maps from the oldest stations

**Written on 24 December 2026.** The test has two parts.

- **First part:** maps from small and clustered samples, in 14 years that the study has not read. It has already run on the 42 open years, so its outcome is nearly known (see below).
- **Second part:** maps from the 100 oldest stations of each network. We have not tried this in any year.

The files have always been public at NOAA, so both statements rest on our word. An early recount of 188 station-years, all of them open (`checks/recount.py`), downloaded the whole files of these stations. It skipped the lines of all other years and printed no amount.

`unread.py read` refuses to run unless this text, every file of the code and the station lists are public as they are here. A separate Claude instance checked an earlier version of these rules, which had the first part only, against the code. Its points are worked in.

## Why this test

The ratio was found in December 2026, after the first rain was opened. It says how wrong a test of a map will be on average: by the kriging uncertainty at the hidden stations, against that at the places of use. Its rule has been public since then and is not changed here. Two tests followed. Both rest mostly on the United States, their limits were wide, and the maps were made from dense networks. A strict reader, also a Claude instance, asked for a test that the ratio could fail: other countries, narrow limits, and the clustered samples that the dispute about map validation is about.

## The maps and the truth

- **Networks.** All networks of `src/geometry.py` with enough rain stations that opened before the year and have a full year (350 days, as in [PREREGISTRATION.md](../PREREGISTRATION.md)), one for each km. Enough means 300 in the first part and 150 in the second. In the open years the first gave 17 networks in 14 countries. The second should give about 18 countries.
- **Years.** First part: 1905, 1914, 1923, 1932, 1941, 1950, 1959, 1968, 1977, 1986, 1995, 2004, 2013 and 2022. Second part: these and the 42 open years, 1900, 1903, ..., 2023.
- **A map** is made from only 100 stations: the kriging of the main study, with the variogram chosen by leaving out one station.
- **Four samples in the first part,** each drawn four times for every network and year. The network is first cut into 100 groups of neighbouring stations. Three samples follow de Bruin et al. (2022, Ecological Informatics 69, 101665). *Random:* anywhere. *Moderate:* 50 from 20 of the groups, 50 from the others. *Strong:* 90 from 10 of the groups, 10 from the others (from more groups where 10 hold too few). The fourth is ours. *Half:* at random from the half of the stations nearest to one of them, so that the other half is empty.
- **One sample in the second part.** *Oldest:* the 100 stations that opened first, ties at random. Nobody drew this sample. It is the network as it once grew. The truth comes from the others, which opened later or in the same year as the last of the 100.
- **The truth** is the mean absolute error of the map in ln(mm + 10) at stations that were not used, averaged over the gauged area: a 1-degree cell with stations, drawn by its area, then a random station in it, 1,500 times.

## The promises

All see the rain of the 100 stations and the places of the others. `tests/test_clustered.py` shows that none changes when the rain at the other stations does.

| Way | What it is |
| --- | --- |
| Leave one out, ten random folds, 200 km blocks | The usual tests |
| Distance matching, matched folds | Milà et al. (2022), Linnenbrink et al. (2024) |
| Target weighting | Brenning and Suesse (2026), by nearest distance and height, from leave-one-out errors. Also from nine ways of hiding (1 to 40 stations), since the authors hide with a range of buffers |
| Weighting by sampling intensity, model with uneven variance | The two ways of de Bruin et al. (2022). The second is worked out for the mean absolute error, without simulated fields, and with a smoother that suits 100 stations |
| Profile over distance | Brenning (2023), from nine ways of hiding, as a rising curve |
| **Ratio** | Leave-one-out errors divided by the uncertainty stated there, times that at the places of use. The variogram for the uncertainty is chosen on the 100 stations, as in `explore/three_uses.py` |

Three relatives of the ratio are reported beside it. *Variogram of the map:* the same without the second variogram. *Aimed:* from that one of the nine ways of hiding whose stated uncertainty comes closest to that at the places of use. *Combined:* each place takes the errors of the 30 nearest hidden stations.

## Averages and verdicts

As in the main study: a country's gap is ln(sum of promises / sum of real errors), its variance comes from its years, countries need four years, and they are averaged with a random-effects mean and a Hartung-Knapp interval. A way is **right within 10%** if the 90% interval lies inside a factor of 1.1, else **too hopeful** or **too gloomy** if the 99% interval excludes zero, else **unclear**. The United States are one of about 12 countries in the first part and 18 in the second. All is also worked out without them.

## Predictions

| | Prediction | In the 14 open years behind it | In the 28 others |
| --- | --- | --- | --- |
| F1 | Random, moderate and strong samples: the ratio is right within 10%, over all countries and without the United States (six verdicts). Each *holds* if right and *fails* if too hopeful or too gloomy | −4%, −4%, −5%; without the United States −4%, −3%, −5% | −3%, −3%, −4%; without the United States the same |
| F2 | Half: the 90% interval of the ratio's gap lies inside a factor of 1.2 (−17 to +20%), over all countries and without the United States. It *fails* if the average lies outside and the 99% interval excludes zero | −6% (−14 to 2%); −4% (−12 to 5%) | −5% (−13 to 3%); −3% (−11 to 5%) |
| F3 | Over the four samples and all countries, the ratio's largest average gap, as a factor either way, is smaller than that of each of the ten other ways as set here | 1.07. Next: profile over distance, 1.12 | 1.05. Next: profile over distance, 1.11 |
| F4 | With the variogram of the map, the ratio is too hopeful for the strong and the half samples. So the second variogram is needed. It *fails* if right or too gloomy | −14%, −24% | −13%, −25% |
| F5 | Oldest: the ratio's gap lies inside a factor of 1.2, judged as in F2, over all countries and without the United States | not tried | not tried |
| F6 | Oldest: leave one out is too hopeful, and its average gap, as a factor either way, is larger than the ratio's. It *fails* if its gap is smaller | not tried | not tried |

`unread.py open` prints these verdicts.

## What is known already

- **F1 to F4 are nearly settled.** They were written after 14 open years (1906, 1915, ..., 2023). The 28 others were run afterwards, with the same code, and gave the same eleven verdicts. In 300 draws of 14 years from all 42 (`unread.py chance`), all eleven held in 88%, and one or more failed in 3%. The unread years bring new rain, but the same samples, mostly the same stations and the same climate. So the first part can only show whether the open years were a lucky draw.
- **An earlier version** had ten tight clusters of ten stations and averaged the truth over stations and not over the area. There the ratio was 2%, 7% and 4% too hopeful. We changed to published samples and to the area because that is what mapmakers ask about. The ratio was not touched. The files of that version were not kept.
- **Other settings** of three of the other ways were tried afterwards on the 14 open years (`clustered/settings.py`). The profile over distance comes closer to the ratio when it is drawn from one to four hidden stations: its largest gap is then 8%, against 11% as set here and 6% for the ratio. From leave-one-out errors alone it is 10%. A finer search for matched folds, and a model with uneven variance that allows for long tails, do no better. F3 is about the ways as set here.
- **Made-up rain.** `unread.py rehearse` ran both parts on random fields where all assumptions of kriging hold. There the ratio was off by 2% at most on average, for all five samples. Leave one out promised 9%, 14%, 39% and 40% too little for the first four and 12% for the oldest stations. So, judged by places alone, the second part should be about as hard as moderate clusters. What made-up rain cannot show is whether the old parts of a real network speak for the rest.

## What this test can show, and what not

- The second part is the one whose outcome we do not know. The sample is real, and it brings about six countries whose networks are too small for the first part.
- Yearly rain and kriging only, inside gauged countries, from 100 stations.
- For one map all promises scatter widely: in the 14 open years the ratio missed by 16% to 51% (root mean square), leave one out by 24% to 116%.

## How the outcome will be read

One failing verdict is enough for what follows under *fails*. Where a verdict is unclear, the paper gives the interval and says that the test left the question open.

- **F1 holds:** the ratio carries over to small and clustered samples inside the sampled area, in many countries. **F1 fails:** it does not carry over to that kind of sample, and the paper says so in its abstract.
- **F2 fails:** the ratio must not be used where a large part of the area has no station.
- **F3 fails:** the way that did better is named beside the ratio wherever the paper recommends it.
- **F4 fails:** the advice to choose a second variogram is dropped for such samples.
- **F5 holds:** the ratio carries over to networks as they grew. **F5 fails:** it does not, and the paper says so in its abstract.
- **F6 fails:** leaving out one station did as well there without any ratio, and the paper says so beside F5.

## Order of work

1. This text and the code become public. 2. `python clustered/unread.py read` reads the 14 files and notes their sizes, dates and checksums. 3. `python clustered/unread.py open` makes the maps of both parts, once. 4. Everything is published, whatever comes out.
