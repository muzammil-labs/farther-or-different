# Rules of the fourth trial: small and clustered samples of temperature

**Written on 24 December 2026,** before any map of temperature was made from a sample of 100 stations. A **test** here is a way to judge a map by hiding stations. The studies with rules made public first are called **trials**. Earlier rules and results call them tests too.

The temperatures themselves are not new. They were read for the second trial ([PREREGISTRATION-C.md](../design/run_c/PREREGISTRATION-C.md)), in the 42 years 1900, 1903, ..., 2023, and those at new stations were opened then. Nobody has looked at maps from samples of them. That rests on our word. `warm.py open` refuses to run unless this text, every file of the code and the station lists are public as they are here, and it runs once.

A separate Claude instance checked an earlier version of these rules against the code, without looking at any real temperature. It wrote the trial again with its own code and found the same numbers on made-up data. It also found gaps in the rules. They are closed here, and the predictions were changed. G3 was changed once more after a look at made-up temperature (see below).

## Why this trial

The **ratio** says how far a test of a map is off: put the uncertainty that the map states through the test in place of the errors, and divide the outcome by the mean stated uncertainty at the places of use. Dividing a promise by its ratio **corrects** it. In the third trial ([RESULTS-F.md](RESULTS-F.md)) corrected leave one out was 2 to 5% too low for five kinds of small samples of rain stations. Looking at the results we saw that a test that is already aimed at the places of use, and is then corrected, came closer still: target weighting from nine ways of hiding, corrected, was within 2% for all five. No rule had named that. So two questions are open. Does the correction also work for small samples of another quantity? And does it pay to aim a test first and to correct it then?

## The maps and the truth

Samples, places of use, seeds and numbers of draws are those of the third trial ([PREREGISTRATION-F.md](PREREGISTRATION-F.md)), with the same code (`maps.py`).

- **Values.** The yearly mean of daily maximum and minimum temperature, in °C, at stations with twelve complete months, as in the second trial. Stations that opened in the year itself do not count, as in the third trial.
- **Networks and years.** The 42 years. The first four samples (random, moderate, strong, half) need at least 300 stations with a full year, one for each km: 218 networks and years in 7 countries. The fifth (the 100 oldest stations) needs 150: 296 networks and years in 11 countries. These counts were made from the lists of full years.
- **A map** is made from 100 stations. It is that of the second trial: a plane in latitude and longitude and a line on elevation, fitted by least squares, and ordinary kriging of what is left from the 16 nearest stations. The variogram is chosen by leaving out one station. For every hidden station the trend is fitted again without all stations that its test hides.
- **The truth** is the mean absolute error of the map at stations that were not used, averaged over the gauged area as in the third trial. For rivals that work with squares it is the root mean square error at the same places.

## The tests and their ratios

Nine ways of testing, as in the third trial: leave one out, ten random folds, 200 km blocks, distance matching, matched folds, target weighting, target weighting from nine ways of hiding, weighting by sampling intensity, and the error profile over distance. Blocks are left out where fewer than 20 stations have 16 others outside their block.

**Stated uncertainty.** As before it is the standard deviation of the map's error for the weights that the map really gives to its stations, if what is left after the trend varies as a second variogram says. That variogram is chosen on the 100 stations, by hiding 1 to 20 of them together. There is one difference. With 100 stations the fitted trend is itself uncertain, so the weights here are those of the trend and of the kriging together. In the second trial the trend came from many more stations in nearly all maps, and its share was left out.

**Corrected** always means divided by the ratio. The rules of the third trial had a second form for leave one out, the mean of error over stated uncertainty at the hidden stations, times the mean stated uncertainty at the places of use. On rain the two differed by at most 1.5 points on average. Here the second form is only reported.

`tests/test_warm.py` shows that no promise changes when the temperature at the places of use does, that the stated uncertainty is the real one on 1,500 made-up fields, that a trend added to the data changes nothing, that without a trend everything is as in the third trial, and that made-up outcomes give the words of the rules.

## Averages and verdicts

As in the third trial: gaps by country, years as units, countries with at least four years, a random-effects mean with a Hartung-Knapp interval. **Right within 10%** if the 90% interval lies inside a factor of 1.1, else **too hopeful** or **too gloomy** if the 99% interval excludes zero, else **unclear**.

## Predictions

| | Prediction | Holds, fails, unclear |
| --- | --- | --- |
| G1 | Leave one out, corrected, is right within 10% for random, moderate and strong samples, and lies within a factor of 1.2 with half of the network empty and for the 100 oldest stations (five verdicts) | *Right within 10%:* holds if right, fails if too hopeful or too gloomy, else unclear. *Within a factor of 1.2:* holds if the 90% interval lies inside −17 to +20%, fails if the average lies outside and the 99% interval excludes zero, else unclear |
| G2 | The same for target weighting from nine ways of hiding, corrected (five verdicts) | As for G1 |
| G3 | For one map, each of eight tests comes nearer to the truth when it is corrected: the root mean square of ln(promise / truth) is smaller, with all five samples counting alike (one verdict). The error profile is left out, because it carries errors over distances itself. On made-up temperature it did not gain in any world | *Holds* if so for all eight, *fails* if for four or fewer, else unclear |

**Check of the setting.** Leave one out as it is should be too hopeful for the strong and the half samples. That follows nearly from the places alone. If it does not come out, there was nothing to correct, and G1 and G2 confirm nothing.

## Reported without a prediction

- Each of the nine ways, as it is and corrected, and leave one out in the second form.
- **The closest rivals** (`rivals.py`), found after the third trial. *The plain error of the model:* the mean kriging standard deviation at the places of use under a variogram fitted by restricted maximum likelihood, with its own sill, without any hidden station. *Pronzato and Rendas (2024):* their weighted leave one out, for squared errors. *Leave one out, corrected,* with the fitted variogram in place of the second one. On the rain maps from 100 stations all of them did about as well as the ratio. We predict no winner.
- What a mapmaker gets who works out all nine ratios and uses the way whose ratio is nearest to 1, and what comes out if that choice goes by the variogram of the map or by the distance to the nearest station.

## What is known already

- **Rain,** in the third trial: corrected leave one out −3, −3, −2, −5 and −4% for the five samples (−4, −4, −2, −5 and −5% in the second form), target weighting from nine ways of hiding −2, −1, 0, 0 and −1% once corrected. For one map all nine ways came nearer to the truth when corrected, the aimed ones by little.
- **Temperature,** in the second trial, with maps from nearly all old stations: for the whole gauged area corrected leave one out was 6% too low (90% interval −11 to −1%), and the five main tests 5 to 8% too low once corrected. By the 10% rule four of these five are unclear. Errors at new stations grew faster than the stated uncertainty (power 1.31). Leave one out was 31% too hopeful at the most remote places, where 22% was foretold. The second variogram did not help on average. The error profile was 13% too low. New thermometers had 8% larger errors than equally remote old ones, which may matter for the oldest sample. On 24 December we also worked out the model's own error for these maps, with a variogram fitted by restricted maximum likelihood. It was 1% too low, 1% too high and 6% too low for mean absolute errors (all new stations, the most remote ones, the whole gauged area), and 9, 5 and 14% too low for root mean square errors. **So we expect the corrected tests to be a few percent too low, and some verdicts of G1 and G2 may well stay unclear.**
- **Made-up temperature** (`warm.py made-up 4`): In four worlds all 40 verdicts of G1 and G2 held, and the corrected averages lay between 4% too low and 5% too high. G3 held in three worlds. In one it stayed unclear, because distance matching did not gain. Leave one out as it is was 22 to 29% too low for strong samples and 41 to 51% with half of the network empty. These worlds are a best case. They meet every assumption of the model and draw a new field for each year.

## What this trial can show, and what not

- It is about another quantity and another kind of map, but the same kinds of sample, partly at the same places: many stations measure both rain and temperature.
- Seven countries carry the first four samples, and four of their ten networks lie in the United States, which count as one country. The intervals will be wide.
- It is about averages, apart from G3. For one map every promise scatters widely.

## How the outcome will be read

- **G1 or G2 holds** only if all five of its verdicts hold. Then the paper says that this way of correcting, found on rain, was confirmed on small samples of temperature.
- **One failure** among the five means that it fails, and the paper says in its abstract that it did not carry over to temperature for that kind of sample.
- **Anything else** leaves the question open. The paper then gives the intervals and says that the advice rests on rain.
- **If G2 comes out better than G1,** the paper advises to aim first and to correct then. If not, it says that aiming adds nothing once a test is corrected.
- **G3 fails:** the advice to correct is limited to averages over many maps.
- **If a rival comes nearer than the ratio,** the paper says so beside it.
