# Which cross-validation gets a map's error right? Five methods checked where 35,478 rain gauges opened later

Mohammed Muzammil, Lords Institute of Engineering and Technology, Hyderabad (mohdmuzammil.dev@gmail.com). Preprint, version 1, 24 December 2026. Not peer reviewed.

## Abstract

Maps made from stations are used at places without stations. Their error there is usually estimated by cross-validation: hide stations, predict them from the rest, average the errors. The ways of hiding disagree. We let history decide. A map made from the rain gauges of a past year can be checked wherever a gauge opened soon after. We did this at 35,478 places in 15 countries, from 1900 to 2023. Rules, methods and estimates were public before the rain of the new gauges was opened.

Averaged over countries, leave-one-out (−3%), nearest neighbour distance matching (0%) and target-weighted leave-one-out (0%) estimated the error within 10%. Blocks of 200 km were 30% too high. New places were about as hard to map as old ones in the same surroundings, where such old ones exist (55%). The other new places had 16% larger errors at the same distance from a gauge. At the most remote new places leave-one-out was 28% too low.

One number foretells such gaps: the kriging standard error, averaged over the hidden stations and divided by its average over the places of use. It needs a variogram that fits errors both near to and far from stations. We found this ratio after the opening and put it to four trials with public rules. At the most remote places it foretold 39% too low for new rain and 22% for temperature, and 42% and 31% were found. For maps from only 100 stations, dividing by it turned gaps of 11 to 44% for rain into 2 to 5%, as earlier years had made nearly certain, and gaps of 5 to 56% for temperature into 13% at most. For temperature the trials leave open whether that is good enough.

In 18 exploratory settings the best published method, target weighting with buffers, was at most 9% off in 16. The ratio flagged the other two, networks with one half empty, and cut the gaps from 16 to 0% and from 28 to 8%. Single maps scatter far more than these averages.

**Keywords:** cross-validation, map accuracy, spatial prediction, covariate shift, kriging, rain gauges, pre-registration

## 1. Introduction

Nearly every value on a rain map is a prediction. The gauges behind global rain products would together cover less than half a football pitch (Kidd et al., 2017). Whoever uses such a map needs to know how wrong it is likely to be.

The usual answer is cross-validation: hide stations, predict them from the rest and average the errors. How to hide them is disputed. Hidden one at a time or at random, stations keep close neighbours, so many authors hide whole blocks (Roberts et al., 2017; Ploton et al., 2020). Others reply that blocks open gaps which the map's users will rarely meet (Wadoux et al., 2021; de Bruin et al., 2022). A third group adapts the method to the places where the map will be used. This is model evaluation under covariate shift (Sugiyama et al., 2007). It hides neighbours until the distances agree (Milà et al., 2022; Linnenbrink et al., 2024), weights the errors (Brenning and Suesse, 2026), or reads them off a curve against distance or data density (Etherington, 2020; Meyer and Pebesma, 2021; Brenning, 2023; Schumacher et al., 2025). A kriged map also states an error of its own, for which no station is hidden. It has been called a mere ranking of how the data lie (Goovaerts, 1997, quoted by Delrieu et al., 2014), and it was nearly unbiased in simulations (Brenning and Suesse, 2026).

Who is right is seldom known, because the true error of a real map is unknown. The evidence comes from theory (Young, 2026), from simulations (for example Stock, 2025; Linnenbrink et al., 2026), or from a map or weather model that plays the truth (de Bruin et al., 2022; McGrath and Nolan, 2024). Checks on real maps use places held back from the same network or survey (Lark, 2000; Wang et al., 2016), dense samples in one place (Mueller et al., 2004; Daly et al., 2017) or a separate sample (Schmidt et al., 2014; Knibbs et al., 2016). An unbiased estimate for a whole map needs an independent probability sample (Brus et al., 2011), which few maps have.

This paper lets history decide. If we go back to a past year and keep only the stations open by then, the truth is known at one kind of place that had no station: where one opened later. Past networks have been rebuilt before, to see how well they catch a later climatology (Willmott et al., 1991, 1994) or how the leave-one-out error changed over time (Robeson, 1994). Estimates have been compared with later data for drug molecules (Sheridan, 2013), British birds (Araújo et al., 2005), forecasts at known places (Oliveira et al., 2021), two species (Koldasbayeva and Zaytsev, 2025) and two minerals (Vallabha Reddy, 2026). For maps of a measured quantity we know of two such checks, of leave-one-out with 15 soil samples (Aelion et al., 2009) and of random and block folds on wells of another year and another region (Tziachris et al., 2023). We know of no study that asks which of several ways of hiding stations gives the error found where stations opened later.

New places may also differ from old ones in ways that hiding stations cannot imitate. In Britain, for example, the few sites that joined the smoke network as it shrank read higher than the others (Shaddick and Zidek, 2014; Zidek et al., 2014). So we ask two questions. Which methods get the error right where stations opened later? And are new places only farther from other stations, or different?

The answers (Section 3) led to one number that tells, on average, how far a method is off before the truth is known (Section 4). Its parts are old. Kriging variances have long served to plan networks (McBratney et al., 1981), to check models against the errors at hidden places (Cressie, 1993; Lark, 2000; Viana and Haftka, 2009; Bachoc, 2013) and to choose test wells like those of the planned use (Salazar et al., 2022). Delrieu et al. (2014) set the level of the kriging error of rain maps by cross-validation. Rabinowicz and Rosset correct estimates of squared error for correlated data (Rabinowicz and Rosset, 2022) and for places unlike the data (Rabinowicz and Rosset, 2020). Ginsbourger and Schärer (2024) give the expected errors for any set of folds. For classifiers, the difference of mean confidences foretells the accuracy on new data (Guillory et al., 2021). Pronzato and Rendas (2024) come closest. If the model behind a map is right, leave-one-out is off by the difference between the mean kriging variances at the hidden stations and at the places of use. They correct this with weights. For squared errors they also mention simpler estimates, without giving numbers.

What we add is the check against history, and one ratio that serves any way of hiding stations, weighting them and averaging errors. We put it to four trials with rules made public first (Section 5) and compare it with its rivals (Section 6). Table 1 lists the claims. A small tool and a benchmark come with the paper.

**Table 1.** What this paper claims, and on what evidence.

| Claim | Evidence |
| ------------------------------------------ | -------------------------------------------------------------- |
| Leave-one-out, distance matching and target weighting get the error right, on average over countries, where rain stations opened later | Registered before the rain was read (Section 3.1). For leave-one-out it hangs on one rule of the plan (Section 3.3) |
| New places are on average about as hard to map as old ones in the same surroundings | Registered, for the 55% of new rain stations that could be matched with old ones. The other new stations had 16% larger errors than the matched new ones at the same distance from a gauge (Section 3.2). New thermometers had 8% larger errors than equally remote old ones (Section 5) |
| One ratio foretells, on average, how far a method is off | Found after the opening (Section 4), then put to four trials with public rules (Section 5). On rain all predictions held, but those on small samples were nearly certain beforehand. On temperature errors grew as predicted and single maps gained, but the predictions about averages stayed open |
| Aim a method at the places of use first, then look at its ratio | Exploratory (Section 6) |

## 2. Data and design

The main study was fixed in a pre-registration before any rainfall value was read. Its text is in the repository, and Appendix E lists all departures from it.

### 2.1 Going back in time

We use the daily gauge archive GHCN-Daily of the US National Oceanic and Atmospheric Administration (Menne et al., 2012), in its files for every third year from 1900 to 2023, with 355 million rain records. A station-year counts with at least 350 days covered and some rain, and is scaled to a full year. We leave out two collections of synoptic reports, which can record rainy days as zero (Gómez Osorio, 2026), amounts flagged as presumed instead of read (flags P, H and I), and values that failed a quality check (Durre et al., 2010) other than the spatial one, which cleans dense areas better than remote ones. The map predicts $y = \ln(\text{yearly total in mm} + 10)$. An error of 0.1 is about 10% of the yearly rain.

A network is a country's gauges, split by operator in the United States and Canada. A **wave** is one network and one cut-off year $T$ (1896, 1899, ..., 2019). In each wave:

- **Old stations** had opened by $T$. Where several lie within 1 km, only the first is kept.
- **New stations** opened in the three years after $T$.
- **All values** come from the single year $T + 4$.

![Rain gauges in Mexico, and how isolated hidden stations are](../figures/paper_0_idea.png)

**Figure 1.** The idea. (a) Rain gauges in Mexico that were open by 1974, and those that opened in the next three years. A map of the rain of 1978 is made from the grey stations and checked at the blue ones. (b) Share of places within a given distance of the nearest gauge that the map may use, over all maps: new stations, and old stations hidden in three ways. No rain value enters this panel.

A new station is dropped if it only replaced a gauge: if it lies within 1 km of any earlier station, or within 5 km of one that closed within a year of its opening. A wave counts with at least 40 old and 12 new stations, and with no more new stations than old ones. It is dropped if one year holds over two thirds of the openings, since that marks an archive starting and not stations opening. This leaves 278 waves in 15 countries, with 35,478 new stations. Each is new once. The median new station opened 16 km from the nearest open one, and old stations lie about as far from each other (15 km).

### 2.2 The map and the five methods

Each map is ordinary kriging (Cressie, 1993) from the 16 nearest old stations with an exponential variogram. A variogram says how fast the likeness of two places fades with their distance (its range), and how much two neighbouring gauges differ anyway (its nugget share). The range (50, 150 or 450 km) and the nugget share (0.1, 0.3 or 0.6) are chosen once per wave by leaving out up to 200 old stations. New stations are never used. The question is whether a method judges this map correctly, not which map is best.

**Table 2.** The five methods. All use the same random sample of up to 3,000 old stations per wave.

| Method | What it hides | Source |
| --- | --- | --- |
| Leave one out | One station | Everyday practice |
| Leave three out | A station and its 2 nearest | Our reading of leave-group-out with three level sets, which its authors suggest where nothing else is known (Liu et al., 2025) |
| 200 km blocks | Everything in the station's 200 km square | Roberts et al. (2017) |
| Distance matching | Nearest neighbours, until the nearest distances are spread like those of the new places | Milà et al. (2022) |
| Target weighting | One station. Errors are then weighted so that nearest distance and elevation are spread like those of the new places | A simple form of what Brenning and Suesse (2026) propose. Theirs weights errors from buffers of many sizes. It is in Section 6 |

A mapmaker would aim the last two at the whole map. Here they are aimed at the places that can be checked.

### 2.3 Promised error, real error and verdicts

The **promised error** of a method is its cross-validation estimate: the mean absolute error at the hidden stations. The **real error** is the map's mean absolute error at the new stations. For each country the **gap** is

$$G = \ln \frac{\text{promised error}}{\text{real error}},$$

with waves weighted by their number of new stations. In percent, −20% means a promise that was 20% too low. The variance of a gap allows for nearby stations through cells of 3 by 3 degrees (Appendix A). Thirteen countries have at least 20 new stations in 5 cells and count. They hold 35,444 of the new stations. Countries are averaged with a random-effects mean (Paule and Mandel, 1982) and a Hartung-Knapp interval (IntHout et al., 2014). A verdict on a method follows from this average:

- **Right within 10%:** the 90% interval lies within a factor of 1.1 either way.
- **Too low or too high:** the 99% interval excludes zero, and the method is not right.
- **Unclear:** anything else.

An average can be right while single cases are not. So we also give the **mean absolute gap** of the countries and, for single maps, the **root mean square gap** as a factor: 1.2 means that a promise for one map is typically off by a factor of 1.2. Intervals are at 99% for the five methods, at 98.3% for the three comparisons of Section 2.4, at 90% in the trials and in Section 6, and at 95% elsewhere. The registered intervals leave out differences between years. All intervals from Section 4 on count them.

### 2.4 Twins

To learn why a method is right or wrong, we compare each new station with old stations of the same wave, within 500 km, that have the same surroundings: similar distances to the 1st, 3rd and 8th nearest open station and a similar one-sidedness (0 if these lie all around, 1 if all on one side). There are two kinds. **Remote twins** already had such surroundings. **Hidden twins** have them once their nearest neighbours are hidden with them.

Each new station gets three twins of each kind, chosen from places and dates only. Of the new stations, 55% have both kinds, in 11 countries that count. If all three groups have the same error, new places are only farther away. If new stations differ from both, something about new places is not visible in their surroundings.

### 2.5 Order of work

As a placebo, a random fifth of the old stations was played as new in every wave. Leave-one-out should then promise their error exactly, and remote twins should share it. The gaps were −0.4% (95% interval −1.1 to 0.4%) and 0.6% (−0.4 to 1.6%). Had they not been close to zero, the method would have been repaired on old stations, and after two failed repairs the study would have stopped.

Made-up rain on the real station maps showed that the design could go either way. If new places are 15% harder to map, the three methods that came out as right would have come out as too low in 79 to 86% of 100 simulated worlds. A difference of 10% it would often miss.

The rain of new stations went straight into sealed files as the archive was read. The pre-registration, the code of the methods and the five promises for every wave were in a public repository on 23 December 2026 by 17:19 IST, and the code that opens the files by 17:32. They were opened once, right after. Commit times come from the author's computer, but GitHub's own log of pushes, on the repository's Activity page, shows when each version became public. The archive itself has always been public. So the record shows that the rules and the promises came before our results. That nobody had looked at the values rests on our word.

## 3. Where stations opened later

### 3.1 Three of five methods were right

**Table 3.** Promised error against real error where stations opened later, averaged over 13 countries with 35,444 new stations. Below zero the promise is too low, above zero too high. The second interval was not planned. It also counts differences between years. Countries then get other weights, so its centre lies up to 1 point from the gap. The last column is the 99% interval for one more country (Higgins et al., 2009).

| Method | Gap | 99% interval, as registered | Counting years, not planned | Verdict | Spread between countries | One more country |
| -------------------- | --------: | ----------------: | ----------------: | ------------------- | ------------: | -------------: |
| Leave one out | −3.4% | −9.7 to 3.3% | −9.6 to 2.4% | Right within 10% | 6 points | −21 to 19% |
| Leave three out | 9.5% | 3.0 to 16.5% | 2.8 to 16.4% | Too high | 5 points | −9 to 31% |
| 200 km blocks | 29.6% | 13.5 to 48.1% | 13.5 to 48.3% | Too high | 14 points | −17 to 103% |
| Distance matching | 0.1% | −7.0 to 7.8% | −7.1 to 6.4% | Right within 10% | 7 points | −21 to 26% |
| Target weighting | −0.3% | −6.9 to 6.9% | −7.0 to 5.3% | Right within 10% | 6 points | −19 to 23% |

![Promised error against real error for three uses of the map](../figures/paper_1_three_uses.png)

**Figure 2.** Promised error against real error for three uses of the map, averaged over countries, with 99% intervals. (a) The registered analysis. (b) Exploratory: new stations farther from the nearest gauge than 90% of the old ones are from theirs. The planned version of this panel is in Table 6. (c) Exploratory: new stations weighted to stand for the whole gauged area (Section 4.1). The intervals in (b) and (c) count differences between years. Blue circles are right within 10%, orange squares are too low or too high, and grey diamonds are unclear. The grey band is ±10%. The horizontal scale is logarithmic.

In plain numbers, and with all countries taken together, the map was off by about 14% of the yearly rain at the new stations. Leave-one-out had promised 13%, and 200 km blocks 19%. Averaged over countries, leave-one-out, distance matching and target weighting were right within 10% (Table 3, Figure 2a). Leaving out three was 9.5% too high, and 200 km blocks were 29.6% too high, more than the 12% that made-up rain had led us to expect. Counting differences between years changed no verdict.

Part of this could be foreseen. New stations opened about as far from the nearest gauge as old stations lie from theirs (Figure 1b), so leave-one-out had to be about right unless new places were peculiar. And the differences between the methods were fixed before the opening, as all are compared with the same real error. What the opening added is that, on average, new places are hardly peculiar.

The averages hide differences between countries (Table 11, Figure 8). Leave-one-out was 11% too low in the United States, which has 37% of the new stations, and 10% too high in Brazil. Each of the three right methods was within 10% in 9 of 13 countries. Blocks were more than 10% too high in 11 countries.

### 3.2 New places had nearly the error of old ones in the same surroundings

**Table 4.** The map's error in one group against another, averaged over 11 countries with 19,350 matched new stations.

| Pair | Difference | 98.3% interval | Verdict | Spread between countries |
| ---------------------------------- | ----------: | ------------------: | ---------- | ----------------: |
| New stations against remote twins | 2.0% | −2.8 to 7.0% | Same | 4 points |
| New stations against hidden twins | 0.0% | −4.7 to 5.0% | Same | 4 points |
| Remote twins against hidden twins | −2.7% | −5.9 to 0.7% | Same | 2 points |

![A new station, its twins, and the gaps between the three groups](../figures/paper_3_three_groups.png)

**Figure 3.** (a) A new Australian station of 1972 with a remote and a hidden twin. (b) Differences in the map's error between the three groups, averaged over 11 countries, with 98.3% intervals. The grey band is ±10%.

On average over countries, new stations, remote twins and hidden twins had the same error within 10% (Table 4, Figure 3). By the rules fixed in advance, this counts as “only farther away”. The intervals leave no room for new places being harder to map by more than about 7% on average than old stations in the same surroundings. This explains Section 3.1. Hiding one station at a time leaves it about as isolated as a new station, and hiding more promised too much. It also says when a method should fail: when the places of use are more isolated than the hidden stations.

Two cautions apply. First, the average over countries hides a lean. Weighted by stations, new stations had 4% more error than remote twins (95% interval 2 to 6%), mostly in the United States and Australia, and 1% more than hidden twins (−1 to 3%). Second, only 55% of the new stations have twins. The others were harder to map: compared afterwards within the same map and the same class of distance to the nearest gauge, their errors were 16% larger than those of new stations with twins (95% interval 7 to 25%, Appendix A). Old stations still spoke for them. A promise made for each place from the errors of the 30 nearest hidden stations, corrected as in Section 4.2, was right on average: −1.8% (98.3% interval −7.1 to 3.9%), against −1.9% (−5.8 to 2.1%) for those with twins.

### 3.3 Where the verdicts are fragile

Ten checks were fixed in advance (Appendix A). The verdicts for distance matching, target weighting and blocks held in all of them. With rain in mm instead of logs, leave-one-out (−7%) and leave-three-out (+6%) became unclear, and new stations had 6% more error than remote twins. Some checks that leave fewer matched stations made comparisons with twins unclear. After the opening we also changed the other fixed numbers of the design in 26 ways, one at a time. No verdict on a method changed (Appendix B). With a margin of 5% instead of 10%, leave-one-out would fail and the two aimed methods would still pass.

One rule matters more than all of these. Three waves with 4,473 new stations were left out by the plan because they have more new stations than old ones: volunteer networks in the United States and Canada as they grew. There the median new station opened 36 to 104 km from the nearest old one, while old stations lay 9 to 36 km apart. We looked at them afterwards. Leave-one-out promised 40 to 55% too little. With these waves its average becomes −5% (99% interval −13 to 4%), and its verdict becomes unclear. The other verdicts stay. So leave-one-out was right because most networks grew among their own stations, not because it always is.

## 4. Why a method goes wrong, and how to correct it

This section was worked out after the opening, so it is exploratory. The trials of Section 5 followed.

### 4.1 Three uses of one map

New stations open among old ones. Maps are also used farther away. We compared the methods for three uses:

- **Where stations opened later,** as above. The median place is 16 km from the nearest open station.
- **The most remote of these places:** new stations farther from the nearest gauge than 90% of the old stations are from theirs. They make up 14%, and the median one is 55 km away. Eleven countries have enough of them.
- **The whole gauged area:** random points in all 1-degree cells that ever held a gauge of the network. The median point is 34 km away. Nobody measured rain there. Instead, new stations are weighted so that their distances to the 1st and 8th nearest station are spread like those of the area. They can stand for 87% of it.

No fixed recipe is right for all three (Figure 2, Table 13). Leave-one-out was right for the first use, 29% too low for the second and 13% too low for the third, with an interval that just reaches zero (−24 to 0%). Blocks of 200 km were the reverse: 30% too high, close (−4%), and 19% too high. Distance matching and target weighting can be aimed at each use in turn. They averaged within 7% in all three, though at the most remote places their intervals are wide.

### 4.2 The uncertainty ratio

Kriging states an uncertainty $u$ for every place, the kriging standard error: how far the map is likely to be off there, given where the stations lie. It does not depend on the value at the place itself, so it is known both at the hidden stations and at the places of use. Suppose that the mean size of the error at a place is $s\,u$, with the same $s$ everywhere. A method then promises $s$ times the mean of $u$ at its hidden stations, while the user meets $s$ times the mean of $u$ at the places of use. We call

$$R = \frac{\text{mean } u \text{ at the hidden stations}}{\text{mean } u \text{ at the places of use}}$$

the **uncertainty ratio** of a method. At a hidden station, $u$ is worked out without the stations that the method hides with it. Where a method weights its errors, the upper mean has the same weights. So the method is off by the factor $R$, which is known before the truth is, and dividing the promise by $R$ **corrects** it.

In other words, a promise has three parts: a level (how large errors are at all), a shape (how they grow away from the stations) and a target (where the map is used). The corrected promise takes its level from the hidden stations, its shape from the model and its target from the use. In survey sampling this is a ratio estimate, with $u$ as the auxiliary variable (Särndal et al., 1992). For leave-one-out and squared errors it is, up to the form of the scale, an estimate that Pronzato and Rendas (2024) mention.

**The variogram must fit near and far.** The nine variograms among which the registered map chooses serve the map well, but not this purpose. Their nugget shares are 0.1 and more, and with these $u$ grows too slowly away from the stations. So we choose a variogram for the uncertainty, again on old stations only. We hide 1 to 20 of them together and take the one under which $u$ best follows the errors as the neighbours disappear (Appendix D). In 82% of the waves its nugget share is 0.05 or less. This is not a second model that a mapmaker would have to keep. When we made every map with this variogram too, so that $u$ is the kriging standard error of the map itself, the real errors for the three uses changed by less than 1% on average, and the corrected promise was off by −0.7, −2.3 and −0.9%, against −1.0, −2.8 and −0.6% with the registered map. The textbook way to fit a variogram, restricted maximum likelihood (REML; Patterson and Thompson, 1971), served nearly as well (Section 6).

### 4.3 How well the ratio foretold the gaps

![How far each method was off, foretold and found](../figures/paper_9_foretold.png)

**Figure 4.** The ratio against the truth. Each point is one method for one use or sample: the gap that its ratio foretells, and the gap found, averaged over countries (in b, for rain, over all stations). Bars are 90% intervals. The grey band is ±10%. The typical difference is a root mean square. (a) Exploratory: rain, 16 ways of hiding and three uses. (b) The first two trials of Section 5. (c) Maps from 100 stations, rain, nine methods and five samples. (d) Exploratory: maps from environmental data with kriged residuals (Appendix G). In (b) and (c) the rules, made public first, named leave-one-out only. The other methods follow the same recipe.

We tried 16 ways of hiding, among them groups of 1 to 40 stations and blocks of 25 to 400 km, for the three uses. The gaps differed from what the ratio foretold by 2 points typically and 7 at most (Figure 4a). Eight of these ways had a part in choosing the variogram, though on old stations only. For the other eight the typical difference was also 2 points. With the variogram of the registered map it would be 6 points over all 16, and the largest 20. On other data the typical difference was larger: 6 points in the first two trials, 3 on maps from 100 stations and 7 on environmental maps (Figure 4b to d).

Figure 4a looks stronger than it is, because all methods share one real error for each use. A harder check sorts all new places by $u$ into ten groups. From the first to the last, stated uncertainty rose from 0.75 to 1.6 times that at the hidden stations, and the real error rose from 0.78 to 1.6 times the promise of leave-one-out (Figure 9).

In single countries the ratio is less sure. The correction brought leave-one-out nearer to the truth in 23 of 37 cases (Table 12). At the most remote places the mean absolute gap of the countries fell from 39 to 16%. Distance matching left 19% there and target weighting 12% (Table 14). In Brazil the correction turned 7% too much into 44% too much. In the three growing networks of Section 3.3 the ratio foretold that leave-one-out would be 47, 35 and 31% too low, and it was 40, 42 and 55% too low.

## 5. Four trials with public rules

The ratio was then put to four trials. Their rules, limits and code were public before the values that decide them were read, with exceptions listed in Appendix E. The predictions concern leave-one-out, and in the fourth trial also one aimed method. Table 5 gives the outcome in short, Table 15 every prediction with its limits, and Appendix F the details.

None of the four is an independent test on fresh ground. The volunteer network of the United States gives 93% of the values in the first. The second shares 67% of its stations with the main study, so it is a trial on another quantity more than on other places. The outcome of the third was nearly certain, because 42 earlier years had agreed with the predictions by then. And the fourth uses the temperatures of the second, though no map had been made from a sample of them.

**Table 5.** The four trials in short: average gap of leave-one-out as it is and once divided by its ratio, and what came of the predictions by the rules. “Open” means that the interval did not lie inside the limits, but did not rule them out either. No prediction failed.

| Trial | What was new | Leave-one-out | Corrected | By the rules |
| ------------------------------------ | -------------------- | ------------------------ | ------------------ | -------------------- |
| Rain of 2024 and 2025, most remote places | Years not read before | −42% (−39% foretold) | −5% | All three predictions held |
| Yearly temperature, most remote places | Another quantity | −31% (−22% foretold) | −12% | One held, two stayed open |
| Rain, maps from 100 stations: random, moderate and strong clusters, half empty | 14 unread years, small samples | −11, −13, −34 and −44% | −3, −3, −2 and −5% | All held, as was nearly certain |
| – from the 100 oldest stations | 14 of 56 years unread | −15% | −4% | Held |
| Temperature, maps from 100 stations: random, moderate and strong clusters | Small samples of another quantity | −5, −8 and −25% | −1, 0 and 2% | Held |
| – half empty |  | −56% | −11% | Open |
| – from the 100 oldest stations |  | −21% | −13% | Open |

**New rain, and temperature.** The first two trials repeat the main study on the rain of 2024 and 2025 and on yearly mean temperature. In plain numbers, for the volunteer network: at the most remote places the map was off by 13% of the year's rain. Leave-one-out had promised 8%. Divided by its ratio, that becomes 13%. Errors grew with the stated uncertainty in both trials, but faster than in proportion: with the power 1.31, for rain (90% interval 1.22 to 1.41) and for temperature (1.19 to 1.43). So a promise for very remote places can still be too low after the correction. Over all new stations, where leave-one-out was nearly right, the correction did harm for rain: 3% too low became 7% too high. New places were also not quite like old ones for temperature. New thermometers had 8% larger errors than old ones that lie equally remote (98.3% interval 1 to 14%), and those had 5% smaller errors than old ones whose neighbours were hidden. By the reading fixed for the main study, old remote stations are then not like new ones.

**Small and clustered samples.** The dispute about cross-validation is mostly about small and clustered samples. So in every network with at least 300 rain stations in a year, we made a map from only 100 of them. The error is known at all the others, and these give an estimate of its average over the gauged area, with a station drawn in each 1-degree cell. The 100 stations were drawn at random, with moderate and with strong clusters, all as in de Bruin et al. (2022), and from one half of the network, so that the other half was empty. A fifth sample holds the 100 stations that opened first, the network as it once grew. The predictions were tried on 42 years that had been read before, made public, and then put to 14 unread years.

![Small and clustered samples](../figures/paper_8_clustered.png)

**Figure 5.** Maps made from 100 rain stations: promised error against real error. Black ticks show what the ratio of each method foretells. Below the line are leave-one-out corrected by its ratio, which the rules named in a slightly different form (Appendix F), and two rivals that they did not name (Section 6): target weighting with buffers, corrected, and the model's own error. The first four samples are averaged over 12 countries and 14 years not read before, the oldest stations over 18 countries and 56 years. Bars are 90% intervals over countries. Blue circles are right within 10%, orange squares are too low or too high (99% interval), and grey diamonds are unclear. The grey band is ±10%. The horizontal scale is logarithmic.

Leave-one-out was too low even for random samples, because stations crowd in some parts of the area: the median place of use lay 1.3 times as far from the nearest of the 100 as the median hidden station. For clustered samples it was 13 and 34% too low, and with half of the network empty 44%. Corrected by its ratio it was 2 to 5% too low (Figure 5). For one map the scatter is wide: leave-one-out was typically off by a factor of 1.2 to 2.1, and after the correction by 1.2 to 1.5.

**The same for temperature.** The fourth trial asked two things: whether the correction also works for small samples of another quantity, and whether it pays to aim a method first and to correct it then. Its rules became public on 24 December 2026 at 18:50 IST, and it ran once right after. For random and clustered samples the correction was right. With half of the network empty it left 11%, with a wide interval, and for the oldest stations 13%. Target weighting with buffers, corrected, was 4, 3, 1, 8 and 9% too low. As it is, it was just as good for the three easy samples (2, 2 and 4% too high) and far off with half of the network empty (28% too low). So correcting an aimed method pays only where the ratio is far from 1. The predictions about averages stayed open for both methods. The one about single maps held: each of eight methods came nearer to the truth once corrected, and leave-one-out went from being typically off by a factor of 1.70 to 1.32.

A look afterwards shows where the correction fell short. With half of the network empty it was in Canada, where the empty half can be the whole north. There 49% was left. In the other six countries together corrected leave-one-out was only 3% too low (−10 to 5%). For the oldest stations it stayed too low in 10 of 11 countries.

## 6. Which promise to use

This section was worked out after the third trial, and all of it is exploratory. Figure 6 takes the 18 settings of Sections 3 to 5: three uses for the rain of the main study and for temperature, two for the rain of 2024 and 2025, and five samples of 100 stations each for rain and for temperature. They are not independent, as they share stations and maps, and the ratio was found on the first of them. The typical factor is the root mean square by which the average gaps of a method are off. Nothing was tuned.

![Promises for a kriged map in 18 settings](../figures/paper_10_promises_compared.png)

**Figure 6.** Exploratory. Average gaps of eight promises in 18 settings, and the typical factor for mean absolute errors. Filled marks are judged on mean absolute errors, open ones on root mean square errors, for which the ratio compares root mean squares of $u$. Averages are over countries, for the rain of 2024 and 2025 over all stations. The grey band is ±10%. The numbers and their intervals are in Tables 22 and 24.

- **Not aimed.** Leave-one-out was up to 56% too low, typically off by a factor of 1.38.
- **Aimed by distance.** Distance matching was typically off by 1.12, target weighting of leave-one-out errors by 1.22 and the error profile over distance by 1.11. Target weighting with buffers, the form that its authors propose, did best (1.10). It was at most 9% off in 16 settings. In the other two, the networks with one half empty, it was 16 and 28% too low, because hardly any hidden station is as remote as the empty half.
- **Stated by the model.** The error that kriging states by itself, with a variogram and a scale fitted by REML, lay between 16% too low and 19% too high (1.09). For the rain of the main study it was 11 to 13% too high, because rain errors have long tails: the mean size of a standardised error was 0.74 of its root mean square, and not 0.80 as in a normal distribution. Judged on root mean square errors it lay between 17% too low and 4% too high.
- **Corrected by the ratio.** Leave-one-out was then within 7% in 16 settings, and 11% and 13% too low in the other two (1.06). Target weighting with buffers, corrected, was at most 9% off in all 18 (1.04).

**The ratio as a warning light.** Without the two half-empty networks, target weighting with buffers is typically off by 1.05 as it is and by 1.04 corrected, so there the division adds nothing. But the ratio tells the two cases apart before the truth is known. In the 16 settings where that method was right, its ratio lay between 0.92 and 1.06. In the two where it failed, the ratio was 0.84 and 0.78. Dividing by it cut the gaps from 16 to 0% and from 28 to 8%.

**What this leaves out.** These are averages. After the correction single countries were up to 44% off in the main study (Table 12). In the three growing networks of Section 3.3, which the 18 settings do not count, distance matching (3, 22 and 23% too low) came closer than corrected leave-one-out (14% too high, 10% and 35% too low). And the correction hangs on the variogram. With that of the registered map, whose nugget share is 0.1 or more, corrected leave-one-out was up to 32% too low (1.14). With one fitted by REML it was within 4 points of ours in 17 of the 18 settings, and 7 to 8 points lower in the other. The weights of Pronzato and Rendas (2024), made for squared errors, did about as well as the ratio on maps from 100 stations (Table 20).

**Maps made from environmental data.** Much of the debate is about maps that learn from height, climate or greenness, and random folds are said to flatter them (Ploton et al., 2020; Meyer and Pebesma, 2022). We made two such maps for each of the 143 waves since 1956, a random forest and the same with kriged residuals (Appendix G). Where stations opened later, random folds were 3% too low for both, folds of 200 km squares 22% and 24% too high, and folds of similar predictors 45% and 48%. At the most remote places random folds were 31% and 30% too low. For the map with kriged residuals the ratio foretold only 21%. With their errors weighted towards the places of use, random folds were 2 to 7% too low for both maps and all three uses.

## 7. What a mapmaker can do

1. **Say where the map will be used.** A method that is right for one use can be 30% off for another. If the places of use are about as isolated as the stations, leave-one-out will do.
2. **Otherwise aim the method at these places.** Weight the errors of buffers of many sizes, so that distances are spread like those of the places of use.
3. **Then look at the ratio.** Fit a variogram that follows errors near and far, by REML or as in Section 4.2. If the ratio of the aimed method is close to 1, use its promise as it is. If not, as where no hidden station is as remote as many places of use, divide the promise by it. It may still be too low where the map is least certain.
4. **Take the model's own error as a second opinion.** It shares the shape with the corrected promise, so if the two agree, that does not prove the shape right.
5. **Without a stated uncertainty,** as for a forest, weight the errors of random folds towards the places of use.
6. **Report the error by place,** or at least for near and remote places apart. For one map from 100 stations, expect even a good promise to be off by a factor of 1.2, and of 1.5 or more if a large part of the area has no station.

Blocks of 200 km look like the safe choice, but they were 30% too high where stations opened later, and with half of the network empty they were 32% too low for rain. A small tool in the repository works out the ratio for leave-one-out and for groups of up to 20 stations, from a table of stations and a table of places of use.

**An example from places alone.** The ratio needs places and a variogram, but no error. In the public archive 26 gauges of Saudi Arabia and 27 of Oman have reported rain in 2023 or later. Figure 7 shows by what factor the promise of leave-one-out would have to be multiplied at each place. For Saudi Arabia as a whole it would be about right, because its gauges lie about as far from each other as its places lie from them (medians of 159 and 139 km). But at the tenth of the country farthest from any gauge the error would be 1.9 times the promise (1.0 to 2.1 under all variograms of the study). The gauges of Oman lie closer together than its places lie to them (45 and 68 km), and the country as a whole needs a factor of 1.16 (1.01 to 1.24). These are forecasts. They reach beyond what we could check, and too few stations have opened later in either country to test them.

![What leave-one-out would promise too little in Saudi Arabia and Oman](../figures/paper_11_arabia.png)

**Figure 7.** Exploratory. The public rain gauges of Saudi Arabia and Oman that have reported in 2023 or later (dots), and the factor by which the promise of leave-one-out would have to be multiplied at each place. Solid lines mark a factor of 1, dashed lines one of 1.5. No rain value enters. The map would be kriged from the 16 nearest gauges, and its uncertainty is stated under the variogram chosen most often in this study (range 4,050 km, nugget share 0.005). Borders are simplified (Natural Earth).

## 8. Limits

- **Places.** The registered result holds where someone later chose to measure rain. The result for the whole gauged area in Section 4 is not observed: new stations are weighted to stand for it, which assumes that distance is all that matters. For maps from 100 stations it is estimated from measured errors in every gauged cell. Places far from any gauge were not checked at all.
- **Quantity and map.** Yearly rain and yearly temperature were tested, both from one archive. Both vary mostly over tens to hundreds of kilometres. Soil, plants or pollution can differ from one field or street to the next. The maps from environmental data were checked for rain only, with one kind of model, and at stations whose rain was known.
- **Hindsight.** The ratio was thought of after the opening, on the data of the main result, and so was the way of choosing its variogram (Appendix E). Section 6 came after the first three trials. One more is planned, with public rules: the rain of 2026.
- **Countries and maps.** Where stations opened later the averages are known to within 6 or 7 points (blocks 17). For the other two uses they are uncertain by 7 to 18 points. Countries differ by 5 to 14 points around the averages where stations opened later and by 5 to 20 points at the most remote places, and single maps by more.
- **Dates and reporting.** An opening year can be the first digitised year. This matters most before 1956, which holds 40% of the new stations. And only stations with a nearly full year count, 56% of the new and 75% of the old station-years. Leaving out the others may flatter every method a little: new stations that had gaps three years later already had 10% larger errors than those with a full year again (95% interval 2 to 18%).
- **Checks.** No person has checked the code yet, only separate Claude instances (Appendix H).

## 9. Conclusion

Where rain stations opened later, a map was on average about as wrong as at older stations that were as isolated, as far as the two could be compared. So old stations could speak for new ones, on average over countries, if the method looked where the map was used. Leave-one-out was right among the stations and too low farther out, in networks that more than doubled, and for clustered samples. Blocks were too high in some places and too low in others. No way of hiding stations is safe by itself.

For a kriged map one number tells beforehand how far a method is off on average: the ratio of the stated uncertainty at the hidden stations to that at the places of use. It works as a warning light for a method that is aimed at these places, and as a correction where such a method runs out of remote stations to hide. In the trials errors at the least certain places grew faster than stated, so a promise there can stay too low, and for temperature the question is not settled. For a single map every promise is rough.

## Data, code and use of AI

GHCN-Daily is public (https://doi.org/10.7289/V5D21VHZ). The yearly files were read on 23 December 2026, those for Section 5 on 24 December. Their sizes, dates and checksums and the station lists are in the repository, as the archive is updated daily. The pre-registrations, the amendments, the code of the study, the promises, the results, the later analyses, the benchmark and the tool are at https://github.com/muzammil-labs/farther-or-different. Its history, with GitHub's own log of pushes, shows that the rules and the promises were there before the results. The benchmark holds the 278 waves with the rain found at the new stations, and a script that scores any way of judging a map. A recent review calls for such benchmarks in this field (Nowosad et al., 2026).

**Use of AI.** Claude (Anthropic) searched the literature, proposed the designs, wrote the code, ran the analyses, made the figures and drafted this text. Separate Claude instances checked it, and two of them rebuilt the main results with their own code (Appendix H). None of this is peer review by people. The author chose the question, decided what was made public and when the sealed files were opened, and is responsible for the content.

**Licence.** Text and figures: CC BY 4.0. Code: MIT.

## Appendix A. Intervals, planned secondary analyses and robustness checks

**How the intervals are worked out.** For one country, let $A$ be the sum of the weighted errors at its hidden stations and $B$ the sum of the errors at its new stations, over all waves, so that $G = \ln(A/B)$. Each error is set against the mean of its wave. For every cell $c$ of 3 by 3 degrees, pooled over the waves, let

$$z_c = \frac{1}{A} \sum_{j \in c} (a_j - \bar a_j) - \frac{1}{B} \sum_{i \in c} (b_i - \bar b_i),$$

where $a_j$ is the weighted error of a hidden station, $b_i$ the error of a new one, and a bar marks the part that the mean of the wave gives to that station. With $C$ cells the registered variance is $V_1 = \frac{C}{C-1} \sum_c z_c^2$. It leaves out differences between waves. The intervals that count them use two-way clustering (Cameron et al., 2011). Let $z_t = A_t/A - B_t/B$ for each of the $T$ waves, and let $V_2$ be the same as $V_1$ with the cells of each wave kept apart. The variance is then $V_1 + \frac{T}{T-1} \sum_t z_t^2 - V_2$, or $V_1$ if that is larger.

In the comparison with twins, an old station that is a twin of several new ones enters once, with a weight of one third for each of them, and errors are set against the mean of the country. Countries get weights $1/(V + \tau^2)$, where $\tau^2$ is the variance between countries after Paule and Mandel (1982). For $k$ countries the Hartung-Knapp interval has $k-1$ degrees of freedom and is never narrower than the plain one. The range for one more country in Table 3 adds $\tau^2$ and has $k-2$.

**Table 6.** Planned secondary analyses. Gap in percent with its registered 99% interval.

| Analysis | Leave one out | Leave three out | 200 km blocks | Distance matching | Target weighting | Countries | Stations |
| ------------------ | -----------------------: | -----------------------: | -----------------------: | -----------------------: | -----------------------: | -----------: | ----------: |
| All new places | −3 (−10, 3) | 10 (3, 16) | 30 (13, 48) | 0 (−7, 8) | 0 (−7, 7) | 13 | 35,444 |
| Most remote new places | −28 (−43, −9) | −19 (−35, 1) | −2 (−20, 20) | −4 (−22, 18) | −2 (−13, 10) | 11 | 5,019 |
| New gauges at old places | 5 (−16, 31) | 20 (−7, 54) | 55 (7, 125) | 10 (−12, 37) | 7 (−17, 36) | 7 | 2,251 |
| Stations followed for 6 years: at first | −2 (−10, 7) | 11 (2, 21) | 31 (11, 53) | 2 (−6, 11) | 2 (−5, 9) | 13 | 21,638 |
| – 3 years later | −3 (−10, 5) | 9 (0, 20) | 27 (6, 53) | 1 (−5, 8) | 0 (−4, 5) | 13 | 21,638 |
| – 6 years later | −5 (−14, 5) | 7 (−4, 19) | 25 (4, 51) | −1 (−9, 8) | −2 (−9, 6) | 13 | 21,638 |
| Kriging with a trend on elevation | −4 (−11, 3) | 8 (2, 15) | 27 (9, 47) | −1 (−8, 7) | −1 (−7, 5) | 13 | 33,454 |

The gaps for the most remote places differ by up to 3 points from those in Table 13, because there the intervals, and with them the weights of the countries, count differences between years.

**New stations without twins.** The plan compared them with new stations that have twins in five classes of distance to the nearest old station (under 5, 5 to 10, 10 to 20, 20 to 50 and over 50 km), pooled over all countries. Their errors were 13, 17, 30, 33 and 39% larger. That mixes wet and dry countries, and beyond 50 km the two groups lie at different distances (medians of 85 and 63 km). So we compared them again within the same map and class, and averaged over countries: 10, 9, 19, 26 and 29% larger, and 16% over all classes (95% interval 7 to 25%, 12 countries). The promise from nearby hidden stations was right for them on average (Section 3.2). For the most remote of them there are too few to tell (0%, 98.3% interval −19 to 24%).

**Table 7.** The five methods under each pre-registered check. Gap in percent with its 99% interval. A star marks a verdict that differs from the registered analysis.

| Check | Leave one out | Leave three out | 200 km blocks | Distance matching | Target weighting | Countries | Stations |
| ------------------ | -----------------------: | -----------------------: | -----------------------: | -----------------------: | -----------------------: | -----------: | ----------: |
| As registered | −3.4 (−10, 3) | 9.5 (3, 16) | 29.6 (13, 48) | 0.1 (−7, 8) | −0.3 (−7, 7) | 13 | 35,444 |
| Root mean square instead of mean error | −2.9 (−11, 5) | 9.8 (3, 17) | 29.0 (15, 44) | 0.6 (−7, 9) | 0.6 (−8, 9) | 13 | 35,444 |
| Rain in mm instead of logs | −7.0 (−14, 1)* | 6.3 (−2, 15)* | 29.3 (15, 45) | −3.5 (−11, 4) | −4.3 (−10, 2) | 13 | 35,444 |
| Spatial quality check obeyed | −3.4 (−10, 3) | 9.5 (3, 16) | 29.7 (14, 48) | 0.2 (−7, 8) | −0.3 (−7, 7) | 13 | 35,443 |
| Outlier checks ignored | −3.3 (−10, 3) | 9.7 (3, 17) | 29.8 (14, 48) | 0.3 (−7, 8) | −0.1 (−7, 7) | 13 | 35,446 |
| At least 330 days | −4.1 (−9, 2) | 8.3 (2, 15) | 28.1 (12, 47) | −0.6 (−7, 6) | −1.1 (−7, 5) | 13 | 39,825 |
| At least 360 days | −3.1 (−9, 3) | 10.2 (4, 17) | 31.5 (18, 47) | 0.6 (−7, 8) | 0.1 (−7, 8) | 13 | 32,351 |
| All operators as one network | −1.5 (−7, 5) | 11.5 (4, 19) | 31.5 (14, 52) | 1.6 (−5, 9) | 0.6 (−6, 7) | 13 | 39,961 |
| From 1956 only | −3.9 (−9, 2) | 9.7 (3, 17) | 40.3 (25, 57) | −0.3 (−6, 6) | −1.2 (−7, 5) | 10 | 21,193 |

**Table 8.** The three groups under each check. Difference in percent with its 98.3% interval, stars as in Table 7. The last eight rows were planned secondary analyses without verdicts, the last six those of Table 6.

| Check | New against remote | New against hidden | Remote against hidden | Countries | Stations |
| ------------------------------ | -------------------: | -------------------: | -------------------: | -----------: | ----------: |
| As registered | 2.0 (−3, 7) | 0.0 (−5, 5) | −2.7 (−6, 1) | 11 | 19,350 |
| Root mean square instead of mean error | 2.9 (−4, 10) | −0.9 (−8, 6) | −3.0 (−7, 2) | 11 | 19,350 |
| Rain in mm instead of logs | 5.6 (0, 11)* | −1.0 (−4, 2) | −6.4 (−11, −1)* | 11 | 19,350 |
| Spatial quality check obeyed | 2.0 (−3, 7) | 0.0 (−5, 5) | −2.6 (−6, 1) | 11 | 19,349 |
| Outlier checks ignored | 2.0 (−3, 7) | 0.0 (−5, 5) | −2.7 (−6, 1) | 11 | 19,350 |
| At least 330 days | 2.6 (−2, 8) | 1.2 (−5, 8) | −1.2 (−9, 7) | 11 | 22,324 |
| At least 360 days | 2.2 (−2, 7) | −1.3 (−7, 5) | −2.9 (−7, 2) | 11 | 17,412 |
| All operators as one network | 1.9 (−3, 7) | 0.1 (−5, 5) | −2.4 (−5, 0) | 11 | 23,319 |
| From 1956 only | 0.7 (−7, 8) | −4.6 (−16, 8)* | −3.7 (−10, 3) | 10 | 12,216 |
| Limits for twins halved | −3.4 (−19, 16)* | −9.5 (−23, 6)* | −6.1 (−10, −2)* | 10 | 4,723 |
| Twins from anywhere in the network | 0.4 (−5, 6) | −2.6 (−8, 3) | −2.5 (−7, 2) | 12 | 27,535 |
| Twins within 200 m of elevation | 0.1 (−5, 5) | −1.9 (−7, 3) | −1.9 (−6, 2) | 11 | 13,777 |
| Most remote new places | 1.4 (−7, 10) | 1.9 (−7, 12) | −3.0 (−20, 17) | 9 | 1,871 |
| New gauges at old places | 0.7 (−18, 24) | −2.5 (−16, 13) | −2.7 (−11, 6) | 6 | 1,197 |
| Stations followed for 6 years: at first | 1.6 (−3, 7) | −1.8 (−7, 3) | −3.0 (−7, 1) | 11 | 11,620 |
| – 3 years later | 2.2 (−1, 6) | 0.9 (−3, 5) | −3.6 (−12, 6) | 11 | 11,602 |
| – 6 years later | 4.0 (−2, 10) | −0.5 (−10, 9) | −1.9 (−10, 7) | 11 | 11,521 |
| Kriging with a trend on elevation | 2.4 (−3, 8) | 0.6 (−3, 4) | −3.4 (−6, 0) | 11 | 17,926 |

With the limits for twins halved, a quarter of the matched stations was left. Both comparisons with new stations became unclear, and remote twins had 6% less error than hidden twins (−10 to −2%). From 1956 on, the comparison of new stations with hidden twins became unclear. Leaving out one country at a time changed no verdict for the five methods. Remote and hidden twins became “different by less than 10%” without Finland or without Germany (−3% in both cases).

**The three waves with more new than old stations** (Section 3.3, exploratory). The gaps, and in brackets what the ratio foretold, for the United States with cut-off years 2004 and 2007 and for Canada with 2013: leave-one-out −40, −42 and −55% (−47, −35, −31), leave-three-out −29, −29 and −34% (−37, −24, −7), 200 km blocks −3, −10 and −31% (−13, 0, −8), distance matching −3, −22 and −23% (−8, −11, −3), target weighting −10, −18 and −45% (−4, −6, 1). So here every method was too low. The ratio foretold it for leave-one-out, but only in part for the methods that aim at the new places.

**Two richer maps** were planned without a verdict. Kriging with a trend on elevation changed no gap by more than 3 points (Table 6). A random forest (Breiman, 2001) on position, elevation and the 8 nearest values gave the same pattern: ten random folds were right (−2%, −9 to 4%), and ten folds of 200 km blocks were too high (+29%, 11 to 49%).

## Appendix B. Every parameter, and what changes it makes

**Table 9.** Every fixed number, why it was chosen, and what else was tried. Values without a table or section were tried after the opening and are in Table 10.

| Parameter | Value | Reason | Also tried |
| ---------------- | -------------------- | ---------------------------------- | ------------------------------ |
| Years read | Every third, 1900 to 2023 | 42 files show every opening within three years, at a third of the download | Not varied |
| Days covered | 350 | Loses at most two weeks | 330, 360 (Table 7) |
| Predicted value | ln(mm + 10) | Rain errors grow with the amount. The 10 keeps deserts in range | mm (Table 7); + 1, + 50 |
| Same place | 1 km | Two gauges this close measure the same place | 0.2, 3 km |
| Moved gauge | 5 km and one year | A typical station move | 1, 10 km |
| Wave size | 40 old, 12 new | Enough to choose a variogram and average an error | 20 and 6; 100 and 30 |
| Archive rule | Two thirds in one year | An archive starts all at once | None; one half |
| Neighbours in the map | 16 | A common choice in local kriging | 8, 32 |
| Variogram | Best of 9 | Covers short to long range | 1 fixed; best of 42; 1,000 stations for the choice |
| Test stations a wave | 3,000 | Computing time | 1,000; two other random samples |
| Leave three out | 3 | Advised by its authors | 1 to 40 (Table 13) |
| Blocks | 200 km | A common size | 25 to 400 km (Table 13); grid moved by half a block |
| Target weighting | Distance and elevation in fifths | Both are known everywhere | Thirds; tenths; distance only |
| Twins | 3 of each kind within 500 km | Same region, less noise | 1, 10; 250 km; anywhere (Table 8) |
| Limits for twins | 0.20 for log distance, 0.29 for one-sidedness | A fifth of a log unit is about 20% in distance | Halved (Table 8); doubled |
| Variance cells | 3 by 3 degrees | About the reach of the errors | 1, 6 degrees |
| Country counts | 20 new stations in 5 cells | Fewer give no usable variance | 10; 100 |
| Verdict margin | 10% | A judgement: less than the gap between leave-one-out and blocks in simulations | 5% (Section 3.3) |

**Table 10.** Exploratory. One change at a time, with the registered value in brackets where a setting is named. Gaps in percent; a star marks a verdict that differs from the registered analysis. The last three gaps are new against remote twins, new against hidden twins, and remote against hidden twins. A dash means not worked out. Stations are all new stations, also those in countries with too few of them to count.

| Setting | Leave one out | Leave three out | 200 km blocks | Distance matching | Target weighting | New, remote | New, hidden | Remote, hidden | Countries | Stations |
| -------------------------------------------------- | --------: | --------: | ---------: | -----------: | -----------: | ---------: | ---------: | ----------: | ------------: | ----------: |
| As registered | −3.4 | 9.5 | 29.6 | 0.1 | −0.3 | 2.0 | 0.0 | −2.7 | 13 | 35,478 |
| 8 neighbours in the map (16) | −3.2 | 10.1 | 31.3 | 0.5 | 0.0 | 1.9 | 0.4 | −2.3 | 13 | 35,478 |
| 32 neighbours | −3.6 | 9.1 | 28.1 | −0.1 | −0.7 | 2.2 | 0.1 | −2.7 | 13 | 35,478 |
| One fixed variogram, 150 km and 0.3 (best of 9) | −3.3 | 7.9 | 26.8 | 0.0 | 0.3 | 2.3 | 0.3 | −3.1 | 13 | 35,478 |
| Best of 42 variograms | −3.7 | 9.6 | 30.0 | −0.1 | −0.7 | 2.0 | 0.1 | −2.7 | 13 | 35,478 |
| Variogram chosen on 1000 stations (200) | −3.4 | 9.7 | 29.6 | 0.2 | −0.3 | – | – | – | 13 | 35,478 |
| ln(mm + 1) (+ 10) | −3.3 | 9.7 | 30.6 | 0.3 | −0.1 | 1.9 | 0.0 | −2.7 | 13 | 35,478 |
| ln(mm + 50) | −3.7 | 9.3 | 29.4 | −0.1 | −0.6 | 2.4 | 0.0 | −2.9 | 13 | 35,478 |
| Same place within 0.2 km (1 km) | −3.5 | 9.3 | 29.4 | 0.0 | −0.4 | – | – | – | 13 | 36,588 |
| Same place within 3 km | −3.8 | 8.8 | 28.0 | 0.0 | −0.2 | – | – | – | 13 | 31,289 |
| Moved gauge within 1 km only (5 km) | −2.9 | 10.1 | 30.3 | 0.4 | −0.1 | – | – | – | 13 | 38,424 |
| Moved gauge within 10 km | −4.2 | 8.5 | 28.5 | −0.5 | −0.5 | – | – | – | 13 | 32,388 |
| Waves with 20 old and 6 new stations (40, 12) | −3.0 | 9.9 | 28.6 | 1.0 | 0.4 | – | – | – | 15 | 35,910 |
| Waves with 100 old and 30 new | −2.9 | 9.9 | 31.7 | 0.5 | −0.4 | – | – | – | 12 | 34,075 |
| No archive rule (two thirds) | −3.0 | 10.1 | 28.8 | 0.6 | −0.7 | – | – | – | 14 | 38,938 |
| Archive rule at one half | −3.0 | 10.0 | 34.1 | 1.0 | −0.4 | – | – | – | 12 | 28,717 |
| Another random sample | −3.3 | 9.8 | 29.8 | 0.3 | −0.2 | – | – | – | 13 | 35,478 |
| A third random sample | −3.4 | 9.8 | 29.8 | 0.3 | −0.1 | – | – | – | 13 | 35,478 |
| 1000 test stations a wave (3000) | −3.9 | 9.1 | 29.2 | −0.3 | −0.7 | – | – | – | 13 | 35,478 |
| Weighting on thirds (fifths) | −3.4 | 9.5 | 29.6 | 0.1 | −0.5 | – | – | – | 13 | 35,478 |
| Weighting on tenths | −3.4 | 9.5 | 29.6 | 0.1 | 0.3 | – | – | – | 13 | 35,478 |
| Weighting on distance only | −3.4 | 9.5 | 29.6 | 0.1 | −1.3 | – | – | – | 13 | 35,478 |
| Blocks moved by half a block | −3.4 | 9.5 | 28.5 | 0.1 | −0.3 | – | – | – | 13 | 35,478 |
| Variance over 1-degree cells (3) | −3.4 | 9.1 | 29.0 | 0.1 | −0.3 | 2.1 | 0.0 | −2.7 | 13 | 35,478 |
| Variance over 6-degree cells | −3.5 | 9.3 | 28.4 | 0.1 | −0.2 | 1.1 | −2.8 | −3.9 | 13 | 35,478 |
| Countries with 10 new stations (20) | −3.8 | 9.2 | 26.4 | −0.2 | −0.8 | 2.0 | 0.0 | −2.7 | 14 | 35,478 |
| Countries with 100 new stations | −2.6 | 10.1 | 34.7 | 0.8 | −0.2 | 1.7 | −0.1 | −2.7 | 10 | 35,478 |
| One twin of each kind (3) | −3.4 | 9.5 | 29.6 | 0.1 | −0.3 | −0.8 | −0.6 | 0.2 | 13 | 35,478 |
| Ten twins | −3.4 | 9.5 | 29.6 | 0.1 | −0.3 | 0.7 | −3.8* | −3.6 | 13 | 35,478 |
| Twins within 250 km (500) | −3.4 | 9.5 | 29.6 | 0.1 | −0.3 | 2.0 | −1.9 | −4.3* | 13 | 35,478 |
| Limits for twins doubled | −3.4 | 9.5 | 29.6 | 0.1 | −0.3 | 1.2 | −0.9 | −1.3 | 13 | 35,478 |

None of the 26 changes that touch the five methods altered one of their verdicts. Leave-one-out stayed between −4.2 and −2.6%, groups of three between 7.9 and 10.1%, blocks between 26.4 and 34.7%, distance matching between −0.5 and 1.0%, and target weighting between −1.3 and 0.4%. Fourteen changes were run for the twins, four of them for these alone, and two mattered. With ten twins instead of three, new stations against hidden twins became unclear (−3.8%). With twins from within 250 km, remote twins had 4.3% less error than hidden twins.

## Appendix C. Countries

**Table 11.** Gaps by country in percent. Matched stations have twins of both kinds. A dash marks countries with too few of them.

| Country | Waves | New | Matched | Leave one out | Leave three out | 200 km blocks | Distance matching | Target weighting | New, remote | New, hidden | Remote, hidden |
| -------------------- | --------: | ---------: | ----------: | --------: | --------: | ---------: | -----------: | -----------: | ---------: | ---------: | ----------: |
| United States | 70 | 13,254 | 7,200 | −11 | 4 | 30 | −7 | −7 | 6 | 1 | −5 |
| Australia | 36 | 9,115 | 5,987 | −4 | 9 | 59 | −3 | −3 | 5 | 2 | −3 |
| Brazil | 26 | 3,886 | 1,759 | 10 | 17 | 34 | 19 | 15 | −5 | −6 | −1 |
| Canada | 38 | 3,357 | 1,005 | −5 | 12 | 32 | −2 | −3 | 2 | 3 | 1 |
| Mexico | 25 | 2,622 | 1,450 | −7 | 3 | 29 | −6 | −6 | 7 | 9 | 1 |
| India | 17 | 914 | 559 | −12 | −2 | 19 | −10 | −10 | 4 | 3 | −1 |
| Sweden | 19 | 756 | 571 | −1 | 8 | 24 | 2 | 2 | 3 | 0 | −3 |
| South Africa | 14 | 650 | 292 | 7 | 18 | 35 | 12 | 7 | −7 | −6 | 1 |
| Germany | 17 | 426 | 322 | −2 | 21 | 49 | 2 | 2 | −1 | −23 | −22 |
| Finland | 5 | 271 | 172 | 8 | 15 | 36 | 9 | 10 | −14 | −8 | 7 |
| Russia | 4 | 84 | 8 | −14 | −1 | −7 | −6 | 10 | – | – | – |
| Norway | 4 | 72 | 33 | −5 | 14 | 45 | 0 | −1 | 12 | −4 | −14 |
| China | 1 | 37 | 3 | −30 | −25 | −27 | −27 | −29 | – | – | – |

**Table 12.** Exploratory. Leave-one-out by country for the three uses of Section 4.1, in percent: its gap, what the ratio foretold, and what is left once the promise is divided by the ratio. A dash marks countries with fewer than 20 of the most remote stations.

| Country | Opened later: gap | Fore-told | Left | Most remote: gap | Fore-told | Left | Whole area: gap | Fore-told | Left |
| ---------------------- | -----------: | -------: | ------: | -----------: | -------: | ------: | -----------: | -------: | ------: |
| United States | −11 | −4 | −6 | −49 | −35 | −22 | −29 | −21 | −11 |
| Australia | −4 | −1 | −3 | −39 | −35 | −5 | −31 | −27 | −5 |
| Brazil | 10 | −10 | 23 | 7 | −26 | 44 | 7 | −19 | 31 |
| Canada | −5 | 1 | −5 | −46 | −39 | −12 | −26 | −21 | −7 |
| Mexico | −7 | −2 | −6 | −26 | −29 | 4 | −17 | −18 | 1 |
| India | −12 | −2 | −10 | −33 | −19 | −17 | −16 | −3 | −13 |
| Sweden | −1 | 0 | 0 | −31 | −17 | −17 | 1 | −1 | 3 |
| South Africa | 7 | −6 | 14 | −11 | −30 | 26 | −2 | −10 | 9 |
| Germany | −2 | 0 | −2 | −7 | −8 | 2 | 2 | 0 | 2 |
| Finland | 8 | 0 | 8 | −21 | −14 | −8 | 2 | −3 | 5 |
| Russia | −14 | −11 | −3 | −23 | −29 | 8 | 2 | 8 | −6 |
| Norway | −5 | −3 | −2 | – | – | – | −13 | −3 | −11 |
| China | −30 | −14 | −18 | – | – | – | 3 | 14 | −10 |
| **Mean absolute gap** | 10 |  | 8 | 39 |  | 16 | 14 |  | 9 |

**The correction in single countries** (exploratory). It brought leave-one-out nearer to the truth in 8 of 13 countries where stations opened later, in 9 of 11 at the most remote places and in 6 of 13 over the whole gauged area. The mean absolute gap of the countries went from 10 to 8%, from 39 to 16% and from 14 to 9%. In Brazil the correction did harm in all three uses, because errors there grew less than stated (Appendix D).

![Promised error against real error by country](../figures/paper_2_by_country.png)

**Figure 8.** Promised error against real error by country, with 95% intervals that count differences between years. Blue circles are within 10% in that country, orange squares are not. Numbers in brackets are new stations. The diamond is the average with its 99% interval, and arrows mark intervals that leave the panel. The horizontal scale is logarithmic.

## Appendix D. More on Section 4

**The stated uncertainty.** Let the map give the weights $w_i$ to its 16 stations, which add up to one, and let $c(d) = (1-g)\,e^{-d/a}$ be the likeness of two places at distance $d$, for a variogram with range $a$, nugget share $g$ and a sill of 1. Then

$$u^2 = 1 - 2\sum_i w_i\, c(d_i) + \sum_i \sum_j w_i w_j\, c(d_{ij}) + g \sum_i w_i^2,$$

where $d_i$ is the distance from the place to station $i$, and $d_{ij}$ that between two stations. With the variogram of the map itself this is the ordinary kriging variance. The weights always come from that variogram, but $a$ and $g$ here come from the second one. It is chosen among ranges of 50 to 4,050 km and nugget shares of 0.001 to 0.8. We hide 1, 2, 3, 4, 6, 8, 12 or 20 stations around a place and take the variogram that gives these errors the highest likelihood, if their size is proportional to $u$. In 55% of the waves the longest range was chosen. The variogram is then almost a straight line at the distances that matter here.

**One variogram is enough** (Section 4.2). We made the maps of the main study and of all small samples again with the second variogram. Their real errors changed by −0.4, −0.9 and 0.0% for the three uses of rain, by −0.2 to −1.1% for the samples of 100 rain stations and by −2.0 to −3.1% for those of 100 thermometers. Leave-one-out divided by its ratio was then off by −0.7, −2.3 and −0.9% for the three uses, by −1.7, −1.8, −0.3, −3.6 and −3.1% for the samples of rain (random, moderate, strong, half empty, oldest), and by 0.1, 1.5, 5.2, −9.4 and −11.6% for those of temperature. With the maps of the study these numbers are −1.0, −2.8, −0.6, then −2.9, −2.8, −2.0, −4.9, −4.2, and −1.1, 0.0, 2.4, −11.1, −13.0%.

**The model's own error** (Section 6). Range, nugget share and sill are fitted by REML to at most 1,000 old stations of a wave, over the same ranges and nugget shares. For temperature the trend is part of the fit. Mean absolute errors are taken as 0.80 of the standard deviation, as for normal errors. The first run was on the rain of 2024 and 2025 and on mean absolute errors only. Root mean square errors were added when the promise came out 19% too high there. The variogram of REML has a nugget share of 0.05 or less in 83% of the waves, much like the second one. Real errors at new stations grew with the power 1.0 of its uncertainty (95% interval 0.7 to 1.3), and with 1.3 for temperature (0.9 to 1.7).

**Table 13.** Exploratory. Every method for three uses of the map: the gap in percent with its 99% interval, and beside it what the uncertainty ratio foretells. The errors are those of the registered map. The averages are over 13 countries, and over 11 for the most remote places. Groups count the station itself. The last three rows are aimed at the places of use.

| Method | Where stations opened later | Fore-told | The most remote of these | Fore-told | The whole gauged area | Fore-told |
| ---------------------- | ---------------------: | -------: | ---------------------: | -------: | ---------------------: | -------: |
| Leave one out | −4 (−10, 2) | −3 | −29 (−43, −11) | −27 | −13 (−24, 0) | −12 |
| Leave two out | 4 (−2, 10) | 4 | −24 (−39, −6) | −23 | −6 (−17, 7) | −6 |
| Leave three out | 9 (3, 16) | 9 | −21 (−36, −3) | −19 | −1 (−13, 13) | −2 |
| Leave four out | 14 (7, 21) | 13 | −18 (−33, 0) | −17 | 3 (−10, 17) | 1 |
| Leave six out | 20 (12, 28) | 19 | −14 (−29, 5) | −12 | 8 (−4, 22) | 7 |
| Leave eight out | 25 (16, 33) | 24 | −11 (−26, 8) | −9 | 12 (−1, 27) | 11 |
| Leave 12 out | 33 (24, 42) | 32 | −5 (−21, 13) | −3 | 19 (6, 33) | 18 |
| Leave 20 out | 44 (35, 55) | 43 | 2 (−13, 21) | 6 | 30 (16, 45) | 28 |
| Leave 40 out | 63 (49, 77) | 63 | 15 (−2, 35) | 21 | 46 (31, 63) | 46 |
| 25 km blocks | 2 (−4, 8) | 1 | −26 (−40, −8) | −25 | −8 (−19, 4) | −9 |
| 50 km blocks | 7 (−1, 16) | 6 | −22 (−36, −4) | −21 | −3 (−14, 10) | −4 |
| 100 km blocks | 15 (4, 27) | 14 | −16 (−31, 3) | −14 | 5 (−6, 17) | 4 |
| 200 km blocks | 30 (13, 48) | 28 | −4 (−21, 16) | −2 | 19 (8, 31) | 17 |
| 400 km blocks | 47 (22, 79) | 50 | 11 (−8, 33) | 18 | 39 (25, 56) | 42 |
| Distance matching | −1 (−7, 6) | 0 | −7 (−23, 13) | −7 | −5 (−14, 6) | −5 |
| Target weighting | −1 (−7, 5) | −1 | −5 (−15, 5) | −5 | −5 (−11, 2) | −4 |
| Leave one out, corrected | −1 (−8, 6) | – | −3 (−19, 16) | – | −1 (−10, 10) | – |

![Real errors grow with the stated uncertainty](figure_9.png)

**Figure 9.** Exploratory. All new places in ten equal groups, sorted by stated uncertainty. Each group has its own real error, averaged over the 5 to 10 countries with enough new stations in it, with a 95% interval. The line shows where the errors would lie if they grew in proportion.

**Table 14.** Exploratory. Ways to carry the errors of hidden stations to the places of use. None uses a new station. First the gap in percent, averaged over countries, with its 99% interval. Then the mean absolute gap of the countries. A promise of 0.72 of the real error is off by a factor of 1.39, which counts as 39% here and as a gap of −28% elsewhere. The last row is what chance alone would give there, since each real error comes from a sample of places.

| Way | Where stations opened later | Most remote | Whole gauged area | Mean absolute gap of countries: opened later | Most remote | Whole area |
| ---------------------------------- | -----------------: | --------------------: | ------------------: | ------------: | ---------: | ---------: |
| Leave one out, as it is | −4 (−10, 2) | −29 (−43, −11) | −13 (−24, 0) | 10 | 39 | 14 |
| Distance matching | −1 (−7, 6) | −7 (−23, 13) | −5 (−14, 6) | 9 | 19 | 10 |
| Target weighting | −1 (−7, 5) | −5 (−15, 5) | −5 (−11, 2) | 9 | 12 | 9 |
| Error profile over distance | −1 (−8, 6) | 6 (−8, 22) | −2 (−10, 8) | 8 | 17 | 10 |
| The same, from nine ways of hiding | −4 (−12, 6) | −9 (−24, 10) | −7 (−17, 4) | 12 | 20 | 15 |
| Errors of the 8 nearest hidden stations | −4 (−8, 1) | −15 (−25, −5) | −5 (−11, 1) | 5 | 18 | 9 |
| Error of the nearest hidden station | 0 (−4, 5) | −9 (−20, 5) | 1 (−5, 8) | 7 | 18 | 8 |
| Errors of the 30 nearest | −5 (−10, −1) | −19 (−30, −7) | −8 (−15, −1) | 8 | 22 | 9 |
| Leave one out, corrected by the ratio | −1 (−8, 6) | −3 (−19, 16) | −1 (−10, 10) | 8 | 16 | 9 |
| Combined: the 30 nearest errors and the correction | −2 (−6, 2) | 1 (−10, 13) | 1 (−5, 8) | 5 | 12 | 8 |
| Chance alone | – | – | – | 6 | 11 | 9 |

![How far a promise for one map is off](figure_10.png)

**Figure 10.** Exploratory. How far a promise for one map is off: root mean square gap over all maps with at least 100 new stations, or 30 of the most remote ones, as a factor. The grey band is chance: roughly how far even a promise that is right at every place would be off, because each error is a single draw. It comes from the scatter of the errors around the combined promise, in cells of 3 by 3 degrees, so regional errors of that promise may count as chance. For the whole area it also holds the difference between the area and the new stations that stand for it.

**The combined way.** Regions differ, and distances cannot show this. So we also made a promise for each place: the mean of $e_i / u_i$ over the 30 hidden stations nearest to it, times $u$ at the place, where $e_i$ and $u_i$ are the error and the uncertainty at a hidden station. Le Gratiet and Cannamela (2015) scale the kriging variance in a similar way, and Burt et al. (2025) use the errors of the nearest stations as they are. The mean absolute gap of the countries was 5%, 12% and 8% for the three uses, against 10%, 39% and 14% for leave-one-out (Table 14).

- **Level.** At equal stated uncertainty the real error at new places was 2% above the promise of leave-one-out (95% interval −2 to 5%).
- **Distances** tell the same story without any rain. The median station hidden alone is 15 km from the nearest gauge that the map may use, hidden in threes 28 km, and in 200 km blocks 52 km. The median places of use are 16, 29 (the part of the area that new stations stand for) and 55 km away.
- **Sizes.** The right group was one or two stations for the first use, about 17 for the most remote places and three or four for the whole area, and the right block about 25, 240 and 70 km wide. The authors of leave-group-out add themselves that no size is right in general (Liu et al., 2025). These sizes are rough. At the most remote places, any group of 4 to 40 stations and any block of 100 to 400 km is within the error.
- **The random forest** of Section 3.3 behaved like kriging. Its random folds were −3%, −26% and −12% off, its folds of 200 km blocks +29%, 0% and +20%. After target weighting, its random folds were −1%, −4% and −5% off.
- **The whole gauged area.** Other ways of weighting the new stations moved the results by at most 4 points. With the most isolated 13% of the area included, as far as new stations can stand for it, leave-one-out was 16% too low (−29 to −1%).
- **The ratio, country by country.** The difference between the gap and what was foretold averages to within 2% for all five registered methods where stations opened later and over the whole gauged area, and its 90% intervals lie inside ±10%. At the most remote places the averages are within 4%, but the intervals reach ±13% and are too wide for that claim. The power with which real errors grow ranges from 0.3 to 1.9 in single countries. Most of these powers are uncertain, but in Brazil errors clearly grew less than stated (0.5, standard error 0.2).
- **Distance alone** sums up the gaps less well than the stated uncertainty. A line fitted to the ratio of mean distances to the nearest station is off by 6% (root mean square) and by up to 11%.
- **Other choices of the variogram.** Four other ways of choosing it on old stations gave powers of 0.9 to 1.1 at new stations. With the variogram of the map itself the power was 1.3 (0.7 to 1.9). Real errors seemed to grow faster than the map stated, but the interval includes 1. The E-OBS maps of European rain and temperature were found to state too little uncertainty (Hofstra et al., 2009).
- **Root mean square errors.** The correction of Rabinowicz and Rosset (2022) adds a covariance term. Carried over to places unlike the data, for which it was not made, it becomes the difference of two mean kriging variances. With the sill, the scale of the variogram, taken from the leave-one-out errors, this is the same as multiplying the mean square error by the ratio of these variances. With our variogram it moved the gaps for the three uses from −3, −27 and −12% to 0, 2 and 1%.
- **Corrections.** Chance alone would give a mean absolute gap of 6%, 11% and 9%. No other way came as close for all three uses as the combined one. The plain mean of the 30 nearest errors repairs little more than a third of what leave-one-out gets wrong. Two other ways of drawing the profile also gave averages within 7%. Over the whole area the mean absolute gap was 8 to 10% for most ways other than the combined one. The settings of the published ways were fixed before the comparison was run. The variogram behind the correction was replaced afterwards (Appendix E).
- **Error bars.** Error bars can be scaled with the stated uncertainty. A range that covers 90% of the leave-one-out errors covered 88% of the errors where stations opened later, 86% over the whole area and 80% at the most remote places. Scaled by the stated uncertainty, the same range covered 88 to 89% in all three uses. On temperature the scaling helped only at the most remote places (Appendix F). Conformal intervals for computer experiments are scaled in the same way (Jaber et al., 2025), and unscaled ones can fail when calibration and target places differ (Tibshirani et al., 2019; Luo, 2026).
- **Single maps** (Figure 10). Where stations opened later, leave-one-out was off by a factor of 1.17, ways that look only at isolation by 1.15 to 1.17, and ways that take errors from nearby by 1.11 to 1.12. At the most remote places the combined way was off by 1.32, the correction alone by 1.39, and leave-one-out by 1.67. Chance alone would give about 1.09 and 1.14. The maps come from only ten networks, and from six at the most remote places. The errors of the 1 or 8 nearest hidden stations, without the correction, did as well for single maps as the combined way. The correction helped on average at the most remote places, where the nearest errors alone promised 9% and 15% too little. In Brazil, distance matching was 19% too high, but new stations with twins had only 6% less error than hidden twins from the same region. The root mean square gap of the combined way was smaller than that of leave-one-out by 0.04, 0.24 and 0.16, with 95% intervals of −0.02 to 0.10, −0.15 to 0.62 and 0.05 to 0.26. Only the last is clearly above zero.

## Appendix E. Departures from the plan

**The main study**

- **Amendment 1,** before the opening: the code now drops all replaced gauges that the text describes. It removed 655 of 36,133 new stations and moved no country's promise by more than 1.4%.
- **A claim that was too strong.** The plan says that, as far as our searches showed, nobody had checked these methods for maps of a measured quantity at places measured later. Later searches found two such checks, one of leave-one-out and one of random and block folds (Aelion et al., 2009; Tziachris et al., 2023).
- **Details the plan left open,** settled before the opening: a multi-day total that overlaps another amount is left out (0.3% of them). A wave in which target weighting finds no similar old station is left out for that method. This happened in two waves of side analyses, with one new station each.
- **After the opening,** and not in the plan: intervals that count differences between years, the promise for new stations without twins, the three waves with more new than old stations, all of Section 4 and Appendix D, and Table 10.
- **A choice made with the results in view, and replaced.** The stated uncertainty in Section 4 first came from a family of variograms (ranges of 450 to 4,050 km, nugget shares of 0.02 to 0.3) that we picked because errors then grew in proportion to it. We credited the long ranges. An audit showed that the small nugget share does it. The choice on old stations replaced that family. The results are nearly the same: with the first family the power at new stations was 1.1 (0.6 to 1.6), and over the 48 cases the logarithm of the gap was off by 0.02 (root mean square) and by 0.06 at most.

**The trials of Section 5**

- **What had been read before.** In the third trial the maps from the oldest stations use 56 years, of which 42 had been read for the main study. The prediction for them was made without a look at any. The fourth trial uses the temperatures of the second, but no map had been made from a sample of them. All other values that decide a prediction were read after its rules were public.
- **Drafts.** The rules for temperature had two earlier drafts, the first of them public. The predictions changed for the reasons above, and because made-up worlds showed that averages over about ten countries would mostly stay unclear. No temperature had been read by then.
- **Amendment 1 for temperature,** before the opening. In the placebo of Section 2.6, twins should share the error of old stations played as new. On the first random draw they missed it by 2.2% (95% interval 0.1 to 4.3%), where 2% was the limit. So nothing was opened. We then wrote down a stricter rule, that both averages over 40 new draws must be below 2%, and only after that made the draws. The averages were −0.1% and 0.3%, and the first rule would have passed in all 40. The rule and its outcome became public together, so their order rests on our word.
- **The rules of the fourth trial** changed twice before they became public. A separate instance checked them against the code and found gaps. And the prediction on single maps leaves out the error profile, because on made-up temperature it did not gain. Nothing was changed after that.
- **After the values were known,** and not in the rules: the combined way and the five methods of Table 17 for the rain of 2024 and 2025, the power without the least certain tenth, both trials with the variogram of the map itself, Figure 11b, the ratios of all methods other than leave-one-out in the third trial, all of Section 6, and the look at Canada in the fourth trial.

## Appendix F. The four trials in more detail

**Table 15.** Every prediction of the four trials and what was found, with 90% intervals. The predictions were public before the values that decide them were read, with two exceptions: 42 of the 56 years of the oldest rain stations had been read for the main study, and the temperatures of the fourth trial for the second. In brackets behind a prediction is the band in which the interval had to lie. The share is what was found over what was foretold, both as logarithms. For rain maps from 100 stations the predictions on corrected leave-one-out were made with and without the United States, and held in both. There the correction has the form of the rules, which differs from that of Section 4.2 by about 1 point.

| Prediction | Found | Verdict |
| ------------------------------------------------------------ | ------------------------------ | ---------- |
| **Rain of 2024 and 2025** |  |  |
| Errors grow with $u$ to the power 1 (±0.5) | 1.31 (1.22 to 1.41) | Holds |
| Most remote places: leave-one-out 39% too low (share found ±0.5) | 42% too low (34 to 48%); share 1.09 (0.84 to 1.35) | Holds |
| All new stations: nothing left after the correction (±15%) | 7% (2 to 12%) | Holds |
| **Yearly temperature** |  |  |
| Errors grow with $u$ to the power 1 (±0.5) | 1.31 (1.19 to 1.43) | Holds |
| Most remote places: leave-one-out 22% too low (share found ±0.6) | 31% too low (22 to 40%); share 1.51 (0.98 to 2.04) | Unclear |
| All new stations: nothing left after the correction (±10%) | −7% (−11 to −4%) | Unclear |
| **Rain, maps from 100 stations, 14 unread years** |  |  |
| Corrected leave-one-out right within 10% for random, moderate and strong samples | −4%, −4%, −2% | Holds |
| The same within a factor of 1.2 with half of the network empty | −5% (−12 to 2%) | Holds |
| Its largest gap is smaller than that of each of ten published ways | A factor of 1.05, next 1.12 | Holds |
| With the variogram of the map it is too low for strong samples and with half empty | −12% and −23% | Holds |
| **Rain, maps from the 100 oldest stations, 56 years** |  |  |
| Corrected leave-one-out within a factor of 1.2 | −5% (−10 to 1%) | Holds |
| Leave-one-out itself is too low, and further off | −15% (−23 to −7%) | Holds |
| **Yearly temperature, maps from 100 stations, 42 years** |  |  |
| Corrected leave-one-out right within 10% for random, moderate and strong samples | −1%, 0%, 2% | Holds |
| The same within a factor of 1.2 with half of the network empty | −11% (−27 to 8%) | Unclear |
| The same within a factor of 1.2 for the 100 oldest stations | −13% (−19 to −7%) | Unclear |
| Target weighting with buffers, corrected: right within 10% for the first three samples | −4%, −3%, −1% | Holds |
| The same within a factor of 1.2 with half of the network empty | −8% (−23 to 10%) | Unclear |
| The same within a factor of 1.2 for the 100 oldest stations | −9% (−14 to −4%) | Holds |
| For one map, each of eight methods is nearer to the truth once corrected | Eight of eight | Holds |

### New rain, and temperature

The first two trials repeat the main study on the rain of 2024 and 2025 (3,359 values at 2,390 new stations) and on yearly mean temperature in the 42 years of the main study (12,969 new stations with a full year in nine countries), with all waves taken together. For temperature the map is kriging on top of a plane in latitude and longitude and a line on elevation. Both trials predict that errors grow with the power 1 of the stated uncertainty, that at the most remote places leave-one-out is off by as much as the ratio foretells, and that over all new stations nothing is left after the correction. Only the first two predictions speak for the ratio. The third would hold without it, because new and old stations are about equally isolated.

**Table 16.** The first two trials side by side. Estimates with 90% intervals, and the verdicts. The bands around the named values were ±0.5, ±0.5 and ±15% for rain, and ±0.5, ±0.6 and ±10% for temperature. With the bands of the other trial, two predictions would hold in each. A star marks what the rules had not named.

|  | Rain of 2024 and 2025 | Temperature, 1900 to 2023 |
| ------------------------------------------------------ | -------------------------- | ------------------------------ |
| Growth: power of the stated uncertainty (named: 1) | 1.31 (1.22 to 1.41), holds | 1.31 (1.19 to 1.43), holds |
| Most remote places: share of the foretold gap (named: 1) | 1.09 (0.84 to 1.35), holds | 1.51 (0.98 to 2.04), unclear |
| Level: gap over all new stations that is left after the correction (named: 0%) | 7% (2 to 12%), holds | −7% (−11 to −4%), unclear |
| Leave-one-out at the most remote places: foretold | −39% | −22% |
| – found | −42% (−48 to −34%) | −31% (−40 to −22%) |
| – left after the correction | −5% | −12% |
| – left in the combined way | −3%* | −7% (−15 to 1%) |
| Leave-one-out over all new stations: foretold | −9% | −2% |
| – found | −3% (−7 to 2%) | −9% (−12 to −6%) |
| – left in the combined way | −2%* | −5% (−9 to −1%) |
| Values at new stations | 3,359, from 2,390 stations | 12,969, one a station |
| – at the most remote ones | 553, from 413 stations | 1,666, one a station |

![Two trials with the rules made public first](../figures/paper_6_two_tests.png)

**Figure 11.** The first two trials. (a) How far leave-one-out was off at the most remote new stations, foretold and found. The four years above the shaded part had a part in finding the ratio. (b) All new stations of both trials, each in ten equal groups sorted by stated uncertainty. Intervals are 90% and count cells of 3 by 3 degrees. In (a) they also count waves.

**The bands.** For rain they came from what past years would have given. For temperature they were set on 200 made-up worlds, so that a true prediction holds in at least 80% of them. They are wide: for temperature a useless ratio was rejected in 99.5% of made-up worlds, but one of half the strength still passed in 17.5%. So to hold means to lie near the named value, not at it. In four of the six predictions the interval leaves the value itself out.

**Faster growth.** Errors grew faster than the stated uncertainty mostly in the tenth of the places where the map is least certain, and mostly in North America. Without that tenth the power was 1.1 for rain (90% interval 0.9 to 1.3) and 0.9 for temperature (0.6 to 1.3), a check that the rules had not named. In the main study this did not show: there the real error at new places grew with the power 1.0 of the stated uncertainty (95% interval 0.8 to 1.2, averaged over countries), and the least certain tenth lay on the line (Figure 9). For temperature the gap at the most remote places was 19% foretold and 17% found when averaged over countries.

**Table 17.** All five methods in both trials: the gap in percent with its 90% interval, and below it what the ratio foretold. For rain all waves are taken together, and only leave-one-out was named in the rules. For temperature the averages are over 9 countries, and over 7 for the most remote places, with the weights of Table 13. They were announced without a verdict, and the ratios were saved before the opening.

| Method | Rain 2024 and 2025: all new stations | Rain 2024 and 2025: most remote | Temperature: where stations opened later | Temperature: most remote | Temperature: whole gauged area |
| ------------------------- | ------------------: | ------------------: | ------------------: | ------------------: | ------------------: |
| Leave one out | −3 (−7, 2) | −42 (−48, −34) | −4 (−8, 0) | −17 (−35, 5) | −11 (−16, −5) |
| – foretold | −9 | −39 | 0 | −19 | −5 |
| Leave three out | 17 (11, 23) | −30 (−38, −20) | 4 (−1, 9) | −12 (−29, 11) | −4 (−9, 1) |
| – foretold | 8 | −28 | 7 | −14 | 1 |
| 200 km blocks | 68 (57, 80) | 2 (−10, 16) | 7 (3, 12) | −7 (−28, 19) | 0 (−7, 6) |
| – foretold | 62 | 9 | 12 | −10 | 7 |
| Distance matching | 6 (1, 11) | −9 (−20, 3) | −2 (−6, 1) | −5 (−21, 14) | −8 (−13, −3) |
| – foretold | −2 | −7 | 1 | −4 | −2 |
| Target weighting | 2 (−3, 7) | −5 (−16, 8) | −2 (−6, 2) | 0 (−13, 15) | −6 (−10, −2) |
| – foretold | −2 | −7 | 0 | −4 | −2 |

On the unread rain, the ratios foretold the gaps at the most remote new places to within 3 points for four methods and 7 points for blocks. Over all new stations every promise was 4 to 9 points higher than foretold, the same shift as the level in Table 16.

**Stations not seen before.** Of the stations new in 2024 and 2025, 924 had been new in the main study too, in the year 2023. Those that opened after 2022, from which nothing had been read, gave nearly the same result: 39% foretold, 43% found.

**The variogram matters here too.** With the variogram of the map itself the powers would have been 1.7 for rain and 1.4 for temperature, and the shares of the foretold gap 1.4 and 1.7. All four lie farther from 1 than those in Table 16.

**Nearby errors without the correction.** For the rain of 2024 and 2025 they would have been 39% too low at the most remote places, hardly better than leave-one-out.

**Averages over countries.** With equal weight for every country the power was 1.0 for rain in the main study and 1.1 for temperature (95% interval 0.7 to 1.5). In the United States it was above 1 in all four earlier years that we ran under the same rules (1.1 to 1.3).

**The combined way.** Its promises for temperature had been saved before the opening, without a prediction about them. They were 7% too low at the most remote places (90% interval 15% too low to 1% too high) and 5% too low over all new stations. Leave-one-out was 31% and 9% too low. For the rain of 2024 and 2025 the same way would have been 3% and 2% too low, but the rules had not named it.

**The rest of Section 4 on temperature.** The rules announced these results without a verdict. They are averages over countries, for the three uses in the order of Table 13.

- **Where thermometers opened later,** leave-one-out (−5%), groups of three (+3%), distance matching (−3%) and target weighting (−2%) were right within 10%, and blocks (+6%) were unclear. These are the registered averages. In Table 17 countries have other weights, because differences between years are counted, and the gaps differ by 1 point.
- **For the whole gauged area** we had written down that leave-one-out should be right. It was 11% too low (99% interval −21 to 0%).
- **The ratio across methods.** Over the 16 ways of hiding stations and the three uses, the gap differed from what was foretold by 6 points (root mean square) and 16 at most. For rain this was 2 and 7. With the variogram of the map itself it was 5 and 12, so in these averages the second variogram did not help.
- **The mean absolute gap** of the countries was 7%, 35% and 11% for leave-one-out, 8%, 19% and 11% for the combined way, and chance alone gives 8%, 14% and 10%. So there was something to correct only at the most remote places. The other ways of Table 14 were off by 16 to 28% there.
- **Single maps.** Leave-one-out was off by a factor of 1.24, 1.92 and 1.35, the combined way by 1.13, 1.24 and 1.21, and chance gives 1.08, 1.17 and 1.16. These maps come from five networks, and from three at the most remote places, so the gains are uncertain.
- **Error bars.** A range that covers 90% of the leave-one-out errors covered 87%, 84% and 86% of the errors at the places of use. Scaled by the stated uncertainty it covered 85%, 90% and 82%.
- **Where the power came from.** It was 1.3 at places that were on the rain study's list of new stations of the same year, 1.0 (90% interval 0.7 to 1.4) at the other 2,882 stations, and 0.8 (0.4 to 1.1) outside North America. That list holds 78% of the stations. The 67% of Section 5 are those that also had a full year of rain.

### Small and clustered samples of rain

**Table 18.** Maps made from 100 stations: the gap in percent with its 90% interval. The first four samples are averaged over 12 countries in 14 years not read before, the oldest stations over 18 countries in 56 years. A star marks a promise that is too low or too high (99% interval). A dagger marks what was worked out after the trial. The correction in the form of the rules is in Tables 15 and 20.

| Way | Random | Moderate clusters | Strong clusters | Half empty | Oldest stations |
| ------------------------ | --------------------: | --------------------: | --------------------: | --------------------: | --------------------: |
| Leave one out | −11 (−14, −7)* | −13 (−17, −9)* | −34 (−40, −28)* | −44 (−49, −37)* | −15 (−23, −7)* |
| Ten random folds | −9 (−13, −5)* | −12 (−16, −8)* | −33 (−39, −27)* | −43 (−48, −37)* | −14 (−21, −6)* |
| 200 km blocks | 2 (−2, 6) | 1 (−4, 6) | −15 (−21, −7)* | −32 (−39, −25)* | 0 (−9, 11) |
| Distance matching | −4 (−7, 0) | −4 (−6, −1) | −5 (−7, −2) | −19 (−24, −13)* | −5 (−10, 1) |
| Matched folds | −5 (−9, −2) | −6 (−9, −2) | −6 (−8, −4) | −23 (−28, −17)* | −7 (−13, −1) |
| Target weighting | −3 (−5, −1) | −4 (−6, −2) | −8 (−13, −4)* | −34 (−38, −29)* | −6 (−10, −1) |
| The same, with buffers | 1 (−3, 4) | 1 (−2, 3) | 0 (−4, 3) | −16 (−21, −10)* | 0 (−5, 6) |
| Weighting by intensity | 2 (0, 5) | 1 (−2, 3) | −20 (−25, −14)* | −40 (−44, −35)* | −2 (−8, 3) |
| Uneven variance | 10 (4, 17) | 8 (1, 15) | −13 (−20, −6)* | −30 (−35, −26)* | 5 (−2, 12) |
| Error profile | −11 (−15, −6)* | −9 (−13, −5)* | −8 (−10, −5)* | −2 (−9, 5) | −9 (−16, −2) |
| Leave one out, corrected† | −3 (−5, 0) | −3 (−4, −1) | −2 (−5, 1) | −5 (−12, 2) | −4 (−9, 1) |
| The same, map's variogram† | −5 (−8, −2) | −5 (−7, −3) | −11 (−16, −7)* | −22 (−29, −15)* | −7 (−12, −1) |
| Combined way | −6 (−9, −3) | −6 (−7, −4) | −4 (−7, −1) | −10 (−18, −1) | −6 (−10, −3) |
| With buffers, corrected† | −2 (−5, 2) | −1 (−4, 1) | 0 (−4, 3) | 0 (−7, 7) | −1 (−6, 4) |
| The model's own error† | 5 (1, 9) | 6 (2, 10) | 9 (5, 13)* | 1 (−6, 9) | 5 (−1, 11) |

**Set-up.** The networks are those with at least 300 stations with a full year, one for each km. Each network and year gives four draws of each sample. The network is first cut into 100 groups of neighbouring stations by k-means. A moderate sample has 50 stations from 20 of the groups and 50 from the others, a strong one 90 from 10 and 10 from the others, or from more groups where 10 hold too few. The oldest sample needs 150 stations, and there is one for each network and year. The error is averaged over the area: a 1-degree cell with stations, drawn by its area, then a random station in it, 1,500 times. A check in the repository shows that no promise changes when the rain at these places does. Averages are worked out as in Section 2.3, with the years as units within a country. Countries need four years: 12 of 14 have them for the first four samples, and all 18 for the oldest stations.

**Order of work.** The trial was first played on 14 years that had been read before (1906, 1915, ..., 2023). Then we wrote the predictions for the first four samples. The 28 other years read before agreed with all of them. In 300 draws of 14 years from these 42, all held together in 88%, and one or more failed in 3%. The 14 unread years were 1905, 1914, ..., 2022. They bring new rain, but the same kinds of sample and mostly the same stations, and guard against a lucky draw only. In them alone, the promise for the oldest stations was 19% too low, and 6% once corrected.

**The form of the rules.** The rules wrote the correction as the mean of $e_i / u_i$ at the hidden stations, times the mean of $u$ at the places of use. In this form it stands in Table 15 for this trial and in one row of Table 20. Everywhere else the promise is divided by $R$. For the five samples the form of the rules gave −4, −4, −2, −5 and −5%, and the other −3, −3, −2, −5 and −4%. Over all settings the averages of the two forms differ by at most 1.5 points for mean absolute errors, and by at most 5.2 points for root mean square errors. In all 42 years read before, the form of the rules was 4%, 4%, 4% and 5% too low for the first four samples.

**The oldest stations.** By the 10% limit of the main study corrected leave-one-out is unclear there. Target weighting from nine ways of hiding (0%) and weighting by sampling intensity (−2%) are right. The mean absolute gap of the countries was 10% for corrected leave-one-out and 20% for leave-one-out as it is. In Australia they were 31% and 57% too low, in South Africa 31% too high and 5% too low. The correction brought the average nearer to the truth in 14 of the 18 countries. Where many stations opened in the same year, the draw is random: for 22% of the stations in these maps, and for nearly all in India and Japan. On average 85% of the stations that check a map opened in a later year than the last of its 100.

**One map.** In the order of Table 18, leave-one-out was off by a factor of 1.22, 1.26, 1.71, 2.10 and 1.51, and once corrected by 1.15, 1.16, 1.23, 1.52 and 1.26. Taken over all five samples, with equal weight, the nine methods were off by 1.29 to 1.60 as they are and by 1.27 to 1.33 once corrected (Table 19). Each of them was nearer to the truth once corrected.

**An empty half.** When 100 stations come from one half of the network, the other half covers 25 to 89% of the gauged area, and 55% on average.

**Table 19.** Exploratory. Maps from 100 stations: average gaps in percent, for mean absolute errors. The last column is the root mean square gap of single maps as a factor, over all five samples with equal weight. “To” joins the lowest and the highest of nine methods. Intervals are in Tables 18 and 20.

| Promise | Random | Moderate clusters | Strong clusters | Half empty | Oldest stations | Single maps |
| -------------------------------- | ------------: | ------------: | ------------: | ------------: | ------------: | --------------: |
| Leave one out | −11 | −13 | −34 | −44 | −15 | 1.60 |
| – corrected | −3 | −3 | −2 | −5 | −4 | 1.28 |
| Distance matching | −4 | −4 | −5 | −19 | −5 | 1.30 |
| – corrected | −2 | −2 | −2 | −5 | −2 | 1.27 |
| Target weighting, with buffers | 1 | 1 | 0 | −16 | 0 | 1.29 |
| – corrected | −2 | −1 | 0 | 0 | −1 | 1.28 |
| Nine methods, lowest to highest | −11 to 2 | −13 to 1 | −34 to 0 | −44 to −2 | −15 to 0 | 1.29 to 1.60 |
| – corrected | −7 to −2 | −5 to −1 | −4 to 0 | −5 to 8 | −5 to −1 | 1.27 to 1.33 |
| The model's own error | 5 | 6 | 9 | 1 | 5 | 1.29 |

**The ratios of nine methods.** Of the ten published ways in Table 18 nine average errors at hidden stations, and so have a ratio of their own. The model with uneven variance is left out, as it does not average errors. Distance matching was within 5% for four of the five samples, and target weighting with errors from nine ways of hiding within 1%. With half of the network empty they were 19% and 16% too low, where their ratios foretold 13% and 15%. Over the five samples the gaps of the nine methods differed from what the ratios foretold by 3 points (root mean square) and by 7 at most. As they are, the averages of the nine differ by up to a factor of 1.74. Corrected, each comes within 8% of the truth. We also let the ratio choose the method: of the nine promises for a map, take the one whose ratio is nearest to 1, as it is. That gave −3, −2, −2, −3 and −2% for the five samples. But with half of the network empty it rests on the error profile, chosen in 63% of the maps, and gave −15% without it. So choosing a method does not replace the correction.

**Table 20.** Exploratory. The correction and its closest rivals on maps from 100 stations, for root mean square and for mean absolute errors: the gap in percent with its 90% interval, and the root mean square gap of single maps as in Table 19. The correction and the weights of Pronzato and Rendas (2024) use the second variogram, unless they are marked with REML or with the map's variogram. The model's own error uses REML. The form of the rules is explained above.

| Promise | Random | Moderate clusters | Strong clusters | Half empty | Oldest stations | Single maps |
| ----------------- | --------------------: | --------------------: | --------------------: | --------------------: | --------------------: | --------: |
| **Root mean square** |  |  |  |  |  |  |
| Leave one out | −12 (−15, −8) | −14 (−18, −10) | −33 (−39, −27) | −44 (−50, −38) | −15 (−23, −7) | 1.63 |
| – corrected | −4 (−7, 0) | −3 (−5, −1) | −1 (−4, 2) | 1 (−7, 10) | −3 (−9, 3) | 1.34 |
| – with REML | −4 (−8, 0) | −3 (−6, 0) | −1 (−4, 1) | −1 (−10, 8) | −2 (−8, 5) | 1.32 |
| – with the map's | −6 (−9, −3) | −5 (−8, −3) | −11 (−14, −7) | −22 (−29, −13) | −6 (−13, 0) | 1.39 |
| – form of the rules | −5 (−9, −1) | −4 (−6, −1) | −1 (−4, 2) | 0 (−8, 9) | −4 (−10, 2) | 1.34 |
| Pronzato, Rendas | −5 (−9, −2) | −4 (−6, −2) | −2 (−5, 1) | −1 (−9, 8) | −4 (−10, 2) | 1.34 |
| – with REML | −6 (−10, −2) | −5 (−8, −1) | −2 (−4, 1) | −2 (−11, 7) | −3 (−9, 4) | 1.32 |
| – with the map's | −9 (−12, −5) | −8 (−11, −5) | −13 (−17, −9) | −23 (−30, −14) | −9 (−15, −1) | 1.42 |
| Model's own error | −5 (−10, −1) | −4 (−7, 0) | 0 (−2, 3) | −1 (−10, 9) | −2 (−9, 6) | 1.32 |
| **Mean absolute** |  |  |  |  |  |  |
| Leave one out | −11 (−14, −7) | −13 (−17, −9) | −34 (−40, −28) | −44 (−49, −37) | −15 (−23, −7) | 1.60 |
| – corrected | −3 (−5, 0) | −3 (−4, −1) | −2 (−5, 1) | −5 (−12, 2) | −4 (−9, 1) | 1.28 |
| – with REML | −3 (−6, 0) | −3 (−5, −1) | −1 (−4, 1) | −6 (−13, 2) | −3 (−8, 2) | 1.27 |
| – with the map's | −5 (−8, −2) | −5 (−7, −3) | −11 (−16, −7) | −22 (−29, −15) | −7 (−12, −1) | 1.35 |
| – form of the rules | −4 (−6, −1) | −4 (−5, −2) | −2 (−5, 1) | −5 (−12, 2) | −5 (−10, 1) | 1.29 |
| Model's own error | 5 (1, 9) | 6 (2, 10) | 9 (5, 13) | 1 (−6, 9) | 5 (−1, 11) | 1.29 |

**The rivals.** All use the maps, draws and places of the third trial. The weights of Pronzato and Rendas (2024) turn squared leave-one-out errors into the best linear estimate of the mean squared error at the places of use, for a Gaussian process with a known variogram. We give them the second variogram, that of REML and that of the map. The authors found their simpler estimates generally weaker than the weights. In Table 20, for root mean squares, two rows are of that kind: the form of the rules, with a scale from the leave-one-out errors, and the model's own error, with a scale from REML. On our maps neither is weaker than the weights.

**Target weighting** was tried in two forms: with leave-one-out errors, as in the main study, and with buffers, as its authors propose. The buffers are nine ways of hiding, a station alone or with its neighbours, 1 to 40 in all. For the settings with new stations the second form was worked out last, after a reader of draft 13 had missed it.

**The two ways of de Bruin et al. (2022)** did best in their study. Their third, a model with even variance, is not tried here. Weighting by sampling intensity gives each error of ten random folds a weight of one over the density of the sample there, with a kernel width after Cronie and van Lieshout (2018), as in the original. In the model with uneven variance, the size of the residuals is a smooth function of that density, and the standardised residuals are kriged. We work out the mean absolute error directly instead of simulating fields, and smooth in a way that suits 100 stations.

**Other settings** of three published ways were tried on the first 14 years. The best profile, from one to four hidden stations, was off by 8% at most, against 11% for the one in Table 18 and 6% for corrected leave-one-out in the form of the rules. A finer search for matched folds and long tails in the model with uneven variance did not help.

**A first version** had ten tight clusters of ten stations, and averaged the error over stations instead of the area. There corrected leave-one-out was 2% too low for random samples, 7% for clusters and 4% with half of the network empty. Mapmakers ask about published samples and about the area, so we changed to these and left the ratio as it was.

### Small and clustered samples of temperature

**Table 21.** Maps of yearly temperature made from 100 stations: the gap in percent with its 90% interval. The first four samples are averaged over 7 countries, the oldest stations over 11, in 42 years. A star marks a promise that is too low or too high (99% interval). The rules made predictions for leave-one-out and for target weighting with buffers, both corrected.

| Way | Random | Moderate clusters | Strong clusters | Half empty | Oldest stations |
| ------------------------ | --------------------: | --------------------: | --------------------: | --------------------: | --------------------: |
| Leave one out | −5 (−8, −2) | −8 (−11, −4)* | −25 (−32, −16)* | −56 (−68, −39)* | −21 (−26, −15)* |
| – corrected | −1 (−3, 0) | 0 (−1, 1) | 2 (0, 5) | −11 (−27, 8) | −13 (−19, −7)* |
| Ten random folds | −3 (−6, 0) | −6 (−9, −3)* | −24 (−31, −15)* | −55 (−68, −39)* | −19 (−25, −14)* |
| – corrected | −1 (−3, 0) | 0 (−1, 1) | 2 (0, 5) | −11 (−27, 8) | −13 (−19, −7)* |
| 200 km blocks | 2 (−1, 5) | 0 (−4, 5) | −14 (−23, −4) | −52 (−66, −32)* | −14 (−20, −8)* |
| – corrected | −3 (−6, 0) | −2 (−4, 1) | 1 (−2, 4) | −12 (−28, 8) | −13 (−18, −8)* |
| Distance matching | −1 (−3, 1) | −1 (−3, 0) | −1 (−2, 0) | −30 (−42, −14) | −15 (−20, −9)* |
| – corrected | −1 (−3, 0) | −1 (−2, 0) | 0 (−3, 2) | −9 (−24, 9) | −13 (−19, −6) |
| Matched folds | −3 (−6, 0) | −4 (−5, −2) | −2 (−5, 0) | −44 (−56, −27)* | −17 (−22, −12)* |
| – corrected | −2 (−3, 0) | −1 (−3, 1) | −1 (−3, 2) | −14 (−29, 5) | −13 (−19, −7)* |
| Target weighting | −1 (−3, 1) | 0 (−3, 2) | 0 (−4, 5) | −51 (−62, −36)* | −14 (−19, −8)* |
| – corrected | −1 (−3, 0) | 0 (−2, 2) | 2 (−2, 6) | −11 (−27, 7) | −10 (−16, −4) |
| The same, with buffers | 2 (−2, 7) | 2 (−2, 6) | 4 (−1, 10) | −28 (−39, −15)* | −8 (−13, −3) |
| – corrected | −4 (−7, 0) | −3 (−7, 1) | −1 (−6, 3) | −8 (−23, 10) | −9 (−14, −4)* |
| Weighting by intensity | 6 (2, 10) | 5 (1, 9) | −9 (−15, −3) | −53 (−65, −37)* | −13 (−19, −7)* |
| – corrected | −1 (−2, 1) | 1 (−1, 3) | 4 (1, 7) | −12 (−27, 7) | −13 (−19, −6)* |
| Error profile | −11 (−14, −8)* | −11 (−14, −7)* | −6 (−10, −3)* | −12 (−24, 3) | −20 (−24, −15)* |
| – corrected | −9 (−12, −6)* | −7 (−11, −4)* | −4 (−7, 0) | 0 (−16, 19) | −15 (−20, −10)* |
| Leave one out, corrected with REML | −2 (−3, 0) | −1 (−3, 0) | −1 (−4, 2) | −18 (−32, 0) | −14 (−20, −8)* |
| The model's own error | −2 (−6, 3) | 0 (−4, 4) | 2 (−3, 7) | −16 (−31, 3) | −12 (−18, −7)* |

**Set-up.** The samples, the places of use, the draws, the methods and the way of choosing the second variogram are those of the third trial. The values and the maps are those of the second: yearly means at stations with twelve complete months, a plane in latitude and longitude, a line on elevation, and kriging of what these leave over. For every hidden station the trend is fitted again without the stations that its method hides. From 100 stations the trend is itself uncertain, so its weights enter the stated uncertainty here. The first four samples have 872 maps each, from 218 networks and years in seven countries, and the oldest stations 296 in 11 countries. Four of the ten networks behind the first four samples lie in the United States, which counts as one country.

**What was expected.** On four made-up worlds all 40 verdicts on the two corrected methods held. These worlds meet every assumption of the model. The rules also expected the corrected promises to be a few percent too low and some verdicts to stay unclear, because corrected leave-one-out had been 6% too low for the whole gauged area in the second trial.

**The oldest stations.** The limit there was a factor of 1.2, and the interval for corrected leave-one-out just crosses it. In the words of the main study both corrected methods are still too low there, as their 99% intervals exclude zero. The correction brought leave-one-out nearer to the truth in 10 of 11 countries.

**Rivals.** Over the five samples the model's own error was typically off by 1.10, and the method whose ratio is nearest to 1, as it is, by 1.09, against 1.09 for corrected leave-one-out and 1.06 for the aimed and corrected method. For root mean square errors it was 1.14 for the model's own error, 1.08 for the weights of Pronzato and Rendas and 1.07 for corrected leave-one-out.

**A recount** with separate code built 60 of the maps from the oldest stations again. The number of stations agrees in all, and leave-one-out exactly in the 12 maps where no draw was needed.

### The promises of Section 6

**Table 22.** Exploratory. The numbers behind Figure 6 for mean absolute errors, published methods: the gap in percent with its 90% interval. Averages are over 13 countries for rain (11 at the most remote places), 9 for temperature (7), 12 for the rain maps from 100 stations (18 for the oldest stations), and 7 for those of temperature (11). For the rain of 2024 and 2025 all waves are taken together.

| Setting | Leave one out | Distance matching | Target weighting | Error profile | Target weighting with buffers |
| ------------------------ | --------------------: | --------------------: | --------------------: | --------------------: | --------------------: |
| Rain: opened later | −4 (−7, 0) | −1 (−4, 3) | −1 (−5, 3) | −4 (−9, 2) | 5 (0, 9) |
| Rain: most remote | −29 (−38, −19) | −7 (−16, 4) | −5 (−11, 0) | −9 (−18, 1) | −2 (−11, 8) |
| Rain: whole area | −13 (−19, −5) | −5 (−11, 2) | −5 (−9, −1) | −7 (−13, −1) | −3 (−8, 3) |
| 2024 and 2025: opened later | −3 (−7, 2) | 6 (1, 11) | 2 (−3, 7) | 3 (−2, 9) | 4 (−1, 10) |
| 2024 and 2025: most remote | −42 (−48, −34) | −9 (−20, 3) | −5 (−16, 8) | −11 (−22, 1) | −9 (−20, 3) |
| Temperature: opened later | −4 (−8, 0) | −2 (−6, 1) | −2 (−6, 2) | −7 (−11, −4) | 1 (−2, 5) |
| Temperature: most remote | −17 (−35, 5) | −5 (−21, 14) | 0 (−13, 15) | −7 (−22, 11) | 6 (−12, 27) |
| Temperature: whole area | −11 (−16, −5) | −8 (−13, −3) | −6 (−10, −2) | −13 (−19, −6) | −6 (−11, −1) |
| 100 stations: random | −11 (−14, −7) | −4 (−7, 0) | −3 (−5, −1) | −11 (−15, −6) | 1 (−3, 4) |
| 100 stations: moderate clusters | −13 (−17, −9) | −4 (−6, −1) | −4 (−6, −2) | −9 (−13, −5) | 1 (−2, 3) |
| 100 stations: strong clusters | −34 (−40, −28) | −5 (−7, −2) | −8 (−13, −4) | −8 (−10, −5) | 0 (−4, 3) |
| 100 stations: half empty | −44 (−49, −37) | −19 (−24, −13) | −34 (−38, −29) | −2 (−9, 5) | −16 (−21, −10) |
| 100 oldest stations | −15 (−23, −7) | −5 (−10, 1) | −6 (−10, −1) | −9 (−16, −2) | 0 (−5, 6) |
| 100 thermometers: random | −5 (−8, −2) | −1 (−3, 1) | −1 (−3, 1) | −11 (−14, −8) | 2 (−2, 7) |
| 100 thermometers: moderate clusters | −8 (−11, −4) | −1 (−3, 0) | 0 (−3, 2) | −11 (−14, −7) | 2 (−2, 6) |
| 100 thermometers: strong clusters | −25 (−32, −16) | −1 (−2, 0) | 0 (−4, 5) | −6 (−10, −3) | 4 (−1, 10) |
| 100 thermometers: half empty | −56 (−68, −39) | −30 (−42, −14) | −51 (−62, −36) | −12 (−24, 3) | −28 (−39, −15) |
| 100 oldest thermometers | −21 (−26, −15) | −15 (−20, −9) | −14 (−19, −8) | −20 (−24, −15) | −8 (−13, −3) |
| Typical factor | 1.38 | 1.12 | 1.22 | 1.11 | 1.10 |
| – without the half-empty networks | 1.26 | 1.07 | 1.06 | 1.11 | 1.05 |

**Table 23.** Exploratory. The same for promises that use the uncertainty stated by the model.

| Setting | The model's own error | Corrected, variogram of the map | Leave one out, corrected | Target weighting with buffers, corrected |
| -------------------------------- | -----------------: | -----------------: | -----------------: | -----------------: |
| Rain: opened later | 12 (6, 18) | −2 (−6, 3) | −1 (−5, 3) | 4 (−1, 8) |
| Rain: most remote | 11 (−2, 25) | −9 (−19, 2) | −3 (−12, 8) | 3 (−6, 12) |
| Rain: whole area | 13 (5, 21) | −4 (−10, 2) | −1 (−6, 5) | 1 (−4, 6) |
| 2024 and 2025: opened later | 19 (10, 29) | 6 (1, 11) | 7 (2, 12) | 4 (−1, 10) |
| 2024 and 2025: most remote | 3 (−9, 18) | −14 (−24, −2) | −5 (−16, 8) | −1 (−12, 12) |
| Temperature: opened later | −1 (−7, 5) | −4 (−7, −1) | −4 (−7, −1) | 0 (−3, 3) |
| Temperature: most remote | 1 (−16, 22) | −2 (−17, 15) | −1 (−15, 16) | 6 (−9, 23) |
| Temperature: whole area | −6 (−13, 3) | −6 (−11, −2) | −6 (−11, −1) | −5 (−11, 1) |
| 100 stations: random | 5 (1, 9) | −5 (−8, −2) | −3 (−5, 0) | −2 (−5, 2) |
| 100 stations: moderate clusters | 6 (2, 10) | −5 (−7, −3) | −3 (−4, −1) | −1 (−4, 1) |
| 100 stations: strong clusters | 9 (5, 13) | −11 (−16, −7) | −2 (−5, 1) | 0 (−4, 3) |
| 100 stations: half empty | 1 (−6, 9) | −22 (−29, −15) | −5 (−12, 2) | 0 (−7, 7) |
| 100 oldest stations | 5 (−1, 11) | −7 (−12, −1) | −4 (−9, 1) | −1 (−6, 4) |
| 100 thermometers: random | −2 (−6, 3) | −2 (−4, 0) | −1 (−3, 0) | −4 (−7, 0) |
| 100 thermometers: moderate clusters | 0 (−4, 4) | −2 (−3, 0) | 0 (−1, 1) | −3 (−7, 1) |
| 100 thermometers: strong clusters | 2 (−3, 7) | −5 (−9, −1) | 2 (0, 5) | −1 (−6, 3) |
| 100 thermometers: half empty | −16 (−31, 3) | −32 (−49, −8) | −11 (−27, 8) | −8 (−23, 10) |
| 100 oldest thermometers | −12 (−18, −7) | −15 (−21, −10) | −13 (−19, −7) | −9 (−14, −4) |
| Typical factor | 1.09 | 1.14 | 1.06 | 1.04 |
| – without the half-empty networks | 1.08 | 1.08 | 1.05 | 1.04 |

**Table 24.** Exploratory. The same for root mean square errors. The methods that aim by distance were not worked out for these. A dash marks what is missing, and the typical factor there is over 13 settings.

| Setting | Leave one out | The model's own error | Corrected, variogram of the map | Leave one out, corrected |
| -------------------------------- | -----------------: | -----------------: | -----------------: | -----------------: |
| Rain: opened later | −3 (−7, 1) | 1 (−4, 7) | −1 (−6, 5) | 0 (−5, 6) |
| Rain: most remote | −27 (−36, −16) | 3 (−7, 15) | −7 (−17, 6) | 2 (−8, 14) |
| Rain: whole area | −12 (−19, −4) | 2 (−5, 11) | −3 (−11, 5) | 1 (−6, 8) |
| 2024 and 2025: opened later | 0 (−10, 10) | 4 (−5, 14) | 8 (−3, 19) | 11 (1, 23) |
| 2024 and 2025: most remote | −41 (−50, −31) | −9 (−21, 5) | −14 (−27, 0) | 1 (−13, 18) |
| Temperature: opened later | −4 (−8, 2) | −9 (−14, −3) | −3 (−7, 1) | −4 (−8, 0) |
| Temperature: most remote | −17 (−38, 10) | −5 (−25, 20) | −1 (−20, 23) | 3 (−16, 25) |
| Temperature: whole area | −10 (−17, −3) | −14 (−21, −6) | −5 (−10, 1) | −4 (−9, 1) |
| 100 stations: random | −12 (−15, −8) | −5 (−10, −1) | −6 (−9, −3) | −4 (−7, 0) |
| 100 stations: moderate clusters | −14 (−18, −10) | −4 (−7, 0) | −5 (−8, −3) | −3 (−5, −1) |
| 100 stations: strong clusters | −33 (−39, −27) | 0 (−2, 3) | −11 (−14, −7) | −1 (−4, 2) |
| 100 stations: half empty | −44 (−50, −38) | −1 (−10, 9) | −22 (−29, −13) | 1 (−7, 10) |
| 100 oldest stations | −15 (−23, −7) | −2 (−9, 6) | −6 (−13, 0) | −3 (−9, 3) |
| 100 thermometers: random | −6 (−9, −2) | −9 (−13, −5) | – | −2 (−4, 0) |
| 100 thermometers: moderate clusters | −8 (−11, −5) | −7 (−11, −3) | – | −1 (−2, 1) |
| 100 thermometers: strong clusters | −24 (−32, −15) | −5 (−9, −1) | – | 3 (−1, 7) |
| 100 thermometers: half empty | −58 (−70, −42) | −16 (−31, 3) | – | −6 (−22, 14) |
| 100 oldest thermometers | −23 (−29, −17) | −17 (−22, −11) | – | −13 (−19, −7) |
| Typical factor | 1.39 | 1.09 | 1.10 | 1.05 |
| – without the half-empty networks | 1.26 | 1.08 | 1.08 | 1.05 |

With all stations taken together, as in the rules of the second trial, corrected leave-one-out was 7 to 12% too low for temperature, and its typical factor over the 18 settings would be 1.07.

## Appendix G. Maps made from environmental data

These maps learn at the stations how rain depends on height, climate or greenness, and then predict from these everywhere. We made two for each of the 143 waves since 1956, in ten countries:

- **A random forest** on 25 predictors that use no rain gauge, apart from a trace in one source: the terrain, the distance to the sea, the climate, the greenness and the weather of the year.
- **The same with kriged residuals,** a common way to use both kinds of knowledge.

At new stations the forest was as good as plain kriging (0%, 99% interval −5 to 5%), and with kriged residuals the error was 6% smaller (2 to 9%). The rain at the new stations was known by then. But the maps, the methods and 20 expectations were written down before the first look at an error, though not made public. Of these, 16 came true, 4 stayed unclear and none was wrong.

![What five methods promise for maps made from environmental data](../figures/paper_7_environment.png)

**Figure 12.** Exploratory, with rules written down before the first look. Promised error against real error for two maps made from environmental data, averaged over ten countries, or eight at the most remote places. Colours, intervals, grey band and logarithmic scale as in Figure 2. The black ticks need a stated uncertainty, which the forest alone does not have.

**Where stations opened later, random folds were right** (Table 25). They were 3% too low for both maps, and within 10% in each of the ten countries. Folds of 200 km squares were 22% and 24% too high. Folds of similar predictors, which make a map predict into unknown conditions, were 45% and 48% too high. The reason is again the surroundings: a station hidden at random is about as unlike the remaining ones in its predictors as a new station is, and hidden with all similar stations it is twice as unlike.

**At the most remote places random folds promised 31% and 30% too little,** and here the ratio failed in part. Worked out for the second map, it foretold 21% for random folds. It expected squares and folds matched to the distances to be off by 3% at most, but they were 12% and 16% too low, with intervals that just reach zero.

**Predictors.** Height, its difference from the mean height within 10 and 50 km, the roughness over the same distances, the slope to the east and to the north, and the distance to the sea (Terrain Tiles on AWS, from SRTM, GMTED2010, ETOPO1 and national data). Rain in the four seasons, the mean and the range of temperature, wind, water vapour and clouds in 1990 to 2019, from the weather model behind ERA5 (Hersbach et al., 2020; Rasp et al., 2024). Greenness and its range over the seasons of 2003, seen from satellites (Vermote, 2019). Rain, temperature, humidity and wind of the year itself in an older reanalysis that takes in no rain gauge (Kalnay et al., 1996). From 2009 on, ERA5 takes in a rain analysis for the United States that uses gauges, so its climate may hold a trace of them.

**Maps.** The forest has 200 trees with at least 5 stations in a leaf, tries a third of the predictors at each split and draws at most 3,000 stations for a tree. Nothing was tuned. The second map adds the forest's out-of-bag residuals, kriged from the 16 nearest stations. Its variogram and the ratio were worked out as in Sections 2.3 and 4.2, on these residuals.

**Methods.** Ten folds each, with everything fitted again without the fold. Folds of similar predictors are ten clusters. Matched folds are clusters of stations, as large as needed to give the distances of the new places (Linnenbrink et al., 2024). Weights follow the nearest distance and the height. Nearby errors are those of the random folds at the 30 stations nearest to each place, for the second map scaled with the stated uncertainty.

**Table 25.** Two maps made from environmental predictors: the gap in percent with its 99% interval, and below it what the ratio foretells from the forest's residuals. The averages are over 10 countries with 21,193 new stations, and over 8 for the most remote places. Folds were matched to the new places, not to the whole area. Free errors are the forest's out-of-bag errors, for the second map after kriging the residuals of the other stations.

| Method | Forest: opened later | Forest: most remote | Forest: whole area | Kriged residuals: opened later | Kriged residuals: most remote | Kriged residuals: whole area |
| ------------------- | -----------------: | ----------------------: | --------------------: | -----------------: | ----------------------: | -------------------: |
| Random folds | −3 (−6, 1) | −31 (−43, −16) | −14 (−25, −1) | −3 (−8, 1) | −30 (−44, −13) | −13 (−26, 2) |
| – foretold | 0 | −21 | −11 | 0 | −21 | −10 |
| The same, weighted | −3 (−6, 1) | −5 (−13, 3) | −7 (−12, −1) | −2 (−7, 2) | −4 (−11, 4) | −5 (−11, 0) |
| – foretold | 0 | −3 | −4 | 0 | −3 | −4 |
| Matched folds | −3 (−6, 1) | −17 (−30, −2) | – | −3 (−8, 3) | −16 (−30, 0) | – |
| – foretold | 0 | −3 | – | 0 | −3 | – |
| 200 km squares | 22 (15, 28) | −14 (−25, −1) | 5 (−6, 18) | 24 (15, 34) | −12 (−26, 4) | 9 (−5, 24) |
| – foretold | 30 | 3 | 13 | 27 | 3 | 13 |
| Similar predictors | 45 (26, 67) | 5 (−12, 27) | 29 (19, 40) | 48 (27, 72) | 7 (−12, 29) | 32 (18, 47) |
| – foretold | 39 | 17 | 31 | 38 | 17 | 28 |
| Free errors | −4 (−7, 0) | −31 (−43, −17) | −14 (−25, −2) | 1 (−4, 5) | −28 (−42, −9) | −9 (−23, 6) |
| – foretold | −1 | −22 | −12 | −1 | −22 | −11 |
| Nearby errors | −3 (−7, 0) | −14 (−23, −4) | −6 (−13, 1) | −2 (−7, 4) | −5 (−17, 8) | 0 (−8, 7) |

**Expectations.** These came true for both maps where stations opened later: random, matched and weighted folds are right, squares and similar predictors are too high, and nearby errors are right. Random folds were too low at the most remote places, as expected. For the second map, the ratio was right for random folds where stations opened later, and nearby errors were right over the whole area. Four stayed unclear: whether each map has smaller errors than plain kriging at the most remote places (−1% and −6%), the ratio over the whole area (10% foretold, 13% found), and nearby errors of the forest over the whole area (−6%).

**The choice of method also decides which map looks best.** Squares promised 16% less error for the forest than for plain kriging, although the two were equal at the new stations. Random folds said so.

**Distances in predictors.** Each predictor is divided by its standard deviation at the old stations, and the distance is that to the nearest station that the map may use. Stations hidden at random lie at 0.93 times the distance of new stations (99% interval 0.83 to 1.05), and those hidden with all similar stations at 2.1 times (1.8 to 2.5). Stations hidden at random lie at 0.62 times the distance of the most remote places (99% interval 0.50 to 0.78), those in matched folds at 0.92 times (0.71 to 1.19) and those in squares at 0.98 times (0.77 to 1.25).

**Root mean square errors** gave the same picture. Random folds were 3% and 4% too low where stations opened later and 26% and 27% at the most remote places. Squares were 19% and 20% too high, and similar predictors 42% and 45%.

## Appendix H. Checks by separate Claude instances

Each instance started fresh and saw a written brief, not our discussions. The first two rebuilt the main analysis and Sections 4.1 and 4.2 with their own code, which is not in the repository. They got the same five verdicts, and averages that agreed to within about 2 points. They raised the points that led to Section 4.1, and showed that our first explanation of the variogram was wrong (Appendix E). Ten read drafts as strict reviewers. Their points led to the look at single maps and countries, to the predictions and the order of Section 5.1, to Sections 5.2 and 6, to the three waves in Section 3.3 and the two countries in Section 3.2, and to narrower claims. The seventh compared about 2,200 numbers with the result files and found no mismatch. The eighth asked for the aimed methods in Section 6 and found a fault in the drawing of Figure 3, where an open station was marked as hidden. The drawing was mended, and a check of all 50,858 hidden twins found none that was predicted with a hidden station. The ninth asked for the formulas in Appendix A, for one form of the correction throughout, and for a planned comparison that had been missing from Table 8. The tenth rebuilt the main result from the benchmark. It asked for the buffered form of target weighting and the error profile in Section 6, for one variogram instead of two, for a fair comparison of new stations with and without twins, and for a shorter text. It also found that Figure 2a had not shown the registered numbers, which it now does. One more instance looked up the sources online. It confirmed most of them, named closer earlier work and led to more exact sentences in Section 1. Four checked rules against the code before the values were read, one of them for the fourth trial, and found small faults that were then mended. The third of these saw the first part of the trial in Section 5.2. It ran it on the 28 other years read before, rebuilt its averages with its own code and tried other settings of the rivals, and we repeated these runs. The second part was added after its report.

## References

- Aelion, C. M., Davis, H. T., Liu, Y., Lawson, A. B., & McDermott, S. (2009). Validation of Bayesian kriging of arsenic, chromium, lead, and mercury surface soil concentrations based on internode sampling. Environmental Science & Technology 43, 4432–4438. https://doi.org/10.1021/es803322w
- Araújo, M. B., Pearson, R. G., Thuiller, W., & Erhard, M. (2005). Validation of species–climate impact models under climate change. Global Change Biology 11, 1504–1513. https://doi.org/10.1111/j.1365-2486.2005.01000.x
- Bachoc, F. (2013). Cross validation and maximum likelihood estimations of hyper-parameters of Gaussian processes with model misspecification. Computational Statistics & Data Analysis 66, 55–69. https://doi.org/10.1016/j.csda.2013.03.016
- Breiman, L. (2001). Random forests. Machine Learning 45, 5–32. https://doi.org/10.1023/A:1010933404324
- Brenning, A. (2023). Spatial machine-learning model diagnostics: a model-agnostic distance-based approach. International Journal of Geographical Information Science 37, 584–606. https://doi.org/10.1080/13658816.2022.2131789
- Brenning, A., & Suesse, T. (2026). Aligning validation with deployment in spatial prediction: target-weighted cross-validation. arXiv:2603.29981. https://arxiv.org/abs/2603.29981
- Brus, D. J., Kempen, B., & Heuvelink, G. B. M. (2011). Sampling for validation of digital soil maps. European Journal of Soil Science 62, 394–407. https://doi.org/10.1111/j.1365-2389.2011.01364.x
- Burt, D. R., Shen, Y., & Broderick, T. (2025). Consistent validation for predictive methods in spatial settings. Proceedings of Machine Learning Research 258 (AISTATS 2025), 820–828. https://proceedings.mlr.press/v258/burt25a.html
- Cameron, A. C., Gelbach, J. B., & Miller, D. L. (2011). Robust inference with multiway clustering. Journal of Business & Economic Statistics 29, 238–249. https://doi.org/10.1198/jbes.2010.07136
- Cressie, N. A. C. (1993). Statistics for Spatial Data. Wiley. https://doi.org/10.1002/9781119115151
- Cronie, O., & van Lieshout, M. N. M. (2018). A non-model-based approach to bandwidth selection for kernel estimators of spatial intensity functions. Biometrika 105, 455–462. https://doi.org/10.1093/biomet/asy001
- Daly, C., Slater, M. E., Roberti, J. A., Laseter, S. H., & Swift, L. W. (2017). High-resolution precipitation mapping in a mountainous watershed: ground truth for evaluating uncertainty in a national precipitation dataset. International Journal of Climatology 37, 124–137. https://doi.org/10.1002/joc.4986
- de Bruin, S., Brus, D. J., Heuvelink, G. B. M., van Ebbenhorst Tengbergen, T., & Wadoux, A. M. J.-C. (2022). Dealing with clustered samples for assessing map accuracy by cross-validation. Ecological Informatics 69, 101665. https://doi.org/10.1016/j.ecoinf.2022.101665
- Delrieu, G., Wijbrans, A., Boudevillain, B., Faure, D., Bonnifait, L., & Kirstetter, P.-E. (2014). Geostatistical radar–raingauge merging: a novel method for the quantification of rain estimation accuracy. Advances in Water Resources 71, 110–124. https://doi.org/10.1016/j.advwatres.2014.06.005
- Durre, I., Menne, M. J., Gleason, B. E., Houston, T. G., & Vose, R. S. (2010). Comprehensive automated quality assurance of daily surface observations. Journal of Applied Meteorology and Climatology 49, 1615–1633. https://doi.org/10.1175/2010JAMC2375.1
- Etherington, T. R. (2020). Discrete natural neighbour interpolation with uncertainty using cross-validation error-distance fields. PeerJ Computer Science 6, e282. https://doi.org/10.7717/peerj-cs.282
- Ginsbourger, D., & Schärer, C. (2024). Fast calculation of Gaussian process multiple-fold cross-validation residuals and their covariances. Journal of Computational and Graphical Statistics 34, 1–14. https://doi.org/10.1080/10618600.2024.2353633
- Gómez Osorio, M. (2026). Rain days that GSOD and GHCN-Daily record as zero: prevalence, validation against independent gauges, and the role of BUFR-encoded SYNOP reports. EarthArXiv. https://doi.org/10.31223/x5gr8c
- Goovaerts, P. (1997). Geostatistics for Natural Resources Evaluation. Oxford University Press. https://doi.org/10.1093/oso/9780195115383.001.0001
- Guillory, D., Shankar, V., Ebrahimi, S., Darrell, T., & Schmidt, L. (2021). Predicting with confidence on unseen distributions. IEEE/CVF International Conference on Computer Vision, 1114–1124. https://doi.org/10.1109/ICCV48922.2021.00117
- Hersbach, H., Bell, B., Berrisford, P., Hirahara, S., Horányi, A., et al. (2020). The ERA5 global reanalysis. Quarterly Journal of the Royal Meteorological Society 146, 1999–2049. https://doi.org/10.1002/qj.3803
- Higgins, J. P. T., Thompson, S. G., & Spiegelhalter, D. J. (2009). A re-evaluation of random-effects meta-analysis. Journal of the Royal Statistical Society Series A 172, 137–159. https://doi.org/10.1111/j.1467-985X.2008.00552.x
- Hofstra, N., Haylock, M., New, M., & Jones, P. D. (2009). Testing E-OBS European high-resolution gridded data set of daily precipitation and surface temperature. Journal of Geophysical Research: Atmospheres 114, D21101. https://doi.org/10.1029/2009JD011799
- IntHout, J., Ioannidis, J. P. A., & Borm, G. F. (2014). The Hartung-Knapp-Sidik-Jonkman method for random effects meta-analysis is straightforward and considerably outperforms the standard DerSimonian-Laird method. BMC Medical Research Methodology 14, 25. https://doi.org/10.1186/1471-2288-14-25
- Jaber, E., Blot, V., Brunel, N., Chabridon, V., Remy, E., et al. (2025). Conformal approach to Gaussian process surrogate evaluation with marginal coverage guarantees. Journal of Machine Learning for Modeling and Computing 6(3), 37–68. https://doi.org/10.1615/JMachLearnModelComput.2025054687
- Kalnay, E., Kanamitsu, M., Kistler, R., Collins, W., Deaven, D., et al. (1996). The NCEP/NCAR 40-year reanalysis project. Bulletin of the American Meteorological Society 77, 437–471. https://doi.org/10.1175/1520-0477(1996)077<0437:TNYRP>2.0.CO;2
- Kidd, C., Becker, A., Huffman, G. J., Muller, C. L., Joe, P., Skofronick-Jackson, G., & Kirschbaum, D. B. (2017). So, how much of the Earth's surface is covered by rain gauges? Bulletin of the American Meteorological Society 98, 69–78. https://doi.org/10.1175/BAMS-D-14-00283.1
- Knibbs, L. D., Coorey, C. P., Bechle, M. J., Cowie, C. T., Dirgawati, M., et al. (2016). Independent validation of national satellite-based land-use regression models for nitrogen dioxide using passive samplers. Environmental Science & Technology 50, 12331–12338. https://doi.org/10.1021/acs.est.6b03428
- Koldasbayeva, D., & Zaytsev, A. (2025). Foundation for unbiased cross-validation of spatio-temporal models for species distribution modeling. Ecological Informatics 92, 103521. https://doi.org/10.1016/j.ecoinf.2025.103521
- Lark, R. M. (2000). A comparison of some robust estimators of the variogram for use in soil survey. European Journal of Soil Science 51, 137–157. https://doi.org/10.1046/j.1365-2389.2000.00280.x
- Le Gratiet, L., & Cannamela, C. (2015). Cokriging-based sequential design strategies using fast cross-validation techniques for multi-fidelity computer codes. Technometrics 57, 418–427. https://doi.org/10.1080/00401706.2014.928233
- Linnenbrink, J., Milà, C., Ludwig, M., & Meyer, H. (2024). kNNDM CV: k-fold nearest-neighbour distance matching cross-validation for map accuracy estimation. Geoscientific Model Development 17, 5897–5912. https://doi.org/10.5194/gmd-17-5897-2024
- Linnenbrink, J., Nowosad, J., & Meyer, H. (2026). Moving beyond spatial and random cross-validation in environmental modelling: a call for prediction-domain adaptive evaluation. Ecography, e08938. https://doi.org/10.1002/ecog.08938
- Liu, Z., Van Niekerk, J., & Rue, H. (2025). Leave-group-out cross-validation for latent Gaussian models. SORT 49(1), 121–146. https://doi.org/10.57645/20.8080.02.25
- Luo, P. (2026). GeoUniCP: geographic conformal prediction whose validity follows the observation design. arXiv:2612.12519. https://arxiv.org/abs/2612.12519
- McBratney, A. B., Webster, R., & Burgess, T. M. (1981). The design of optimal sampling schemes for local estimation and mapping of regionalized variables—I. Computers & Geosciences 7, 331–334. https://doi.org/10.1016/0098-3004(81)90077-7
- McGrath, R., & Nolan, P. (2024). Use of proxy observations to evaluate the accuracy of precipitation spatial gridding. International Journal of Climatology 44, 4245–4259. https://doi.org/10.1002/joc.8579
- Menne, M. J., Durre, I., Vose, R. S., Gleason, B. E., & Houston, T. G. (2012). An overview of the Global Historical Climatology Network-Daily database. Journal of Atmospheric and Oceanic Technology 29, 897–910. https://doi.org/10.1175/JTECH-D-11-00103.1
- Meyer, H., & Pebesma, E. (2021). Predicting into unknown space? Estimating the area of applicability of spatial prediction models. Methods in Ecology and Evolution 12, 1620–1633. https://doi.org/10.1111/2041-210X.13650
- Meyer, H., & Pebesma, E. (2022). Machine learning-based global maps of ecological variables and the challenge of assessing them. Nature Communications 13, 2208. https://doi.org/10.1038/s41467-022-29838-9
- Milà, C., Mateu, J., Pebesma, E., & Meyer, H. (2022). Nearest neighbour distance matching leave-one-out cross-validation for map validation. Methods in Ecology and Evolution 13, 1304–1316. https://doi.org/10.1111/2041-210X.13851
- Mueller, T. G., Pusuluri, N. B., Mathias, K. K., Cornelius, P. L., Barnhisel, R. I., & Shearer, S. A. (2004). Map quality for ordinary kriging and inverse distance weighted interpolation. Soil Science Society of America Journal 68, 2042–2047. https://doi.org/10.2136/sssaj2004.2042
- Nowosad, J., Bonannella, C., Görgen, D., Jemeljanova, M., Kattenborn, T., et al. (2026). Navigating challenges in spatial machine learning: validation, uncertainty, algorithms, and reproducibility. Erdkunde. https://doi.org/10.3112/erdkunde.2026.04.01
- Oliveira, M., Torgo, L., & Santos Costa, V. (2021). Evaluation procedures for forecasting with spatiotemporal data. Mathematics 9, 691. https://doi.org/10.3390/math9060691
- Patterson, H. D., & Thompson, R. (1971). Recovery of inter-block information when block sizes are unequal. Biometrika 58, 545–554. https://doi.org/10.1093/biomet/58.3.545
- Paule, R. C., & Mandel, J. (1982). Consensus values and weighting factors. Journal of Research of the National Bureau of Standards 87, 377. https://doi.org/10.6028/jres.087.022
- Ploton, P., Mortier, F., Réjou-Méchain, M., Barbier, N., Picard, N., et al. (2020). Spatial validation reveals poor predictive performance of large-scale ecological mapping models. Nature Communications 11, 4540. https://doi.org/10.1038/s41467-020-18321-y
- Pronzato, L., & Rendas, M.-J. (2024). Weighted leave-one-out cross validation. SIAM/ASA Journal on Uncertainty Quantification 12, 1213–1239. https://doi.org/10.1137/23M1615917
- Rabinowicz, A., & Rosset, S. (2020). Assessing prediction error at interpolation and extrapolation points. Electronic Journal of Statistics 14, 272–301. https://doi.org/10.1214/19-EJS1666
- Rabinowicz, A., & Rosset, S. (2022). Cross-validation for correlated data. Journal of the American Statistical Association 117, 718–731. https://doi.org/10.1080/01621459.2020.1801451
- Rasp, S., Hoyer, S., Merose, A., Langmore, I., Battaglia, P., et al. (2024). WeatherBench 2: a benchmark for the next generation of data-driven global weather models. Journal of Advances in Modeling Earth Systems 16, e2023MS004019. https://doi.org/10.1029/2023MS004019
- Roberts, D. R., Bahn, V., Ciuti, S., Boyce, M. S., Elith, J., et al. (2017). Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. Ecography 40, 913–929. https://doi.org/10.1111/ecog.02881
- Robeson, S. M. (1994). Influence of spatial sampling and interpolation on estimates of air temperature change. Climate Research 4, 119–126. https://doi.org/10.3354/cr004119
- Salazar, J. J., Garland, L., Ochoa, J., & Pyrcz, M. J. (2022). Fair train-test split in machine learning: mitigating spatial autocorrelation for improved prediction accuracy. Journal of Petroleum Science and Engineering 209, 109885. https://doi.org/10.1016/j.petrol.2021.109885
- Särndal, C.-E., Swensson, B., & Wretman, J. (1992). Model Assisted Survey Sampling. Springer. https://doi.org/10.1007/978-1-4612-4378-6
- Schmidt, K., Behrens, T., Daumann, J., Ramirez-Lopez, L., Werban, U., et al. (2014). A comparison of calibration sampling schemes at the field scale. Geoderma 232–234, 243–256. https://doi.org/10.1016/j.geoderma.2014.05.013
- Schumacher, F. L., Knoth, C., Ludwig, M., & Meyer, H. (2025). Estimation of local training data point densities to support the assessment of spatial prediction uncertainty. Geoscientific Model Development 18, 10185–10202. https://doi.org/10.5194/gmd-18-10185-2025
- Shaddick, G., & Zidek, J. V. (2014). A case study in preferential sampling: long term monitoring of air pollution in the UK. Spatial Statistics 9, 51–65. https://doi.org/10.1016/j.spasta.2014.03.008
- Sheridan, R. P. (2013). Time-split cross-validation as a method for estimating the goodness of prospective prediction. Journal of Chemical Information and Modeling 53, 783–790. https://doi.org/10.1021/ci400084k
- Stock, A. (2025). Choosing blocks for spatial cross-validation: lessons from a marine remote sensing case study. Frontiers in Remote Sensing 6, 1531097. https://doi.org/10.3389/frsen.2025.1531097
- Sugiyama, M., Krauledat, M., & Müller, K.-R. (2007). Covariate shift adaptation by importance weighted cross validation. Journal of Machine Learning Research 8, 985–1005. https://jmlr.org/papers/v8/sugiyama07a.html
- Tibshirani, R. J., Barber, R. F., Candès, E. J., & Ramdas, A. (2019). Conformal prediction under covariate shift. arXiv:1904.06019. https://arxiv.org/abs/1904.06019
- Tziachris, P., Nikou, M., Aschonitis, V., Kallioras, A., Sachsamanoglou, K., et al. (2023). Spatial or random cross-validation? The effect of resampling methods in predicting groundwater salinity with machine learning in Mediterranean region. Water 15, 2278. https://doi.org/10.3390/w15122278
- Vallabha Reddy, M. R. (2026). Forward-testing mineral prospectivity models with discovery dates: Quebec graphite and nickel. EarthArXiv. https://doi.org/10.31223/x5sv4p
- Vermote, E. (2019). NOAA climate data record (CDR) of AVHRR normalized difference vegetation index (NDVI), version 5. NOAA National Centers for Environmental Information. https://doi.org/10.7289/V5ZG6QH9
- Viana, F. A. C., & Haftka, R. T. (2009). Cross validation can estimate how well prediction variance correlates with error. AIAA Journal 47, 2266–2270. https://doi.org/10.2514/1.42162
- Wadoux, A. M. J.-C., Heuvelink, G. B. M., de Bruin, S., & Brus, D. J. (2021). Spatial cross-validation is not the right way to evaluate map accuracy. Ecological Modelling 457, 109692. https://doi.org/10.1016/j.ecolmodel.2021.109692
- Wang, M., Brunekreef, B., Gehring, U., Szpiro, A., Hoek, G., & Beelen, R. (2016). A new technique for evaluating land-use regression models and their impact on health effect estimates. Epidemiology 27, 51–56. https://doi.org/10.1097/EDE.0000000000000404
- Willmott, C. J., Robeson, S. M., & Feddema, J. J. (1991). Influence of spatially variable instrument networks on climatic averages. Geophysical Research Letters 18, 2249–2251. https://doi.org/10.1029/91GL02844
- Willmott, C. J., Robeson, S. M., & Feddema, J. J. (1994). Estimating continental and terrestrial precipitation averages from rain-gauge networks. International Journal of Climatology 14, 403–414. https://doi.org/10.1002/joc.3370140405
- Young, R. (2026). Memorization justifies spatial cross-validation: a minimax theory of fold geometry under dependence. arXiv:2612.07170 (accepted at AAAI 2027). https://arxiv.org/abs/2612.07170
- Zidek, J. V., Shaddick, G., & Taylor, C. G. (2014). Reducing estimation bias in adaptively changing monitoring networks with preferential site selection. Annals of Applied Statistics 8, 1640–1670. https://doi.org/10.1214/14-AOAS745
