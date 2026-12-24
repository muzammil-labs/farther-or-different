# The fourth trial: what came out

**24 December 2026.** The [rules](PREREGISTRATION-G.md) and all code became public at 18:50 India time (commit 02931f5). The trial ran once, from 18:50 to 18:56. Nothing was changed in between or since.

It made 3,784 maps of yearly mean temperature, each from 100 stations, in the 42 years 1900, 1903, ..., 2023. The first four samples cover 7 countries, the 100 oldest stations 11.

## In short

- **Ten verdicts were at stake for the two corrected tests. Seven hold, three are unclear, none fails.** By the rules G1 and G2 therefore both stay open, because each needed all five. G3 holds.
- **For random and clustered samples the correction was right.** Leave one out was 5, 8 and 25% too low. Corrected it was −1, 0 and +2%.
- **It fell short in two samples.** With half of the network empty, 56% too low became 11%, with a wide interval (−27 to 8%). For the 100 oldest stations, 21% too low became 13% (−19 to −7%). The rules allowed a factor of 1.2 there, so the verdict is unclear. In the words of the main study it is still too hopeful, because the 99% interval excludes zero.
- **Aiming a test first and correcting it then came out a little better:** −4, −3, −1, −8 and −9%.
- **For one map** each of the nine ways came nearer to the truth once corrected. Leave one out was typically off by a factor of 1.70 as it is and of 1.32 corrected.

| | Prediction | Outcome | Found, with 90% intervals |
| --- | --- | --- | --- |
| G1 | Leave one out, corrected: right within 10%, random | holds | −1% (−3 to 0) |
|  | right within 10%, moderate clusters | holds | 0% (−1 to 1) |
|  | right within 10%, strong clusters | holds | 2% (0 to 5) |
|  | within a factor of 1.2, half of the network empty | unclear | −11% (−27 to 8) |
|  | within a factor of 1.2, the 100 oldest stations | unclear | −13% (−19 to −7) |
| G2 | Target weighting from nine ways of hiding, corrected: right within 10%, random | holds | −4% (−7 to 0) |
|  | right within 10%, moderate clusters | holds | −3% (−7 to 1) |
|  | right within 10%, strong clusters | holds | −1% (−6 to 3) |
|  | within a factor of 1.2, half of the network empty | unclear | −8% (−23 to 10) |
|  | within a factor of 1.2, the 100 oldest stations | holds | −9% (−14 to −4) |
| G3 | For one map, each of eight tests comes nearer to the truth when it is corrected | holds | 8 of 8, and the error profile too |

The check of the setting came out as expected: as it is, leave one out was too hopeful for strong clusters (−25%, −32 to −16) and with half of the network empty (−56%, −68 to −39).

## Every way

Gap in percent with its 90% interval. No mark: right within 10%. Star: too hopeful (99% interval). Question mark: unclear. Corrected means divided by the ratio. These are the verdicts of the main study. The predictions for the last two samples allowed a factor of 1.2.

| Way | Random | Moderate | Strong | Half | Oldest |
| --- | --- | --- | --- | --- | --- |
| Leave one out | −5 (−8 to −2) | −8 (−11 to −4) * | −25 (−32 to −16) * | −56 (−68 to −39) * | −21 (−26 to −15) * |
| – corrected | **−1 (−3 to 0)** | **0 (−1 to 1)** | **2 (0 to 5)** | **−11 (−27 to 8)** ? | **−13 (−19 to −7)** * |
| Ten random folds | −3 (−6 to 0) | −6 (−9 to −3) * | −24 (−31 to −15) * | −55 (−68 to −39) * | −19 (−25 to −14) * |
| – corrected | −1 (−3 to 0) | 0 (−1 to 1) | 2 (0 to 5) | −11 (−27 to 8) ? | −13 (−19 to −7) * |
| 200 km blocks | 2 (−1 to 5) | 0 (−4 to 5) | −14 (−23 to −4) ? | −52 (−66 to −32) * | −14 (−20 to −8) * |
| – corrected | −3 (−6 to 0) | −2 (−4 to 1) | 1 (−2 to 4) | −12 (−28 to 8) ? | −13 (−18 to −8) * |
| Distance matching | −1 (−3 to 1) | −1 (−3 to 0) | −1 (−2 to 0) | −30 (−42 to −14) ? | −15 (−20 to −9) * |
| – corrected | −1 (−3 to 0) | −1 (−2 to 0) | 0 (−3 to 2) | −9 (−24 to 9) ? | −13 (−19 to −6) ? |
| Matched folds | −3 (−6 to 0) | −4 (−5 to −2) | −2 (−5 to 0) | −44 (−56 to −27) * | −17 (−22 to −12) * |
| – corrected | −2 (−3 to 0) | −1 (−3 to 1) | −1 (−3 to 2) | −14 (−29 to 5) ? | −13 (−19 to −7) * |
| Target weighting | −1 (−3 to 1) | 0 (−3 to 2) | 0 (−4 to 5) | −51 (−62 to −36) * | −14 (−19 to −8) * |
| – corrected | −1 (−3 to 0) | 0 (−2 to 2) | 2 (−2 to 6) | −11 (−27 to 7) ? | −10 (−16 to −4) ? |
| Target weighting, nine ways of hiding | 2 (−2 to 7) | 2 (−2 to 6) | 4 (−1 to 10) | −28 (−39 to −15) * | −8 (−13 to −3) ? |
| – corrected | **−4 (−7 to 0)** | **−3 (−7 to 1)** | **−1 (−6 to 3)** | **−8 (−23 to 10)** ? | **−9 (−14 to −4)** * |
| Weighting by sampling intensity | 6 (2 to 10) | 5 (1 to 9) | −9 (−15 to −3) ? | −53 (−65 to −37) * | −13 (−19 to −7) * |
| – corrected | −1 (−2 to 1) | 1 (−1 to 3) | 4 (1 to 7) | −12 (−27 to 7) ? | −13 (−19 to −6) * |
| Profile over distance | −11 (−14 to −8) * | −11 (−14 to −7) * | −6 (−10 to −3) * | −12 (−24 to 3) ? | −20 (−24 to −15) * |
| – corrected | −9 (−12 to −6) * | −7 (−11 to −4) * | −4 (−7 to 0) | 0 (−16 to 19) ? | −15 (−20 to −10) * |

## Reported without a prediction

| Way | Random | Moderate | Strong | Half | Oldest |
| --- | --- | --- | --- | --- | --- |
| Leave one out, corrected in the form of the third trial's rules | −3 (−4 to −1) | −2 (−3 to 0) | 1 (−1 to 4) | −11 (−27 to 8) ? | −13 (−19 to −7) * |
| Leave one out, corrected with a variogram fitted by restricted maximum likelihood (REML) | −2 (−3 to 0) | −1 (−3 to 0) | −1 (−4 to 2) | −18 (−32 to 0) ? | −14 (−20 to −8) * |
| The model's own error, REML | −2 (−6 to 3) | 0 (−4 to 4) | 2 (−3 to 7) | −16 (−31 to 3) ? | −12 (−18 to −7) * |
| The way whose ratio is nearest to 1, as it is | −3 (−4 to −1) | −1 (−3 to 1) | −1 (−4 to 1) | −13 (−26 to 1) ? | −11 (−15 to −6) * |
| The same, by the variogram of the map | −3 (−4 to −1) | 0 (−2 to 1) | 0 (−3 to 3) | −20 (−34 to −2) ? | −12 (−17 to −8) * |
| The way whose distances fit best, as it is | −11 (−14 to −8) * | −10 (−14 to −7) * | −6 (−9 to −3) ? | −12 (−24 to 3) ? | −19 (−24 to −15) * |

Judged on root mean square errors:

| Way | Random | Moderate | Strong | Half | Oldest |
| --- | --- | --- | --- | --- | --- |
| Leave one out | −6 (−9 to −2) | −8 (−11 to −5) * | −24 (−32 to −15) * | −58 (−70 to −42) * | −23 (−29 to −17) * |
| – corrected | −2 (−4 to 0) | −1 (−2 to 1) | 3 (−1 to 7) | −6 (−22 to 14) ? | −13 (−19 to −7) * |
| Pronzato and Rendas (2024) | −5 (−8 to −2) | −3 (−6 to −1) | 1 (−4 to 5) | −8 (−24 to 13) ? | −14 (−19 to −7) * |
| The model's own error, REML | −9 (−13 to −5) * | −7 (−11 to −3) ? | −5 (−9 to −1) ? | −16 (−31 to 3) ? | −17 (−22 to −11) * |

## What the rules say about this outcome

- **G1 and G2 are open.** The rules ask for all five verdicts. So the paper gives the intervals and says that the advice to correct rests on rain. It may add that the correction was right for random and clustered samples of temperature.
- **G2 came out better than G1** (four verdicts against three). So the advice is to aim a test first and to correct it then. The gain is small: over the five samples the averages were off by a factor of 1.06 against 1.09 (root mean square).
- **No rival came nearer.** The model's own error was off by 1.10, the way whose ratio is nearest to 1 by 1.09, and the weights of Pronzato and Rendas, which are made for squared errors, by 1.08 against 1.07 for corrected leave one out on the same measure.

## Looked at afterwards

- **Half of the network empty: it is Canada.** There leave one out was 79% too low, and 49% too low once corrected. In the other six countries together corrected leave one out was −3% (−10 to 5), and target weighting from nine ways of hiding, corrected, −1% (−7 to 5). The empty half can be the whole north of Canada, where the map has to carry its trend far beyond its stations. So the model can be too sure of itself far outside.
- **The oldest stations: it is nearly everywhere.** Corrected leave one out was too low in 10 of 11 countries, from 2% in Russia to 36% in Spain (five years only). It was nearer to the truth than leave one out as it is in 10 of 11. We do not know why the rest is left. In the second trial new thermometers had 8% larger errors than equally remote old ones, which would explain a part.
- **The variogram of the map** serves worse here too. With it corrected leave one out was −2, −2, −5, −31 and −16%.

## A recount

`checks/recount_warm.py` shares no code with the trial. For 60 maps from the oldest stations it built the sample, the trend, the map, the promise of leave one out and the real error again. The number of stations agrees in all 60. In the 12 maps where no draw was needed, leave one out agrees to every digit shown and the real error to 8%, which is the noise of its 1,500 random places. In the other 48 the recount drew other stations of the same opening year, so they cannot agree. Plain means over countries, without the weights of the trial, give the same picture.

All numbers are in `results/`: `warm_maps.csv`, `warm_gaps.csv` and `warm_verdicts.csv`.
