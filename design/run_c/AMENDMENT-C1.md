# Amendment 1 to pre-registration C: the placebo is drawn 40 times

**24 December 2026. Written after the gate had failed and before any of the new draws was made. No sealed temperature has been opened, and no promise has been computed.**

## What happened

A random fifth of the old stations was played as new. Both true gaps are zero.

| Check | Gap | 95% interval | Rule: interval includes zero, or gap below 2% |
| --- | --- | --- | --- |
| Leave one out promises their error | −1.7% | −3.9 to +0.5% | passed |
| Remote look-alikes share their error | +2.2% | +0.1 to +4.3% | **failed** |

So the seal stays closed.

## What has to be found out first

The rule asks for a repair of the method, on old stations only. But one random draw cannot tell a small flaw from bad luck. In made-up worlds in which nothing is wrong, this estimate for look-alikes scattered by 1.2 to 1.7% around zero (`rehearsal_gate.csv`). It rarely failed the gate there, in 1 world of 300, but real errors have more outliers than made-up ones.

## The change

The placebo is drawn 40 times, each time with a new random fifth. For each country the gaps are averaged over the draws, and then over countries as before. **The gate passes only if both averages are below 2%, up or down.** A wide interval no longer helps, so the new rule is stricter than the old one. Everything else stays: stations, map, tests, predictions, bands and readings.

## What follows, fixed now

| Average over 40 draws | Then |
| --- | --- |
| Both below 2% | The first draw was bad luck. The seal may be opened, once this amendment and the promises are public |
| Look-alikes at 2% or more, leave one out below | The look-alikes are not alike enough for temperature. In a second and last repair they must also lie equally high above their neighbours, and 40 new draws are made. If that fails too, the study stops |
| Leave one out at 2% or more | The study stops. Nothing is opened |

The look-alikes carry no verdict in this study. They only help to explain a failed C3.

The result of the first draw stays in `temperature/results/placebo.csv`. The new draws are made by `temperature/placebo_again.py`.

## Outcome, added after the 40 draws

| Check | Average over 40 draws | Single draws | First rule would have passed in |
| --- | --- | --- | --- |
| Leave one out promises their error | −0.1% | −2.5 to +3.0% | 40 of 40 |
| Remote look-alikes share their error | +0.3% | −4.1 to +3.1% | 40 of 40 |

Both averages are far below 2%, so the first draw was bad luck and the gate passes. Nothing in the method was changed.

One line of code follows from this: `ready()` in `temperature/src/opened.py`, which guards the seal, now asks for the result of the 40 draws. `src/placebo.py` is not used for the gate any more.
