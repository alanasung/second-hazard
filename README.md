# second-hazard

When is a satellite image worth paying for if the wildfire it informs is followed by a debris flow?
And how wrong is the answer if you only count the wildfire?

This is a sequential decision model for one cascade in California: fuel treatment before the fire
season, then protection of a burned basin before the first damaging storm. Debris-flow probabilities
come from USGS field records. Costs are assumptions and are swept over two to three orders of
magnitude.

**No EMIT, SWOT or other satellite product was used.** Those need a login I do not have. "The
satellite" here is a measurement model: an error, a revisit interval and a delay, taken from published
EMIT documentation where I could open it. This is an independent student project with no connection to
NASA, JPL, USGS or MIT.

## What a planner can use

Call `r` the cost of protecting a basin divided by the loss protection would avoid. For the base case
(basins with a 39% chance of a debris flow in the season, five severity
classes, EMIT-like error and timing):

| `r` | Best action | Value of the severity image |
|---|---|---|
| below 0.35 | protect now, do not wait for the image | exactly zero |
| 0.35 to 0.57 | depends on what it shows | positive, at most 4.8% of the season's expected cost |
| above 0.57 | never protect | exactly zero |

1. **Most of the space is exactly zero.** Over 20,000 random draws of every assumed
   quantity, a satellite that informs both decisions changes neither in
   89%. That share depends on how wide I drew the ranges. The window above
   does not, but it slides with what was known beforehand: it roughly follows `r` = prior probability (right panel).
2. **The clock matters more than the sensor.** With an instant image the window would open at
   `r` = 0.15
   instead of 0.35.
   Cheap protection should be ordered before the image can arrive. A *perfect* image on the same schedule
   only opens it at 0.33.
   Peak value is 9.3% of season cost for the noisy image if instant, and
   6.3% for the perfect one on the real schedule.
   An image that arrives on day 180 is worth exactly zero at every `r`.
3. **Counting only the fire is wrong in both directions.** Among draws where
   either account is non-zero, the fire-only account reports zero for something useful in
   42% and reports value for something useless in 16%.
   When the debris-flow loss is 1 to 10 times the fire loss these become
   53% and 32%.
   When it is under a tenth of the fire loss, false value nearly vanishes
   (1%).
4. **With a wrong model the image can hurt**, and on recorded storms I could not show that burn severity
   helps. See below; this is the weakest link in any claim that the image has value.

![Where a severity image has exactly zero value](results/zero_value.png)

## Why the second hazard can destroy the value of fire information

The fuel-moisture flag matters only if one reading says "treat" and the other says "leave it". Treat when

    cut * P(fire | flag) * (loss per fire) > treatment cost

A fire-only planner puts 1 (the direct loss) in for loss per fire. The right number is 1 + V, where V is the
expected cost of the season that follows. Adding V moves the threshold, which does two things:

- If treatment looked too expensive whatever the flag said, the flag may now matter. Value appears.
- If the flag used to decide, the larger loss can make treatment right whatever it says. Value disappears.

So "compounding hazards make information more valuable" is not true in general. In the base case, at a
treatment cost of 0.015 and a debris-flow loss equal to the fire loss, the fire-only account books
0.00075 per unit of fire loss. With protection at
`r` = 0.25 the true value is 0.00000. At a treatment cost
of 0.03 the fire-only account books 0.00000 and the truth is
0.00174.

![Fire-only account against the full one](results/cascade.png)

How often the fire-only planner buys wrongly, if the price is a ten-thousandth of the fire loss:

| Debris-flow loss / fire loss | Satellite worth buying | Fire-only planner decides wrongly |
|---|---:|---:|
| 0.01 to 0.1 | 5.5% | 0.3% |
| 0.1 to 1 | 6.0% | 2.0% |
| 1 to 10 | 7.8% | 10.7% |

In the last row the fire-only account is wrong more often than the satellite is worth buying, so by count of
decisions a rule of never buying would beat it.

## Are the probabilities any good?

Data: the USGS runoff-generated postfire debris-flow inventory (2026), cut to California basins of 0.2 to
8 km2 within two years of the fire. That is the domain the published USGS model (M1, Staley and others 2016)
was built for, and leaves 1,310 basin-storm records from 34 fires, of which
303 had debris flows. Every fitted model is scored on whole fires it was not fitted to.

| Model | Log loss | AUC | Mean predicted | Observed | Calibration slope |
|---|---:|---:|---:|---:|---:|
| M1 as published | 0.544 | 0.85 | 0.37 | 0.23 | 0.49 |
| M1, recalibrated (used here) | 0.416 | 0.82 | 0.24 | 0.23 | 0.82 |
| Rain and soil only, no burn severity | 0.437 | 0.83 | 0.23 | 0.23 | 0.87 |
| Rain only | 0.447 | 0.81 | 0.24 | 0.23 | 0.80 |
| Base rate | 0.560 | 0.21 | 0.23 | 0.23 | |

The decision model uses the recalibration fitted to all of these fires. By AUC, rain and soil alone rank storms
slightly better than the model that also sees burn severity. (An AUC below 0.5 for the base rate is an artefact of
leaving fires out: removing a fire with many debris flows lowers the rate predicted for it.)

![Calibration](results/calibration.png)

- My code reproduces the M1 contingency table printed in the 2016 report exactly, for both its training and
  test sets, so the gap below is not a transcription error.
- **M1 over-predicts on new fires.** On the 16
  California fires added since the 2016 paper it predicts
  0.44 on average where
  0.20 was observed.
  The row above is kinder to M1 than that, because it includes fires M1 was fitted on. The inventory is not a
  random sample of basins, so part of this may be a change in what gets recorded.
- **Burn severity adds little that I can prove.** Resampling whole fires, the log-loss gain of the recalibrated
  model over rain and soil is 0.021 with a 95% interval of
  -0.037 to
  0.074. Even the gain over published M1
  (0.128, -0.031 to
  0.281) does not exclude zero. A handful of fires carry most records.

I looked at several domains while choosing this one. The others are in `results/results.json` under
`other_domains`; recalibrated M1 has the lowest log loss of the three models listed there in each.

## When information hurts

A planner with the right probabilities can ignore an image, so its value is never negative. A planner with
wrong ones acts on it.

![Wrong models](results/wrong_model.png)

Left, simulated: the planner uses M1 as published while the recalibrated model is true. For `r` between
0.64 and 0.84 seeing the
image raises the real cost. At the worst point the planner expects to gain
0.020 per unit of debris-flow loss, but the true value is
-0.045, on a season cost of
0.39. Just below that range the same wrong planner gains more than a
correct one ever could (0.13), because the image talks it out of a bad default.
Trusting an error of 0.055 when it is really 0.30 hurts at 20%
of the cost ratios tried.

Right, recorded outcomes: warn when predicted probability exceeds the cost ratio, then charge what actually
happened on held-out fires. Using real burn severity did not clearly lower the cost. The recalibrated model's
average is negative at cost ratios from 0.1 to 0.3 and positive from 0.4 up, and every interval but one (a small gain at 0.05)
includes zero. This test assumes the storm's rainfall is known when the warning is issued.

## How the model works

**Post-fire season** (`season.py`). Day 0 is ignition. A basin is in one of 661 states, the
(dNBR, steep-and-burned share) pairs of real basins with each fire weighted equally. State `i` has a debris flow
in the season with probability `p_i`. On each day the image may arrive, the planner protects or waits, and the
event may happen. Survival to day `t` is `1 - p_i G(t)`, which is linear in the state weights, so a belief
reduces to two numbers and backward induction is exact with no grid over beliefs.

**Season probability** (`basins.py`). `p_i` is the recalibrated model averaged over the season's largest
15-minute rainfall, using NOAA Atlas 14 return periods. Smaller storms are ignored, which biases `p_i` low.

**Timing.** `G` is the first recorded debris flow after ignition for 24 California fires.

**Pre-fire choice** (`cascade.py`). A dry/not-dry fuel flag, treat or not, loss 1 + V if it burns.

**Why zero can be exact.** The product reports one of five classes, so posteriors are bounded and some cost ratios
lie outside all of them. An unclassified reading with Gaussian error has unbounded evidence, so its value is
never exactly zero inside the range of `p_i`, only negligible. With sixty classes instead of five the window is
0.345 to
0.605, but the part worth over 1% of cost is
0.36 to
0.49. Perfect severity bounds them all.

### Checks on the solver

Agreement with brute-force enumeration of every policy on 400 random small problems; four cases solved by hand;
the textbook cost-loss formula when the clock is removed; value never negative, never above perfect information,
never raised by scrambling the classes or delaying them; zero for no signal, no arrival, or no useful action.
I broke nine lines on purpose (survival weighting, lead time, arrival hazard, which beliefs drive the choice, the
second-hazard term, a coefficient, the fire hold-out, error propagation, storm frequency) and a test failed each time.

## Where the satellite numbers come from

| Quantity | Value | Basis |
|---|---|---|
| dNBR error | 0.055 or 0.148 | EMIT reflectance error of 1.0% (coincident) or 2.7% (other dates), abstract of [Coleman and others 2024](https://www.usgs.gov/publications/accuracy-assessment-surface-reflectance-product-emit-imaging-spectrometer), carried through the NBR formula with **assumed** reflectances and independent errors |
| Delay after a pass | 5 days | [EMIT portal FAQ](https://earth.jpl.nasa.gov/emit/data/data-portal/coverage-and-forecasts/): 1 to 7 days for transfer, then within a day |
| Days between daylight passes | 19.6 | derived from a 75 km swath ([Earth Engine catalogue](https://developers.google.com/earth-engine/datasets/catalog/NASA_EMIT_L2A_RFL)) and a 93-minute orbit ([eoPortal](https://www.eoportal.org/satellite-missions/iss-emit)), checked against a simulated orbit; half the passes **assumed** too dark |
| Clear passes | 70% | **assumed**, swept 30 to 90% |

EMIT does not publish a fixed revisit interval and does not image every pass, so the real wait could be longer.

**SWOT is left out on purpose.** Its stated river requirement is about 100 m width with a 21-day repeat, and these basins are
0.2 to 8 km2. It has no measurement that enters this decision. I saw those two SWOT figures only in search
extracts of NASA and USGS pages that refused my requests, so check them before quoting them.

## Which conclusions survive

Replacing the modelled parts one at a time (6,000 draws each; last two columns are shares of draws where either account is non-zero):

| Variant | Exactly zero | Useful but booked as zero | Useless but booked as useful |
|---|---:|---:|---:|
| Main | 89% | 42% | 16% |
| Published M1 is true | 90% | 41% | 20% |
| Debris flows rarer (logit down 0.7) | 88% | 45% | 14% |
| Debris flows equally likely on any day | 87% | 49% | 14% |
| Dry fuel raises fire risk tenfold | 84% | 28% | 14% |

Survives: mostly zero, and errors in both directions. Does not survive as a number: any single ratio of true to
booked value. Where both are positive its 10th to 90th percentile runs from
0.44 to 2.03.

## Limits

- **The wildfire half is thin.** No fire probability was fitted. The dry-fuel risk ratio
  (3.6) comes from a published monthly table for the whole
  [South Coast region](https://www.frontiersin.org/articles/10.3389/ffgc.2023.1203536/full), whose wording allows a second reading
  (2.7). The sweep spans both. Site fire probability, the flag's error rate
  and treatment effect are assumed.
- Costs, protection effectiveness, lead time and the 14 days before a burn can be imaged are assumed.
- One debris flow per basin per season, one protection order, and timing independent of severity.
- Steep-and-burned share is treated as unknown before the image, though slope is known from maps. That
  overstates what the image can reveal.
- Severity and the weather that follows are independent here, and so are fuel dryness and later severity.
- The rainfall growth curve is for one point in the San Gabriel Mountains, scaled to the median basin.
- The basins and first-flow dates are those someone went to look at.
- "True" in the wrong-model plot means the recalibrated model, which is itself only a fit.

## Run it

    make setup     # virtual environment, about 170 MB
    make test
    make results   # rewrites results/ and this README
    make check     # recomputes everything and compares with the committed results

The two USGS tables are committed in trimmed form (`data/derived`), so nothing needs the network. `make data`
downloads the originals again, verifies their SHA-256 and rebuilds them. This README is generated from
`README.in.md`; every result in it is filled in from `results/results.json`.

## Sources

- Graber and others, 2026, USGS runoff-generated postfire debris-flow inventory, [doi:10.5066/P1R9VXC4](https://doi.org/10.5066/P1R9VXC4). CC0.
- Staley and others, 2016, USGS Open-File Report 2016-1106 and its appendix 1, [doi:10.3133/ofr20161106](https://doi.org/10.3133/ofr20161106). US government work.
- NOAA Atlas 14, volume 6 version 2, 15-minute partial-duration intensities at 34.25 N, 118.10 W.
