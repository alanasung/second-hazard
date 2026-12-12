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
(basins with a {{second_hazard/mean_probability|.0%}} chance of a debris flow in the season, five severity
classes, EMIT-like error and timing):

| `r` | Best action | Value of the severity image |
|---|---|---|
| below {{second_hazard/products/five classes, error 0.055 (EMIT, coincident error)/with_clock_zero_outside/0|.2f}} | protect now, do not wait for the image | exactly zero |
| {{second_hazard/products/five classes, error 0.055 (EMIT, coincident error)/with_clock_zero_outside/0|.2f}} to {{second_hazard/products/five classes, error 0.055 (EMIT, coincident error)/with_clock_zero_outside/1|.2f}} | depends on what it shows | positive, at most {{second_hazard/products/five classes, error 0.055 (EMIT, coincident error)/peak_share_of_cost_with_clock|.1%}} of the season's expected cost |
| above {{second_hazard/products/five classes, error 0.055 (EMIT, coincident error)/with_clock_zero_outside/1|.2f}} | never protect | exactly zero |

1. **Most of the space is exactly zero.** Over {{sweep/all/draws|,}} random draws of every assumed
   quantity, a satellite that informs both decisions changes neither in
   {{sweep/all/worth_exactly_zero|.0%}}. That share depends on how wide I drew the ranges. The window above
   does not, but it slides with what was known beforehand: it roughly follows `r` = prior probability (right panel).
2. **The clock matters more than the sensor.** With an instant image the window would open at
   `r` = {{second_hazard/products/five classes, error 0.055 (EMIT, coincident error)/no_clock_zero_outside/0|.2f}}
   instead of {{second_hazard/products/five classes, error 0.055 (EMIT, coincident error)/with_clock_zero_outside/0|.2f}}.
   Cheap protection should be ordered before the image can arrive. A *perfect* image on the same schedule
   only opens it at {{second_hazard/products/perfect severity/with_clock_zero_outside/0|.2f}}.
   Peak value is {{second_hazard/products/five classes, error 0.055 (EMIT, coincident error)/peak_share_of_cost_no_clock|.1%}} of season cost for the noisy image if instant, and
   {{second_hazard/products/perfect severity/peak_share_of_cost_with_clock|.1%}} for the perfect one on the real schedule.
   An image that arrives on day 180 is worth exactly zero at every `r`.
3. **Counting only the fire is wrong in both directions.** Among draws where
   either account is non-zero, the fire-only account reports zero for something useful in
   {{sweep/all/of_those_missed|.0%}} and reports value for something useless in {{sweep/all/of_those_false|.0%}}.
   When the debris-flow loss is 1 to 10 times the fire loss these become
   {{sweep/by_second_loss/1 to 10/of_those_missed|.0%}} and {{sweep/by_second_loss/1 to 10/of_those_false|.0%}}.
   When it is under a tenth of the fire loss, false value nearly vanishes
   ({{sweep/by_second_loss/0.01 to 0.1/of_those_false|.0%}}).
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
{{cascade/panels/0.25/examples/treat 0.015, second loss 1.0/first_only|.5f}} per unit of fire loss. With protection at
`r` = 0.25 the true value is {{cascade/panels/0.25/examples/treat 0.015, second loss 1.0/total|.5f}}. At a treatment cost
of 0.03 the fire-only account books {{cascade/panels/0.25/examples/treat 0.03, second loss 1.0/first_only|.5f}} and the truth is
{{cascade/panels/0.25/examples/treat 0.03, second loss 1.0/total|.5f}}.

![Fire-only account against the full one](results/cascade.png)

How often the fire-only planner buys wrongly, if the price is a ten-thousandth of the fire loss:

| Debris-flow loss / fire loss | Satellite worth buying | Fire-only planner decides wrongly |
|---|---:|---:|
| 0.01 to 0.1 | {{sweep/by_second_loss/0.01 to 0.1/should_buy_at_0.0001|.1%}} | {{sweep/by_second_loss/0.01 to 0.1/wrong_purchase_at_0.0001|.1%}} |
| 0.1 to 1 | {{sweep/by_second_loss/0.1 to 1/should_buy_at_0.0001|.1%}} | {{sweep/by_second_loss/0.1 to 1/wrong_purchase_at_0.0001|.1%}} |
| 1 to 10 | {{sweep/by_second_loss/1 to 10/should_buy_at_0.0001|.1%}} | {{sweep/by_second_loss/1 to 10/wrong_purchase_at_0.0001|.1%}} |

In the last row the fire-only account is wrong more often than the satellite is worth buying, so by count of
decisions a rule of never buying would beat it.

## Are the probabilities any good?

Data: the USGS runoff-generated postfire debris-flow inventory (2026), cut to California basins of 0.2 to
8 km2 within two years of the fire. That is the domain the published USGS model (M1, Staley and others 2016)
was built for, and leaves {{validation/storms|,}} basin-storm records from {{validation/fires}} fires, of which
{{validation/flows}} had debris flows. Every fitted model is scored on whole fires it was not fitted to.

| Model | Log loss | AUC | Mean predicted | Observed | Calibration slope |
|---|---:|---:|---:|---:|---:|
| M1 as published | {{validation/models/published M1/log_loss|.3f}} | {{validation/models/published M1/auc|.2f}} | {{validation/models/published M1/mean_predicted|.2f}} | {{validation/models/published M1/mean_observed|.2f}} | {{validation/models/published M1/calibration_slope|.2f}} |
| M1, recalibrated (used here) | {{validation/models/M1 recalibrated/log_loss|.3f}} | {{validation/models/M1 recalibrated/auc|.2f}} | {{validation/models/M1 recalibrated/mean_predicted|.2f}} | {{validation/models/M1 recalibrated/mean_observed|.2f}} | {{validation/models/M1 recalibrated/calibration_slope|.2f}} |
| Rain and soil only, no burn severity | {{validation/models/rain and soil/log_loss|.3f}} | {{validation/models/rain and soil/auc|.2f}} | {{validation/models/rain and soil/mean_predicted|.2f}} | {{validation/models/rain and soil/mean_observed|.2f}} | {{validation/models/rain and soil/calibration_slope|.2f}} |
| Rain only | {{validation/models/rain only/log_loss|.3f}} | {{validation/models/rain only/auc|.2f}} | {{validation/models/rain only/mean_predicted|.2f}} | {{validation/models/rain only/mean_observed|.2f}} | {{validation/models/rain only/calibration_slope|.2f}} |
| Base rate | {{validation/models/base rate/log_loss|.3f}} | {{validation/models/base rate/auc|.2f}} | {{validation/models/base rate/mean_predicted|.2f}} | {{validation/models/base rate/mean_observed|.2f}} | |

The decision model uses the recalibration fitted to all of these fires. By AUC, rain and soil alone rank storms
slightly better than the model that also sees burn severity. (An AUC below 0.5 for the base rate is an artefact of
leaving fires out: removing a fire with many debris flows lowers the rate predicted for it.)

![Calibration](results/calibration.png)

- My code reproduces the M1 contingency table printed in the 2016 report exactly, for both its training and
  test sets, so the gap below is not a transcription error.
- **M1 over-predicts on new fires.** On the {{validation/other_domains/California fires new since 2016, 0.2 to 8 km2/fires}}
  California fires added since the 2016 paper it predicts
  {{validation/other_domains/California fires new since 2016, 0.2 to 8 km2/published M1/mean_predicted|.2f}} on average where
  {{validation/other_domains/California fires new since 2016, 0.2 to 8 km2/published M1/mean_observed|.2f}} was observed.
  The row above is kinder to M1 than that, because it includes fires M1 was fitted on. The inventory is not a
  random sample of basins, so part of this may be a change in what gets recorded.
- **Burn severity adds little that I can prove.** Resampling whole fires, the log-loss gain of the recalibrated
  model over rain and soil is {{validation/log_loss_gain/M1 recalibrated over rain and soil/mean|.3f}} with a 95% interval of
  {{validation/log_loss_gain/M1 recalibrated over rain and soil/low|.3f}} to
  {{validation/log_loss_gain/M1 recalibrated over rain and soil/high|.3f}}. Even the gain over published M1
  ({{validation/log_loss_gain/M1 recalibrated over published M1/mean|.3f}}, {{validation/log_loss_gain/M1 recalibrated over published M1/low|.3f}} to
  {{validation/log_loss_gain/M1 recalibrated over published M1/high|.3f}}) does not exclude zero. A handful of fires carry most records.

I looked at several domains while choosing this one. The others are in `results/results.json` under
`other_domains`; recalibrated M1 has the lowest log loss of the three models listed there in each.

## When information hurts

A planner with the right probabilities can ignore an image, so its value is never negative. A planner with
wrong ones acts on it.

![Wrong models](results/wrong_model.png)

Left, simulated: the planner uses M1 as published while the recalibrated model is true. For `r` between
{{wrong_model/planner uses published M1/hurts_between/0|.2f}} and {{wrong_model/planner uses published M1/hurts_between/1|.2f}} seeing the
image raises the real cost. At the worst point the planner expects to gain
{{wrong_model/planner uses published M1/promised_at_worst|.3f}} per unit of debris-flow loss, but the true value is
{{wrong_model/planner uses published M1/worst|.3f}}, on a season cost of
{{wrong_model/planner uses published M1/cost_without_at_worst|.2f}}. Just below that range the same wrong planner gains more than a
correct one ever could ({{wrong_model/planner uses published M1/best|.2f}}), because the image talks it out of a bad default.
Trusting an error of 0.055 when it is really 0.30 hurts at {{wrong_model/planner trusts error 0.055, truth 0.30/share_of_ratios_where_it_hurts|.0%}}
of the cost ratios tried.

Right, recorded outcomes: warn when predicted probability exceeds the cost ratio, then charge what actually
happened on held-out fires. Using real burn severity did not clearly lower the cost. The recalibrated model's
average is negative at cost ratios from 0.1 to 0.3 and positive from 0.4 up, and every interval but one (a small gain at 0.05)
includes zero. This test assumes the storm's rainfall is known when the warning is issued.

## How the model works

**Post-fire season** (`season.py`). Day 0 is ignition. A basin is in one of {{second_hazard/states}} states, the
(dNBR, steep-and-burned share) pairs of real basins with each fire weighted equally. State `i` has a debris flow
in the season with probability `p_i`. On each day the image may arrive, the planner protects or waits, and the
event may happen. Survival to day `t` is `1 - p_i G(t)`, which is linear in the state weights, so a belief
reduces to two numbers and backward induction is exact with no grid over beliefs.

**Season probability** (`basins.py`). `p_i` is the recalibrated model averaged over the season's largest
15-minute rainfall, using NOAA Atlas 14 return periods. Smaller storms are ignored, which biases `p_i` low.

**Timing.** `G` is the first recorded debris flow after ignition for {{model/first_flow_days_used}} California fires.

**Pre-fire choice** (`cascade.py`). A dry/not-dry fuel flag, treat or not, loss 1 + V if it burns.

**Why zero can be exact.** The product reports one of five classes, so posteriors are bounded and some cost ratios
lie outside all of them. An unclassified reading with Gaussian error has unbounded evidence, so its value is
never exactly zero inside the range of `p_i`, only negligible. With sixty classes instead of five the window is
{{second_hazard/products/sixty classes, error 0.055/with_clock_zero_outside/0|.3f}} to
{{second_hazard/products/sixty classes, error 0.055/with_clock_zero_outside/1|.3f}}, but the part worth over 1% of cost is
{{second_hazard/products/sixty classes, error 0.055/with_clock_over_1pct_of_cost/0|.2f}} to
{{second_hazard/products/sixty classes, error 0.055/with_clock_over_1pct_of_cost/1|.2f}}. Perfect severity bounds them all.

### Checks on the solver

Agreement with brute-force enumeration of every policy on 400 random small problems; four cases solved by hand;
the textbook cost-loss formula when the clock is removed; value never negative, never above perfect information,
never raised by scrambling the classes or delaying them; zero for no signal, no arrival, or no useful action.
I broke nine lines on purpose (survival weighting, lead time, arrival hazard, which beliefs drive the choice, the
second-hazard term, a coefficient, the fire hold-out, error propagation, storm frequency) and a test failed each time.

## Where the satellite numbers come from

| Quantity | Value | Basis |
|---|---|---|
| dNBR error | {{second_hazard/sigma/0.055 (EMIT, coincident error)|.3f}} or {{second_hazard/sigma/0.148 (EMIT, other-date error)|.3f}} | EMIT reflectance error of 1.0% (coincident) or 2.7% (other dates), abstract of [Coleman and others 2024](https://www.usgs.gov/publications/accuracy-assessment-surface-reflectance-product-emit-imaging-spectrometer), carried through the NBR formula with **assumed** reflectances and independent errors |
| Delay after a pass | 5 days | [EMIT portal FAQ](https://earth.jpl.nasa.gov/emit/data/data-portal/coverage-and-forecasts/): 1 to 7 days for transfer, then within a day |
| Days between daylight passes | {{model/days_between_daylight_passes|.1f}} | derived from a 75 km swath ([Earth Engine catalogue](https://developers.google.com/earth-engine/datasets/catalog/NASA_EMIT_L2A_RFL)) and a 93-minute orbit ([eoPortal](https://www.eoportal.org/satellite-missions/iss-emit)), checked against a simulated orbit; half the passes **assumed** too dark |
| Clear passes | 70% | **assumed**, swept 30 to 90% |

EMIT does not publish a fixed revisit interval and does not image every pass, so the real wait could be longer.

**SWOT is left out on purpose.** Its stated river requirement is about 100 m width with a 21-day repeat, and these basins are
0.2 to 8 km2. It has no measurement that enters this decision. I saw those two SWOT figures only in search
extracts of NASA and USGS pages that refused my requests, so check them before quoting them.

## Which conclusions survive

Replacing the modelled parts one at a time (6,000 draws each; last two columns are shares of draws where either account is non-zero):

| Variant | Exactly zero | Useful but booked as zero | Useless but booked as useful |
|---|---:|---:|---:|
| Main | {{variants/main/worth_exactly_zero|.0%}} | {{variants/main/of_those_missed|.0%}} | {{variants/main/of_those_false|.0%}} |
| Published M1 is true | {{variants/published M1 is the truth/worth_exactly_zero|.0%}} | {{variants/published M1 is the truth/of_those_missed|.0%}} | {{variants/published M1 is the truth/of_those_false|.0%}} |
| Debris flows rarer (logit down 0.7) | {{variants/debris flows half as likely (logit - 0.7)/worth_exactly_zero|.0%}} | {{variants/debris flows half as likely (logit - 0.7)/of_those_missed|.0%}} | {{variants/debris flows half as likely (logit - 0.7)/of_those_false|.0%}} |
| Debris flows equally likely on any day | {{variants/debris flows equally likely on every day/worth_exactly_zero|.0%}} | {{variants/debris flows equally likely on every day/of_those_missed|.0%}} | {{variants/debris flows equally likely on every day/of_those_false|.0%}} |
| Dry fuel raises fire risk tenfold | {{variants/dry fuel risk ratio 10/worth_exactly_zero|.0%}} | {{variants/dry fuel risk ratio 10/of_those_missed|.0%}} | {{variants/dry fuel risk ratio 10/of_those_false|.0%}} |

Survives: mostly zero, and errors in both directions. Does not survive as a number: any single ratio of true to
booked value. Where both are positive its 10th to 90th percentile runs from
{{sweep/all/true_over_booked_where_both_positive/0|.2f}} to {{sweep/all/true_over_booked_where_both_positive/2|.2f}}.

## Limits

- **The wildfire half is thin.** No fire probability was fitted. The dry-fuel risk ratio
  ({{model/risk_ratio/dry months 109 of 148, other months 22 of 108|.1f}}) comes from a published monthly table for the whole
  [South Coast region](https://www.frontiersin.org/articles/10.3389/ffgc.2023.1203536/full), whose wording allows a second reading
  ({{model/risk_ratio/dry months 109 of 131, other months 39 of 125|.1f}}). The sweep spans both. Site fire probability, the flag's error rate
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
