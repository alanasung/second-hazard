"""A population of burned basins: what severity could be, and the season's debris-flow chance."""

import numpy as np

from . import debris
from .data import inventory, take

# NOAA Atlas 14, volume 6 version 2, partial-duration 15-minute intensity (mm/h) at 34.25 N
# 118.10 W in the San Gabriel Mountains, read from the NOAA point server.
ATLAS_YEARS = np.array([1, 2, 5, 10, 25, 50, 100, 200, 500, 1000.0])
ATLAS_I15 = np.array([50, 67, 91, 110, 137, 158, 181, 205, 238, 265.0])


def study_table():
    """California, within M1's published domain: 0.2 to 8 km2 and the first two years after fire."""
    t = inventory()
    keep = (t["state"] == "CA") & (t["area"] >= 0.2) & (t["area"] <= 8) & (t["days"] <= 730)
    return take(t, keep)


def season_peak_i15(one_year, n=400):
    """Equal-probability values of the season's largest 15-minute intensity.

    Exceedances of x are Poisson with the Atlas rate, so P(max <= x) = exp(-rate(x)). The Atlas
    curve gives growth relative to the 1-year value; below 1 year it is extended in log(years).
    """
    u = (np.arange(n) + 0.5) / n
    log_years = -np.log(-np.log(u))
    growth = np.interp(log_years, np.log(ATLAS_YEARS), ATLAS_I15 / ATLAS_I15[0])
    slope = (ATLAS_I15[1] / ATLAS_I15[0] - 1) / np.log(2)
    growth = np.where(log_years < 0, np.maximum(1 + slope * log_years, 0), growth)
    return one_year * growth


def severity_states(t):
    """Distinct basins as (dNBR, HM23) states, every fire carrying the same prior weight."""
    key = np.column_stack([np.unique(t["fire"], return_inverse=True)[1], t["dnbr"], t["hm23"]])
    _, first = np.unique(key, axis=0, return_index=True)
    s = take(t, first)
    w = debris.fire_weights(s["fire"])
    return s["dnbr"], s["hm23"], w / w.sum()


def season_probability(beta, dnbr, hm23, kf, one_year, shift=0.0):
    """Chance that the season's largest storm causes a debris flow. Smaller storms are ignored."""
    r = season_peak_i15(one_year) / 4
    link = beta[0] + shift + r[None, :] * (beta[1] * hm23 + beta[2] * dnbr + beta[3] * kf)[:, None]
    return debris.sigmoid(link).mean(1)


class Population:
    """Severity states, prior weights and event probabilities under one probability model."""

    def __init__(self, beta=None, shift=0.0):
        t = study_table()
        self.beta = debris.recalibrate(t) if beta is None else np.asarray(beta, float)
        self.dnbr, self.hm23, self.prior = severity_states(t)
        self.kf = float(np.median(t["kf"]))
        self.one_year = float(np.median(t["i15_1yr"]))
        self.p = season_probability(
            self.beta, self.dnbr, self.hm23, self.kf, self.one_year, shift
        )

    @property
    def whole(self):
        return 1.0, float(self.prior @ self.p)
