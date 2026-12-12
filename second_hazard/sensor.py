"""Measurement models that stand in for a satellite. No EMIT or SWOT product is read anywhere."""

import math

import numpy as np

# Coleman and others (2024), abstract: EMIT surface reflectance standard error in absolute units,
# 1.0% against coincident field spectra and 2.7% against spectra from other dates and times.
EMIT_REFLECTANCE_ERROR = {"coincident": 0.010, "other date": 0.027}
# EMIT data portal FAQ: downlink and transfer "typically takes between 1 and 7 days", then
# available "within a day".
EMIT_LATENCY_DAYS = (2, 8)
EMIT_SWATH_KM = 75.0  # Earth Engine catalogue entry for EMIT L2A
ISS_PERIOD_MIN = 93.0  # eoPortal, ISS: EMIT
EARTH_RADIUS_KM = 6371.0
SIDEREAL_DAY_MIN = 1436.07
ISS_INCLINATION_DEG = 51.6  # the +/-51.6 degree latitude limit of the ground track

# Assumed, not sourced: chaparral reflectance near 860 and 2200 nm before and after fire.
NIR_SWIR_BEFORE = (0.25, 0.15)
NIR_SWIR_AFTER = (0.15, 0.20)
# Assumed: the widely used Key and Benson style dNBR breaks, in dNBR/1000. Only the 0.1 edge of the
# unburned band was checked against a source.
CLASS_BREAKS = np.array([0.10, 0.27, 0.44, 0.66])
CLASS_NAMES = ["unburned", "low", "moderate-low", "moderate-high", "high"]


def nbr_error(nir, swir, e):
    """First-order error of (nir - swir) / (nir + swir) with independent band errors e."""
    return 2 * e * math.hypot(nir, swir) / (nir + swir) ** 2


def dnbr_error(e):
    return math.hypot(nbr_error(*NIR_SWIR_BEFORE, e), nbr_error(*NIR_SWIR_AFTER, e))


def mean_days_between_passes(latitude=34.25, daylight=0.5):
    """Mean gap between usable passes of an ISS swath, from orbit geometry alone.

    Seen from the turning Earth the track crosses a parallel at angle g, so a swath of width w
    covers w / sin g along it, twice per orbit. `daylight` is the assumed share of passes with
    enough sun; cloud is handled separately.
    """
    lat, incl = math.radians(latitude), math.radians(ISS_INCLINATION_DEG)
    speed = 2 * math.pi * EARTH_RADIUS_KM / ISS_PERIOD_MIN
    east = speed * math.cos(incl) / math.cos(lat)
    north = math.sqrt(speed**2 - east**2)
    east -= 2 * math.pi * EARTH_RADIUS_KM * math.cos(lat) / SIDEREAL_DAY_MIN
    along = EMIT_SWATH_KM * math.hypot(north, east) / north
    crossings = 2 * 1440 / ISS_PERIOD_MIN
    return 2 * math.pi * EARTH_RADIUS_KM * math.cos(lat) / (crossings * along) / daylight


def normal_cdf(x):
    return 0.5 * (1 + np.vectorize(math.erf)(np.asarray(x, float) / math.sqrt(2)))


def class_likelihood(value, sigma, breaks=CLASS_BREAKS):
    """P(reported class | true basin dNBR) when the reported dNBR is true + Normal(0, sigma)."""
    edge = np.concatenate([[-np.inf], breaks, [np.inf]])
    if sigma == 0:
        return (np.digitize(value, breaks)[:, None] == np.arange(len(breaks) + 1)).astype(float)
    return np.diff(normal_cdf((edge[None, :] - np.asarray(value)[:, None]) / sigma), axis=1)
