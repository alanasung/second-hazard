import numpy as np
import pytest

from second_hazard import basins, debris, sensor
from second_hazard.data import inventory, staley2016, take


@pytest.mark.parametrize(
    "split,published",
    [("Training", (96, 105, 30, 584)), ("Test", (95, 20, 131, 182))],
)
def test_reproduces_the_published_contingency_table(split, published):
    """OFR 2016-1106 table 3, row M1_15: hits, misses, false alarms, correct rejections at 0.5."""
    t = staley2016()
    t = take(t, t["split"] == split)
    said = debris.sigmoid(debris.features(t) @ debris.M1) >= 0.5
    y = t["y"] == 1
    assert published == ((said & y).sum(), (~said & y).sum(), (said & ~y).sum(), (~said & ~y).sum())


def test_logistic_fit_recovers_known_coefficients_and_solves_the_score_equations():
    rng = np.random.default_rng(0)
    x = np.column_stack([np.ones(40000), rng.normal(size=(40000, 2))])
    beta = np.array([-1.0, 0.8, -0.5])
    y = (rng.random(40000) < debris.sigmoid(x @ beta)).astype(float)
    got = debris.fit(x, y)
    assert got == pytest.approx(beta, abs=0.05)
    assert x.T @ (debris.sigmoid(x @ got) - y) == pytest.approx(0, abs=1e-3)


def test_leave_one_fire_out_never_shows_the_test_fire():
    t = basins.study_table()
    seen = []

    def predict(train, test):
        assert not set(train["fire"]) & set(test["fire"])
        assert len(train["y"]) + len(test["y"]) == len(t["y"])
        seen.extend(set(test["fire"]))
        return np.zeros(len(test["y"]))

    debris.leave_one_fire_out(t, predict)
    assert sorted(seen) == sorted(set(t["fire"]))


def test_auc_by_hand():
    y = np.array([0, 0, 1, 1.0])
    assert debris.auc(y, np.array([0.1, 0.4, 0.35, 0.8])) == 0.75
    assert debris.auc(y, np.full(4, 0.3)) == 0.5


def test_study_table_stays_in_the_published_domain():
    t = basins.study_table()
    assert set(t["state"]) == {"CA"}
    assert t["area"].min() >= 0.2 and t["area"].max() <= 8 and t["days"].max() <= 730
    assert len(set(t["fire"])) < len(set(inventory()["fire"]))


def test_season_peak_matches_the_atlas_return_periods():
    peaks = basins.season_peak_i15(50.0, n=200000)
    for years, value in zip(basins.ATLAS_YEARS[1:5], basins.ATLAS_I15[1:5], strict=True):
        assert (peaks > value).mean() == pytest.approx(1 - np.exp(-1 / years), abs=2e-3)


def test_more_burn_never_lowers_season_probability():
    burn = np.linspace(0, 1, 20)
    p = basins.season_probability(debris.M1, burn, burn, 0.23, 28.0)
    assert (np.diff(p) > 0).all()


def test_reflectance_error_propagation_against_simulation():
    rng = np.random.default_rng(0)
    e = 0.01
    draw = {}
    for name, (nir, swir) in (("pre", sensor.NIR_SWIR_BEFORE), ("post", sensor.NIR_SWIR_AFTER)):
        a, b = nir + e * rng.normal(size=200000), swir + e * rng.normal(size=200000)
        draw[name] = (a - b) / (a + b)
    assert (draw["pre"] - draw["post"]).std() == pytest.approx(sensor.dnbr_error(e), rel=0.03)


def test_class_likelihood_against_simulation_and_limits():
    rng = np.random.default_rng(1)
    value = np.array([0.05, 0.3, 0.7])
    like = sensor.class_likelihood(value, 0.1)
    assert like.sum(1) == pytest.approx(1)
    for i, v in enumerate(value):
        got = np.digitize(v + 0.1 * rng.normal(size=200000), sensor.CLASS_BREAKS)
        assert np.bincount(got, minlength=5) / 200000 == pytest.approx(like[i], abs=5e-3)
    assert (sensor.class_likelihood(value, 0).argmax(1) == [0, 2, 4]).all()


def test_pass_geometry_against_a_rotating_orbit():
    """Fly a circular orbit over a rotating Earth and count swath hits, averaged over longitude.

    One site is not enough: the orbit nearly repeats every few days, so some longitudes are favoured.
    """
    days = 40
    lat = np.radians(34.25)
    incl = np.radians(sensor.ISS_INCLINATION_DEG)
    t = np.arange(0, days * 1440, 0.02)  # minutes; 9 km per step, small against the swath
    u = 2 * np.pi * t / sensor.ISS_PERIOD_MIN
    earth = 2 * np.pi * t / 1436.07 + np.radians(5.0) * t / 1440  # plus nodal regression
    x, y, z = np.cos(u), np.sin(u) * np.cos(incl), np.sin(u) * np.sin(incl)
    close = np.abs(np.arcsin(z) - lat) < sensor.EMIT_SWATH_KM / 6371
    step = np.flatnonzero(close)
    x, y, z, earth = x[close], y[close], z[close], earth[close]
    passes = 0
    longitudes = np.radians(np.arange(0, 360, 1.0))
    for lon in longitudes:
        dot = np.cos(lat) * (x * np.cos(earth + lon) + y * np.sin(earth + lon)) + np.sin(lat) * z
        near = dot >= np.cos(sensor.EMIT_SWATH_KM / 2 / 6371)
        hits = step[near]
        passes += bool(len(hits)) + np.sum(np.diff(hits) > 1)
    gap = days * len(longitudes) / passes
    assert gap == pytest.approx(sensor.mean_days_between_passes(daylight=1.0), rel=0.05)
