import numpy as np
import pytest

from second_hazard.cascade import fire_use_window, fuel_beliefs, values
from second_hazard.season import single_decision_value


def test_hand_solved_prefire_choice():
    # Dry or wet with equal odds, fire chance 0.4 or 0.1, flag never wrong, treatment costs 0.1
    # and halves the chance, no second hazard. Blind: 0.25 untreated, 0.225 treated. Told: dry is
    # 0.3 treated, wet is 0.1 untreated, mean 0.2. Value 0.025.
    v = values(0.1, 0.5, fuel_beliefs(0.5, 0.0, 0.1, 4.0), 0.0, 0.0)
    assert v["first_only"] == pytest.approx(0.025)
    assert v["total"] == pytest.approx(0.025)
    assert v["debris_use"] == 0


def test_second_hazard_can_erase_or_create_the_value_of_the_fire_flag():
    fuel = fuel_beliefs(0.5, 0.1, 0.1, 4.0)
    low, high = fire_use_window(0.1, 0.5, *fuel)
    assert low < 1 < high  # the flag matters when only the fire is counted
    erased = values(0.1, 0.5, fuel, high, high)  # second hazard worth one more `high`
    assert erased["first_only"] > 0 and erased["total"] == pytest.approx(0, abs=1e-12)

    low, high = fire_use_window(0.3, 0.5, *fuel)
    assert low > 1
    V = (low + high) / 2 - 1
    created = values(0.3, 0.5, fuel, V, V)
    assert created["first_only"] == pytest.approx(0, abs=1e-12) and created["fire_use"] > 1e-3


def test_window_is_exactly_where_value_is_positive():
    rng = np.random.default_rng(0)
    inside = 0
    for _ in range(2000):
        fuel = fuel_beliefs(rng.uniform(0.1, 0.9), rng.uniform(0, 0.4), rng.uniform(0.01, 0.2), 3.0)
        cost, cut, V = rng.uniform(0.001, 0.3), rng.uniform(0.1, 0.7), rng.uniform(0, 3)
        low, high = fire_use_window(cost, cut, *fuel)
        gain = values(cost, cut, fuel, V, V)["fire_use"]
        assert (gain > 1e-13) == (low < 1 + V < high) or min(abs(1 + V - low), abs(1 + V - high)) < 1e-6
        inside += gain > 1e-13
    assert 100 < inside < 1900


def test_invariants_over_random_costs():
    rng = np.random.default_rng(1)
    for _ in range(2000):
        fuel = fuel_beliefs(rng.random(), rng.uniform(0, 0.5), rng.uniform(0.001, 0.2), 3.0)
        V0 = rng.uniform(0, 5)
        V1 = V0 * rng.uniform(0.5, 1)
        v = values(rng.uniform(0.001, 0.4), rng.uniform(0.1, 0.9), fuel, V0, V1)
        assert all(v[k] >= -1e-12 for k in v)
        assert v["total"] >= max(v["fire_use"], v["debris_use"]) - 1e-12


def test_coin_flip_flag_is_worthless():
    v = values(0.1, 0.5, fuel_beliefs(0.5, 0.5, 0.1, 4.0), 0.7, 0.7)
    assert v["total"] == pytest.approx(0, abs=1e-12)


def test_agrees_with_the_generic_cost_loss_formula():
    fuel = fuel_beliefs(0.6, 0.2, 0.05, 3.6)
    v = values(0.05, 0.5, fuel, 0.4, 0.4)
    assert v["fire_use"] == pytest.approx(single_decision_value(0.05, 0.5 * 1.4, fuel))
