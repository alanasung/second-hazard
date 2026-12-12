"""The solver against hand-solvable cases, brute force, and invariants."""

import itertools

import numpy as np
import pytest

from second_hazard.season import arrival_hazard, beliefs, single_decision_value, solve

TOL = 1e-12


def brute_force(G, hazard, lead, C, L, effect, prior, like, p):
    """Enumerate every policy and price it by summing over state, class, arrival day, event day."""
    H = len(G) - 1
    days = range(H)
    n, K = like.shape
    arrive = []
    left = 1.0
    for t in range(H + 1):
        arrive.append(left * hazard[t])
        left *= 1 - hazard[t]
    arrive.append(left)  # never arrives
    event = np.diff(G)

    def price(i, order_day):
        """Expected cost in state i when the order goes in on order_day unless the event is first."""
        total = 0.0 if order_day is None else (1 - p[i]) * C
        for d in days:  # event falls in (d, d + 1]
            chance = p[i] * event[d]
            if order_day is None or d < order_day:
                total += chance * L
            else:
                total += chance * (C + L * ((1 - effect) if d + 1 > order_day + lead else 1))
        return total

    stops = [*days, None]
    best = np.inf
    for blind in stops:  # order on this day if the product is still missing
        total = 0.0
        for a in range(H + 2):
            seen_first = a <= H and (blind is None or a <= blind)
            if not seen_first:
                total += arrive[a] * sum(prior[i] * price(i, blind) for i in range(n))
                continue
            for y in range(K):
                options = [s for s in stops if s is None or s >= a]
                total += arrive[a] * min(
                    sum(prior[i] * like[i, y] * price(i, s) for i in range(n)) for s in options
                )
        best = min(best, total)
    never = min(sum(prior[i] * price(i, s) for i in range(n)) for s in stops)
    return never, best


def random_case(rng, H=6):
    n, K = rng.integers(2, 5), rng.integers(2, 4)
    cuts = np.sort(rng.random(H - 1))
    G = np.concatenate([[0], cuts, [1]])
    prior = rng.dirichlet(np.ones(n))
    like = rng.dirichlet(np.ones(K) * 0.5, size=n)
    p = rng.beta(0.5, 0.5, n)
    hazard = rng.random(H + 1) * rng.integers(0, 2, H + 1)
    return dict(G=G, hazard=hazard, lead=int(rng.integers(0, 4)), C=rng.uniform(0.02, 0.6),
                L=rng.uniform(0.5, 2), effect=rng.uniform(0.2, 1)), prior, like, p


def run(case, prior, like, p):
    out = solve(**case, prior=(1.0, prior @ p), classes=beliefs(prior, like, p))
    return float(out[0]), float(out[1])


def test_matches_brute_force_enumeration():
    rng = np.random.default_rng(0)
    gains = []
    for _ in range(400):
        case, prior, like, p = random_case(rng)
        ours = run(case, prior, like, p)
        assert ours == pytest.approx(brute_force(**case, prior=prior, like=like, p=p), abs=1e-10)
        gains.append(ours[0] - ours[1])
    # The cases must exercise both outcomes, or agreement would say little.
    assert sum(g > 1e-6 for g in gains) > 20
    assert sum(abs(g) < TOL for g in gains) > 20


def test_hand_solved_one_shot():
    # Two equally likely basins, p = 0.2 and 0.8, protection costs 0.5 and is perfect, loss 1.
    # Blind: 0.5 either way. Knowing the basin: 0.2 without and 0.5 with, mean 0.35. Value 0.15.
    G = np.array([0.0, 1.0])
    p, prior = np.array([0.2, 0.8]), np.array([0.5, 0.5])
    out = run(dict(G=G, hazard=np.array([1.0, 0.0]), lead=0, C=0.5, L=1.0, effect=1.0),
              prior, np.eye(2), p)
    assert out == pytest.approx((0.5, 0.35))
    assert single_decision_value(0.5, 1.0, beliefs(prior, np.eye(2), p)) == pytest.approx(0.15)


def test_hand_solved_delay():
    # Event surely happens: half on day 1, half on day 2. Protection is free to use at once.
    # C = 0.4, L = 1. Order on day 0: 0.4. Order on day 1: 0.5 + 0.5 * 0.4 = 0.7. Never: 1.
    G = np.array([0.0, 0.5, 1.0])
    case = dict(G=G, hazard=np.zeros(3), lead=0, C=0.4, L=1.0, effect=1.0)
    assert run(case, np.ones(1), np.ones((1, 1)), np.ones(1)) == pytest.approx((0.4, 0.4))
    # With one day of lead time an order on day 0 saves only the second half: 0.4 + 0.5.
    case["lead"] = 1
    assert run(case, np.ones(1), np.ones((1, 1)), np.ones(1)) == pytest.approx((0.9, 0.9))


def test_value_bounds_and_garbling():
    rng = np.random.default_rng(1)
    for _ in range(300):
        case, prior, like, p = random_case(rng)
        n, K = like.shape
        none, some = run(case, prior, like, p)
        _, perfect = run(case, prior, np.eye(n), p)
        noise = rng.dirichlet(np.ones(K), size=K)
        _, garbled = run(case, prior, like @ noise, p)
        assert none - some >= -TOL
        assert some >= perfect - TOL
        assert garbled >= some - TOL


def test_earlier_arrival_never_hurts():
    rng = np.random.default_rng(2)
    for _ in range(100):
        case, prior, like, p = random_case(rng)
        costs = []
        for day in range(7):
            case["hazard"] = (np.arange(7) == day).astype(float)
            costs.append(run(case, prior, like, p)[1])
        assert all(b >= a - TOL for a, b in itertools.pairwise(costs))


def test_no_signal_no_arrival_and_no_useful_action_are_worth_exactly_zero():
    rng = np.random.default_rng(3)
    positive = 0
    for _ in range(100):
        case, prior, like, p = random_case(rng)
        n, _ = like.shape
        a, b = run(case, prior, np.full((n, 2), 0.5), p)
        assert a - b == pytest.approx(0, abs=TOL)
        a, b = run({**case, "hazard": np.zeros(7)}, prior, like, p)
        assert a == b
        a, b = run({**case, "C": 1.01 * case["L"] * case["effect"]}, prior, np.eye(n), p)
        assert a - b == pytest.approx(0, abs=TOL)  # protection costs more than it can save in any state
        a, b = run({**case, "hazard": np.eye(7)[0]}, prior, np.eye(n), p)
        positive += a - b > 1e-6
    assert positive > 30


def test_a_planner_with_the_right_model_cannot_be_hurt_but_a_wrong_one_can():
    prior, p = np.array([0.5, 0.5]), np.array([0.2, 0.8])
    case = dict(G=np.array([0.0, 1.0]), hazard=np.array([1.0, 0.0]), lead=0, C=0.6, L=1.0,
                effect=1.0, prior=(1.0, 0.5))
    right = beliefs(prior, np.eye(2), p)
    swapped = beliefs(prior, np.eye(2), p[::-1])
    none, some = solve(**case, classes=right)
    assert none - some == pytest.approx(0.1)  # 0.5 blind, 0.5 * 0.2 + 0.5 * 0.6 informed
    none, some = solve(**case, classes=swapped, truth=((1.0, 0.5), right))
    assert none - some == pytest.approx(-0.2)  # orders in the safe basin: 0.5*0.6 + 0.5*0.8 = 0.7


def test_scenarios_solved_together_match_one_at_a_time():
    rng = np.random.default_rng(4)
    case, prior, like, p = random_case(rng)
    C = np.array([0.05, 0.2, 0.5])
    lead = np.array([0, 1, 3])
    together = solve(**{**case, "C": C, "lead": lead}, prior=(1.0, prior @ p),
                     classes=beliefs(prior, like, p))
    for j in range(3):
        alone = run({**case, "C": C[j], "lead": int(lead[j])}, prior, like, p)
        assert (together[0][j], together[1][j]) == pytest.approx(alone, abs=TOL)


def test_arrival_hazard_starts_at_the_earliest_day():
    h = arrival_hazard(10, 4, 0.25)
    assert h[:4].sum() == 0 and (h[4:] == 0.25).all()
