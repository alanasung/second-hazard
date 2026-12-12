"""Regenerate results/results.json, the figures and README.md: `python -m second_hazard.run`."""

import json
import re
import sys

import numpy as np

from . import debris, figures, sensor
from .basins import Population, study_table
from .cascade import fire_use_window, fuel_beliefs, values
from .data import ROOT, first_debris_flow_days, inventory, take
from .season import arrival_hazard, beliefs, event_cdf, single_decision_value, solve

HORIZON = 365
ZERO = 1e-12  # floating-point noise on costs of order one
OUT = ROOT / "results"

# One basin, one season. Only the sources named in sensor.py and cascade.py's fuel numbers below are
# measured; everything marked A is an assumption that the sweep varies.
BASE = dict(
    burning=14,  # A: days from ignition until the burn can be imaged
    latency=5,  # middle of the EMIT portal's 2 to 8 days
    clear=0.7,  # A: chance a pass is cloud free
    lead=14,  # A: days from ordering protection to having it
    effect=0.7,  # A: share of the debris-flow loss that protection prevents
    ratio=0.45,  # A: protection cost / (effect * debris-flow loss)
    dry=148 / 256,  # share of months with chamise moisture at or below 79%, see RISK_RATIO
    error=0.2,  # A: chance the fuel-moisture flag is wrong
    p_wet=0.02,  # A: season fire probability of the site when fuel is not dry
    cut=0.4,  # A: share of fire probability that fuel treatment removes
)
# South Coast row of the contingency table in Frontiers in Forests and Global Change 6:1203536
# (2023): months by chamise moisture (<= 79%) and large-fire area. The article's wording of which
# cell is which is ambiguous, so both readings are carried.
RISK_RATIO = {
    "dry months 109 of 148, other months 22 of 108": (109 / 148) / (22 / 108),
    "dry months 109 of 131, other months 39 of 125": (109 / 131) / (39 / 125),
}
RATIO_MAIN = next(iter(RISK_RATIO.values()))


def daily_chance(days_between, clear):
    """Passes of a precessing orbit have no fixed phase, so arrival is memoryless day to day."""
    return clear / days_between


class Setting:
    """The population, the storm calendar and one satellite, ready to be priced."""

    def __init__(self, beta=None, shift=0.0, calendar=None, sigma=None):
        self.pop = Population(beta, shift)
        self.G = event_cdf(first_debris_flow_days().values(), HORIZON) if calendar is None else calendar
        self.sigma = sensor.dnbr_error(0.010) if sigma is None else sigma
        self.gap = sensor.mean_days_between_passes()

    def classes(self, sigma=None, breaks=sensor.CLASS_BREAKS, perfect=False, p=None):
        p = self.pop.p if p is None else p
        if perfect:
            return beliefs(self.pop.prior, np.eye(len(p)), p)
        like = sensor.class_likelihood(self.pop.dnbr, self.sigma if sigma is None else sigma, breaks)
        return beliefs(self.pop.prior, like, p)

    def price(self, ratio, effect=BASE["effect"], lead=BASE["lead"], earliest=None, daily=None,
              classes=None, whole=None, truth=None):
        """Season cost without and with the product, per unit of debris-flow loss."""
        earliest = BASE["burning"] + BASE["latency"] if earliest is None else earliest
        daily = daily_chance(self.gap, BASE["clear"]) if daily is None else daily
        hazard = arrival_hazard(HORIZON, earliest, daily)
        return solve(self.G, hazard, lead, np.asarray(ratio) * effect, 1.0, effect,
                     self.pop.whole if whole is None else whole,
                     self.classes() if classes is None else classes, truth)


def window(x, gain, floor=ZERO):
    """Smallest and largest x with gain above the floor, or None."""
    on = np.flatnonzero(gain > floor)
    return None if len(on) == 0 else [float(x[on[0]]), float(x[on[-1]])]


def boot_fires(t, statistic, n=1000, seed=0):
    """Percentile interval from resampling whole fires. `statistic(index)` gets row numbers."""
    rng = np.random.default_rng(seed)
    rows = [np.flatnonzero(t["fire"] == f) for f in np.unique(t["fire"])]
    draws = [
        statistic(np.concatenate([rows[j] for j in rng.integers(0, len(rows), len(rows))]))
        for _ in range(n)
    ]
    return np.quantile(draws, [0.025, 0.975], axis=0)


def validation():
    t = study_table()
    held = {k: debris.leave_one_fire_out(t, f) for k, f in debris.CANDIDATES.items()}
    out = {"fires": len(np.unique(t["fire"])), "storms": len(t["y"]), "flows": int(t["y"].sum())}
    out["models"] = {k: debris.score(t["y"], p) for k, p in held.items()}
    for k, p in held.items():
        out["models"][k]["log_loss_fires_equal"] = debris.score(
            t["y"], p, debris.fire_weights(t["fire"]))["log_loss"]

    def loss(p):
        q = np.clip(p, 1e-6, 1 - 1e-6)
        return -t["y"] * np.log(q) - (1 - t["y"]) * np.log(1 - q)

    out["log_loss_gain"] = {}
    for better, worse in (("M1 recalibrated", "published M1"), ("M1 recalibrated", "rain and soil"),
                          ("M1 refit", "rain and soil"), ("M1 recalibrated", "rain only")):
        d = loss(held[worse]) - loss(held[better])
        low, high = boot_fires(t, lambda i, d=d: d[i].mean())
        out["log_loss_gain"][f"{better} over {worse}"] = {
            "mean": float(d.mean()), "low": float(low), "high": float(high)}
    out["reliability"] = {
        k: debris.reliability(t["y"], held[k]) for k in ("published M1", "M1 recalibrated")}

    # Wider looks, so that the choice of domain is visible.
    full = inventory()
    new = (full["previous"] != "Staley and others (2016)") & (full["days"] <= 730)
    subsets = {
        "fires new since 2016, 0.2 to 8 km2": new & (full["area"] >= 0.2) & (full["area"] <= 8),
        "fires new since 2016, under 0.2 km2": new & (full["area"] < 0.2),
        "California fires new since 2016, 0.2 to 8 km2": new & (full["state"] == "CA")
        & (full["area"] >= 0.2) & (full["area"] <= 8),
        "California, any area": (full["state"] == "CA") & (full["days"] <= 730),
    }
    out["other_domains"] = {}
    for name, mask in subsets.items():
        s = take(full, mask)
        out["other_domains"][name] = {"fires": len(np.unique(s["fire"])), "storms": len(s["y"])} | {
            k: {m: v for m, v in debris.score(s["y"], debris.leave_one_fire_out(
                s, debris.CANDIDATES[k])).items() if m in ("log_loss", "mean_predicted", "mean_observed")}
            for k in ("published M1", "M1 recalibrated", "rain and soil")}
    return out, held


def realised(held):
    """What warnings would have cost on held-out storms. No assumed truth: outcomes are recorded."""
    t = study_table()
    ratios = np.array([0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8])

    def blind_m1(train, test):
        mean = {k: np.full(len(test["y"]), np.average(train[k], weights=debris.fire_weights(train["fire"])))
                for k in ("hm23", "dnbr")}
        return debris.sigmoid(debris.features({**test, **mean}) @ debris.M1)

    blind_published = debris.leave_one_fire_out(t, blind_m1)
    pairs = {
        "recalibrated model": (held["M1 recalibrated"], held["rain and soil"]),
        "published model": (held["published M1"], blind_published),
    }
    out = {"cost_ratio": ratios.tolist(), "flow_share": float(t["y"].mean())}
    for name, (sees, blind) in pairs.items():
        cost = {
            k: np.where(p[:, None] > ratios, ratios, t["y"][:, None]) for k, p in
            (("sees", sees), ("blind", blind))}
        gain = cost["blind"] - cost["sees"]
        low, high = boot_fires(t, lambda i, g=gain: g[i].mean(0))
        out[name] = {"mean": gain.mean(0).tolist(), "low": low.tolist(), "high": high.tolist()}
    return out


def second_hazard_alone(s):
    """Where a burn-severity product can and cannot change the protection decision."""
    ratio = np.linspace(0.005, 1.0, 399)
    noise = {"0.055 (EMIT, coincident error)": 0.010, "0.148 (EMIT, other-date error)": 0.027}
    sigmas = {k: sensor.dnbr_error(e) for k, e in noise.items()} | {"0.30": 0.30}
    out = {"mean_probability": s.pop.whole[1], "lowest_state": float(s.pop.p.min()),
           "highest_state": float(s.pop.p.max()), "states": len(s.pop.p)}
    blind = np.minimum(ratio * BASE["effect"] + (1 - BASE["effect"]) * s.pop.whole[1], s.pop.whole[1])

    def both(classes):
        instant = single_decision_value(ratio * BASE["effect"], BASE["effect"], classes)
        a, b = s.price(ratio, classes=classes)
        return {
            "no_clock_zero_outside": window(ratio, instant),
            "with_clock_zero_outside": window(ratio, a - b),
            "with_clock_over_1pct_of_cost": window(ratio, (a - b) / a, 0.01),
            "peak_share_of_cost_no_clock": float((instant / blind).max()),
            "peak_share_of_cost_with_clock": float(((a - b) / a).max()),
            "peak_at_ratio": float(ratio[((a - b) / a).argmax()]),
        }

    out["products"] = {"perfect severity": both(s.classes(perfect=True))}
    for name, sigma in sigmas.items():
        out["products"][f"five classes, error {name}"] = both(s.classes(sigma))
    fine = np.linspace(0.0, 1.0, 59)
    out["products"]["sixty classes, error 0.055"] = both(s.classes(sigmas[next(iter(noise))], fine))
    m, q = s.classes()
    out["class_probability"] = dict(zip(sensor.CLASS_NAMES, (q / m).tolist(), strict=True))
    out["class_share"] = dict(zip(sensor.CLASS_NAMES, m.tolist(), strict=True))
    out["sigma"] = {k: float(v) for k, v in sigmas.items()}
    return out


def maps(s):
    ratio = np.linspace(0.02, 0.9, 89)
    grids = {}

    earliest = np.arange(0, 241, 4)
    rows = []
    for day in earliest:
        a, b = s.price(ratio, earliest=int(day), daily=1.0)
        rows.append((a - b) / a)
    grids["arrival"] = (ratio, earliest, np.array(rows))

    sigma = np.linspace(0, 0.6, 31)
    rows = []
    for x in sigma:
        a, b = s.price(ratio, classes=s.classes(x))
        rows.append((a - b) / a)
    grids["noise"] = (ratio, sigma, np.array(rows))

    prior, rows = [], []
    for shift in np.linspace(-3.5, 3.5, 36):
        other = Setting(shift=shift, calendar=s.G)
        a, b = other.price(ratio)
        prior.append(other.pop.whole[1])
        rows.append((a - b) / a)
    grids["prior"] = (ratio, np.array(prior), np.array(rows))

    table = {}
    for day in (0, 20, 40, 60, 90, 120, 180, 240):
        a, b = s.price(ratio, earliest=day, daily=1.0)
        table[str(day)] = {"zero_outside": window(ratio, a - b),
                           "peak_share_of_cost": float(((a - b) / a).max())}
    lead = {}
    for days in (0, 7, 14, 30, 60, 90):
        a, b = s.price(ratio, lead=days)
        lead[str(days)] = {"zero_outside": window(ratio, a - b),
                           "peak_share_of_cost": float(((a - b) / a).max())}
    return grids, {"arrival_day": table, "lead_days": lead}


def wrong_model(s):
    """The planner trusts one thing while another is true. Costs are what really happens."""
    ratio = np.linspace(0.02, 0.98, 193)
    published = Population(debris.M1)
    right = s.classes()
    cases = {"right model": s.price(ratio, classes=right)}
    cases["planner uses published M1"] = s.price(
        ratio, whole=published.whole, classes=s.classes(p=published.p), truth=(s.pop.whole, right))
    for true_error in (0.15, 0.30):
        cases[f"planner trusts error 0.055, truth {true_error:.2f}"] = s.price(
            ratio, truth=(s.pop.whole, s.classes(true_error)))
    promised = s.price(ratio, whole=published.whole, classes=s.classes(p=published.p))
    out, curves = {}, {"ratio": ratio}
    for name, (a, b) in cases.items():
        gain = a - b
        curves[name] = gain
        out[name] = {
            "best": float(gain.max()), "worst": float(gain.min()),
            "worst_at_ratio": float(ratio[gain.argmin()]),
            "hurts_between": window(ratio, -gain),
            "share_of_ratios_where_it_hurts": float((gain < -ZERO).mean()),
        }
    at = curves["planner uses published M1"].argmin()
    out["planner uses published M1"]["promised_at_worst"] = float((promised[0] - promised[1])[at])
    out["planner uses published M1"]["cost_without_at_worst"] = float(
        cases["planner uses published M1"][0][at])
    return out, curves


def cascade_map(s):
    """Fuel-treatment cost against the size of the second loss, all else at BASE.

    Two cost ratios for protection: 0.25 is outside the window where severity matters, the BASE
    ratio is inside it.
    """
    treat = np.geomspace(2e-3, 0.2, 161)
    loss = np.geomspace(0.01, 10, 161)
    T, Lam = np.meshgrid(treat, loss)
    fuel = fuel_beliefs(BASE["dry"], BASE["error"], BASE["p_wet"], RATIO_MAIN)
    low, high = fire_use_window(1.0, BASE["cut"], *fuel)
    note = {"fire_flag_matters_for_treat_cost_per_loss": [float(1 / high), float(1 / low)], "panels": {}}
    panels = {}
    for ratio in (0.25, BASE["ratio"]):
        a, b = s.price(ratio)
        panels[ratio] = values(T, BASE["cut"], tuple(x[:, None, None] for x in fuel), Lam * a, Lam * b)
        examples = {}
        for c, lam in ((0.015, 0.1), (0.015, 1.0), (0.03, 0.1), (0.03, 1.0), (0.03, 5.0)):
            one = values(c, BASE["cut"], fuel, lam * a, lam * b)
            examples[f"treat {c}, second loss {lam}"] = {
                k: float(x) if x > ZERO else 0.0 for k, x in one.items()}
        note["panels"][str(ratio)] = {
            "season_cost_without": float(a), "season_cost_with": float(b), "examples": examples}
    return (treat, loss, panels), note


def sweep(s, n=20000, seed=0, risk_ratio=None):
    """Draw every assumed quantity over a wide range and count which conclusions survive."""
    rng = np.random.default_rng(seed)

    def uniform(a, b):
        return a + (b - a) * (rng.permutation(n) + rng.random(n)) / n  # one draw per stratum

    def log(a, b):
        return np.exp(uniform(np.log(a), np.log(b)))

    d = {
        "treat": log(1e-4, 0.3), "loss": log(0.01, 10), "protect": log(0.003, 1),
        "effect": uniform(0.3, 0.95), "cut": uniform(0.1, 0.7), "p_wet": log(0.001, 0.1),
        "dry": uniform(0.2, 0.8), "error": uniform(0.05, 0.35),
        "latency": np.round(uniform(1, 60)).astype(int), "lead": np.round(uniform(0, 45)).astype(int),
        "gap": uniform(2, 40), "clear": uniform(0.3, 0.9),
    }
    risk = uniform(*sorted(RISK_RATIO.values())) if risk_ratio is None else risk_ratio
    grid = np.linspace(0.02, 0.30, 29)
    table = np.array([s.classes(x) for x in grid])  # [sigma, m or q, class]
    pick = rng.integers(0, len(grid), n)
    classes = tuple(table[pick, j].T for j in (0, 1))
    start = BASE["burning"] + d["latency"]
    hazard = np.where(np.arange(HORIZON + 1)[:, None] >= start, np.minimum(d["clear"] / d["gap"], 1), 0)
    a, b = solve(s.G, hazard, d["lead"], d["protect"], 1.0, d["effect"], s.pop.whole, classes)
    v = values(d["treat"], d["cut"], fuel_beliefs(d["dry"], d["error"], d["p_wet"], risk),
               d["loss"] * a, d["loss"] * b)
    first, total = v["first_only"], v["total"]

    def summary(m):
        f, g = first[m], total[m]
        useful = g > ZERO
        seen = f > ZERO
        both = useful & seen
        either = useful | seen
        out = {
            "either_number_is_not_zero": float(either.mean()),
            "of_those_missed": float((useful & ~seen).sum() / either.sum()),
            "of_those_false": float((~useful & seen).sum() / either.sum()),
            "of_those_off_by_more_than_a_quarter": float(
                (np.abs(g - f) > 0.25 * np.maximum(f, g))[either].mean()),
            "draws": int(m.sum()),
            "worth_exactly_zero": float((~useful).mean()),
            "first_only_says_zero_but_it_has_value": float((useful & ~seen).mean()),
            "first_only_says_value_but_it_is_zero": float((~useful & seen).mean()),
            "first_only_too_high": float((f > g + ZERO).mean()),
            "first_only_too_low": float((g > f + ZERO).mean()),
            "true_over_booked_where_both_positive": np.quantile(g[both] / f[both], [0.1, 0.5, 0.9]).tolist(),
            "second_use_larger_than_first": float(
                (v["debris_use"][m] > v["fire_use"][m] + ZERO)[useful].mean()),
        }
        for price in (1e-4, 1e-3, 1e-2):
            out[f"wrong_purchase_at_{price:g}"] = float(((f > price) != (g > price)).mean())
            out[f"should_buy_at_{price:g}"] = float((g > price).mean())
        return out

    bands = {"0.01 to 0.1": (0.01, 0.1), "0.1 to 1": (0.1, 1), "1 to 10": (1, 10)}
    out = {"all": summary(np.ones(n, bool))}
    out["by_second_loss"] = {
        k: summary((d["loss"] >= lo) & (d["loss"] < hi)) for k, (lo, hi) in bands.items()}
    out["draws_within_100x_of_the_zero_cutoff"] = int(((total > ZERO / 100) & (total < ZERO * 100)).sum())
    out["interaction"] = {
        "debris_use_and_fire_use_add_up_exactly": float(
            (np.abs(total - v["fire_use"] - v["debris_use"]) <= ZERO).mean()),
        "parts_overstate_total": float((v["fire_use"] + v["debris_use"] > total + ZERO).mean()),
        "parts_understate_total": float((v["fire_use"] + v["debris_use"] < total - ZERO).mean()),
    }
    return out


def survivors(s):
    """The sweep again with the parts that are modelled, not priced, replaced one at a time."""
    uniform_calendar = np.linspace(0, 1, HORIZON + 1)
    variants = {
        "main": (s, None),
        "published M1 is the truth": (Setting(debris.M1), None),
        "debris flows half as likely (logit - 0.7)": (Setting(shift=-0.7), None),
        "debris flows equally likely on every day": (Setting(calendar=uniform_calendar), None),
        "dry fuel risk ratio 10": (s, 10.0),
    }
    keys = ("worth_exactly_zero", "first_only_says_zero_but_it_has_value",
            "first_only_says_value_but_it_is_zero", "of_those_missed", "of_those_false",
            "wrong_purchase_at_0.001")
    return {k: {m: sweep(x, 6000, 1, r)["all"][m] for m in keys} for k, (x, r) in variants.items()}


def readme(results):
    """The text of README.md, which is README.in.md with every {{path|format}} replaced from the results."""

    def look(match):
        path, _, spec = match.group(1).partition("|")
        node = results
        for key in path.strip().split("/"):
            node = node[int(key)] if isinstance(node, list) else node[key]
        return format(node, spec.strip())

    return re.sub(r"\{\{(.+?)\}\}", look, (ROOT / "README.in.md").read_text())


def differences(a, b, path=""):
    """Paths where two result trees disagree by more than rounding across platforms would."""
    if isinstance(a, dict) and isinstance(b, dict) and a.keys() == b.keys():
        return [d for k in a for d in differences(a[k], b[k], f"{path}/{k}")]
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        return [d for i in range(len(a)) for d in differences(a[i], b[i], f"{path}/{i}")]
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return [] if abs(a - b) <= 1e-6 + 1e-4 * abs(a) else [f"{path}: {a} against {b}"]
    return [] if a == b else [f"{path}: {a} against {b}"]


def compute():
    s = Setting()
    results = {}
    results["validation"], held = validation()
    results["realised"] = realised(held)
    results["model"] = {
        "recalibrated_coefficients": s.pop.beta.tolist(), "soil_kf": s.pop.kf,
        "one_year_i15": s.pop.one_year, "days_between_daylight_passes": s.gap,
        "mean_wait_for_a_clear_pass": s.gap / BASE["clear"],
        "first_flow_days_used": int(sum(d <= HORIZON for d in first_debris_flow_days().values())),
        "risk_ratio": RISK_RATIO, "base": BASE,
    }
    results["second_hazard"] = second_hazard_alone(s)
    grids, results["timing"] = maps(s)
    results["wrong_model"], curves = wrong_model(s)
    chart, results["cascade"] = cascade_map(s)
    results["sweep"] = sweep(s)
    results["variants"] = survivors(s)
    return json.loads(json.dumps(results)), (grids, curves, chart)


def main(check=False):
    results, drawings = compute()
    if check:
        committed = json.loads((OUT / "results.json").read_text())
        found = differences(committed, results)
        raise SystemExit("\n".join(found) if found else None)
    OUT.mkdir(exist_ok=True)
    (OUT / "results.json").write_text(json.dumps(results, indent=1) + "\n")
    figures.draw(OUT, results, *drawings)
    (ROOT / "README.md").write_text(readme(results))


if __name__ == "__main__":
    main(check="--check" in sys.argv)
