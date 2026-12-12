"""Post-fire debris-flow probability: the published USGS model, refits of it, and fire-wise scoring.

Every model is a logistic regression on a few columns, so the fits here are Newton's method on the
log likelihood, with a very small ridge so a fold with separated data cannot diverge.
"""

import numpy as np

# Staley and others (2016), USGS OFR 2016-1106, table 1, model M1 at 15 minutes: intercept, then
# rain * (burned at moderate or high severity and steeper than 23 degrees), rain * dNBR/1000,
# rain * soil KF factor. Rain is the accumulation in mm over the peak 15 minutes.
M1 = np.array([-3.63, 0.41, 0.67, 0.70])


def sigmoid(x):
    return 1.0 / (1.0 + np.exp(-np.clip(x, -500, 500)))


def features(t):
    r = t["r15"]
    return np.column_stack([np.ones_like(r), r * t["hm23"], r * t["dnbr"], r * t["kf"]])


def rain_only(t):
    return np.column_stack([np.ones_like(t["r15"]), t["r15"]])


def rain_soil(t):
    """What is known without any post-fire image: rainfall and soil."""
    return np.column_stack([np.ones_like(t["r15"]), t["r15"], t["r15"] * t["kf"]])


def fit(x, y, weight=None, ridge=1e-6, steps=100):
    w = np.ones(len(y)) if weight is None else weight
    beta = np.zeros(x.shape[1])
    penalty = ridge * np.eye(x.shape[1])

    def loss(b):
        eta = x @ b
        return np.sum(w * (np.logaddexp(0, eta) - y * eta)) + 0.5 * b @ penalty @ b

    for _ in range(steps):
        p = sigmoid(x @ beta)
        gradient = x.T @ (w * (p - y)) + penalty @ beta
        hessian = (x * (w * p * (1 - p))[:, None]).T @ x + penalty
        step = np.linalg.solve(hessian, gradient)
        size, now = 1.0, loss(beta)
        while loss(beta - size * step) > now and size > 1e-8:
            size /= 2
        beta = beta - size * step
        if np.abs(size * step).max() < 1e-9:
            break
    return beta


def fire_weights(fires):
    """Give every fire the same total weight, scaled so the weights sum to the number of rows."""
    names, index, counts = np.unique(fires, return_inverse=True, return_counts=True)
    return (len(fires) / len(names)) / counts[index]


def recalibrate(t, weight=None):
    """Logistic recalibration of M1: logit p = a + b * (M1 link). Returns coefficients in M1 form."""
    link = features(t) @ M1
    a, b = fit(np.column_stack([np.ones_like(link), link]), t["y"], weight)
    return b * M1 + np.array([a, 0, 0, 0])


def leave_one_fire_out(t, predict):
    """`predict(train, test)` is called once per fire with that whole fire removed from train."""
    from .data import take

    out = np.empty(len(t["y"]))
    for fire in np.unique(t["fire"]):
        test = t["fire"] == fire
        out[test] = predict(take(t, ~test), take(t, test))
    return out


CANDIDATES = {
    "published M1": lambda train, test: sigmoid(features(test) @ M1),
    "M1 recalibrated": lambda train, test: sigmoid(features(test) @ recalibrate(train)),
    "M1 refit": lambda train, test: sigmoid(features(test) @ fit(features(train), train["y"])),
    "rain and soil": lambda train, test: sigmoid(rain_soil(test) @ fit(rain_soil(train), train["y"])),
    "rain only": lambda train, test: sigmoid(rain_only(test) @ fit(rain_only(train), train["y"])),
    "base rate": lambda train, test: np.full(len(test["y"]), train["y"].mean()),
}


def score(y, p, weight=None):
    w = np.ones(len(y)) if weight is None else weight
    q = np.clip(p, 1e-6, 1 - 1e-6)
    logit = np.log(q / (1 - q))
    a, b = fit(np.column_stack([np.ones_like(logit), logit]), y, w, ridge=1e-4)
    return {
        "log_loss": float(np.average(-y * np.log(q) - (1 - y) * np.log(1 - q), weights=w)),
        "brier": float(np.average((p - y) ** 2, weights=w)),
        "auc": float(auc(y, p)),
        "mean_predicted": float(np.average(p, weights=w)),
        "mean_observed": float(np.average(y, weights=w)),
        "calibration_intercept": float(a),
        "calibration_slope": float(b),
    }


def auc(y, p):
    order = np.argsort(p, kind="stable")
    ranks = np.empty(len(p))
    ranks[order] = np.arange(1, len(p) + 1)
    for value in np.unique(p):
        tie = p == value
        ranks[tie] = ranks[tie].mean()
    pos = y == 1
    n1, n0 = pos.sum(), (~pos).sum()
    return (ranks[pos].sum() - n1 * (n1 + 1) / 2) / (n1 * n0) if n1 and n0 else np.nan


def reliability(y, p, edges=(0, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 1.0001)):
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        m = (p >= lo) & (p < hi)
        if m.any():
            rows.append([float(p[m].mean()), float(y[m].mean()), int(m.sum())])
    return rows
