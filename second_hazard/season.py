"""The post-fire season as an exact sequential decision problem.

Day 0 is ignition. At most one damaging debris flow happens in the season. In basin state i it
happens with probability p_i, and given that it happens its day has cumulative distribution G,
the same for every state. A planner may order protection once, for cost C; it starts to work
`lead` days later and then prevents a share `effect` of the loss L. A burn-severity product may
arrive on a random day and put the basin in one of K classes.

Within a day: the product may arrive, then the planner orders or waits, then the event may happen.

Because survival to day t is 1 - p_i G(t), every cost is linear in the state weights. A belief is
therefore fully described by two numbers, its mass m and its mass-weighted event probability q,
both left unnormalised. That makes the belief-state recursion exact with no grid over beliefs.
"""

import numpy as np


def beliefs(prior, likelihood, p):
    """Joint mass and event probability for each class. `likelihood[i, y]` is P(y | state i)."""
    joint = prior[:, None] * likelihood
    return joint.sum(0), p @ joint


def arrival_hazard(days, earliest, daily):
    """Chance the product arrives on day t given it has not yet: zero before `earliest`."""
    return np.where(np.arange(days + 1) >= earliest, daily, 0.0)


def _order_now(t, lead, G, C, L, effect, m, q):
    last = len(G) - 1
    working = G[np.minimum(t + lead, last)]
    return C * (m - q * G[t]) + L * q * ((working - G[t]) + (1 - effect) * (1 - working))


def solve(G, hazard, lead, C, L, effect, prior, classes, truth=None):
    """Expected season cost of the best policy, with and without the product.

    `prior` is (m, q) and `classes` is (m[K], q[K]) as the planner believes them. If `truth` is
    given as ((m, q), (m[K], q[K])) the planner still chooses with its own beliefs, but the
    returned costs are what those choices really cost.

    C, L, effect and lead broadcast over scenarios in their trailing axis; hazard is [day] or
    [day, scenario].
    """
    m0, q0 = prior
    my, qy = (np.asarray(a, float) for a in classes)
    (tm0, tq0), (tmy, tqy) = truth if truth is not None else (prior, classes)
    tmy, tqy = np.asarray(tmy, float), np.asarray(tqy, float)
    C, L, effect, hazard = (np.asarray(a, float) for a in (C, L, effect, hazard))
    lead = np.asarray(lead, int)
    size = np.broadcast_shapes(C.shape, L.shape, effect.shape, lead.shape, hazard.shape[1:])
    if my.ndim == 1:
        my, qy, tmy, tqy = (a.reshape((-1,) + (1,) * len(size)) for a in (my, qy, tmy, tqy))

    horizon = len(G) - 1
    told = np.zeros(my.shape[:1] + size)  # planner's value after seeing class y
    told_true = told.copy()
    waiting = np.zeros(size)  # no product yet, but one may come
    waiting_true = waiting.copy()
    never = np.zeros(size)  # there is no product
    never_true = never.copy()

    for t in range(horizon - 1, -1, -1):
        risk = G[t + 1] - G[t]
        h = hazard[t + 1]

        hold = L * q0 * risk + (1 - h) * waiting + h * told.sum(0)
        hold_true = L * tq0 * risk + (1 - h) * waiting_true + h * told_true.sum(0)
        order = _order_now(t, lead, G, C, L, effect, m0, q0)
        order_true = _order_now(t, lead, G, C, L, effect, tm0, tq0)
        act = order < hold
        waiting, waiting_true = np.where(act, order, hold), np.where(act, order_true, hold_true)

        hold = L * q0 * risk + never
        hold_true = L * tq0 * risk + never_true
        act = order < hold
        never, never_true = np.where(act, order, hold), np.where(act, order_true, hold_true)

        hold = L * qy * risk + told
        hold_true = L * tqy * risk + told_true
        order = _order_now(t, lead, G, C, L, effect, my, qy)
        order_true = _order_now(t, lead, G, C, L, effect, tmy, tqy)
        act = order < hold
        told, told_true = np.where(act, order, hold), np.where(act, order_true, hold_true)

    h = hazard[0]
    with_product = (1 - h) * waiting_true + h * told_true.sum(0)
    return never_true, with_product


def event_cdf(days, horizon):
    """Empirical CDF on days 0..horizon from observed event days, dropping any after the horizon."""
    days = np.asarray([d for d in days if d <= horizon], float)
    return np.array([(days <= t).mean() for t in range(horizon + 1)])


def single_decision_value(C, saved, classes):
    """Order now or never, no clock: value of seeing the class before deciding.

    `saved` is the loss avoided per unit probability, effect * L. This is the textbook cost-loss
    problem and the limit of `solve` when the product is instant and protection has no lead time.
    """
    m, q = (np.asarray(a, float) for a in classes)
    shape = (-1,) + (1,) * np.ndim(C)
    net = saved * q.reshape(shape) - C * m.reshape(shape)
    return np.maximum(net, 0).sum(0) - np.maximum(net.sum(0), 0)
