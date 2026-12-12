"""Join the two hazards. Money is in units of the direct wildfire loss, so that loss is 1.

Before the fire season the fuel is dry or not, the planner may treat it, and treatment removes a
share `cut` of the fire probability. If the basin burns it costs 1 and the post-fire season starts
with expected cost V, which is what `season.solve` returns. So the pre-fire choice is a cost-loss
problem whose loss is 1 + V, not 1.
"""

import numpy as np


def fuel_beliefs(dry, error, p_wet, ratio):
    """(mass, mass-weighted fire probability) for a dry/not-dry flag wrong with chance `error`."""
    p_dry = ratio * p_wet
    flagged = (dry * (1 - error) + (1 - dry) * error, dry * (1 - error) * p_dry + (1 - dry) * error * p_wet)
    clear = (dry * error + (1 - dry) * (1 - error), dry * error * p_dry + (1 - dry) * (1 - error) * p_wet)
    return np.array([flagged[0], clear[0]]), np.array([flagged[1], clear[1]])


def prefire_cost(treat_cost, cut, loss, m, q):
    """Minimum expected cost over classes in the leading axis, choosing to treat or not in each."""
    return np.minimum(q * loss, m * treat_cost + (1 - cut) * q * loss).sum(0)


def values(treat_cost, cut, fuel, V_without, V_with):
    """Value of the satellite by use. `fuel` is the pair from `fuel_beliefs`.

    first_only  what a planner books who stops the account at the wildfire loss
    fire_use    true value of only telling the pre-fire decision
    debris_use  true value of only telling the post-fire decision
    total       value of telling both
    """
    m, q = fuel
    blind = (m.sum(0, keepdims=True), q.sum(0, keepdims=True))

    def cost(info, V):
        return prefire_cost(treat_cost, cut, 1 + V, *info)

    zero = np.zeros_like(V_without)
    none = cost(blind, V_without)
    return {
        "first_only": cost(blind, zero) - cost(fuel, zero),
        "fire_use": none - cost(fuel, V_without),
        "debris_use": none - cost(blind, V_with),
        "total": none - cost(fuel, V_with),
        "cost_without": none,
    }


def fire_use_window(treat_cost, cut, m, q):
    """Total loss per fire (1 + V) between which the fuel flag can change the decision.

    Treat when cut * P(fire | flag) * loss > cost, so the flag is worthless unless the loss lies
    strictly between cost / (cut * highest posterior) and cost / (cut * lowest posterior).
    """
    posterior = q / m
    return treat_cost / (cut * posterior.max(0)), treat_cost / (cut * posterior.min(0))
