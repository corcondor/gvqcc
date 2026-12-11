"""GVQCC 37-point projection using the organizer's cost ratios.

This is intentionally not an evaluator/ verifier. Inputs must come from
individual verifier receipts of the intended portfolio. Default and
notebook-verification must each be evaluated with their own receipts.
"""
import argparse
import json
from math import log, log1p, sqrt, isfinite

def ratio(x, y):
    if not all(map(isfinite, (x, y))) or min(x, y) <= 0:
        raise ValueError("cost ratios require finite positive values")
    return x / y

def repetitions(e):
    if not 0 <= e < 1/16:
        raise ValueError("epsilon_plus outside positive finite R regime")
    return log(2) / -log1p(-.5 + 2*sqrt(e))

def dqi_ratio(q, paid, old_q, old_paid, *, epsilon_plus=None, old_epsilon_plus=None):
    if (epsilon_plus is None) != (old_epsilon_plus is None):
        raise ValueError("provide BOTH confidence bounds, or neither")
    r = 1.0 if epsilon_plus is None else repetitions(epsilon_plus) / repetitions(old_epsilon_plus)
    return ratio(q, old_q)**2 * ratio(paid, old_paid) * r

def chem_lambeff(lam, gap):
    if not 0 < gap < lam:
        raise ValueError("gap must be positive and less than Lambda")
    return sqrt(gap*(2*lam-gap))

def projection(old_score, dqi, invsqrt, chem):
    return old_score * ratio(1, dqi*invsqrt*chem)**(1/3)

def historical_default():
    old_score, q, paid = 33.71001455934686, 900, 315833.1099707
    target=(old_score/37)**3
    ts={}
    for t in (315000,285000,260000,250000):
        d=dqi_ratio(889,t,q,paid)
        ts[t]={"dqi_ratio_equal_confidence":d,"equal_remaining_cut":1-sqrt(target/d)}
    d=dqi_ratio(889,260000,q,paid)
    inv_34=34/36
    lam=282.42488318975654
    gap=3.914898000050016
    return {"required_portfolio_cost_ratio":target,"dqis":ts,
            "projection_260k_34q_chem_minus3pct":projection(old_score,d,inv_34,.97),
            "required_chem_cut_at_260k_if_36q":1-target/d,
            "required_chem_cut_at_260k_if_34q_same_gate_cost":1-target/(d*inv_34),
            "chem_lambda_max_for_3pct_at_fixed_gap_t_q":(gap+.97**2*(2*lam-gap))/2,
            "chem_t_max_for_3pct_at_fixed_lambeff_q":12408,
            "chem_q_max_for_3pct_at_fixed_lambeff_t":392}

def selftest():
    p=historical_default()
    assert abs(p["required_portfolio_cost_ratio"]-.7562609)<1e-7
    assert abs(p["projection_260k_34q_chem_minus3pct"]-37.3391842)<1e-6
    assert abs(p["required_chem_cut_at_260k_if_34q_same_gate_cost"]-.003078327)<1e-8
    assert 1<repetitions(.000866)<repetitions(.00095)
    assert dqi_ratio(900,315833,900,315833)==1
    assert projection(37,.8,.9,1)>37
    assert abs(chem_lambeff(282.42488318975654,3.914898000050016)-46.86152787070732)<1e-8

if __name__=="__main__":
    selftest()
    print(json.dumps(historical_default(),indent=2))
