"""Scale the historical reference score under stated per-task cost ratios."""

import json


BASE_SCORE = 33.71001
TARGET_SCORE = 37.0
BASE_PAID = 315834
BASE_WIDTH = 900


def dqi_ratio(width,paid):
    return (width/BASE_WIDTH)**2*(paid/BASE_PAID)


def main():
    ratio = (BASE_SCORE/TARGET_SCORE)**3
    rows = []
    for width,paid in ((900,315000),(900,285000),(900,260000),(900,250000),
                       (889,315000),(889,285000),(889,260000),(889,250000)):
        dqi = dqi_ratio(width,paid)
        rows.append(dict(width=width,paid=paid,dqi_cost_ratio=dqi,
                         equal_other_cost_cut=1-(ratio/dqi)**0.5,
                         total_score_if_other_costs_fixed=BASE_SCORE/dqi**(1/3)))
    result = dict(historical_comparison_score=BASE_SCORE,target_score=TARGET_SCORE,
                  needed_cost_product_ratio=ratio,needed_cost_product_reduction=1-ratio,
                  only_DQI_at_900Q_paid_max=BASE_PAID*ratio,
                  width_only_900_to_889_score=BASE_SCORE/(889/900)**(2/3),
                  example_889Q_260k_34Q_invsqrt_3pct_chemistry=BASE_SCORE/
                      (dqi_ratio(889,260000)*(34/36)*0.97)**(1/3),
                  assumes_same_DQI_repetition_factor=True,scenarios=rows)
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main()
