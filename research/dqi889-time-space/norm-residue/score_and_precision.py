"""Recompute the conditional score targets and Taylor error budgets."""

from decimal import Decimal, localcontext
import json
from math import comb


def audit():
    with localcontext() as ctx:
        ctx.prec = 45
        d = Decimal
        dqi_ratio = d(889)**2 * 285000 / (d(900)**2 * 315834)
        # Do not apply this ratio across different repetition overheads.
        score_after_dqi = d("33.71001") * (-dqi_ratio.ln() / 3).exp()
        relative_rest = d(".97") * d(".9858")
        score_after_three = score_after_dqi * (-relative_rest.ln() / 3).exp()
        tolerance = d(2)**-24
        approximants = []
        for degree, n in ((2, 128), (3, 32), (4, 16)):
            k = degree + 1
            error = d(comb(2*k, k)) / d(4)**k * (d(1)/(2*n))**k * (1+d(1)/n).sqrt()
            approximants.append(dict(degree=degree, equal_intervals=n, relative_Taylor_bound=str(error),
                                     fraction_of_2_to_minus_24=str(error/tolerance),
                                     remaining_relative_error_bound=str(tolerance-error)))
        chemistry_parent = d("242778329.13")
        chemistry_scale = d("46.86152787070732") * 412
        chemistry_non_angle = 14466 - 2 * 4022
        chemistry_caps = {
            "match_15_bank": int((chemistry_parent / chemistry_scale - chemistry_non_angle) / 2),
            "beat_15_bank_by_1p42_percent": int(
                (chemistry_parent * d(".9858") / chemistry_scale - chemistry_non_angle) / 2
            ),
        }
        return dict(dqi_cost_ratio_if_repetition_fixed=str(dqi_ratio),
                    composite_if_only_dqi_changes=str(score_after_dqi),
                    composite_if_all_three_costs_change=str(score_after_three),
                    invsqrt_paid_for_three_percent_at_fixed_width=str(d("1432.25") * d(".97")),
                    invsqrt_taylor=approximants,
                    chemistry_13_bank_fixed_lambda_width_and_non_angle=dict(
                        reference_15_bank_score=str(chemistry_parent), paid_outside_angle=chemistry_non_angle,
                        angle_paid_one_way_caps=chemistry_caps,
                        max_lambda_ratio_for_4022_paid=str(chemistry_parent * d(".9858") /
                                                          (chemistry_scale * 14466))))


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
