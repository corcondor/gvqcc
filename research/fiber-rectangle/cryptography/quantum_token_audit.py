#!/usr/bin/env python3
"""
Exact Rational & Integer Verification of HRIT-QToken (Route II Quantum Protocols)
Grounded verbatim in Parts XIII-XVI (program.tex, register.tex, quarter.tex, universal.tex, rounds.tex).
Pure Python 3.10+ standard library only.
"""

from fractions import Fraction
import json
import math


def lambda_pbt(N: int, d: int) -> Fraction:
    return Fraction(N, N - 1 + d * d)


def variable_success_upper(N: int, d: int, n: int) -> Fraction:
    assert n >= N
    lam = lambda_pbt(N, d)
    falling = 1
    for j in range(N):
        falling *= (n - j)
    return Fraction(1, 1) - (Fraction(1, 1) - lam) * Fraction(falling, n ** N)


def one_query_memory_feasible(block_dims: list[int], d: int, n: int) -> dict:
    total_D = sum(block_dims)
    general_lb = (n - 1) * d + 1
    slots = sum(r // d for r in block_dims)
    return {
        "blocks_count": len(block_dims),
        "max_block_dim": max(block_dims),
        "total_carrier_D": total_D,
        "general_decoder_D_lb": general_lb,
        "packed_d_slots": slots,
        "general_necessary_pass": (total_D >= general_lb and slots >= n - 1),
        "one_query_exact_feasible": (slots >= n),
    }


def diamond_compression_error(k: int, D: int) -> Fraction:
    if k >= D:
        return Fraction(0, 1)
    return Fraction(2 * (D - k), D)


def run_quantum_token_audit() -> dict:
    q_d3_cert = Fraction(506, 675)
    q_d4_cert = Fraction(109, 164)
    q_asymp = Fraction(1, 4)
    T = 32

    report = {
        "regime_A_known_povm_token": {
            "rounds_T": T,
            "d3_counterexample_A_single_ub": str(q_d3_cert),
            "d3_T32_cheating_ub_float": round(float(q_d3_cert ** T), 9),
            "d4_gaussian_frame_single_ub": str(q_d4_cert),
            "d4_T32_cheating_ub_float": round(float(q_d4_cert ** T), 9),
            "asymptotic_k2_single_limit": str(q_asymp),
            "asymptotic_k2_T16_limit": str(q_asymp ** 16),
            "ancilla_k_universal_constants": {
                "k=2": "1/4",
                "k=5": str(Fraction(4, 9)),
                "k=10": str(Fraction(9, 16)),
            },
            "adaptive_1qubit_deterministic_min_rounds_d256": math.ceil(math.log2(256)) - 1,
        },
        "regime_B_unknown_povm_delegation": {
            f"d={d}": {
                "N=1_exact_opt": str(lambda_pbt(1, d)),
                "N=2_exact_opt_even_target_dependent": str(lambda_pbt(2, d)),
                "N=3_uniform_opt": str(lambda_pbt(3, d)),
                "N=3_variable_ub_n_eq_d2": str(variable_success_upper(3, d, d * d)),
            }
            for d in (3, 4, 8, 16)
        },
        "hybrid_memory_thresholds_d3_n5": [
            one_query_memory_feasible([4, 4, 4, 4], d=3, n=5),
            one_query_memory_feasible([3, 3, 3, 3, 3], d=3, n=5),
            one_query_memory_feasible([5, 5, 5], d=3, n=5),
        ],
        "hybrid_memory_sub_d_block_d16_n16_20blocks": one_query_memory_feasible(
            [15] * 20, d=16, n=16
        ),
        "diamond_norm_errors": {
            "rim_fold_24_to_22": str(diamond_compression_error(22, 24)),
            "sector_8_through_1_qubit": str(diamond_compression_error(2, 8)),
            "d16_through_3_qubits_k8": str(diamond_compression_error(8, 16)),
        },
    }
    return report


if __name__ == "__main__":
    print(json.dumps(run_quantum_token_audit(), indent=2, sort_keys=True))
