"""Replay new official restoration failures and classify physical syndrome differences."""
import argparse
import json
from pathlib import Path
import sys
from zipfile import ZipFile

from long_range_products import merge
from phase_projection import read_shared_parent
from score_exact_predicates import HERE, ROOT, measure_module


def run(project, run, parent, output):
    measure = measure_module(project)
    sys.path[:0] = [str(project / "work/fixed315"), str(ROOT / "work/base-8c8/checks")]
    from analyze_residual import field_trace, syndrome_wires
    from gf_reference import berlekamp_massey, mul, power
    from restore_dqi import failing_cases, native_cases

    source = run / "exact-signed-official"
    sha = json.loads((source / "build.json").read_text(encoding="utf-8"))["sha256"]
    tape, alias, original = read_shared_parent(parent, HERE / "compact659-selected/two.log")
    delta = run / f"GVQCC_900Q_{sha[:8]}_signed_delta.zip"
    with ZipFile(delta) as archive:
        candidate, _ = merge(original, alias, tape, archive, sha)
    exact_sha = json.loads((run / "build.json").read_text(encoding="utf-8"))["sha256"]
    with ZipFile(run / f"GVQCC_900Q_{exact_sha[:8]}_exact_delta.zip") as archive:
        exact, _ = merge(original, alias, tape, archive, exact_sha)
    cases = failing_cases(source, sha)
    native = [native_cases(c, cases, 4) for c in (original, candidate, exact)]
    wires = syndrome_wires(parent)
    witnesses = []
    for fixture, base, new, all_controls in zip(cases, *native, strict=True):
        if any(fixture[k] != new[k] for k in ("paid", "value", "phase")):
            raise ValueError("Native replay did not reproduce an official batch")
        for lane, changes in new["changed"]:
            active = set(changes)
            residual = [sum((q in active) << j for j, q in enumerate(word)) for word in wires]
            if sum(value.bit_count() for value in residual) != len(changes):
                raise ValueError("A restoration failure includes a non-syndrome wire")
            recurrence, _ = berlekamp_massey(residual)
            polynomial = recurrence[::-1]
            finding = dict(salt=fixture["salt"], batch=fixture["start"], lane=lane,
                           agrees_with_parent=[lane, changes] in base["changed"],
                           agrees_with_full_flag=[lane, changes] in all_controls["changed"],
                           changed_wires=len(changes), residual=residual, polynomial=polynomial)
            if len(polynomial) == 5 and not (polynomial[1] or polynomial[3]):
                constant, linear = (power(polynomial[i], 2048) for i in (0, 2))
                finding.update(quadratic=[constant, linear, 1],
                               quadratic_irreducible=bool(linear) and field_trace(mul(constant, power(linear, -2))) == 1)
            witnesses.append(finding)
    measure.json_write(output, dict(sha256=sha, full_flag_sha256=exact_sha, witnesses=witnesses, cases=cases,
                                    parent=native[0], candidate=native[1], full_flag=native[2]))
    print(json.dumps([{k: v for k, v in x.items() if k != "residual"} for x in witnesses]), flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "run", "parent", "output"):
        cli.add_argument(name, type=Path)
    run(**vars(cli.parse_args()))
