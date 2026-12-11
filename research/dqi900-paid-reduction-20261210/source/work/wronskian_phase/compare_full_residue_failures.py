"""Compare only genuine official failures on the two complete circuits."""

import argparse
from pathlib import Path
from zipfile import ZipFile

from full_residue_phase import HERE, PREVIOUS, ROOT, merge, measure_module, read_shared_parent
from publish_score_exact import audited, rows


def run(args):
    import compact659

    measure = measure_module(args.project)
    from replay659 import FoldedRuntime

    build, official = audited(args.run)
    sha = build["sha256"]
    before = args.signed_delta
    after = args.candidate_delta or args.run / f"GVQCC_900Q_{sha[:8]}_wronskian_residue_delta.zip"
    tape, alias, base = read_shared_parent(args.parent, HERE / "compact659-selected/two.log")
    failures = [(salt, row) for salt in ("default", "notebook") for row in rows(args.run / f"{salt}.jsonl")
                if row["value"] or row["phase"]]
    cases = [(dict(salt=salt, start=row["start"], sample_seed=row["sample_seed"]),
              measure.ordinary(int(row["sample_seed"])), int(row["measurement_seed"])) for salt, row in failures]
    comparisons = []
    for digest, path in ((args.reference_sha, before), (sha, after)):
        with ZipFile(path) as archive:
            circuit, _ = merge(base, alias, tape, archive, digest)
        runtime = FoldedRuntime(HERE / "native_multichart_gray.dll", circuit, scored_only=True,
                                fuse_gray=True, extra_seams=True)
        comparisons.append(compact659.evaluate(circuit, runtime, cases, measure, 4))
    for (_, old), a, b in zip(failures, *comparisons, strict=True):
        assert all(b[k] == old[k] for k in ("paid", "phase", "value"))
        assert all(a[k] == b[k] for k in ("quantum_sha256", "input_sha256", "mask", "raw_phase_bits", "value_bits"))
    measure.json_write(args.run / "official-failures-paired.json",
                       dict(sha256=sha, parent_sha256=args.reference_sha, compared_batches=len(cases),
                            restoration_errors=sum(r["value_errors"] for r in official),
                            phase_errors=sum(r["phase_errors"] for r in official), parent=comparisons[0],
                            candidate=comparisons[1]))
    print("Identical full-circuit output on", len(cases), "official failure batches", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "run", "signed_delta"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--parent", type=Path, default=ROOT / "outputs/GVQCC_900Q_7c92559a.kmb.zst")
    parser.add_argument("--reference-sha", default=PREVIOUS)
    parser.add_argument("--candidate-delta", type=Path)
    run(parser.parse_args())
