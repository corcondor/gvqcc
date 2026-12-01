import hashlib
import json
import lzma
import shutil
import sys
import zipfile
from importlib.metadata import version
from pathlib import Path

WORK = Path("work")
PINS = {
    "qv2": "3c03fa53dd86be8e2ea3caa5d37597d371bc49426605a57a6ae8d31adc3c2ef3",
    "q36c": "3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f",
}

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def recover():
    for name, member in (("qv2", "set/dqi.kmb"), ("q36c", "dqi_3fb3bafb.kmb.xz")):
        path = WORK / (name + ".kmb")
        with zipfile.ZipFile(WORK / (name + ".zip")) as z, z.open(member) as src, path.open("wb") as dst:
            with lzma.LZMAFile(src) if member.endswith(".xz") else src as stream:
                shutil.copyfileobj(stream, dst, 4 * 1024 * 1024)
        assert digest(path) == PINS[name], name
        if name == "qv2":
            with zipfile.ZipFile(WORK / "qv2.zip") as z:
                for license_file in ("LICENSE", "NOTICE"):
                    (WORK / license_file).write_bytes(z.read(license_file))
        print(name, PINS[name])

def measure():
    import gc
    import kickmix as km
    import numpy as np

    sys.path.insert(0, str(WORK / "verifier"))
    import verify_submission_dqi as verifier

    assert version("kickmix") == "1.0.0"
    assert digest(Path(verifier.__file__)) == "f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65"
    spec = verifier.ProblemSpecDQI.benchmark_instance(num_shots=4096)
    tables = verifier.FieldTables(km.GF2Field(spec.degree))
    ordinary = verifier.optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r)**2
    mixed = np.full(spec.max_errors + 1, 1 / (spec.max_errors + 1))
    maximum = np.eye(spec.max_errors + 1)[-1]
    seeds = np.random.SeedSequence(20261202).generate_state(32, dtype=np.uint64).reshape(-1, 2)
    panels = []
    for i, (data_seed, sim_seed) in enumerate(seeds):
        label, weights = ("ordinary", ordinary) if i < 8 else ("uniform", mixed) if i < 12 else ("weight35", maximum)
        syndrome, mask, phase = verifier.sample_shots(spec, tables, np.random.default_rng(int(data_seed)), 256, weights)
        panels.append((label, int(sim_seed), verifier.to_bits(syndrome, spec.degree), verifier.to_bits(mask, spec.degree), phase))
    report = {"runtime": version("kickmix"), "official_score_measured": False, "circuits": {}}
    parent_outputs = []
    variants = ("q36c", "qv2", "hmr", "integrated", "transported", "wide", "coupled", "retired", "coupled-transport", "retired-transport")
    for name in variants:
        path = WORK / (name + ".kmb")
        if name in ("wide", "coupled", "retired", "coupled-transport", "retired-transport") and not path.is_file():
            continue
        sha = digest(path)
        if name in PINS:
            assert sha == PINS[name], name
        circuit = km.Circuit.from_file(str(path), format="kmb")
        assert circuit.num_qubits == (900 if name == "q36c" else 889)
        q, m, aux = verifier.validate_registers(circuit, spec)
        q, m = km.array(q), km.array(m)
        summary = dict(sha256=sha, qubits=circuit.num_qubits, static_paid=int(circuit.operation_statistics().num_toffoli_like), batches=[])
        for index, (label, seed, syndrome, mask, phase) in enumerate(panels):
            sim = km.Simulator(batch_size=256, debug_print=False, counting_operations=True, seed=seed)
            sim.use_same_registers_as(circuit)
            sim.write_across_shots(q, syndrome)
            sim.write_across_shots(m, mask)
            sim.do(circuit)
            output = (sim.read_across_shots(q), sim.read_across_shots(aux), sim.read_phase_flipped_across_shots(), sim.read_across_shots(m))
            value_bad = (output[0] ^ syndrome).any(axis=0) | output[1].any(axis=0)
            mismatches = None
            if name == "hmr":
                parent_outputs.append(tuple(array.copy() for array in output))
            elif name not in ("q36c", "qv2"):
                different = [(a ^ b).reshape(-1, 256).any(axis=0) for a, b in zip(output, parent_outputs[index])]
                mismatches = int(np.logical_or.reduce(different).sum())
            row = dict(panel=label, shots=256, paid=int(sim.operation_statistics().num_toffoli_like),
                       value_errors=int(value_bad.sum()), phase_errors=int(((output[2] ^ phase) & ~value_bad).sum()),
                       mask_errors=int((output[3] ^ mask).any(axis=0).sum()), raw_differences_from_547=mismatches)
            summary["batches"].append(row)
            print(name, index, row, flush=True)
            del sim
        report["circuits"][name] = summary
        (WORK / "native.json").write_text(json.dumps(report, indent=2) + "\n")
        del circuit
        gc.collect()

def choose():
    report = json.loads((WORK / "native.json").read_text())
    circuits = report["circuits"]
    baseline = circuits["hmr"]["batches"]
    eligible = []
    for name in ("integrated", "transported", "wide", "retired", "retired-transport"):
        if name not in circuits:
            continue
        rows = circuits[name]["batches"]
        if all(r["raw_differences_from_547"] == 0 and r["paid"] < b["paid"]
               for r, b in zip(rows, baseline, strict=True)):
            eligible.append((sum(r["paid"] for r in rows if r["panel"] == "ordinary"), name))
    assert eligible
    _, name = min(eligible)
    print("Selected", name, circuits[name]["sha256"])
    (WORK / "winner.json").write_text(json.dumps({"circuit": name, **circuits[name]}, indent=2) + "\n")
    print(f"winner={name}")


if __name__ == "__main__":
    {"recover": recover, "native": measure, "choose": choose}[sys.argv[1]]()
