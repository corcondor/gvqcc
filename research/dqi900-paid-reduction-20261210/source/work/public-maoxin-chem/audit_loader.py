"""Inspect the published loader circuits without executing notebook cells."""
import ast
import base64
import hashlib
from io import BytesIO
import json
import lzma
from pathlib import Path
import sys
from types import ModuleType
from zipfile import ZipFile

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent / "portfolio-v2"))
from fuse_loaders import trajectory


def sha(data):
    return hashlib.sha256(data).hexdigest()


def manifest(path):
    notebook = json.loads(path.read_text(encoding="utf-8"))
    for cell in notebook["cells"]:
        if cell["cell_type"] != "code":
            continue
        tree = ast.parse("".join(cell["source"]))
        for statement in tree.body:
            if isinstance(statement, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "D" for t in statement.targets):
                return json.loads(ast.literal_eval(statement.value.args[0]))
    raise ValueError("the notebook does not contain the pinned binary manifest")


def public_dataset_file(owner, dataset, file, size, digest):
    from kaggle import api
    from kaggle.api.kaggle_api_extended import ApiDownloadDatasetRequest

    request = ApiDownloadDatasetRequest()
    request.owner_slug, request.dataset_slug, request.file_name = owner, dataset, file
    data = bytearray()
    with api.build_kaggle_client() as client:
        response = client.datasets.dataset_api_client.download_dataset(request)
        response.raise_for_status()
        for chunk in response.iter_content(1 << 20):
            data.extend(chunk)
            if len(data) > size:
                raise ValueError("the dataset response exceeds the published size")
    if len(data) != size or sha(data) != digest:
        raise ValueError("the public dataset file differs from the notebook's pin")
    return data


def restore_arrays(raw, pin):
    if sha(raw) != pin["base_npz_sha"]:
        raise ValueError("the public chemistry table differs from the pinned base")
    with np.load(BytesIO(raw), allow_pickle=False) as source:
        arrays = {name: source[name] for name in source.files}
    for name, key, dtype in (("U", "u_b85", "<f8"), ("W", "w_b85", "<f8"),
                             ("H2_I", "h2_b85", "<f8"), ("angle_words", "aw_b85", "<i8")):
        planes = np.frombuffer(lzma.decompress(base64.b85decode(pin[key])), dtype=np.uint8)
        delta = np.ascontiguousarray(planes.reshape(8, -1).T).view("<u8").reshape(-1)
        base = arrays[name].astype(dtype).view("<u8").reshape(-1)
        arrays[name] = (base ^ delta).view(dtype).reshape(arrays[name].shape)
    if sha(b"".join(arrays[k].tobytes() for k in ("U", "W", "H2_I", "angle_words"))) != pin["delta_arrays_sha"]:
        raise ValueError("the reconstructed parameter table differs from the published table")
    return arrays


def gf2_basis(vectors):
    basis = {}
    for vector in vectors:
        while vector:
            bit = vector.bit_length()
            if bit not in basis:
                basis[bit] = vector
                break
            vector ^= basis[bit]
    return basis


def product_profiles(codec, registers, width, gates, previous, current):
    """Measure the product functions only on the two legal loader trajectories."""
    rows = np.concatenate((previous, current))
    addresses = np.tile(np.arange(len(current), dtype=np.uint32), 2)
    packed = lambda v: int.from_bytes(np.packbits(v, bitorder="little").tobytes(), "little")
    active = (1 << len(rows)) - 1
    value = [0] * width
    for j, q in enumerate(registers["selection"]):
        value[q] = packed((addresses >> j) & 1)
    for j in range(rows.shape[1]):
        for i, q in enumerate(registers[f"word_{j}"]):
            value[q] = packed((rows[:, j] >> i) & 1)
    initial = [active, *value]
    products = []
    directional = 0
    halves = (1 << len(current)) - 1
    for code, q, _ in gates:
        if code == codec.X:
            value[q[0]] ^= active
        elif code == codec.CX:
            value[q[1]] ^= value[q[0]]
        elif code == codec.CCX:
            a, b, target = q
            product = value[a] & value[b]
            directional += (product & halves) != (product >> len(current))
            products.append(product)
            value[target] ^= product
        elif code == codec.HMR:
            value[q[0]] = 0
    return dict(product_truth_rank=len(gf2_basis(products)),
                product_rank_over_input=len(gf2_basis(initial + products)) - len(gf2_basis(initial)),
                products_depending_on_direction=directional)


def main():
    pin = manifest(HERE / "qcc-33-632-3-220-ccx-chemistry-loader.ipynb")
    bundle = public_dataset_file("aaronflouro", "vqcc-33-62172-bundle", "submission_zip.bin",
                                 pin["bundle"]["size"], pin["bundle"]["sha"])
    codec = ModuleType("loader_codec_for_audit")
    with ZipFile(ROOT / "outputs/GVQCC_highscore_v2_fusion_reproduction.zip") as source:
        exec(compile(source.read("source/loader_codec.py"), "loader_codec.py", "exec"), codec.__dict__)
    receipt = []
    with ZipFile(BytesIO(bundle)) as source:
        base = source.read("dfthcsos/submission.npz")
        arrays = restore_arrays(base, pin)
        with np.load(BytesIO(base), allow_pickle=False) as original:
            base_words = original["angle_words"]
        words = arrays["angle_words"]
        count = words.shape[1] // 15
        print("angle words", words.shape, "words per bank", count, flush=True)
        for k in range(15):
            name = f"angle_k_{k}.kmb"
            if name in pin["loaders_new_b85"]:
                raw = lzma.decompress(base64.b85decode(pin["loaders_new_b85"][name]))
                expected = pin["loaders_new_sha"][name]
            else:
                raw = source.read("dfthcsos/" + name)
                expected = pin["loaders_base"][name]
            if sha(raw) != expected:
                raise ValueError(f"{name} differs from the publication")
            _, registers, width, gates = codec.load(raw)
            current = words[:, k*count:(k+1)*count]
            previous = words[:, (k-1)*count:k*count] if k else np.zeros_like(current)
            checks = trajectory(codec, registers, width, gates, previous, current)
            row = dict(bank=k, sha256=expected, qubits=width, addresses=len(words),
                       checked_transitions=2*len(words), **codec.summarize(gates),
                       **product_profiles(codec, registers, width, gates, previous, current))
            row["changed_words_from_aaron"] = int(np.count_nonzero(current != base_words[:, k*count:(k+1)*count]))
            if len(checks) != row["hmr"]:
                raise ValueError("HMR schedule audit failed")
            receipt.append(row)
            print(json.dumps(row), flush=True)
    (HERE / "method-audit.json").write_text(json.dumps(receipt, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
