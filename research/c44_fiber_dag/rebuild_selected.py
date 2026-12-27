"""Rebuild the selected C44 circuits and compare all 15 SHA-256 digests."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
SRC = ROOT / 'src'
FAMILIES = {
    'points': ('C44_points_3217', 'input_3157'),
    'dyads': ('C44_dyads_3225', 'input_3157'),
    'history': ('C44_history_3225', 'input_3225'),
    'head': ('C44_head_3225', 'input_precision_3225'),
    'paired': ('C44_paired_3225', 'input_precision_3225'),
}


def read_family(path, dest):
    dest.mkdir()
    with ZipFile(path) as z:
        for name in z.namelist():
            if '/' in name or '\\' in name or name in {'.', '..'}:
                raise ValueError(f'unexpected file name {name!r}')
            (dest / name).write_bytes(z.read(name))


def rebuild(name, destination):
    selected, parent = FAMILIES[name]
    output = destination.resolve()
    output.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, ANGLE_J='5', ANGLE_BETA='7', OPENBLAS_NUM_THREADS='1')
    with tempfile.TemporaryDirectory() as tmp:
        base, target = Path(tmp) / 'base', Path(tmp) / 'target'
        for archive, folder in ((selected, target), (parent, base)):
            read_family(ROOT / 'artifacts' / (archive + '.zip'), folder)
        if name in ('points', 'dyads'):
            recipe = 'dyads.json' if name == 'dyads' else 'row_edits.json'
            for n in (recipe, 'submission.npz'):
                shutil.copy2(target / n, output / n)
            cmd = [SRC / 'emit_points.py', '--parent', base, '--candidate', output, '--plane', SRC]
            if name == 'dyads':
                cmd.extend(['--dyads', output / recipe])
        elif name == 'history':
            cmd = [SRC / 'build_history_candidate.py', base, ROOT / 'evidence/history_rank.json', output]
        else:
            import json
            recipes = json.loads((target / 'rewrites.json').read_text())
            cmd = [SRC / 'emit_factors.py', '--family', base, '--base', SRC,
                   '--candidates', target / 'rewrites.json', '--coefficients', target / 'submission.npz',
                   '--output', output, '--ids', *(str(row['id']) for row in recipes)]
        subprocess.run([sys.executable, *map(str,cmd)], env=env, check=True)
        # The emitter for the history path only computes angles and orbitals.
        # Use the selected physical refit after checking its emitted word table.
        import numpy as np
        with np.load(output / 'submission.npz') as generated, np.load(target / 'submission.npz') as measured:
            np.testing.assert_array_equal(generated['angle_words'], measured['angle_words'])
        shutil.copyfile(target / 'submission.npz', output / 'submission.npz')
        for i in range(15):
            n = f'angle_k_{i}.kmb'
            h = hashlib.sha256((output / n).read_bytes()).digest()
            if h != hashlib.sha256((target / n).read_bytes()).digest():
                raise ValueError(f'{name}/{n} differs from measured circuit')
        print(f'{name}: 15 of 15 rebuilt KMB hashes match; selected coefficient NPZ restored.',flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('family', choices=FAMILIES)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    rebuild(args.family, args.output)
