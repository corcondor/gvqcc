"""Emit the new submission file from either the parent NPZ or its released child."""
from pathlib import Path
import json
import os
import shutil
import sys

from coefficients import digest, replay

src, dst = [Path(p).resolve() for p in sys.argv[1:]]
os.chdir(Path(__file__).resolve().parent)
manifest = json.loads(Path('coefficients.json').read_text())
if dst.exists():
    raise FileExistsError(dst)
if digest(src) == manifest['child_sha256']:
    shutil.copyfile(src,dst)
elif digest(src) == manifest['parent_sha256']:
    replay(src,dst)
else:
    raise ValueError('unrecognized parent or child submission')
assert digest(dst) == manifest['child_sha256']
