"""Combine these two earlier arithmetic edits with the new 32-angle schedule."""

import sys
from pathlib import Path

import kickmix as km
from build import emit, filter255
from rare4 import transform

src = str(km.Circuit.from_file(str(Path(sys.argv[1])))).splitlines()
mid = filter255(src)
emit(mid, sys.argv[2])
emit(transform(mid), sys.argv[3])
