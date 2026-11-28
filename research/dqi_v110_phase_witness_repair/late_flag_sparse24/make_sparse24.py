"""Derive sparse24 from the published #381 source. No input fixtures used."""
from pathlib import Path
import sys
p=Path(sys.argv[1]).read_text()
old='constexpr U K=32, M=840-K, R=K+M-1;'
assert p.count(old)==1 and 'EXACT_GHOST_RANK 24' in p
p=p.replace(old,'constexpr U K=24, M=840-K, R=K+M-1;').replace('collision probability <= 2^-32','collision probability <= 2^-24')
Path(sys.argv[2]).write_text(p)
