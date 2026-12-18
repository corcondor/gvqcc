"""Generate all 38,679 labelled inputs."""
from pathlib import Path
from itertools import product
import sys
import numpy as np
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here),str(here.parent)]
from shared import D,Y,LAST,POST,evaluate,unpack

q,P=evaluate(Path(sys.argv[1]))
names=LAST+POST[:2]
v=[q[j] for j in D+Y]+[P[j] for j in names]
values=sum(unpack(t)<<j for j,t in enumerate(v))
master=np.unique(2*values+unpack(q[7]))
assert len(master)==38679 and len(np.unique(master>>1))==38679
np.savetxt('points.txt',np.stack((master>>1,master&1),axis=1),fmt='%d')
