"""Reject even an arbitrary single nonlinear output direction.
Run beside passive.py. Optional arguments are early36.kmb and the base/ directory.
"""
import subprocess, tempfile, pathlib, json, sys
here=pathlib.Path(__file__).resolve().parent
# Allow a sibling directory during independent replays.
if not (here/'passive.py').exists():sys.path.insert(0,str(here.parent/'loan'))
from passive import sym,ops,dormant,pack,digest,np
a,b=14085,14172
st=sym.State()
st.apply(ops[:a])
q=[x.get(frozenset(),0) for x in st.q]
out=[]
with tempfile.TemporaryDirectory() as td:
 exe=pathlib.Path(td)/'planes'
 subprocess.run(['g++','-std=c++20','-O3','-fopenmp',str(here/'planes.cc'),'-o',str(exe)],check=True)
 for wires in dormant(a,b):
  labels=sorted(wires)
  assert all(not any(st.q[j]) and q[j] for j in labels)
  words=np.unique(pack(q,labels)).astype('<u4')
  result=subprocess.run([str(exe),str(len(labels))],input=words.tobytes(),capture_output=True,check=True)
  k,_,n,_,dirs,_,covered,_,peak=result.stdout.decode().split()
  assert int(k)==len(labels) and int(n)==len(words) and int(covered)==int(dirs)==(1<<int(k))-1
  out.append(dict(labels=labels,words=int(n),dimensions=int(k),nonzero_directions=int(dirs),
   covered_directions=int(covered),max_shifts_checked=int(peak),possible_with_one_nonlinear_direction=False))
print(json.dumps(dict(sha256=digest,inputs=sym.N,start=a,end_exclusive=b,tests=out),indent=2))
