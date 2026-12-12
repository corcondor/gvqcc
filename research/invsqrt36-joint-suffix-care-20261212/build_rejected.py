"""Build a REJECTED experimental KMB, not for submission.
Original circuit author Syed Asad Ali. Inherited NOTICE and LICENSE.txt.
Use Python 3.10+, from this directory: python build_rejected.py
"""
from pathlib import Path
import hashlib, sys
ROOT=Path(__file__).resolve().parent
UP=ROOT.parent/'invsqrt36-conditional-arithmetic-20261212'
sys.path.insert(0,str(UP))
from native_kmb import NativeKMB, Op
k=NativeKMB.read(UP/'path36.kmb')
assert k.stats()['sha256']=='48e30e72178d166d3a662956fb46dec0eb086d5088522e5af3f97bcaf712fbc4'
a,b=19601,19625
assert k.ops[a].wires==(9,8,14) and k.ops[b].wires==(20,9,7)
assert all(7 not in x.wires and (x.raw&127) in (16,17,33) for x in k.ops[a+1:b])
pre=[Op(33,(5,12))]+[Op(33,(i,9)) for i in (5,10,11,24,26)]
block=[Op(160,(9,8),condition=87)]+pre+[Op(49,(12,9,7))]+pre[::-1]+[Op(33,(i,7)) for i in (5,8,11,12,20)]
k.ops=k.ops[:a]+block+k.ops[a+1:b]+k.ops[b+1:]
raw=k.to_bytes()
assert hashlib.sha256(raw).hexdigest()=='4e128dbaf41c1c494f7ce9b674f4c20fe6745bf1129b0e1baa5cb1894f019a2e'
assert raw==(ROOT/'REJECTED_1426.kmb').read_bytes()
print('REJECTED circuit byte match:',len(raw),'bytes')
