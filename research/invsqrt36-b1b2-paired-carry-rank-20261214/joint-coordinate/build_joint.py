"""Research-only physical HMR rerouting. Original circuit builder Syed Asad Ali; upstream Apache-2.0 NOTICE applies."""
import sys,hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'invsqrt36-1420-3750-csa-20261214'))
from native_kmb import NativeKMB,Op
D=Path(__file__).resolve().parent
k=NativeKMB.read(D/'invsqrt36_1419_3750.kmb')
assert hashlib.sha256(k.to_bytes()).hexdigest()=='40dc0aa0e1258251e112697fb117f69c072cf680738ee09c811d803d2fc5dd39'
def CX(a,t):return Op(33,(a,t))
def CCX(a,b,t):return Op(49,(a,b,t))
def HMR(a,b):return Op(80,(a,),measurement=b)
def Z(a,b):return Op(144,(a,),condition=b)
def CZ(a,c,b):return Op(160,(a,c),condition=b)
A=[33,12,20,8];H=[3,4,19,2];C=[0,9,7,27,21];F=[]
for i in range(4):
 a,h,c,t=A[i],H[i],C[i],C[i+1]
 F += [CX(c,a),CX(c,h),CCX(a,h,t),CX(c,a),CX(c,t),CX(a,h)]
for i in [2,1,0]:
 a,h,c,t=A[i],H[i],C[i],C[i+1];b=274+i
 F += [HMR(t,b),Z(c,b),Z(a,b),CZ(a,h,b),CZ(c,h,b),CZ(a,c,b)]
removed={274,275,276,279};ops=[]
for i,o in enumerate(k.ops):
 if i==4394:ops+=F
 if 4394<=i<4422:continue
 if o.condition is not None and o.condition&0x7fffffff in removed:continue
 ops.append(o)
 if i==4437:ops += [Z(12,279),CZ(3,12,279)]
new=NativeKMB(k.prefix16,k.header,k.sections,ops);raw=new.to_bytes()
assert NativeKMB.parse(raw).to_bytes()==raw
assert hashlib.sha256(raw).hexdigest()=='1b8fb0f3099079062fd63cd8a0157bf357b8383a11d8b560d38a65d8a42b0ea7'
(D/'joint_local_phase.rebuilt.kmb').write_bytes(raw)
print(new.stats())
