# 区間 [A,B) を「選択線の値ごとの線形写像の族」として調べる
import sys; sys.path.insert(0,'/home/claude/e36q')
from cubic import *
import numpy as np
A,B=int(sys.argv[1]),int(sys.argv[2])
SEL=[int(x) for x in sys.argv[3].split(',')]
xs=sim.sample(1<<16); NS=len(xs); ONES=(1<<NS)-1
S,E=simulate(xs,None,lo=A,hi=B,keep=True)
def bits(v): 
    return np.array([(v>>i)&1 for i in range(NS)],dtype=np.uint8) if False else np.frombuffer(v.to_bytes((NS+7)//8,'little'),dtype=np.uint8)
def unpack(v):
    b=np.unpackbits(np.frombuffer(v.to_bytes((NS+7)//8,'little'),dtype=np.uint8),bitorder='little')[:NS]
    return b
In=np.array([unpack(v) for v in S[A]]); Out=np.array([unpack(v) for v in S[B]])
sel=In[SEL].T
keys,inv,cnt=np.unique(sel,axis=0,return_inverse=True,return_counts=True)
print('distinct select patterns',len(keys))
for k,c in zip(keys,cnt): print(''.join(map(str,k)),c)
moved=[i for i in range(36) if not np.array_equal(In[i],Out[i])]
print('wires changed',moved)
const_in=[i for i in range(36) if In[i].min()==In[i].max()]
print('constant at entry',const_in, [int(In[i][0]) for i in const_in])
const_out=[i for i in range(36) if Out[i].min()==Out[i].max()]
print('constant at exit',const_out,[int(Out[i][0]) for i in const_out])
np.save('fam_in.npy',In); np.save('fam_out.npy',Out)
