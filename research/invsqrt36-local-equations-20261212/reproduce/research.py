from fast import *
def basis(a):
 B={}
 for i,v in enumerate(a):add(B,v,1<<i)
 return B
def idx(q,z):
 Q=[q[36]]
 for k in z:Q=[v&~q[k]for v in Q]+[v&q[k]for v in Q]
 return Q
