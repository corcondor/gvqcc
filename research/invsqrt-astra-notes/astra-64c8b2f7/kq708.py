from kq702 import *
d=basis(q+[1<<36])
def ex(v):return '('+('^'.join('q['+str(k)+']' if k<36 else 'w'for k in sl(v)) or '0')+')'
with open('ops708.rs','w')as f:
 print('fn export(q:&[u64;36],w:u64)->[u64;27]{['+','.join(ex(lookup(d,1<<j)) for j in active)+']}',file=f)

