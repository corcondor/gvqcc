"""Look for two existing single-wire snapshots differing precisely on x=1. Then verify on all x and all formal histories."""
import discover581 as t
from formal581 import *
from kq581Build import PARENT
from kq587Build import PARENT as TEMP
import random
P='child484.kmb';M='child581.kmb';C='child587.kmb'
assert sha(P)==PARENT and sha(M)==TEMP and sha(C)=='041f7408336a4bc783927ac61f84537a13fbf032b4c05412f79d2eae926ac2f2'
k=t.K=['']+read(M);c=['']+read(C)
assert c[1411]=='Z_POW q18 1.5'and c[9664]=='Z_POW q18 0.5'
# Generate a short list only. The found pair need not be unique.
rng=random.Random(553);xx=list(range(1,257))+[rng.randint(1,N)for j in range(1024)]
history={};hits=0;found=False
for i,g,p,h,q,b in t.replay(xx,0,9668):
 for j,x in enumerate(q):
    if x&1:
        if (1416,18)==(i,j):history[x]=[(i,j)]
        elif x not in history:history[x]=[(i,j)]
    elif x^1 in history:
        hits+=1
        if (1416,18)in history[x^1] and (i,j)==(9668,18):found=True
print('same-wire or cross-wire sample hits',hits,'contains archived pair',found)
assert found
Q=[{0:plane(i)}for i in range(22)]+[{}for _ in range(14)]
B=[{}for i in range(6112)]
Q,B,*_=replace(c[1:1411],Q,B,1410);a=Q[18]
Q,B,*_=replace(c[1411:9664],Q,B,8253);b=Q[18]
print('physical lines',c[1411],c[9664],'A support',a[0].bit_count(),'B support',b[0].bit_count())
assert set(a)=={0}and set(b)=={0}and a[0]^b[0]==1 and a[0]-b[0]==1
assert a[0].bit_count()==1563311 and b[0].bit_count()==1563310
print('PASS A-B=[x=1] as an integer by pointwise support containment')

