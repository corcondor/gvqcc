from kq485 import *
A=[25,0,2,10,8,9];B=[31,3,11,33,26,7];C=[22,4,6,12,23,21];D=[32,19,5,20,30,27]
G=[i for i in range(36)if i not in (13,17,28,14,15,18)]
M=4095;xx=list(range(4,16))+list(range(16,61,4))
def cross():
 T=[1<<k for k in range(36)]
 for i,g,p,h,q,b in replay(xx,0,7569):
    if not h:continue
    if i==6413:pre=q[:]
    if i==7313:
       T[p[2]]=T[p[2]]
    if i==7535:
       post=q[:]
       print('postdelta',[(k,hex((post[k]^(pre[k]>>12))&M))for k in G if (post[k]^(pre[k]>>12))&M])
       print('linear',[(k,axes(T[k]))for k in G if T[k]!=1<<k])
       break
    if i<6413:continue
    if g=='CX' and (p[1] not in [13,17,28,14,15,18] and p[0]not in [13,17,28,14,15,18]): T[p[1]]^=T[p[0]]
 print('M',[(i,hex(post[i]&M))for i in [13,17,28,14,15,18]])
 O=[]
 for i,(a,b,c,d) in enumerate(zip(A,B,C,D)):
   z=(post[a]^post[c])&M;u=(post[b]^post[d])&M;s=(post[c]^post[b])&M
   O.extend([((a,c),z),((b,d),u),((a,b,c,d),s)])
 print('offset',[(a,hex(x))for a,x in O])
 return O
if __name__=='__main__':cross()
