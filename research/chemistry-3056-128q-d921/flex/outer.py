from profilebank import *
import kickmix as km
def prep(k,tot):
 if k in BANKS:
  H,P,S,V,D,Q=read(k)
  return H,Q
 a=str(km.Circuit.from_file(f'parent/angle_k_{k}.kmb')).splitlines()
 q=addresses+[0]*117
 H=[M]+addresses+[word(k)[i]^word(k)[i-1]for i in range(6,35,7)]
 for j in range(5):q[17+7*j]=H[12+j]
 Q=[]
 for line in a[57:]:
  o,*t=line.split();w=[int(c[1:]) for c in t]
  if o=='CCX':
   u,v=q[w[0]],q[w[1]];H.append(u&v);Q.append((u,v))
   assert w[2]==45+len(Q) and len(bs(H))==len(H)
   q[w[2]]^=u&v
   if len(Q)==tot:break
  elif o=='X':q[w[0]]^=M
  else:
   assert o=='CX' and w[0] not in out
   q[w[1]]^=q[w[0]]
 return H,Q
