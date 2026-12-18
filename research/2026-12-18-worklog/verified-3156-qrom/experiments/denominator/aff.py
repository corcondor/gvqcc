from cols import *
ys={k:(y&7)+((y>>1)&8)for k,y,c in truth}
s=[]
for a in range(1,128):
 for b in range(a+1,128):
  if a^b<b:continue
  classes={}
  for k,y in ys.items():
   v=min(k,k^a,k^b,k^a^b)
   classes.setdefault(v,[]).append((k^v,y))
  cl=[v for v in classes.values()if len(v)>=3]
  for wa in range(16):
   for wb in range(16):
    yy={0:0,a:wa,b:wb,a^b:wa^wb}
    if all(len({y^yy[k]for k,y in V})<=2 for V in cl):
     s.append((a,b,wa,wb,len(classes)))
print(len(s));print(s[:20])
