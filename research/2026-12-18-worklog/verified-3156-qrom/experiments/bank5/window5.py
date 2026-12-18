from prep import *
p=json.loads(Path('bank5_wide.json').read_text());H=p['head'];T=p['tail']
def trace(H,T):
 peak=0;rows=[]
 for n in range(len(H)+1):
  mask=(1<<(17+n))-1
  tail=[(u,v)for u,v,t in T if (u|v)&~mask]
  V=[1<<i for i in range(17)]+[x&mask for pair in H[n:]+tail for x in pair]
  r=rank(V)-17
  peak=max(peak,r+(n<len(H)))
  rows.append((n,len(T)-len(tail),r,r+46+(n<len(H))))
 print('peak',peak+46);print('rows',rows[75::5],rows[-8:])
trace(H,T)
