#!/usr/bin/env python3
"""All addresses and arbitrary targets: 16-bit truth table + 30 free affine bits.
If the circuit uses free directions nonlinearly, reject (no approximation).
This proves equality relative to the parent, not conformity of the parent to XOR ABI.
"""
from temporal_quotient import *
N=1<<16;ONE=(1<<N)-1
xs=np.arange(N,dtype=np.uint32)
T=[int.from_bytes(np.packbits((xs>>i)&1,bitorder='little').tobytes(),'little')for i in range(16)]

def init(Q):
 s=T[:11]+[0]*(Q-11);k=0
 for j in range(5):
  for i in range(6):s[11+7*j+i]=1<<(N+k);k+=1
  s[11+7*j+6]=s[11+7*j+5]^T[11+j]
 assert k==30
 return s

def mul(a,b):
 assert not ((a|b)>>N), 'free target direction in nonlinear control'
 return a&b

def screen(c):
 s=init(c.header[1]);st=Counter();wins=[];prev={}
 for i,o in enumerate(c.ops):
  r=o.raw;q=o.wires
  if r==17:s[q[0]]^=ONE
  elif r==33:s[q[1]]^=s[q[0]]
  elif r==34:s[q[0]],s[q[1]]=s[q[1]],s[q[0]]
  elif r==49:
   p=mul(s[q[0]],s[q[1]]);st['paid']+=1;B=basis([ONE]+s)
   if p in prev:st['repeated_exact_product']+=1
   prev[p]=i
   if not reduce(p,B)[0]:
    st['live_product']+=1
    new=s[:];new[q[2]]^=p
    if len(basis([ONE]+new))==len(B):wins.append(i);st['free_paid']+=1
   s[q[2]]^=p
  elif r==80:s[q[0]]=0
  elif r&127==32:st["phase_free_controls"]+=int(bool((s[q[0]]|s[q[1]])>>N))
 return dict(st),wins

def main():
 p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('out',type=Path);p.add_argument('--banks',type=int,nargs='+',default=list(range(15)));a=p.parse_args();rows=[]
 for k in a.banks:
  c=NativeKMB.read(a.parent/f'angle_k_{k}.kmb');t=time.monotonic();st,w=screen(c);r=dict(bank=k,stats=st,wins=w,seconds=round(time.monotonic()-t,3));rows.append(r);print(r,flush=True);a.out.write_text(json.dumps(rows,indent=2))
if __name__=='__main__':main()
