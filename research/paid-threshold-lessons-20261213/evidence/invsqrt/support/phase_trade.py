"""Experimental T / executed Toffoli trade. Original InvSqrt by Syed Asad Ali.
Read NOTICE and LICENSE.txt. Every local identity is checked after KMB serialization.
"""
from build import *
from fractions import Fraction
def expand(row):
 gate,_,guard=row.partition(' if ')
 op,*w=gate.split()
 assert op=='CCZ' and len(set(w))==3
 suffix=' if '+guard if guard else ''
 lines=[]
 for j in [1,2,3]:
  for v in itertools.combinations(w,j):
   cxg=[f'CX {p} {v[0]}' for p in v[1:]]
   power='1.75' if j==2 else '0.25'
   lines+=cxg+[f'Z_POW {v[0]} {power}'+suffix]+cxg[::-1]
 return lines
def prove_block(old,g):
 gate,_,guard=old.partition(' if ');w=gate.split()[1:]
 for *q,en,test in itertools.product([0,1],repeat=5):
  wire=dict(zip(w,q))
  ph=Fraction(0)
  for line in g:
   op,_,b=line.partition(' if ')
   if b:assert b==guard
   if not en or b and not test:continue
   name,i,k=op.split()
   if name=='CX':wire[k]^=wire[i]
   else:
    assert name=='Z_POW'
    ph+=Fraction(k)*wire[i]
  assert [wire[i] for i in w]==q
  assert ph%2==int(en and (not guard or test) and all(q))
def make(base,target,mode):
 lines=str(kickmix.Circuit.from_file(base)).splitlines()
 k=NativeKMB.read(base);bdd,guards,*_=audit(k)
 edits=[]
 whole=lines[:23]
 for j,row in enumerate(lines[23:]):
  if row.startswith('CCZ ') and (mode in ('all','inline') or row=='CCZ q5 q11 q7'):
   block=expand(row)
   edits.append(dict(old=j,start=len(whole)-23,line=row,n=len(block),prob=bdd.prob(guards[j])))
   whole+=block
  else:whole.append(row)
 c=kickmix.Circuit('\n'.join(whole)+'\n');c.to_file(target,format='kmb')
 back=str(kickmix.Circuit.from_file(target)).splitlines()
 assert back==whole
 for d0 in edits[::-1]:
  i=23+d0['start'];n=d0['n'];row=d0['line']
  prove_block(row,back[i:i+n])
  back[i:i+n]=[row]
 assert back==lines
 parent=count(base);stats=count(target)
 diff=sum(j['prob'] for j in edits)
 assert (stats['ccz']==0 and (mode=='inline' or diff==37)) if mode in ('all','inline') else (diff==0.25 and len(edits)==1)
 assert stats['mean_paid']==parent['mean_paid']-diff
 assert stats['mean_T']==parent['mean_T']+7*diff and stats['mean_rot']==33 and stats['qubits']==36
 return dict(file=target,**stats,depth=c.reaction_depth(),edits=edits,checks_per_block=32,parent=base,delta_cost_vs_base=27*diff)
def run():
 for mode,tgt in [('all','InvSqrt36_raw.kmb'),('quarter','InvSqrt36_balance.kmb')]:
  res=make('InvSqrt36_paid.kmb',tgt,mode)
  Path('results/'+mode+'.json').write_text(json.dumps(res,indent=2)+'\n')
  print({k:v for k,v in res.items() if k!='edits'},len(res['edits']),flush=True)
if __name__=='__main__':run()
