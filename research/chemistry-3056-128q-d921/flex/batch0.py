import json,sys,subprocess
from pathlib import Path
from inner import *
def replace_pair(U,T,A,s,rounds=2000):
 S=lambda v:' '.join(f'{(v>>j)&((1<<64)-1):x}'for j in range(0,256,64))
 body=f'227 {len(U)} {len(T)} {len(A)} {s}\n'+'\n'.join(S(x)for x in U+T+A)+'\n'
 p=subprocess.run(['./release1/cover',str(rounds)],input=body,text=True,capture_output=True)
 if p.returncode==2:return
 p.check_returncode()
 r=[int(t,16)for t in p.stdout.split()]
 x,y=(sum(r[i+j]<<(j*64)for j in range(4))for i in (0,4))
 assert rank(U+[x,y])==len(U) and rank(T+[x&y])==len(T) and rank(A+[x&y])>len(A)
 return [x,y]
def make(ss):
 s=int(ss);D=json.load(open('release1/replay.json'));seq=[];work=[]
 U=D['U81_199']+[D['p2_199'],D['p3_199']]
 T=U+[x&y for x,y in D['stage3']]
 n=83; A=T[:n];plist=D['stage3'][:n-66]
 while len(A)<88:
  old=len(A);L=A[:]
  while len(A)<88:
   p=replace_pair(L,T,A,s+len(A)*239,1800)
   if not p:break
   plist.append(p);A.append(p[0]&p[1])
  print('prefix',old,len(A),flush=True)
  if old==len(A):break
 if len(A)==88:D['stage3']=plist
 def get(U,T,A,ix):
  old=next(before)
  if not red(bs(U),old[0])[0]and not red(bs(U),old[1])[0]:p=old
  else:
   for j in range(6):
    p=replace_pair(U,T,A,s+len(A)*239+j)
    if p:break
   if not p:p=old
  seq.append(p)
  print('cut',ix,len(A),p==old,flush=True)
  return p
 before=iter(D['stream'])
 gen=Path('d914/base/solver/bank0.py').read_text().split('t_kmb=NativeKMB.blank')[0]
 gen=gen.replace('D=json.loads(SOURCE.read_text())','D=loaded').replace('vx,vy=next(pending)','vx,vy=grab(U,target,A_H,idx_k) if idx_k==cut else grab(base0,Target_H_199,A_H,idx_k)').replace('while len(L_G) < len(Target_G):','base0=pure_H_of_LG(L_G)\n        while len(L_G) < len(Target_G):').replace('grab(U,target,A_H','grab(U,pure_H_of_LG(target),A_H').replace('assert next(pending,None) is None','')
 sys.argv=['batch','release1/replay.json','release1/out.kmb']
 exec(gen,dict(__file__=__file__,loaded=D.copy(),grab=get))
 assert len(seq)==43
 D['stream']=seq
 Path(f'release1/batch{s}.json').write_text(json.dumps(D))
if __name__=='__main__':make(sys.argv[1])
