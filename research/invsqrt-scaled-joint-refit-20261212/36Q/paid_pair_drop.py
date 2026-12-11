"""Find compute/inverse Toffoli pairs with only phase readouts in their light-cone."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from trace_kmb import km,replay,target,rotations,N,U
from elide import PIN
from scipy.optimize import linprog

def scan(lines,fine):
 out=[];count=0;dep=0
 for i,l in enumerate(lines):
    op,*a=l.split()
    if op=='PUSH_CONDITION':dep+=1
    if op=='POP_CONDITION':dep-=1
    if op!='CCX' or len(a)!=3 or dep:continue
    p,q,t=map(lambda v:int(v[1:]),a)
    m=1<<t; tested=[]
    for j,s in enumerate(lines[i+1:i+701],i+1):
      op,*a=s.split();inline='if' in a
      qk=[int(q[1:]) for q in a if q.startswith('q')];touch=m&sum(1<<k for k in qk)
      if op in ('PUSH_CONDITION','POP_CONDITION','REGISTER','APPEND_TO_REGISTER','BIT_INVERT','NEG'):continue
      if not touch:continue
      if inline or op in ('HMR','R'):break
      if op=='CX':
        if m>>qk[0]&1:m^=1<<qk[1]
      elif op=='SWAP':
        if ((m>>qk[0])^(m>>qk[1]))&1:m^=(1<<qk[0])|(1<<qk[1])
      elif op=='X':pass
      elif op in ('Z_POW','Z','CZ','CCZ'):
        if j not in fine:break
        tested.append(j)
      elif op=='CCX':
        if m>>qk[0]&1 or m>>qk[1]&1:break
        if m == (1<<qk[2]):
          count+=1
          out.append((i,j,tested.copy(),(p,q),tuple(qk[:2])))
      else:break
 return out,count
def fit(B,r,tol,base):
    if not B.shape[1]:return ([], -np.inf)
    q=np.unique(np.r_[np.arange(0,len(r),2500),np.argpartition(tol-np.abs(base),450)[:450]])
    D=B.astype(np.float32); S=2**25
    for k in range(32):
        h=B[q].astype(float);rhs=np.r_[tol[q]-r[q],tol[q]+r[q]]/S
        d=linprog(np.r_[np.zeros(B.shape[1]),-1],
            A_ub=np.r_[np.c_[h,np.ones(len(q))],np.c_[-h,np.ones(len(q))]],b_ub=rhs,bounds=[(None,None)]*(B.shape[1]+1),method='highs-ds')
        assert d.success
        w=np.rint(d.x[:-1]*S).astype(np.int64)
        z=r.copy()
        for j,v in enumerate(w):z+=B[:,j]*v
        slack=tol-np.abs(z)
        if slack.min()>=d.x[-1]*S-50:break
        q=np.union1d(q,np.argpartition(slack,180)[:180])
    return (w.tolist(),int(slack.min()))
def main(a):
 assert hashlib.sha256(a.parent.read_bytes()).hexdigest()==PIN
 c=km.Circuit.from_file(str(a.parent));ls=str(c).splitlines()
 rs=rotations(ls);sites={v[1] for v in rs}
 found,n=scan(ls,sites)
 # Confirm endpoint products on a common set of trajectories first.
 trials={}; checks={}
 x=np.unique(np.r_[np.arange(1,1537),np.random.default_rng(443).integers(1,N+1,32768)])
 def refine(cs,seed,x):
    w={};ls0={}
    for i,j,f,p,q in cs:
        ls0.setdefault(i,[]).append(p);ls0.setdefault(j,[]).append(q)
    def cb(i,qq,stack):
        if i not in ls0:return
        for x,y in ls0[i]:
            w[i,(x,y)]=(qq[x]&qq[y]&stack[-1]).tobytes()
    replay(c,ls,N if x is None else len(x),seed,[],set(),xs=x,callback=cb)
    return [v for v in cs if w[v[0],v[3]]==w[v[1],v[4]] and any(w[v[0],v[3]])]
 pre=len(found)
 found=refine(found,17,x)
 print('structural',pre,'sample',len(found),flush=True)
 a.out.mkdir(exist_ok=True,parents=True)
 rec=dict(structural=pre,post_screen=len(found),screen_size=len(x),candidates=[])
 if found:
    for s in (17,31,113):
        found=refine(found,s,None)
    rec['full_pairs']=found
    if not found:
        (a.out/'pairs.json').write_text(json.dumps(rec,indent=2)+'\n');return
    orig,_,_,_=replay(c,ls,N,-1,[],set());goal,tol=target(N);base=(orig-goal).view(np.int64)
    # Evaluate all pairs. Fine phases may be refitted together, not one at a time.
    for i,j,aff,p,q in found:
        L=ls.copy();L[i]=L[j]='REGISTER r0' # Independent interpreter ignores register directives.
        assert not any('b2146' in s for s in ls)
        fixed,_,on,z=replay(c,L,N,-1,sites,set())
        weights=[round(f*(U//2)) for f,_,_ in rs]
        for w,(_,k,_) in zip(weights,rs):fixed+=on[k].astype(np.uint64)*np.uint64(int(w)%U)
        residual=(fixed-goal).view(np.int64)
        g0=int((tol-np.abs(residual)).min())
        if not aff:delta=[0]*len(rs);g=g0
        else: delta,g=fit(np.stack([on[k] for _,k,_ in rs],axis=1),residual,tol,base)
        info=dict(gates=[i,j],affected=aff,pre_refit_margin=g0,margin=g,delta=delta,state=z)
        rec['candidates'].append(info);print(info,flush=True)
 (a.out/'pairs.json').write_text(json.dumps(rec,indent=2)+'\n')
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True);a=p.parse_args();main(a)
