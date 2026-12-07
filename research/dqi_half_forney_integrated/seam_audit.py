"""Research only: coordinate bridge between #672 and #671.
Derived from pinned #655/#672 and #671 emitters, retain Syed Asad Ali and upstream Apache-2.0 attribution.
No raw-S splice, adaptive quantum selector, adoption or submission.
"""
import argparse,json
from pathlib import Path
import solve,deferred
import packed_return as pr
import packed_quotient as pq

def joint_return(t,A,B,C,D,c):
    # #672 returns natural coefficient residues G,H; #671 consumes series-dual coordinates.
    g,h=C[::-1],D[::-1]
    a,b=A[::-1],B[::-1]  # b contains b1,...; monic b0 is implicit.
    t.divide(g,b,True)
    t.divide(h,b,True)
    for j,w in enumerate(g):
        t.madd(A[j+1],w,c)
    def cross(g,h,m):
        n=len(g);gl,hl=g[:m][::-1],h[:m][::-1];gu,hu=g[m:],h[m:]
        powers,rows=pr.interpolation(n-1)
        p=[1]
        for x in range(n-1):p=pr.pmul(p,[x,1])
        av,bv=a[:n-1],b[:n-1]
        for x,(pw,ell) in enumerate(zip(powers,rows)):
            l,u=pw[:m],pw[:n-m]
            t.rankterm(bv,ell,gl,l,gu+hu,u+u)
            t.rankterm(av,ell,hl,l,gu+hu,[pr.mul(z,x) for z in u]+u)
            t.rankterm(bv+av,ell+ell,gl+hl,l+l,hu,u)
        t.rankterm(a[:n],p,[h[0]],[1],[g[-1]],[1])
    def rec(g,h):
        n=len(g)
        if n==1:
            t.madd(A[-1],h[0],g[0]);return
        m=n//2
        rec(g[m:],h[m:]);cross(g,h,m);rec(g[:m],h[:m])
    rec(g,h)

def construct(profile,mode):
    if mode!='joint':
        if mode=='deferred':solve.Fusion=deferred.Deferred
        return solve.construct(profile)
    m=17;A,B,C,D,c,work=pq.layout(m);words=A+B+C+D+[c]
    t=deferred.Deferred(work,True)
    for w in words:t.frob(w,-1)
    perm=list(range(0,35,2))+list(range(1,35,2))+list(range(35,69,2))+list(range(36,70,2))+[69]
    solve.permutation(t,words,perm)
    for i in range(m):t.madd(B[i],c,C[i])
    s=len(t.ops)
    for i in range(m):t.madd(B[i],A[-1],A[i])
    e=len(t.ops)
    t.solve(B,A[:-1],[C,D],profile)
    t.ops.extend(reversed(t.ops[s:e]))
    before=sum(g[0]==1 for g in t.ops)
    joint_return(t,A,B,C,D,c)
    after=sum(g[0]==1 for g in t.ops)
    assert after-before==13440,(before,after)
    out=[i//2 if i%2==0 else 18+i//2 for i in range(35)]
    out += [69 if i==0 else 52+i//2-1 if i%2==0 else 35+i//2 for i in range(35)]
    solve.permutation(t,words,out)
    for w in words:t.frob(w,1)
    return t,work

def main():
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['joint','deferred','normal']);p.add_argument('profile');args=p.parse_args()
    profile=list(map(int,args.profile.split(',')))
    pr.check_rank42()
    t,work=construct(profile,args.mode)
    for name,ops in [('forward',iter(t.ops)),('reverse',solve.reverse_ops(t.ops))]:
        c=solve.emit(ops,work);r=solve.serialize(c,'audit_'+name+'.kmb')
        r.update(mode=args.mode,profile=profile,scales=t.scales,reciprocals=t.reciprocals,direction=name)
        if args.mode=='joint' and len(profile)==17:assert r['paid']==124026,r
        print(json.dumps(r),flush=True)
        del c
    src=Path('integrated.cpp').read_text()
    old='for(int i=16;i>=0;i--)prof.push_back(i);'
    assert src.count(old)==1
    src=src.replace(old,'assert(argc>=6); {stringstream ss(argv[5]); string token; while(getline(ss,token,char(44)))prof.push_back(stoi(token));}')
    lo=src.index('int w=lane<36?');hi=src.index('// Obtain independent V',lo)
    original=src[lo:hi]
    alt=r'''set<int> roots;vector<int>P,N(35);map<int,int> err;
if(prof.size()==17){
REPLACEMENT
}else{
  if(prof==vector<int>{0}){P.resize(36);P[0]=P[35]=1;}
  else{
    vector<int> ds{17};ds.insert(ds.end(),prof.begin(),prof.end());
    vector<int> Y{1+int(rng(s)%M)},X;
    for(int i=int(ds.size())-2;i>=0;i--){
      int gap=ds[i]-ds[i+1];vector<int> q(gap+1);
      for(int j=0;j<gap;j++)q[j]=rng(s)%F;q.back()=1+rng(s)%M;
      auto z=polymul(q,Y);for(int j=0;j<(int)X.size();j++)z[j]^=X[j];X=Y;Y=z;
    }
    assert(Y.size()==18);int z=inv(Y.back());for(int &v:Y)v=mul(v,z);
    P.assign(36,0);for(int j=0;j<(int)X.size();j++)P[2*j]=mul(X[j],X[j]);
    for(int j=0;j<(int)Y.size();j++)P[2*j+1]=mul(Y[j],Y[j]);
  }
  assert(profile(P)==prof);attempts++;
  for(int &v:N)v=rng(s)%F;
  vector<int>D(35);for(int j=1;j<36;j+=2)D[j-1]=P[j];
  for(int j=0;j<M;j++)if(!eval(P,ex[j])){int x=ex[j];err[x]=mul(eval(N,x),inv(eval(D,x)));}
}
'''
    # Keep inherited full-profile inputs exactly; outer scope owns vectors.
    original=original.replace('set<int> roots;vector<int>P;','').replace('vector<int>N(35),V(35);map<int,int> err;','')
    src=src[:lo]+alt.replace('REPLACEMENT',original)+src[hi:]
    if args.mode!='normal':
        oldcheck='for(int i=840;i<Q;i++)assert(!w.q[i]);';assert src.count(oldcheck)==1
        src=src.replace(oldcheck,'for(int i=840;i<Q;i++)if(i<876||i>=888)assert(!w.q[i]);')
    Path('audit_integrated.cpp').write_text(src)
    nat=Path('native.py').read_text()
    nat=nat.replace("    print('Native KickMix", "    print('Native executed paid total',int(s.operation_statistics().num_toffoli_like),flush=True)\n    print('Native KickMix")
    Path('audit_native.py').write_text(nat)
if __name__=='__main__':main()
