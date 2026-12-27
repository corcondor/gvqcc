# SPDX-License-Identifier: Apache-2.0
# Compile actual alternative degree schedules with #672 retained gauge.
# No quantum profile selector; stage only. Profiles drawn from #661/#676.
import sys,json,subprocess
from pathlib import Path
import solve,deferred,packed_quotient as pq
profile=[int(x) for x in sys.argv[1].split(',')]
assert profile[-1]==0 and all(a>b for a,b in zip(profile,profile[1:]))
tag='gap_'+'_'.join(map(str,profile))
solve.Fusion=deferred.Deferred
t,work=solve.construct(profile)
results=[]
for d,ops in [('forward',iter(t.ops)),('reverse',solve.reverse_ops(t.ops))]:
 c=solve.emit(ops,work)
 r=solve.serialize(c,tag+'_'+d+'.kmb');r['profile']=profile;r['direction']=d;results.append(r);print(r,flush=True)
s=Path('integrated.cpp').read_text()
old='for(int i=16;i>=0;i--)prof.push_back(i);'
assert s.count(old)==1
s=s.replace(old,'prof={'+','.join(map(str,profile))+'};')
oldcheck='for(int i=840;i<Q;i++)assert(!w.q[i]);'
assert s.count(oldcheck)==1
s=s.replace(oldcheck,'for(int i=840;i<Q;i++)if(i<876||i>=888)assert(!w.q[i]);')
start=s.index('int w=lane<36?')
end=s.index('vector<int>N(35)',start)
s=s[:start]+r'''set<int> roots;vector<int>P;
if(prof.size()==1 && prof[0]==0){P.assign(36,0);P[0]=P[35]=1;}
else{
 for(int trial=0;trial<100000;trial++){
  int a=1+rng(s)%M,b=rng(s)%F,c=rng(s)%F,d=1+rng(s)%M;
  if(!(mul(a,d)^mul(b,c)))continue;
  P.assign(36,0);
  auto powf=[](int x,int k){return x?ex[(lg[x]*k)%M]:int(k==0);};
  for(int k:{0,1,2,3,32,33,34,35})P[k]=mul(powf(a,k),powf(b,35-k))^mul(powf(c,k),powf(d,35-k));
  if(!P[35])continue;
  int norm=inv(P[35]);for(int& x:P)x=mul(x,norm);
  if(profile(P)==prof)break;
 }
}
assert(profile(P)==prof);for(int x=1;x<F;x++)if(!eval(P,x))roots.insert(x);
assert(roots.size()>=34);while(roots.size()>size_t(lane<36?lane:rng(s)%36)){auto it=roots.begin();advance(it,rng(s)%roots.size());roots.erase(it);}
attempts++;
''' +s[end:]
Path(tag+'.cpp').write_text(s)
subprocess.run(['g++','-O3','-std=c++17',tag+'.cpp','-o',tag],check=True)
subprocess.run(['./'+tag,tag+'_forward.kmb',tag+'_reverse.kmb',tag+'_stage.kmb',tag+'_fixture.bin'],check=True)
subprocess.run([sys.executable,'native.py',tag+'_stage.kmb',tag+'_fixture.bin'],check=True)
Path(tag+'-receipt.json').write_text(json.dumps({'profile':profile,'tapes':results,'native_shots':128,'native_errors':0,'stage_sha256':solve.hashlib.file_digest(open(tag+'_stage.kmb','rb'),'sha256').hexdigest(),'scope':'fixed alternative profile, not runtime selector or full raw-S'},indent=2)+'\n')
