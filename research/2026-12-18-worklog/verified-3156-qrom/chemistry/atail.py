from agrow import *
import disjoint, overlap
from markers import apply_markers
def mk(filename):
 q,t=json.loads(Path(filename).read_text())
 k=int(filename.split('_')[0][4:])
 pg,s,f,V,z,m,_=build(k,q,replay=t)
 c0=m.bit_count()
 S=bs([rx(v,s.c) for v in pg.ix])
 print('bank',k,'size',c0,'rank c',len(S),flush=True)
 local=Path('local');local.mkdir(exist_ok=True)
 (local/f'k{k}_{c0}.json').write_text(json.dumps(dict(z=z,summary={'covered_basis_mask':m})))
 disjoint.write(k,c0,s);W,Y=s.system(z)
 return pg,s,V,z,m,W,Y,S
def run(filename,seed=4310):
 pg,s,V,z,m,W,Y,S=mk(filename)
 k=pg.k
 for it in range(seed,seed+30):
  p=subprocess.run(['./twelve',str(it),'60000'],stdin=open(f'l{k}.in'),capture_output=True)
  print(it,p.stderr,flush=True)
  groups=[]
  for line in p.stdout.splitlines():
   w=sum(1<<int(i)for i in line.split())
   assert w.bit_count()==12 and not w&m
   ctrl,rk=bucket(W,Y,s.r,w); assert ctrl is not None
   groups.append((w,ctrl))
  if len(groups)<2:continue
  if red(S,C^m^groups[0][0]^groups[1][0])[0]:continue
  overlap.prepare(s,z,groups,m)
  p=subprocess.run(['./overlap',str(it),'50000'],stdin=open(f'o{k}.in'),capture_output=True)
  print(it,p.stderr,flush=True)
  if not p.stdout:continue
  Path(f'o{k}.out').write_bytes(p.stdout)
  markers=overlap.recover3(s,z,groups,m)
  print('try',it,[a.bit_count()for a,b in markers],[red(S,w)[0] for w,v in markers])
  if any(red(S,w)[0]for w,v in markers):continue
  break
 else:raise ValueError('No markers')
 print('markers',it,markers)
 pg=apply_markers(pg,s,V,markers)
 outpath=Path(f"new{k}")/'dfthcsos'
 outpath.mkdir(parents=True,exist_ok=True)
 shutil.copytree('dfthcsos',outpath,dirs_exist_ok=True)
 paid=produce(pg,outpath);check(outpath)
 cert={'source':filename,'k':k,'seed':it,'c':s.c,'rank_c':len(S),'markers':markers,'anchor_mask':m,'z':z,'paid':paid}
 Path(f'new{k}/certificate{k}.json').write_text(json.dumps(cert,indent=2))
if __name__=='__main__':run(*sys.argv[1:])
