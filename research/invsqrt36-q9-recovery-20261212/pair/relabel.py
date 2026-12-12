"""Translate the physical wave36 edit to each neighboring pair independently."""
from endpoint import *
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'wave'))
from build_wave import windows,count
import tempfile
def run():
 first=list(cases())[0][-1]
 a,e,chunk=next(windows(s))
 norm=chunk[9340-a:]
 assert s[a:9340]==chunk[:9340-a]
 X=sym.State()
 rows=[];parent=count(str(EARLY))
 for h,start,t,end,w in cases():
  rename={f'q{x}':f'q{y}' for x,y in zip(first,w)}
  rename.update({f'b{x}':f'b{x-7*h}'for x in range(424,438)})
  rename.update({f'b{x}':f'b{x+12*h}'for x in range(2212,2232)})
  def tr(seq):return [' '.join(rename.get(tok,tok)for tok in row.split()) for row in seq]
  assert tr(s[9340:9561])==s[t:end]
  out=tr(norm);new=s[:t]+out+s[end:]
  with tempfile.TemporaryDirectory()as path:
   name=str(Path(path)/'trial.kmb')
   kickmix.Circuit('\n'.join(orig[:23]+new)+'\n').to_file(name,format='kmb')
   K=kickmix.Circuit.from_file(name)
   assert str(K).splitlines()==orig[:23]+new
   child=count(name)
   if h==0:assert Path(name).read_bytes()==(Path(__file__).resolve().parents[1]/'wave'/'wave36.kmb').read_bytes()
  X.apply(s[X.clock:start]);U=X.fork();V=X.fork()
  U.apply(s[start:end],True);V.apply(s[start:t]+out,True)
  assert all(len(y.hmr)==len(set(y.hmr))for y in [U,V])
  d={x for x in U.bits.keys()|V.bits.keys() if U.bits.get(x,{})!=V.bits.get(x,{})}
  live=d.intersection(' '.join(s[end:]).split())
  assert not live and not U.rot and not V.rot and U.q==V.q and U.sign==V.sign and U.stack==V.stack==[sym.ONE]
  assert child['mean_paid']==parent['mean_paid'] and child['mean_rot']==33 and child['qubits']==36
  rows.append(dict(span=[start,end],child_sha256=child['sha256'],paid=child['mean_paid'],depth=K.reaction_depth(),
                   delta_ccz=child['ccz']-parent['ccz'],delta_ccx=child['ccx']-parent['ccx'],data_sign_live='PASS'))
 return dict(parent=SHA,inputs=sym.N,independent_variants=rows)
if __name__=='__main__':print(json.dumps(run(),indent=1))
