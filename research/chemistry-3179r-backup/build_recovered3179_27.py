from compiler3180 import *
from model import *
def tagproof(k,path):
 t=NativeKMB.parse(Path(path).read_bytes())
 q=[0]*128
 for i in range(5):
  for u in range(7):q[11+7*i+u]=1<<(6*i+min(u,5))
 initial=q[:];count=Counter()
 for o in t.ops:
  op=o.raw&127;w=o.wires;count[op]+=1
  if op==33:
   x,y=w;q[y]^=q[x]
  elif op==49:assert not(q[w[0]]or q[w[1]])
  elif op in (16,32,80):assert not any(q[j]for j in w)
  else:assert op in (0,17)
 assert q==initial
 assert all(getwords(k-1)[i*7+5]^getwords(k-1)[i*7+6]==getwords(k)[i*7+5]^getwords(k)[i*7+6] for i in range(5))
 assert rank(q)==30
 return {'bank':k,'rank_preserved':rank(q),'fixed_tag_word_inputs':N*(1<<30),'ccx':count[49],'hmr':count[80]}

import shutil,zipfile,traceback
def make_trial(k,seed=556):
 aligned=json.loads(Path('align%d.json'%k).read_text());pr=forced_pair(k);a=pr[0]
 mat=materialize(k,pr,aligned)
 plan,order,w=schedule(k,a,mat,realfile='run%d.out'%k,seed=seed)
 C,ms,hs,zz,cr,early=plan
 order,dist=actualorder(C,ms,early,seed=seed,epochs=25)
 anchors,prefix,ct=taganchors(a,C,ms,order,early,[],seed=seed,rounds=12,depth=4)
 print('temporal',dist,prefix,ct,flush=True)
 assert anchors is not None
 er=Emit(a,plan,order,anchors,k)
 blob,meta=er.run()
 meta.update(anchors=[hex(x)for x in anchors],projection_dependencies=dist,forcing_cuts=prefix,bank=k,order=order,prefix_pairs=29,order_seed=seed,last_new=max(i for i,j in enumerate(order)if er.later[j]),relations={j:hex(v)for j,v in a[18].items()})
 print('compiled',meta['toffoli'],meta['sha256'],meta['closure'],meta['instructions'],meta['max_joint_rank_including_constant'],flush=True)
 return blob,meta
from compiler236R27 import Emit as EmitBankZero
from pair236R27 import basis146,opt146,bank0
def make_bank0():
 a=bank0();vals=Path('p236R.setup').read_text().split()
 keep,seed,as0=map(int,vals);pr=basis146(a,kept=keep)
 plan,order,anchors,prefix,dist,extra,aseed=opt146(a,pr,seed=seed,aseeds=[as0],realfile='run236R.out')
 compiler=EmitBankZero(a,plan,order,anchors)
 blob,meta=compiler.run()
 meta.update(bank=0,order=order,order_seed=seed,anchor_seed=aseed,anchors=[hex(x)for x in anchors],forcing_cuts=prefix,projection_dependencies=dist,projection_extras=[(hex(x),hex(y))for x,y in extra],relations={j:hex(v)for j,v in a[18].items()})
 print('Bank0 recovered-score variant',meta['sha256'],meta['toffoli'],meta['qubits'],flush=True)
 return blob,meta
def family(meta,blobs):
 p=Path('recovered3179');p.mkdir(exist_ok=False)
 for k in range(15):
  name='angle_k_%d.kmb'%k
  if k in blobs:(p/name).write_bytes(blobs[k])
  else:shutil.copyfile(Path('parent')/name,p/name)
 shutil.copyfile('parent/submission.npz',p/'submission.npz')
 Path('build_receipt_recovered3179.json').write_text(json.dumps(meta,indent=2)+'\n')
 return p
def check(p):
 import kickmix as km
 from dfthcsos.scoreinfra.circuits import register_layout,submission_sha256,recover_words_from_circuits,initial_seed
 from chemistry_exact import execute
 import arch
 stats=[];nc=[]
 for k in range(15):
  path=p/('angle_k_%d.kmb'%k)
  raw=path.read_bytes();same=raw==(Path('parent')/path.name).read_bytes()
  assert same==(k not in (0,5,7))
  native=km.Circuit.from_file(str(path),format='kmb');nc.append(native)
  count=int(native.operation_statistics().num_toffoli_like)
  t=NativeKMB.parse(raw);assert t.to_bytes()==raw and t.stats()['toffoli']==count
  _,_,rr=arch.read(raw)
  assert not any((o.raw&127)==19 for o in t.ops)
  a=WW[:,5*k-5:5*k]if k else np.zeros_like(WW[:,:5]);b=WW[:,5*k:5*k+5]
  side=[]
  for fr,to in [(a,b),(b,a)]:
   got,f=execute(rr,to,fr)
   assert np.array_equal(got,to)
   assert f['address_ok'] and f['workspace_ok'] and not f['phase_constant_errors'] and not f['phase_coin_errors']
   side.append(f)
  stats.append({'k':k,'same_as_parent':same,**t.stats(),'transitions':side})
 summary={'banks':stats,'addresses':N,'transitions':2*N*15,'all_phase_checks':sum(2*N*x['hmr']for x in stats),'paid':sum(x['toffoli']for x in stats),'angles_width':max(x['qubits']for x in stats),'sha':submission_sha256(nc,p/'submission.npz',Z['tree_edges']),'npz_sha256':hashlib.sha256((p/'submission.npz').read_bytes()).hexdigest()}
 assert summary['paid']==3179 and summary['angles_width']==128
 # Bank0 alone: dirty words are never controls; only reversible CNOT fanout into them.
 # Symbolic word response matrix and reachable truth table separately.
 t=NativeKMB.parse((p/'angle_k_0.kmb').read_bytes())
 q=[0]*128
 for j in range(35):q[11+j]=1<<j
 for o in t.ops:
  c=o.raw&127;w=o.wires
  if c==33:q[w[1]]^=q[w[0]]
  elif c==49:assert not(q[w[0]]or q[w[1]])
  elif c in (16,32,80):assert not any(q[j] for j in w)
  else: assert c in (0,17)
 assert q==[0]*11+[1<<j for j in range(35)]+[0]*82
 summary['original_family_sha256_NOT_recovered']='e39b718d81bb3254bd3ffb1f188bd554cdb24c197e7b42ca35666a17538b85bf'
 assert summary['sha']!=summary['original_family_sha256_NOT_recovered']
 summary['bank0_arbitrary_dirty_word_identity']=True
 summary['tag_invariance']=[tagproof(k,p/('angle_k_%d.kmb'%k))for k in [5,7]]
 independent_seed=0x202612153179
 recovered,layout,paid=recover_words_from_circuits(nc,num_vectors=N,num_angles=75,shots_per_address=64,seed=independent_seed)
 assert np.array_equal(recovered,WW) and paid==6358.0
 summary['native_panel']={'seed':independent_seed,'shots':64*N,'both_passes_paid':paid,'wrong_words':int(np.sum(recovered!=WW))}
 print({k:v for k,v in summary.items()if k!='banks'},flush=True)
 Path('independent_checks_recovered3179.json').write_text(json.dumps(summary,indent=2)+'\n')
 return summary
if __name__=='__main__':
 results={k:(make_bank0()if k==0 else make_trial(k))for k in [0,5,7]}
 p=family({k:m for k,(b,m)in results.items()},{k:b for k,(b,m)in results.items()})
 check(p)
