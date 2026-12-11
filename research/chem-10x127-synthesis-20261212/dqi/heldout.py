"""Held-out probes. The host converts the raw syndromes; only P,N_raw KMB runs in KickMix."""
from native import *
from dqi import verify_submission_dqi as v
def test():
 path=D/(sys.argv[1] if len(sys.argv)>1 else 'pn_raw_phase.kmb')
 c=km.Circuit.from_file(str(path),format='kmb')
 nodes=list(range(70));fac=ghosts()
 spec=v.ProblemSpecDQI.benchmark_instance();table=v.FieldTables(km.GF2Field(spec.degree))
 assert table.antilog.tolist()==gf.EXP[:4095]
 rng=np.random.default_rng(20261212)
 data=[]
 for batch in range(8):
  s,m,ph=v.sample_shots(spec,table,rng,256)
  inp=[convert(vv.tolist(),fac,nodes) for vv in s]
  qin=np.zeros((c.num_qubits,len(ph)),bool);qin[:840]=pack([x[0] for x in inp])
  info=dict(batch=batch,weight35=sum(v[1]==35 for v in inp),regular=sum(not v[2] for v in inp),overlap=sum(v[3] for v in inp))
  mask=pack(m)
  for seed in (37,217):
   row=native(c,qin,mask,ph,seed)
   row.update(info)
   row['fail_detail']=[{'weight':inp[x][1],'rank_swaps':inp[x][2],'overlap':inp[x][3]} for x in row['failed']]
   data.append(row);print(row,flush=True)
  (D/('heldout_'+sys.argv[1].split('_')[-1].split('.')[0]+'.json' if len(sys.argv)>1 else 'heldout.json')).write_text(json.dumps(data,indent=1))
if __name__=='__main__':test()
