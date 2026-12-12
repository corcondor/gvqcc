from sym import State,N
import numpy as np,kickmix,json
s=str(kickmix.Circuit.from_file('compact36.kmb')).splitlines()[23:]
t=State(); regs=[35,16,34,21,18,1,27,7,9]; cuts=[8735,8804,8874,8968,9101,9234,9345,10894,11034,11174,11351]
report={}
def truth(col):
 if any(any(m for m in q) for q in col):return None
 raw=[f.get(frozenset(),0).to_bytes((N+7)//8,'little') for f in col]
 v=np.zeros(N,dtype=np.uint16)
 for j,x in enumerate(raw):v|=np.unpackbits(np.frombuffer(x,dtype=np.uint8),count=N,bitorder='little').astype(np.uint16)<<j
 return np.unique(v)
for i in cuts:
 t.apply(s[t.clock:i])
 cols=[v.get(frozenset(),0) for v in t.q]
 if i==cuts[0]:baseline=cols;initial=t.q[9]
 changed=[(j,(cols[j]^baseline[j]).bit_count()) for j in regs if cols[j]!=baseline[j]]
 vv=truth([t.q[j] for j in regs])
 row={'clean':[j for j,z in enumerate(t.q) if not z], 'data_witness_coin_dependent':[j for j in regs if any(t.q[j]) and any(k for k in t.q[j])], 'diff':changed}
 if vv is not None:
  row.update(words_total=len(vv),words_projected=len(np.unique(vv%256)))
  # Compare to the *original* q9, even after the register has changed.
  tmp=t.q.copy();tmp[9]=initial
  vv0=truth([tmp[j] for j in regs])
  row['old_q9_is_function']=len(vv0)==len(np.unique(vv0%256))
 print(i,row,flush=True)
 report[i]=row
 if i==cuts[0]:initial=t.q[9]
json.dump(report,open('focus_replay.json','w'),indent=2)

