from pathlib import Path
import sys,json,hashlib,importlib.metadata
import numpy as np,kickmix as km
assert importlib.metadata.version('kickmix')=='1.0.0'
N=512;batch=128;rng=np.random.default_rng(202612071637)
# Independent GF(2^12) arithmetic, polynomial basis x^12+x^6+x^4+x+1.
exp=np.zeros(4095,dtype=np.int64);log=np.zeros(4096,dtype=np.int64);x=1
for i in range(4095):
 exp[i]=x;log[x]=i;x<<=1
 if x&4096:x^=0x1053
assert x==1 and len(set(exp))==4095
m=rng.integers(0,4096,(N,4095),dtype=np.int64);sy=np.zeros((N,70),dtype=np.int64);phase=np.zeros(N,dtype=bool)
weights=[35]*384+[i%36 for i in range(128)]
for i,w in enumerate(weights):
 if not w:continue
 pos=rng.choice(4095,w,replace=False);val=rng.integers(1,4096,w,dtype=np.int64)
 sy[i]=np.bitwise_xor.reduce(exp[(log[val][None,:]+np.arange(1,71)[:,None]*pos[None,:])%4095],axis=1)
 phase[i]=sum(int(v).bit_count() for v in val&m[i,pos])%2
bits=lambda a: ((a[:,:,None]>>np.arange(12))&1).astype(bool).reshape(N,-1).T.copy()
si,mi=bits(sy),bits(m)
ids=np.fromfile('qid.bin',dtype='<u4')&0x7fffffff;mids=np.fromfile('bid.bin',dtype='<u4');iset=set(map(int,ids));sq=km.array([km.q(int(x)) for x in ids]);mb=km.array([km.b(int(x)) for x in mids]);anc=km.array([km.q(x) for x in range(900) if x not in iset]);
path=Path(sys.argv[1]);c=km.Circuit.from_file(path,format='kmb');rows=[]
for i in range(0,N,batch):
 s=km.Simulator(batch_size=batch,seed=202612071637+i,counting_operations=True);s.use_same_registers_as(c);s.write_across_shots(sq,si[:,i:i+batch]);s.write_across_shots(mb,mi[:,i:i+batch]);s.do(c);qr=s.read_across_shots(sq);ar=s.read_across_shots(anc);mr=s.read_across_shots(mb);pr=s.read_phase_flipped_across_shots();ve=(qr^si[:,i:i+batch]).any(axis=0);ae=ar.any(axis=0);me=(mr^mi[:,i:i+batch]).any(axis=0);pe=pr^phase[i:i+batch];st=s.operation_statistics();hh=hashlib.sha256(qr.tobytes()+ar.tobytes()+mr.tobytes()+pr.tobytes()).hexdigest()
 # All classical bits, including private HMR destinations, hashed in chunks.
 bh=hashlib.sha256()
 for j in range(0,c.num_bits,8192):bh.update(s.read_across_shots(km.array([km.b(k) for k in range(j,min(j+8192,c.num_bits))])).tobytes())
 r=dict(batch=i//batch,shots=batch,weights='35' if i<384 else '0..35',value_errors=int(ve.sum()),scratch_errors=int(ae.sum()),phase_errors=int(pe.sum()),mask_errors=int(me.sum()),union=int((ve|ae|me|pe).sum()),paid=int(st.num_toffoli_like),ccx=int(st.get('CCX',0)),ccz=int(st.get('CCZ',0)),cswap=int(st.get('CSWAP',0)),hmr=int(st.get('HMR',0)),raw_hash=hh,all_classical_hash=bh.hexdigest());rows.append(r);print(r,flush=True);del s
rec={'sha256':hashlib.file_digest(path.open('rb'),'sha256').hexdigest(),'q':c.num_qubits,'ops':len(c),'shots':N,'scope':'independent synthetic legal error patterns, not official sampler','rows':rows,'mean_paid':sum(r['paid'] for r in rows)/N};path.with_suffix('.fresh.json').write_text(json.dumps(rec,indent=2))
