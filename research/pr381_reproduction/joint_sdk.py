import struct,json,time,hashlib,os,sys
from pathlib import Path
import numpy as np,kickmix as km
from importlib.metadata import version
assert version('kickmix')=='1.0.0'
def panel(path):
 with open(path,'rb') as f:
  assert struct.unpack('<I',f.read(4))==(1,)
  kind,n,seed=struct.unpack('<IIQ',f.read(16));a=np.unpackbits(np.frombuffer(f.read(64*(840+49140+1)),np.uint8).reshape(-1,64),axis=1,bitorder='little')[:,:n].astype(bool)
 return a[:840],a[840:840+49140],a[-1]
Z=panel('pr372/toe/panels/zero_panel.bin');R=panel('pr372/toe/panels/panel0.bin');C=panel('pr372/toe/panels/batch165_panel.bin')
I=[381,0,1,2,3,4,5,6]; X=np.column_stack([Z[0][:,:16],R[0][:,:8],C[0][:,I]]);Y=np.column_stack([Z[1][:,:16],R[1][:,:8],C[1][:,I]]);P=np.concatenate([Z[2][:16],R[2][:8],C[2][I]]);n=len(P)

def run(p,index):
 t0=time.monotonic(); rec={};lines=[list(map(int,l.split())) for l in Path(index).read_text().splitlines()]
 with open(p,'rb') as f:
  head=f.read(104);_,Q,B,nreg=struct.unpack_from('<4I',head,16);assert Q==900
  regs=[];pk={}
  while x:=f.read(16):
   k,l=struct.unpack('<QQ',x);a=f.tell()
   if k==0:regs.append(f.read(l))
   else:pk[k]=(a,l);f.seek(l,1)
  assert len(regs)==nreg and lines[-1][1]==struct.unpack_from('<Q',head,32)[0]
  sim=None; tmp='chunk.tmp.kmb'
  for j,line in enumerate(lines):
   start,end,sg,eg=line[:4]; coords=dict(zip(range(2,10),zip(line[4::2],line[5::2])));counts=[0]*9;counts[0]=end-start+int(sg>=0)+int(eg>=0)+4
   for i,k in enumerate([2,5,7,8,9],1):a,b=coords[k];counts[i]=b-a
   counts[3]+=2;counts[4]+=2;counts[5]+=int(sg>=0)
   with open(tmp,'wb') as o:
    o.write(head[:32]+struct.pack('<9Q',*counts))
    def packet(k,data):o.write(struct.pack('<QQ',k,len(data)));o.write(data)
    for r in regs:packet(0,r)
    f.seek(pk[1][0]+start);d=f.read(end-start);packet(1,(b'\x81' if sg>=0 else b'')+d+(b'\x01' if eg>=0 else b'')+bytes([17,17,66,66]))
    for k in range(2,10):
     a,b=coords[k];f.seek(pk[k][0]+4*a);d=f.read(4*(b-a))
     if k==9 and sg>=0:d=struct.pack('<I',sg)+d
     if k==7:d+=struct.pack('<II',Q-1,Q-1)
     if k==8:d+=struct.pack('<II',B-1,B-1)
     packet(k,d)
    for k in [10,11]:f.seek(pk[k][0]);packet(k,f.read(pk[k][1]))
   c=km.Circuit.from_file(tmp);assert c.num_qubits==Q
   if sim is None:
    reg=c.register_data;q=km.array([v for i in range(70) for v in reg[f'S{i}']]);maskreg=km.array([v for i in range(4095) for v in reg[f'E{i}']]);qs=set(q);anc=km.array([km.q(i) for i in range(Q) if km.q(i) not in qs]);sim=km.Simulator(batch_size=n,seed=20261129,debug_print=False,counting_operations=True);sim.use_same_registers_as(c);sim.write_across_shots(q,X);sim.write_across_shots(maskreg,Y)
   sim.do(c);del c
   if j%8==0 or j+1==len(lines):print(p,j+1,len(lines),round(time.monotonic()-t0,1),flush=True)
  os.remove(tmp)
  E=np.array([(sim.read_across_shots(q)!=X).any(0),sim.read_phase_flipped_across_shots()^P,sim.read_across_shots(anc).any(0),(sim.read_across_shots(maskreg)!=Y).any(0)])
  for k,sl in [('zero',slice(0,16)),('ordinary',slice(16,24)),('batch165',slice(24,32))]:
   e=E[:,sl];rec[k]={'shots':e.shape[1],'errors':e.sum(axis=1).tolist(),'union':int(e.any(0).sum())}
  rec.update(paid=int(sim.operation_statistics().num_toffoli_like),counterexample_lane381=E[:,24].astype(int).tolist(),elapsed=time.monotonic()-t0)
  print(rec,flush=True);return rec
out={'candidate':run('joint8_sparse32.kmb','joint_segments.txt')}
Path('receipts/joint_sdk.json').write_text(json.dumps(out,indent=2))
