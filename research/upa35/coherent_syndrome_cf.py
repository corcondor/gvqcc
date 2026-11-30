"""Actual 840-qubit syndrome input -> reversible continued-fraction coordinates.

No host chart, host branch on syndrome, measurement, or extra syndrome copy.
This reaches an intermediate polynomial coordinate chart, NOT canonical PA.
Whole forward and inverse KMB files are assembled from the simulated pieces.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[name]='1'
from pathlib import Path
import array,gc,hashlib,json,struct,sys,time
import numpy as np
import kickmix as km
from field_inverse import compute_inverse,bilinear,quadratic

MAGIC=bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')
OP={'X':17,'CX':33,'CCX':49,'CSWAP':50}
Q=888;FLAG=840;GUARD=841;INV=852;TEMP=876

def nonzero(source):
    gates=[('X',source+i) for i in range(12)]
    chain=[]
    for i in range(10):chain.append(('CCX',source if i==0 else 864+i-1,source+i+1,864+i))
    gates+=chain+[('CCX',873,source+11,FLAG)]+list(reversed(chain))
    gates+=[('X',source+i) for i in reversed(range(12))]+[('X',FLAG)]
    return gates

def controlled_update(gates,target):
    result=[]
    for g in gates:
        if g[0]=='CCX':
            _,a,b,t=g
            result += [('CCX',FLAG,a,GUARD),('CCX',GUARD,b,t),('CCX',FLAG,a,GUARD)]
        elif g[0]=='CX' and target<=g[2]<target+12 and not target<=g[1]<target+12:
            result.append(('CCX',FLAG,g[1],g[2]))
        else:result.append(g)
    return result

def stage(gf,terms,start):
    source=12*start;length=70-start
    inv=compute_inverse(gf,source,840,INV,864,TEMP,terms)
    nz=nonzero(source);gates=inv+nz
    def product(a,b,t,kl=0,kr=0):
        return controlled_update(bilinear(gf,a,b,t,kl,kr,terms),t)
    def scale(word,factor,undo_factor):
        return product(word,factor,TEMP)+[('CSWAP',FLAG,word+i,TEMP+i) for i in range(12)]+product(word,undo_factor,TEMP)
    # f0 is retained. Remaining words are normalized to a unit series.
    for j in range(1,length):gates+=scale(source+12*j,INV,source)
    # (1+h)^128=1 mod T^70. 3*5*17=255 == -1 mod 128.
    for k in (1,2,4):
        step=1<<k
        for n in reversed(range(1,length)):
            target=source+12*n
            for j in range(1,n//step+1):
                i=n-step*j;a=source+12*i;b=source+12*j
                if i==0:
                    for bit in range(12):
                        column=gf.pow(1<<bit,1<<k)
                        for output_bit in range(12):
                            if column>>output_bit&1:gates.append(('CCX',FLAG,b+bit,target+output_bit))
                elif i==j:gates+=controlled_update(quadratic(gf,a,target,k),target)
                else:gates+=product(a,b,target,0,k)
    for j in range(1,length):gates+=scale(source+12*j,source,INV)
    gates+=list(reversed(nz))+list(reversed(inv))
    return gates

def columns(gates):
    opcodes=bytearray();a={i:array.array('I') for i in range(2,10)}
    for kind,*ids in gates:
        code=OP[kind];opcodes.append(code)
        base={1:7,2:5,3:2}[len(ids)]
        for k,value in enumerate(ids):a[base+k].append(value)
    return {1:opcodes,**{i:v.tobytes() for i,v in a.items()}}

def register(name,start,n):
    b=name.encode();return struct.pack('<II',len(b),n)+b+struct.pack('<'+'I'*n,*[0x80000000|i for i in range(start,start+n)])

def metadata(lengths):
    counts=[lengths[1],lengths[2]//4,lengths[5]//4,lengths[7]//4,0,0,0,0,0]
    header=MAGIC+struct.pack('<4I9Q',2,Q,0,2,*counts)
    for name,start,n in [('DATA',0,840),('WORK',840,48)]:
        raw=register(name,start,n);header+=struct.pack('<QQ',0,len(raw))+raw
    return header

def write_part(path,cols):
    with path.open('wb') as f:
        f.write(metadata({i:len(v) for i,v in cols.items()}))
        for i in range(1,10):f.write(struct.pack('<QQ',i,len(cols[i])));f.write(cols[i])
        f.write(struct.pack('<QQQQQ',10,0,11,8,0))

class Whole:
    def __init__(self,folder,label):
        self.folder=folder;self.label=label;self.lengths={i:0 for i in range(1,10)}
        self.files={i:(folder/(label+f'.col{i}')).open('wb') for i in range(1,10)}
    def append(self,cols):
        for i,v in cols.items():self.files[i].write(v);self.lengths[i]+=len(v)
    def finish(self):
        import shutil
        for f in self.files.values():f.close()
        path=self.folder/(self.label+'.kmb')
        with path.open('wb') as f:
            f.write(metadata(self.lengths))
            for i in range(1,10):
                f.write(struct.pack('<QQ',i,self.lengths[i]))
                p=self.folder/(self.label+f'.col{i}')
                with p.open('rb') as col:shutil.copyfileobj(col,f,1<<20)
                p.unlink()
            f.write(struct.pack('<QQQQQ',10,0,11,8,0))
        return path

def read_columns(path):
    cols={}
    with path.open('rb') as f:
        f.seek(104)
        while True:
            head=f.read(16)
            if not head:break
            tag,n=struct.unpack('<QQ',head)
            if 1<=tag<=9:cols[tag]=f.read(n)
            else:f.seek(n,1)
    return cols

def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def main():
    root=Path(__file__).resolve().parent;out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
    raw=(out/'syndrome_cf.bin').read_bytes();shots=struct.unpack_from('<I',raw)[0]
    values=np.frombuffer(raw,dtype='<u4',offset=4).reshape(shots,140)
    def bits(a):return ((a.T[:,None,:]>>np.arange(12)[None,:,None])&1).reshape(840,shots).astype(bool)
    syndrome=bits(values[:,:70]);expected=bits(values[:,70:])
    gf=km.GF2Field(12);terms=json.loads((root/'rank42.json').read_text())['terms']
    refs=km.array([km.q(i) for i in range(888)]);data=km.array([km.q(i) for i in range(840)])
    sim=km.Simulator(batch_size=shots,seed=2026113041,counting_operations=True,debug_print=False)
    whole=Whole(out,'syndrome_to_cf888');paid=0;ops=0;started=time.monotonic();stages=[]
    for k in range(70):
        gates=stage(gf,terms,k);cols=columns(gates)
        forward=out/f'cf_forward_{k:02}.kmb';backward=out/f'cf_inverse_{k:02}.kmb'
        write_part(forward,cols);whole.append(cols)
        current_paid=sum(code in (49,50) for code in cols[1]);paid+=current_paid;ops+=len(gates)
        inversecols=columns(reversed(gates));write_part(backward,inversecols)
        del gates,cols,inversecols;gc.collect()
        c=km.Circuit.from_file(forward,format='kmb');assert c.num_qubits==888
        assert int(c.operation_statistics().num_toffoli_like)==current_paid
        if k==0:sim.use_same_registers_as(c);sim.write_across_shots(data,syndrome)
        sim.do(c);del c;gc.collect()
        # Observe only for verification; no observation changes any emitted gate.
        assert not sim.read_across_shots(km.array([km.q(i) for i in range(840,888)])).any()
        stages.append(dict(start=k,static_paid=current_paid,raw_sha256=digest(forward)))
        if k%5==0:print(json.dumps(dict(stage=k,paid=paid,operations=ops,seconds=time.monotonic()-started)),flush=True)
    full=whole.finish();actual=sim.read_across_shots(refs)
    assert np.array_equal(actual[:840],expected) and not actual[840:].any()
    assert not sim.read_phase_flipped_across_shots().any()
    assert all(int(sim.operation_statistics(i).num_toffoli_like)==paid for i in range(shots))
    inverse=Whole(out,'cf_to_syndrome888')
    for k in reversed(range(70)):
        path=out/f'cf_inverse_{k:02}.kmb';inverse.append(read_columns(path))
        c=km.Circuit.from_file(path,format='kmb');sim.do(c);del c;gc.collect()
    back=inverse.finish();actual=sim.read_across_shots(refs)
    assert np.array_equal(actual[:840],syndrome) and not actual[840:].any()
    assert not sim.read_phase_flipped_across_shots().any()
    receipt=dict(scope='coherent original 70-word syndrome -> continued-fraction chart and inverse; NOT canonical P,A or full DQI',
        classical_PA_preparation=False,quantum_input_is_syndrome=True,quantum_width=888,
        workspace_qubits=48,extra_syndrome_copies=0,hmr=0,shots=shots,
        static_paid=paid,executed_paid=paid,operations=ops,phase_errors=0,
        value_errors=0,work_errors=0,inverse_restoration_errors=0,
        raw_forward_sha256=digest(full),raw_inverse_sha256=digest(back),stages=stages,
        fixture_sha256=digest(out/'syndrome_cf.bin'),seconds=time.monotonic()-started,
        PA_quantum_conversion_complete=False,full_DQI_complete=False,
        paid_target_met=False)
    (out/'coherent_syndrome_cf.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt),flush=True)

if __name__=='__main__':main()
