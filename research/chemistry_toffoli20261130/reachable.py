"""Exact reachable-state and every-HMR-coin phase proofs for the V112 family.

Each bank is checked on every legal address in both its prescribed directions.
No phase is ignored and no change is made to factorization/angle words.
"""
from pathlib import Path
import hashlib,json,struct,sys

def read(path):
    raw=path.read_bytes();ver,Q,B,R,*counts=struct.unpack_from('<4I9Q',raw,16);assert ver==2
    at=104;packets=[];cols={};regs={}
    while at<len(raw):
        tag,n=struct.unpack_from('<QQ',raw,at);at+=16;data=raw[at:at+n];at+=n;packets.append((tag,data))
        if tag==0:
            ln,nr=struct.unpack_from('<II',data);name=data[8:8+ln].decode();regs[name]=[i&0x7fffffff for i in struct.unpack_from('<'+'I'*nr,data,8+ln)]
        elif tag==1:ops=data
        elif 2<=tag<=9:cols[tag]=iter(struct.unpack('<'+'I'*(n//4),data))
    gates=[]
    for op in ops:
        g=[op,0,0,0,0,0];arity=(op&48)>>4;base=op&127
        for tag,k in ({2:1,3:2,4:3} if arity==3 else {5:1,6:2} if arity==2 else {7:1} if arity==1 else {}).items():g[k]=next(cols[tag])
        if op&64 and base not in (6,7):g[4]=next(cols[8])
        if op&128:g[5]=next(cols[9])
        gates.append(tuple(g))
    return dict(raw=raw,Q=Q,B=B,R=R,counts=counts,packets=packets,regs=regs,gates=gates)

def write(source,gates,path,B=None):
    ops=bytearray();cols={i:[] for i in range(2,10)}
    for op,a,b,t,bit,cond in gates:
        ops.append(op);arity=(op&48)>>4;base=op&127
        for tag,v in ({2:a,3:b,4:t} if arity==3 else {5:a,6:b} if arity==2 else {7:a} if arity==1 else {}).items():cols[tag].append(v)
        if op&64 and base not in (6,7):cols[8].append(bit)
        if op&128:cols[9].append(cond)
    counts=[len(ops),len(cols[2]),len(cols[5]),len(cols[7]),len(cols[8]),len(cols[9]),*source['counts'][6:]]
    raw=bytearray(source['raw'][:16])+struct.pack('<4I9Q',2,source['Q'],source['B'] if B is None else B,source['R'],*counts)
    for tag,data in source['packets']:
        if tag==1:data=bytes(ops)
        elif tag in cols:data=struct.pack('<'+'I'*len(cols[tag]),*cols[tag])
        raw+=struct.pack('<QQ',tag,len(data))+data
    path.write_bytes(raw)

def bits(mask):
    while mask:
        z=mask&-mask;yield z.bit_length()-1;mask^=z

def witness(value,features):
    """Complete bit-vector Gaussian elimination, retaining a gate certificate."""
    rows={}
    for index,vec in enumerate(features):
        cert=1<<index
        while vec:
            p=vec.bit_length()-1
            if p in rows:vec^=rows[p][0];cert^=rows[p][1]
            else:rows[p]=(vec,cert);break
    cert=0
    while value:
        p=value.bit_length()-1
        if p not in rows:return None
        value^=rows[p][0];cert^=rows[p][1]
    return cert

def linear(value,q,ones,exclude=None):
    ids=[i for i,v in enumerate(q) if v and i!=exclude];features=[ones]+[q[i] for i in ids];w=witness(value,features)
    if w is None:return None
    return [(-1 if j==0 else ids[j-1]) for j in bits(w)]

def quadratic(value,q,ones,exclude=None):
    ids=[i for i,v in enumerate(q) if v and i!=exclude];features=[ones]+[q[i] for i in ids];labels=[(-1,-1)]+[(i,-1) for i in ids]
    for j,b in enumerate(ids):
        for a in ids[:j]:
            v=q[a]&q[b]
            if v:features.append(v);labels.append((a,b))
    w=witness(value,features)
    if w is None:return None
    return [labels[j] for j in bits(w)]

def gate(op,a=0,b=0,t=0,bit=0,cond=0):return (op,a,b,t,bit,cond)

def affine_gates(w,target):return [gate(17,target) if i<0 else gate(33,i,target) for i in w]
def phase_gates(w,cond):
    return [gate(128,cond=cond) if a<0 else gate(144,a,cond=cond) if b<0 else gate(160,a,b,cond=cond) for a,b in w]

def simulate(c,initial,rows,find=False,allow_hmr=True):
    q=initial.copy();ones=(1<<rows)-1;mask_coeff={};constant=0;measurements=0;phase_failures=[];patches=[];plans=[]
    for at,g in enumerate(c['gates']):
        op,a,b,t,bit,cond=g;base=op&127
        if base in (0,16,32,48):
            value=ones if base==0 else q[a] if base==16 else q[a]&q[b] if base==32 else q[a]&q[b]&q[t]
            if find and base==48:
                w=quadratic(value,q,ones)
                if w is not None:
                    patches.append((at,phase_gates(w,cond) if op&128 else [gate(0) if x<0 else gate(16,x) if y<0 else gate(32,x,y) for x,y in w]));plans.append(dict(index=at,kind='Clifford phase on exact reachable states',terms=len(w),paid_saved=1))
            if op&128:
                cb=cond&0x7fffffff
                if cb in mask_coeff:mask_coeff[cb]^=value
                if cond>>31:constant^=value
            else:constant^=value
        elif base==17:assert not op&128;q[a]^=ones
        elif base==18:assert not q[a]
        elif base==33:assert not op&128;q[b]^=q[a]
        elif base==34:assert not op&128;q[a],q[b]=q[b],q[a]
        elif base==49:
            assert not op&128;delta=q[a]&q[b];new=q[t]^delta
            if find:
                w=linear(delta,q,ones,exclude=t)
                if w is not None:
                    patches.append((at,affine_gates(w,t)));plans.append(dict(index=at,kind='affine product witness on both reachable directions',terms=len(w),paid_saved=1))
                elif allow_hmr and q[t]:
                    w=linear(new,q,ones,exclude=t)
                    if w is not None:
                        ph=quadratic(q[t],q,ones,exclude=t);zero=next((i for i,v in enumerate(q) if not v and i!=t),None)
                        if ph is not None and zero is not None:
                            extra=c['B'];replacement=[gate(80,t,bit=extra),*phase_gates(ph,extra),*affine_gates(w,t),gate(64,bit=extra)]
                            patches.append((at,replacement));plans.append(dict(index=at,kind='HMR quotient with exact reachable phase repayment',affine_terms=len(w),phase_terms=len(ph),reference_zero_wire=zero,paid_saved=1))
            q[t]=new
        elif base==80:
            assert not op&128
            if mask_coeff.get(bit,0):phase_failures.append(dict(before=at,bit=bit,addresses=mask_coeff[bit].bit_count()))
            mask_coeff[bit]=q[a];q[a]=0;measurements+=1
        elif base==64:
            assert not op&128
            if mask_coeff.get(bit,0):phase_failures.append(dict(before=at,bit=bit,addresses=mask_coeff[bit].bit_count()))
            mask_coeff.pop(bit,None)
        else:raise AssertionError(g)
    for cb,v in mask_coeff.items():
        if v:phase_failures.append(dict(before='end',bit=cb,addresses=v.bit_count()))
    assert not phase_failures,(phase_failures[:5],len(phase_failures));assert constant==0
    return q,patches,plans,measurements

def main():
    source,out=map(Path,sys.argv[1:]);out.mkdir(parents=True,exist_ok=True);N=1219;circuits=[read(source/f'angle_k_{k}.kmb') for k in range(15)]
    assert hashlib.sha256((source/'submission.npz').read_bytes()).hexdigest()=='dcc713f35fcbe66ea80225b81363a8801893a9dbbf1ebf52f89b1b6ebfd06988'
    regs=circuits[0]['regs'];selection=regs['selection'];word=[i for j in range(5) for i in regs[f'word_{j}']];addr=[sum(((i>>j)&1)<<i for i in range(N)) for j in range(11)]
    q=[0]*128
    for i,v in zip(selection,addr):q[i]=v
    batches=[]
    for k,c in enumerate(circuits):
        q,_,_,_=simulate(c,q,N);assert all(not v for i,v in enumerate(q) if i not in selection+word);batches.append([q[i] for i in word])
    records=[];total=0;extra=False
    for k,c in enumerate(circuits):
        q=[0]*128
        for i,v in zip(selection,addr):q[i]=v|(v<<N)
        before=batches[k-1] if k else [0]*35
        for i,a,b in zip(word,before,batches[k]):q[i]=a|(b<<N)
        final,patches,plans,hmr=simulate(c,q,2*N,find=True)
        assert [final[i] for i in word]==[b|(a<<N) for a,b in zip(before,batches[k])]
        lookup=dict(patches);candidate=[];reference=[];has_extra=False
        for i,g in enumerate(c['gates']):
            plan=next((p for p in plans if p['index']==i and 'reference_zero_wire' in p),None)
            if plan:
                has_extra=extra=True;reference.extend([gate(80,plan['reference_zero_wire'],bit=c['B']),gate(64,bit=c['B'])])
            candidate.extend(lookup.get(i,[g]));reference.append(g)
        if has_extra:
            observed,*_=simulate(dict(c,gates=candidate),q,2*N)
            expected,*_=simulate(dict(c,gates=reference),q,2*N)
            assert observed==expected
        write(c,candidate,out/f'angle_k_{k}.kmb',B=c['B']+int(has_extra))
        ref=out/'coupled_reference';ref.mkdir(exist_ok=True);write(c,reference,ref/f'angle_k_{k}.kmb',B=c['B']+int(has_extra))
        saved=sum(p['paid_saved'] for p in plans);total+=saved
        rec=dict(bank=k,old_sha256=hashlib.sha256(c['raw']).hexdigest(),new_sha256=hashlib.sha256((out/f'angle_k_{k}.kmb').read_bytes()).hexdigest(),care_rows=2*N,source_phase_coefficients_zero=True,old_HMR=hmr,patches=plans,static_paid_saved=saved)
        records.append(rec);print(json.dumps(dict(bank=k,patches=len(plans),saved=saved,kinds=[p['kind'] for p in plans])),flush=True)
    import shutil
    shutil.copyfile(source/'submission.npz',out/'submission.npz');shutil.copyfile(source/'submission.npz',out/'coupled_reference/submission.npz')
    result=dict(source_npz_sha256=hashlib.sha256((source/'submission.npz').read_bytes()).hexdigest(),unchanged_angles=True,legal_addresses=N,care_rows_per_bank=2*N,static_paid_saved=total,extra_HMR=extra,records=records,official_pass=False)
    (out/'reachable_proof.json').write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':main()
