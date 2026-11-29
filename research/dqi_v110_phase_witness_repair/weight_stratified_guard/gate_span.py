"""Gate-level native-checked affine readout trace over both loss brackets."""
from pathlib import Path
import json,hashlib,mmap,tempfile
import numpy as np
import kickmix as km
from full_check import header,chunks
from live_rank import samples,ints,eliminate

WINDOWS=((777600000,777725000),(778225000,778350000))
OUTER=('3131123:692730',)
VALUE=(17,18,33,34,49,50,80)
READOUT=(('w17',192),)

def trace():
    g=[]
    for line in Path('gates.txt').read_text().splitlines():
        p=line.split()
        row=tuple(map(int,p[:7]))
        g.append((row,tuple(p[7:])))
    return g

def basis(xs):
    pv={}
    for z in xs:
        while z:
            i=z.bit_length()-1
            if i not in pv:pv[i]=z;break
            z^=pv[i]
    return pv

def normal(z,pv):
    out=0
    while z:
        i=z.bit_length()-1
        if i in pv:z^=pv[i]
        else:
            b=1<<i;out^=b;z^=b
    return out

def native(path,markers,seed,n):
    x,e=samples(n,seed,[(192,17)],17)
    assert x.shape==(840,n+192)
    read={}
    block=8_000_000
    with path.open('rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm,tempfile.TemporaryDirectory() as d:
        q,b,names,regs,ps=header(mm);last=ps[1][1]
        sq=[k-(1<<31) for i in range(70) for k in names['S'+str(i)]]
        eq=[k for i in range(4095) for k in names['E'+str(i)]]
        qr=km.array([km.q(i) for i in range(q)])
        er=km.array([km.b(i) for i in eq]);sr=km.array([km.q(i) for i in sq])
        g=km.array([km.b(692730)])
        markers=set(markers)|{3131123,last}
        sim=km.Simulator(batch_size=x.shape[1],seed=seed+1,debug_print=False)
        bounds=sorted(set(range(block,ps[1][1],block))|markers)
        for i,(at,piece) in enumerate(zip(bounds,chunks(mm,q,b,names,regs,ps,Path(d)/'part.kmb',block,cuts=markers),strict=True)):
            c=km.Circuit.from_file(str(piece))
            if i==0:
                sim.use_same_registers_as(c)
                sim.write_across_shots(sr,x);sim.write_across_shots(er,e)
            sim.do(c);del c
            if at==3131123:assert sim.read_across_shots(g).all()
            elif at in markers:read[at]=ints(sim.read_across_shots(qr))
        assert np.array_equal(sim.read_across_shots(er),e)
    return ints(x),[read[last][j] for j in sq],read

def run(path,seed,n):
    rows=trace()
    # Explicit classical value controls or nested scopes are checked by
    # snapshotting the entire native state on both sides, not assumed uniform.
    special={r[0] for r,sc in rows if sc!=OUTER or r[1]>=128}
    ms={i for ends in WINDOWS for i in ends}
    ms.update(i for j in special for i in (j,j+1))
    print('foreign_sites',len(special),file=__import__('sys').stderr)
    s,b,read=native(path,ms,seed,n)
    pop=lambda a: (1<<(n+192))-1 if a&1 else 0
    center=lambda a:a^pop(a)
    B=[center(a) for a in b]
    D=[center(a^c) for a,c in zip(s[:48],b[:48],strict=True)]
    mask=(1<<n)-1
    p0=basis(z&mask for z in B)
    p1=basis(z&mask for z in B+D)
    assert len(p0)==840 and len(p1)==888
    R=len(p1)-len(p0)
    all_witnesses=[]
    windows=[]
    for a,b in WINDOWS:
        qv=read[a].copy()
        q0=[normal(center(x)&mask,p0) for x in qv]
        q1=[normal(center(x)&mask,p1) for x in qv]
        deficit=lambda: R+len(basis(q1))-len(basis(q0))
        d0=d=deficit()
        records=[]; claimed=[]; dropped=[]; positive=[]; sums={}
        def change(j,new):
            qv[j]=new
            use=center(new)&mask
            q0[j]=normal(use,p0);q1[j]=normal(use,p1)
        for g,sc in rows:
            i,op,x,y,t,mb,cond=g
            if i<a or i>=b:continue
            k=op&127
            if i in special:
                assert qv==read[i],i
                new=read[i+1]
                changes=[j for j,(v,z) in enumerate(zip(qv,new,strict=True)) if v!=z]
                old=[qv[j] for j in changes]
                for j in changes:change(j,new[j])
                nd=deficit()
                if len(changes)==1 and nd>d:
                    p=old[0]^qv[changes[0]] if k==49 else old[0]
                    source='native_controlled_delta'
                else:p=None;source='native_controlled'
            elif k==33:
                qv[y]^=qv[x];q0[y]^=q0[x];q1[y]^=q1[x];continue
            elif k==34:
                qv[x],qv[y]=qv[y],qv[x];q0[x],q0[y]=q0[y],q0[x];q1[x],q1[y]=q1[y],q1[x];continue
            elif k==17:
                qv[x]^=(1<<(n+192))-1;continue
            else:
                if k==49:
                    p=qv[x]&qv[y];change(t,qv[t]^p);source='CCX_product'
                elif k in (18,80):
                    p=qv[x];change(x,0);source='HMR_target' if k==80 else 'reset_target'
                else:raise ValueError((i,k,sc))
                nd=deficit()
                assert abs(nd-d)<=1,(i,d,nd)
                if k in (18,80): assert nd>=d,(i,d,nd)
            if nd!=d:
                rec=dict(gate=i,opcode=k,op=op,controls_or_target=[x,y,t],measurement_bit=mb,source=source,before=d,after=nd)
                if nd>d and p is not None:
                    cp=center(p)
                    fd=R+len(basis(q1+[normal(cp&mask,p1)]))-len(basis(q0+[normal(cp&mask,p0)]))
                    if not i in special or fd==d:
                        assert fd==d
                        rec['exact_with_witness']=True
                        rec['witness_sha256']=hashlib.sha256(cp.to_bytes((n+192+7)//8,'little')).hexdigest()
                        positive.append(cp)
                    else:rec['exact_with_witness']=False
                records.append(rec)
            d=nd
            if k in (49,18,80):sums[k]=sums.get(k,0)+1
        assert qv==read[b],('endpoint mismatch against KickMix',b)
        W=[center(x) for x in qv]
        add=eliminate(B+W+positive,D,n,READOUT)
        all_witnesses.extend(positive)
        merged=eliminate(B+W+all_witnesses,D,n,READOUT)
        windows.append(dict(begin=a,end=b,deficit_before=d0,deficit_after=d,
             foreign_value_gates=sum(a<=j<b for j in special),rank_increasing_witnesses=len(positive),
             verified_native_endpoint=True,kind_scans=sums,events=records,
             own_witness_recovery=add,cumulative_witness_recovery=merged))
        print('done',a,d0,d,len(records),add,merged,file=__import__('sys').stderr,flush=True)
    with path.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
    return dict(scope='unmodified SHA-pinned #385; affine witness conditioned on fixed public mask and sampling',
        sha256=sha,train=n,heldout=192,seed=seed,windows=windows)

if __name__=='__main__':
    import sys
    print(json.dumps(run(Path(sys.argv[1]),202611290528,2048),indent=2))
