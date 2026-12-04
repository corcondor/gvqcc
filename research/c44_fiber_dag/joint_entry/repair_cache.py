"""Rebuild a cache-mutated KMB, and compile measured phase debt into future Z/CZ gates."""
from pathlib import Path
import argparse,json,sys,shutil,time
import numpy as np

class Basis:
    def __init__(self):
        self.rows={};self.columns=[]
    def reduce(self,y,tag=0):
        while y:
            b=y.bit_length()-1
            if b not in self.rows:break
            x,t=self.rows[b];y^=x;tag^=t
        return y,tag
    def insert(self,y,gate):
        x,t=self.reduce(y)
        if x:
            b=len(self.columns);self.columns.append(gate)
            self.rows[x.bit_length()-1]=x,t^(1<<b)

def bitids(tag):
    while tag:
        a=tag&-tag;tag^=a;yield a.bit_length()-1

def repair(c,reg,before,after,n):
    from native_kmb import Op
    from verify_native_extended import initial
    a=initial(reg,before,n);b=initial(reg,after,n);s=[x|(y<<n)for x,y in zip(a,b)]
    mask=(1<<(2*n))-1;slots={};ops=[];debt=[];constant=0;snaps=[]
    for i,o in enumerate(c.ops):
        q=o.wires;op=o.raw&127
        if op in (49,80):
            snaps.append((i,q[-1],s.copy(),len(debt) if op==80 else None))
        if op==17:s[q[0]]^=mask
        elif op==33:s[q[1]]^=s[q[0]]
        elif op==34:s[q[0]],s[q[1]]=s[q[1]],s[q[0]]
        elif op==49:s[q[2]]^=s[q[0]]&s[q[1]]
        elif op==80:
            slots[o.measurement]=len(debt);debt.append(s[q[0]]);s[q[0]]=0;o=Op(80,q,measurement=slots[o.measurement])
        else:
            v=mask
            for w in q:v&=s[w]
            if o.condition is None:constant^=v
            else:
                m=slots[o.condition];debt[m]^=v;o=Op(o.raw,q,condition=m)
        ops.append(o)
    if not any(debt) and not constant:return c,dict(nonzero=0)
    if constant:raise ValueError('unconditional phase debt',constant.bit_count())
    bas=Basis();end=len(ops);bas.insert(mask,(end,()))
    for j,v in enumerate(s):
        bas.insert(v,(end,(j,)))
        for l,w in enumerate(s[:j]):bas.insert(v&w,(end,(j,l)))
    patches={};bad=[];fixed=[];last=max(i for i,x in enumerate(debt) if x)
    for i,t,st,m in reversed(snaps):
        if m is not None and debt[m]:
            rem,tag=bas.reduce(debt[m])
            if rem:bad.append(dict(event=m,bits=rem.bit_count(),debt=debt[m].bit_count(),at=i,rank=len(bas.rows)))
            else:
                fixed.append(dict(event=m,debt=debt[m].bit_count(),terms=tag.bit_count()))
                for jj in bitids(tag):
                    cut,qq=bas.columns[jj]
                    if cut<=i:raise ValueError('correction precedes coin')
                    lst=patches.setdefault(cut,[])
                    if qq:lst.append(Op(144 if len(qq)==1 else 160,qq,condition=m))
                    else:lst.extend([Op(17,(0,)),Op(144,(0,),condition=m),Op(17,(0,)),Op(144,(0,),condition=m)])
        # Pure affine updates preserve span of linear/quadratic phase functions.
        # Only the overwritten physical row needs new generators at this cut.
        v=st[t];bas.insert(v,(i,(t,)))
        for j,w in enumerate(st):
            if j!=t:bas.insert(v&w,(i,(j,t)))
    rec=dict(nonzero=sum(bool(x)for x in debt),unresolved=bad,fixed=fixed)
    if bad:return None,rec
    final=[]
    for i,o in enumerate(ops):
        final.extend(patches.get(i,[]));final.append(o)
    final.extend(patches.get(end,[]));c.ops=final;hdr=list(c.header);hdr[2]=len(debt);c.header=tuple(hdr);return c,rec

def rewrite(c,r):
    from native_kmb import Op
    pos=r['index'];a,b,t=r['wires']
    assert c.ops[pos].wires==(a,b,t) and c.ops[pos].raw==49
    def seq(mask,target):
        return [Op(17,(target,)) if j==128 else Op(33,(j,target)) for j in bitids(mask)]
    pre=seq(r['da'],a)+seq(r['db'],b);aff=seq(r.get('aff',0),t)
    c.ops[pos:pos+1]=pre+c.ops[pos:pos+1]+list(reversed(pre))+aff
    return c

def main():
    p=argparse.ArgumentParser()
    for field in ('family','verifier','physics','candidates','out'):p.add_argument('--'+field,type=Path,required=True)
    p.add_argument('--id',type=int,required=True);p.add_argument('--coefficients',type=Path)
    ar=p.parse_args();sys.path[:0]=[str(ar.verifier),str(ar.physics)]
    from verify_native_extended import parse,targets,verify_family
    from native_kmb import NativeKMB
    from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
    out=ar.out;out.mkdir(exist_ok=True,parents=True)
    r=next(z for z in json.loads(ar.candidates.read_text())if z['id']==ar.id)
    z=dict(np.load(ar.family/'submission.npz'));W=z['angle_words'].copy();W[r['rows']]=r['words'];T=targets(W);n=len(W)
    if ar.coefficients:
        co=dict(np.load(ar.coefficients));assert np.array_equal(co['angle_words'],W);shutil.copyfile(ar.coefficients,out/'submission.npz')
    else:np.savez_compressed(out/'submission.npz',**(z|dict(angle_words=W,U=reconstruct_u_vectors(W[76:]/64,z['tree_edges']).reshape(z['U'].shape))))
    report=[]
    for k in range(15):
        f=f'angle_k_{k}.kmb';path=ar.family/f;c=NativeKMB.read(path);reg=parse(path)
        patches=[p for p in r.get('patches',[r]) if p['bank']==k]
        for patch in sorted(patches,key=lambda p:-p['index']):c=rewrite(c,patch)
        fixed,rec=repair(c,reg,T[k],T[k+1],n)
        report.append(dict(bank=k,**rec));(out/'repair.json').write_text(json.dumps(report,indent=2)+'\n')
        if fixed is None:print('FAIL',ar.id,k,rec['nonzero'],len(rec['unresolved']),flush=True);return
        (out/f).write_bytes(fixed.to_bytes())
    v=verify_family(out);print('COMPLETE',ar.id,v['pass_all'],v['paid_toffoli_per_pass'],sum(len(r.get('fixed',[]))for r in report),flush=True)
    (out/'exact.json').write_text(json.dumps(v,indent=2)+'\n');(out/'recipe.json').write_text(json.dumps(r,indent=2)+'\n')
    if not v['pass_all']:raise ValueError('serialized check failed')
if __name__=='__main__':main()
