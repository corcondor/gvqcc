"""Inverse cofactor synthesis for a paid AND with free affine output correction."""
import argparse, json, itertools, sys, random
from pathlib import Path
import numpy as np

BITS=129
ONE=1<<128
TAG_MASK=(1<<BITS)-1

def reduce_value(x, tag, basis):
    while x:
        p=x.bit_length()-1
        row=basis.get(p)
        if row is None:break
        x^=row[0];tag^=row[1]
    return x,tag

def insert(x,tag,basis):
    x,tag=reduce_value(x,tag,basis)
    if x:basis[x.bit_length()-1]=(x,tag)
    return x,tag

def values(tag, states, mask):
    x=0
    while tag:
        v=tag&-tag;tag^=v;j=v.bit_length()-1
        x^=mask if j==128 else states[j]
    return x

def kernel_mod(forms, gate, mask):
    piv={}
    for x,t in forms:insert(x&mask,t,piv)
    out=[]
    for x,t in forms:
        v,tag=insert(x&gate&mask,t<<BITS,piv)
        if not v:
            xt=tag>>BITS
            if xt:out.append((xt,tag&TAG_MASK))
    return out

def choices(basis,rng,limit):
    d=len(basis)
    if d<=8:
        acc=[0]
        for t in basis:acc+= [a^t for a in acc]
        return acc[1:]
    acc=set(basis)
    for a,b in itertools.combinations(basis,2):
        if len(acc)>=limit:break
        acc.add(a^b)
    return sorted(acc)[:limit]

def solve(forms,bv,bt,p,q,mask,inside,obtain):
    """Solve (q+B)A + E = pB outside; obtain affine particular plus local kernel."""
    outside=mask^inside
    piv={};kernel=[]
    for v,t in forms:
        u,c=insert(v&outside,t,piv)
        if not u:kernel.append(c)
    for v,t in forms:
        u,c=insert((v&(q^bv))&outside,t<<BITS,piv)
        if not u:kernel.append(c)
    rem,part=reduce_value(p&bv&outside,0,piv)
    if rem:return
    fullset=kernel if len(kernel)>5 else choices(kernel,random,None)
    for tag in [part]+[part^v for v in fullset]:
        at=tag>>BITS; et=tag&TAG_MASK
        if not at or at==bt:continue
        av=obtain(at);ev=obtain(et)
        delta=((p^av)&(q^bv))^(p&q)^ev
        if not delta or delta&outside:continue
        yield delta,at,et

def scan(a,k):
    from verify_native_extended import parse, targets, initial
    W=np.load(a.family/'submission.npz')['angle_words'];T=targets(W);n=len(W);full=(1<<n)-1
    c=parse(a.family/f'angle_k_{k}.kmb');S=initial(c,T[k],n);R=initial(c,T[k+1],n);rng=random.Random(1031+k)
    seen=set();allrecords=[];stats=dict(bank=k,sites=0,cofactors=0,latent_options=0,new_chart_count=0,nonlinear_tangent_escapes=0)
    for pos,(op,w,m,cc) in enumerate(c['ops']):
        if op==49 and 11<=w[-1]<46:
            a0,b0,t=w
            if S[a0]==R[a0] and S[b0]==R[b0]:
                p,q=S[a0],S[b0];stats['sites']+=1
                # Basis keeps physically independent source tags and removes dependencies on legal inputs.
                reduced={}
                raw=[(full,ONE)]+[(S[j],1<<j)for j in range(128) if j not in w and S[j]==R[j] and (j<11 or j>=46)]
                for v,tag in raw:insert(v,tag,reduced)
                forms=[(values(t,S,full),t) for _,t in reduced.values()]
                # First-order expansion includes every local affine target/control correction.
                tangent={}
                for x,tag in forms:
                    for v in (x,x&p,x&q):insert(v,0,tangent)
                search={}; val=lambda t:values(t,S,full)
                global_kernel=kernel_mod(forms,p,full)
                latent=choices([t for t,e in global_kernel],rng,28)
                stats['latent_options']+=len(latent)
                for g in ([-1] if a.head else range(9)):
                    start,end=(0,76) if g<0 else (76+127*g,76+127*(g+1))
                    inside=((1<<(end-start))-1)<<start;outside=full^inside
                    loc=kernel_mod(forms,p,outside); locally=choices([t for t,e in loc],rng,32)
                    # Low-weight original wires favor rarer control products and broaden the seed chart.
                    original=sorted((s for v,s in raw[1:] if v),key=lambda s:(val(s)&p&outside).bit_count())
                    bt_candidates=list(dict.fromkeys(locally+latent+original[:a.seeds]))
                    for bt in bt_candidates:
                        if not bt:continue
                        bv=val(bt);stats['cofactors']+=1
                        for delta,at,et in solve(forms,bv,bt,p,q,full,inside,val):
                            if delta.bit_count()>a.max_rows or (pos,delta)in seen:continue
                            # Screen in the whole cut tangent, not only the 2262 selected witnesses.
                            if not reduce_value(delta,0,tangent)[0]:continue
                            seen.add((pos,delta));stats['nonlinear_tangent_escapes']+=1
                            rows=[j for j in range(start,end) if delta>>j&1]
                            allrecords.append(dict(bank=k,index=pos,group=g,wires=w,da=at,db=bt,aff=et,rows=rows))
        for st in (S,R):
            if op==17:st[w[0]]^=full
            elif op==33:st[w[1]]^=st[w[0]]
            elif op==34:st[w[0]],st[w[1]]=st[w[1]],st[w[0]]
            elif op==49:st[w[2]]^=st[w[0]]&st[w[1]]
            elif op==80:st[w[0]]=0
    stats['new_chart_count']=len(allrecords);return stats,allrecords

def main():
    p=argparse.ArgumentParser()
    for name in ('family','verifier','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--banks',type=int,nargs='+',required=True);p.add_argument('--seeds',type=int,default=2);p.add_argument('--max-rows',type=int,default=8);p.add_argument('--head',action='store_true')
    a=p.parse_args();sys.path.insert(0,str(a.verifier));rs=[];ss=[]
    for k in a.banks:
        stat,recs=scan(a,k);ss.append(stat);rs+=recs
        print(stat,flush=True);a.output.write_text(json.dumps(dict(stats=ss,records=rs)))
if __name__=='__main__':main()
