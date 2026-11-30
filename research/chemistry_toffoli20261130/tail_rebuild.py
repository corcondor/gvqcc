"""Reorder a complete nonlinear frontier's linear output and HMR cleanup.

The tail is replaced as a whole. Every erased function receives an explicit
quadratic phase certificate in surviving physical wires. No paid cleanup gate
is introduced. Trials are deterministic and never alter the angle NPZ.
"""
from pathlib import Path
import sys,json,random,hashlib,shutil
from reachable import read,write,gate,quadratic,phase_gates,simulate,bits,witness
from delete_repair import advance,dataset,phase

def linear_synthesis(matrix):
    n=len(matrix);rows=[v&((1<<n)-1) for v in matrix];ops=[]
    for col in range(len(rows)):
        pivot=next((r for r in range(col,len(rows)) if rows[r]>>col&1),None)
        assert pivot is not None,('singular linear tail',col)
        if pivot!=col:
            rows[col],rows[pivot]=rows[pivot],rows[col];ops.append(gate(34,col,pivot))
        for r in range(len(rows)):
            if r!=col and rows[r]>>col&1:
                rows[r]^=rows[col];ops.append(gate(33,col,r))
    assert rows==[1<<i for i in range(len(rows))]
    return ops[::-1]+[gate(17,i) for i,v in enumerate(matrix) if v>>n&1]

def rebuild(c,initial,seed,anchor=None):
    cut=max(i for i,g in enumerate(c['gates']) if g[0]&127==49)+1
    ones=(1<<2438)-1;q=initial.copy();coeff=0
    for g in c['gates'][:cut]:
        if g[0]&127 in (0,16,32,48):
            assert g[0]&128;coeff^=phase(q,g,ones)
        elif g[0]&127==80:
            assert not coeff;coeff=q[g[1]]
        advance(q,g,ones)
    forbidden=sum([c['regs'][f'word_{j}'] for j in range(5)],[])
    def certificate(value,state,exclude=None):
        usable=state.copy()
        for wire in forbidden:usable[wire]=0
        return quadratic(value,usable,ones,exclude=exclude)
    prefix_phase=[]
    if coeff:
        w=certificate(coeff,q)
        if w is None:return None,dict(seed=seed,prefix_phase_failure=True)
        prefix_phase=phase_gates(w,0)
    mat=[1<<i for i in range(128)];erased=[]
    for g in c['gates'][cut:]:
        op,a,b,t,bit,cond=g;base=op&127
        if base==80:erased.append(mat[a]);mat[a]=0
        elif base==33:mat[b]^=mat[a]
        elif base==34:mat[a],mat[b]=mat[b],mat[a]
        elif base==17:mat[a]^=1<<128
        else:assert base in (0,16,32,48)
    work=[i for i in range(128) if i not in sum(c['regs'].values(),[])]
    assert len(erased)==len(work)
    for wire,value in zip(work,erased):mat[wire]=value
    lin=linear_synthesis(mat);ops=prefix_phase+lin
    for g in lin:advance(q,g,ones)
    anchors=[]
    if anchor is not None:
        a,b=anchor;value=q[a]&q[b];ids=c['regs']['selection']+work
        w=witness(value,[ones]+[q[i] for i in ids])
        if w is None:return None,dict(seed=seed,anchor=anchor,anchor_not_in_frontier=True)
        terms=list(bits(w));p=next((ids[j-1] for j in terms if j and ids[j-1] in work),None)
        if p is None:return None,dict(seed=seed,anchor=anchor,anchor_is_affine=True)
        for j in terms:
            if j==0:ops.append(gate(17,p));q[p]^=ones
            elif ids[j-1]!=p:ops.append(gate(33,ids[j-1],p));q[p]^=q[ids[j-1]]
        assert q[p]==value;anchors=[p]
    rng=random.Random(seed);pending=work.copy();proof=[]
    while pending:
        order=pending.copy()
        if seed>=0:rng.shuffle(order)
        order.sort(key=lambda i:i in anchors)
        hit=None
        for target in order:
            if target in anchors and len(pending)>len(anchors):continue
            w=certificate(q[target],q,exclude=target)
            if w is not None:hit=(target,w);break
        if hit is None:
            # Change the surviving hyperplane, not merely the measured row.
            pairs=[(a,b) for a in pending for b in pending if a!=b and a not in anchors and b not in anchors];rng.shuffle(pairs)
            for a,b in pairs:
                changed=q.copy();changed[b]^=changed[a]
                w=certificate(changed[a],changed,exclude=a)
                if w is not None:
                    ops.append(gate(33,a,b));q=changed;hit=(a,w);break
        if hit is None:
            if len(pending)<=12:
                masks=[m for m in range(1,1<<len(pending)) if m.bit_count()>2]
                rng.shuffle(masks)
                for mask in masks:
                    indices=list(bits(mask));a=pending[indices[0]];bs=[pending[j] for j in indices[1:]]
                    if a in anchors or any(b in anchors for b in bs):continue
                    changed=q.copy()
                    for b in bs:changed[b]^=changed[a]
                    w=certificate(changed[a],changed,exclude=a)
                    if w is not None:
                        ops.extend(gate(33,a,b) for b in bs);q=changed;hit=(a,w)
                        print(json.dumps(dict(seed=seed,hyperplane=mask,remaining=len(pending))),flush=True);break
        if hit is None:
            return None,dict(seed=seed,remaining=pending,erased=len(proof))
        target,w=hit;ops.extend([gate(80,target,bit=0),*phase_gates(w,0)]);q[target]=0;pending.remove(target)
        proof.append(dict(target=target,terms=len(w)))
        if len(proof)%10==0:print(json.dumps(dict(seed=seed,erased=len(proof),remaining=len(pending))),flush=True)
    candidate=c['gates'][:cut]+ops
    final,*_=simulate(dict(c,gates=candidate),initial,2438)
    expected,*_=simulate(c,initial,2438)
    assert final==expected
    return candidate,dict(seed=seed,cut=cut,erasure_certificates=proof,old_ops=len(c['gates']),new_ops=len(candidate))

def main():
    src,out=map(Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True);cs=[read(src/f'angle_k_{k}.kmb') for k in range(15)];initials=dataset(cs);records=[]
    for k,c in enumerate(cs):
        if not any(g[0]&127==48 for g in c['gates']):continue
        for anchor in [None]+[(a,b) for a in range(11) for b in range(a+1,11)]:
            seed=-1;gs,rec=rebuild(c,initials[k],seed,anchor);rec['anchor']=anchor;print(json.dumps(dict(bank=k,**rec)),flush=True)
            records.append(dict(bank=k,success=gs is not None,**rec))
            if gs is not None:
                for j,base in enumerate(cs):write(base,gs if j==k else base['gates'],out/f'angle_k_{j}.kmb')
                shutil.copyfile(src/'submission.npz',out/'submission.npz')
                (out/'tail_rebuild.json').write_text(json.dumps(dict(bank=k,**rec,expected_paid_per_pass=3262,official_verified=False),indent=2)+'\n')
                return
    (out/'tail_search_rejection.json').write_text(json.dumps(dict(accepted=0,records=records,scope='fixed final frontier; prescribed order; pair-address anchors; exhaustive final hyperplanes of dimension at most 12'),indent=2)+'\n')

if __name__=='__main__':main()
