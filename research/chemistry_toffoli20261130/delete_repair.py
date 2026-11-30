"""Delete nonlinear gates, propagate their complete causal effect, repair phases.

Exact bit tables cover all legal addresses in both required loader directions.
The search retains full measurement-coin coefficients, including global phase.
"""
from pathlib import Path
import json,sys,time,hashlib,shutil
from reachable import read,write,simulate,quadratic,phase_gates,gate

def advance(q,g,ones):
    op,a,b,t,bit,cond=g;op &=127
    if op==17:q[a]^=ones
    elif op==33:q[b]^=q[a]
    elif op==34:q[a],q[b]=q[b],q[a]
    elif op==49:q[t]^=q[a]&q[b]
    elif op in (18,80):q[a]=0

def phase(q,g,ones):
    op,a,b,t,bit,cond=g;op &=127
    return ones if op==0 else q[a] if op==16 else q[a]&q[b] if op==32 else q[a]&q[b]&q[t]

def dataset(cs):
    n=1219;regs=cs[0]['regs'];sel=regs['selection'];word=sum([regs[f'word_{i}'] for i in range(5)],[])
    addr=[sum(((i>>j)&1)<<i for i in range(n)) for j in range(11)]
    q=[0]*128
    for i,v in zip(sel,addr):q[i]=v
    batches=[]
    for c in cs:
        q,*_=simulate(c,q,n);batches.append([q[i] for i in word])
    initials=[]
    for k in range(15):
        q=[0]*128
        for i,v in zip(sel,addr):q[i]=v|(v<<n)
        for i,a,b in zip(word,batches[k-1] if k else [0]*35,batches[k]):q[i]=a|(b<<n)
        initials.append(q)
    return initials

def deletion_screen(c,initial,rows):
    ones=(1<<rows)-1;q=initial.copy();events=[];indices=[]
    for at,g in enumerate(c['gates']):
        op,a,b,t,bit,cond=g;base=op&127
        if base in (33,34,49,80,18):
            if base==49:indices.append(len(events))
            events.append((at,base,a,b,t,q[a],q[b] if base in (33,34,49) else 0))
        advance(q,g,ones)
    accepted=[]
    for pos in indices:
        at,_,a,b,t,va,vb=events[pos];d=[0]*128;d[t]=va&vb
        for _,op,a,b,t,va,vb in events[pos+1:]:
            if op==33:d[b]^=d[a]
            elif op==34:d[a],d[b]=d[b],d[a]
            elif op==49:d[t]^=(va&d[b])^(vb&d[a])^(d[a]&d[b])
            else:d[a]=0
        if not any(d):accepted.append(at)
    return accepted

def repair(c,initial,rows,deleted):
    ones=(1<<rows)-1;q=initial.copy();coeff=0;coin=False;patch=[];repairs=[];ccz_removed=0
    # Accumulate free phase features at nonlinear boundaries within a coin's life.
    # Every linear invertible operation preserves the quadratic span.
    snapshots=[]
    def close(at):
        nonlocal coeff,snapshots
        if not coeff:return True
        for where,state in reversed(snapshots+[(at,q.copy())]):
            w=quadratic(coeff,state,ones)
            if w is not None:
                repairs.append((where,phase_gates(w,0)));coeff=0;return True
        return False
    for at,g in enumerate(c['gates']):
        op,a,b,t,bit,cond=g;base=op&127
        if at==deleted:continue
        if base in (0,16,32,48):
            v=phase(q,g,ones)
            if op&128:
                assert coin and cond==0;coeff^=v
            else:assert not v
        elif base==80:
            if not close(at):return None
            coeff=q[a];coin=True;advance(q,g,ones);snapshots=[(at+1,q.copy())]
        else:
            advance(q,g,ones)
            if base==49 and coin:snapshots.append((at+1,q.copy()))
    if not close(len(c['gates'])):return None
    assert not coeff
    by={}
    for at,gs in repairs:by.setdefault(at,[]).extend(gs)
    result=[]
    for at,g in enumerate(c['gates']):
        result.extend(by.get(at,[]))
        if at!=deleted:result.append(g)
    result.extend(by.get(len(c['gates']),[]))
    # Independent replay closes every HMR coin again after modifications.
    final,*_=simulate(dict(c,gates=result),initial,rows)
    expected,*_=simulate(c,initial,rows)
    assert final==expected
    return result,[(at,len(gs)) for at,gs in repairs]

def main():
    src,out=map(Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True)
    cs=[read(src/f'angle_k_{k}.kmb') for k in range(15)];initials=dataset(cs);records=[];total=0;start=time.time()
    for k,c in enumerate(cs):
        candidates=deletion_screen(c,initials[k],2438);found=[];print(json.dumps(dict(bank=k,data_equivalent_deletions=len(candidates))),flush=True)
        for at in reversed(candidates):
            hit=repair(c,initials[k],2438,at)
            if hit:
                gs,details=hit;found.append(dict(deleted=at,repairs=details));c=dict(c,gates=gs);total+=1
                print(json.dumps(dict(bank=k,saved=1,deleted=at,details=details)),flush=True)
                # Recompute coordinates after one accepted rewrite; next run is iterative.
                break
        write(c,c['gates'],out/f'angle_k_{k}.kmb')
        records.append(dict(bank=k,data_equivalent_deletions=len(candidates),accepted=found))
    shutil.copyfile(src/'submission.npz',out/'submission.npz')
    (out/'delete_repair.json').write_text(json.dumps(dict(saved_CCX=total,records=records,seconds=time.time()-start,official_verified=False),indent=2)+'\n')
    print(json.dumps(dict(total_saved=total,seconds=time.time()-start)),flush=True)

if __name__=='__main__':main()
