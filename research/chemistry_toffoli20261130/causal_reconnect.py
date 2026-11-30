"""Allow a removed gate's data effect to be restored in a later affine chart.

Unlike local replacement, future nonlinear values may supply the missing
direction. Final data corrections use only pure-address wires at the last
nonlinear boundary, so no input word is measured or constrained.
"""
from pathlib import Path
import sys,json,shutil,time
from reachable import read,write,gate,linear,simulate,quadratic,phase_gates
from delete_repair import dataset,advance,phase

def screen(c,initial):
    cut=max(i for i,g in enumerate(c['gates']) if g[0]&127==49)+1
    ones=(1<<2438)-1;q=initial.copy();events=[];indices=[]
    for at,g in enumerate(c['gates'][:cut]):
        op,a,b,t,bit,cond=g;base=op&127
        if base in (33,34,49,80,18):
            if base==49:indices.append(len(events))
            events.append((at,base,a,b,t,q[a],q[b] if base in (33,34,49) else 0))
        advance(q,g,ones)
    frontier=q.copy();found=[]
    for pos in indices:
        at,_,a,b,t,va,vb=events[pos];d=[0]*128;d[t]=va&vb
        for _,op,a,b,t,va,vb in events[pos+1:]:
            if op==33:d[b]^=d[a]
            elif op==34:d[a],d[b]=d[b],d[a]
            elif op==49:d[t]^=(va&d[b])^(vb&d[a])^(d[a]&d[b])
            else:d[a]=0
        modified=[a^b for a,b in zip(frontier,d)];pure=modified.copy()
        for i in range(11,46):pure[i]=0
        for op,a,b,t,bit,cond in c['gates'][cut:]:
            base=op&127
            if base==33:d[b]^=d[a]
            elif base==34:d[a],d[b]=d[b],d[a]
            elif base in (80,18):d[a]=0
            else:assert base in (0,16,32,48,17)
        corrections=[]
        for target in range(11,46):
            if d[target]:
                w=linear(d[target],pure,ones)
                if w is None:break
                corrections.extend(gate(17,target) if i<0 else gate(33,i,target) for i in w)
        else:
            found.append((at,cut,corrections));print(json.dumps(dict(affine_reconnect=at,cut=cut,correction_ops=len(corrections))),flush=True)
    return found

def verify_repair(c,initial,deleted,cut,corrections):
    q=initial.copy();ones=(1<<2438)-1;coeff=0;snapshots=[];repairs=[]
    gs=[]
    for at,g in enumerate(c['gates']):
        if at==cut:gs.extend(corrections)
        if at!=deleted:gs.append(g)
    def close(at):
        nonlocal coeff
        if not coeff:return True
        for where,state in reversed(snapshots+[(at,q.copy())]):
            for i in range(11,46):state[i]=0
            w=quadratic(coeff,state,ones)
            if w is not None:
                repairs.append((where,phase_gates(w,0)));coeff=0;return True
        return False
    for at,g in enumerate(gs):
        op,a,b,t,bit,cond=g;base=op&127
        if base in (0,16,32,48):
            assert op&128;coeff^=phase(q,g,ones)
        elif base==80:
            if not close(at):return None
            coeff=q[a];advance(q,g,ones);snapshots=[(at+1,q.copy())]
        else:
            advance(q,g,ones)
            if base==49:snapshots.append((at+1,q.copy()))
    if not close(len(gs)):return None
    by={}
    for at,extra in repairs:by.setdefault(at,[]).extend(extra)
    result=[]
    for at,g in enumerate(gs):result.extend(by.get(at,[]));result.append(g)
    result.extend(by.get(len(gs),[]))
    end,*_=simulate(dict(c,gates=result),initial,2438);expected,*_=simulate(c,initial,2438);assert end==expected
    return result,[(at,len(x)) for at,x in repairs]

def main():
    src,out=map(Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True)
    cs=[read(src/f'angle_k_{k}.kmb') for k in range(15)];initials=dataset(cs);records=[];saved=0;start=time.time()
    for k,c in enumerate(cs):
        candidates=screen(c,initials[k]);hits=[]
        for at,cut,corrections in candidates:
            hit=verify_repair(c,initials[k],at,cut,corrections)
            if hit:
                gates,repairs=hit;c=dict(c,gates=gates);saved+=1;hits.append(dict(deleted=at,correction_ops=len(corrections),phase_repairs=repairs));break
        write(c,c['gates'],out/f'angle_k_{k}.kmb');records.append(dict(bank=k,data_candidates=len(candidates),accepted=hits));print(json.dumps(records[-1]),flush=True)
    shutil.copyfile(src/'submission.npz',out/'submission.npz')
    (out/'causal_reconnect.json').write_text(json.dumps(dict(saved_CCX=saved,records=records,seconds=time.time()-start,official_verified=False),indent=2)+'\n')

if __name__=='__main__':main()
