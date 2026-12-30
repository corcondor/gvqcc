"""Compress unconditional X/CX blocks, checking their entire affine map."""
from itertools import groupby
import kickmix as km

ONE=128

def values(gates):
    v=[1<<i for i in range(ONE+1)]
    for s,t in gates:
        assert s!=t and t!=ONE
        v[t]^=v[s]
    return v

def layers(seq):
    # Maintain the earliest layer compatible with every preceding dependency.
    r=[-1]*(ONE+1)
    w=r.copy()
    blocks=[]
    for s,t in seq:
        i=max(w[s],r[t])+1
        if len(blocks)==i:blocks.append(set())
        r[s]=max(r[s],i)
        w[t]=max(w[t],i)
        block=blocks[i]
        if (s,t) in block:block.remove((s,t))
        else:block.add((s,t))
    return blocks

def rectangles(block):
    # An edge s -> t adds one control to one target. Peel all-one
    # rectangles. Sum the shorter side in-place, fan out, and restore.
    ans=[]
    while len(block)>5:
        a,b={},{}
        for s,t in sorted(block):
            a[s]=a.get(s,0)|(1<<t)
            b[t]=b.get(t,0)|(1<<s)
        best=0
        for flip,side in enumerate((a,b)):
            keys=[k for k,v in side.items() if v.bit_count()>=3]
            for j,x in enumerate(keys):
                for y in keys[:j]:
                    joint=side[x]&side[y]
                    n=joint.bit_count()
                    if n<3:continue
                    L=[k for k in keys if (side[k]&joint)==joint]
                    saving=len(L)*n-(2*min(len(L),n)+max(len(L),n)-2)
                    if saving>best:
                        best=saving
                        R=[i for i in range(joint.bit_length()) if joint>>i&1]
                        left,right=(R,L) if flip else (L,R)
        if not best:break
        for s in left:
            for t in right:block.remove((s,t))
        if len(left)<=len(right):
            p=left[0]
            pre=[(s,p) for s in left[1:]]
            mid=[(p,t) for t in right]
        else:
            p=right[0]
            pre=[(p,t) for t in right[1:]]
            mid=[(s,p) for s in left]
        ans+=pre+mid+pre[::-1]
    return ans+sorted(block)

def reduce_block(gates):
    if len(gates)<=1:return gates
    best=gates
    for rev in (False,True):
        blocks=layers(reversed(gates) if rev else gates)
        trial=[g for block in blocks for g in rectangles(block)]
        if rev:trial.reverse()
        if len(trial)<len(best):best=trial
    if values(gates)!=values(best):raise RuntimeError('affine block changed')
    return best

def optimize(c):
    if c.num_qubits>ONE:return c
    lines=[]
    for linear,group in groupby(str(c).splitlines(),lambda l:l.startswith(('X ','CX ')) and ' if ' not in l):
        if not linear:
            lines.extend(group)
            continue
        gates=[]
        for line in group:
            p=line.split()
            gates.append((ONE if len(p)==2 else int(p[1][1:]),int(p[-1][1:])))
        b=reduce_block(gates)
        lines.extend(f'X q{t}' if s==ONE else f'CX q{s} q{t}' for s,t in b)
    return km.Circuit('\n'.join(lines))

def align(lines):
    """Place each X/CX as early as possible without crossing a dependency.
    Only classically unconditional X and CX move. Read-read commutes,
    as do writes that XOR the same target with unaffected controls.
    """
    read=[0]*(ONE+1)
    write=read.copy()
    blocks=[[]]
    anchors=[]
    for line in lines:
        op,*a=line.split()
        if op in ('CX','X') and 'if' not in a:
            s=ONE if op=='X' else int(a[0][1:])
            t=int(a[-1][1:])
            i=max(write[s],read[t])
            read[s]=max(read[s],i)
            write[t]=max(write[t],i)
            blocks[i].append(line)
        else:
            anchors.append(line)
            blocks.append([])
            i=len(anchors)
            q=[int(t[1:]) for t in a if t.startswith('q') and t[1:].isdigit()]
            if op in ('CCX','CX','X'):
                for j in q[:-1]:read[j]=i
                write[q[-1]]=i
            elif op in ('Z','CZ','CCZ'):
                for j in q:read[j]=i
            elif op=='HMR':
                read[q[0]]=write[q[0]]=i
            elif op not in ('BIT_INVERT','NEG','BIT_STORE0','BIT_STORE1'):
                read=[i]*(ONE+1)
                write=read.copy()
    result=blocks[0]
    for marker,tail in zip(anchors,blocks[1:]):
        result.append(marker)
        result.extend(tail)
    return result

def squeeze(c):
    if c.num_qubits>ONE:return c
    best=c
    for step in range(3):
        lines=str(best).splitlines()
        for mode in ((0,1,2) if not step else (1,2)):
            feed=lines if mode==0 else align(lines) if mode==1 else align(reversed(lines))[::-1]
            proposal=optimize(km.Circuit('\n'.join(feed)))
            if len(proposal)<len(best) and proposal.reaction_depth()<=c.reaction_depth():
                best=proposal
    return best
