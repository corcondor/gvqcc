"""Independent direct check of every selector's 2,048-bit truth table."""
import argparse
import hashlib
import json
from pathlib import Path

def evaluate(path):
    cases=json.loads(path.read_text())
    expected={(e['d'],tuple(e['left'])) for e in cases['results']}
    parity=[]
    for control in range(2048):
        truth=sum(1<<i for i in range(2048) if (i&control).bit_count()&1)
        parity.append(truth)
    mask=(1<<2048)-1
    labels=[-1 if i<76 else (i-76)//127 if i<1219 else 9 for i in range(2048)]
    all_legal=0;nontrivial=0;seen=set();seen_groups=set();limited=set()
    for d in range(1,2048):
        illegal=0;cross=[]
        for i in range(2048):
            j=i^d
            if i>=j or labels[i]==labels[j]:continue
            if labels[i]==-1 or labels[j]==9:
                illegal|=1<<i
            else:cross.append(i)
        for ctrl,value in enumerate(parity):
            if (ctrl&d).bit_count()%2:continue
            for bits in (value,mask^value):
                if illegal&bits:continue
                all_legal+=1
                left=tuple(i for i in cross if (bits>>i)&1)
                if not left:continue
                nontrivial+=1;seen.add((d,left))
                groups=bytearray((i//127 for i in range(1143)))
                for i in left:
                    a,b=i-76,(i^d)-76
                    groups[a],groups[b]=groups[b],groups[a]
                k=bytes(groups)
                seen_groups.add(k)
                if d<=31 and len(left)<=10:limited.add(k)
    assert seen==expected
    assert all_legal==cases['all_legal_parameter_triples'] and nontrivial==cases['moving_triples']
    return dict(nonzero_displacements_checked=2047,
                candidate_mask_bias_pairs_per_displacement_before_invariance=4096,
                legal=all_legal,changing_group=nontrivial,distinct_swap_patterns=len(seen),
                distinct_ordered_partitions=len(seen_groups),restricted_distinct_partitions=len(limited),
                enumeration_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('patterns',type=Path);p.add_argument('out',type=Path)
    a=p.parse_args();result=evaluate(a.patterns);a.out.write_text(json.dumps(result,indent=2)+'\n');print(result)
