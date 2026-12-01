import base64, collections, hashlib, re, struct, zlib
from pathlib import Path
base=Path(__file__).resolve().parent
raw=zlib.decompress(base64.b64decode((base/'dagcert.b64').read_text().strip(),validate=True))
assert hashlib.sha256(raw).hexdigest()=='ba8eb661f2fa05e380aab2c736dd4dd8e71cb356e2929de0d8dc1afad2fdd1f6'
n,=struct.unpack_from('<H',raw); assert n==1397
p=2; ops=[]
for _ in range(n):
    m=raw[p]; p+=1; r=set(raw[p:p+m]); p+=m
    m=raw[p]; p+=1; w=set(raw[p:p+m]); p+=m
    ops.append((r,w))
orders=[]
for _ in range(2):
    orders.append([i+v for i,v in enumerate(struct.unpack_from('<'+'h'*n,raw,p))]);p+=2*n
assert p==len(raw)
blocks=[(0,1,2,1),(0,2,4,3),(2,3,4,1),(0,4,8,7),(4,5,6,1),(4,6,8,3),(6,7,8,1),(0,8,18,17),(8,9,10,1),(8,10,12,3),(10,11,12,1),(8,12,18,9),(12,13,14,1),(12,14,18,5),(14,15,16,1),(14,16,18,3),(16,17,18,1)]
s=['import Lean','set_option autoImplicit false','set_option maxRecDepth 4096','set_option maxHeartbeats 0','namespace BlockedDAG70','def blocks : List (Nat × Nat × Nat × Nat) := '+str(blocks),'def covers (i j : Nat) : Nat := (blocks.filter fun (l,m,h,_) => l ≤ i && i < m && m ≤ j && j < h).length']
names=[]
def thm(name,statement):
    s.append(f'theorem {name} : {statement} := by decide');names.append(name)
for i in range(18):
    thm(f'partition_row_{i}',f'(List.range 18).all (fun j => covers {i} j == (if {i} < j then 1 else 0)) = true')
for name,statement in [('rank_sum','(blocks.map fun (_,_,_,r) => r).sum = 59'),('cache_saving','(87 - 70 : Nat) * 64 * 2 = 2176'),('middle_saving','(153 - 59 : Nat) * 42 * 4 = 15792'),('whole_saving','(247509 : Nat) - 2176 - 15792 = 229541'),('width','(840 : Nat) + 12 + 18 + 12 + 12 = 894')]:thm(name,statement)
nedge=0
for k,order in enumerate(orders):
    last={};readers=collections.defaultdict(set);edges=[]
    assert sorted(order)==list(range(n))
    for i,(r,w) in enumerate(ops if not k else reversed(ops)):
        dep={last[x] for x in r|w if x in last}
        for x in w:dep.update(readers[x]);readers[x].clear();last[x]=i
        for x in r-w:readers[x].add(i)
        edges.append(sorted(dep))
    pos={i:j for j,i in enumerate(order)};pairs=[(pos[j],pos[i]) for i,ds in enumerate(edges) for j in ds];assert all(a<b for a,b in pairs);nedge+=len(pairs)
    for off in range(0,len(pairs),32):thm(f'edge_{k}_{off//32}',f'({pairs[off:off+32]} : List (Nat × Nat)).all (fun (a,b) => decide (a < b)) = true')
for name in names:s.append('#print axioms '+name)
s.append('end BlockedDAG70');out=('\n'.join(s)+'\n').encode()
assert len(names)==381 and nedge==11404
assert hashlib.sha256(out).hexdigest()=='5e049206d7b47cb90ce93f34e687fe3e5b9521d608616254d45bea999fee1677'
(base/'BlockedDAG70.lean').write_bytes(out)
print('Exact certificate SHA-256:',hashlib.sha256(out).hexdigest(),'; 381 theorems; 11404 edges')
