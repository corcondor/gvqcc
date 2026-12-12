from screen import *
op=parsed('small.ops')
cc=[i for i,(o,*_) in enumerate(op) if o=='CCZ']
stack=[]; frees=[]
for i,(o,*r) in enumerate(op):
 if not stack:frees.append(i)
 if o=='PUSH_CONDITION':stack.append(i)
 if o=='POP_CONDITION':stack.pop()
tim={i:[j for j in frees if i<=j<=i+220] for i in cc}
rng=random.Random(918)
xs=list(range(1,16001))+[rng.randint(1,N) for _ in range(4096)]
h=replay(op,xs,918,set(cc)|set(j for a in tim.values() for j in a))
out={}
for i in cc:
 w,g,b,s=h[i]
 target=prod(w,op[i][1])&g
 seen=set(); matches=[]
 for j in tim[i]:
  q=h[j][0]
  # The old guard is snapshotted at source. Same-cut uses old scope.
  sigs={q[k]&g:k for k in reversed(range(36))}
  sigs[g]=-1
  for u,a in sigs.items():
   if u&target!=target:continue
   for v,b in sigs.items():
    if u&v==target:
     k=tuple(sorted((a,b)))
     if k not in seen:
      seen.add(k);matches.append((j,k))
 out[i]=matches
 print(i,len(matches),matches[:15],flush=True)
Path('future_candidates.json').write_text(json.dumps(out))
