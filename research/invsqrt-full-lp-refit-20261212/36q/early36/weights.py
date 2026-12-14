import os
import kickmix as km, json, random, sys
KMB=sys.argv[1]; OUT=sys.argv[2]
rows=str(km.Circuit.from_file(KMB)).splitlines()
H=next(i for i,l in enumerate(rows) if l.split()[0] not in ("QUBIT","#","NUM_QUBITS") and not l.startswith("#")) if False else 23
NS=1<<14; ONES=(1<<NS)-1
rnd=random.Random(1)
bits={}; stack=[ONES]; w=[]
for n,line in enumerate(rows):
    if n<H: continue
    op,*a=line.split()
    cond=a[-1] if "if" in a else None
    m=stack[-1]
    if cond is not None: m&=bits.get(cond,0)
    if op=="PUSH_CONDITION": stack.append(m); w.append(0); continue
    if op=="POP_CONDITION": stack.pop(); w.append(0); continue
    if op=="HMR": bits[a[1]]=(bits.get(a[1],0)&~m)|(rnd.getrandbits(NS)&m)
    if op=="BIT_INVERT": bits[a[0]]=bits.get(a[0],0)^m
    paid=op in("CCX","CCZ","CSWAP")
    w.append(bin(m).count("1")/NS if paid else 0)
json.dump({"w":w,"rows":rows[:H]},open(OUT,"w"))
print("expected paid",sum(w), "H line:",rows[H-1][:60], rows[H][:60])
