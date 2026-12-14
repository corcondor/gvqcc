import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','early36'))
import sim, json
OPS=sim.OPS; H=23
last={i:H for i in range(36)}; iv=[]
touch=lambda op,idx: idx
for n,(op,idx,cond,bit) in enumerate(OPS):
    if n<H: continue
    if op in ("PUSH_CONDITION","POP_CONDITION","BIT_INVERT"): continue
    for i in idx:
        if n-last[i]>=60: iv.append((i,last[i],n,n-last[i],op))
        last[i]=n
for i in range(36):
    if len(OPS)-last[i]>=60: iv.append((i,last[i],len(OPS),len(OPS)-last[i],'END'))
iv.sort(key=lambda x:-x[3])
for r in iv[:60]: print(r)
json.dump(iv,open('idle.json','w'))
