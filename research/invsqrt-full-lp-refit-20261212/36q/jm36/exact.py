import kickmix as km, numpy as np, itertools, sys
import os; rows=str(km.Circuit.from_file(os.environ.get("KMB","joined_merged36.kmb"))).splitlines()
N=3133452; xs=np.arange(1,N+1,dtype=np.uint32); ones=(1<<N)-1
def pack(v): return int.from_bytes(np.packbits(v.astype(np.uint8),bitorder="little"),"little")
q=[pack((xs>>j)&1) for j in range(22)]+[0]*14
want={int(a):None for a in sys.argv[1:]}  # lines to snapshot; for HMR lines record erased value
stack=[True]; bits=set(); snap={}; erased={}
stop=max(want)
for n,line in enumerate(rows):
    if n in want: snap[n]=list(q)
    if n>stop: break
    op,*args=line.split()
    en=stack[-1] and ("if" not in args or args[-1] in bits)
    if op=="PUSH_CONDITION": stack.append(en); continue
    if op=="POP_CONDITION": stack.pop(); continue
    if not en or op in("REGISTER","APPEND_TO_REGISTER"): continue
    if op=="BIT_INVERT": bits^={args[0]}; continue
    idx=[int(a[1:]) for a in args if a.startswith("q")]
    if op=="X": q[idx[0]]^=ones
    elif op=="CX": q[idx[1]]^=q[idx[0]]
    elif op=="CCX": q[idx[2]]^=q[idx[0]]&q[idx[1]]
    elif op=="SWAP": a,b=idx; q[a],q[b]=q[b],q[a]
    elif op=="CSWAP":
        c,a,b=idx; m=(q[a]^q[b])&q[c]; q[a]^=m; q[b]^=m
    elif op=="HMR":
        if n in want: erased[n]=q[idx[0]]
        q[idx[0]]=0; bits.discard(args[1])
import pickle; pickle.dump(dict(snap=snap,erased=erased),open("exact_%s.pkl"%"_".join(sys.argv[1:]),"wb"))
print("ok")
