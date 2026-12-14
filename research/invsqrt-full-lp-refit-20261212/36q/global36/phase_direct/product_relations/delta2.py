# 関係 p_j = A(s) + Σ_{i∈S} p_i を、各 p_i の CCX の前後に CX を挟んで写し、A を s で入れることで実現できるか
import pickle, sys, kickmix as km, collections
rows=str(km.Circuit.from_file('/home/claude/b1/data/parent.kmb')).splitlines()
def parse(n):
    a=rows[n].split(); return a[0],[int(x[1:]) for x in a if x.startswith('q')],('if' in a)
def check(j,s,S):
    op,qs,_=parse(j); P={qs[2]}; S=set(S)
    for n in range(j-1,s-1,-1):
        o,q,c=parse(n)
        if n in S:
            if o!='CCX': return 'S not CCX',n
            if q[0] in P or q[1] in P: return 'S ctl in pattern',n
            if q[2] in P: return 'S tgt in pattern',n
            continue
        inp=[x for x in q if x in P]
        if not inp or o in('PUSH_CONDITION','POP_CONDITION','BIT_INVERT','NEG'): continue
        if o=='CX':
            if q[0] in P:
                if c: return 'condCX',n
                P^={q[1]}
        elif o=='X': pass
        elif o=='SWAP': a,b=q; P={b if x==a else a if x==b else x for x in P}
        elif o=='CCX':
            if q[0] in P or q[1] in P: return 'CCX ctl',n
        elif o=='CSWAP':
            if q[0] in P or ((q[1] in P)!=(q[2] in P)): return 'CSWAP',n
        elif o=='HMR': return 'HMR',n
        elif o=='Z': pass
        else: return o,n
    return 'OK',sorted(P)
out=collections.Counter(); oks=[]
for L in (200,500,1000,2000):
    b=pickle.load(open('rel_L%d.pkl'%L,'rb'))
    for j,(k,s,sup) in b.items():
        r=check(j,s,sup); out[r[0]]+=1
        if r[0]=='OK': oks.append((j,s,sup,r[1]))
print(out); print(oks)
