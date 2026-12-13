# 位相命令で止めずに先へ進め、触れた位相命令を数える。硬い障害（HMR, CCX 制御, CSWAP 片側, 条件付きCX制御）だけで不成立とする
import pickle, collections
from delta2 import parse, rows
def check3(j,s,S):
    op,qs,_=parse(j); P={qs[2]}; S=set(S); touches=[]
    cond=[]  # 条件スタックは逆向きなので後で読む
    for n in range(j-1,s-1,-1):
        o,q,c=parse(n)
        if n in S:
            if o!='CCX' or q[0] in P or q[1] in P or q[2] in P: return 'S',n,touches
            continue
        inp=[x for x in q if x in P]
        if not inp or o in('PUSH_CONDITION','POP_CONDITION','BIT_INVERT','NEG'): continue
        if o=='CX':
            if q[0] in P:
                if c: return 'condCX',n,touches
                P^={q[1]}
        elif o=='X': pass
        elif o=='SWAP': a,b=q; P={b if x==a else a if x==b else x for x in P}
        elif o=='CCX':
            if q[0] in P or q[1] in P: return 'CCX ctl',n,touches
        elif o=='CSWAP':
            if q[0] in P or ((q[1] in P)!=(q[2] in P)): return 'CSWAP',n,touches
        elif o=='HMR': return 'HMR',n,touches
        elif o in('Z','CZ','CCZ','Z_POW'): touches.append((n,o,len(inp)))
        else: return o,n,touches
    return 'OK',sorted(P),touches
if __name__=='__main__':
    cands=[]
    rels=[]
    for L in (200,500,1000,2000):
        for j,(k,s,sup) in pickle.load(open('rel_L%d.pkl'%L,'rb')).items(): rels.append((j,s,sup))
    for j,s,sup,r in pickle.load(open('life_found.pkl','rb')): rels.append((j,s,sup))
    cnt=collections.Counter()
    for j,s,sup in rels:
        r=check3(j,s,sup); cnt[r[0]]+=1
        if r[0]=='OK': cands.append((j,s,sup,r[1],r[2]))
    print(cnt)
    for c in cands: print(c[0],rows[c[0]],'s',c[1],'|S|',len(c[2]),'touches',len(c[4]),collections.Counter(t[1] for t in c[4]))
    pickle.dump(cands,open('cands3.pkl','wb'))
