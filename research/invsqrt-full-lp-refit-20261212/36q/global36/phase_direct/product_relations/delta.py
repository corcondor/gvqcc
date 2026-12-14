# p_j を、それが線形だった区間の終わり L で（CXだけで）入れ、CCX(j) を消せるか。
# 差分パターン δ を j から L へ逆向きに運び、非線形命令・測定・位相命令に触れないかを見る。
import pickle, kickmix as km, collections
rows=str(km.Circuit.from_file('/home/claude/b1/data/parent.kmb')).splitlines()
hits=pickle.load(open('iv_hits.pkl','rb'))['hits']
def parse(n):
    a=rows[n].split(); return a[0],[int(x[1:]) for x in a if x.startswith('q')],('if' in a)
OK=[]; why=collections.Counter()
for j,h in sorted(hits.items()):
    if h[0]!='lin': continue
    op,qs,_=parse(j)
    if op!='CCX': continue
    pat={qs[2]}; depth=0; res=None
    Ls=sorted(h[1],key=lambda x:-x[1])   # 新しい順
    li=0; n=j-1; blocked=None
    while n>Ls[-1][0]:
        # 線形区間の終わりに着いたら判定
        while li<len(Ls) and n<Ls[li][1]: li+=1
        if li<len(Ls) and Ls[li][0]<=n<=Ls[li][1]:
            OK.append((j,n,sorted(pat))); res=n; break
        o,q,c=parse(n); inpat=[x for x in q if x in pat]
        if o in('PUSH_CONDITION','POP_CONDITION','BIT_INVERT','NEG','APPEND_TO_REGISTER','REGISTER') or not inpat: n-=1; continue
        if o=='CX':
            if q[0] in pat:
                if c: blocked='condCX ctl'; break
                pat^={q[1]}
        elif o=='X': pass
        elif o=='SWAP': a_,b_=q; pat={b_ if x==a_ else a_ if x==b_ else x for x in pat}
        elif o=='CCX':
            if q[0] in pat or q[1] in pat: blocked='CCX ctl'; break
        elif o=='CSWAP':
            if q[0] in pat or ((q[1] in pat)!=(q[2] in pat)): blocked='CSWAP'; break
        elif o=='HMR': blocked='HMR'; break
        elif o=='Z': pass
        else: blocked=o; break
        n-=1
    if res is None: why[blocked or 'none']+=1
print('feasible',len(OK),'blocked reasons',why)
for x in OK: print(x, rows[x[0]])
pickle.dump(OK,open('delta_ok.pkl','wb'))
