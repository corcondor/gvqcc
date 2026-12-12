# 条件付き3次修正CCZを、後にある無条件Toffoli(CCX/CCZ)へ吸収できるかを調べる
# 各ワイヤの値を「変数のアフィン形式」(int bitmask) で追跡する。bit0=定数1, bit1..22=入力x, 以降=CCX等で生まれた新変数
import kickmix as km, json, sys, collections
KMB=sys.argv[1]; W=sys.argv[2]
rows=str(km.Circuit.from_file(KMB)).splitlines(); H=23
w=json.load(open(W))['w']
NQ=36
nv=[23]
defs={}; memo={}
def fresh(d=None):
    v=nv[0]; nv[0]+=1
    if d: defs[v]=d
    return 1<<v
def ccx(A,B,T):
    key=(min(A,B),max(A,B))
    t=T
    while t:
        lo=t&-t; v=lo.bit_length()-1; t^=lo
        d=defs.get(v)
        if d and (d[1],d[2])==key: return T^lo^d[0]
    k=(T,)+key
    if k not in memo: memo[k]=fresh((T,)+key)
    return memo[k]
f=[0]*NQ
for i in range(22): f[i]=1<<(i+1)
stack=[]   # (saved state, cond bit)
condstack=[]
bitpos={}  # bit -> line of HMR
fix=[]; gates=[]
def q(t): return int(t[1:])
for n in range(H,len(rows)):
    op,*a=rows[n].split()
    cond=a[-1] if 'if' in a else None
    qs=[q(t) for t in a if t.startswith('q')]
    wt=w[n-H]
    if op=='PUSH_CONDITION':
        stack.append(f[:]); condstack.append(cond); continue
    if op=='POP_CONDITION':
        old=stack.pop(); condstack.pop()
        for i in range(NQ):
            if old[i]!=f[i]: f[i]=fresh()   # 条件付きで変わったワイヤは不透明
        continue
    conds=condstack+([cond] if cond else [])
    if op=='HMR':
        if conds: f[qs[0]]=fresh()
        else: f[qs[0]]=0
        bitpos.setdefault(a[1],n); continue
    if op in('BIT_INVERT','NEG','Z','CZ','Z_POW','APPEND_TO_REGISTER','REGISTER'):
        continue
    if op=='CCZ':
        F=tuple(f[i] for i in qs)
        if conds: fix.append((n,F,tuple(conds),wt,qs))
        else: gates.append((n,'CCZ',qs,F,f[:]))
        continue
    if cond:   # 単独行の条件付きデータゲート
        if op in('CX','X','CCX'): f[qs[-1]]=fresh(); continue
        if op in('SWAP','CSWAP'): f[qs[-1]]=fresh(); f[qs[-2]]=fresh(); continue
    if op=='X': f[qs[0]]^=1
    elif op=='CX': f[qs[1]]^=f[qs[0]]
    elif op=='SWAP': f[qs[0]],f[qs[1]]=f[qs[1]],f[qs[0]]
    elif op=='CCX':
        if not condstack: gates.append((n,'CCX',qs,tuple(f[i] for i in qs),f[:]))
        f[qs[2]]=ccx(f[qs[0]],f[qs[1]],f[qs[2]])
    elif op=='CSWAP':
        if not condstack: gates.append((n,'CSWAP',qs,tuple(f[i] for i in qs),f[:]))
        c,x,y=(f[i] for i in qs); D=x^y
        nx=ccx(c,D,x); f[qs[1]]=nx; f[qs[2]]=y^x^nx
    else: raise Exception(rows[n])
print('vars',nv[0],'fixups',len(fix),'sum w',round(sum(x[3] for x in fix),3),'uncond gates',len(gates))
def inspan(L,vecs):
    # Lがvecs(と定数1)の線形結合か。返り値: 使うインデックス集合 or None
    basis=[]  # (pivot, vec, combo)
    for idx,v in vecs:
        c=1<<idx
        for p,bv,bc in basis:
            if v>>p&1: v^=bv; c^=bc
        if v:
            p=v.bit_length()-1; basis.append((p,v,c))
    c=0; v=L&~1
    for p,bv,bc in sorted(basis,reverse=True):
        if v>>p&1: v^=bv; c^=bc
    if v: return None
    return c
res=[]
for (n,F,conds,wt,fq) in fix:
    last=max(bitpos.get(b,10**9) for b in conds)
    best=None
    for (m,kind,gq,G,st) in gates:
        if m<=last or m<=0: continue
        if kind=='CSWAP': continue
        for k in range(3):
            pair=[F[i] for i in range(3) if i!=k]; L=F[k]
            gl=list(G)
            if kind=='CCX':
                if sorted(pair)!=sorted(gl[:2]): continue
                tw=gq[2]; avail=[(i,st[i]) for i in range(NQ) if i!=tw]
                c=inspan(L,avail)
                if c is None: continue
                sup=[i for i in range(NQ) if c>>i&1]
                if set(sup)<=set(gq[:2]): best=(m,kind,k,'quad'); break
                if not [s for s in sup if s not in gq]: continue
                best=(m,kind,k,sup); break
            else:
                for t in range(3):
                    oth=[gl[i] for i in range(3) if i!=t]
                    if sorted(pair)!=sorted(oth): continue
                    avail=[(i,st[i]) for i in range(NQ) if i!=gq[t]]
                    c=inspan(L,avail)
                    if c is None: continue
                    best=(m,kind,k,t); break
                if best: break
        if best: break
    res.append((n,wt,best))
    print(n,rows[n],conds,round(wt,3),'->',best and (best[0],rows[best[0]],best[1:]))
print('absorbable weight',round(sum(wt for n,wt,b in res if b),3))
