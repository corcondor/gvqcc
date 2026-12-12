# 回路全体の書き換え探索の土台：ゲート列の解析、可換判定、打ち消し、HMR直前のCCX置き換え
import sys, itertools
sys.path.insert(0,'/home/claude/e36q')
PAID={'CCX','CSWAP','CCZ'}
DATA={'CX','CCX','CSWAP','X','SWAP'}
DIAG={'Z','CZ','CCZ','Z_POW'}
class G:
    __slots__=('op','q','cond','text','C','T','D','bits_r','bits_w','block','paid')
def parse(rows,H=23):
    items=[]; i=H; depth=0
    while i<len(rows):
        r=rows[i]; op,*a=r.split()
        g=G(); g.text=[r]; g.op=op; g.block=False
        g.q=tuple(int(t[1:]) for t in a if t.startswith('q'))
        g.cond=a[-1] if 'if' in a else None
        g.bits_r=set([g.cond]) if g.cond else set(); g.bits_w=set()
        if op=='PUSH_CONDITION':
            j=i; d=0; txt=[]
            while True:
                rr=rows[j]; txt.append(rr)
                if rr.startswith('PUSH'): d+=1
                if rr.startswith('POP'): d-=1
                j+=1
                if d==0: break
            g.text=txt; g.block=True; g.op='BLOCK'
            qs=set(); br=set(); bw=set()
            for rr in txt:
                o,*b=rr.split()
                qs|={int(t[1:]) for t in b if t.startswith('q')}
                if 'if' in b: br.add(b[-1])
                if o=='HMR': bw.add(b[1])
                if o=='BIT_INVERT': bw.add(b[0])
            g.q=tuple(sorted(qs)); g.C=set(); g.T=set(qs); g.D=set(); g.bits_r=br; g.bits_w=bw
            g.paid=0; items.append(g); i=j; continue
        if op=='HMR': g.C=set(); g.T={g.q[0]}; g.D=set(); g.bits_w={a[1]}
        elif op=='BIT_INVERT': g.C=set(); g.T=set(); g.D=set(); g.bits_w={a[0]}; g.bits_r={a[0]}
        elif op=='NEG': g.C=set(); g.T=set(); g.D=set()
        elif op in DIAG: g.C=set(); g.T=set(); g.D=set(g.q)
        elif op=='CX': g.C={g.q[0]}; g.T={g.q[1]}; g.D=set()
        elif op=='CCX': g.C={g.q[0],g.q[1]}; g.T={g.q[2]}; g.D=set()
        elif op=='X': g.C=set(); g.T={g.q[0]}; g.D=set()
        elif op=='SWAP': g.C=set(); g.T=set(g.q); g.D=set()
        elif op=='CSWAP': g.C={g.q[0]}; g.T={g.q[1],g.q[2]}; g.D=set()
        else: raise Exception(r)
        if g.cond and op in DATA: g.block=True   # 条件付きデータ操作は動かさない
        g.paid=1 if (op in PAID and not g.cond) else 0
        items.append(g); i+=1
    return items
def wires(g): return g.C|g.T|g.D
def sim_small(g,st,idx):
    # st: dict wire->bit ; returns sign
    q=g.q; s=1
    if g.op=='CX':
        if st[q[0]]: st[q[1]]^=1
    elif g.op=='CCX':
        if st[q[0]] and st[q[1]]: st[q[2]]^=1
    elif g.op=='X': st[q[0]]^=1
    elif g.op=='SWAP': st[q[0]],st[q[1]]=st[q[1]],st[q[0]]
    elif g.op=='CSWAP':
        if st[q[0]]: st[q[1]],st[q[2]]=st[q[2]],st[q[1]]
    elif g.op in ('Z','CZ','CCZ'):
        if all(st[w] for w in q): s=-1
    return s
def commute(g,h):
    if g.bits_w & (h.bits_r|h.bits_w) or h.bits_w & (g.bits_r|g.bits_w): return False
    wg,wh=wires(g),wires(h)
    if not (g.T & wh) and not (h.T & wg): return True
    if g.block or h.block or g.op in ('HMR','Z_POW') or h.op in ('HMR','Z_POW'): return False
    U=sorted(wg|wh)
    if len(U)>7: return False
    for bits in range(1<<len(U)):
        s1={w:(bits>>k)&1 for k,w in enumerate(U)}; s2=dict(s1)
        p1=sim_small(g,s1,0)*sim_small(h,s1,0); p2=sim_small(h,s2,0)*sim_small(g,s2,0)
        if s1!=s2 or p1!=p2: return False
    return True
def same(g,h): return g.op==h.op and not g.block and not h.block and g.cond==h.cond and (g.q==h.q or (g.op in('CCX',) and set(g.q[:2])==set(h.q[:2]) and g.q[2]==h.q[2]) or (g.op in ('CZ','CCZ','SWAP') and set(g.q)==set(h.q)) or (g.op=='CSWAP' and g.q[0]==h.q[0] and set(g.q[1:])==set(h.q[1:])))
def cost(items): return sum(g.paid for g in items)
def emit(items,rows,H=23):
    out=list(rows[:H])
    for g in items: out+=g.text
    return out
