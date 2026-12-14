import sys; sys.path.insert(0,'.'); import sim2
rows=sim2.load('/home/claude/b1/data/parent.kmb')
xs=sim2.sample(3000,seed=11); NS=len(xs); ONES=(1<<NS)-1; print('samples',NS)
T=[int(t) for t in sys.argv[1].split(',')] if __name__=='__main__' else []; TGT=int(sys.argv[2]) if __name__=='__main__' else 0
snap={}
def rec(n,q,b):
    if n in T: snap[n]=list(q)
if T: sim2.run(rows,xs,rec,stop=max(T)+1)
def solve(cols,target):
    piv={}
    for i,c in enumerate(cols):
        v=c; m=1<<i
        while v:
            p=v.bit_length()-1
            if p in piv: bv,bm=piv[p]; v^=bv; m^=bm
            else: piv[p]=(v,m); break
    v=target; m=0
    while v:
        p=v.bit_length()-1
        if p not in piv: return None,len(piv)
        bv,bm=piv[p]; v^=bv; m^=bm
    return m,len(piv)
def main():
  pass
for t in (T if __name__=="__main__" else []):
    q=snap[t]; tgt=q[TGT]; others=[i for i in range(36) if i!=TGT and q[i] not in (0,ONES)]
    cols=[ONES]+[q[i] for i in others]; names=['1']+['q%d'%i for i in others]
    m,r=solve(cols,tgt); print(t,'deg1','YES' if m is not None else 'no','rank',r,'live',len(others),flush=True)
    if m is not None: continue
    for a in range(len(others)):
        for b in range(a+1,len(others)):
            cols.append(q[others[a]]&q[others[b]]); names.append('q%d*q%d'%(others[a],others[b]))
    m,r=solve(cols,tgt)
    if m is None: print(t,'deg2 no, rank',r,flush=True)
    else:
        terms=[names[i] for i in range(len(names)) if m>>i&1]
        print(t,'deg2 YES',sum('*' in x for x in terms),' + '.join(terms),flush=True)
