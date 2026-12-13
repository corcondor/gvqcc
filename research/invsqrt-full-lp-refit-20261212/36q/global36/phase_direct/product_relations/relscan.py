# 窓の始点 s の線と、窓内で先に作った積の線形結合で、後の積が書けるか（関係 p_j = A(s) + Σ p_i）
import pickle, sys, collections
D=pickle.load(open(sys.argv[1],'rb')); NS=D['NS']; G=D['G']; S=D['S']; paid=D['paid']; ONES=(1<<NS)-1
L=int(sys.argv[2])
prod={n:G[n][0]&G[n][1] for n in paid}
best={}   # j -> (support size, s, support list)
starts=sorted(S)
for s in starts:
    win=[n for n in paid if s<=n<s+L]
    if not win: continue
    piv={}  # pivot -> (vec, combo set as int over local idx)
    names=[]
    def add(v,tag):
        c=1<<len(names); names.append(tag)
        while v:
            p=v.bit_length()-1
            if p in piv: bv,bc=piv[p]; v^=bv; c^=bc
            else: piv[p]=(v,c); return None
        return c
    add(ONES,'1')
    for i,v in enumerate(S[s]):
        if v and v!=ONES: add(v,'w')
    for j in win:
        c=add(prod[j],j)
        if c is not None:
            sup=[names[k] for k in range(len(names)) if c>>k&1 and isinstance(names[k],int) and names[k]!=j]
            k=len(sup)
            if j not in best or k<best[j][0]: best[j]=(k,s,sup)
cnt=collections.Counter(v[0] for v in best.values())
print('L',L,'gates with a relation',len(best),'by #other products in relation:',sorted(cnt.items()))
pickle.dump(best,open('rel_L%d.pkl'%L,'wb'))
