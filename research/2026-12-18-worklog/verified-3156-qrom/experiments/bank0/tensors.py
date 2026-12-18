from head import *
def tensor(k):
 q,tr,ph,hist,events=simulate(k,save=True)
 init=getwords(k-1)
 orig=[F]+addr+[init[i*7+5]^init[i*7+6]for i in range(5)] if k else [F]+addr
 B=bs(orig+[t[-1]for t in tr])
 S=[red(B,x)for x in delta(k)];assert not any(e for e,h in S)
 out=mat([r for e,r in S],len(tr)+len(orig))[len(orig):]
 L=[(i,t[1][-1],t[2],t[3],out[i])for i,t in enumerate(tr)if t[1][-1]<46]
 def lo(f):return sum(((f^(f>>(16*i)))&1)<<(i-1)for i in range(1,8))
 w=[(lo(a),lo(b),r)for i,t,a,b,r in L]
 T=[v*sum(1<<(7*i)for i in ids(r))for a,b,r in w for v in (a,b)]
 print(k,'D',rank(delta(k)),'N',len(L),'wt',Counter(rank([a,b])for a,b,r in w),'rkT',rank(T),'rkout',rank([r for a,b,r in w]),'H',rank([col(y,0)for i,t,a,b,r in L for y in(a,b)]))
 return T,w,L
if __name__=='__main__':
 for k in [0,1,5,7,11]:tensor(k)
