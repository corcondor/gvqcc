from upstream import *
from functools import lru_cache
F=(512,273,128,64,34,8,4)
G=(512,273,128,64,40,4,2)
def control():
 t=341
 for i in range(19756,19919):
    word=s[i].split()
    if word[0]=='CX' and word[2]=='q23':t^=raw[int(word[1][1:])]
    if word[0] in ('CCX','CSWAP'):yield i,t
@lru_cache(None)
def sets():
 st=sym.State();st.apply(s[:19784])
 def data(q):
    w=st.q[q].get(frozenset(),0);assert len(st.q[q])<=1
    return np.unpackbits(np.frombuffer(w.to_bytes((sym.N+7)//8,'little'),'u1'),bitorder='little')[:sym.N]
 return [[sorted(set(map(int,(data(a)+2*data(b))[4**i-1:4**(i+1)-1])))for i in range(11)]for a,b in [(0,22),(3,32)]]
def pair(k,w):
 a=w&1;b=w>>1
 return [a+2*b,b+a*2,(a^b)+2*b,a+2*(a^b),(a^b)+2*a,b+2*(a^b)][k]
def act(p,w):
 for i,k in enumerate(p):
    if k:w=pair(k,w)
 return w
def solution(care,gate,V):
 opts=span([2047]+[tolev(w) for w in V])
 def good(sv):return all(((sv>>i)&1)==0 for i in [])
 tgt=[[act([k if (tolev(gate[j])>>i)&1 else 0 for j,k in enumerate([3,2,1])],x) for x in domain] for i,domain in enumerate(care)]
 for p in product([1,2,3],repeat=3):
    # Free final GL. Move final unconditional map to left by conjugation or using output shift
    if p[0]==p[1] or p[1]==p[2]:continue
    for k in range(6):
      D=[[v for v in range(8) if [pair(k,act([a if v>>j&1 else 0 for j,a in enumerate(p)],x))for x in domain]==tg] for domain,tg in zip(care,tgt)]
      if not all(D):continue
      def search(j,d,ans):
        if j==3:return ans
        poss=[[v>>j&1 for v in row]for row in d]
        poss0=sum(1<<i for i,z in enumerate(poss)if 0 not in z);poss1=sum(1<<i for i,z in enumerate(poss)if 1 not in z)
        for x in opts:
            if (x&poss0)!=poss0 or x&poss1:continue
            a=search(j+1,[[v for v in row if (v>>j^x>>i)&1==0] for i,row in enumerate(d)],ans+[x])
            if a:return a
      ans=search(0,D,[])
      if ans:return p,k,ans
if __name__=='__main__':
 a=list(control());print(a,flush=True)
 print(sets())
 for V in [F,G,(512,*A0),*list(families().keys())]:
    print(V,solution(sets()[0],[x for i,x in a[8:11]],V),solution(sets()[1],[x for i,x in a[11:14]],V))
