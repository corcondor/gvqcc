from real import *
import pickle
H=(1<<144)-1; R=(1<<30)-1
def build(k):
 fn=here/f'g{k}.pkl'
 if fn.is_file():return pickle.loads(fn.read_bytes())
 tr,hm,e,split,hi0,mix,hh,ll,out,b0,lo,hi,d=partition(k)
 M=tail(k)
 V=[XX(s<<(30*i)for i in ids(u)) for _,x,y,s,a,b in M for u in (x,y)]
 Y=[u for *_,a,b in M for u in (b,a)]
 B=bs(V);assert len(B)==190
 U=orth(V,210)
 D=[None]+[[XX((v>>(30*j))&R for j in ids(i))for v in U]for i in range(1,128)]
 G={}
 for i in range(1,128):
  for j in range(i+1,128):
   if j>(i^j):continue
   E=orth(D[i]+D[j],30)
   if E:G[i,j]=[[red(B,XX(s<<(30*l)for l in ids(b)))[1]for b in(i,j)]for s in E]
 def vh(h):
  v=h&H
  return v if not v&1 else H^v
 K=null([vh(a)for a in Y])
 A=(M,V,Y,G,K,hi0,b0,lo,hi)
 fn.write_bytes(pickle.dumps(A))
 return A
def key(Y):
 B=bs(Y)
 return lambda x: red(B,x)[1]
def work(k):
 M,V,Y,G,K,h0,b0,lo,hi=build(k)
 Z=bs(K)
 print(k,'K',len(K),'counts',Counter(len(E)for E in G.values()),'K singles',sum(not red(Z,1<<j)[0]for j in range(190)))
 print('W-L',Counter(30-rank([XX((v>>(30*j))&R for j in ids(i))for v in orth(V,210)])for i in [1,2,4,8,16,32,64]))
 print('low groups',Counter((a,b)for _,a,b,*_ in M).most_common(6),'spans',[(i,rank([s for _,x,y,s,a,b in M if (i&x).bit_count()%2 or (i&y).bit_count()%2]))for i in [1,2,4,8,16,32,64]])
 print('rank subset',[(j,rank([v for e in G.values() if len(e)>=j for l in e for v in l]))for j in range(1,7)])
 V2=[v for e in G.values()if len(e)>=2 for l in e for v in l]
 df=mat(mat(K,190),len(K))
 B=bs(V2);A=orth(V2,190)
 print('overlap dual and dense groups',len(orth(K+V2,190)),len(orth(A+orth(K,190),190)))
 print('rows',Counter(rank([XX(((v>>30*i)&R)for i in ids(a))for v in V])for a in range(1,128)))
 if k==0:print([hex(s)for _,x,y,s,a,b in M[:10]])
if __name__=='__main__':
 for k in (0,1,5,7,11): work(k)
