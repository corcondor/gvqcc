from need0 import *
def audit(k=83,folder='win'):
 import contextlib,io
 with contextlib.redirect_stdout(io.StringIO()):T,A,D,ab,mix,need=derive(folder)
 assert rank(A)==232 and ab.bit_count()==126 and rank(word(0))==35
 assert rank([v for i in mix for v in D[i]])==126
 ords=list(ids(ab));early=[u for u in ords if need[u].bit_count()<k]
 stats=Counter(); allowed=[]
 def visit(M,U):
  n=M.bit_count(); m=U.bit_count()
  if n>k or n+m<k:return
  if n==k:
   future=ab^M
   C=[i for i in mix if need[i]&future]
   r=rank([z for j in list(ids(future))+C for z in D[j]]+[1<<i for i in ids(future)])
   last=[l for l in ids(M) if all(not(need[i]>>l&1) for i in ids(M))]
   def now(l):
    E=C+[j for j in mix if need[j]>>l&1]
    return 46+rank([z for j in list(ids(future))+E for z in D[j]]+[1<<i for i in ids(future)])-(126-k)
   q=min(map(now,last));stats[q]+=1
   if q<=128:allowed.append((M,len(C),q))
   return
  i=U.bit_length()-1; t=U^(1<<i)
  visit(M,t);S=(1<<i)|need[i]
  if not S&~(M|U):visit(M|S,t&~S)
 visit(0,sum(1<<i for i in early))
 return dict(k=k,eligible=len(early),width_counts=dict(stats),survive=len(allowed),first=allowed[:3])
if __name__=='__main__':print(json.dumps([audit(i)for i in range(83,91)],indent=2))
