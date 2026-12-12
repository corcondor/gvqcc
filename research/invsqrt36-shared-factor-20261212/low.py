from theorem import *
def read():
 raw=Path('plane.in').read_text().splitlines()
 n,k=map(int,raw[0].split())
 rows=[sum(int(a)<<(64*i) for i,a in enumerate(line.split())) for line in raw[1:]]
 return rows[:n],rows[n:n+k],*rows[n+k:]
def test():
 X,K,A,U,F,t=read()
 W,r,y,p,s,a,e,j,G,q23,q4=X
 L=coset(0,X[1:])
 c=t^A^s;d=c^e
 T=(c&d&(A^p))^(A&(W^y))
 for m in (128,160,256,288):
  u=U^(e&L[m]);B=X+[u]
  # exact factor code
  l=xorlist(B,vec(2388 if m&32 else 2324));v=(A^e^s)&l
  print('check',m,'change',(U^u).bit_count(),l.bit_count())
  for xx,more in [(B+[F],[T]),(B+[F],[]),(X+[F],[])]:
   I=[(i,j) for i in range(len(xx))for j in range(i,len(xx))]
   S=mat(quad(xx)+more)[0];z=solve(S,v)
   print('v',z and [I[h] if h<len(I) else 'T' for h in vec(z)])
  Y=B+[v];S,J=mat(quad(Y));z=solve(S,F)
  print('F',z!=None,len(J))
  import subprocess
  I=[(i,j)for i in range(len(Y))for j in range(i,len(Y))]
  def polar(z):
   b=[0]*len(Y)
   for k in vec(z):
    i,j=I[k]
    if i and i!=j:b[i]^=1<<j;b[j]^=1<<i
   return " ".join(map(str,b))
  data=f"{len(Y)} {len(J)}\n"+"\n".join(map(polar,[z]+J))+"\n"
  rank,mask=map(int,subprocess.check_output([__import__("sys").argv[1]],input=data,text=True).split())
  print("rank",rank,[I[i] for i in vec(z^xorlist(J,vec(mask)))])
if __name__=='__main__':test()
