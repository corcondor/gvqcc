"""Necessary tests on the 144+1 dimensional completion in the fixed low frame."""
from zsolve import *
old=bs([v&Y for v in H[:87]])
def pair_defects(d,rows):return sum((dot(r&Y,d)^((r>>144^r>>145)&1))<<i for i,r in enumerate(rows))
def countpairs(z,n):
 return n-((z|(z>>1))&sum(1<<(2*i)for i in range(n))).bit_count()
def profile():
 assert solo(144)==solo(145)==None
 part,N=rel(144,145);assert len(N)==10
 rec=[]
 for w0 in vals(N):
  d=part^w0
  a=pair_defects(d,H[9:87])
  e=pair_defects(d,U[:54])
  b=pair_defects(d,U)
  rec.append((a.bit_count(),(a&-a).bit_length()-1,e.bit_count(),((e&-e).bit_length()-1)//2,countpairs(e,27),countpairs(b,95),d))
 print('Linear pair candidates',len(rec))
 print('Minimum incompatible original high functions among first 78',min(r[0]for r in rec))
 print('Maximum initial unchanged prefix of those high functions',max(r[1]for r in rec))
 print('Minimum incompatible early controls among first 54',min(r[2]for r in rec))
 print('Maximum initial unchanged prefix of mixed gates',max(r[3]for r in rec))
 print('Maximum compatible mixed pairs in first 27',max(r[4]for r in rec))
 print('Maximum compatible mixed pairs in all 95',max(r[5]for r in rec))
 R=json.loads(Path('rank145.json').read_text());H1=H[:9]+R['controls']+R['residual']
 print('Extra rank of original 78 high functions beyond selected new space',rank(H1+H[:87])-145)
 print('Extra rank of early 54 new controls beyond original initial space',rank(H[:87]+R['controls'][:54])-87)
if __name__=='__main__':profile()
