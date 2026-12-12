"""Mix the missing data bit with a quadratic proxy, then resolve it at a later cut.
Original InvSqrt circuit by Syed Asad Ali. See ../NOTICE.
"""
from pathlib import Path
import sys, hashlib, json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'joint'))
from joint import EARLY, SHA, windows, count, sym, factor, add, kickmix, NativeKMB, segment_cost
def to_ops(rows):
 S=set()
 for a,b in rows:add(S,tuple(sorted({a,b}-{36})))
 parts,lin=factor(S)
 out=[]
 for a,b in parts:
  u=next(i for i in a if i not in b)
  v=next(i for i in b if i not in a)
  pre=[f'CX q{i} q{u}' for i in a if i!=u]+[f'CX q{i} q{v}' for i in b if i!=v]
  out+=pre+[f'CCX q{u} q{v} q10']+pre[::-1]
 out +=[f'CX q{m[0]} q10' if m else 'X q10' for m in lin]
 return out,dict(products=parts,linear=lin)
def run():
 assert hashlib.sha256(EARLY.read_bytes()).hexdigest()==SHA
 orig=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()
 s=orig[23:];a=16415;b=17389
 assert not any('q10' in row.split() for row in s[a:17270])
 assert not any('b6100' in row.split() for row in s)
 out=['HMR q10 b6100'];prev=a;W=[]
 for i,h,rows in windows(s):
  if i<a or h>17270:continue
  assert i>=prev
  out+=s[prev:i]
  start=a+len(out)
  out+=[row.replace('q36','q10')for row in rows]
  W.append(dict(parent=[i,h],child=[start,a+len(out)]));prev=h
 assert len(W)==5
 out+=s[prev:17270]
 R,T=json.loads((here/'terms.json').read_text())
 pre,pre_cert=to_ops(R)
 post,post_cert=to_ops(T)
 out+=pre+s[17345:17389]+post+['Z q10 if b6100']+s[17270:17345]
 r=s[:a]+out+s[b:]
 m=kickmix.Circuit('\n'.join(orig[:23]+r)+'\n')
 m.to_file('proxy36.kmb',format='kmb')
 assert str(kickmix.Circuit.from_file('proxy36.kmb')).splitlines()==orig[:23]+r
 A=sym.State();A.apply(s[:a]);C=A.fork()
 A.apply(s[a:b],True);C.apply(out,True)
 for v in (A,C):assert len(v.hmr)==len(set(v.hmr))
 qdiff=[j for j,y in enumerate(A.q)if y!=C.q[j]]
 bdiff={k for k in A.bits.keys()|C.bits.keys() if A.bits.get(k,{})!=C.bits.get(k,{})}
 live=sorted(bdiff.intersection(' '.join(s[b:]).split()))
 assert not live and not qdiff and A.sign==C.sign and A.stack==C.stack==[sym.ONE] and not A.rot and not C.rot,(live,qdiff,list(sym.add(A.sign,C.sign))[:8])
 M=sym.State();M.apply(s[:17270]);f=M.q[10][frozenset()];M.q[10]={};M.apply(pre);z=M.q[10][frozenset()]
 g=0
 for j in [5,11,12,20]:g^=M.q[j][frozenset()]
 assert not ((f^z)&(sym.ALL^g))
 pp=segment_cost(NativeKMB.read(EARLY));qq=segment_cost(NativeKMB.read('proxy36.kmb'))
 for w in W:
  i,h=w['parent'];c,d=w['child']
  w.update(before=pp[h]-pp[i],after=qq[d]-qq[c])
 credit=sum(w['before']-w['after']for w in W)
 st=count('proxy36.kmb')
 st.update(parent_sha=SHA,parent_span=[a,b],child_span=[a,a+len(out)],windows=W,reaction_depth=m.reaction_depth(),proxy=pre_cert,finish=post_cert,credit=credit,
           delta=st['mean_paid']-count(str(EARLY))['mean_paid'],status='RESEARCH_ONLY',
           check=dict(inputs=sym.N,proxy_wrong_but_masked=(z^f).bit_count(),proxy_wrong_unmasked=0,ANF_sign_terms_different=len(sym.add(A.sign,C.sign)),wire_diff=qdiff,live_diff=live,status='PASS'))
 assert st['delta']==len(pre_cert['products'])+len(post_cert['products'])-credit and st['qubits']==36
 print(json.dumps(st,indent=1))
if __name__=='__main__':run()
