"""Share prefix carries and replace conditional three-bit phase recomputations.
All instruction offsets refer to early36.kmb, excluding register declarations.
Derived from the InvSqrt circuit by Syed Asad Ali. See the project NOTICE.
"""
from fuse import EARLY, check, count
import hashlib, json
import kickmix
A=[35,16,34,21,18,1,27]
D=[10,33,12,20,8,26,23]
def cx(a,b):return f'CX q{a} q{b}'
def ccx(a,b,c):return f'CCX q{a} q{b} q{c}'
def z(a):return f'Z q{a}'
def cz(a,b):return f'CZ q{a} q{b}'
def when(b,Y):return [f'PUSH_CONDITION if b{b}']+Y+['POP_CONDITION']
def hm(a,b):return f'HMR q{a} b{b}'
def phase(Y,b):return [y+f' if b{b}' for y in Y]
def carry(j,t,p):
 a,d=A[j],D[j]
 return [cx(p,a),ccx(a,d,t),cx(p,a),cx(p,t)]
def step(j,t,p):return ([cx(p,D[j])] if j else [])+carry(j,t,p)+phase([z(t)],340+j)
def erase(j,t,p,b):
 a,d=A[j],D[j]
 return [cx(p,t),hm(t,b)]+phase([cz(a,d),cz(p,d)],b)
def triple(j,p,b):
 # p_j = a_j D_j + (1+D_j)(p + (p+a_{j-1})D_{j-1}).
 a,d=A[j],D[j];u,v=A[j-1],D[j-1]
 return when(b,[cz(a,d),f'X q{d}',cz(p,d),cx(p,u),f'CCZ q{u} q{v} q{d}',cx(p,u),f'X q{d}'])
def patch(s):
 assert s[11500]=='CX q5 q10' and s[11967]=='CX q14 q5'
 # p0 and p1 are computed before splitting on b1180.
 common=step(0,9,5)+step(1,15,9)
 # b1180=0. p6 goes directly into q7. At p4 erasure, p2 remains live.
 no=step(2,30,15)+erase(1,15,9,1185)+erase(0,9,5,1186)
 no+=step(3,9,30)+step(4,15,9)+erase(3,9,30,1189)
 no+=step(5,9,15)+[cx(9,23),cx(9,27)]+phase([z(9),cz(27,23)],346)
 no+=[cx(9,7),'X q7',ccx(27,23,7),cx(9,27)]+erase(5,9,15,1193)
 no+=[hm(15,1194)]+triple(4,30,1194)+[hm(30,1197)]
 no+=when(1197,carry(0,9,5)+carry(1,15,9)+[z(15),cz(34,12),cz(12,15)]+erase(1,15,9,1200)+erase(0,9,5,1201))
 # b1180=1. Keep p6 explicit for the q7 phase. Repair p5 while p3 is live.
 yes=erase(0,9,5,1210)+step(2,9,15)+step(3,30,9)+erase(2,9,15,1213)
 yes+=step(4,9,30)+[hm(15,1215)]+step(5,15,9)+erase(4,9,30,1219)
 yes+=step(6,9,15)+['X q7',cx(9,7),'NEG',z(7),cz(7,9)]+erase(6,9,15,1222)
 yes+=[hm(15,1223)]+triple(5,30,1223)+[hm(30,1226)]
 # b1227 = b1215 OR b1226. Recompute p0 at most once.
 yes+=[f'BIT_INVERT b1227 if b1215',f'BIT_INVERT b1227 if b1226']+when(1215,['BIT_INVERT b1227 if b1226'])
 yes+=when(1227,carry(0,9,5)+phase([z(9),cz(16,33),cz(9,33)],1215)+when(1226,carry(1,15,9)+triple(3,15,1226)+erase(1,15,9,1230))+erase(0,9,5,1231))
 return 11501,11967,common+['BIT_INVERT b1181','BIT_INVERT b1181 if b1180']+when(1181,no)+when(1180,yes)+[cx(a,d) for a,d in zip(A,D)]
if __name__=='__main__':
 assert hashlib.sha256(EARLY.read_bytes()).hexdigest()=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
 orig=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()
 s=orig[23:];a,b,out=patch(s);r=s[:a]+out+s[b:]
 k=kickmix.Circuit('\n'.join(orig[:23]+r)+'\n')
 k.to_file('short.kmb',format='kmb')
 reread=str(kickmix.Circuit.from_file('short.kmb')).splitlines()
 assert reread==orig[:23]+r
 data=count('short.kmb')
 assert data['sha256']=='1e6a79afdddd71d5ed90c3e2b26a51f30ae039f30a18ec0ce8cbc1c85f81be8b'
 data.update(reaction_depth=k.reaction_depth(),equivalence=check(s,reread[23:],11489,b),
             baseline=count(str(EARLY)),baseline_reaction_depth=kickmix.Circuit.from_file(str(EARLY)).reaction_depth(),
             method='Identical prefix, registers and suffix. Full Boolean ANF per HMR destination on the edited interval; all later referenced bits checked.')
 assert data['mean_paid']==data['baseline']['mean_paid']==1422.1875
 print(json.dumps(data,indent=2))
