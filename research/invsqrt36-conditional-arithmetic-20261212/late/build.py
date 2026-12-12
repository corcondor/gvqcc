"""Build the signed carry rewrite. Original builder Syed Asad Ali. See NOTICE."""
from cert import read
import kickmix,sys
L=[(8, 8), (12, 12), (5, 8), (5, 12), (6, 8), (6, 9), (6, 10), (6, 20), (6, 33), (8, 10), (8, 12), (9, 11), (10, 11), (10, 12), (11, 12), (11, 20), (11, 33)]
D=[(5, 5), (11, 11), (12, 12), (33, 33), (36, 36), (5, 6), (5, 33), (6, 10), (10, 11), (11, 33)]
T=[(24, 24), (36, 36), (5, 10), (5, 33), (6, 12), (6, 24), (6, 25), (6, 35), (7, 12), (7, 25), (7, 35), (10, 33), (11, 12), (11, 24), (11, 25), (11, 35), (12, 20), (12, 24), (12, 26), (20, 24), (20, 25), (20, 35), (24, 25), (24, 30), (24, 35), (25, 26), (26, 35)]
K=[(24, 24), (6, 12), (6, 33), (10, 23), (10, 25), (10, 31), (10, 35), (11, 12), (11, 20), (11, 23), (12, 23), (12, 25), (12, 26), (20, 23), (20, 33), (26, 33), (31, 33), (33, 35)]
def gates(e):
 return [f'CZ q{i} q{j}' if i!=j else f'Z q{i}' if i!=36 else 'NEG' for i,j in e]
def build(parent,child):
 raw=read(parent)
 def seg(s,e):return raw[s-71:e-71]
 ab=['CX q5 q9','CX q20 q9','CX q9 q8','CX q11 q8','CX q12 q8']
 head=ab+['CCX q9 q8 q14',*reversed(ab),'CX q8 q14','CX q11 q14']+seg(19580,19593)+seg(19597,19615)
 patch1=['CX q14 q20','HMR q14 b1987','PUSH_CONDITION if b1987',*gates(L),'POP_CONDITION','HMR q8 b2011','PUSH_CONDITION if b2011',*gates(D),'POP_CONDITION','CX q5 q9','CX q11 q9','CX q12 q9','CX q20 q9','CX q33 q9','Z q9 if b76','HMR q9 b2010','PUSH_CONDITION if b2010',*gates(T),'POP_CONDITION','SWAP q30 q23','SWAP q7 q8']
 patch2=['HMR q15 b1613','PUSH_CONDITION if b1613','Z q23','CZ q23 q25','CZ q35 q25','POP_CONDITION','HMR q23 b1985','Z q8 if b1985','CZ q26 q24 if b1985','CX q8 q26','CX q26 q24','CX q35 q25','X q12']
 patch3=['SWAP q8 q7']
 cc=[]
 for p,seq in [(31,[5,6,10,11,20,23,24,25,35]),(26,[12,20,24,5,6,11,25]),(10,[6,12,20,24,33,5,11,36])]:
  cc += [f'CX q{i} q{p}' if i!=36 else f'X q{p}' for i in seq]
 patch4=['HMR q7 b1986','PUSH_CONDITION if b1986',*gates(K),*cc,'CCZ q26 q10 q31',*reversed(cc),'POP_CONDITION']
 adder1=seg(19636,19656)+['SWAP q14 q9']+seg(19659,19704)+['SWAP q30 q9']+seg(19706,19722)+['CX q15 q30','HMR q30 b1989','CZ q16 q31 if b1989']+seg(19727,19729)
 adder2=seg(19850,19870)+['SWAP q15 q9']+seg(19873,19918)+['SWAP q14 q9']+seg(19920,19936)+['CX q30 q14','HMR q14 b2001','CZ q16 q22 if b2001']+seg(19941,19974)
 middle=[row for row in seg(19781,19791)+seg(19793,19794)+seg(19797,19809) if 'q9' not in row]
 mix=['CX q10 q8','CX q20 q8','CX q26 q8','CX q31 q8','CX q33 q12']
 patch5=['HMR q24 b2009']+seg(19981,19982)+seg(19983,20012)+['PUSH_CONDITION if b2009',*mix,'CZ q6 q12','CZ q6 q8','CZ q8 q12','Z q8','Z q6','NEG','Z q33','CCZ q6 q8 q12',*reversed(mix),'POP_CONDITION']
 lines=seg(71,19573)+head+patch1+adder1+patch2+middle+patch3+seg(19809,19850)+patch4+adder2+patch5+raw[20026-71:]
 lines=str(kickmix.Circuit.from_file(str(parent))).splitlines()[:23]+lines
 kickmix.Circuit('\n'.join(lines)+'\n').to_file(str(child),format='kmb')
if __name__=='__main__':build(sys.argv[1],sys.argv[2])
