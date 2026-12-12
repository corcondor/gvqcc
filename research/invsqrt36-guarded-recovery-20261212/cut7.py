"""Conditional q7 early drop. Original InvSqrt builder Syed Asad Ali."""
terms=[(16,), (18,), (21,), (30,), (34,), (35,), (9, 14), (9, 21), (9, 23), (9, 26), (9, 30), (9, 34), (12, 14), (12, 15), (12, 16), (12, 21), (12, 23), (12, 26), (12, 35), (14, 15), (14, 16), (14, 35), (15, 21), (15, 23), (15, 26), (16, 21), (16, 23), (16, 26), (16, 35), (21, 23), (21, 26), (21, 35), (23, 26), (23, 35), (26, 35)]
def patch(r,base=2146):
 assert r[15423]=='CCX q21 q23 q7 if b1359' and r[15531]=='HMR q9 b1380'
 u,v,w=['b'+str(base+i) for i in range(3)]
 assert not set([u,v,w]).intersection(set(' '.join(r).split()))
 out=['PUSH_CONDITION if b1359','BIT_INVERT '+u,'BIT_INVERT '+u+' if b1180','POP_CONDITION','HMR q7 '+v+' if '+u,'PUSH_CONDITION if '+v]
 out+=[('Z ' if len(t)==1 else 'CZ ')+' '.join('q'+str(k) for k in t) for t in terms]
 out+=['POP_CONDITION','BIT_INVERT '+u]+r[15416:15421]+['PUSH_CONDITION if '+u]+r[15421:15424]+['POP_CONDITION']+r[15424:15530]+[r[15530]+' if '+u,r[15531],'BIT_INVERT '+u,'PUSH_CONDITION if '+u,'PUSH_CONDITION if b1380','CX q34 q23','CX q34 q35','CCX q23 q35 q7','CX q34 q35','CX q34 q23','CX q34 q7','CX q23 q7','CX q35 q7','CX q16 q7','CX q21 q7','X q7','POP_CONDITION','BIT_INVERT '+w,'BIT_INVERT '+w+' if b1380','POP_CONDITION','BIT_INVERT '+w]
 for i in range(15532,15591):
  out.append(r[i]+(' if '+w if i in [15556,15568,15569,15584,15586] else ''))
 return r[:15416]+out+r[15591:]
if __name__=='__main__':
 from common import *
 from cost import cost
 hdr=str(kickmix.Circuit.from_file(str(path))).splitlines()[:23]
 l=patch(s);kickmix.Circuit('\n'.join(hdr+l)+'\n').to_file('j.kmb',format='kmb')
 print(cost(read(Path('j.kmb').read_bytes())[2]),flush=True)
