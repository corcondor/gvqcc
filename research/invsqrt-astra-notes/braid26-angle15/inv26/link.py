from tools26 import *
def compact_feed(j,C):
 out=[]
 for v in range(37):
  indices=[i for i,qs in enumerate(C[j])if v in qs]
  s='X q7' if v==36 else f'CX q{v} q7'
  if len(indices)==2 and indices[1]==indices[0]+1 and indices[1]<=8:
   out.append(f'{s} if b{6137+indices[1]}')
  else:out.extend(f'{s} if b{kv[i]}'for i in indices)
 return out
def link(rows):
 C=taps()
 print(C)
 J=L
 out=[]
 for i,l in enumerate(rows):
  if i==rows.index('POP_CONDITION',J[-1])+1:
   z=compact_feed(11,C)
   a,b,c=id3(J[-1])
   z += [f'CX q{a} q7 if b{kv[11]}',f'CX q{b} q7 if b{kv[11]}']
   out+=guard(6137,z+['Z_POW q7 0.25']+z[::-1])
  if i not in J:out.append(l);continue
  k=J.index(i)
  assert rows[i-3]==f'PUSH_CONDITION if b{kv[k]}'
  z=compact_feed(k,C)
  r=z+walk(i)+z[::-1]
  if k<=2:r+=guard(-6137,['BIT_INVERT b6137'])
  if k==2:
   out+=['BIT_INVERT b6136 if b6137']+gate([-6137,2204],['BIT_INVERT b6136'])+gate([-6137,2204,2206,2205,2203,2215],['BIT_INVERT b6136'])
  if k<2:out+=r
  else:
   en=6136 if k==2 else 6137
   out+=guard(en,r)+guard(-en,[l])
 # prepare XOR controls after prior guards are closed
 for k in range(1,9):
  pos=out.index(f'HMR q9 b{kv[k]}')+1
  out[pos:pos]=[f'BIT_INVERT b{6137+k} if b{h}' for h in kv[k-1:k+1]]
 return out
if __name__=='__main__':
 out=link(d)
 save('Link26',out)
 print(e.price('Link26.kmb',math.pi*58803291/2**64/33))
 Path('Link26.diff').write_text('\n'.join(difflib.unified_diff(d[1:],out[1:],'R22','Link26',lineterm='')))
