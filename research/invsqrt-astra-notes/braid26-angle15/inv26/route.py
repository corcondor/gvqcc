from tools26 import *
def synth(rows):
 C=taps()
 J=L[:11]
 out=[]
 for i,l in enumerate(rows):
  if i==rows.index('POP_CONDITION',J[-1])+1:
   # q7 is still empty and the last CCZ branch has closed
   assert rows[i-1]=='POP_CONDITION',rows[i-4:i+1]
   z=feed(10,C)
   a,b,c=id3(J[-1])
   z += [f'CX q{a} q7 if b6136',f'CX q{b} q7 if b6136']
   out+=z+['Z_POW q7 0.25 if b6137']+z[::-1]
  if i not in J:out.append(l);continue
  idx=J.index(i)
  assert rows[i-3]==f'PUSH_CONDITION if b{kv[idx]}'
  z=feed(idx,C)
  r=z+walk(i)+z[::-1]+guard(-6137,['BIT_INVERT b6137'])
  if i==J[-1]:
   out+=gate(kv[:3],['BIT_INVERT b6136'])+gate([kv[0],kv[1],-kv[2]]+kv[3:6],['BIT_INVERT b6136'])
   out+=guard(6136,r)+guard(-6136,[l])
  else:out+=r
 return out
if __name__=='__main__':
 out=synth(d)
 save('Route26',out)
 print(e.price('Route26.kmb',math.pi*58803291/2**64/33))
 Path('Route26.diff').write_text('\n'.join(difflib.unified_diff(d[1:],out[1:],'R22','Route26',lineterm='')))
