"""Return all three temporarily added T gates by taking a signed difference of existing q18 snapshots."""
from formal581 import read,sha,km
import sys
PARENT='91b76a8be2cf995661703bcebe381cdfc3e6db6b80506a2623f5545d42f2dc25'
def make(src,dst):
 assert sha(src)==PARENT
 k=['']+read(src)
 assert k[845:850]==['Z_POW q9 1.75','Z_POW q15 0.25','CX q9 q15','Z_POW q15 1.75','CX q9 q15']
 assert k[9667]=='CCX q34 q7 q18'
 a=k[1:845]+k[850:1416]+['Z_POW q18 1.5']+k[1416:9668]+['Z_POW q18 0.5']+k[9668:]
 out=km.Circuit('\n'.join(a)+'\n')
 out.to_file(dst,format='kmb')
 assert read(dst)==a
 print('candidate',sha(dst),len(out),out.operation_statistics().num_toffoli_like,out.num_qubits,out.reaction_depth())
if __name__=='__main__':make(*sys.argv[1:] if len(sys.argv)>1 else ('child581.kmb','child587.kmb'))

