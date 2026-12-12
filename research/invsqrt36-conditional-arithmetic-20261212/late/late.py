"""Second-window obstruction. Place beside bound.py, search.py and cert.py.
Run g++ -O3 -std=c++17 late.cpp -o late
then python late.py /path/to/rank36.kmb ./late
Original InvSqrt builder Syed Asad Ali. See NOTICE and LICENSE.txt.
"""
import subprocess
import sys
from bound import s,tape,p,sym
s.apply(tape[p:19872])
assert tape[19872]=='HMR q30 b1616'
X=[q.get(frozenset(),0) for q in s.q]+[sym.ALL]
S=X[30]
X[26]^=X[23]
X[20]^=X[24]
X[9]=X[30]=X[23]=X[8]=0
data=b''.join(col.to_bytes(1024,'little') for col in X+[S])
output=subprocess.run([sys.argv[2]],input=data,capture_output=True,check=True).stdout
u,v=map(int,output.split())
print('all wires cubic rank',u,'with S',v)
assert v==u+1
