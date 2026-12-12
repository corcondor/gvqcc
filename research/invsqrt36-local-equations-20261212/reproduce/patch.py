"""36Q local phase-sharing solution. Original circuit builder Syed Asad Ali. See NOTICE."""
import hashlib,kickmix
from pathlib import Path
def patch(raw):
 assert raw[23873]=='HMR q22 b1384' and raw[23945]=='HMR q30 b1387' and raw[24235]=='CCX q13 q24 q22'
 op='''CX q14 q13
X q13
CCX q13 q24 q35
Z q35 if b291
X q13
CX q14 q13
CX q35 q30
X q30
CX q35 q34
X q34
Z q34 if b291
CCX q30 q34 q22
CX q7 q22
CX q30 q14
CX q34 q14
CX q35 q14
CCX q22 q14 q27
CX q35 q14
CX q34 q14
CX q30 q14
CX q7 q22
CX q35 q22
CX q35 q27
HMR q35 b1777
CX q14 q13
X q13
CZ q13 q24 if b1777
X q13
CX q14 q13
CX q27 q22
CX q7 q22
CCX q22 q6 q35
CX q7 q22
CX q30 q27
CX q34 q27
CCX q22 q27 q35
CX q34 q27
CX q30 q27
CX q27 q22
Z q35 if b291
HMR q27 b1385
CZ q7 q14 if b1385
CZ q7 q30 if b1385
CZ q7 q34 if b1385
CZ q22 q13 if b1385
CZ q22 q14 if b1385
HMR q22 b1778
CZ q30 q34 if b1778
CX q14 q13
X q13
CZ q13 q24 if b1778
X q13
CX q14 q13
SWAP q22 q35'''.splitlines()
 phi=['CZ q7 q22 if b1385']
 return raw[:23874]+op+raw[23945:24235]+phi+[raw[24235]]+phi+raw[24236:]
if __name__=='__main__':
 assert hashlib.sha256(Path('start.kmb').read_bytes()).hexdigest()=='8f175a39e4dfb50980a8b133b84bb34f2a8f9d7cbabead2999ed9b9b56358407'
 raw=str(kickmix.Circuit.from_file('start.kmb')).splitlines()
 kickmix.Circuit('\n'.join(patch(raw))+'\n').to_file('win.kmb',format='kmb')
