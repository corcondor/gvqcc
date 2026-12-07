"""The original header declares 900, but the expander proves max used wire=895."""
import struct
from pathlib import Path
p=Path('original_896_native.kmb')
with p.open('r+b') as f:
 f.seek(20); assert struct.unpack('<I',f.read(4))[0]==900
 f.seek(20);f.write(struct.pack('<I',896))
b=Path('fixtures_quot.bin').read_bytes();size=(900+51239+2)*8
assert len(b)==2*size
with open('fixtures_896.bin','wb') as f:
 for i in range(2):
  a=b[i*size:(i+1)*size];assert not any(a[896*8:900*8]);f.write(a[:896*8]+a[900*8:])
