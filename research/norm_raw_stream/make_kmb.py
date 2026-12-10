import pathlib,struct,shutil,hashlib,json,sys
g=list(map(int,pathlib.Path('geometry.txt').read_text().split()))
bits,n,*lens=g
assert len(lens)==8
p=pathlib.Path('normraw_889.kmb')
with p.open('wb') as f:
 f.write(bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf'))
 f.write(struct.pack('<4I9Q',2,889,bits,4165,n,lens[0]//4,lens[3]//4,lens[5]//4,lens[6]//4,lens[7]//4,0,0,0))
 for i in range(4165):
  q=i<70;j=i if q else i-70;name=('S' if q else 'E')+str(j)
  b=struct.pack('<2I',len(name),12)+name.encode()+struct.pack('<12I',*[(0x80000000 if q else 0)+12*j+k for k in range(12)])
  f.write(struct.pack('<2Q',0,len(b)));f.write(b)
 for i in range(1,10):
  a=pathlib.Path('plane'+str(i)+'.bin')
  size=[n]+lens
  assert a.stat().st_size==size[i-1],(i,a.stat().st_size,size[i-1])
  f.write(struct.pack('<2Q',i,a.stat().st_size))
  with a.open('rb') as t:shutil.copyfileobj(t,f,1<<22)
 f.write(struct.pack('<2Q',10,0));f.write(struct.pack('<3Q',11,8,0))
with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
print(json.dumps(dict(sha256=h,bytes=p.stat().st_size,qubits=889,static_ops=n,static_paid=lens[0]//4,scope='raw S1..S70 to all 63 norm multiplicity digit parity; research mask semantics; not DQI oracle'),indent=2))
