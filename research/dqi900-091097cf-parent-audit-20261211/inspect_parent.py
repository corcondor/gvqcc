import collections as C, hashlib as H, json as J, re, struct as S, sys, zipfile as Z
CHUNK=8<<20
magic=bytes.fromhex("d750c7d5c329d326e3cc9f6834f2b8bf")
def scan(path,member):
 hs=H.sha256(); opcounts=C.Counter(); reg={}; tagpos=[]; tags=[]; packets=[]; offset=0
 with Z.ZipFile(path) as z, z.open(member) as f:
  def read(n):
   nonlocal offset
   b=f.read(n);assert len(b)==n,(offset,n,len(b))
   hs.update(b);offset+=n;return b
  qbits=C.Counter()
  h=read(104);assert h[:16]==magic
  v,nq,nb,nr,nops,q3,q2,q1,b1,cond,angles,nt,chars=S.unpack_from("<4I9Q",h,16)
  assert v==2 and 0<nq<=900 and nt<=100000
  accepted=bytes([0,128,1,129,16,144,17,145,18,146,19,147,80,208,32,160,33,161,34,162,48,176,49,177,50,178,64,192,65,193,66,194,6,7,135,71,199,23,151])
  opdex=0
  while offset<z.getinfo(member).file_size:
   start=offset;typ,n=S.unpack("<QQ",read(16)); assert typ<=11 and n<=z.getinfo(member).file_size-offset
   if typ==0:
    assert n>=8 and n<(8<<20)
    d=read(n);k,m=S.unpack_from("<II",d); name=d[8:8+k].decode();assert n==8+k+4*m
    a=[x for (x,) in S.iter_unpack("<I",d[8+k:])]
    qu=[x&0x7fffffff for x in a if x>>31];cl=[x for x in a if not x>>31]
    assert name not in reg and all(x<nq for x in qu) and all(x<nb for x in cl)
    reg[name]={"ordered_targets":len(a),"q":qu,"b":cl}
   elif typ==1:
    assert n==nops and opdex==0
    while n>0:
     d=read(min(n,CHUNK));n-=len(d)
     assert not d.translate(None,accepted),'unknown opcode'
     for i in accepted: opcounts[i]+=d.count(bytes((i,)))
     tagpos.extend(opdex+m.start() for m in re.finditer(b'\x06',d))
     opdex+=len(d)
    packets.append((typ,start,start+16,nops))
   elif typ==11:
    assert n==8*(nt+1)+chars and n<(16<<20)
    d=read(n);assert S.unpack_from("<Q",d)[0]==nt
    end=0
    for (k,) in S.iter_unpack("<Q",d[8:8*(nt+1)]):
     assert end<=k<=chars
     tags.append(d[8*(nt+1)+end:8*(nt+1)+k].decode(errors='replace'))
     end=k
    assert end==chars
    packets.append((typ,start,start+16,n))
   else:
    packets.append((typ,start,start+16,n))
    left=n
    while left: left-=len(read(min(CHUNK,left)))
 assert len(reg)==nr and len(tags)==len(tagpos)==nt
 assert opdex==sum(opcounts.values())==nops
 arity=lambda i:(i&0x30)>>4
 cols=lambda pred:sum(c for i,c in opcounts.items() if pred(i))
 assert [q3,q2,q1,b1,cond]==[cols(lambda i:arity(i)==3),cols(lambda i:arity(i)==2),
                     cols(lambda i:arity(i)==1),cols(lambda i:i&64),cols(lambda i:i&128)]
 sizes={t:n for t,_,__,n in packets}; assert len(sizes)==len(packets)
 for t,size in [(1,nops),(2,q3*4),(3,q3*4),(4,q3*4),(5,q2*4),(6,q2*4),(7,q1*4),(8,b1*4),(9,cond*4),(10,angles*16)]:
  assert sizes.get(t,0)==size,(t,size,sizes.get(t))
 return dict(sha=hs.hexdigest(),nq=nq,nb=nb,nops=nops,nr=nr,packets=packets,
  opcounts={hex(k):x for k,x in sorted(opcounts.items()) if x},tags=list(zip(tagpos,tags)),
  named_qs={k:{**r,'b':r['b'][:5],'q':r['q'][:20]} for k,r in reg.items() if r['q'] or not re.search(r'\d',k)},
  minmax_registers=(next(iter(reg)),next(reversed(reg))),length=offset)
if __name__=="__main__":
 d=scan(sys.argv[1],sys.argv[2] if len(sys.argv)>2 else 'dqi.kmb')
 print(J.dumps(d,ensure_ascii=True,separators=(',',':')))
