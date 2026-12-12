"""Direct comparison of joined.kmb and path36 across the whole splice."""
import sym,kickmix
def read(p):return str(kickmix.Circuit.from_file(p)).splitlines()
p,j=map(read,['path36.kmb','joined.kmb'])
lo=23+19596
hi=23+21505
end=hi+220
assert p[:lo]==j[:lo] and p[hi:]==j[end:]
assert p[23+20116:23+21338]==j[23+20324:23+21546]
s=sym.State();s.apply(p[23:lo])
a,b=s.fork(),s.fork()
for z,ops in ((a,p[lo:hi]),(b,j[lo:end])):
 z.apply(ops,True)
 print('rows',len(ops),'HMR labels',len(z.hmr),'distinct',len(set(z.hmr)), 'sign terms',len(z.sign),'rotations',len(z.rot))
 assert len(z.hmr)==len(set(z.hmr))
print('data differences',[i for i in range(36) if a.q[i]!=b.q[i]])
print('sign differences',len(sym.add(a.sign,b.sign)))
diff={k for k in a.bits.keys()|b.bits.keys() if a.bits.get(k)!=b.bits.get(k)}
print('unused classical differences',sorted(diff))
assert not set(' '.join(p[hi:]).split())&diff
assert a.q==b.q and a.sign==b.sign and a.stack==b.stack and a.rot==b.rot
print('PASS',sym.N,'all measurement assignments')
