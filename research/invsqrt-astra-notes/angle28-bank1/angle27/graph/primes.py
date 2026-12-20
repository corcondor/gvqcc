from lift import *
for rec in json.load(open('products.json')):
 f=rec['source'];T=[(1<<160)-1]+[small(x)for x in addr[:4]+addr[7:]]+[small(getwords(0)[i]^getwords(0)[i-1]) for i in range(6,35,7)]+[int(z,16)for pc,u,v,z in rec['record']]
 A=bits(T).astype(np.int64)
 print(rec['paid'],[rankp(A,p)for p in [2,3,5,7,11,13,17,31,97,257,65537]],flush=True)
