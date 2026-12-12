from uniform import *
glib=ctypes.CDLL('./group.so')
glib.poss.argtypes=[ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p,ctypes.c_int,ctypes.c_int,ctypes.c_int]
glib.poss.restype=ctypes.c_int
def fwht(x):
 n=1
 while n<len(x):
   y=x.reshape(-1,2*n);l=y[:,:n].copy();r=y[:,n:].copy()
   y[:,:n]=l+r;y[:,n:]=l-r;n*=2
 return x
def check(d,ok,win):
 holes=np.flatnonzero(ok==0).astype('i4')
 w=np.zeros(len(ok),dtype=np.int64);w[holes]=1
 z=(fwht(fwht(w)**2)//len(w)).astype('i4')
 k=len(ok).bit_length()-1
 ans=[]
 for r in win:
   mask=sum(1<<d.index(i) for i in r['dormant'])
   ds=[int(x) for x in holes if int(x)&mask==x]
   t=k-2*(ceil(r['gross_saving'])-1)-1
   left=[x for x in ds if glib.poss(len(holes),holes.ctypes.data,z.ctypes.data,k,x,t)]
   ans.append(dict(first=r['first'],last=r['last'],noncolliding=len(ds),unresolved=len(left),target=t,gross=r['gross_saving'],remaining=left))
 return ans
