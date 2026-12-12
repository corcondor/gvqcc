from proto import *
ix=[5,6,10,11,12,20,24,25,26,31,33,35,8,23,15,7,9,30,14,2,16,22,34,32,0,21,1,3,4,19,18,27]
points=[19596,19641,19712,19812,19873,19943,20031,20062,20116,20124]
def record(n=N):
 data={}
 for i,gt,w,j,c,q,t,b,stack in replay(n,allzero=True):
  z=i-24
  if z in points:
   data[z]=[q[k] if k in ix[:19]+[36] else 0 for k in range(37)]
  if z==points[-1]:break
 return data
def compact(data,n):
 L=list(set(v for row in data.values() for v in row))
 parts=[0];colmap={}
 for i,u in enumerate(L):
  if i%20==0:
   parts.append(np.zeros(n,dtype='u4'))
  parts[-1]|=to_np([u],n)[0].astype('u4')<<(i%20)
 parts.pop(0)
 _,ind,cnt=np.unique(np.array(parts).T,axis=0,return_index=True,return_counts=True)
 print('rows',len(ind),flush=True)
 for u in L:colmap[u]=to_np([u],n)[0,ind]
 return np.array([[colmap[u] for u in row]for row in data.values()]),cnt,ind
if __name__=='__main__':
 arr,cnt,ind=compact(record(),N)
 np.savez(__import__('os').environ.get('LOW_NPZ','low.npz'),arr=arr,cnt=cnt,ind=ind)
