import numpy as np,json
v=np.load('v.npy')
rng=np.random.default_rng(8881)
idx=np.append(rng.choice(len(v),3000),rng.choice(np.flatnonzero(v>>28&1),500))
tags=[1,27,21,7,9,30,34,13,17]
w=sum(((v>>j)&1)<<i for i,j in enumerate(tags))
idx=np.unique(np.append(idx,np.unique(w,return_index=True)[1]))
json.dump([[int(i)+1,int(v[i])]for i in idx],open('external.json','w'))
print(len(idx))
