import numpy as np
from dfthcsos.verify import load_inputs
z=load_inputs('base.npz'); ref=z.ref; S=z.S
N=76; i,j=np.tril_indices(N); s=np.where(i==j,1.,np.sqrt(2.))
T=ref['tei'][i[:,None],j[:,None],i[None,:],j[None,:]]*s[:,None]*s[None,:]
sv=S[i,j]*s;iv=(i==j)*1.
T+=.5*(sv[:,None]*iv[None,:]+iv[:,None]*sv[None,:])
H=ref['oei']-.5*np.einsum('prrq->pq',ref['tei'])-.5*ref['electrons']*S+z.beta_1*np.eye(N)
np.savez('target.npz',T=T,H=H)
from pathlib import Path
if Path('inputs/FeMoCo_route1_objective.npz').exists():
 F=np.load('inputs/FeMoCo_route1_objective.npz')
 print('Optional cache check',np.linalg.norm(T-F['T_pack']),np.linalg.norm(H-F['h1_base']))
