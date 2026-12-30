"""Independent KickMix test of the input outside the prescribed sequence."""
from pathlib import Path
import sys
import numpy as np, kickmix as km
def test(folder):
    w=np.load(folder/'submission.npz',allow_pickle=False)['angle_words']
    for k in [1,2]:
        init=np.array([64,0,0,0,0])
        a=km.Circuit.from_file(str(folder/f'angle_k_{k}.kmb'))
        expected=init^w[0,5*(k-1):5*k]^w[0,5*k:5*(k+1)]
        sim=km.Simulator(batch_size=64,seed=0,counting_operations=True,debug_print=False)
        sim.use_same_registers_as(a)
        for j in range(5):
            reg=a.register_data[f'word_{j}']
            sim.write_across_shots(reg, np.repeat((((init[j]>>np.arange(7))&1)>0)[:,None],64,axis=1))
        sim.do(a)
        result=np.stack([(1<<np.arange(7))@sim.read_across_shots(a.register_data[f'word_{j}']).astype('int64') for j in range(5)])
        print('bank',k,'address=0','initial',init.tolist(),'expected',expected.tolist(),'observed',result[:,0].tolist(),
              'wrong shots',np.any(result!=expected[:,None],axis=0).sum())
if __name__=='__main__':
    for f in sys.argv[1:]:test(Path(f))
