"""Restart the variable-gap optimization directly from the verified A3."""
import variable as var
from fit import *
import sys
var.target=3.914898005

def main(idx):
    x,d=x0,np.zeros(len(D))
    grid=[
      [(240,2.e-6,.004,7,2.1,.01994),(300,8.e-7,.003,7,2.3,.019963),(300,4.e-7,.003,9,2.1,.019974)],
      [(240,4.e-6,.001,8,3.5,.02016),(300,1.e-6,.003,5,2.8,.02036),(300,1.e-6,.002,6,3.0,.02060)],
    ]
    for j,(n,eps,ridge,astep,dstep,goal) in enumerate(grid[idx]):
        x,d=var.improve(x,d,n,eps,ridge=ridge,astep=astep,dstep=dstep,penalty=5e6,goal=goal)
        print('updated',idx,j,evaluate(x)[4],flush=True)
        save44(x,f'branch{idx}_{j}')
        np.savez(f'seed{idx}_{j}',x=x,d=d)


if __name__=='__main__':
    main(int(sys.argv[1]))
