from fit import *
H=hh(cut(x0)[0])
Z=from_w(np.load('Z.npy'))
x=procrustes(Z,x0@H)
for eps,n in [(1.e-4,180),(5.e-6,150)]:x=orient(x,eps,n)
save44(x,'init')
for j,(c,eps,n,ridge,a) in enumerate([(1.9e6,2.e-5,180,.005,4.),(5.e5,1.e-5,300,.005,3.),(3.2e5,5.e-6,340,.010,4.),(3.5e5,2.e-6,300,.012,8.),(5.0e5,1.e-6,300,.02,10.),(1.7e6,1.e-6,300,.04,10.),(4.e6,1.e-6,300,.04,10.)]):
    x=runpre(x,c,n,eps,ridge,a)
    save44(x,'path%d'%j)
    np.save('path%d'%j,x)
