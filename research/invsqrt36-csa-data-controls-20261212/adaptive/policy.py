from solve import *
M=set()
def display(U,d):
 if (U,d)in M:return
 M.add((U,d))
 cost,a=get(U,d)
 print(U,d,cost,a)
 if a[0]=='hmr':
  display(U[1:],a[2]);display(U[1:],a[3])
 elif a[0]=='fix':display(U,a[2])
 elif a[0]=='add':
  print('factor',extensions(U)[a[1]])
  display(rref(U+(a[1],)),a[2])
if __name__=='__main__':display((385,2,4,168,144,64),0)
