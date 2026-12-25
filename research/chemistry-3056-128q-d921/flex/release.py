from rectcx import *
def select(path,dest):
 c=km.Circuit.from_file(str(path))
 d,n,h,t=min([(f.reaction_depth(),len(f),i,f)for i,f in enumerate([c]+[opt(c,h)for h in (1,2,3)])])
 if h:t.to_file(str(dest),format='kmb')
 else:shutil.copyfile(path,dest)
 print(path,d,n,h,flush=True)
if __name__=='__main__': select(*sys.argv[1:])
