"""Reproduce the independent #671 stress and ordinary panels with identical P,N and masks."""
from native import *
import direct_native as orig
def run():
 data=orig.fixtures(128)+orig.stress_fixtures(128)
 qin=np.zeros((897,len(data)),bool)
 qin[:840]=pack([t[0] for t in data]);mask=pack([t[2] for t in data]);ph=np.array([t[3] for t in data],bool)
 out=[]
 for path in map(Path,sys.argv[1:]):
  c=km.Circuit.from_file(str(path),format='kmb')
  for seed in (37,217):
   for i,key in ((0,'ordinary'),(128,'stress')):
    g=slice(i,i+128)
    r=native(c,qin[:,g],mask[:,g],ph[g],seed);r.update(panel=key,kmb=path.name,hash=sha(path))
    print(r,flush=True);out.append(r)
 (D/('stress31.json' if '31.kmb' in sys.argv[-1] else 'stress.json')).write_text(json.dumps(out,indent=1))
if __name__=='__main__':run()
