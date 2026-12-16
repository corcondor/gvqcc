from pathlib import Path
import hashlib,re,sys
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
v19=Path(sys.argv[1]); v529=Path(sys.argv[2]); out=Path(sys.argv[3])
assert sha(v19)=='c39299f7540aaaceb3ae49e9af62c086eb71a538ff3cf21be939b1cc343f4460'
assert sha(v529.parent/'scale_optimized.inc')=='0dd70c05d52486ab7cf2cc983b405203e77dc96c0a5482649c4f8b661bbfce3c'
src=v19.read_text(); donor=v529.read_text()
pattern=r'^void escale\(.*$'
old=re.findall(pattern,src,re.M); new=re.findall(pattern,donor,re.M)
assert len(old)==len(new)==1
out.write_text(src.replace(old[0],'#include "scale_optimized.inc"\n'+new[0]))
assert sha(out)=='b9a910556b73935eab17b8efe6a955cdd4226afce3fdbc66462429690f4f0c25'
