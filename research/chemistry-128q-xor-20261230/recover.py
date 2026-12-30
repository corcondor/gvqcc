"""Locate ANGLE banks by content, independent of the archive or result label.

Read only user-specified project roots. No network, subprocess submission, or
archive extraction to user paths. Re-check selected families with verify.py.
"""
from collections import defaultdict,Counter
import argparse, hashlib, io, json, os, re, tempfile, zipfile
from pathlib import Path, PurePosixPath
from fractions import Fraction
import numpy as np
import exact

NAMES=[f'angle_k_{i}.kmb' for i in range(15)]
PATT=re.compile(r'^angle_k_(\d+)\.kmb$')
SIZE=64<<20
def digest(b):
    return hashlib.sha256(b).hexdigest()

def table(b):
    with zipfile.ZipFile(io.BytesIO(b)) as a:
        if a.getinfo('angle_words.npy').file_size>2<<20:raise ValueError('oversize angle table')
        w=np.load(io.BytesIO(a.read('angle_words.npy')),allow_pickle=False)
        if w.shape!=(1219,75) or w.dtype.kind not in 'iu' or w.min()<0 or w.max()>=128:
            raise ValueError('not the 1219 x 75 ANGLE format')
        return w.astype('uint8').tobytes()

class Index:
    def __init__(self,cache):
        self.cache=cache
        self.groups=defaultdict(dict)
        self.banks=defaultdict(set)
        self.tables={}
        self.errors=[]
        self.archives=set()
        self.seen=Counter()
    def take(self,loc,name,b):
        if len(b)>SIZE: raise ValueError('large entry')
        p=PATT.fullmatch(name)
        if not p and name!='submission.npz':return
        if p and int(p[1])>=15:return
        self.seen[name]+=1
        h=digest(b)
        if p:
            self.banks[int(p[1])].add(h)
        elif h not in self.tables:
            self.tables[h]=table(b)
        if name in self.groups[loc] and self.groups[loc][name]!=h:raise ValueError('ambiguous duplicate')
        self.groups[loc][name]=h
        f=self.cache/(h+Path(name).suffix)
        if not f.is_file():f.write_bytes(b)
    def archive(self,loc,b,depth):
        key=digest(b)
        if key in self.archives:return
        self.archives.add(key)
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            files=[m for m in z.infolist() if not m.is_dir() and (PurePosixPath(m.filename).name in NAMES+['submission.npz'] or (depth and m.filename.lower().endswith('.zip')))]
            if sum(m.file_size for m in files)>512<<20:raise ValueError('archive expansion limit')
            for m in files:
                try:
                    if m.file_size>SIZE:raise ValueError('large member')
                    path=PurePosixPath(m.filename)
                    if path.name.endswith(('.kmb','.npz')):
                        self.take(loc+'!'+str(path.parent),path.name,z.read(m))
                    else:self.archive(loc+'!'+str(path),z.read(m),depth-1)
                except Exception as err:self.errors.append([loc+'!'+m.filename,str(err)])
    def scan(self,root):
        def candidates():
            if root.is_file():yield root;return
            if not root.is_dir():raise ValueError(f'not found: {root}')
            for d,sub,fs in os.walk(root,followlinks=False,onerror=lambda err:self.errors.append([str(root),str(err)])):
                sub[:]=sorted(s for s in sub if s not in ('.git','.venv','node_modules','__pycache__'))
                for n in sorted(fs):
                    if n in NAMES+['submission.npz'] or n.lower().endswith('.zip'):
                        yield Path(d)/n
        for f in candidates():
            try:
                if f.is_symlink() or not f.is_file():continue
                if f.stat().st_size>(256<<20 if f.suffix.lower()=='.zip' else SIZE):raise ValueError('size limit')
                if f.suffix.lower()=='.zip':self.archive(str(f),f.read_bytes(),3)
                else:self.take(str(f.parent),f.name,f.read_bytes())
            except Exception as err:self.errors.append([str(f),str(err)])
    def solve(self,out,target):
        report={'skips':self.errors,'tables':[],'sources':[],'archive_count':len(self.archives),
                'unique_kmb_per_bank':[len(self.banks[k]) for k in range(15)]}
        for w in sorted(set(self.tables.values()),key=digest):
            compatible={h for h,words in self.tables.items() if words==w}
            matched={}
            for i in range(15):
                for h in sorted(self.banks[i]):
                    try:
                        row=exact.verify_bank(self.cache/(h+'.kmb'),w,i)
                        matched[i,h]=(Fraction(row['paid']),row['depth'],row['ops'],h)
                    except Exception as err:
                        self.errors.append([digest(w)[:12]+':'+str(i)+':'+h,str(err)[:160]])
            def save(z,keys,npz):
                z.mkdir()
                for name,key in zip(NAMES,keys,strict=True):
                    (z/name).write_bytes((self.cache/(key+'.kmb')).read_bytes())
                (z/'submission.npz').write_bytes((self.cache/(npz+'.npz')).read_bytes())
                return exact.digest(z)
            valid={}
            for path,files in sorted(self.groups.items()):
                if files.get('submission.npz') not in compatible:continue
                if not all((k,files.get(n)) in matched for k,n in enumerate(NAMES)):continue
                keys=tuple(files[n] for n in NAMES)
                npz=files['submission.npz']
                valid.setdefault((keys,npz),[]).append(path)
            for (keys,npz),locs in valid.items():
                paid=sum(matched[i,h][0] for i,h in enumerate(keys))
                row=dict(paid=str(paid),table=digest(w),npz=npz,locations=locs,banks=list(keys))
                if paid<=target:
                    dest='found_'+str(len(report['sources']))
                    row['submission_sha256']=save(out/dest,keys,npz)
                    row['folder']=dest
                report['sources'].append(row)
            rates=[sorted(v for (i,h),v in matched.items() if i==j) for j in range(15)]
            summary=dict(table=digest(w),verified=[len(a) for a in rates],complete_families=len(valid))
            if all(rates):
                summary['minima']=[str(a[0][0]) for a in rates]
                paid=sum(a[0][0] for a in rates)
                summary['sum']=str(paid)
                if paid<=target:
                    keys=[a[0][-1] for a in rates]
                    summary['assemblies']=[]
                    for npz in sorted(compatible):
                        name='mix_'+digest(w)[:12]+'_'+npz[:12]
                        try:
                            sha=save(out/name,keys,npz)
                            summary['assemblies'].append(dict(folder=name,submission_sha256=sha))
                        except Exception as err:self.errors.append([npz,str(err)])
            print({k:v for k,v in summary.items() if k!='assemblies'},flush=True)
            report['tables'].append(summary)
        report['sources'].sort(key=lambda r:Fraction(r['paid']))
        (out/'scan.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
        print('unique complete families',len(report['sources']),'skips / mismatches',len(self.errors))
        print('paid distribution',dict(Counter(s['paid'] for s in report['sources'])))
        return report

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('roots',nargs='+',type=Path)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--target',type=Fraction,default=Fraction(3011))
    a=p.parse_args()
    if not __debug__:raise SystemExit('enable assertions')
    if a.out.exists():raise SystemExit('Output must be a fresh directory')
    with tempfile.TemporaryDirectory() as tmp:
        idx=Index(Path(tmp))
        for path in a.roots:idx.scan(path)
        a.out.mkdir(parents=True,exist_ok=False)
        idx.solve(a.out,a.target)
