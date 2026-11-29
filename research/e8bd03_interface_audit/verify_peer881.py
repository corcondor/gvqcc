"""Strictly replay the two proof files in the six-commit public peer update."""
import argparse,hashlib,json,re,subprocess,zipfile
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def main():
    p=argparse.ArgumentParser();p.add_argument('--lean',required=True);a=p.parse_args()
    base=ROOT/'evidence/parallel-v110-881cb06';index=json.loads((base/'summary.json').read_text())
    archive=base/'changed_sources.zip';assert hashlib.sha256(archive.read_bytes()).hexdigest()==index['source_zip_sha256']
    work=ROOT/'donor_work/peer881';work.mkdir(parents=True,exist_ok=True);rows=[]
    with zipfile.ZipFile(archive) as z:
        for row in index['sources']:
            raw=z.read(row['path']);assert hashlib.sha256(raw).hexdigest()==row['sha256']
            if not row['path'].endswith('.lean'):continue
            path=work/Path(row['path']).name;path.write_bytes(raw)
            result=subprocess.run([a.lean,'-j1','-DwarningAsError=true',str(path)],capture_output=True,text=True)
            log=result.stdout+result.stderr;count=len(re.findall(r'^#print axioms',raw.decode(),re.M))
            axioms=re.findall(r'depends on axioms: \[([^\]]*)\]',log)
            assert result.returncode==0,log
            assert len(axioms)+log.count('does not depend on any axioms')==count
            assert all({s.strip() for s in r.split(',') if s.strip()}<={'propext','Classical.choice','Quot.sound'} for r in axioms)
            (ROOT/'logs'/('peer881-'+path.stem+'.log')).write_text(log)
            rows.append(dict(file=row['path'],declarations=count,errors=0))
    receipt=dict(head=index['head'],source_files=index['changed_files'],rows=rows,
                 scope='Proof/source audit; not confirmation that rejected native repairs succeed')
    (ROOT/'peer881_lean_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(receipt)
if __name__=='__main__':main()
