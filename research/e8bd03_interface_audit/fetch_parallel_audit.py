"""Pin the diagnostic branch that advanced beyond the requested fixed commit."""
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parent
PIN='e8bd03bfe1a10ecccb313aa3aa94f0380ead8b43'
HEAD='3af04472b5f3ad3791cc39f09e17670198cbbc8c'

def run(*args):return subprocess.check_output(args,cwd=ROOT.parents[1])

def main():
    out=ROOT/'evidence/parallel-v110';out.mkdir(parents=True,exist_ok=True)
    paths=run('git','diff','--name-only',PIN,HEAD).decode().splitlines()
    sources=[];buffer=io.BytesIO()
    with zipfile.ZipFile(buffer,'w',zipfile.ZIP_DEFLATED) as z:
        for path in paths:
            raw=run('git','show',HEAD+':'+path)
            z.writestr(path,raw)
            sources.append(dict(path=path,sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw)))
    (out/'changed_sources.zip').write_bytes(buffer.getvalue())
    patch=run('git','diff','--binary',PIN,HEAD)
    (out/'diff.patch.gz').write_bytes(gzip.compress(patch,mtime=0))
    commits=run('git','rev-list',f'{PIN}..{HEAD}').decode().splitlines()
    runs=json.loads(run('gh','run','list','-R','corcondor/gvqcc','--branch',
        'research/dqi-v110-phase-witness-repair-20261128','--limit','100',
        '--json','databaseId,url,name,status,conclusion,headSha'))
    runs=[r for r in runs if r['headSha'] in commits]
    data=dict(base=PIN,head=HEAD,branch='research/dqi-v110-phase-witness-repair-20261128',
              fixed_pr_base_branch='research/e8bd03-fixed-base-20261129',commits=commits,
              sources=sources,source_zip_sha256=hashlib.sha256(buffer.getvalue()).hexdigest(),
              diff_sha256=hashlib.sha256(patch).hexdigest(),workflow_runs=runs,
              interpretation='Source/receipt audit of a parallel diagnostic branch; original baseline remains e8bd03.')
    (out/'summary.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(dict(files=len(paths),commits=len(commits),runs=len(runs),head=HEAD)))

if __name__=='__main__':main()
