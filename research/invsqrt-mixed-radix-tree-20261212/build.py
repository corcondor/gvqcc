"""Build a serialized circuit from a sweep record. No private data required."""
import csv, json, sys, io, subprocess, hashlib, contextlib
from pathlib import Path
import narrow
from sweep import run,ROOT

def build(name, case, plan=None):
    rad,sk,edge,drop,mode=case
    result=run(case)
    table=ROOT/(result['table_sha']+'.tbl')
    narrow.RAD=rad
    narrow.SKIP=sk
    narrow.EDGE=(0, *map(int,edge))
    narrow.DROP=int(drop)
    if plan:
        import tree34
        table=Path(name+'.tbl')
        table.write_text(json.dumps(plan['table']))
        tree34.install(narrow,plan)
    out=io.StringIO()
    with contextlib.redirect_stdout(out):
        narrow.build([30,18,10,38,40,40],table,name+'.kmb')
    data=dict(case=list(case),fit=result,**json.loads(out.getvalue()))
    Path(name+'.build.json').write_text(json.dumps(data,indent=2)+'\n')
    print(name,data['paid'],data['histogram']['Z_POW']-3,data['sha256'],flush=True)

if __name__=='__main__':
    build(sys.argv[1],sys.argv[2:7],json.loads(Path(sys.argv[7]).read_text()) if len(sys.argv)>7 else None)
