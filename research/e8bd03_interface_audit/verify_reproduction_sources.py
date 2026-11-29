"""Verify the received source handoff and derive the fixed sparse24 emitter."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
SOURCE=ROOT.parent/'pr381_reproduction'

def main():
    r=subprocess.run([sys.executable,str(SOURCE/'unpack_patches.py')],
                     capture_output=True,text=True,check=True)
    manifest=[]
    for line in (SOURCE/'SHA256SUMS').read_text().splitlines():
        sha,name=line.split('  ',1)
        raw=(SOURCE/name).read_bytes()
        assert hashlib.sha256(raw).hexdigest()==sha
        manifest.append(dict(path=name,sha256=sha,bytes=len(raw)))
    work=ROOT/'donor_work/pr381-integration';work.mkdir(parents=True,exist_ok=True)
    derived=work/'hybrid_sparse24.cpp'
    subprocess.run([sys.executable,str(ROOT.parent/'dqi_v110_phase_witness_repair/late_flag_sparse24/make_sparse24.py'),
                    str(SOURCE/'hybrid_sparse32.cpp'),str(derived)],check=True)
    chart=subprocess.run([sys.executable,str(SOURCE/'chart_check.py')],capture_output=True,text=True,check=True)
    (ROOT/'logs/pr381-source-chart.log').write_text(chart.stdout+chart.stderr,encoding='utf-8')
    patches=[]
    for p in sorted((SOURCE/'pr372/observed').glob('patch_*.txt')):
        with p.open() as f:
            start,end,count,bits=map(int,next(f).split())
            paid=hmr=reset=0
            seen=0
            for line in f:
                op,a,b,t,bit,cond=map(int,line.split())
                assert 0<=op<=255 and all(0<=x<900 for x in (a,b,t))
                if op&64 and op&127 not in (6,7):assert bit<bits
                if op&128:assert (cond&0x7fffffff)<bits
                paid+=(op&48)==48;hmr+=(op&127)==80;reset+=(op&127)==18;seen+=1
            assert seen==count
        patches.append(dict(name=p.name,start=start,end=end,instructions=count,bits=bits,
                            static_paid=paid,hmr=hmr,reset=reset))
    assert len(patches)==10
    exact30=ROOT.parent/'pr385_reproduction'
    exact30_manifest=[]
    for line in (exact30/'SHA256SUMS').read_text().splitlines():
        sha,name=line.split('  ',1)
        raw=(exact30/name).read_bytes()
        assert hashlib.sha256(raw).hexdigest()==sha
        exact30_manifest.append(dict(path=name,sha256=sha,bytes=len(raw)))
    # This transferred source retains the 32-bit bound in one comment only.
    received=(exact30/'hybrid_sparse24.cpp').read_text()
    assert received.replace('collision probability <= 2^-32','collision probability <= 2^-24')==derived.read_text()
    result=dict(source_commit='2bc58f851a5e74517058f8784d2fd0f0b504ab3e',
                original_archive_sha256='871e072a6fa9ed930656d792ba73d1889b219f0c0945737d6579441192480095',
                verified_source_files=manifest,patches=patches,
                exact30_source_commit='9a2dd9141fbd4bd501e4f368b7a15261df980fab',
                exact30_verified_sources=exact30_manifest,
                sparse24_generator_matches_exact30_except_stale_comment=True,
                sparse24_derivation=str(derived.relative_to(ROOT)),
                sparse24_source_sha256=hashlib.sha256(derived.read_bytes()).hexdigest(),
                independent_chart_check=json.loads(chart.stdout),
                full_raw_regeneration_completed=False,
                missing_prerequisite='Adopted base.kmb with SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0',
                limitation='Source checksums, derivation and component checks do not establish the final raw KMB hash.')
    (ROOT/'reproduction_source_receipt.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k not in ('verified_source_files','patches')}),flush=True)

if __name__=='__main__':main()
