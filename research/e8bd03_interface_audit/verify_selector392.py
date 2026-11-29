"""Byte-check the public selector after freezing implementation-dependent shuffle."""
import hashlib,json,tempfile
from pathlib import Path
from emit_selector_program import emit,CANONICAL_ANCHORS
ROOT=Path(__file__).resolve().parent
def main():
    donor=ROOT.parent/'pr392_reproduction';pin=json.loads((donor/'provenance.json').read_text())
    for r in pin['files']:assert hashlib.sha256((donor/r['path']).read_bytes()).hexdigest()==r['sha256']
    (ROOT/'donor_work').mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=ROOT/'donor_work') as td:
        info=emit(donor/'hybrid12_compact1024_top8_safe.cpp',donor/'native.hpp',donor/'exact8/coeff.txt',Path(td)/'selector.zst')
    assert info['instructions']==58178078 and info['published_anchor_order']==CANONICAL_ANCHORS
    assert info['raw_sha256']=='0248bc04b13a4165475dd7bb46792af67ba650f17b71bc9011b9a1bc53b2f594'
    (ROOT/'selector392_receipt.json').write_text(json.dumps(info,indent=2)+'\n');print(info)
if __name__=='__main__':main()
