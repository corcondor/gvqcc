"""Byte-identical PR392 baseline from the received parent and pinned selector."""
import argparse,json
from pathlib import Path
from stream_joint_splice import PIN,load_patch,load_program,splice
from emit_selector_program import CANONICAL,CANONICAL_ANCHORS
ROOT=Path(__file__).resolve().parent
RAW='10e625765c1a999b02815e44da4e2143dd1ede6931a3ae6e4a1c312d0954e894'
def main():
    p=argparse.ArgumentParser();p.add_argument('adopted');p.add_argument('selector');p.add_argument('out');a=p.parse_args()
    info=json.loads(Path(a.selector+'.json').read_text());assert info['source_sha256']==CANONICAL
    assert info['published_anchor_order']==CANONICAL_ANCHORS and info['instructions']==58178078
    patches=[load_patch(p) for p in sorted((ROOT.parent/'pr381_reproduction/pr372/observed').glob('patch_mux*.txt'))]
    assert len(patches)==6;patches.append(load_program(a.selector,391392924,info['raw_sha256']))
    result=splice(a.adopted,a.out,patches,PIN)
    result['published_byte_identity']=result['output_raw_sha256']==RAW
    Path(a.out+'.receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True);assert result['published_byte_identity']
if __name__=='__main__':main()
