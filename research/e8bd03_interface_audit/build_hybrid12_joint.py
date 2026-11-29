"""Build a full joint candidate from the actual pinned adopted compressed KMB.

No raw expansion is needed. The classical selector must be emitted from the
byte-pinned #392 source. All ten #372/#381 physical patches are included, so
the four 42-CCX phase observers are transported as well as the six muxes.
The output is provisional until full native matched replay passes.
"""
import argparse
import json
from pathlib import Path
from emit_selector_program import CANONICAL
from stream_joint_splice import PIN,load_patch,load_program,splice

ROOT=Path(__file__).resolve().parent
EXPECTED_SELECTOR_OPS=495793857-437615779
EXPECTED_JOINT_OPS=438024125+EXPECTED_SELECTOR_OPS

def main():
    p=argparse.ArgumentParser();p.add_argument('adopted_zst');p.add_argument('selector_program_zst')
    p.add_argument('output_zst');a=p.parse_args()
    info=json.loads(Path(a.selector_program_zst+'.json').read_text(encoding='utf-8'))
    assert info['source_sha256']==CANONICAL and info['anchors']==12
    assert info['instructions']==EXPECTED_SELECTOR_OPS and info['qubits']==0 and info['static_paid']==0
    assert EXPECTED_JOINT_OPS==496202203 and EXPECTED_JOINT_OPS<=499000000
    patches=[load_patch(f) for f in sorted((ROOT.parent/'pr381_reproduction/pr372/observed').glob('patch_*.txt'))]
    assert len(patches)==10
    patches.append(load_program(a.selector_program_zst,391392924,info['raw_sha256']))
    result=splice(a.adopted_zst,a.output_zst,patches,PIN)
    counts_match=(result['instructions']==EXPECTED_JOINT_OPS and result['static_paid']==317958
                  and result['before_ccx']-result['after_ccx']==168)
    result.update(typed_candidate='Hybrid12 Compact + transported four phase observers',
                  source392_head='0a893be7d57dac7f155852efc87916828a9d5373',
                  paid_improvement_vs392_measured=False,official_score_claimed=False,
                  counts_match_plan=counts_match,adoption_allowed=False,
                  required_next_step='Same-input full native value/phase/paid replay')
    Path(a.output_zst+'.receipt.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    assert counts_match,'Output is unverified; counts differ from plan. See receipt.'
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
