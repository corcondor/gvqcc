"""Compare both full serializations to each other and original published AVX outputs."""
import hashlib,json,re,struct,zipfile
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def blocks(path):
    raw=Path(path).read_bytes();count=struct.unpack_from('<I',raw)[0];out=[];pos=4
    for _ in range(count):
        n,paid=struct.unpack_from('<IQ',raw,pos);size=4+8+64+840*64
        chunk=raw[pos:pos+size];assert len(chunk)==size;pos+=size;out.append((n,paid,chunk))
    assert pos==len(raw);return out

def record(archive):
    old=blocks(ROOT/'artifacts/full-pr392.bin');new=blocks(ROOT/'artifacts/full-joint496.bin')
    adopted=blocks(ROOT/'artifacts/full-adopted.bin');assert len(old)==len(new)==len(adopted)==8
    logs=[]
    for name in ('full-pr392','full-joint496'):
        text=(ROOT/'artifacts'/f'{name}.log').read_text()
        logs.append([tuple(map(int,x)) for x in re.findall(r'(\d+) (\d+) errors (\d+) (\d+) (\d+) (\d+) (\d+) paid (\d+) ccx (\d+) ccz (\d+)',text)])
        assert len(logs[-1])==8
    rows=[]
    with zipfile.ZipFile(archive) as z:
        for i,((n,paid,a),(nn,newpaid,b)) in enumerate(zip(old,new)):
            name=('panel0','panel4','zero_panel','batch165_panel')[i%4];fresh=i>=4
            member=name+'.fresh.bin' if fresh else 'panels/'+name+'.bin'
            suffix=name+('.fresh' if fresh else '')+'.hybrid1024_top8_safe.bin'
            original=z.read('new_replay/'+suffix)
            assert original==struct.pack('<I',1)+a,'portable evaluator differs from published AVX512 output'
            assert a==b and n==nn
            assert adopted[i][0]==n and adopted[i][2][12:]==a[12:]
            panel=z.read(member);assert struct.unpack_from('<I',panel)[0]==1
            kind,num,seed=struct.unpack_from('<IIQ',panel,4);assert num==n
            x=panel[20:20+840*64];want=int.from_bytes(panel[-64:],'little')
            phase=int.from_bytes(a[12:76],'little');out=a[76:];bad=0
            for j in range(840):bad|=int.from_bytes(x[64*j:64*j+64],'little')^int.from_bytes(out[64*j:64*j+64],'little')
            active=(1<<n)-1;bad&=active;pe=(phase^want)&active
            assert all(logs[t][i][4]==logs[t][i][5]==0 for t in (0,1))
            rows.append(dict(panel=member,shots=n,seed=seed,fixture_sha256=hashlib.sha256(panel).hexdigest(),
                source_output_sha256=hashlib.sha256(original).hexdigest(),published_output_exact_match=True,
                before_paid=paid,after_paid=newpaid,paid_delta=newpaid-paid,
                adopted_paid=adopted[i][1],paid_delta_vs_adopted=newpaid-adopted[i][1],
                before_ccx=logs[0][i][-2],after_ccx=logs[1][i][-2],
                value_errors=bad.bit_count(),raw_phase_errors=pe.bit_count(),phase_errors_excluding_value=(pe&~bad).bit_count(),
                work_errors=0,mask_errors=0,paired_output_errors=0))
    result=dict(scope='Full PR392 versus full four-observer splice, independent portable C++',
        source392_raw_sha256='10e625765c1a999b02815e44da4e2143dd1ede6931a3ae6e4a1c312d0954e894',
        joint_raw_sha256='285516b21c5f59ce85c42017429360fa68fe895b66c42bd3c7c74b402da1e1be',
        qubits=900,before_instructions=495793857,after_instructions=496202203,
        before_static_ccx=311200,after_static_ccx=311032,static_paid=317958,
        shots=sum(r['shots'] for r in rows),paid_delta=sum(r['paid_delta'] for r in rows),
        paid_delta_vs_adopted=sum(r['paid_delta_vs_adopted'] for r in rows),
        adopted_ordinary_mean=rows[0]['adopted_paid']/512,
        before_ordinary_mean=rows[0]['before_paid']/512,after_ordinary_mean=rows[0]['after_paid']/512,
        rows=rows,native_sdk_whole_decoder_run=False,official_score_claimed=False,adoption_allowed=False)
    (ROOT/'full_joint_comparison_receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2));return result
if __name__=='__main__':
    import sys;record(sys.argv[1])
