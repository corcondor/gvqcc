# Make a paired-check kernel comparing the dqi.kmb outputs of two of my kernels.
# usage: mkpair.py <scratch> <label> <new kernel suffix> <new sha> <ref kernel suffix> <ref sha> [salt,salt]
import json, pathlib, sys

S = pathlib.Path(sys.argv[1])
label, nk, nsha, rk, rsha = sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6]
salts = sys.argv[7].split(',') if len(sys.argv) > 7 else []
user = (S / 'sr' / 'user.txt').read_text(encoding='utf-8').strip()
P = S / 'p889'
nslug, rslug = 'gvqcc-claude-' + nk, 'gvqcc-claude-' + rk
head = 'NEW = %r\nREF = %r\nSALTS = %r\n' % ((nslug, nsha), (rslug, rsha), salts)
code = '\n'.join([(S / 'sr' / 'kern' / 'kg_common.py').read_text(encoding='utf-8'), head,
                  (P / 'snip_verify.py').read_text(encoding='utf-8'), (P / 'main_pair.py').read_text(encoding='utf-8')])
compile(code, label, 'exec')
name = 'pair-' + label
slug = 'gvqcc-claude-' + name
folder = P / 'kg' / name
folder.mkdir(parents=True, exist_ok=True)
(folder / (name + '.py')).write_text(code, encoding='utf-8')
meta = {'id': user + '/' + slug, 'title': slug, 'code_file': name + '.py', 'language': 'python', 'kernel_type': 'script',
        'is_private': True, 'enable_gpu': False, 'enable_tpu': False, 'enable_internet': False, 'keywords': [],
        'dataset_sources': [], 'kernel_sources': [user + '/' + nslug, user + '/' + rslug],
        'competition_sources': ['google-verifiable-quantum-circuit-compilation'], 'model_sources': []}
(folder / 'kernel-metadata.json').write_text(json.dumps(meta, indent=1), encoding='utf-8')
print('kernel folder', folder.name, len(code), 'bytes')
