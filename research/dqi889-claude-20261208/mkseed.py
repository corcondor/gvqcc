# Make the measurement-seed variance kernel.
# usage: mkseed.py <scratch> <label> <dataset suffix> <file in dataset> <sha256 prefix> <batches> <seeds>
import json, pathlib, sys

S = pathlib.Path(sys.argv[1])
label, dsname, srcname, sha, nbatch, seeds = sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], int(sys.argv[6]), int(sys.argv[7])
user = (S / 'sr' / 'user.txt').read_text(encoding='utf-8').strip()
P = S / 'p889'
head = 'SRC_NAME = %r\nSRC_SHA_PREFIX = %r\nNBATCH = %d\nSEEDS = %r\n' % (srcname, sha, nbatch, list(range(1, seeds + 1)))
code = '\n'.join([(S / 'sr' / 'kern' / 'kg_common.py').read_text(encoding='utf-8'), head,
                  (P / 'main_seedvar.py').read_text(encoding='utf-8')])
compile(code, label, 'exec')
name = 'sv-' + label
slug = 'gvqcc-claude-' + name
folder = P / 'kg' / name
folder.mkdir(parents=True, exist_ok=True)
(folder / (name + '.py')).write_text(code, encoding='utf-8')
meta = {'id': user + '/' + slug, 'title': slug, 'code_file': name + '.py', 'language': 'python', 'kernel_type': 'script',
        'is_private': True, 'enable_gpu': False, 'enable_tpu': False, 'enable_internet': False, 'keywords': [],
        'dataset_sources': [user + '/' + dsname], 'kernel_sources': [],
        'competition_sources': ['google-verifiable-quantum-circuit-compilation'], 'model_sources': []}
(folder / 'kernel-metadata.json').write_text(json.dumps(meta, indent=1), encoding='utf-8')
print('kernel folder', folder.name, len(code), 'bytes')
