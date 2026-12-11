# qv2mod: rebuild the public QV2 generator with source patches, then run the unchanged official DQI verifier.
# PATCHES is prepended by mkmod.py: list of (space, relative path, old text, new text, expected count) and NEW_FILES
# {(space, relative path): text}.  space: 'code' = tools/dqi_pair_v12 (QV2 code), 'v12' = inside the v12 source zip,
# 'jet' = inside the jet_terminal17 source zip.  Nothing is submitted.
from pathlib import Path

comp = find_comp()
log('python', sys.version.split()[0], '| label', LABEL, '| patches', len(PATCHES), '| new files', len(NEW_FILES))
OFFD = '/tmp/official'
os.makedirs(OFFD + '/kickmix', exist_ok=True)
os.makedirs(OFFD + '/verifiers/dqi', exist_ok=True)
shutil.copy(sorted(glob.glob(comp + '/**/kickmix*.so', recursive=True))[0], OFFD + '/kickmix/kickmix.so')
shutil.copy(os.path.join(comp, 'verifiers', 'dqi', 'verify_submission_dqi.py'), OFFD + '/verifiers/dqi/')
hits = [p for p in glob.glob('/kaggle/input/**/jet_terminal17_kit', recursive=True) if os.path.isdir(p)]
assert hits, 'generator kit not found'
kit = Path(hits[0]).parents[3]
KITW = Path('/tmp/kit')
shutil.copytree(kit, KITW, symlinks=True)
for d, _, fs in os.walk(KITW):
    for x in [d] + [os.path.join(d, f) for f in fs]:
        if not os.path.islink(x):
            os.chmod(x, os.stat(x).st_mode | 0o200)

APPLY = '''
def _apply_patches(root, space):
    import json as _j, pathlib as _p
    spec = _j.load(open("/tmp/patches.json"))
    root = _p.Path(root)
    for sp, rel, text in spec["new"]:
        if sp == space:
            (root / rel).parent.mkdir(parents=True, exist_ok=True)
            (root / rel).write_text(text)
            print("PATCH new", space, rel, flush=True)
    for sp, rel, old, new, count in spec["edit"]:
        if sp != space:
            continue
        f = root / rel
        s = f.read_text()
        n = s.count(old)
        assert n == count, "patch %s %s: expected %d matches, found %d" % (space, rel, count, n)
        f.write_text(s.replace(old, new))
        print("PATCH edit", space, rel, n, flush=True)
'''
with open('/tmp/patches.json', 'w') as f:
    json.dump({'edit': PATCHES, 'new': [[k[0], k[1], v] for k, v in NEW_FILES.items()]}, f)

# code space: patch the kit copy directly (not hash pinned)
ns = {}
exec(APPLY, ns)
ns['_apply_patches'](KITW / 'repo/tools/dqi_pair_v12', 'code')
# v12 space: apply after component.py has unpacked the pinned archive
compf = KITW / 'repo/tools/dqi_pair_v12/component.py'
s = compf.read_text()
anchor = "    z.extractall(BUILD)\n"
assert s.count(anchor) == 1, 'v12 anchor'
s = s.replace(anchor, anchor + APPLY.replace('\n', '\n') + "_apply_patches(BUILD, 'v12')\n")
compf.write_text(s)
# entry space: the build's option list lives in frozen_entry.py itself
ns['_apply_patches'](KITW / 'repo/runs/20261119T035200Z-dqi-split-finish/jet_terminal17_kit', 'entry')
# jet space: apply after frozen_entry.py has unpacked its pinned archive
ent = KITW / 'repo/runs/20261119T035200Z-dqi-split-finish/jet_terminal17_kit/frozen_entry.py'
e = ent.read_text()
anchor2 = "def attach_parent_inputs(original,dest):"
assert e.count(anchor2) == 1, 'jet anchor'
e = e.replace(anchor2, APPLY + "_apply_patches(frozen, 'jet')\n\n" + anchor2)
ent.write_text(e)

BUILD = '/tmp/build'
t = time.time()
r = subprocess.run([sys.executable, str(KITW / 'rebuild.py'), '--official', OFFD, '--python', sys.executable, '--out', BUILD,
                    '--no-sandbox', '--cpu', '0'], capture_output=True, text=True)
log('rebuild rc', r.returncode, '%.0fs' % (time.time() - t), r.stdout[-400:], r.stderr[-800:])
for name in ('run.stdout', 'run.stderr'):
    p = os.path.join(BUILD, 'build', name)
    if os.path.isfile(p):
        s = open(p, errors='replace').read()
        log(name, 'tail:', s[-3000:])
        shutil.copy(p, os.path.join(OUT, name + '.txt'))
for p in glob.glob(BUILD + '/build/*.json'):
    shutil.copy(p, os.path.join(OUT, os.path.basename(p)))
kmb = os.path.join(BUILD, 'build', 'dqi.kmb')
assert os.path.isfile(kmb), 'no circuit built'
sh_ = sha256_file(kmb)
rep = json.load(open(os.path.join(BUILD, 'build', 'driver_report.json')))
log('BUILT dqi.kmb', sh_[:16], 'qubits', rep.get('qubits'), 'static', rep.get('static_toffoli_like'))
import zstandard
with open(kmb, 'rb') as a_, open(os.path.join(OUT, 'dqi.kmb.zst'), 'wb') as b_:
    zstandard.ZstdCompressor(level=6, threads=-1).copy_stream(a_, b_)
if rep.get('qubits', 10**6) <= 900 and not LABEL.startswith('dump'):
    # 'of:<circuit sha>:<salt>' replays the exact inputs another circuit was graded on (paired control)
    extra = [] if all(x.startswith('of:') for x in SALTS) else ['fresh-' + os.urandom(4).hex()]
    official_dqi(kmb, SALTS + extra, LABEL)
log('done')
