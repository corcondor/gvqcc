# Official verification of the "Weighted5" research package (DQI 900Q + public chemistry 3,225 + public InvSqrt 36Q).
# The package's own __main__.py is NOT executed: this script re-implements the restore (SHA-256 checks and zstd
# decompression of one member) and runs only the competition's official verifiers.  Nothing is submitted (internet off).
import random, re, resource

PKG_SHA = '1d32cc4da9dfb98bd3750f467788e03870a7266fd2d7c566b23e462a1361a395'
INV_PUBLIC = '19ac00a3612d1d20489b842bd9b4796d2a7f8e174d67fe924612db7b58aca7e1'
ANGLE16 = {0: 'f5edd89038c4a6a7', 1: '0022d6b17fa7d8d0', 2: 'e6b62ad9444b7f0a', 3: '6621eac21cddfff6', 4: '15a2330bf1c0cc04',
           5: '7807ab5702bc1f41', 6: '29bf1b51036385e7', 7: 'b7724a543b5c462f', 8: '7d534d5933291ba6', 9: '9d40a82c915fffae',
           10: '4ad6d88632e14af9', 11: '3ace884bffd51590', 12: '21c479b4f8dbd4cd', 13: '88502ccdbb219500', 14: '0c795ad2435783b5'}

found = [p for p in glob.glob('/kaggle/input/**/*', recursive=True)
         if os.path.isfile(p) and os.path.getsize(p) == 116111016]
assert len(found) == 1, found
pkg = found[0]
assert sha256_file(pkg) == PKG_SHA, 'package hash differs'
log('package', pkg, 'sha256 matches the attached file')

SALT = 'notebook-verification'

D = '/tmp/w5/pkg'
os.makedirs(D, exist_ok=True)
with zipfile.ZipFile(pkg) as z:
    man = json.loads(z.read('manifest.json'))
    pins = man['members']
    comp_zst = os.path.join(TMP, 'dqi.kmb.zst')
    with z.open('payload/dqi.kmb.zst') as s, open(comp_zst, 'wb') as o:
        shutil.copyfileobj(s, o, 8 << 20)
    assert sha256_file(comp_zst) == man['dqi_compressed_sha256']
raw = os.path.join(D, 'dqi.kmb')
try:
    import zstandard
    with open(comp_zst, 'rb') as s, open(raw, 'wb') as o:
        zstandard.ZstdDecompressor(max_window_size=2 ** 31).copy_stream(s, o, read_size=8 << 20, write_size=8 << 20)
except ImportError:
    subprocess.run(['zstd', '-d', '-f', '--long=31', comp_zst, '-o', raw], check=True)
os.remove(comp_zst)
assert pins['dqi.kmb'] == '5f2aadc07784f36e33bdb7b41d7872f2ad567b2c16941aa1862e2b1b7ac2a96e' == sha256_file(raw)
log('restored dqi 5f2aadc0', os.path.getsize(raw), 'bytes')
comp = find_comp()
os.makedirs('/tmp/rt', exist_ok=True)
for p in glob.glob(comp + '/**/kickmix*.so', recursive=True):
    shutil.copy(p, '/tmp/rt/')
VDIR = os.path.join(comp, 'verifiers')
env = dict(os.environ, PYTHONPATH=os.pathsep.join(['/tmp/rt', VDIR]))
t = time.time()
cmd = [sys.executable, VDIR + '/dqi/verify_submission_dqi.py', raw, '--max-workers', '4']
if SALT:
    cmd += ['--salt', SALT]
p = subprocess.run(cmd, env=env, cwd=VDIR, capture_output=True, text=True)
out = p.stdout
rep = json.loads(out[out.index('{'):]) if '{' in out else {'status': 'NO_REPORT', 'stderr': p.stderr[-3000:]}
rep.pop('shot_operation_counts', None)
log('OFFICIAL dqi', repr(SALT), json.dumps(rep), 'rc', p.returncode, 'seconds', round(time.time() - t))
log('peak child RSS %.1f GB' % (resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1048576))
log('done; nothing was submitted')
