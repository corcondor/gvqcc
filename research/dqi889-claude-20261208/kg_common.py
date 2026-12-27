# Shared helpers that are PASTED into my private Kaggle kernels (internet off).  Not run locally.
import base64, glob, hashlib, json, os, shutil, subprocess, sys, time, zipfile, zlib

T0 = time.time()
OUT = '/kaggle/working'
TMP = '/tmp/w34'
os.makedirs(TMP, exist_ok=True)
PUB_SHA = '4b5721411adc239f61fc11c773a2358b75dfe7cb15586efae4f0459c77d77e52'
KON_PREFIX = '3fb3bafb'


def log(*a):
    print('[%8.1fs]' % (time.time() - T0), *a, flush=True)


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(8 << 20), b''):
            h.update(b)
    return h.hexdigest()


def find_comp():
    for p in glob.glob('/kaggle/input/**/verify_submission_dqi.py', recursive=True):
        return os.path.dirname(os.path.dirname(os.path.dirname(p)))
    raise SystemExit('competition input not found')


def find_member(prefix, label, dst):
    """Locate the dqi.kmb whose sha256 starts with prefix (plain file or zip member) and copy it to dst."""
    cands = glob.glob('/kaggle/input/**/dqi.kmb', recursive=True)
    for p in cands:
        if os.path.getsize(p) > 100_000_000 and sha256_file(p).startswith(prefix):
            shutil.copy(p, dst)
            log(label, 'plain file', p)
            return dst
    for z in glob.glob('/kaggle/input/**/*.zip', recursive=True) + glob.glob('/kaggle/input/**/package*', recursive=True):
        if not zipfile.is_zipfile(z):
            continue
        with zipfile.ZipFile(z) as zf:
            for n in zf.namelist():
                if n.rsplit('/', 1)[-1] == 'dqi.kmb':
                    with zf.open(n) as s, open(dst, 'wb') as d:
                        shutil.copyfileobj(s, d, 8 << 20)
                    h = sha256_file(dst)
                    log(label, 'zip', z, n, h[:16])
                    if h.startswith(prefix):
                        return dst
    log(label, 'not found; inputs:', glob.glob('/kaggle/input/*/*')[:60])
    raise SystemExit(label + ' not found')


def write_sources(sources):
    for name, blob in sources.items():
        with open(os.path.join(TMP, name), 'wb') as f:
            f.write(zlib.decompress(base64.b64decode(blob)))


def cxx(src, exe, extra=()):
    cmd = ['g++', '-O3', '-march=native', '-std=c++17', '-pthread', '-w', '-o', os.path.join(TMP, exe), os.path.join(TMP, src), *extra]
    subprocess.run(cmd, check=True, cwd=TMP)
    return os.path.join(TMP, exe)


def sh(cmd, logname=None, check=True):
    log('run', ' '.join(str(c) for c in cmd))
    t = time.time()
    r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True)
    if logname:
        with open(os.path.join(OUT, logname), 'w') as f:
            f.write(r.stdout + '\n--- stderr ---\n' + r.stderr)
    tail = (r.stderr or '')[-1500:]
    log('rc', r.returncode, '%.1fs' % (time.time() - t), tail)
    if check and r.returncode != 0:
        raise SystemExit('command failed: ' + r.stdout[-2000:] + tail)
    return r


def verifier_modules():
    comp = find_comp()
    sys.path[:0] = [os.path.join(comp, 'kickmix'), os.path.join(comp, 'verifiers', 'dqi')]
    import numpy as np
    import kickmix as km
    import verify_submission_dqi as V
    return comp, np, km, V


def make_inputs(path, seed=31031, nlanes=256):
    """256 valid inputs from the competition sampler, bit-sliced (syndrome bits, E bits, expected phase)."""
    comp, np, km, V = verifier_modules()
    spec = V.ProblemSpecDQI.benchmark_instance()
    tables = V.FieldTables(km.GF2Field(spec.degree))
    probs = V.optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2
    rng = np.random.default_rng(seed)
    syn, mbuc, ph = V.sample_shots(spec, tables, rng, nlanes, probs)

    def pack(bits):
        return np.ascontiguousarray(np.packbits(np.ascontiguousarray(bits.astype(np.uint8)), axis=1, bitorder='little')).view('<u8')

    s, e = V.to_bits(syn, spec.degree), V.to_bits(mbuc, spec.degree)
    with open(path, 'wb') as f:
        np.array([0x31424C57, nlanes, s.shape[0], e.shape[0]], '<u4').tofile(f)
        pack(s).tofile(f)
        pack(e).tofile(f)
        pack(ph[None, :]).tofile(f)
    log('inputs', path, s.shape, e.shape)
    return path
