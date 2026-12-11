# n9sk2, and additionally sink2.py before the retention pass (so retention hosts only what is left).
import pathlib as _pl
_a = {}
exec(_pl.Path('patch_n9sk2.py').read_text(), _a)   # run mkmod from the p889 folder
PATCHES = list(_a['PATCHES'])
_ra = "occ, idle, n = retain.scan(str(kmx), retain.read_registers(str(kmx)))\n"
PATCHES.append(('code', 'build_np.py', _ra,
    "import sink2\n_s0 = a.out / 'dqi_s0.kmx'\nrep['sink2_pre'] = sink2.run(str(kmx), str(_s0)); os.replace(_s0, kmx); print('SINK2PRE', rep['sink2_pre'], flush=True)\n" + _ra, 1))
NEW_FILES = _a['NEW_FILES']
