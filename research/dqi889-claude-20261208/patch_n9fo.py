# n9 plus fanout.py (helper-free removal of redundant Toffolis), run before the retention pass.
import pathlib as _pl
_ns = {}
exec(_pl.Path('patch_n9.py').read_text(), _ns)   # run mkmod from the p889 folder
PATCHES = list(_ns['PATCHES'])
_ra = "occ, idle, n = retain.scan(str(kmx), retain.read_registers(str(kmx)))\n"
PATCHES.append(('code', 'build_np.py', _ra,
    "import fanout\n_fo = a.out / 'dqi_fo.kmx'\nrep['fanout'] = fanout.run(str(kmx), str(_fo)); os.replace(_fo, kmx); print('FANOUT', rep['fanout'], flush=True)\n" + _ra, 1))
NEW_FILES = {('code', 'fanout.py'): _pl.Path('fanout.py').read_text()}
