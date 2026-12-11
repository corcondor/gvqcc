# n9 + shared final-cell division (ordinal-safe) + --free-norm-pay + sink.py (CCZ phases moved onto existing Toffolis),
# run on the final circuit after the AND/rank merge passes.
import pathlib as _pl
_a = {}
exec(_pl.Path('patch_n9fc2.py').read_text(), _a)   # run mkmod from the p889 folder
PATCHES = list(_a['PATCHES'])
PATCHES.append(('entry', 'frozen_entry.py', '--norm-pay ', '--norm-pay --free-norm-pay ', 1))
_cr = "cr = km.Circuit.from_file(str(kmx_mf), format='kmx'); cr.to_file(str(out), format='kmb')"
PATCHES.append(('code', 'build_np.py', _cr,
    "import sink\n_sk = a.out / 'dqi_sink.kmx'\nrep['sink'] = sink.run(str(kmx_mf), str(_sk)); os.replace(_sk, kmx_mf); print('SINK', rep['sink'], flush=True)\n" + _cr, 1))
NEW_FILES = {('code', 'sink.py'): _pl.Path('sink.py').read_text()}
