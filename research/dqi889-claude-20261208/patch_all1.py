# n9 + shared final-cell division (fc2) + free norm payment + fanout pass.
import pathlib as _pl
_a = {}
exec(_pl.Path('patch_n9fc2.py').read_text(), _a)
_b = {}
exec(_pl.Path('patch_n9fo.py').read_text(), _b)
PATCHES = list(_a['PATCHES']) + [('entry', 'frozen_entry.py', '--norm-pay ', '--norm-pay --free-norm-pay ', 1)]
PATCHES += [p for p in _b['PATCHES'] if p[1] == 'build_np.py']
NEW_FILES = dict(_b['NEW_FILES'])
