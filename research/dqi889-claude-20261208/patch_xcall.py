# all1 + cuts ABCD + place move E
import pathlib as _pl
_a = {}
exec(_pl.Path('patch_all1.py').read_text(), _a)   # run mkmod from the p889 folder
PATCHES = list(_a['PATCHES'])
_old = 'inst = CE.install(V7)' + chr(10)
_new = chr(10).join(['import extractor_cuts', '_co_install = CE.install', 'def _xc_install(v7, _o=_co_install):', '    extractor_cuts.install_places(CE)', '    return _o(v7)', 'CE.install = _xc_install', 'inst = CE.install(V7)', 'CE.install = _co_install', 'import extractor_cuts', "extractor_cuts.install(CE, V7, inst, cuts='ABCD')"] + [""])
PATCHES.append(('code', 'component.py', _old, _new, 1))
NEW_FILES = dict(_a['NEW_FILES'])
NEW_FILES[('code', 'extractor_cuts.py')] = _pl.Path('extractor_cuts.py').read_text(encoding='utf-8')
