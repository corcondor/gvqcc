# n9 + shared final-cell division, with the ordinal-based scalar-mask repayment kept in step.
# held_scalar_handoffs pays three deferred masks at fixed call ordinals of inverse_twelve_deferred; the shared
# division removes one such call per final cell, so a placeholder count is added where the removed call was.
import pathlib as _pl
_ns = {}
exec(_pl.Path('patch_n9fc.py').read_text(), _ns)   # run mkmod from the p889 folder
PATCHES = list(_ns['PATCHES'])
_sp, _rel, _old, _new, _cnt = PATCHES[-1]
assert _rel.endswith('terminal_jet_native.py')
_a = "du,dv=multi_div(b,sw,[uw,vw]);pay_division"
assert _new.count(_a) == 1
PATCHES[-1] = (_sp, _rel, _old, _new.replace(_a, "du,dv=multi_div(b,sw,[uw,vw]);__import__('held_scalar_handoffs').phantom_inverse();pay_division"), _cnt)

_H = 'runs/20261118T032100Z-dqi-outer-splice/held_scalar_handoffs.py'
PATCHES.append(('jet', _H,
    "    def live_inverse(b,word):\n        nonlocal ninverse\n        ninverse+=1;j=ninverse\n",
    "    log=[]\n"
    "    def note(kind,k):\n"
    "        import traceback\n"
    "        log.append([kind,k,';'.join(f'{x.name}:{x.lineno}' for x in traceback.extract_stack()[-9:-2])])\n"
    "    def phantom_inverse():\n"
    "        nonlocal ninverse\n"
    "        ninverse+=1\n"
    "        note('phantom',ninverse)\n"
    "        assert ninverse not in at_reciprocal_return, 'a removed inverse call was a repayment site'\n"
    "    globals()['phantom_inverse']=phantom_inverse\n"
    "    def live_inverse(b,word):\n        nonlocal ninverse\n        ninverse+=1;j=ninverse\n        note('inverse',j)\n", 1))
PATCHES.append(('jet', _H,
    "    def verify():\n",
    "    def verify():\n        (out/'inverse_log.json').write_text(json.dumps(log))\n", 1))
