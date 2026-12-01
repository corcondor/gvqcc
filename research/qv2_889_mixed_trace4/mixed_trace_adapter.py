# SPDX-License-Identifier: Apache-2.0
# Use the actual #514 adapter with the new certified four-product core.
from pathlib import Path
import sys,types
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'qv2_889_trace_lifetime'
if OLD.exists():sys.path.insert(0,str(OLD))
import mixed_phase_core
# In copied upstream tools/ the original native_trace.py sits beside this file.
import native_trace as old
source=Path(old.__file__).read_text()
for a,b in [('import phase as P','import mixed_phase_core as P'),('internal=b.alloc_bits(6)','internal=b.alloc_bits(4)'),('work=b.alloc_qubits(6);q=n+list(work)','work=b.alloc_qubits(4);q=n+list(work)')]:
    assert source.count(a)==1;source=source.replace(a,b)
ns={'__file__':old.__file__,'__name__':'mixed_trace_impl'}
exec(compile(source,old.__file__,'exec'),ns)
emit_phase=ns['emit_phase'];close_cache=ns['close_cache']
