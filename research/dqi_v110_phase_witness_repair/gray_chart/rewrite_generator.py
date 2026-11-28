"""Apply the verified recurrence chart generator change to the pinned #361 source."""
from pathlib import Path
import hashlib
import sys
p=Path(sys.argv[1]).read_text()
i=p.index(' auto gf=')
j=p.index(' chart();cerr',i)
assert 'ghost.push_back({S[h],S[12*j+k]})' in p[i:j]
assert j-i<1000
p=p[:i]+''' const vector<pair<U,U>> ghost={
#include "../chart_gates.inc"
 };
 auto chart=[&](){for(auto [a,b]:ghost)emit({33,S[a],S[b]});};
'''+p[j:]
Path(sys.argv[2]).write_text(p)
