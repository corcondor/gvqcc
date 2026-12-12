"""Exact SAT check on care-set witness words, using libz3.
Run: python rank1_smt.py quadratic_basis.json
A SAT result needs full-domain checking. UNKNOWN is not UNSAT.
"""
import ctypes as C, ctypes.util, pathlib, sys, time, hashlib, json
p=pathlib.Path(sys.argv[1]);j=json.loads(p.read_text())
s=j.get('sample_sha_input',j.get('samples'));rows=[int(s[i:i+10],16) for i in range(0,len(s),10)]
assert len(s)%10==0 and all(x.bit_length()<=37 for x in rows)
cols=[(sum(((w>>i)&1)<<j for j,w in enumerate(rows)),i) for i in range(36)]
basis={};one=(1<<len(rows))-1;basis[one.bit_length()-1]=one;inds=[]
for x,i in cols:
 while x and x.bit_length()-1 in basis:x^=basis[x.bit_length()-1]
 if x:basis[x.bit_length()-1]=x;inds.append(i)
def X(v):
 return 'false' if not v else v[0] if len(v)==1 else '(xor '+' '.join(v)+')'
n=len(inds);decl=[f'(declare-const {p}{i} Bool)' for p in ['a','b','c'] for i in range(n)] + ['(declare-const c0x Bool)']
eq=[]
for w in rows:
 on=[j for j,i in enumerate(inds) if w>>i&1];t='true' if w>>36&1 else 'false'
 eq.append(f'(assert (= (xor (and {X([f"a{j}" for j in on])} {X([f"b{j}" for j in on])}) {X(["c0x"]+[f"c{j}" for j in on])}) {t}))')
conds=[]
for i in range(n):
 for j in range(i+1,n):
  conds.append('(and '+' '.join([f'a{i}',f'b{j}',f'(not a{j})']+[f'(not a{k})' for k in range(i)]+[f'(not b{k})' for k in range(j)])+')')
sym='(assert (or '+' '.join(conds)+'))'
script='\n'.join(['(set-option :timeout 25000)','(set-logic QF_BV)']+decl+eq+[sym,'(check-sat)'])
(p.parent/'problem.smt2').write_text(script+'\n')
z=C.CDLL(ctypes.util.find_library('z3'));z.Z3_mk_config.restype=C.c_void_p;z.Z3_mk_context.argtypes=[C.c_void_p];z.Z3_mk_context.restype=C.c_void_p;z.Z3_eval_smtlib2_string.argtypes=[C.c_void_p,C.c_char_p];z.Z3_eval_smtlib2_string.restype=C.c_char_p
cfg=z.Z3_mk_config();ctx=z.Z3_mk_context(cfg);t=time.time();res=z.Z3_eval_smtlib2_string(ctx,script.encode()).decode().strip()
print(json.dumps(dict(rows=len(rows),sha256=hashlib.sha256(s.encode()).hexdigest(),affine_rank=len(basis),variables=inds,result=res,elapsed=time.time()-t)),flush=True)
if res=='sat':print(z.Z3_eval_smtlib2_string(ctx,b'(get-model)').decode(),flush=True)
