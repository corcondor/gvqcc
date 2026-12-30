"""Compare SHOWWT and coverwide speed on b1059_11b/u92 (208 paid) step 3 vs bt1113a (209 paid) step 15!"""
import sys, os, time, subprocess, random
from pathlib import Path
sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\arithmetic')
sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\a64')
import carry1062 as c1062

z = c1062.load_case(11, 'b1059_11b/u92')
print("Loaded b1059_11b/u92:", z.k, "nr=", len(z.rows), "plans=", len(z.plans), flush=True)
# Check step 3 0 (held, keep, target, U, V)
held, keep, target, U, V = z.plans[3]
print(f"plan[3]: |held|={len(held)} |keep|={len(keep)} |target|={len(target)} |U|={len(U)} |V|={len(V)}", flush=True)
# Pick first E, Q option from choices
opts = c1062.ang.choices(z, z.plans, 3, 0, U, {})
print("opts[0] lens:", [(len(E), len(Q)) for E, Q in opts], flush=True)
E, Q = opts[0]
X = U + E; A = X + Q; Y = V + E + Q
marks = z.mark
ev = [marks[i] | p for i, p in enumerate(z.P)]
Ur = [c1062.ang.tr.vecdot(ev, t) for t in X]
Ar = [c1062.ang.tr.vecdot(ev, t) for t in A]
Vr = [c1062.ang.tr.vecdot(ev, t) for t in Y]
full_m = (1 << len(ev)) - 1
print(f"nr={len(ev)} |Ur|={len(Ur)} |Ar|={len(Ar)} |Vr|={len(Vr)} FULL_in_Ur={c1062.ang.tr.rank(Ur + [full_m]) == len(Ur)}", flush=True)

words5 = lambda v: ' '.join(f'{(v >> (64 * i)) & ((1 << 64) - 1):x}' for i in range(5))
inp = f'{len(ev)} {len(Ur)} {len(Vr)} {len(Ar)} 1234567\n' + '\n'.join(words5(v) for v in Ur + Vr + Ar) + '\n'
env = dict(os.environ, SHOWWT='1')
t0 = time.perf_counter()
pr = subprocess.run([r'C:\Users\81808\.openclaw\gvqcc\c3000\a64\coverwide.exe', '15', '14', '180'],
                    input=inp, text=True, capture_output=True, env=env)
print(f"coverwide on b1059_11b/u92 plan[3] nr={len(ev)}: rc={pr.returncode} dt={time.perf_counter()-t0:.2f}s wt:d={pr.stderr.strip()[:300]}", flush=True)
