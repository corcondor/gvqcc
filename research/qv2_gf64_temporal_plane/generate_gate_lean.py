# SPDX-License-Identifier: Apache-2.0
# Generate finite kernel-reduction certificates from exact KMX. Scope: six
# source basis lanes (64 values), seven dirty target basis vectors, six coin
# histories (zero and one-hot). Separate Python tests exhaust all combinations.
from pathlib import Path
from candidate_blob import raw
P=Path(__file__).parent
codes={'X':0,'CX':1,'CCX':2,'SWAP':3,'HMR':4,'Z':5,'CZ':6,'NEG':7}
ops=[]
for ln in raw().decode().splitlines():
    t=ln.split()
    if t[0] not in codes:continue
    w=[int(x[1:]) for x in t[1:] if x.startswith('q')]
    coin=int(t[-1][1:]) if t[0]=='HMR' or 'if' in t else 99
    ops.append([codes[t[0]],*(w+[0]*3)[:3],coin])
s="""import Std
set_option maxHeartbeats 0
set_option maxRecDepth 100000
namespace TemporalGate
def ones : Nat := 18446744073709551615
def ops : List (List Nat) := """+str(ops)+"""
def mulAux : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b =>
    (if (b &&& 1) == 1 then a else 0) ^^^
      mulAux n (if (a &&& 32) == 0 then a <<< 1 else (a <<< 1) ^^^ 67) (b >>> 1)
def mul (a b : Nat) : Nat := mulAux 6 a b
def powAux : Nat → Nat → Nat → Nat
  | 0, _, _ => 1
  | n+1, a, e =>
    let v := powAux n (mul a a) (e >>> 1)
    if (e &&& 1) == 1 then mul a v else v
def inv (a : Nat) : Nat := powAux 6 a 62
def cols (f : Nat → Nat) : List Nat := (List.range 6).map fun i =>
  (List.range 64).foldl (fun t a => if ((f a >>> i) &&& 1) == 1 then t ^^^ (1 <<< a) else t) 0
def src : List Nat := cols id
def dirty (d : Nat) : List Nat := (List.range 6).map fun i => if ((d >>> i) &&& 1) == 1 then ones else 0
def initial (d : Nat) : List Nat := src ++ dirty d ++ List.replicate 5 0
def expected (d : Nat) : List Nat := src ++ List.zipWith (fun a b => a ^^^ b) (dirty d) (cols inv) ++ List.replicate 5 0
def step (h : Nat) (s : List Nat × Nat) (g : List Nat) : List Nat × Nat :=
  let q := s.1
  let ph := s.2
  let op := g[0]!
  let a := g[1]!
  let b := g[2]!
  let c := g[3]!
  let coin := g[4]!
  let x := q[a]!
  let y := q[b]!
  let z := q[c]!
  let m := if coin == 99 || ((h >>> coin) &&& 1) == 1 then ones else 0
  if op == 0 then (q.set a (x ^^^ m), ph)
  else if op == 1 then (q.set b (y ^^^ (x &&& m)), ph)
  else if op == 2 then (q.set c (z ^^^ (x &&& y &&& m)), ph)
  else if op == 3 then ((q.set a y).set b x, ph)
  else if op == 4 then (q.set a 0, ph ^^^ (m &&& x))
  else if op == 5 then (q, ph ^^^ (m &&& x))
  else if op == 6 then (q, ph ^^^ (m &&& x &&& y))
  else (q, ph ^^^ m)
def replay (d h : Nat) : List Nat × Nat := ops.foldl (step h) (initial d, 0)
"""
for d,h in [(0,i) for i in [0,1,2,4,8,16]]+[(i,0) for i in [1,2,4,8,16,32]]:
    s+=f'theorem lane_{d}_{h} : replay {d} {h} = (expected {d}, 0) := by decide\n#print axioms lane_{d}_{h}\n'
s+='end TemporalGate\n'
(P/'GateReplay.lean').write_text(s)
