import Lean
namespace FieldCertificate
def gfMul (a b d poly : Nat) : Nat :=
  ((List.range d).foldl (fun (v : Nat Ã Nat) j =>
    let r := if b.testBit j then Nat.xor v.1 v.2 else v.1
    let x := v.2 * 2
    (r, if x.testBit d then Nat.xor x poly else x)) (0, a)).1

def gfPow (a e d poly : Nat) : Nat :=
  ((List.range d).foldl (fun (v : Nat Ã Nat) j =>
    (if e.testBit j then gfMul v.1 v.2 d poly else v.1,
     gfMul v.2 v.2 d poly)) (1,a)).1

def m12 (a b : Nat) : Nat := gfMul a b 12 0x1053
def m6 (a b : Nat) : Nat := gfMul a b 6 0x43
def p12 (a e : Nat) : Nat := gfPow a e 12 0x1053
def p6 (a e : Nat) : Nat := gfPow a e 6 0x43
def embed (v : Nat) : Nat :=
  ([1,197,270,610,1380,1925].zipIdx).foldl
    (fun r (a,j) => if v.testBit j then Nat.xor r a else r) 0
def pack (a b : Nat) : Nat := Nat.xor (embed a) (m12 54 (embed b))
def norm6 (a b : Nat) : Nat :=
  Nat.xor (Nat.xor (m6 a a) (m6 42 (m6 b b))) (m6 a b)
def normCheck (i : Nat) : Bool :=
  let a := i % 64
  let b := i / 64
  let x := pack a b
  let c := pack (Nat.xor a b) b
  let n := norm6 a b
  let inv := m12 c (embed (p6 n 62))
  (p12 x 64 == c) && (m12 x c == embed n) &&
    (m12 x inv == (if x == 0 then 0 else 1))

theorem towerNormAll4096 : (List.range 4096).all normCheck = true := by native_decide

def terms42 : List (Nat Ã Nat Ã Nat) :=
 [(81,81,3794),(1697,1697,3283),(1776,1776,1958),(321,321,2933),
 (272,272,1447),(2016,2016,2420),(3423,3423,3672),(3439,3439,1197),
 (48,48,1875),(3855,3855,1022),(592,592,3494),(608,608,2315),
 (723,723,3125),(3165,3165,460),(3726,3726,3284),(2617,2617,3352),
 (2282,2282,301),(1636,1636,225),(1877,1877,2355),(4027,4027,3519),
 (2286,2286,3548),(3879,3879,99),(2162,2162,2384),(156,156,1263),
 (701,701,1900),(119,119,845),(714,714,1430),(393,393,1755),
 (820,820,439),(510,510,762),(1947,1947,1272),(233,233,2313),
 (1906,1906,2314),(3943,3943,3),(2300,2300,1275),(3982,3982,3570),
 (999,999,1457),(515,515,2791),(484,484,3785),(729,729,1070),
 (318,318,415),(218,218,2936)]
def basisProduct (i j : Nat) : Nat :=
  terms42.foldl (fun r (a,b,c) =>
    if a.testBit i && b.testBit j then Nat.xor r c else r) 0

theorem rank42Basis144 :
  (List.range 12).all (fun i => (List.range 12).all
    (fun j => basisProduct i j == m12 (2^i) (2^j))) = true := by native_decide
theorem packedCoverage : ((List.range 4096).map (fun i => pack (i % 64) (i / 64))).eraseDups.length = 4096 := by native_decide
end FieldCertificate
