import Init
set_option maxRecDepth 100000
set_option maxHeartbeats 0
-- Exact 12x12 multiplication tensor identity, not a full finite-field proof.
def terms42 : List (Nat × Nat) := [(272,1447),(820,439),(318,415),(608,2315),(233,2313),(510,762),(714,1430),(592,3494),(2282,301),(48,1875),(729,1070),(393,1755),(701,1900),(218,2936),(2016,2420),(1877,2355),(1906,2314),(81,3794),(1776,1958),(1697,3283),(321,2933),(2162,2384),(723,3125),(119,845),(515,2791),(2617,3352),(156,1263),(2286,3548),(3165,460),(3726,3284),(3982,3570),(1636,225),(1947,1272),(3855,1022),(999,1457),(3423,3672),(4027,3519),(3879,99),(3943,3),(3439,1197),(484,3785),(2300,1275)]
def gfMultiply12 (a b : Nat) : Nat :=
  ((List.range 12).foldl (fun (st : Nat × Nat × Nat) _ =>
    let aa := st.1
    let bb := st.2.1
    let z := st.2.2
    let zz := if bb % 2 = 1 then z ^^^ aa else z
    let shifted := aa * 2
    let reduced := if shifted >= 4096 then shifted ^^^ 4179 else shifted
    (reduced, bb / 2, zz)) (a,b,0)).2.2

def tensorEntry (i j : Fin 12) : Nat :=
  terms42.foldl (fun acc term =>
    if term.1.testBit i.val && term.1.testBit j.val
    then acc ^^^ term.2 else acc) 0

theorem all144TensorEntries : ∀ i j : Fin 12,
    tensorEntry i j = gfMultiply12 (2^i.val) (2^j.val) := by decide
#print axioms all144TensorEntries
