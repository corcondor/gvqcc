import Std
namespace PersistentChart

-- The pivot stays fixed during the linear chart. Its nonpivot rows are
-- XORed with the pivot; each rank-one update changes only that pivot.
theorem direct (z p w a b : Bool) :
    Bool.xor (Bool.xor z (w && p)) (w && Bool.xor p (a && b)) =
      Bool.xor z (w && (a && b)) := by
  cases z <;> cases p <;> cases w <;> cases a <;> cases b <;> decide

theorem transition (z p u v : Bool) :
    Bool.xor (Bool.xor z (u && p)) (v && p) =
      Bool.xor z (Bool.xor u v && p) := by
  cases z <;> cases p <;> cases u <;> cases v <;> decide

theorem inputTransition (p oldParity newParity : Bool) :
    Bool.xor (Bool.xor p oldParity) newParity =
      Bool.xor p (Bool.xor oldParity newParity) := by
  cases p <;> cases oldParity <;> cases newParity <;> decide

theorem chartInvolution (p z w : Bool) :
    Bool.xor (Bool.xor z (w && p)) (w && p) = z := by
  cases p <;> cases z <;> cases w <;> decide

-- If L and M are self-inverse charts, reset-to-identity then
-- re-entering M is exactly the transition M ∘ L.
theorem composeChart {S : Type} (L M U V : S → S) (x : S) :
    M (V (M (L (U (L x))))) =
      M (V ((fun y => M (L y)) (U (L x)))) := rfl

-- Original bit m is unchanged; only the carrier is translated by d.
theorem hmrPhase (q d m : Bool) :
    (Bool.xor q d && m) = Bool.xor (q && m) (d && m) := by
  cases q <;> cases d <;> cases m <;> decide

-- Each output monomial X^i of (A0+A1 X)P is a possible product
-- of input monomials with the specified degree bounds.
def witness (n i : Nat) : Nat × Nat :=
  if i < n then (0, i) else (1, n - 1)
theorem witnessDegree (n i : Nat) (hn : 0 < n) (hi : i ≤ n) :
    (witness n i).1 < 2 ∧ (witness n i).2 < n ∧
    (witness n i).1 + (witness n i).2 = i := by
  unfold witness
  split <;> simp_all <;> omega

-- GF(2^12), modulus x^12+x^6+x^4+x+1 (0x1053).
def mulStep (a b z : Nat) : Nat × Nat × Nat :=
  (Nat.xor (a * 2) (if a.testBit 11 then 4179 else 0),
   b / 2, Nat.xor z (if b.testBit 0 then a else 0))
def gf (a b : Nat) : Nat :=
  ((List.range 12).foldl (fun (s : Nat × Nat × Nat) _ =>
    mulStep s.1 s.2.1 s.2.2) (a,b,0)).2.2

def terms : List (Nat × Nat) :=
  [(321,2933),(272,1447),(2016,2420),(81,3794),(1697,3283),(1776,1958),
   (3855,1022),(592,3494),(608,2315),(3423,3672),(3439,1197),(48,1875),
   (2617,3352),(2282,301),(1636,225),(723,3125),(3165,460),(3726,3284),
   (3879,99),(2162,2384),(156,1263),(1877,2355),(4027,3519),(2286,3548),
   (393,1755),(820,439),(510,762),(701,1900),(119,845),(714,1430),
   (3943,3),(2300,1275),(3982,3570),(1947,1272),(233,2313),(1906,2314),
   (729,1070),(318,415),(218,2936),(999,1457),(515,2791),(484,3785)]
def tensorBasis (i j : Nat) : Nat :=
  terms.foldl (fun z t => if t.1.testBit i && t.1.testBit j then Nat.xor z t.2 else z) 0

theorem tensorLength : terms.length = 42 := by decide
theorem tensor144 :
    ((List.range 12).all (fun i => (List.range 12).all
      (fun j => tensorBasis i j == gf (2^i) (2^j)))) = true := by decide

theorem tenStageCount : (List.range 10).foldl (fun s i => s + (25+i)) 0 = 295 := by decide
theorem paidCount : 295 * 42 = 12390 := by decide
theorem physicalWidth : 853 + 47 = 900 ∧ 47 - 36 = 11 := by decide
theorem receipts : 709938 - 403518 = 306420 ∧ 585178 - 290992 = 294186 := by decide

#print axioms direct
#print axioms transition
#print axioms inputTransition
#print axioms chartInvolution
#print axioms composeChart
#print axioms hmrPhase
#print axioms witnessDegree
#print axioms tensorLength
#print axioms tensor144
#print axioms tenStageCount
#print axioms paidCount
#print axioms physicalWidth
#print axioms receipts
end PersistentChart
