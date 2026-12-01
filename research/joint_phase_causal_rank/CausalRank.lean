import Std
set_option warningAsError true
namespace CausalRank
theorem paired_debt (g h f k : Bool) :
    (((g && f) != (h && k)) != ((g && !h && f) != (h && !g && k))) =
    (g && h && (f != k)) := by
  cases g <;> cases h <;> cases f <;> cases k <;> decide
theorem equal_on_intersection (g h f k : Bool)
    (he : (g && h && (f != k)) = false) :
    ((g && f) != (h && k)) = ((g && !h && f) != (h && !g && k)) := by
  cases g <;> cases h <;> cases f <;> cases k <;> simp_all
def paid (b : Bool) : Nat := if b then 1 else 0
theorem overlap_saving (g h : Bool) :
    paid g + paid h = paid (g != h) + 2 * paid (g && h) := by
  cases g <;> cases h <;> decide
theorem union_cache_saving (g h : Bool) :
    paid g + paid h = paid (g || h) + paid (g && h) := by
  cases g <;> cases h <;> decide
theorem threshold_triplet (a b c : Bool)
    (hab : a = true → b = true) (hbc : b = true → c = true) :
    a = (b && !(a != c)) := by
  cases a <;> cases b <;> cases c <;> simp_all
theorem one_product_phase (a b p s t : Bool) :
    ((a != (s && p)) && (b != (t && p))) =
    (((a && b) != (a && t && p)) != ((b && s && p) != (s && t && p))) := by
  cases a <;> cases b <;> cases p <;> cases s <;> cases t <;> decide
-- A four-variable face: parity of a monomial of degree <=3 is even.
def monomial (m x : Nat) : Bool := (m &&& x) == m
def parity (m : Nat) : Bool :=
  (List.range 16).foldl (fun b x => b != monomial m x) false
theorem four_face : (List.range 15).all (fun m => !(parity m)) = true ∧ parity 15 = true := by decide
#print axioms paired_debt
#print axioms equal_on_intersection
#print axioms overlap_saving
#print axioms union_cache_saving
#print axioms threshold_triplet
#print axioms one_product_phase
#print axioms four_face
end CausalRank
