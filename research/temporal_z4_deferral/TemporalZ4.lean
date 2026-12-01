import Std
set_option warningAsError true
namespace TemporalZ4
def bv (b : Bool) : BitVec 2 := if b then 1 else 0
def pack (l h : Bool) : BitVec 2 := bv l + 2 * bv h
theorem add_planes (l h k j : Bool) :
    pack l h + pack k j = pack (l != k) ((h != j) != (l && k)) := by
  cases l <;> cases h <;> cases k <;> cases j <;> decide
theorem xor_lift (a b : Bool) :
    bv a + bv b - bv (a != b) = 2 * bv (a && b) := by
  cases a <;> cases b <;> decide
theorem even_relation (a b c : Bool) (h : (a != b) = c) :
    bv a + bv b + bv c = 2 * bv ((a && b) != c) := by
  cases a <;> cases b <;> cases c <;> simp_all [bv]
theorem fused_debt (g h a b : Bool) :
    ((g && a) != (h && b)) =
    (((g != h) && b) != (g && (a != b))) := by
  cases g <;> cases h <;> cases a <;> cases b <;> decide
def cost (g : Bool) : Nat := if g then 1 else 0
theorem guard_overlap (g h : Bool) :
    cost g + cost h = cost (g != h) + 2 * cost (g && h) := by
  cases g <;> cases h <;> decide
theorem localized_difference (a b small : Bool)
    (h : (a && !small) = (b && !small)) :
    ((a != b) && !small) = false := by
  cases a <;> cases b <;> cases small <;> simp_all
theorem localized_sum (a b small : Bool)
    (ha : (a && !small) = false) (hb : (b && !small) = false) :
    ((a != b) && !small) = false := by
  cases a <;> cases b <;> cases small <;> simp_all
#print axioms add_planes
#print axioms xor_lift
#print axioms even_relation
#print axioms fused_debt
#print axioms guard_overlap
#print axioms localized_difference
#print axioms localized_sum
end TemporalZ4
