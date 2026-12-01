import Std
set_option warningAsError true
namespace PhaseDerivative
def b4 (b : Bool) : BitVec 2 := if b then 1 else 0
def delta (p z : Bool) : BitVec 2 := b4 (z != p) - b4 z
theorem s_conjugation (p z : Bool) :
    delta p z = b4 p - 2 * b4 (p && z) := by
  cases p <;> cases z <;> decide
theorem equal_product_cycle (p z w : Bool) :
    delta p z - delta p w = 2 * b4 (p && (z != w)) := by
  cases p <;> cases z <;> cases w <;> decide
theorem cz_conjugation (p z w : Bool) :
    (((z != p) && w) != (z && w)) = (p && w) := by
  cases p <;> cases z <;> cases w <;> decide
theorem guarded_s_conjugation (g p z : Bool) :
    delta (g && p) z = b4 (g && p) - 2 * b4 (g && p && z) := by
  cases g <;> cases p <;> cases z <;> decide
def pack (l h : Bool) : BitVec 2 := b4 l + 2 * b4 h
theorem carry (l h k j : Bool) :
    pack l h + pack k j = pack (l != k) ((h != j) != (l && k)) := by
  cases l <;> cases h <;> cases k <;> cases j <;> decide
#print axioms s_conjugation
#print axioms equal_product_cycle
#print axioms cz_conjugation
#print axioms guarded_s_conjugation
#print axioms carry
end PhaseDerivative
