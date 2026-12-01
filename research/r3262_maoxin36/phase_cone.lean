import Std
set_option warningAsError true
namespace PhaseCone
-- Measurement-dependent correction of an erased product in a dirty target.
theorem hmr_product_cancel (t a b m g : Bool) :
    ((m && (t != (g && a && b))) != (m && g && a && b)) = (m && t) := by
  cases t <;> cases a <;> cases b <;> cases m <;> cases g <;> decide
def row (a : Bool) (v : BitVec 8) : BitVec 8 := if a then v else 0
def six (a b c d e f : Bool) : BitVec 8 :=
    row a 40 ^^^ row b 4 ^^^ row c 242 ^^^ row d 196 ^^^ row e 180 ^^^ row f 97
-- Six contractions of the actual quartic tensor at 22306..22395.
theorem six_contractions_independent (a b c d e f : Bool) :
    (six a b c d e f == 0) = (!(a || b || c || d || e || f)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> cases f <;> decide
#print axioms hmr_product_cancel
#print axioms six_contractions_independent
end PhaseCone
