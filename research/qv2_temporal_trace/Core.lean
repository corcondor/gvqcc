import Std
namespace TemporalTrace
def xorFold : List Bool → Bool
  | [] => false
  | x :: xs => Bool.xor x (xorFold xs)
theorem xorFold_append (xs ys : List Bool) :
    xorFold (xs ++ ys) = Bool.xor (xorFold xs) (xorFold ys) := by
  induction xs with
  | nil => simp [xorFold]
  | cons x xs ih =>
    simp only [List.cons_append, xorFold, ih]
    cases x <;> cases xorFold xs <;> cases xorFold ys <;> decide
theorem pivot_from_relation (xs : List Bool) (p : Bool)
    (h : Bool.xor (xorFold xs) p = false) : xorFold xs = p := by
  cases he : xorFold xs <;> cases p <;> simp_all
theorem fanout_step (p a b : Bool) :
    (Bool.xor a p, Bool.xor b p) = (Bool.xor p a, Bool.xor p b) := by
  cases p <;> cases a <;> cases b <;> decide
theorem clear_pivot (a p : Bool) (h : a = p) :
    Bool.xor a p = false := by
  subst a
  cases p <;> decide
theorem hmr_repayment (m p phase : Bool) :
    Bool.xor (Bool.xor phase (m && p)) (m && p) = phase := by
  cases m <;> cases p <;> cases phase <;> decide
theorem guarded_copy (g old m : Bool) :
    (if g then m else old) = Bool.xor (if g then false else old) (g && m) := by
  cases g <;> cases old <;> cases m <;> decide
theorem paid_delta (n r inactive : Int) :
    (n - inactive) - (n - r) = r - inactive := by omega
theorem bank_width : 865 + 10 + 14 = (889 : Nat) := by decide
#print axioms xorFold_append
#print axioms pivot_from_relation
#print axioms fanout_step
#print axioms clear_pivot
#print axioms hmr_repayment
#print axioms guarded_copy
#print axioms paid_delta
#print axioms bank_width
end TemporalTrace
