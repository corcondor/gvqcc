import Std
set_option warningAsError true
namespace DualMaskTerminal
def ps {α : Type} (f : α → Bool) : List α → Bool
  | [] => false
  | x :: xs => f x != ps f xs
theorem ps_zero {α : Type} (xs : List α) :
    ps (fun _ : α => false) xs = false := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [ps, ih]
theorem ps_add {α : Type} (xs : List α) (f g : α → Bool) :
    ps (fun x => f x != g x) xs = (ps f xs != ps g xs) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [ps]
    rw [ih]
    cases f x <;> cases g x <;> cases ps f xs <;> cases ps g xs <;> decide
theorem transpose {α β : Type} (xs : List α) (ys : List β) (f : α → β → Bool) :
    ps (fun x => ps (f x) ys) xs = ps (fun y => ps (fun x => f x y) xs) ys := by
  induction xs with
  | nil =>
    change false = ps (fun _ : β => false) ys
    rw [ps_zero]
  | cons x xs ih =>
    change (ps (f x) ys != ps (fun z => ps (f z) ys) xs) =
      ps (fun y => f x y != ps (fun z => f z y) xs) ys
    rw [ih]
    exact (ps_add ys (f x) (fun y => ps (fun z => f z y) xs)).symm
theorem mask_transfer {α : Type} (xs : List α) (old residual share : α → Bool)
    (h : ∀ x, old x = (residual x != share x)) :
    ps old xs = (ps residual xs != ps share xs) := by
  have he : old = fun x => residual x != share x := funext h
  rw [he]
  exact ps_add xs residual share
theorem terminal_copy (q acc : Bool) : ((acc != q) != q) = acc := by
  cases q <;> cases acc <;> decide
theorem repay (m a b c d l : Bool) :
    (m && (((a && b) != (c && d)) != l)) =
      (((m && a && b) != (m && c && d)) != (m && l)) := by
  cases m <;> cases a <;> cases b <;> cases c <;> cases d <;> cases l <;> decide
theorem zero_terminal (m a b c : Bool) (h : m = false) :
    (m && a && b && c) = false := by simp [h]
theorem weighted_zero_upper (p n : Nat) :
    10*p + 6*n ≤ 10*(p+n) := by omega
theorem safe_guard (p n p' n' : Nat) (h : p+n < 64) (hnew : 70 ≤ p') :
    70 + (10*p+6*n) ≤ 10*p'+6*n' := by omega
theorem dense_saving : 70 * 10 = (700 : Nat) := by decide
theorem width_account : 840 + 10 + 44 = (894 : Nat) := by decide
#print axioms ps_zero
#print axioms ps_add
#print axioms transpose
#print axioms mask_transfer
#print axioms terminal_copy
#print axioms repay
#print axioms zero_terminal
#print axioms weighted_zero_upper
#print axioms safe_guard
#print axioms dense_saving
#print axioms width_account
end DualMaskTerminal
