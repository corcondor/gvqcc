-- SPDX-License-Identifier: Apache-2.0
namespace GuardedErase

def guardedTarget (g t a b : Bool) : Bool :=
  if g then false else Bool.xor t (a && b)

theorem target_eq (g t a b : Bool) (safe : g = true → t = (a && b)) :
    guardedTarget g t a b = Bool.xor t (a && b) := by
  cases g with
  | false => rfl
  | true =>
    rw [safe rfl]
    cases a <;> cases b <;> decide

theorem phase_eq (t a b r : Bool) (safe : t = (a && b)) :
    Bool.xor (r && t) (r && (a && b)) = false := by
  rw [safe]
  cases a <;> cases b <;> cases r <;> decide

theorem share_product (a b c : Bool) :
    Bool.xor (a && b) (a && c) = (a && Bool.xor b c) := by
  cases a <;> cases b <;> cases c <;> decide

end GuardedErase
