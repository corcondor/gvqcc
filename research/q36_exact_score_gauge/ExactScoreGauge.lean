import Std
set_option autoImplicit false
namespace ExactScoreGauge

def paid (b : Bool) : Nat := if b then 1 else 0

theorem split_effect (g b f l : Bool) (h : (g && b) = true → f = l) :
    (g && f) = Bool.xor ((g && b) && l) ((g && !b) && f) := by
  cases g <;> cases b <;> cases f <;> cases l <;> simp_all

theorem split_paid (g b : Bool) :
    paid g = paid (g && b) + paid (g && !b) := by
  cases g <;> cases b <;> decide

theorem split_ccx (g b a c t l : Bool)
    (h : (g && b) = true → (a && c) = l) :
    Bool.xor t (g && (a && c)) =
      Bool.xor t (Bool.xor ((g && b) && l) ((g && !b) && (a && c))) := by
  rw [← split_effect g b (a && c) l h]

def rows : List Nat :=
  [68719513602,68870471680,68873237376,68876144352,68878875692,
   68892881776,68905350780,68912385008,68920773436,68943280624,
   68954195136,68975524688,69141606892,69188026204,69441126392,69509276582]

theorem isolate_t_bit : rows.foldl Nat.xor 0 = 134217728 := by decide
theorem cancel_constant : rows.length % 2 = 0 := by decide
theorem bit27 : (2 : Nat)^27 = 134217728 := by decide

def dot : List Bool → (Nat → Bool) → Bool
  | [], _ => false
  | b :: bs, f => Bool.xor (b && f 0) (dot bs (fun i => f (i+1)))

theorem dot_xor (cs : List Bool) (f g : Nat → Bool) :
    dot cs (fun i => Bool.xor (f i) (g i)) =
      Bool.xor (dot cs f) (dot cs g) := by
  induction cs generalizing f g with
  | nil => rfl
  | cons c cs ih =>
    simp only [dot, ih]
    cases c <;> cases f 0 <;> cases g 0 <;>
      cases dot cs (fun i => f (i+1)) <;>
      cases dot cs (fun i => g (i+1)) <;> rfl

#print axioms split_effect
#print axioms split_paid
#print axioms split_ccx
#print axioms isolate_t_bit
#print axioms cancel_constant
#print axioms bit27
#print axioms dot_xor
end ExactScoreGauge
