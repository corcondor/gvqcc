import Std

namespace StreamedDictionary

theorem xor_interchange (a b c d : Bool) :
    ((a ^^ b) ^^ (c ^^ d)) = ((a ^^ c) ^^ (b ^^ d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem echo_atom (d p f : Bool) :
    ((f && d) ^^ (f && (d ^^ p))) = (f && p) := by
  cases d <;> cases p <;> cases f <;> decide

theorem restore (d p : Bool) : ((d ^^ p) ^^ p) = d := by
  cases d <;> cases p <;> decide

theorem streamed_cross (d a b : Bool) :
    ((d ^^ (a && b)) ^^ (a && b)) = d := by
  cases d <;> cases a <;> cases b <;> decide

theorem hmr_local (a b m : Bool) :
    ((m && (a && b)) ^^ ((m && a) && b)) = false := by
  cases a <;> cases b <;> cases m <;> decide

structure Entry where
  d : Bool
  p : Bool
  f : Bool

def before : List Entry → Bool
  | [] => false
  | e :: es => (e.f && e.d) ^^ before es

def after : List Entry → Bool
  | [] => false
  | e :: es => (e.f && (e.d ^^ e.p)) ^^ after es

def wanted : List Entry → Bool
  | [] => false
  | e :: es => (e.f && e.p) ^^ wanted es

theorem dictionary_echo (es : List Entry) :
    (before es ^^ after es) = wanted es := by
  induction es with
  | nil => rfl
  | cons e es ih =>
    simp only [before, after, wanted]
    calc
      _ = (((e.f && e.d) ^^ (e.f && (e.d ^^ e.p))) ^^
          (before es ^^ after es)) := xor_interchange _ _ _ _
      _ = _ := by rw [echo_atom, ih]

theorem local_budget : 11 + 2 * (11 + 225) + 2 * 12 * 15 = (843 : Nat) := by decide

theorem module_budget : 34 * 843 + 831 + 17 * (41 + 3 * 42) = (32332 : Nat) := by decide

theorem clean_budget : 10 + 17 - 12 = (15 : Nat) := by decide

theorem full_conditional_budget (overhead : Nat) :
    161845427 - 22619124 + 512 * 32332 + overhead < 512 * 316000 ↔
      overhead < 6011713 := by omega

#print axioms xor_interchange
#print axioms echo_atom
#print axioms restore
#print axioms streamed_cross
#print axioms hmr_local
#print axioms dictionary_echo
#print axioms local_budget
#print axioms module_budget
#print axioms clean_budget
#print axioms full_conditional_budget
end StreamedDictionary
