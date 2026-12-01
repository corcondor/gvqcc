import Lean
set_option autoImplicit false
namespace TemporalCache
theorem threshold_compress (a b c : Bool) :
    (a = true → b = true) → (b = true → c = true) →
    a = (b && !(a != c)) := by
  cases a <;> cases b <;> cases c <;> decide
theorem cache_two_guards (g h p q t u : Bool) :
    (g = true → h = true → p = q) →
    let cached := g && p
    let atSecond := if g then cached else h && q
    (t != cached, u != (h && atSecond)) =
      (t != (g && p), u != (h && q)) := by
  cases g <;> cases h <;> cases p <;> cases q <;>
    cases t <;> cases u <;> decide
theorem cache_phase (g h p q m n : Bool) :
    (g = true → h = true → p = q) →
    let c := g && p
    let d := if g then c else h && q
    let early := (g && !h) && m
    let late := h && n
    (((early && c) != (early && p)) != ((late && d) != (late && q))) = false := by
  cases g <;> cases h <;> cases p <;> cases q <;>
    cases m <;> cases n <;> decide
theorem affine_move (a b rest p : Bool) (relation : a = (b != rest)) :
    (b != rest, p) = (a, p) :=
  congrArg (fun x => (x,p)) relation.symm
theorem cached_paid (g h : Bool) :
    (if g then 1 else 0 : Nat) + (if h then 1 else 0 : Nat) =
    (if g || h then 1 else 0 : Nat) + (if g && h then 1 else 0 : Nat) := by
  cases g <;> cases h <;> decide
#print axioms threshold_compress
#print axioms cache_two_guards
#print axioms cache_phase
#print axioms affine_move
#print axioms cached_paid
end TemporalCache
