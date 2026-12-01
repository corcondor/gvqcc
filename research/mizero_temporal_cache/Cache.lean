import Lean
set_option autoImplicit false
namespace TemporalCache
-- Boolean phase exponents, with addition in F_2.
theorem threshold_compress (a b c : Bool)
    (hab : a = true → b = true) (hbc : b = true → c = true) :
    a = (b && !(a != c)) := by
  cases a <;> cases b <;> cases c <;> simp_all

theorem cache_two_guards (g h p q t u : Bool)
    (agree : g = true → h = true → p = q) :
    let cached := g && p
    let atSecond := if g then cached else h && q
    (t != cached, u != (h && atSecond)) =
      (t != (g && p), u != (h && q)) := by
  cases g <;> cases h <;> cases p <;> cases q <;>
    cases t <;> cases u <;> simp_all

theorem cache_phase (g h p q m n : Bool)
    (agree : g = true → h = true → p = q) :
    let c := g && p
    let d := if g then c else h && q
    let early := (g && !h) && m
    let late := h && n
    (((early && c) != (early && p)) != ((late && d) != (late && q))) = false := by
  cases g <;> cases h <;> cases p <;> cases q <;>
    cases m <;> cases n <;> simp_all

theorem affine_move (a b rest p : Bool) (relation : a = (b != rest)) :
    (b != rest, p) = (a, p) := by simp [relation]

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
