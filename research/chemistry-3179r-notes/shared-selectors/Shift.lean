-- Lean 4.35.0, no Mathlib.
namespace Shift
def gate (h g a c : Bool) := (h ^^ a) && (g ^^ c)
theorem toggle (h g a c d : Bool) :
    (gate (h ^^ d) g a c ^^ (g && d)) =
      (gate h g a c ^^ (c && d)) := by decide +revert
-- XOR two rows with the same first selector. The c-error is the difference
-- of the first factors if a and c are disjoint.
theorem merge (h k t g j a c : Bool) (dis : (a && c) = false) :
    (gate t (g ^^ j) a c ^^ (gate h g a c ^^ gate k j a c)) =
    (((t && (g ^^ j)) ^^ ((h && g) ^^ (k && j))) ^^ (c && (t ^^ h ^^ k))) := by
  revert h k t g j a c
  decide
-- On an indicator, the bilinear cross-term must be included.
theorem fan (a b i u v : Bool) :
  (((a ^^ (i && u)) && (b ^^ (i && v))) ^^ (a && b)) =
  (i && ((u && b) ^^ (v && a) ^^ (u && v))) := by decide +revert
theorem hmr_mask (m p q : Bool) :
  ((m && (p && q)) ^^ (m && (p && q))) = false := by decide +revert
theorem fanout (x y p : Bool) :
  ((y ^^ x) ^^ (x ^^ p)) = (y ^^ p) := by decide +revert
end Shift
