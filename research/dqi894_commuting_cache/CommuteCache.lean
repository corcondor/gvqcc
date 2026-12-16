import Std
set_option warningAsError true
namespace CommuteCache
def add (s t : Nat → Bool) : Nat → Bool := fun i => s i != t i
theorem add_commute (s a b : Nat → Bool) :
  add (add s a) b = add (add s b) a := by
  funext i
  unfold add
  cases s i <;> cases a i <;> cases b i <;> decide
theorem dependent_translation (s : Nat → Bool) (f g : (Nat → Bool) → Nat → Bool)
    (hf : f (add s (g s)) = f s) (hg : g (add s (f s)) = g s) :
    add (add s (f s)) (g (add s (f s))) = add (add s (g s)) (f (add s (g s))) := by
  rw [hf, hg]
  exact add_commute s (f s) (g s)
theorem disjoint_sources (a b x : Bool) : ((x != a) != b) = ((x != b) != a) := by
  cases a <;> cases b <;> cases x <;> decide
theorem shared_target (a b c x : Bool) :
    ((x != (a && b)) != (a && c)) = (x != (a && (b != c))) := by
  cases a <;> cases b <;> cases c <;> cases x <;> decide
theorem lifetime_delta : (71 - 70 : Nat) * 64 * 2 = 128 := by decide
theorem converter_delta : (78800 : Nat) - 78736 = 64 := by decide
theorem four_profiles :
  ([223841,228225,243453,274497].map (fun n : Nat => n-128)) =
   [223713,228097,243325,274369] := by decide
#print axioms add_commute
#print axioms dependent_translation
#print axioms disjoint_sources
#print axioms shared_target
#print axioms lifetime_delta
#print axioms converter_delta
#print axioms four_profiles
end CommuteCache
