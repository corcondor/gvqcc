import Lean
set_option autoImplicit false
namespace ContinuantCancel
def State (ι α : Type) := ι → α

theorem commute_disjoint {ι α : Type} (f g : State ι α → State ι α)
    (rf wf rg wg : List ι)
    (ff : ∀ s i, i ∉ wf → f s i = s i)
    (gg : ∀ s i, i ∉ wg → g s i = s i)
    (df : ∀ s t, (∀ i, i ∈ rf ++ wf → s i = t i) → ∀ i, i ∈ wf → f s i = f t i)
    (dg : ∀ s t, (∀ i, i ∈ rg ++ wg → s i = t i) → ∀ i, i ∈ wg → g s i = g t i)
    (hf : ∀ i, i ∈ rf ++ wf → i ∉ wg)
    (hg : ∀ i, i ∈ rg ++ wg → i ∉ wf)
    (s : State ι α) : f (g s) = g (f s) := by
  classical
  funext i
  by_cases hw : i ∈ wf
  · have hn : i ∉ wg := hf i (List.mem_append.mpr (Or.inr hw))
    have eq : ∀ j, j ∈ rf ++ wf → g s j = s j := fun j hj => gg s j (hf j hj)
    exact (df (g s) s eq i hw).trans (gg (f s) i hn).symm
  · by_cases hv : i ∈ wg
    · have eq : ∀ j, j ∈ rg ++ wg → f s j = s j := fun j hj => ff s j (hg j hj)
      exact (ff (g s) i hw).trans (dg (f s) s eq i hv).symm
    · exact (ff (g s) i hw).trans ((gg s i hv).trans (((gg (f s) i hv).trans (ff s i hw)).symm))

theorem cancel_through {α : Type} (f finv g : α → α)
    (inverse : ∀ x, finv (f x) = x)
    (commutes : ∀ x, g (f x) = f (g x))
    (s : α) : finv (g (f s)) = g s := by
  rw [commutes, inverse]

theorem two_shear_inverse (t a : Bool) :
    Bool.xor (Bool.xor t a) a = t := by
  cases t <;> cases a <;> decide

def separated (r w r' w' : List Nat) : Bool :=
    !(r.any fun a => w'.contains a) &&
    !(w.any fun a => r'.contains a) &&
    !(w.any fun a => w'.contains a)

-- Union-of-support certificates for all crossed instructions at the six actual deletions.
theorem cross431 : separated [1] [36]
    [1,35,37,39,41,43,45,47,49,53,55,57,59,61,63,65,67]
    [35,37,38,39,40,41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65,66,67,68] = true := by decide
theorem cross456 : separated [1] [35] [1]
    [37,39,41,43,45,47,49,51,53,55,57,59,61,63,65,67] = true := by decide
theorem cross844 : separated [33] [34] [] [] = true := by decide
theorem cross843 : separated [31,34] [32] [] [] = true := by decide
theorem cross842 : separated [33] [32] [] [] = true := by decide
theorem cross841 : separated [1,3,5,7,9,11,13,15,17,19,21,23,25,27,29,31,32,34]
    [0,2,4,6,8,10,12,14,16,18,20,22,24,26,28,30] [] [] = true := by decide

theorem converter_paid : (80648 : Nat) - 78800 = 1848 := by decide
theorem both_paid : (227537 : Nat) - 2 * 1848 = 223841 := by decide
#print axioms commute_disjoint
#print axioms cancel_through
#print axioms two_shear_inverse
#print axioms cross431
#print axioms cross456
#print axioms cross844
#print axioms cross843
#print axioms cross842
#print axioms cross841
#print axioms converter_paid
#print axioms both_paid
end ContinuantCancel
