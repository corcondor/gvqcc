import NCV.TourFinite
namespace NCV.Tour
open Equiv

def arcs (g : List Arc) : List Arc := g.flatMap (fun (a,b) => [(a,b),(b,a)])

def wt (x : State) (g : List Arc) : ℤ :=
  (g.map fun e => if Hit x e then (-1 : ℤ) else 1).prod

noncomputable def space (A M : Finset ℕ) (j : ℕ) : Finset State := (tours_finite A M j).toFinset

@[simp] lemma mem_space {x : State} {A M : Finset ℕ} {j : ℕ} :
    x ∈ space A M j ↔ Valid A M j x := by
  simp [space,tours]

noncomputable def total (A M : Finset ℕ) (j : ℕ) (g : List Arc) : ℤ :=
  ∑ x ∈ space A M j, wt x g
end NCV.Tour
