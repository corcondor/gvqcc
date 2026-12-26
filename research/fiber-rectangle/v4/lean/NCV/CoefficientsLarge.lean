import NCV.Polynomial
import NCV.Certificates
import Mathlib.Tactic.Eval

namespace NCV.Tour

set_option Elab.async false
set_option maxHeartbeats 100000000
set_option maxRecDepth 10000

/- Split the first few edges into individual contraction branches. Each branch
is small enough that the kernel can normalize it with bounded memory. -/
private def branch (a b : ℕ) (g : List Arc) : Poly :=
  poly (arcs g).length {b} ((arcs g).filterMap (adjust a b))

private theorem expand_cons (a b : ℕ) (g : List Arc) (h : a ≠ b) :
    expansion ((a,b)::g) =
    addP (addP (expansion g) ((0,[]) :: scale (-2 * scalar b a (arcs g)) (branch b a g)))
      ((0,[]) :: scale (-2 * scalar a b ((b,a)::arcs g))
        (addP (branch a b g) [(loopTerm b {b} ((arcs g).filterMap (adjust a b)),[])])) := by
  have hadj : adjust a b (b,a) = some (b,b) := by simp [adjust, h, h.symm]
  change poly ((arcs g).length + 2) ∅ ((a,b)::(b,a)::arcs g) = _
  rw [poly, if_neg h, poly, if_neg h.symm, List.filterMap_cons, hadj]
  simp only [Finset.erase_empty, Option.elim_some]
  rw [poly, if_pos rfl]
  rfl

/- `eval%` only suggests the intermediate coefficient literals. Each one is
checked independently against `poly` by `decide +kernel`; the final table
is stated explicitly. -/
private def tailA3 := Certificates.treeA.drop 3
private def tailA2 := (1, 2) :: tailA3
private def tailA1 := (0, 1) :: tailA2

private theorem fwdA3 : branch 1 2 tailA3 = eval% branch 1 2 tailA3 :=
  by decide +kernel
private theorem revA3 : branch 2 1 tailA3 = eval% branch 2 1 tailA3 :=
  by decide +kernel
private theorem fwdA2 : branch 0 1 tailA2 = eval% branch 0 1 tailA2 :=
  by decide +kernel
private theorem revA2 : branch 1 0 tailA2 = eval% branch 1 0 tailA2 :=
  by decide +kernel
private theorem fwdA1 : branch 0 8 tailA1 = eval% branch 0 8 tailA1 :=
  by decide +kernel
private theorem revA1 : branch 8 0 tailA1 = eval% branch 8 0 tailA1 :=
  by decide +kernel
private theorem restA : expansion tailA3 = eval% expansion tailA3 := by decide +kernel

theorem treeA_coeff : expansion Certificates.treeA =
    [(0, [1]), (44, [0, -44]), (0, [0, 112, 656]), (0, [0, -224, -2752, -3904]),
      (0, [0, 416, 6720, 18944, 8192]), (0, [0, -640, -11776, -46080, -33792, -4096]),
      (0, [0, 512, 15872, 65024, 58368, 8192]), (0, [0, 0, -13312, -53248, -40960, -4096]),
      (0, [0, 0, 4096, 18432, 8192])] := by
  change expansion ((0, 8) :: tailA1) = _
  rw [expand_cons 0 8 tailA1 (by decide), fwdA1, revA1, tailA1]
  rw [expand_cons 0 1 tailA2 (by decide), fwdA2, revA2, tailA2]
  rw [expand_cons 1 2 tailA3 (by decide), fwdA3, revA3, restA]
  decide +kernel

private def tailB3 := Certificates.treeB.drop 3
private def tailB2 := (0, 1) :: tailB3
private def tailB1 := (0, 10) :: tailB2

private theorem fwdB3 : branch 0 1 tailB3 = eval% branch 0 1 tailB3 :=
  by decide +kernel
private theorem revB3 : branch 1 0 tailB3 = eval% branch 1 0 tailB3 :=
  by decide +kernel
private theorem fwdB2 : branch 0 10 tailB2 = eval% branch 0 10 tailB2 :=
  by decide +kernel
private theorem revB2 : branch 10 0 tailB2 = eval% branch 10 0 tailB2 :=
  by decide +kernel
private theorem fwdB1 : branch 0 6 tailB1 = eval% branch 0 6 tailB1 :=
  by decide +kernel
private theorem revB1 : branch 6 0 tailB1 = eval% branch 6 0 tailB1 :=
  by decide +kernel
private theorem restB : expansion tailB3 = eval% expansion tailB3 := by decide +kernel

theorem treeB_coeff : expansion Certificates.treeB =
    [(0, [1]), (44, [0, -44]), (0, [0, 112, 656]), (0, [0, -224, -2752, -3904]),
      (0, [0, 416, 6720, 18944, 8192]), (0, [0, -640, -11776, -46080, -33792, -4096]),
      (0, [0, 512, 15872, 65024, 58368, 8192]), (0, [0, 0, -13312, -53248, -40960, -4096]),
      (0, [0, 0, 4096, 18432, 8192])] := by
  change expansion ((0, 6) :: tailB1) = _
  rw [expand_cons 0 6 tailB1 (by decide), fwdB1, revB1, tailB1]
  rw [expand_cons 0 10 tailB2 (by decide), fwdB2, revB2, tailB2]
  rw [expand_cons 0 1 tailB3 (by decide), fwdB3, revB3, restB]
  decide +kernel

/-- The tree pair has equal coefficient tables before specializing either parameter. -/
theorem coefficients_tree : expansion Certificates.treeA = expansion Certificates.treeB :=
  treeA_coeff.trans treeB_coeff.symm

end NCV.Tour
