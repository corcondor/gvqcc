import Std
set_option autoImplicit false
namespace Union14

def best : List Nat → Nat
  | [] => 0
  | x :: xs => max x (best xs)

theorem member_le (xs : List Nat) (v : Nat) (h : v ∈ xs) : v ≤ best xs := by
  induction xs with
  | nil => simp at h
  | cons x xs ih =>
    change v ≤ max x (best xs)
    rcases List.mem_cons.mp h with h | h
    · subst v
      exact Nat.le_max_left _ _
    · exact Nat.le_trans (ih h) (Nat.le_max_right _ _)

theorem bounded (xs : List Nat) (b : Nat) (h : ∀ v, v ∈ xs → v ≤ b) : best xs ≤ b := by
  induction xs with
  | nil => exact Nat.zero_le b
  | cons x xs ih =>
    have hx : x ≤ b := h x (by simp)
    have ht : best xs ≤ b := ih (fun v hv => h v (by simp [hv]))
    change max x (best xs) ≤ b
    omega

theorem union_dominates (xs ys : List Nat) (h : ∀ v, v ∈ xs → v ∈ ys) : best xs ≤ best ys :=
  bounded xs (best ys) (fun v hv => member_le ys v (h v hv))

def weighted11 : List (Nat × Nat × Bool) :=
  [(0,0,false),(0,1,false),(0,31,false),(0,137,false),(0,521,false),(0,1021,false),
   (0,2047,false),(9,0,false),(0,0,true),(0,137,true),(0,1021,true)]
def unionCharts : List (Nat × Nat × Bool) :=
  weighted11 ++ [(6,0,true),(11,3609,false),(0,31,true)]
def feedbackCharts : List (Nat × Nat × Bool) :=
  [(0,0,false),(0,521,false),(9,0,false),(0,137,true),(6,0,true),
   (0,1021,true),(11,3609,false),(0,31,true)]
theorem weighted_in_union : weighted11.all (fun c => unionCharts.contains c) = true := by decide
theorem feedback_in_union : feedbackCharts.all (fun c => unionCharts.contains c) = true := by decide
theorem chart_count : unionCharts.length = 14 := by decide
theorem measured_paired_gain : (161846928 - 161845256 : Nat) = 1672 := by decide
theorem measured_weighted_gain : (161845872 - 161845256 : Nat) = 616 := by decide
#print axioms member_le
#print axioms bounded
#print axioms union_dominates
#print axioms weighted_in_union
#print axioms feedback_in_union
#print axioms chart_count
#print axioms measured_paired_gain
#print axioms measured_weighted_gain
end Union14
