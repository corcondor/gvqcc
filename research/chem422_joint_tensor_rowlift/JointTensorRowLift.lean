import Std
set_option warningAsError true
namespace JointTensorRowLift

/-- A rank-increasing plus transition on two Boolean rank-one tensor terms.
The identity includes constants and diagonal terms, not just a formal exterior
coefficient. A search may use the polar part and account for affine residues. -/
theorem plus_transition (a b d e c f : Bool) :
    ((a && b && c) ^^ (d && e && f)) =
      (((a && (b ^^ e) && c) ^^ (a && e && (c ^^ f))) ^^
        ((a ^^ d) && e && f)) := by
  cases a <;> cases b <;> cases d <;> cases e <;> cases c <;> cases f <;> decide

theorem common_factor_flip (a b d c e : Bool) :
    ((a && b && c) ^^ (a && d && e)) =
      ((a && (b ^^ d) && c) ^^ (a && d && (c ^^ e))) := by
  cases a <;> cases b <;> cases d <;> cases c <;> cases e <;> decide

theorem common_output_flip (a b d e c : Bool) :
    ((a && b && c) ^^ (d && e && c)) =
      (((a ^^ d) && b && c) ^^ (d && (b ^^ e) && c)) := by
  cases a <;> cases b <;> cases d <;> cases e <;> cases c <;> decide

theorem plane_affine (a b : Bool) :
    (a && (a ^^ b)) = (a ^^ (a && b)) := by
  cases a <;> cases b <;> decide

/-- High offsets are fixed within a high-address row. Their product is
constant on that row, but need not be representable in the original cache. -/
def mixed (ha hb u v : Bool) := (ha ^^ u) && (hb ^^ v)

theorem mixed_expand (ha hb u v : Bool) :
    mixed ha hb u v =
      ((((ha && hb) ^^ (ha && v)) ^^ (hb && u)) ^^ (u && v)) := by
  cases ha <;> cases hb <;> cases u <;> cases v <;> decide

theorem row_difference (ha hb u v u0 v0 : Bool) :
    (mixed ha hb u v ^^ mixed ha hb u0 v0) =
      ((((u && v) ^^ (u0 && v0)) ^^ (ha && (v ^^ v0))) ^^
        (hb && (u ^^ u0))) := by
  cases ha <;> cases hb <;> cases u <;> cases v <;>
    cases u0 <;> cases v0 <;> decide

theorem row_projection_linear (x y x0 y0 : Bool) :
    ((x ^^ y) ^^ (x0 ^^ y0)) = ((x ^^ x0) ^^ (y ^^ y0)) := by
  cases x <;> cases y <;> cases x0 <;> cases y0 <;> decide

theorem row_constant_cancels (x x0 c : Bool) :
    ((x ^^ c) ^^ (x0 ^^ c)) = (x ^^ x0) := by
  cases x <;> cases x0 <;> cases c <;> decide

def sumBool : List Bool → Bool
  | [] => false
  | b :: bs => b ^^ sumBool bs

theorem sum_mixed_factor (g : Bool) (bs : List Bool) :
    sumBool (bs.map (fun b => g && b)) = (g && sumBool bs) := by
  induction bs with
  | nil => cases g <;> rfl
  | cons b bs ih =>
    simp only [List.map_cons, sumBool, ih]
    generalize sumBool bs = s
    cases g <;> cases b <;> cases s <;> decide

/-- A checked left-inverse certificate for a concrete row matrix implies
uniqueness of the entire vector of high offsets. This is the mathematical
admission condition; the actual 760 row matrices are checked externally. -/
theorem row_lift_unique (A : α → β) (L : β → α)
    (h : ∀ x, L (A x) = x) (x y : α) (eq : A x = A y) : x = y := by
  calc
    x = L (A x) := (h x).symm
    _ = L (A y) := congrArg L eq
    _ = y := h y

theorem lift_no_free_offset (A : α → β) (L : β → α)
    (h : ∀ x, L (A x) = x) (x y : α) (hne : x ≠ y) :
    A x ≠ A y := by
  intro he
  exact hne (row_lift_unique A L h x y he)

theorem no_lift_after_delete (A : α → β) (L : β → α)
    (h : ∀ x, L (A x) = x) (old : α) (keep : α → Prop)
    (bad : ¬ keep old) :
    ¬ ∃ x, keep x ∧ A x = A old := by
  intro ex
  rcases ex with ⟨x, hk, he⟩
  have hx := row_lift_unique A L h x old he
  exact bad (hx ▸ hk)

/-- Dirty output fanout via two conjugating CX operations. -/
theorem dirty_fanout (x y p : Bool) :
    ((x ^^ p), ((y ^^ x) ^^ (x ^^ p))) = ((x ^^ p), (y ^^ p)) := by
  cases x <;> cases y <;> cases p <;> decide

theorem clean_hmr_repay (a b m phase : Bool) :
    ((phase ^^ (m && (a && b))) ^^ (m && a && b)) = phase := by
  cases a <;> cases b <;> cases m <;> cases phase <;> decide

theorem measured_budget :
    76 * 10 = (760 : Nat) ∧ 82 * 10 = 820 ∧
    1281 + 820 + 1161 = 3262 ∧ 1281 + 1 + 820 + 1161 = 3263 ∧
    1219 * 32 = 39008 ∧ 1219 * 31 = 37789 ∧
    1893 + 1369 = 3262 := by decide

#print axioms plus_transition
#print axioms common_factor_flip
#print axioms common_output_flip
#print axioms plane_affine
#print axioms mixed_expand
#print axioms row_difference
#print axioms row_projection_linear
#print axioms row_constant_cancels
#print axioms sum_mixed_factor
#print axioms row_lift_unique
#print axioms lift_no_free_offset
#print axioms no_lift_after_delete
#print axioms dirty_fanout
#print axioms clean_hmr_repay
#print axioms measured_budget
end JointTensorRowLift
