import Std
set_option warningAsError true
namespace LifetimeWeighted

/-- A dirty spectator has arbitrary initial value, not a zero premise. -/
theorem dirty_phase_return (u d p : Bool) :
    ((d ^^ p) ^^ p = d) ∧
      ((u && d) ^^ (u && (d ^^ p)) = (u && p)) := by
  cases u <;> cases d <;> cases p <;> decide

theorem dirty_phase_coeff (c a b d p : Bool) :
    ((c && a && b && d) ^^ (c && a && b && (d ^^ p))) =
      (c && a && b && p) := by
  cases c <;> cases a <;> cases b <;> cases d <;> cases p <;> decide

abbrev Item := Bool × Bool × Bool

def beforePhase : List Item → Bool
  | [] => false
  | (u,d,_) :: xs => (u && d) ^^ beforePhase xs

def afterPhase : List Item → Bool
  | [] => false
  | (u,d,p) :: xs => (u && (d ^^ p)) ^^ afterPhase xs

def wantedPhase : List Item → Bool
  | [] => false
  | (u,_,p) :: xs => (u && p) ^^ wantedPhase xs

/-- All borrowed coordinates can be arbitrary and correlated. -/
theorem echo_list (xs : List Item) :
    (beforePhase xs ^^ afterPhase xs) = wantedPhase xs := by
  induction xs with
  | nil => rfl
  | cons t xs ih =>
    rcases t with ⟨u,d,p⟩
    simp only [beforePhase,afterPhase,wantedPhase]
    generalize h₁ : beforePhase xs = a at ih ⊢
    generalize h₂ : afterPhase xs = b at ih ⊢
    rw [← ih]
    cases u <;> cases d <;> cases p <;> cases a <;> cases b <;> decide

/-- HMR refund is exact for either measurement outcome. -/
theorem clean_refund (a b m p : Bool) :
    ((p ^^ (m && (a && b))) ^^ (m && a && b)) = p := by
  cases a <;> cases b <;> cases m <;> cases p <;> decide

/-- A shift transported through a linear XOR update. -/
theorem cx_transport (a b x y : Bool) :
    ((a ^^ x) ^^ (b ^^ y)) = ((a ^^ b) ^^ (x ^^ y)) := by
  cases a <;> cases b <;> cases x <;> cases y <;> decide

/-- Moving an increment past a nonlinear control needs an additional term. -/
theorem nonlinear_transport (a b x y : Bool) :
    (((a ^^ x) && (b ^^ y)) ^^ (a && b)) =
       (((a && y) ^^ (x && b)) ^^ (x && y)) := by
  cases a <;> cases b <;> cases x <;> cases y <;> decide

theorem phase_transport (a b x y c : Bool) :
    ((c && (a ^^ x) && (b ^^ y)) ^^ (c && a && b)) =
       (c && (((a && y) ^^ (x && b)) ^^ (x && y))) := by
  cases a <;> cases b <;> cases x <;> cases y <;> cases c <;> decide

/-- A reset destroys an increment on that coordinate; ignoring phase is not
    sufficient to transport an inverse update across this boundary. -/
def resetBit (_ : Bool) : Bool := false
theorem reset_erases (a x : Bool) : resetBit (a ^^ x) = resetBit a := rfl

theorem reset_not_injective : resetBit true = resetBit false ∧ true ≠ false := by
  decide

/-- Fixed 8+4 ANF split: 247 low products, four transient DFS flags.
    All slots use the same split; additional clean lines avoid dirty echoes. -/
def rootPaid (work : Nat) : Nat :=
    let clean := work - 4
    clean + 2 * (247 - clean) + 2 * 12 * 15

theorem root_counts : rootPaid 47 = 811 ∧ rootPaid 59 = 799 ∧
    rootPaid 60 = 798 ∧ rootPaid 72 = 786 := by decide

theorem root_count_monotone (n : Nat) (hlo : 26 ≤ n) (hhi : n < 251) :
    rootPaid n = rootPaid (n+1) + 1 := by
  simp only [rootPaid]
  omega

theorem measured_widths :
    840 + 42 = (882 : Nat) ∧ 42 + 5 = 47 ∧ 42 + 17 = 59 ∧
    840 + 55 = 895 ∧ 55 + 5 = 60 ∧ 55 + 17 = 72 := by decide

theorem measured_paid :
    3247 + 34 * rootPaid 47 + rootPaid 59 + 17*41 + 3247 = (35564 : Nat) ∧
    3247 + 34 * rootPaid 60 + rootPaid 72 + 17*41 + 3247 = 35109 := by decide

/-- On the measured fresh panel only, assume replacement of exactly the
    attributed phase work and no change to other executed paid costs. -/
theorem fresh_budget_882 (connectorTotal : Nat) :
    161845427 - 22619124 + 512*35564 + connectorTotal < 512*316000 ↔
      connectorTotal < 4356929 := by omega

theorem fresh_budget_895 (connectorTotal : Nat) :
    161845427 - 22619124 + 512*35109 + connectorTotal < 512*316000 ↔
      connectorTotal < 4589889 := by omega

theorem instruction_budget :
    (498903339 : Nat) < 499000000 ∧
    499000000 - 498903339 = 96661 ∧
    498903339 - 181125 + 5176615 = 503898829 ∧
    503898829 - 499000000 = 4898829 ∧
    498903339 - 4643652 + 5176615 = 499436302 := by decide

#print axioms dirty_phase_return
#print axioms dirty_phase_coeff
#print axioms echo_list
#print axioms clean_refund
#print axioms cx_transport
#print axioms nonlinear_transport
#print axioms phase_transport
#print axioms reset_erases
#print axioms reset_not_injective
#print axioms root_counts
#print axioms root_count_monotone
#print axioms measured_widths
#print axioms measured_paid
#print axioms fresh_budget_882
#print axioms fresh_budget_895
#print axioms instruction_budget
end LifetimeWeighted
