import Init.Omega

namespace NormDualMask

theorem phase_split_bit (amplitude original lifted : Bool) :
    ((amplitude && (original ^^ lifted)) ^^ (amplitude && lifted)) =
      (amplitude && original) := by
  cases amplitude <;> cases original <;> cases lifted <;> rfl

def phaseSum : List (Bool × Bool × Bool) → (Bool → Bool → Bool) → Bool
  | [], _ => false
  | (amplitude, mask, lift) :: tail, choose =>
    (amplitude && choose mask lift) ^^ phaseSum tail choose

theorem phase_split (rows : List (Bool × Bool × Bool)) :
    (phaseSum rows (· ^^ ·) ^^ phaseSum rows (fun _ lift => lift)) =
      phaseSum rows (fun mask _ => mask) := by
  induction rows with
  | nil => rfl
  | cons row tail ih =>
    rcases row with ⟨amp, mask, lift⟩
    simp only [phaseSum]
    rw [← ih]
    generalize phaseSum tail (· ^^ ·) = a
    generalize phaseSum tail (fun _ lift => lift) = b
    cases amp <;> cases mask <;> cases lift <;> cases a <;> cases b <;> rfl

theorem restore_mask (m p : Bool) : ((m ^^ p) ^^ p) = m := by
  cases m <;> cases p <;> rfl

theorem radix_exponent (a b c d : Nat) :
    ((a+5*b)*(c+13*d)) % 65 = (a*(c+13*d)+5*b*c) % 65 := by
  rw [Nat.add_mul, Nat.mul_add (5*b) c (13*d)]
  have h : (5*b)*(13*d) = 65*(b*d) := by
    calc
      _ = (5*13)*(b*d) := by ac_rfl
      _ = _ := rfl
  rw [h, ← Nat.add_assoc]
  omega

theorem coset_index (i : Nat) (valid : i < 4095) :
    i % 63 + 63*(i/63) = i ∧ i/63 < 65 := by omega

theorem positive_exponent (k : Nat) (bound : k < 65) :
    (if k=0 then 65 else k) % 65 = k := by
  by_cases h : k=0
  · simp [h]
  · simp [h, Nat.mod_eq_of_lt bound]

end NormDualMask
