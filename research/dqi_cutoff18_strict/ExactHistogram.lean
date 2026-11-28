import Mathlib
namespace GVQCC.ExactHistogram
variable {K : Type*} [Field K] [DecidableEq K]

-- Subtraction is XOR in the physical characteristic-two field.
theorem anchor_row (r ra c a dl dm : K)
    (ha : ra = dl + a * dm) (hne : c ≠ a) :
    r = dl + c * dm ↔ dm = (r - ra) / (c - a) := by
  constructor
  · intro hr
    apply (eq_div_iff (sub_ne_zero.mpr hne)).2
    rw [hr, ha]
    ring
  · intro hd
    have h := (eq_div_iff (sub_ne_zero.mpr hne)).1 hd
    calc
      r = ra + dm * (c - a) := by linear_combination -h
      _ = dl + c * dm := by rw [ha]; ring

-- Count exact supporting rows by slope multiplicity, not an approximate score.
theorem anchor_support (rows : Finset (K × K)) (ra a dl dm : K)
    (ha : ra = dl + a * dm) (hne : ∀ p ∈ rows, p.1 ≠ a) :
    rows.filter (fun p => p.2 = dl + p.1 * dm) =
    rows.filter (fun p => dm = (p.2 - ra) / (p.1 - a)) := by
  ext p
  simp only [Finset.mem_filter]
  constructor
  · rintro ⟨hp, hz⟩
    exact ⟨hp, (anchor_row p.2 ra p.1 a dl dm ha (hne p hp)).1 hz⟩
  · rintro ⟨hp, hz⟩
    exact ⟨hp, (anchor_row p.2 ra p.1 a dl dm ha (hne p hp)).2 hz⟩

theorem fixed_orbit (r c k dm : K) (h : c + k ≠ 0) :
    r = k * dm + c * dm ↔ dm = r / (c + k) := by
  constructor
  · intro hr
    apply (eq_div_iff h).2
    rw [hr]
    ring
  · intro hd
    have hh := (eq_div_iff h).1 hd
    calc
      r = dm * (c + k) := hh.symm
      _ = k * dm + c * dm := by ring

theorem prune_exception (support best bonus : Nat)
    (h : support + 1 < best) (hb : bonus ≤ 1) :
    support + bonus < best := by omega

theorem conservative_gain (old new oldExtra newExtra : Nat)
    (h : old + 2 ≤ new) (ho : oldExtra ≤ 1) (hn : newExtra ≤ 1) :
    11 * (old + oldExtra) + 11 ≤ 11 * (new + newExtra) := by omega

#print axioms anchor_row
#print axioms anchor_support
#print axioms fixed_orbit
#print axioms prune_exception
#print axioms conservative_gain
end GVQCC.ExactHistogram
