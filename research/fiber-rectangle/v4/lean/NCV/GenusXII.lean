import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith

/-!
# Face charges and the rim genus obstruction (Part XII)

We work with the finite data extracted from a cellular embedding: closed signed
rim runs, one sign on each spoke at each hub, corner-incidence counts, and Euler's
identity. We do not construct this data from a graph or prove cellularity here.
Charges are multiplied by `2*n` throughout. All counts are of occurrences.
-/

namespace NCV.GenusXII

/-- A run contains `extra + 1` rim edges and `extra` rim--rim corners. -/
structure Run where
  forward : Bool
  extra : ℕ

def signed (b : Bool) (a : ℕ) : ℤ := if b then a else -(a : ℤ)

def displacement : List Run → ℤ
  | [] => 0
  | r :: rs => signed r.forward (r.extra + 1) + displacement rs

def rimCorners : List Run → ℕ
  | [] => 0
  | r :: rs => r.extra + rimCorners rs

/-- The outward signs at a transition from `a` to `b` are `!a` and `b`.
They agree exactly when the direction of travel changes. -/
def change (a b : Bool) : ℕ := if a = b then 0 else 1

theorem change_eq_same_outward (a b : Bool) :
    change a b = if (!a) = b then 1 else 0 := by
  cases a <;> cases b <;> rfl

/-- Count switches starting at `r`, following `rs` and ending at `stop`.
Set `stop = r.forward` to include the last-to-first transition. -/
def switches (stop : Bool) (r : Run) : List Run → ℕ
  | [] => change r.forward stop
  | s :: ss => change r.forward s.forward + switches stop s ss

private theorem switches_cases (stop : Bool) (r : Run) (rs : List Run) :
    (switches stop r rs = 0 ∧ r.forward = stop ∧
      displacement (r :: rs) = signed stop (rimCorners (r :: rs) + (r :: rs).length)) ∨
    (switches stop r rs = 1 ∧ r.forward ≠ stop) ∨ 2 ≤ switches stop r rs := by
  induction rs generalizing r with
  | nil =>
    by_cases h : r.forward = stop
    · left; simp [switches, change, h, displacement, rimCorners]
    · right; left; simp [switches, change, h]
  | cons s ss ih =>
    rw [switches]
    rcases ih s with ⟨hz, he, hd⟩ | ⟨ho, he⟩ | ht
    · by_cases h : r.forward = stop
      · left
        refine ⟨by simp [change, he, h, hz], h, ?_⟩
        rw [displacement, hd, rimCorners, List.length_cons, h]
        cases stop <;> simp [signed, rimCorners] <;> omega
      · right; left; simp [change, he, h, hz]
    · by_cases h : r.forward = s.forward
      · right; left; simp [change, h, ho, he]
      · right; right; simp [change, h, ho]
    · right; right; omega

/-- A nonempty cyclic word has at least two changes unless its net signed
length is the full length with one sign. -/
theorem cyclic_switches (r : Run) (rs : List Run) :
    2 ≤ switches r.forward r rs ∨
    (switches r.forward r rs = 0 ∧ displacement (r :: rs) =
      signed r.forward (rimCorners (r :: rs) + (r :: rs).length)) := by
  rcases switches_cases r.forward r rs with ⟨hz, _, hd⟩ | ⟨_, h⟩ | ht
  · exact .inr ⟨hz, hd⟩
  · exact (h rfl).elim
  · exact .inl ht

/-- For `n ≥ 2` the baseline is two per rim--rim or hub corner. Switching
upgrades the hub corner from two to `n`; a run of length `a` therefore costs either
`2*(a-1)+2` or `2*(a-1)+n`. -/
structure Counts where
  rim : ℕ
  hub : ℕ
  good : ℕ

def Counts.charge (n : ℕ) (c : Counts) : ℕ :=
  2 * (c.rim + c.hub) + (n - 2) * c.good

def runCounts (r : Run) (rs : List Run) : Counts :=
  ⟨rimCorners (r :: rs), (r :: rs).length, switches r.forward r rs⟩

theorem run_charge {n : ℕ} (r : Run) (rs : List Run)
    (closed : (n : ℤ) ∣ displacement (r :: rs)) :
    2 * n ≤ (runCounts r rs).charge n := by
  simp only [runCounts, Counts.charge]
  rcases cyclic_switches r rs with ht | ⟨_, hd⟩
  · have := Nat.mul_le_mul_left (n - 2) ht
    cases rs with
    | nil => simp [switches, change] at ht
    | cons s ss => simp only [List.length_cons]; omega
  · rw [hd] at closed
    have hdvd : n ∣ rimCorners (r :: rs) + (r :: rs).length := by
      apply Int.natCast_dvd_natCast.mp
      cases h : r.forward
      · rw [h] at closed; exact dvd_neg.mp closed
      · rw [h] at closed; exact closed
    have := Nat.le_of_dvd (by rw [List.length_cons]; omega) hdvd
    omega

/-- Literal transition cost in the direction-of-travel convention. -/
def sector (n : ℕ) (a b : Bool) : ℕ := if a = b then 2 else n

/-- Charge each run for its internal corners and the following hub corner. -/
def pathCost (n : ℕ) (stop : Bool) (r : Run) : List Run → ℕ
  | [] => 2 * r.extra + sector n r.forward stop
  | s :: ss => 2 * r.extra + sector n r.forward s.forward + pathCost n stop s ss

theorem pathCost_eq {n : ℕ} (hn : 2 ≤ n) (stop : Bool) (r : Run) (rs : List Run) :
    pathCost n stop r rs = 2 * (rimCorners (r :: rs) + (r :: rs).length) +
      (n - 2) * switches stop r rs := by
  have cost (a b : Bool) : sector n a b = 2 + (n - 2) * change a b := by
    by_cases h : a = b <;> simp [sector, change, h]
    omega
  induction rs generalizing r with
  | nil => simp [pathCost, cost, rimCorners, switches]; omega
  | cons s ss ih =>
    rw [pathCost, cost, ih, switches, Nat.mul_add (n - 2)]
    simp only [rimCorners, List.length_cons]; omega

/-- Every closed cyclic run list incurs at least `2*n`, including the cost of
its final transition back to the initial direction. -/
theorem cyclic_cost {n : ℕ} (hn : 2 ≤ n) (r : Run) (rs : List Run)
    (closed : (n : ℤ) ∣ displacement (r :: rs)) : 2 * n ≤ pathCost n r.forward r rs := by
  rw [pathCost_eq hn]
  exact run_charge r rs closed

/-- Either a pure rim circuit, or a nonempty cyclic list of runs with a hub
between each consecutive pair. The index returns to its starting value. -/
inductive Face (n : ℕ) where
  | pure (len : ℕ) (pos : 0 < len) (closed : n ∣ len)
  | mixed (r : Run) (rs : List Run) (closed : (n : ℤ) ∣ displacement (r :: rs))

def Face.counts {n : ℕ} : Face n → Counts
  | .pure len _ _ => ⟨len, 0, 0⟩
  | .mixed r rs _ => runCounts r rs

theorem face_charge {n : ℕ} (f : Face n) : 2 * n ≤ f.counts.charge n := by
  cases f with
  | pure len pos closed =>
    simpa [Face.counts, Counts.charge] using Nat.mul_le_mul_left 2 (Nat.le_of_dvd pos closed)
  | mixed r rs closed => exact run_charge r rs closed

/-- One side of each spoke, in cyclic order. The other side has the opposite
sign, so same-outward-sign corners are counted by changes in these three bits. -/
structure Hub where
  a : Bool
  b : Bool
  c : Bool

def Hub.good (h : Hub) : ℕ := change h.a h.b + change h.b h.c + change h.c h.a

theorem hub_good_le (h : Hub) : h.good ≤ 2 := by
  rcases h with ⟨a, b, c⟩
  cases a <;> cases b <;> cases c <;> decide

/-- The three sectors at a hub contribute at most `1 + 1/n` unscaled. -/
theorem hub_charge {n : ℕ} (hn : 2 ≤ n) (h : Hub) :
    sector n h.a h.b + sector n h.b h.c + sector n h.c h.a ≤ 2 * n + 2 := by
  rcases h with ⟨a, b, c⟩
  cases a <;> cases b <;> cases c <;> simp [sector] <;> omega

/-- The three double counts needed from the embedding. Rim--spoke corners
are not recorded, since their charge is zero. -/
structure Incidences (n R H F : ℕ) where
  face : Fin F → Face n
  hub : Fin H → Hub
  rim_total : ∑ i, (face i).counts.rim = R
  hub_total : ∑ i, (face i).counts.hub = 3 * H
  good_total : ∑ i, (face i).counts.good = ∑ j, (hub j).good

variable {n R H F V E g t : ℕ}

/-- The scaled charges give `F ≤ (1 + 4/n) H` without division. -/
theorem face_bound (hn : 4 ≤ n) (hr : R = 3 * H) (d : Incidences n R H F) :
    n * F ≤ (n + 4) * H := by
  have lower : ∑ _i : Fin F, 2 * n ≤ ∑ i, (d.face i).counts.charge n :=
    Finset.sum_le_sum fun i _ => face_charge (d.face i)
  have upper : ∑ j, (d.hub j).good ≤ ∑ _j : Fin H, 2 :=
    Finset.sum_le_sum fun j _ => hub_good_le (d.hub j)
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,
    Counts.charge, Finset.sum_add_distrib, ← Finset.mul_sum, d.rim_total,
    d.hub_total, d.good_total, hr] at lower upper
  have bonus := Nat.mul_le_mul_left (n - 2) upper
  have h : (n - 2) * (H * 2) + 2 * (H * 2) = n * (H * 2) := by
    rw [← Nat.add_mul, Nat.sub_add_cancel (by omega : 2 ≤ n)]
  linarith only [lower, bonus, h]

/-- One spoke per rim vertex and three per hub, plus the cubic handshake. -/
theorem trivalent_counts (hr : R = 3 * H) (hv : V = R + H) (he : 2 * E = 3 * V) :
    V = 4 * H ∧ E = 6 * H := by omega

/-- Euler's identity and the face bound, with no divisibility assumption on `H`. -/
theorem euler_bound (hn : 4 ≤ n) (hr : R = 3 * H) (hv : V = R + H)
    (he : 2 * E = 3 * V) (euler : V + F + 2 * g = 2 + E)
    (hf : n * F ≤ (n + 4) * H) :
    2 * n + (n - 4) * H ≤ n * (2 * g) := by
  obtain ⟨v, e⟩ := trivalent_counts hr hv he
  rw [v, e] at euler
  have h : (n - 4) * H + 4 * H = n * H := by
    rw [← Nat.add_mul, Nat.sub_add_cancel hn]
  linarith only [congrArg (n * ·) euler, h, hf]

/-- Only `H ≥ n` is needed for the rounded lower bound. -/
theorem genus_bound (hn : 4 ≤ n) (hh : n ≤ H) (hr : R = 3 * H) (hv : V = R + H)
    (he : 2 * E = 3 * V) (euler : V + F + 2 * g = 2 + E) (d : Incidences n R H F) :
    (n + 1) / 2 - 1 ≤ g := by
  have hb := euler_bound hn hr hv he euler (face_bound hn hr d)
  have h : 2 + (n - 4) ≤ 2 * g := by
    apply Nat.le_of_mul_le_mul_left _ (by omega : 0 < n)
    rw [Nat.mul_add, Nat.mul_comm n 2, Nat.mul_comm n (n - 4)]
    exact le_trans (Nat.add_le_add_left (Nat.mul_le_mul_left _ hh) _) hb
  omega

/-- Stronger, order-sensitive bound when there are `t` hubs per index. -/
theorem genus_bound_multiple (hn : 4 ≤ n) (hh : H = n * t) (hr : R = 3 * H)
    (hv : V = R + H) (he : 2 * E = 3 * V) (euler : V + F + 2 * g = 2 + E)
    (d : Incidences n R H F) : 2 + (n - 4) * t ≤ 2 * g := by
  have hb := euler_bound hn hr hv he euler (face_bound hn hr d)
  apply Nat.le_of_mul_le_mul_left _ (by omega : 0 < n)
  rwa [hh, Nat.mul_comm 2 n, Nat.mul_left_comm (n - 4) n, ← Nat.mul_add] at hb

/-- Column counts. `spokes` comes from counting the two ends of each spoke;
`successive` from matching outgoing to incoming rim edges. We need not use the
wrap-around column equality. -/
structure IndexProfile (n R H : ℕ) where
  rim : Fin n → ℕ
  hub : Fin n → ℕ
  rim_total : ∑ i, rim i = R
  hub_total : ∑ i, hub i = H
  spokes : ∀ i, rim i = 3 * hub i
  successive : ∀ i j, i.val + 1 = j.val → rim i = rim j

theorem index_counts (hn : 0 < n) (p : IndexProfile n R H) :
    R = 3 * H ∧ ∃ t, H = n * t := by
  constructor
  · calc
      R = ∑ i, p.rim i := p.rim_total.symm
      _ = ∑ i, 3 * p.hub i := Finset.sum_congr rfl fun i _ => p.spokes i
      _ = 3 * H := by rw [← Finset.mul_sum, p.hub_total]
  · cases n with
    | zero => omega
    | succ k =>
      have hconst (i : Fin (k+1)) : p.hub i = p.hub 0 := by
        induction i using Fin.induction with
        | zero => rfl
        | succ j ih =>
          have eq := p.successive j.castSucc j.succ rfl
          rw [p.spokes, p.spokes, ih] at eq
          omega
      refine ⟨p.hub 0, ?_⟩
      refine p.hub_total.symm.trans ?_
      rw [Finset.sum_const_nat (fun i _ => hconst i),
        Finset.card_univ, Fintype.card_fin]

/-- The full numerical conclusion for nonempty trivalent data satisfying the
index and face incidence identities and orientable Euler formula. -/
theorem rim_genus (hn : 4 ≤ n) (nonempty : 0 < V) (p : IndexProfile n R H)
    (d : Incidences n R H F) (hv : V = R + H) (he : 2 * E = 3 * V)
    (euler : V + F + 2 * g = 2 + E) :
    ∃ t, 0 < t ∧ H = n * t ∧ V = 4 * n * t ∧ 2 + (n - 4) * t ≤ 2 * g ∧
      (n + 1) / 2 - 1 ≤ g := by
  obtain ⟨hr, t, hh⟩ := index_counts (by omega) p
  have ht : 0 < t := by
    by_contra! hz
    rw [Nat.eq_zero_of_le_zero hz, Nat.mul_zero] at hh
    omega
  have hbig : n ≤ H := hh.symm ▸ Nat.le_mul_of_pos_right n ht
  refine ⟨t, ht, hh, ?_, genus_bound_multiple hn hh hr hv he euler d,
    genus_bound hn hbig hr hv he euler d⟩
  rw [(trivalent_counts hr hv he).1, hh, Nat.mul_assoc]

/-- Conditional sharpness arithmetic for the wheel. `known` counts the three
pure rims, the hexagons and at least one other face. Establishing those walks
in a particular rotation system is separate. -/
theorem wheel_sharp (hn : 4 ≤ n) (d : Incidences n (3 * n) n F)
    (euler : 4 * n + F + 2 * g = 2 + 6 * n) (known : 4 + 2 * (n / 2) ≤ F) :
    g = (n + 1) / 2 - 1 ∧ F = 4 + 2 * (n / 2) := by
  have := genus_bound hn (le_refl n) rfl (by omega) (by omega) euler d
  omega

end NCV.GenusXII
