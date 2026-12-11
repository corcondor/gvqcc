/-
  Weighted continuant windows: general statements for arbitrary lists.
  Lean 4.35.0, core only (no Mathlib).  Run with
    elan run leanprover/lean4:v4.35.0 lean Windows.lean

  Stage j is a pair (A_j, W_j); the recurrence is
      P_j = A_j * P_{j-1} + W_j * P_{j-2}.
  A window is any list of consecutive stages (any start, any length).
  All results hold over an arbitrary commutative ring (the DQI field has
  characteristic 2; signs are kept so nothing depends on that).
-/
set_option autoImplicit false

open Lean Grind

namespace Window
variable {R : Type} [CommRing R]

/-! ## 1. Recurrence, transfer matrix, continuants -/

/-- the recurrence; the state is `(P_{j-1}, P_{j-2})`. -/
def run : List (R × R) → R × R → R × R
  | [], v => v
  | s :: rest, v => run rest (s.1 * v.1 + s.2 * v.2, v.1)

theorem run_append (l1 l2 : List (R × R)) (v : R × R) :
    run (l1 ++ l2) v = run l2 (run l1 v) := by
  induction l1 generalizing v with
  | nil => rfl
  | cons s rest ih => simp [run, ih]

structure Mat (R : Type) where
  a : R
  b : R
  c : R
  d : R

def Mat.mul (x y : Mat R) : Mat R :=
  ⟨x.a * y.a + x.b * y.c, x.a * y.b + x.b * y.d,
   x.c * y.a + x.d * y.c, x.c * y.b + x.d * y.d⟩

def Mat.one : Mat R := ⟨1, 0, 0, 1⟩

def Mat.app (m : Mat R) (v : R × R) : R × R :=
  (m.a * v.1 + m.b * v.2, m.c * v.1 + m.d * v.2)

def Mat.det (m : Mat R) : R := m.a * m.d - m.b * m.c

def stageMat (s : R × R) : Mat R := ⟨s.1, s.2, 1, 0⟩

/-- transfer matrix of a window (the last stage is the leftmost factor). -/
def T : List (R × R) → Mat R
  | [] => Mat.one
  | s :: rest => Mat.mul (T rest) (stageMat s)

omit [CommRing R] in
theorem Mat.ext' (x y : Mat R) (ha : x.a = y.a) (hb : x.b = y.b)
    (hc : x.c = y.c) (hd : x.d = y.d) : x = y := by
  cases x; cases y; simp_all

theorem Mat.mul_assoc (x y z : Mat R) :
    Mat.mul (Mat.mul x y) z = Mat.mul x (Mat.mul y z) := by
  apply Mat.ext' <;> simp only [Mat.mul] <;> grind

theorem Mat.one_mul (x : Mat R) : Mat.mul Mat.one x = x := by
  apply Mat.ext' <;> simp only [Mat.mul, Mat.one] <;> grind

theorem Mat.mul_one (x : Mat R) : Mat.mul x Mat.one = x := by
  apply Mat.ext' <;> simp only [Mat.mul, Mat.one] <;> grind

theorem run_eq_T (l : List (R × R)) (v : R × R) : run l v = (T l).app v := by
  induction l generalizing v with
  | nil =>
    simp only [run, T, Mat.app, Mat.one]
    refine Prod.ext ?_ ?_ <;> simp only <;> grind
  | cons s rest ih =>
    simp only [run, T]
    rw [ih]
    simp only [Mat.app, Mat.mul, stageMat]
    refine Prod.ext ?_ ?_ <;> simp only <;> grind

/-- every binary split of a window is a 2x2 product (later part on the left). -/
theorem T_append (l1 l2 : List (R × R)) :
    T (l1 ++ l2) = Mat.mul (T l2) (T l1) := by
  induction l1 with
  | nil => simp [T, Mat.mul_one]
  | cons s rest ih => simp [T, ih, Mat.mul_assoc]

/-- continuant, front recursion `K(i..e) = A_i K(i+1..e) + W_{i+1} K(i+2..e)`. -/
def K : List (R × R) → R
  | [] => 1
  | [x] => x.1
  | x :: y :: rest => x.1 * K (y :: rest) + y.2 * K rest

/-- `K` of the window without its first stage (`0` for the empty window). -/
def Ktail : List (R × R) → R
  | [] => 0
  | _ :: t => K t

def headW : List (R × R) → R
  | [] => 0
  | x :: _ => x.2

theorem K_cons (y : R × R) (rest : List (R × R)) :
    K (y :: rest) = y.1 * K rest + headW rest * Ktail rest := by
  cases rest with
  | nil => simp only [K, headW, Ktail]; grind
  | cons z r => simp only [K, headW, Ktail]

theorem T_b_cons (s : R × R) (rest : List (R × R)) :
    (T (s :: rest)).b = s.2 * (T rest).a := by
  simp only [T, Mat.mul, stageMat]; grind

theorem T_a_cons (s : R × R) (rest : List (R × R)) :
    (T (s :: rest)).a = s.1 * (T rest).a + (T rest).b := by
  simp only [T, Mat.mul, stageMat]; grind

/-- first row of the transfer matrix: `K(s..e)` and `W_s K(s+1..e)`. -/
theorem T_a : ∀ l : List (R × R), (T l).a = K l
  | [] => by simp [T, Mat.one, K]
  | [x] => by simp only [T, Mat.mul, Mat.one, stageMat, K]; grind
  | x :: y :: rest => by
    rw [T_a_cons, T_b_cons, T_a (y :: rest), T_a rest]
    simp only [K]

theorem T_b (s : R × R) (rest : List (R × R)) : (T (s :: rest)).b = s.2 * K rest := by
  rw [T_b_cons, T_a]

/-- second row = first row of the window without its last stage. -/
theorem T_c (init : List (R × R)) (t : R × R) : (T (init ++ [t])).c = K init := by
  rw [T_append, ← T_a init]
  simp only [T, Mat.mul, Mat.one, stageMat]; grind

theorem T_d (s t : R × R) (mid : List (R × R)) :
    (T (s :: mid ++ [t])).d = s.2 * K mid := by
  have h : (T (s :: mid ++ [t])).d = (T (s :: mid)).b := by
    rw [T_append]
    simp only [T, Mat.mul, Mat.one, stageMat]; grind
  rw [h, T_b]

/-! ## 2. Determinant identity and the free erasure of the old state -/

def prodNegW : List (R × R) → R
  | [] => 1
  | s :: rest => prodNegW rest * (-s.2)

theorem Mat.det_mul (x y : Mat R) : (Mat.mul x y).det = x.det * y.det := by
  simp only [Mat.mul, Mat.det]; grind

theorem det_T (l : List (R × R)) : (T l).det = prodNegW l := by
  induction l with
  | nil => simp only [T, Mat.one, Mat.det, prodNegW]; grind
  | cons s rest ih =>
    simp only [T, Mat.det_mul, ih, prodNegW]
    simp only [stageMat, Mat.det]; grind

/-- adj(T) * (new state) = det(T) * (old state): the old state is a quadratic
    function of the window cores and the new state, up to a PUBLIC divisor. -/
theorem old_state_recovery (l : List (R × R)) (p q : R) :
    (T l).d * (run l (p, q)).1 - (T l).b * (run l (p, q)).2 = prodNegW l * p ∧
    (T l).a * (run l (p, q)).2 - (T l).c * (run l (p, q)).1 = prodNegW l * q := by
  rw [run_eq_T, ← det_T]
  simp only [Mat.app, Mat.det]
  constructor <;> grind

/-- Christoffel-Darboux form for a window `s :: mid ++ [t]`. -/
theorem christoffel_darboux (s t : R × R) (mid : List (R × R)) :
    K (s :: mid ++ [t]) * (s.2 * K mid) - (s.2 * K (mid ++ [t])) * K (s :: mid)
      = prodNegW (s :: mid ++ [t]) := by
  have hb : (T (s :: mid ++ [t])).b = s.2 * K (mid ++ [t]) := by
    rw [List.cons_append, T_b]
  rw [← det_T]
  simp only [Mat.det]
  rw [T_a, T_d, hb, T_c]

/-! ## 3. Half-size reduction for EVERY window: two stages at a time -/

/-- returns `(K l, Ktail l)` consuming the window two stages at a time. -/
def half : List (R × R) → R × R
  | [] => (1, 0)
  | [x] => (x.1, 1)
  | x :: y :: rest =>
    let r := half rest
    let g := y.1 * r.1 + headW rest * r.2
    (x.1 * g + y.2 * r.1, g)

theorem half_eq : ∀ l : List (R × R), half l = (K l, Ktail l)
  | [] => by simp [half, K, Ktail]
  | [x] => by simp [half, K, Ktail]
  | x :: y :: rest => by
    have ih := half_eq rest
    have hK : K (y :: rest) = y.1 * K rest + headW rest * Ktail rest := K_cons y rest
    have h2 : Ktail (x :: y :: rest) = K (y :: rest) := rfl
    have h3 : K (x :: y :: rest) = x.1 * K (y :: rest) + y.2 * K rest := by simp only [K]
    simp only [half, ih]
    rw [h2, h3, hK]

/-! ### The same thing as an honest determinant of order ceil(k/2) -/

def V : List (R × R) → List R
  | [] => []
  | [_] => [1]
  | _ :: y :: rest => y.1 :: (V rest).map (fun v => headW rest * v)

/-- row `r` of the half-size matrix from the diagonal to the right. -/
def upper : List (R × R) → List R
  | [] => []
  | [x] => [x.1]
  | x :: y :: rest =>
    (y.2 + x.1 * y.1) :: (V rest).map (fun v => (x.1 * headW rest) * v)

def embed : List (List R) → List (List R)
  | [] => []
  | r :: rs => ((-1 : R) :: r) :: rs.map (fun t => (0 : R) :: t)

/-- the half-size matrix: upper Hessenberg with `-1` below the diagonal. -/
def hess : List (R × R) → List (List R)
  | [] => []
  | [x] => [[x.1]]
  | x :: y :: rest => upper (x :: y :: rest) :: embed (hess rest)

/-- Laplace expansion along the first column. -/
def lap (f : List (List R) → R) : List (List R) → List (List R) → R
  | _, [] => 0
  | pre, r :: rs =>
    r.headD 0 * f (pre ++ rs.map List.tail) - lap f (pre ++ [r.tail]) rs

def detN : Nat → List (List R) → R
  | 0, _ => 1
  | n + 1, M => lap (detN n) [] M

def det (M : List (List R)) : R := detN M.length M

theorem lap_zero (f : List (List R) → R) (rows : List (List R))
    (h : ∀ r ∈ rows, r.headD 0 = 0) : ∀ pre, lap f pre rows = 0 := by
  induction rows with
  | nil => intro pre; rfl
  | cons r rs ih =>
    intro pre
    have hr : r.headD 0 = 0 := h r (by simp)
    have hrs : ∀ t ∈ rs, t.headD 0 = 0 := fun t ht => h t (by simp [ht])
    simp only [lap]
    rw [hr, ih hrs]
    grind

theorem lap_two (f : List (List R) → R) (r0 r1 : List R) (rows : List (List R))
    (h : ∀ r ∈ rows, r.headD 0 = 0) :
    lap f [] (r0 :: r1 :: rows) =
      r0.headD 0 * f (r1.tail :: rows.map List.tail)
      - r1.headD 0 * f (r0.tail :: rows.map List.tail) := by
  simp only [lap, List.nil_append, List.map_cons, List.cons_append]
  rw [lap_zero f rows h]
  grind

theorem det_single (u : List R) : det [u] = u.headD 0 := by
  simp only [det, List.length_cons, List.length_nil, detN, lap]
  grind

theorem det_cons_embed (u r0 : List R) (rs : List (List R)) :
    det (u :: embed (r0 :: rs)) = u.headD 0 * det (r0 :: rs) + det (u.tail :: rs) := by
  have hz : ∀ r ∈ rs.map (fun t => (0 : R) :: t), r.headD 0 = 0 := by
    intro r hr
    obtain ⟨t, _, rfl⟩ := List.mem_map.mp hr
    rfl
  have htail : (rs.map (fun t => (0 : R) :: t)).map List.tail = rs := by
    simp [List.map_map, Function.comp_def]
  have hlen : (u :: embed (r0 :: rs)).length = (rs.length + 1) + 1 := by
    simp [embed]
  have h1 : (r0 :: rs).length = rs.length + 1 := by simp
  have h2 : (u.tail :: rs).length = rs.length + 1 := by simp
  simp only [det, hlen, h1, h2]
  rw [show embed (r0 :: rs) = ((-1 : R) :: r0) :: rs.map (fun t => (0 : R) :: t) from rfl]
  rw [show ∀ (n : Nat) (M : List (List R)), detN (n + 1) M = lap (detN n) [] M from
    fun _ _ => rfl]
  rw [lap_two _ _ _ _ hz, htail]
  simp only [List.headD_cons, List.tail_cons]
  grind

/-- `D u l` = determinant with first row `u` on top of the shifted matrix of `l`. -/
def D (u : List R) (l : List (R × R)) : R := det (u :: embed (hess l))

theorem D_nil (u : List R) : D u [] = u.headD 0 := by
  simp only [D, hess, embed, det_single]

theorem D_step (u : List R) (l : List (R × R)) (h : l ≠ []) :
    D u l = u.headD 0 * det (hess l) + D u.tail (l.drop 2) := by
  match l, h with
  | [x], _ =>
    show det (u :: embed [[x.1]]) = _
    rw [det_cons_embed]
    simp only [hess, List.drop, D_nil, det_single]
  | x :: y :: t, _ =>
    show det (u :: embed (upper (x :: y :: t) :: embed (hess t))) = _
    rw [det_cons_embed]
    simp only [hess, List.drop_succ_cons, List.drop_zero]
    rfl

theorem headD_map_mul (c : R) (u : List R) :
    (u.map (fun v => c * v)).headD 0 = c * u.headD 0 := by
  cases u with
  | nil => simp only [List.map_nil, List.headD_nil]; grind
  | cons a t => simp only [List.map_cons, List.headD_cons]

theorem D_smul (c : R) : ∀ (l : List (R × R)) (u : List R),
    D (u.map (fun v => c * v)) l = c * D u l
  | [], u => by rw [D_nil, D_nil, headD_map_mul]
  | [x], u => by
    have e : ([x] : List (R × R)).drop 2 = [] := rfl
    rw [D_step _ _ (by simp), D_step u _ (by simp), e, D_nil, D_nil, ← List.map_tail,
      headD_map_mul, headD_map_mul]
    grind
  | x :: y :: t, u => by
    have e : (x :: y :: t).drop 2 = t := rfl
    rw [D_step _ _ (by simp), D_step u _ (by simp), e, ← List.map_tail,
      headD_map_mul, D_smul c t u.tail]
    grind

theorem hess_main : ∀ l : List (R × R),
    det (hess l) = K l ∧ D (V l) (l.drop 2) = Ktail l
  | [] => by
    refine ⟨?_, ?_⟩
    · simp only [hess, det, List.length_nil, detN, K]
    · simp only [V, List.drop_nil, D_nil, List.headD_nil, Ktail]
  | [x] => by
    refine ⟨?_, ?_⟩
    · simp only [hess, det_single, List.headD_cons, K]
    · show D [1] [] = K []
      rw [D_nil]
      rfl
  | x :: y :: rest => by
    have ih := hess_main rest
    have hK2 : K (y :: rest) = y.1 * K rest + headW rest * Ktail rest := K_cons y rest
    cases rest with
    | nil =>
      refine ⟨?_, ?_⟩
      · show det (upper [x, y] :: embed (hess [])) = K [x, y]
        simp only [hess, embed, det_single, upper, V, List.map_nil, List.headD_cons, K]
        grind
      · show D (V [x, y]) [] = K [y]
        rw [D_nil]
        simp only [V, List.map_nil, List.headD_cons, K]
    | cons z r =>
      have hne : (z :: r) ≠ [] := by simp
      refine ⟨?_, ?_⟩
      · have e1 : det (hess (x :: y :: z :: r))
            = D (upper (x :: y :: z :: r)) (z :: r) := rfl
        have e2 : upper (x :: y :: z :: r)
            = (y.2 + x.1 * y.1) ::
              (V (z :: r)).map (fun v => (x.1 * headW (z :: r)) * v) := rfl
        rw [e1, e2, D_step _ _ hne]
        simp only [List.headD_cons, List.tail_cons]
        rw [D_smul, ih.1, ih.2]
        have e3 : K (x :: y :: z :: r) = x.1 * K (y :: z :: r) + y.2 * K (z :: r) := by
          simp only [K]
        rw [e3, hK2]
        grind
      · have e1 : (x :: y :: z :: r).drop 2 = z :: r := rfl
        have e2 : V (x :: y :: z :: r)
            = y.1 :: (V (z :: r)).map (fun v => headW (z :: r) * v) := rfl
        have e3 : Ktail (x :: y :: z :: r) = K (y :: z :: r) := rfl
        rw [e1, e2, e3, D_step _ _ hne]
        simp only [List.headD_cons, List.tail_cons]
        rw [D_smul, ih.1, ih.2, hK2]

/-- **Half-size determinant, every window.** -/
theorem det_hess (l : List (R × R)) : det (hess l) = K l := (hess_main l).1

/-- the matrix really has order `ceil (k/2)`. -/
theorem hess_length : ∀ l : List (R × R), (hess l).length = (l.length + 1) / 2
  | [] => by simp [hess]
  | [x] => by simp [hess]
  | x :: y :: rest => by
    have ih := hess_length rest
    have he : ∀ M : List (List R), (embed M).length = M.length := by
      intro M; cases M <;> simp [embed]
    simp only [hess, List.length_cons, he, ih]
    omega

/-! ## 4. Pair lifting for proportional weights (any alignment via `run_append`) -/

structure Pair (R : Type) where
  a : R      -- A of the first stage of the pair
  b : R      -- A of the second stage
  w : R      -- weight of the first stage
  lam : R    -- the second weight is lam * w
  mu : R     -- inverse of lam

def stagesOf : List (Pair R) → List (R × R)
  | [] => []
  | P :: rest => (P.a, P.w) :: (P.b, P.lam * P.w) :: stagesOf rest

/-- two shears per pair; `c`, `ci` are public scalars (`c * ci = 1`). -/
def normRun : List (Pair R) → R → R → R × R → R × (R × R)
  | [], c, _, v => (c, v)
  | P :: rest, c, ci, v =>
    let E' := P.w * v.2 + (c * P.a) * v.1
    let D' := P.w * v.1 + (P.b * (ci * P.mu)) * E'
    normRun rest (c * P.lam) (ci * P.mu) (D', E')

theorem lifting (pairs : List (Pair R)) (hp : ∀ P ∈ pairs, P.lam * P.mu = 1) :
    ∀ (c ci d e : R), c * ci = 1 →
      run (stagesOf pairs) (c * d, e)
        = ((normRun pairs c ci (d, e)).1 * (normRun pairs c ci (d, e)).2.1,
           (normRun pairs c ci (d, e)).2.2) := by
  induction pairs with
  | nil => intro c ci d e _; rfl
  | cons P rest ih =>
    intro c ci d e hc
    have hP : P.lam * P.mu = 1 := hp P (by simp)
    have hrest : ∀ Q ∈ rest, Q.lam * Q.mu = 1 := fun Q hQ => hp Q (by simp [hQ])
    have hinv : (c * P.lam) * (ci * P.mu) = 1 := by grind
    have key := ih hrest (c * P.lam) (ci * P.mu)
      (P.w * d + (P.b * (ci * P.mu)) * (P.w * e + (c * P.a) * d))
      (P.w * e + (c * P.a) * d) hinv
    simp only [stagesOf, run, normRun]
    rw [← key]
    congr 1
    refine Prod.ext ?_ ?_ <;> simp only
    · have hb : (c * P.lam) * (P.b * (ci * P.mu)) = P.b := by grind
      grind
    · grind

/-- a window with an arbitrary unaligned head and tail. -/
theorem lifting_any_alignment (pre post : List (R × R)) (pairs : List (Pair R))
    (hp : ∀ P ∈ pairs, P.lam * P.mu = 1) (v : R × R) :
    run (pre ++ stagesOf pairs ++ post) v
      = run post
          ((normRun pairs 1 1 (run pre v)).1 * (normRun pairs 1 1 (run pre v)).2.1,
           (normRun pairs 1 1 (run pre v)).2.2) := by
  rw [run_append, run_append]
  have h1 : (1 : R) * 1 = 1 := by grind
  have h := lifting pairs hp 1 1 (run pre v).1 (run pre v).2 h1
  have e : ((1 : R) * (run pre v).1, (run pre v).2) = run pre v := by
    refine Prod.ext ?_ ?_ <;> simp only; grind
  rw [e] at h
  rw [h]

/-! ## 5. Three entries of a 2x2 merge with FIVE products when both
       determinants are public (characteristic 2) -/

section CharTwo
variable [IsCharP R 2]

theorem three_of_four_in_five
    (h11 h12 h21 h22 g11 g12 g21 g22 dH dG : R)
    (hH : h11 * h22 + h12 * h21 = dH) (hG : g11 * g22 + g12 * g21 = dG) :
    let m1 := h11 * g11
    let m2 := h12 * g21
    let m3 := (h22 + g12) * (h11 + h21 + g21 + g22)
    let m4 := (h12 + h22 + g11 + g12) * (h21 + g22)
    let m5 := (h12 + h22 + g12) * (h21 + g21 + g22)
    h11 * g11 + h12 * g21 = m1 + m2 ∧
    h11 * g12 + h12 * g22 = m2 + m3 + m5 + dH ∧
    h21 * g11 + h22 * g21 = m2 + m4 + m5 + dG := by
  intro m1 m2 m3 m4 m5
  subst hH hG
  refine ⟨rfl, ?_, ?_⟩ <;> simp only [m2, m3, m4, m5] <;> grind

end CharTwo

/-! ## 6. Row operations for the Laplace determinant -/

theorem lap_nil (f : List (List R) → R) (pre : List (List R)) : lap f pre [] = 0 := rfl

theorem lap_cons (f : List (List R) → R) (pre : List (List R)) (r : List R)
    (rs : List (List R)) :
    lap f pre (r :: rs)
      = r.headD 0 * f (pre ++ rs.map List.tail) - lap f (pre ++ [r.tail]) rs := rfl

theorem detN_succ (n : Nat) (M : List (List R)) : detN (n + 1) M = lap (detN n) [] M := rfl

theorem det_2x2 (a b c d : R) : det [[a, b], [c, d]] = a * d - b * c := by
  simp only [det, List.length_cons, List.length_nil, detN_succ, lap_cons, lap_nil, detN,
    List.map_cons, List.map_nil, List.tail_cons, List.headD_cons, List.nil_append,
    List.cons_append]
  grind

/-- sanity check of the determinant definition on a general 3x3 matrix. -/
theorem det_3x3 (a b c d e f g h i : R) :
    det [[a, b, c], [d, e, f], [g, h, i]]
      = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g) := by
  simp only [det, List.length_cons, List.length_nil, detN_succ, lap_cons, lap_nil, detN,
    List.map_cons, List.map_nil, List.tail_cons, List.headD_cons, List.nil_append,
    List.cons_append]
  grind

def rsub (r s : List R) : List R := List.zipWith (fun x y => x - y) r s

theorem rsub_headD : ∀ (r s : List R), r.length = s.length →
    (rsub r s).headD 0 = r.headD 0 - s.headD 0
  | [], [], _ => by simp only [rsub, List.zipWith_nil_left, List.headD_nil]; grind
  | _ :: _, _ :: _, _ => rfl
  | [], _ :: _, h => by simp at h
  | _ :: _, [], h => by simp at h

theorem rsub_tail : ∀ (r s : List R), (rsub r s).tail = rsub r.tail s.tail
  | [], s => by simp [rsub]
  | _ :: t, [] => by cases t <;> simp [rsub]
  | _ :: _, _ :: _ => rfl

theorem rsub_self_zero : ∀ (l : List R), ∀ a ∈ rsub l l, a = 0
  | [], a, ha => by simp [rsub] at ha
  | x :: xs, a, ha => by
    simp only [rsub, List.zipWith_cons_cons, List.mem_cons] at ha
    rcases ha with h | h
    · rw [h]; grind
    · exact rsub_self_zero xs a h

theorem lap_sub_pre (f : List (List R) → R) (m : Nat) (u s : List R)
    (hf : ∀ X : List (List R), X.length = m → f (rsub u s :: X) = f (u :: X) - f (s :: X)) :
    ∀ (rows pre : List (List R)), pre.length + rows.length = m + 1 →
      lap f (rsub u s :: pre) rows = lap f (u :: pre) rows - lap f (s :: pre) rows
  | [], _, _ => by simp only [lap_nil]; grind
  | r :: rs, pre, h => by
    have h1 : (pre ++ rs.map List.tail).length = m := by simp at h ⊢; omega
    have h2 : (pre ++ [r.tail]).length + rs.length = m + 1 := by simp at h ⊢; omega
    simp only [lap_cons, List.cons_append]
    rw [hf _ h1, lap_sub_pre f m u s hf rs _ h2]
    grind

theorem detN_sub_first : ∀ (n : Nat) (u s : List R) (rows : List (List R)),
    u.length = s.length → rows.length = n →
    detN (n + 1) (rsub u s :: rows) = detN (n + 1) (u :: rows) - detN (n + 1) (s :: rows)
  | 0, u, s, rows, h, hr => by
    have : rows = [] := List.length_eq_zero_iff.mp hr
    subst this
    simp only [lap_cons, lap_nil, detN]
    rw [rsub_headD u s h]
    grind
  | n + 1, u, s, rows, h, hr => by
    have ht : u.tail.length = s.tail.length := by simp [h]
    have hf : ∀ X : List (List R), X.length = n →
        detN (n + 1) (rsub u.tail s.tail :: X)
          = detN (n + 1) (u.tail :: X) - detN (n + 1) (s.tail :: X) :=
      fun X hX => detN_sub_first n u.tail s.tail X ht hX
    have hr' : ([] : List (List R)).length + rows.length = n + 1 := by simpa using hr
    simp only [detN_succ (n + 1), lap_cons, List.nil_append]
    rw [rsub_headD u s h, rsub_tail, lap_sub_pre (detN (n + 1)) n u.tail s.tail hf rows [] hr']
    grind

theorem lap_congr_pre2 (f : List (List R) → R) (m : Nat) (a a' b : List R)
    (hf : ∀ X : List (List R), X.length = m → f (a :: b :: X) = f (a' :: b :: X)) :
    ∀ (rows pre : List (List R)), pre.length + rows.length = m + 1 →
      lap f (a :: b :: pre) rows = lap f (a' :: b :: pre) rows
  | [], _, _ => rfl
  | r :: rs, pre, h => by
    have h1 : (pre ++ rs.map List.tail).length = m := by simp at h ⊢; omega
    have h2 : (pre ++ [r.tail]).length + rs.length = m + 1 := by simp at h ⊢; omega
    simp only [lap_cons, List.cons_append]
    rw [hf _ h1, lap_congr_pre2 f m a a' b hf rs _ h2]

/-- subtracting the second row from the first does not change the determinant. -/
theorem det_row_sub : ∀ (n : Nat) (x y : List R) (rows : List (List R)),
    x.length = y.length → rows.length = n →
    detN (n + 1 + 1) (x :: y :: rows) = detN (n + 1 + 1) (rsub x y :: y :: rows)
  | 0, x, y, rows, h, hr => by
    have : rows = [] := List.length_eq_zero_iff.mp hr
    subst this
    have ht : x.tail.length = y.tail.length := by simp [h]
    simp only [lap_cons, lap_nil, detN, List.nil_append, List.cons_append,
      List.map_cons, List.map_nil]
    rw [rsub_headD x y h, rsub_tail, rsub_headD x.tail y.tail ht]
    grind
  | n + 1, x, y, rows, h, hr => by
    have ht : x.tail.length = y.tail.length := by simp [h]
    have hT : (rows.map List.tail).length = n + 1 := by simpa using hr
    have hlin := detN_sub_first (n + 1) x.tail y.tail (rows.map List.tail) ht hT
    have hcg : lap (detN (n + 1 + 1)) [x.tail, y.tail] rows
        = lap (detN (n + 1 + 1)) [rsub x.tail y.tail, y.tail] rows :=
      lap_congr_pre2 (detN (n + 1 + 1)) n x.tail (rsub x.tail y.tail) y.tail
        (fun X hX => det_row_sub n x.tail y.tail X ht hX) rows [] (by simpa using hr)
    simp only [detN_succ (n + 1 + 1), lap_cons, List.nil_append, List.cons_append,
      List.map_cons]
    rw [rsub_headD x y h, rsub_tail, hlin, ← hcg]
    grind

theorem lap_zero_pre (f : List (List R) → R) (m : Nat) (z : List R)
    (hf : ∀ X : List (List R), X.length = m → f (z :: X) = 0) :
    ∀ (rows pre : List (List R)), pre.length + rows.length = m + 1 → lap f (z :: pre) rows = 0
  | [], _, _ => rfl
  | r :: rs, pre, h => by
    have h1 : (pre ++ rs.map List.tail).length = m := by simp at h ⊢; omega
    have h2 : (pre ++ [r.tail]).length + rs.length = m + 1 := by simp at h ⊢; omega
    simp only [lap_cons, List.cons_append]
    rw [hf _ h1, lap_zero_pre f m z hf rs _ h2]
    grind

theorem headD_zero_of_all (z : List R) (hz : ∀ a ∈ z, a = 0) : z.headD 0 = 0 := by
  cases z with
  | nil => rfl
  | cons a t => exact hz a (by simp)

theorem detN_zero_first : ∀ (n : Nat) (z : List R) (rows : List (List R)),
    (∀ a ∈ z, a = 0) → rows.length = n → detN (n + 1) (z :: rows) = 0
  | 0, z, rows, hz, hr => by
    have : rows = [] := List.length_eq_zero_iff.mp hr
    subst this
    simp only [detN_succ, lap_cons, lap_nil]
    rw [headD_zero_of_all z hz]; grind
  | n + 1, z, rows, hz, hr => by
    have hz' : ∀ a ∈ z.tail, a = 0 := fun a ha => hz a (List.mem_of_mem_tail ha)
    have hf : ∀ X : List (List R), X.length = n → detN (n + 1) (z.tail :: X) = 0 :=
      fun X hX => detN_zero_first n z.tail X hz' hX
    simp only [detN_succ (n + 1), lap_cons, List.nil_append]
    rw [headD_zero_of_all z hz,
      lap_zero_pre (detN (n + 1)) n z.tail hf rows [] (by simpa using hr)]
    grind

theorem detN_first_y (n : Nat) (y : R) (z : List R) (rows : List (List R))
    (hz : ∀ a ∈ z, a = 0) (hr : rows.length = n) :
    detN (n + 1) ((y :: z) :: rows) = y * detN n (rows.map List.tail) := by
  have h0 : lap (detN n) [z] rows = 0 := by
    cases n with
    | zero =>
      have : rows = [] := List.length_eq_zero_iff.mp hr
      subst this; rfl
    | succ m =>
      exact lap_zero_pre (detN (m + 1)) m z (fun X hX => detN_zero_first m z X hz hX) rows []
        (by simpa using hr)
  simp only [detN_succ n, lap_cons, List.nil_append, List.headD_cons, List.tail_cons]
  rw [h0]; grind

structure Trip (R : Type) where
  c : R
  d : R
  e : List R

theorem lap_two_nonzero (m : Nat) (y : R) (z : List R) (hz : ∀ a ∈ z, a = 0) :
    ∀ (rows pre : List (Trip R)), pre.length + rows.length = m + 1 →
      lap (detN (m + 1)) ((y :: z) :: pre.map (fun t => t.d :: t.e))
          (rows.map (fun t => t.c :: t.d :: t.e))
        = y * lap (detN m) (pre.map (fun t => t.e)) (rows.map (fun t => t.c :: t.e))
  | [], _, _ => by simp only [List.map_nil, lap_nil]; grind
  | t :: ts, pre, h => by
    have h1 : (pre ++ ts).length = m := by simp at h ⊢; omega
    have h2 : (pre ++ [t]).length + ts.length = m + 1 := by simp at h ⊢; omega
    have e1 : ((y :: z) :: pre.map (fun t => t.d :: t.e))
          ++ (ts.map (fun t => t.c :: t.d :: t.e)).map List.tail
        = (y :: z) :: (pre ++ ts).map (fun t => t.d :: t.e) := by
      simp [List.map_map, Function.comp_def]
    have e2 : ((y :: z) :: pre.map (fun t => t.d :: t.e)) ++ [(t.c :: t.d :: t.e).tail]
        = (y :: z) :: (pre ++ [t]).map (fun t => t.d :: t.e) := by simp
    have e3 : pre.map (fun t => t.e) ++ (ts.map (fun t => t.c :: t.e)).map List.tail
        = (pre ++ ts).map (fun t => t.e) := by simp [List.map_map, Function.comp_def]
    have e4 : pre.map (fun t => t.e) ++ [(t.c :: t.e).tail]
        = (pre ++ [t]).map (fun t => t.e) := by simp
    have e5 : ((pre ++ ts).map (fun t => t.d :: t.e)).map List.tail
        = (pre ++ ts).map (fun t => t.e) := by simp [List.map_map, Function.comp_def]
    simp only [List.map_cons, lap_cons, List.headD_cons]
    rw [e1, e2, e3, e4, detN_first_y m y z _ hz (by rw [List.length_map]; exact h1), e5,
      lap_two_nonzero m y z hz ts (pre ++ [t]) h2]
    grind

theorem det_two_nonzero (m : Nat) (x y : R) (z : List R) (hz : ∀ a ∈ z, a = 0)
    (rows : List (Trip R)) (hr : rows.length = m + 1) :
    detN (m + 1 + 1) ((x :: y :: z) :: rows.map (fun t => t.c :: t.d :: t.e))
      = x * detN (m + 1) (rows.map (fun t => t.d :: t.e))
        - y * detN (m + 1) (rows.map (fun t => t.c :: t.e)) := by
  have h := lap_two_nonzero m y z hz rows [] (by simpa using hr)
  simp only [List.map_nil] at h
  have e : (rows.map (fun t => t.c :: t.d :: t.e)).map List.tail
      = rows.map (fun t => t.d :: t.e) := by simp [List.map_map, Function.comp_def]
  rw [detN_succ (m + 1), lap_cons, List.nil_append, e]
  simp only [List.headD_cons, List.tail_cons, List.nil_append]
  rw [h, ← detN_succ m]

theorem lap_scale_col (f : List (List R) → R) (v : R) :
    ∀ (rows : List (R × List R)) (pre : List (List R)),
    lap f pre (rows.map (fun p => (p.1 * v) :: p.2))
      = v * lap f pre (rows.map (fun p => p.1 :: p.2))
  | [], _ => by simp only [List.map_nil, lap_nil]; grind
  | p :: ps, pre => by
    have e : (ps.map (fun p => (p.1 * v) :: p.2)).map List.tail
        = (ps.map (fun p => p.1 :: p.2)).map List.tail := by
      simp [List.map_map, Function.comp_def]
    simp only [List.map_cons, lap_cons, List.headD_cons, List.tail_cons]
    rw [e, lap_scale_col f v ps]
    grind

theorem det_scale_col (v : R) (rows : List (R × List R)) (hr : rows ≠ []) :
    det (rows.map (fun p => (p.1 * v) :: p.2)) = v * det (rows.map (fun p => p.1 :: p.2)) := by
  cases rows with
  | nil => exact absurd rfl hr
  | cons p ps =>
    have e1 : det ((p :: ps).map (fun p => (p.1 * v) :: p.2))
        = detN (ps.length + 1) ((p :: ps).map (fun p => (p.1 * v) :: p.2)) := by
      simp [det]
    have e2 : det ((p :: ps).map (fun p => p.1 :: p.2))
        = detN (ps.length + 1) ((p :: ps).map (fun p => p.1 :: p.2)) := by
      simp [det]
    rw [e1, e2, detN_succ, detN_succ]
    exact lap_scale_col _ v (p :: ps) []

/-! ## 7. `diag(w) + C_sigma diag(v)`: the half-size determinant for proportional
        pairs, every alignment and every length -/

structure Lift (R : Type) where
  w : R
  v : R
  beta : R

def sig : List (Lift R) → R
  | [] => 0
  | t :: ts => t.beta + sig ts

/-- border block used when the window has an unpaired last stage. -/
structure Border (R : Type) where
  cs : List R
  top : List R
  M0 : List (List R)

structure Border.Ok (B : Border R) (n0 : Nat) : Prop where
  cs : B.cs.length = n0
  top : B.top.length = n0
  len : B.M0.length = n0
  rows : ∀ r ∈ B.M0, r.length = n0

def sigs (B : Border R) : List (Lift R) → List R
  | [] => B.cs
  | t :: ts => sig (t :: ts) :: sigs B ts

def rowU (B : Border R) : List (Lift R) → List R
  | [] => B.top
  | t :: ts => (sig (t :: ts) * t.v) :: rowU B ts

/-- entries: `w_i [i=j] + sig_{max i j} v_j`, plus the border block. -/
def mat (B : Border R) : List (Lift R) → List (List R)
  | [] => B.M0
  | t :: ts =>
    ((t.w + sig (t :: ts) * t.v) :: rowU B ts)
      :: ((sigs B ts).zip (mat B ts)).map (fun p => (p.1 * t.v) :: p.2)

/-- the same with the first column replaced by `sig` (and by `1` in the border). -/
def matG (B : Border R) : List (Lift R) → List (List R)
  | [] => B.M0
  | t :: ts =>
    (sig (t :: ts) :: rowU B ts) :: ((sigs B ts).zip (mat B ts)).map (fun p => p.1 :: p.2)

theorem sizes (B : Border R) (n0 : Nat) (h : B.Ok n0) : ∀ ts : List (Lift R),
    (sigs B ts).length = ts.length + n0 ∧ (rowU B ts).length = ts.length + n0 ∧
    (mat B ts).length = ts.length + n0 ∧ (∀ r ∈ mat B ts, r.length = ts.length + n0)
  | [] => by
    refine ⟨?_, ?_, ?_, ?_⟩
    · simp [sigs, h.cs]
    · simp [rowU, h.top]
    · simp [mat, h.len]
    · intro r hr
      simpa [mat] using h.rows r (by simpa [mat] using hr)
  | t :: ts => by
    obtain ⟨h1, h2, h3, h4⟩ := sizes B n0 h ts
    refine ⟨?_, ?_, ?_, ?_⟩
    · simp [sigs, h1]; omega
    · simp [rowU, h2]; omega
    · simp [mat, h1, h3]; omega
    · intro r hr
      simp only [mat, List.mem_cons, List.mem_map] at hr
      rcases hr with rfl | ⟨p, hp, rfl⟩
      · simp [h2]; omega
      · have := h4 p.2 (List.of_mem_zip hp).2
        simp [this]; omega

omit [CommRing R] in
theorem zip_snd : ∀ (a : List R) (b : List (List R)), a.length = b.length →
    (a.zip b).map (fun p => p.2) = b
  | [], [], _ => rfl
  | x :: xs, y :: ys, h => by
    simp only [List.zip_cons_cons, List.map_cons]
    rw [zip_snd xs ys (by simpa using h)]
  | [], _ :: _, h => by simp at h
  | _ :: _, [], h => by simp at h

theorem zip_retail (v : R) : ∀ (a : List R) (b : List (List R)), a.length = b.length →
    (a.zip ((a.zip b).map (fun p => (p.1 * v) :: p.2))).map (fun p => p.1 :: p.2.tail)
      = (a.zip b).map (fun p => p.1 :: p.2)
  | [], [], _ => rfl
  | x :: xs, y :: ys, h => by
    simp only [List.zip_cons_cons, List.map_cons, List.tail_cons]
    rw [zip_retail v xs ys (by simpa using h)]
  | [], _ :: _, h => by simp at h
  | _ :: _, [], h => by simp at h

theorem cons_head_tail (r : List R) (h : r ≠ []) : r.headD 0 :: r.tail = r := by
  cases r with
  | nil => exact absurd rfl h
  | cons a t => rfl

/-- one elimination step: row 1 minus row 2 leaves two nonzero entries. -/
theorem step_lemma (B : Border R) (n0 : Nat) (hB : B.Ok n0) (u : Lift R) (us : List (Lift R))
    (g : R → R) (x : R) (r1 : List R)
    (hlen : r1.length = us.length + n0 + 2)
    (hsub : rsub r1 (g (sig (u :: us)) :: (u.w + sig (u :: us) * u.v) :: rowU B us)
            = x :: (-u.w) :: rsub (rowU B us) (rowU B us)) :
    det (r1 :: ((sigs B (u :: us)).zip (mat B (u :: us))).map (fun p => g p.1 :: p.2))
      = x * det (mat B (u :: us))
        + u.w * det (((sigs B (u :: us)).zip (mat B (u :: us))).map
                      (fun p => g p.1 :: p.2.tail)) := by
  obtain ⟨h1, _, h3, h4⟩ := sizes B n0 hB (u :: us)
  obtain ⟨_, h2', _, _⟩ := sizes B n0 hB us
  have hZlen : ((sigs B (u :: us)).zip (mat B (u :: us))).length = us.length + n0 + 1 := by
    rw [List.length_zip, h1, h3]; simp; omega
  have hmat : ((sigs B (u :: us)).zip (mat B (u :: us))).map (fun p => p.2) = mat B (u :: us) :=
    zip_snd _ _ (by rw [h1, h3])
  have hne : ∀ p ∈ (sigs B (u :: us)).zip (mat B (u :: us)), p.2 ≠ [] := by
    intro p hp hnil
    have := h4 p.2 (List.of_mem_zip hp).2
    rw [hnil] at this
    simp at this
    omega
  have hZ : ∃ rest, (sigs B (u :: us)).zip (mat B (u :: us))
      = (sig (u :: us), (u.w + sig (u :: us) * u.v) :: rowU B us) :: rest := by
    refine ⟨(sigs B us).zip (((sigs B us).zip (mat B us)).map
      (fun p => (p.1 * u.v) :: p.2)), ?_⟩
    simp only [sigs, mat, List.zip_cons_cons]
  have hz : ∀ a ∈ rsub (rowU B us) (rowU B us), a = 0 := rsub_self_zero _
  have d1 : det (mat B (u :: us)) = detN (us.length + n0 + 1) (mat B (u :: us)) := by
    have : (mat B (u :: us)).length = us.length + n0 + 1 := by rw [h3]; simp; omega
    simp only [det, this]
  generalize hZZ : (sigs B (u :: us)).zip (mat B (u :: us)) = Z at hZlen hmat hne hZ ⊢
  have d2 : det (Z.map (fun p => g p.1 :: p.2.tail))
      = detN (us.length + n0 + 1) (Z.map (fun p => g p.1 :: p.2.tail)) := by
    simp only [det, List.length_map, hZlen]
  have e1 : det (r1 :: Z.map (fun p => g p.1 :: p.2))
      = detN (us.length + n0 + 1 + 1)
          ((x :: (-u.w) :: rsub (rowU B us) (rowU B us)) :: Z.map (fun p => g p.1 :: p.2)) := by
    obtain ⟨rest, hZr⟩ := hZ
    have hrest : rest.length = us.length + n0 := by
      rw [hZr] at hZlen; simpa using hZlen
    have hl : (rest.map (fun p => g p.1 :: p.2)).length = us.length + n0 := by
      simpa using hrest
    have hxy : r1.length
        = (g (sig (u :: us)) :: (u.w + sig (u :: us) * u.v) :: rowU B us).length := by
      simp [hlen, h2']
    rw [hZr]
    simp only [List.map_cons, det, List.length_cons, hl]
    rw [det_row_sub (us.length + n0) _ _ _ hxy hl, hsub]
  have e2 : Z.map (fun p => g p.1 :: p.2)
      = (Z.map (fun p => Trip.mk (g p.1) (p.2.headD 0) p.2.tail)).map
          (fun t => t.c :: t.d :: t.e) := by
    rw [List.map_map]
    apply List.map_congr_left
    intro p hp
    simp only [Function.comp_apply]
    rw [cons_head_tail p.2 (hne p hp)]
  have e3 : (Z.map (fun p => Trip.mk (g p.1) (p.2.headD 0) p.2.tail)).map (fun t => t.d :: t.e)
      = mat B (u :: us) := by
    rw [List.map_map, ← hmat]
    apply List.map_congr_left
    intro p hp
    simp only [Function.comp_apply]
    rw [cons_head_tail p.2 (hne p hp)]
  have e4 : (Z.map (fun p => Trip.mk (g p.1) (p.2.headD 0) p.2.tail)).map (fun t => t.c :: t.e)
      = Z.map (fun p => g p.1 :: p.2.tail) := by
    rw [List.map_map]; rfl
  have htlen : (Z.map (fun p => Trip.mk (g p.1) (p.2.headD 0) p.2.tail)).length
      = us.length + n0 + 1 := by rw [List.length_map, hZlen]
  have e5 := det_two_nonzero (us.length + n0) x (-u.w) _ hz _ htlen
  rw [e3, e4, ← e2] at e5
  rw [e1, e5, d1, d2]
  grind

def headw (h0 : R) : List (Lift R) → R
  | [] => h0
  | t :: _ => t.w

/-- back-to-front recursion satisfied by the two determinants. -/
def FG (f0 g0 h0 : R) : List (Lift R) → R × R
  | [] => (f0, g0)
  | t :: ts =>
    let r := FG f0 g0 h0 ts
    let g := t.beta * r.1 + headw h0 ts * r.2
    (t.w * r.1 + t.v * g, g)

theorem det_mat_FG (B : Border R) (n0 : Nat) (hB : B.Ok n0) (f0 g0 h0 : R)
    (base : ∀ t : Lift R, det (mat B [t]) = (FG f0 g0 h0 [t]).1
              ∧ det (matG B [t]) = (FG f0 g0 h0 [t]).2) :
    ∀ (ts : List (Lift R)) (t : Lift R),
      det (mat B (t :: ts)) = (FG f0 g0 h0 (t :: ts)).1
        ∧ det (matG B (t :: ts)) = (FG f0 g0 h0 (t :: ts)).2
  | [], t => base t
  | u :: us, t => by
    have ih := det_mat_FG B n0 hB f0 g0 h0 base us u
    obtain ⟨h1', h2', h3', _⟩ := sizes B n0 hB us
    have hlen1 : ((t.w + sig (t :: u :: us) * t.v) :: rowU B (u :: us)).length
        = us.length + n0 + 2 := by simp [rowU, h2']
    have hlen2 : (sig (t :: u :: us) :: rowU B (u :: us)).length = us.length + n0 + 2 := by
      simp [rowU, h2']
    have hs : sig (t :: u :: us) = t.beta + sig (u :: us) := rfl
    have hs1 : rsub ((t.w + sig (t :: u :: us) * t.v) :: rowU B (u :: us))
          ((sig (u :: us) * t.v) :: (u.w + sig (u :: us) * u.v) :: rowU B us)
        = (t.w + t.beta * t.v) :: (-u.w) :: rsub (rowU B us) (rowU B us) := by
      simp only [rowU, rsub, List.zipWith_cons_cons]
      congr 1
      · rw [hs]; grind
      · congr 1; grind
    have hs2 : rsub (sig (t :: u :: us) :: rowU B (u :: us))
          (sig (u :: us) :: (u.w + sig (u :: us) * u.v) :: rowU B us)
        = t.beta :: (-u.w) :: rsub (rowU B us) (rowU B us) := by
      simp only [rowU, rsub, List.zipWith_cons_cons]
      congr 1
      · rw [hs]; grind
      · congr 1; grind
    have s1 : det (mat B (t :: u :: us))
        = (t.w + t.beta * t.v) * det (mat B (u :: us))
          + u.w * det (((sigs B (u :: us)).zip (mat B (u :: us))).map
                        (fun p => (p.1 * t.v) :: p.2.tail)) :=
      step_lemma B n0 hB u us (fun s => s * t.v) _ _ hlen1 hs1
    have s2 : det (matG B (t :: u :: us))
        = t.beta * det (mat B (u :: us))
          + u.w * det (((sigs B (u :: us)).zip (mat B (u :: us))).map
                        (fun p => p.1 :: p.2.tail)) :=
      step_lemma B n0 hB u us (fun s => s) _ _ hlen2 hs2
    have hG : ((sigs B (u :: us)).zip (mat B (u :: us))).map (fun p => p.1 :: p.2.tail)
        = matG B (u :: us) := by
      simp only [sigs, mat, matG, List.zip_cons_cons, List.map_cons, List.tail_cons]
      rw [zip_retail u.v _ _ (by rw [h1', h3'])]
    have hsc : det (((sigs B (u :: us)).zip (mat B (u :: us))).map
                      (fun p => (p.1 * t.v) :: p.2.tail))
        = t.v * det (matG B (u :: us)) := by
      have hne : ((sigs B (u :: us)).zip (mat B (u :: us))).map (fun p => (p.1, p.2.tail))
          ≠ [] := by simp [sigs, mat]
      have := det_scale_col t.v _ hne
      simp only [List.map_map, Function.comp_def] at this
      rw [this, hG]
    rw [s1, s2, hsc, hG, ih.1, ih.2]
    have hF : (FG f0 g0 h0 (u :: us)).1 = (FG f0 g0 h0 (u :: us)).1 := rfl
    refine ⟨?_, ?_⟩
    · show _ = t.w * (FG f0 g0 h0 (u :: us)).1
          + t.v * (t.beta * (FG f0 g0 h0 (u :: us)).1 + u.w * (FG f0 g0 h0 (u :: us)).2)
      grind
    · show _ = t.beta * (FG f0 g0 h0 (u :: us)).1 + u.w * (FG f0 g0 h0 (u :: us)).2
      grind

def border0 : Border R := ⟨[], [], []⟩

def border1 (z w' : R) : Border R := ⟨[1], [-w'], [[z]]⟩

omit [CommRing R] in
theorem border0_ok : (border0 : Border R).Ok 0 := ⟨rfl, rfl, rfl, by simp [border0]⟩

theorem border1_ok (z w' : R) : (border1 z w').Ok 1 := ⟨rfl, rfl, rfl, by simp [border1]⟩

theorem det_even (t : Lift R) (ts : List (Lift R)) :
    det (mat border0 (t :: ts)) = (FG 1 0 0 (t :: ts)).1
      ∧ det (matG border0 (t :: ts)) = (FG 1 0 0 (t :: ts)).2 :=
  det_mat_FG border0 0 border0_ok 1 0 0 (by
    intro t
    refine ⟨?_, ?_⟩
    · have e : mat (border0 : Border R) [t] = [[t.w + (t.beta + 0) * t.v]] := rfl
      rw [e, det_single]
      simp only [List.headD_cons, FG, headw]; grind
    · have e : matG (border0 : Border R) [t] = [[t.beta + 0]] := rfl
      rw [e, det_single]
      simp only [List.headD_cons, FG, headw]; grind) ts t

theorem det_odd (z w' : R) (t : Lift R) (ts : List (Lift R)) :
    det (mat (border1 z w') (t :: ts)) = (FG z 1 w' (t :: ts)).1
      ∧ det (matG (border1 z w') (t :: ts)) = (FG z 1 w' (t :: ts)).2 :=
  det_mat_FG (border1 z w') 1 (border1_ok z w') z 1 w' (by
    intro t
    refine ⟨?_, ?_⟩
    · have e : mat (border1 z w') [t]
          = [[t.w + (t.beta + 0) * t.v, -w'], [1 * t.v, z]] := rfl
      rw [e, det_2x2]
      simp only [FG, headw]; grind
    · have e : matG (border1 z w') [t] = [[t.beta + 0, -w'], [1, z]] := rfl
      rw [e, det_2x2]
      simp only [FG, headw]; grind) ts t

/-- the front-to-back lifting steps `E <- wE + vD`, `D <- wD + beta E`. -/
def liftRun : List (Lift R) → R × R → R × R
  | [], s => s
  | t :: ts, s =>
    liftRun ts (t.w * s.1 + t.beta * (t.w * s.2 + t.v * s.1), t.w * s.2 + t.v * s.1)

theorem liftRun_FG (z g0 h0 : R) : ∀ (ts : List (Lift R)) (D E : R),
    z * (liftRun ts (D, E)).1 + (h0 * g0) * (liftRun ts (D, E)).2
      = D * (FG z g0 h0 ts).1 + E * (headw h0 ts * (FG z g0 h0 ts).2)
  | [], D, E => by simp only [liftRun, FG, headw]; grind
  | t :: ts, D, E => by
    have ih := liftRun_FG z g0 h0 ts (t.w * D + t.beta * (t.w * E + t.v * D))
      (t.w * E + t.v * D)
    simp only [liftRun]
    rw [ih]
    simp only [FG, headw]
    grind

def liftList : List (Pair R) → R → R → List (Lift R)
  | [], _, _ => []
  | P :: rest, c, ci =>
    ⟨P.w, c * P.a, P.b * (ci * P.mu)⟩ :: liftList rest (c * P.lam) (ci * P.mu)

def cEnd : List (Pair R) → R → R
  | [], c => c
  | P :: rest, c => cEnd rest (c * P.lam)

theorem normRun_eq : ∀ (pairs : List (Pair R)) (c ci : R) (s : R × R),
    normRun pairs c ci s = (cEnd pairs c, liftRun (liftList pairs c ci) s)
  | [], c, ci, s => by simp only [normRun, cEnd, liftList, liftRun]
  | P :: rest, c, ci, s => by
    simp only [normRun, cEnd, liftList, liftRun]
    rw [normRun_eq rest]

theorem K_run (l : List (R × R)) : (run l (1, 0)).1 = K l := by
  rw [run_eq_T, ← T_a]; simp only [Mat.app]; grind

theorem run_pairs (pairs : List (Pair R)) (hp : ∀ P ∈ pairs, P.lam * P.mu = 1) (D E : R) :
    run (stagesOf pairs) (D, E)
      = (cEnd pairs 1 * (liftRun (liftList pairs 1 1) (D, E)).1,
         (liftRun (liftList pairs 1 1) (D, E)).2) := by
  have h1 : (1 : R) * 1 = 1 := by grind
  have h := lifting pairs hp 1 1 D E h1
  have e : (1 : R) * D = D := by grind
  rw [e] at h
  rw [h, normRun_eq]

/-- (a) window made of whole pairs. -/
theorem K_det_even (pairs : List (Pair R)) (hp : ∀ P ∈ pairs, P.lam * P.mu = 1) :
    K (stagesOf pairs) = cEnd pairs 1 * det (mat border0 (liftList pairs 1 1)) := by
  rw [← K_run, run_pairs pairs hp]
  have h := liftRun_FG 1 0 0 (liftList pairs 1 1) 1 0
  have hdet : det (mat border0 (liftList pairs 1 1)) = (FG 1 0 0 (liftList pairs 1 1)).1 := by
    cases liftList pairs 1 1 with
    | nil => simp only [mat, border0, det, List.length_nil, detN, FG]
    | cons t ts => exact (det_even t ts).1
  have hD : (liftRun (liftList pairs 1 1) (1, 0)).1 = det (mat border0 (liftList pairs 1 1)) := by
    rw [hdet]; grind
  simp only [hD]

/-- (b) one unpaired stage, then whole pairs. -/
theorem K_det_unaligned_even (a0 w0 : R) (pairs : List (Pair R))
    (hp : ∀ P ∈ pairs, P.lam * P.mu = 1) :
    K ((a0, w0) :: stagesOf pairs)
      = cEnd pairs 1 * det (matG border0 (⟨w0, 0, a0⟩ :: liftList pairs 1 1)) := by
  have e : run ((a0, w0) :: stagesOf pairs) (1, 0) = run (stagesOf pairs) (a0, 1) := by
    have : (a0 * 1 + w0 * 0 : R) = a0 := by grind
    simp only [run, this]
  rw [← K_run, e, run_pairs pairs hp, (det_even _ _).2]
  have h := liftRun_FG 1 0 0 (liftList pairs 1 1) a0 1
  have hG : (FG 1 0 0 (⟨w0, 0, a0⟩ :: liftList pairs 1 1)).2
      = a0 * (FG 1 0 0 (liftList pairs 1 1)).1
        + headw 0 (liftList pairs 1 1) * (FG 1 0 0 (liftList pairs 1 1)).2 := by
    simp only [FG]
  have hD : (liftRun (liftList pairs 1 1) (a0, 1)).1
      = (FG 1 0 0 (⟨w0, 0, a0⟩ :: liftList pairs 1 1)).2 := by
    rw [hG]; grind
  simp only [hD]

/-- (c) whole pairs, then one unpaired stage. -/
theorem K_det_odd (a w' : R) (pairs : List (Pair R)) (hp : ∀ P ∈ pairs, P.lam * P.mu = 1) :
    K (stagesOf pairs ++ [(a, w')])
      = det (mat (border1 (cEnd pairs 1 * a) w') (liftList pairs 1 1)) := by
  rw [← K_run, run_append, run_pairs pairs hp]
  simp only [run]
  have h := liftRun_FG (cEnd pairs 1 * a) 1 w' (liftList pairs 1 1) 1 0
  have hdet : det (mat (border1 (cEnd pairs 1 * a) w') (liftList pairs 1 1))
      = (FG (cEnd pairs 1 * a) 1 w' (liftList pairs 1 1)).1 := by
    cases liftList pairs 1 1 with
    | nil => simp only [mat, border1, det_single, List.headD_cons, FG]
    | cons t ts => exact (det_odd _ _ t ts).1
  rw [hdet]
  grind

/-- (d) one unpaired stage, whole pairs, one unpaired stage. -/
theorem K_det_unaligned_odd (a0 w0 a w' : R) (pairs : List (Pair R))
    (hp : ∀ P ∈ pairs, P.lam * P.mu = 1) :
    K ((a0, w0) :: stagesOf pairs ++ [(a, w')])
      = det (matG (border1 (cEnd pairs 1 * a) w') (⟨w0, 0, a0⟩ :: liftList pairs 1 1)) := by
  have e : run ((a0, w0) :: stagesOf pairs) (1, 0) = run (stagesOf pairs) (a0, 1) := by
    have : (a0 * 1 + w0 * 0 : R) = a0 := by grind
    simp only [run, this]
  rw [← K_run, run_append, e, run_pairs pairs hp, (det_odd _ _ _ _).2]
  simp only [run]
  have h := liftRun_FG (cEnd pairs 1 * a) 1 w' (liftList pairs 1 1) a0 1
  have hG : (FG (cEnd pairs 1 * a) 1 w' (⟨w0, 0, a0⟩ :: liftList pairs 1 1)).2
      = a0 * (FG (cEnd pairs 1 * a) 1 w' (liftList pairs 1 1)).1
        + headw w' (liftList pairs 1 1) * (FG (cEnd pairs 1 * a) 1 w' (liftList pairs 1 1)).2 := by
    simp only [FG]
  rw [hG]
  grind

/-- every row of the half-size Hessenberg matrix has length equal to its order. -/
theorem V_length : ∀ l : List (R × R), (V l).length = (l.length + 1) / 2
  | [] => by simp [V]
  | [x] => by simp [V]
  | x :: y :: rest => by
    simp only [V, List.length_cons, List.length_map, V_length rest]; omega

theorem hess_square : ∀ (l : List (R × R)), ∀ r ∈ hess l, r.length = (hess l).length
  | [], r, h => by simp [hess] at h
  | [x], r, h => by
    simp only [hess, List.mem_singleton] at h
    subst h; rfl
  | x :: y :: rest, r, h => by
    have ih := hess_square rest
    have hl : (hess (x :: y :: rest)).length = (hess rest).length + 1 := by
      rw [hess_length, hess_length]; simp only [List.length_cons]; omega
    rw [hl]
    simp only [hess, List.mem_cons] at h
    rcases h with rfl | h
    · cases rest with
      | nil => simp [upper, V, hess]
      | cons z t =>
        simp only [upper, List.length_cons, List.length_map, V_length, hess_length]
    · cases hr : hess rest with
      | nil => rw [hr] at h; simp [embed] at h
      | cons a as =>
        rw [hr] at h ih
        simp only [embed, List.mem_cons, List.mem_map] at h
        rcases h with rfl | ⟨s, hs, rfl⟩
        · simp [ih a (by simp)]
        · simp [ih s (by simp [hs])]

/-! ## 8. Sanity checks: the definitions are the intended matrices, and the
        characteristic-2 hypothesis is satisfiable -/

def demo : List (Lift Int) := [⟨1, 2, 3⟩, ⟨4, 5, 6⟩, ⟨7, 8, 9⟩]

-- sig = (18, 15, 9), v = (2, 5, 8), w = (1, 4, 7)
example : mat (border0 : Border Int) demo = [[37, 75, 72], [30, 79, 72], [18, 45, 79]] := rfl
example : matG (border0 : Border Int) demo = [[18, 75, 72], [15, 79, 72], [9, 45, 79]] := rfl
example : mat (border1 (100 : Int) 11) demo
    = [[37, 75, 72, -11], [30, 79, 72, -11], [18, 45, 79, -11], [2, 5, 8, 100]] := rfl
example : hess ([(2, 3), (5, 7), (11, 13), (17, 19), (23, 29)] : List (Int × Int))
    = [[17, 442, 754], [-1, 206, 319], [0, -1, 23]] := rfl

example (h11 h12 h21 h22 g11 g12 g21 g22 : Fin 2) :
    h11 * g12 + h12 * g22 =
      h12 * g21 + (h22 + g12) * (h11 + h21 + g21 + g22)
        + (h12 + h22 + g12) * (h21 + g21 + g22) + (h11 * h22 + h12 * h21) :=
  (three_of_four_in_five (R := Fin 2) h11 h12 h21 h22 g11 g12 g21 g22 _ _ rfl rfl).2.1

theorem matG_square (B : Border R) (n0 : Nat) (h : B.Ok n0) (t : Lift R) (ts : List (Lift R)) :
    (matG B (t :: ts)).length = (t :: ts).length + n0
      ∧ ∀ r ∈ matG B (t :: ts), r.length = (t :: ts).length + n0 := by
  obtain ⟨h1, h2, h3, h4⟩ := sizes B n0 h ts
  refine ⟨by simp [matG, h1, h3]; omega, ?_⟩
  intro r hr
  simp only [matG, List.mem_cons, List.mem_map] at hr
  rcases hr with rfl | ⟨p, hp, rfl⟩
  · simp [h2]; omega
  · have := h4 p.2 (List.of_mem_zip hp).2
    simp [this]; omega

/-! ## 9. Folded (paired-product) window apply.  With `q := W_s * P_{s-2}` the
        two rows of the window share the state-only product `p*q`, and the
        corrections `a*b`, `c*d` depend on the transfer only. -/
theorem folded_apply (a b c d p q : R) :
    a * p + b * q = (a + q) * (b + p) - a * b - p * q ∧
    c * p + d * q = (c + q) * (d + p) - c * d - p * q := by
  constructor <;> grind

end Window

#print axioms Window.run_eq_T
#print axioms Window.T_append
#print axioms Window.T_a
#print axioms Window.T_b
#print axioms Window.T_c
#print axioms Window.T_d
#print axioms Window.det_T
#print axioms Window.old_state_recovery
#print axioms Window.christoffel_darboux
#print axioms Window.half_eq
#print axioms Window.det_hess
#print axioms Window.hess_length
#print axioms Window.lifting
#print axioms Window.lifting_any_alignment
#print axioms Window.three_of_four_in_five
#print axioms Window.hess_square
#print axioms Window.det_2x2
#print axioms Window.det_3x3
#print axioms Window.det_row_sub
#print axioms Window.det_two_nonzero
#print axioms Window.det_mat_FG
#print axioms Window.liftRun_FG
#print axioms Window.K_det_even
#print axioms Window.K_det_unaligned_even
#print axioms Window.K_det_odd
#print axioms Window.K_det_unaligned_odd
#print axioms Window.matG_square
#print axioms Window.folded_apply
