import Std

/-!
# General-input boundary obligations for PRs #647 and #655
Research only. Pinned source heads are documented in README.md.
No KMB equivalence, physical chart binding, width or score claim.
Concrete certificates use kernel reduction, not native_decide.
-/
namespace GVQCC.GeneralDQI
set_option maxRecDepth 100000
set_option maxHeartbeats 0

-- GF(2^12) polynomial basis, reduction polynomial 0x1053.
-- Operations below are total Nat functions; certificates use only 12-bit words.
def xtime (a : Nat) : Nat :=
  if (a &&& 2048) == 0 then a <<< 1 else (a <<< 1) ^^^ 0x1053

def mulAux : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b =>
    (if (b &&& 1) == 1 then a else 0) ^^^ mulAux n (xtime a) (b >>> 1)

def mul (a b : Nat) : Nat := mulAux 12 a b

def powAux : Nat → Nat → Nat → Nat
  | 0, _, _ => 1
  | n+1, a, e =>
    let v := powAux n (mul a a) (e >>> 1)
    if (e &&& 1) == 1 then mul a v else v

def powF (a e : Nat) : Nat := powAux 12 a e

def coeff : List Nat → Nat → Nat
  | [], _ => 0
  | x :: _, 0 => x
  | _ :: xs, n+1 => coeff xs n

def trim (p : List Nat) : List Nat :=
  (p.reverse.dropWhile (fun x => x == 0)).reverse

-- #647: legal error patterns and raw-S convention S_i = sum e*x^(i+1).
abbrev ErrorPattern := List (Nat × Nat)

def legalErrors (es : ErrorPattern) : Prop :=
  es.length ≤ 35 ∧ (es.map Prod.fst).Nodup ∧
    es.all (fun t => decide (0 < t.1 ∧ t.1 < 4096 ∧
      0 < t.2 ∧ t.2 < 4096)) = true

def momentsAux : Nat → ErrorPattern → List Nat
  | 0, _ => []
  | n+1, es =>
    (es.foldl (fun z t => z ^^^ t.2) 0) ::
      momentsAux n (es.map (fun t => (t.1, mul t.1 t.2)))

def syndrome (es : ErrorPattern) : List Nat :=
  momentsAux 70 (es.map (fun t => (t.1, mul t.1 t.2)))

def filterG : List Nat := [622, 1564, 2527, 3151, 2347, 3845, 1381, 3757, 1110, 1890, 2495, 2111, 385, 1853, 833, 4013, 1470, 35, 2821, 778, 1368, 257, 370, 3547, 2871, 1678, 2793, 3639, 954, 2089, 1]

def quotient (s : List Nat) : List Nat :=
  (List.range 40).map (fun i =>
    (List.zipWith mul filterG (s.drop i)).foldl (fun z v => z ^^^ v) 0)

-- New independently constructed collision, not the unavailable original 360 witnesses.
def errorsA : ErrorPattern := [(1, 2260), (2, 4092), (3, 597), (4, 2339), (5, 2158), (6, 3047), (7, 2478), (8, 1576), (9, 2487), (10, 2370), (11, 1279), (12, 4016), (13, 1144), (14, 1381), (15, 1173), (16, 142), (17, 2112), (18, 2984), (19, 1475), (20, 874), (21, 1236), (22, 3087), (23, 3524), (24, 3190), (25, 3812), (26, 3798), (27, 4013), (28, 3319), (29, 3820), (30, 2172), (31, 1102), (32, 3226), (33, 2992), (34, 4007), (35, 1535)]
def errorsB : ErrorPattern := [(36, 1418), (37, 446), (38, 242), (39, 1075), (40, 2879), (41, 1867), (42, 3647), (43, 3280), (44, 1173), (45, 2387), (46, 1776), (47, 198), (48, 2157), (49, 3079), (50, 3512), (51, 369), (52, 2796), (53, 886), (54, 1930), (55, 3612), (56, 3773), (57, 1707), (58, 1752), (59, 4084), (60, 3246), (61, 3336), (62, 3936), (63, 161), (64, 2198), (65, 1048), (66, 1868), (67, 2043), (68, 2973), (69, 2378), (70, 2401)]
def rawA : List Nat := [391, 3039, 485, 1747, 76, 1765, 2971, 2819, 3061, 648, 715, 772, 2130, 349, 1074, 326, 1602, 4023, 3114, 3461, 441, 3152, 2417, 2978, 2492, 2049, 2526, 2985, 433, 1125, 1082, 869, 57, 2902, 2076, 240, 1436, 1008, 1320, 2877, 3076, 32, 3912, 1920, 2115, 2213, 1752, 126, 2191, 3096, 701, 749, 3625, 163, 647, 2408, 331, 2287, 1238, 3748, 3325, 3260, 1749, 788, 1246, 3953, 3176, 3705, 2201, 2128]
def rawB : List Nat := [390, 3039, 485, 1747, 76, 1765, 2971, 2819, 3061, 648, 715, 772, 2130, 349, 1074, 326, 1602, 4023, 3114, 3461, 441, 3152, 2417, 2978, 2492, 2049, 2526, 2985, 433, 1125, 1620, 594, 2533, 2902, 1007, 3360, 1418, 132, 3491, 922, 75, 3114, 463, 394, 3139, 3221, 336, 3482, 816, 1622, 979, 89, 921, 926, 1015, 3833, 2069, 328, 934, 3728, 19, 266, 342, 786, 2551, 3953, 945, 444, 1213, 1948]
def commonQuotient : List Nat := [2562, 2413, 2508, 1367, 3627, 2199, 3805, 525, 1107, 352, 315, 3767, 3820, 1412, 310, 3813, 550, 2038, 241, 483, 109, 2681, 113, 613, 722, 1478, 3514, 2575, 3243, 3523, 2652, 2237, 1691, 560, 1635, 1125, 1301, 1983, 538, 2786]

theorem legalA : legalErrors errorsA := by
  unfold legalErrors
  decide
theorem legalB : legalErrors errorsB := by
  unfold legalErrors
  decide
theorem rawA_check : syndrome errorsA = rawA := by decide
theorem rawB_check : syndrome errorsB = rawB := by decide
theorem quotientA_check : quotient rawA = commonQuotient := by decide
theorem quotientB_check : quotient rawB = commonQuotient := by decide
theorem raw_distinct : rawA ≠ rawB := by decide

theorem same_quotient : quotient rawA = quotient rawB :=
  quotientA_check.trans quotientB_check.symm

-- No decoder, even nonlinear, can restore the full raw-S from this quotient ALONE.
-- Extra information, input-dependent parking, or a different interface is not excluded.
theorem no_quotient_only_recovery (recover : List Nat → List Nat) :
    ¬ (∀ es, legalErrors es → recover (quotient (syndrome es)) = syndrome es) := by
  intro h
  have ha := h errorsA legalA
  have hb := h errorsB legalB
  rw [rawA_check] at ha
  rw [rawB_check, ← same_quotient] at hb
  exact raw_distinct (ha.symm.trans hb)

-- Abstract fixed-linear obstruction: isolate the hypotheses rather than
-- pretend a finite stress panel proves surjectivity or a physical kernel.
theorem fixed_linear_obstruction {S C E : Type}
    (addS : S → S → S) (addC : C → C → C)
    (zeroS : S) (zeroC : C) (encode : E → S)
    (legal : E → Prop) (project : S → C) (recover : C → S)
    (self_cancel : ∀ x, addS x x = zeroS)
    (zero_equal : ∀ x y, addC x y = zeroC → x = y)
    (linear : ∀ x y, project (addS x y) = addC (project x) (project y))
    (split_cover : ∀ k, ∃ a b, legal a ∧ legal b ∧
      addS (encode a) (encode b) = k)
    (nontrivial_kernel : ∃ k, k ≠ zeroS ∧ project k = zeroC) :
    ¬ (∀ e, legal e → recover (project (encode e)) = encode e) := by
  intro correct
  obtain ⟨k, hk, hk0⟩ := nontrivial_kernel
  obtain ⟨a, b, ha, hb, hdiff⟩ := split_cover k
  have hp : project (encode a) = project (encode b) := by
    apply zero_equal
    rw [← linear, hdiff, hk0]
  have he : encode a = encode b :=
    (correct a ha).symm.trans (by rw [hp]; exact correct b hb)
  apply hk
  calc
    k = addS (encode a) (encode b) := hdiff.symm
    _ = zeroS := by rw [he]; exact self_cancel _

-- #655: executable coefficient operations; ascending powers.
def polyLinear (p : List Nat) (x : Nat) : List Nat :=
  (List.range (p.length + 1)).map (fun i =>
    mul (coeff p i) x ^^^ (if i == 0 then 0 else coeff p (i-1)))

def fromRoots (rs : List Nat) : List Nat :=
  rs.foldl polyLinear [1]

def half (p : List Nat) (parity : Nat) : List Nat :=
  trim ((List.range 18).map (fun i => powF (coeff p (2*i+parity)) 2048))

def remAux : Nat → List Nat → List Nat → List Nat
  | 0, a, _ => a
  | n+1, a, b =>
    if b.isEmpty || decide (a.length < b.length) then a
    else
      let offset := a.length - b.length
      let lead := coeff b (b.length-1)
      let factor := mul (coeff a (a.length-1)) (if lead == 1 then 1 else powF lead 4094)
      let next := trim ((List.range a.length).map (fun i =>
        coeff a i ^^^ (if i < offset then 0 else mul factor (coeff b (i-offset)))))
      remAux n next b

def remP (a b : List Nat) : List Nat := remAux 36 (trim a) (trim b)

def profileAux : Nat → List Nat → List Nat → List Nat
  | 0, _, _ => []
  | n+1, b, a =>
    if a.isEmpty then [] else (a.length-1) :: profileAux n a (remP b a)

-- Same initialization as integrated.cpp: a = rem(A,B), then record a degrees.
def euclidProfile (p : List Nat) : List Nat :=
  let a := half p 0
  let b := half p 1
  profileAux 36 b (remP a b)

def fixedProfile : List Nat := (List.range 17).reverse
def counterRoots : List Nat := [1, 207, 330, 398, 685, 692, 826, 936, 937, 1064, 1198, 1199, 1255, 1319, 1631, 1798, 1799, 1813, 1930, 2055, 2153, 2214, 2441, 2542, 2609, 2739, 2877, 2883, 2939, 3137, 3182, 3214, 3273, 3364, 3684]
def counterP : List Nat := [1] ++ List.replicate 34 0 ++ [1]

def legalRoots (rs : List Nat) : Prop :=
  rs.length = 35 ∧ rs.Nodup ∧ rs.all (fun x => decide (0 < x ∧ x < 4096)) = true

def legalLocator (p : List Nat) : Prop :=
  ∃ rs, legalRoots rs ∧ p = fromRoots rs

theorem roots_legal : legalRoots counterRoots := by
  unfold legalRoots
  decide

theorem roots_polynomial : fromRoots counterRoots = counterP := by decide
theorem roots_order35 : counterRoots.all (fun x => powF x 35 == 1) = true := by decide
theorem even_half : half counterP 0 = [1] := by decide
theorem odd_half : half counterP 1 = List.replicate 17 0 ++ [1] := by decide
theorem degree_drop : euclidProfile counterP = [0] := by decide

-- Squarefree witness: P = 1 + X*P'; also directly a product of 35 distinct
-- nonzero linear factors. The numerator for unit error amplitudes is P'.
def derivative (p : List Nat) : List Nat :=
  trim ((List.range (p.length-1)).map (fun i => if i % 2 == 0 then coeff p (i+1) else 0))
def evalP (p : List Nat) (x : Nat) : Nat :=
  p.foldr (fun c y => c ^^^ mul y x) 0

theorem derivative_counter : derivative counterP = List.replicate 34 0 ++ [1] := by decide
theorem roots_simple : counterRoots.all (fun x =>
    evalP counterP x == 0 && !(evalP (derivative counterP) x == 0)) = true := by decide

-- In the source fixture N = sum of e*P/(X+x) over physical roots.
-- For all e=1, compute each geometric quotient and sum it explicitly.
def powers : Nat → Nat → Nat → List Nat
  | 0, _, _ => []
  | n+1, x, v => v :: powers n x (mul x v)
def unitNumerator (rs : List Nat) : List Nat :=
  rs.foldl (fun p x => List.zipWith (fun a b => a ^^^ b) p
    (powers 35 x 1).reverse) (List.replicate 35 0)

theorem numerator_unit : unitNumerator counterRoots = derivative counterP := by decide

theorem fixed_profile_not_universal :
    ¬ (∀ p, legalLocator p → euclidProfile p = fixedProfile) := by
  intro h
  have hlegal : legalLocator counterP :=
    ⟨counterRoots, roots_legal, roots_polynomial.symm⟩
  have hp := h counterP hlegal
  rw [degree_drop] at hp
  exact (by decide : [0] ≠ fixedProfile) hp

-- A total raw-S connection must select a valid chart for EVERY legal input
-- and restore the encodePrefix, including the phase contract. This is a composition
-- lemma, not a certificate that any existing encodePrefix or physical selector works.
theorem compose_total_charts {Raw Mid Chart : Type}
    (legal : Raw → Prop) (encodePrefix : Raw → Mid) (unprefix : Mid → Raw)
    (select : Mid → Chart) (domain : Chart → Mid → Prop)
    (stage : Chart → Mid → Mid × Bool) (phaseSpec : Raw → Bool)
    (coverage : ∀ x, legal x → domain (select (encodePrefix x)) (encodePrefix x))
    (inverse_prefix : ∀ x, legal x → unprefix (encodePrefix x) = x)
    (local_restore_phase : ∀ x c, legal x → domain c (encodePrefix x) →
      stage c (encodePrefix x) = (encodePrefix x, phaseSpec x)) :
    ∀ x, legal x →
      (unprefix (stage (select (encodePrefix x)) (encodePrefix x)).1,
       (stage (select (encodePrefix x)) (encodePrefix x)).2) = (x, phaseSpec x) := by
  intro x hx
  rw [local_restore_phase x (select (encodePrefix x)) hx (coverage x hx)]
  rw [inverse_prefix x hx]

end GVQCC.GeneralDQI
#print axioms GVQCC.GeneralDQI.rawA_check
#print axioms GVQCC.GeneralDQI.rawB_check
#print axioms GVQCC.GeneralDQI.quotientA_check
#print axioms GVQCC.GeneralDQI.quotientB_check
#print axioms GVQCC.GeneralDQI.no_quotient_only_recovery
#print axioms GVQCC.GeneralDQI.fixed_linear_obstruction
#print axioms GVQCC.GeneralDQI.roots_polynomial
#print axioms GVQCC.GeneralDQI.roots_simple
#print axioms GVQCC.GeneralDQI.numerator_unit
#print axioms GVQCC.GeneralDQI.degree_drop
#print axioms GVQCC.GeneralDQI.fixed_profile_not_universal
#print axioms GVQCC.GeneralDQI.compose_total_charts
