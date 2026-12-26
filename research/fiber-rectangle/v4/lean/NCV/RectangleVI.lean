import Mathlib.Data.Fintype.EquivFin

/-!
# Rectangle parity in a signed complete graph

`true` denotes a negative edge, so multiplication of signs is XOR. Only the
values on distinct vertices matter. The four edges of a rectangle go between
its two rows `u,u'` and its two columns `v,v'`, not along the diagonals.
-/

namespace NCV.RectangleVI

variable {V : Type*}

def SymmetricOffDiag (s : V → V → Bool) : Prop :=
  ∀ i j, i ≠ j → s i j = s j i

def Simple (u u' v v' : V) : Prop :=
  u ≠ u' ∧ v ≠ v' ∧ u ≠ v ∧ u ≠ v' ∧ u' ≠ v ∧ u' ≠ v'

def parity (s : V → V → Bool) (u u' v v' : V) : Bool :=
  (s u v ^^ s u v') ^^ (s u' v ^^ s u' v')

def AllEven (s : V → V → Bool) : Prop :=
  ∀ u u' v v', Simple u u' v v' → parity s u u' v v' = false

/-- Switching to a constant sign: all positive if `c = false`, all negative otherwise. -/
def SwitchConstant (s : V → V → Bool) : Prop :=
  ∃ (d : V → Bool) (c : Bool), ∀ i j, i ≠ j → s i j = (d i ^^ d j ^^ c)

/-- Close a fixed interior path with the anchor edge `xy`. `L x` and `R y`
are the two attachment signs and `κ` is the parity of the interior edges. -/
def closure (s : V → V → Bool) (L R : V → Bool) (κ : Bool) (x y : V) : Bool :=
  s x y ^^ L x ^^ R y ^^ κ

/-- XOR over the four anchors cancels both attachments and the whole interior.
This identity needs neither symmetry nor a distinctness assumption. -/
theorem closure_parity (s : V → V → Bool) (L R : V → Bool) (κ : Bool) (u u' v v' : V) :
    parity (closure s L R κ) u u' v v' = parity s u u' v v' := by
  have row : ∀ a b l r t k : Bool,
      ((a ^^ l ^^ r ^^ k) ^^ (b ^^ l ^^ t ^^ k)) = ((a ^^ b) ^^ (r ^^ t)) := by decide
  have cancel : ∀ a b t : Bool, ((a ^^ t) ^^ (b ^^ t)) = (a ^^ b) := by decide
  unfold parity closure
  rw [row, row, cancel]

variable {s : V → V → Bool}

/-- In particular, an odd rectangle produces both signs for each fixed interior. -/
theorem both_closure_signs {u u' v v' : V} (h : parity s u u' v v' = true)
    (L R : V → Bool) (κ b : Bool) :
    ∃ x y, (x = u ∨ x = u') ∧ (y = v ∨ y = v') ∧ closure s L R κ x y = b := by
  have hits : ∀ a b c d t : Bool, ((a ^^ b) ^^ (c ^^ d)) = true →
      a = t ∨ b = t ∨ c = t ∨ d = t := by decide
  have hp := (closure_parity s L R κ u u' v v').trans h
  unfold parity at hp
  rcases hits _ _ _ _ b hp with e | e | e | e
  · exact ⟨u, v, .inl rfl, .inl rfl, e⟩
  · exact ⟨u, v', .inl rfl, .inr rfl, e⟩
  · exact ⟨u', v, .inr rfl, .inl rfl, e⟩
  · exact ⟨u', v', .inr rfl, .inr rfl, e⟩

theorem SwitchConstant.allEven (hs : SwitchConstant s) : AllEven s := by
  obtain ⟨d, c, hd⟩ := hs
  rintro u u' v v' ⟨_, _, huv, huv', hu'v, hu'v'⟩
  have zero := closure_parity (fun _ _ => false) d d c u u' v v'
  unfold parity
  rw [hd u v huv, hd u v' huv', hd u' v hu'v, hd u' v' hu'v']
  simpa only [parity, closure, Bool.false_xor] using zero

private def triangle (s : V → V → Bool) (r x y : V) : Bool :=
  s x y ^^ (s r x ^^ s r y)

private lemma triangle_swap (hs : SymmetricOffDiag s) {r x y : V} (hxy : x ≠ y) :
    triangle s r x y = triangle s r y x := by
  unfold triangle
  rw [hs x y hxy, Bool.xor_comm (s r x)]

/-- Two triangles sharing an edge differ by precisely a rectangle. -/
private lemma triangle_move (he : AllEven s) {r x y z : V}
    (hrx : r ≠ x) (hry : r ≠ y) (hrz : r ≠ z) (hxy : x ≠ y) (hxz : x ≠ z) :
    triangle s r x y = triangle s r x z := by
  by_cases hyz : y = z
  · rw [hyz]
  have move : ∀ a b c d e : Bool, ((a ^^ b) ^^ (c ^^ d)) = false →
      (a ^^ (e ^^ c)) = (b ^^ (e ^^ d)) := by decide
  exact move _ _ _ _ _ (he x r y z ⟨hrx.symm, hyz, hxy, hxz, hry, hrz⟩)

/-- Use one root `r`. Every triangle through `r` has the parity of `rab`:
first move the opposite edge to meet `a`, then move its other end to `b`. -/
private lemma root_constant (hs : SymmetricOffDiag s) (he : AllEven s)
    {r a b : V} (hra : r ≠ a) (hrb : r ≠ b) (hab : a ≠ b)
    {i j : V} (hri : r ≠ i) (hrj : r ≠ j) (hij : i ≠ j) :
    triangle s r i j = triangle s r a b := by
  by_cases hia : i = a
  · subst i
    exact triangle_move he hra hrj hrb hij hab
  exact (triangle_move he hri hrj hra hij hia).trans
    ((triangle_swap hs hia).trans (triangle_move he hra hri hrb (Ne.symm hia) hab))

/-- Vanishing simple rectangle parities characterize the two constant switching classes. -/
theorem allEven_iff_switchConstant [Fintype V] (hn : 4 ≤ Fintype.card V)
    (hs : SymmetricOffDiag s) : AllEven s ↔ SwitchConstant s := by
  classical
  refine ⟨fun he => ?_, SwitchConstant.allEven⟩
  obtain ⟨f⟩ := Function.Embedding.nonempty_of_card_le
    (show Fintype.card (Fin 4) ≤ Fintype.card V by simpa using hn)
  let r := f 0
  let a := f 1
  let b := f 2
  have hra : r ≠ a := f.injective.ne (by decide : (0 : Fin 4) ≠ 1)
  have hrb : r ≠ b := f.injective.ne (by decide : (0 : Fin 4) ≠ 2)
  have hab : a ≠ b := f.injective.ne (by decide : (1 : Fin 4) ≠ 2)
  let c := triangle s r a b
  refine ⟨fun i => if i = r then c else s r i, c, ?_⟩
  intro i j hij
  dsimp only
  by_cases hi : i = r
  · subst i
    simp only [if_pos rfl, if_neg hij.symm]
    exact (show ∀ x k : Bool, x = (k ^^ x ^^ k) by decide) _ _
  by_cases hj : j = r
  · subst j
    rw [hs i r hij, if_neg hi, if_pos rfl, Bool.xor_assoc, Bool.xor_self, Bool.xor_false]
  rw [if_neg hi, if_neg hj]
  have solve : ∀ x y k : Bool, (x ^^ y) = k → x = (y ^^ k) := by decide
  exact solve _ _ _ (root_constant hs he hra hrb hab (Ne.symm hi) (Ne.symm hj) hij)

/-- A signing outside both constant switching classes has a simple odd rectangle. -/
theorem exists_odd_rectangle [Fintype V] (hn : 4 ≤ Fintype.card V)
    (hs : SymmetricOffDiag s) (h : ¬ SwitchConstant s) :
    ∃ u u' v v', Simple u u' v v' ∧ parity s u u' v v' = true := by
  by_contra hnone
  apply h ((allEven_iff_switchConstant hn hs).mp ?_)
  intro u u' v v' hsimple
  exact Bool.eq_false_iff.mpr fun hodd => hnone ⟨u, u', v, v', hsimple, hodd⟩

end NCV.RectangleVI
