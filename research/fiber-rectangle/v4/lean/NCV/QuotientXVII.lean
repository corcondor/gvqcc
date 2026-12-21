import Mathlib.Algebra.Group.Subgroup.Basic
import Mathlib.Algebra.Group.Hom.End

/-!
# Two obstructions for additive chain data

For `T → X → Y`, invisibility means annihilating the first map, and a gauge
is a functional pulled back from `Y`. Restriction to cycles detects the first
obstruction. Even if it vanishes, the resulting functional on the image may
not extend to `Y`. Only the final splitting results assume a retraction onto
cycles; no divisibility or freeness is required anywhere.
-/
noncomputable section
namespace NCV.QuotientXVII

variable {T X Y A : Type*} [AddCommGroup T] [AddCommGroup X] [AddCommGroup Y]
  [AddCommGroup A] (D : T →+ X) (B : X →+ Y)

/-- Pullback of a functional defined on the entire target. -/
def Gauge (f : X →+ A) : Prop := ∃ g : Y →+ A, g.comp B = f

/-- Extending off the image is a separate problem for general coefficients. -/
def Extends (h : B.range →+ A) : Prop := ∃ g : Y →+ A, g.comp B.range.subtype = h

/-- A chain boundary, viewed as a cycle. -/
def boundary (hBD : B.comp D = 0) : T →+ B.ker :=
  D.codRestrict B.ker fun t => AddMonoidHom.mem_ker.mpr (DFunLike.congr_fun hBD t)

theorem invisible_iff (hBD : B.comp D = 0) (f : X →+ A) :
    f.comp D = 0 ↔ (f.comp B.ker.subtype).comp (boundary D B hBD) = 0 := Iff.rfl

/-- The unique image functional obtained once the cycle obstruction vanishes. -/
def descend (f : X →+ A) (hz : f.comp B.ker.subtype = 0) : B.range →+ A :=
  B.rangeRestrict.liftOfSurjective B.rangeRestrict_surjective ⟨f, by
    rw [B.ker_rangeRestrict]
    exact fun x hx => AddMonoidHom.mem_ker.mpr (DFunLike.congr_fun hz ⟨x, hx⟩)⟩

theorem descend_comp (f : X →+ A) (hz : f.comp B.ker.subtype = 0) :
    (descend B f hz).comp B.rangeRestrict = f := by
  unfold descend AddMonoidHom.liftOfSurjective
  exact AddMonoidHom.liftOfRightInverse_comp _ _ _ _

theorem pullback_zero (h : B.range →+ A) :
    (h.comp B.rangeRestrict).comp B.ker.subtype = 0 := by
  apply AddMonoidHom.ext
  intro x
  have hx : B.rangeRestrict x.val = 0 := Subtype.ext x.property
  exact (congrArg h hx).trans (map_zero h)

/-- Exactness at data, with uniqueness before taking gauge classes. -/
theorem restriction_zero_iff (f : X →+ A) :
    f.comp B.ker.subtype = 0 ↔ ∃! h : B.range →+ A, h.comp B.rangeRestrict = f := by
  constructor
  · intro hz
    refine ⟨descend B f hz, descend_comp B f hz, fun h he => ?_⟩
    exact (AddMonoidHom.cancel_right B.rangeRestrict_surjective).mp
      (he.trans (descend_comp B f hz).symm)
  · rintro ⟨h, rfl, _⟩
    exact pullback_zero B h

/-- Pullback induces an injection modulo extendible functionals. -/
theorem pullback_gauge_iff (h : B.range →+ A) :
    Gauge B (h.comp B.rangeRestrict) ↔ Extends B h := by
  constructor
  · rintro ⟨g, hg⟩
    exact ⟨g, (AddMonoidHom.cancel_right B.rangeRestrict_surjective).mp hg⟩
  · rintro ⟨g, rfl⟩
    exact ⟨g, rfl⟩

/-- Both obstructions must vanish, and together they suffice. -/
theorem gauge_iff (f : X →+ A) :
    Gauge B f ↔ ∃ hz : f.comp B.ker.subtype = 0, Extends B (descend B f hz) := by
  constructor
  · rintro ⟨g, rfl⟩
    refine ⟨pullback_zero B (g.comp B.range.subtype), ?_⟩
    rw [← pullback_gauge_iff, descend_comp]
    exact ⟨g, rfl⟩
  · rintro ⟨hz, he⟩
    simpa only [descend_comp] using (pullback_gauge_iff B _).mpr he

/-- Gauge changes preserve the cycle coordinate, hence also the response. -/
theorem gauge_zero (hBD : B.comp D = 0) {f : X →+ A} (hg : Gauge B f) :
    f.comp B.ker.subtype = 0 ∧ f.comp D = 0 := by
  obtain ⟨hz, _⟩ := (gauge_iff B f).mp hg
  refine ⟨hz, ?_⟩
  rw [invisible_iff D B hBD, hz]
  rfl

/-- A nonextendible image character gives an invisible nongauge with zero
cycle restriction, not merely an abstract failure of a lifting condition. -/
theorem nonextendible_witness (hBD : B.comp D = 0) (h : B.range →+ A)
    (hne : ¬ Extends B h) :
    (h.comp B.rangeRestrict).comp D = 0 ∧
    (h.comp B.rangeRestrict).comp B.ker.subtype = 0 ∧ ¬ Gauge B (h.comp B.rangeRestrict) := by
  refine ⟨?_, pullback_zero B h, mt (pullback_gauge_iff B h).mp hne⟩
  rw [invisible_iff D B hBD, pullback_zero]
  rfl

variable (p : X →+ B.ker) (hp : p.comp B.ker.subtype = AddMonoidHom.id B.ker)
include hp

/-- A retraction realizes every functional on cycles annihilating boundaries. -/
theorem lift_cycles (hBD : B.comp D = 0) (c : B.ker →+ A)
    (hc : c.comp (boundary D B hBD) = 0) :
    (c.comp p).comp D = 0 ∧ (c.comp p).comp B.ker.subtype = c := by
  have hr : (c.comp p).comp B.ker.subtype = c := by
    rw [AddMonoidHom.comp_assoc, hp]; rfl
  exact ⟨(invisible_iff D B hBD _).mpr (by rw [hr, hc]), hr⟩

/-- Split coordinates for all data: the first coordinate is restriction, and
subtracting its lift leaves one uniquely determined image functional. -/
theorem split_coordinates (f : X →+ A) :
    ∃! h : B.range →+ A, f = (f.comp B.ker.subtype).comp p + h.comp B.rangeRestrict := by
  have hz : (f - (f.comp B.ker.subtype).comp p).comp B.ker.subtype = 0 := by
    rw [AddMonoidHom.sub_comp, AddMonoidHom.comp_assoc, hp]
    exact sub_self _
  obtain ⟨h, he, hu⟩ := (restriction_zero_iff B _).mp hz
  refine ⟨h, (sub_eq_iff_eq_add').mp he.symm, ?_⟩
  exact fun k hk => hu k ((sub_eq_iff_eq_add').mpr hk).symm

theorem split_restrict (c : B.ker →+ A) (h : B.range →+ A) :
    (c.comp p + h.comp B.rangeRestrict).comp B.ker.subtype = c := by
  rw [AddMonoidHom.add_comp, pullback_zero, add_zero, AddMonoidHom.comp_assoc, hp]
  rfl

/-- Invisibility imposes no constraint on the image coordinate. -/
theorem split_invisible_iff (hBD : B.comp D = 0) (c : B.ker →+ A) (h : B.range →+ A) :
    (c.comp p + h.comp B.rangeRestrict).comp D = 0 ↔ c.comp (boundary D B hBD) = 0 := by
  rw [invisible_iff D B hBD, split_restrict B p hp]

/-- In split coordinates, the cycle coordinate must vanish, while the
image coordinate only needs to extend. -/
theorem split_gauge_iff (c : B.ker →+ A) (h : B.range →+ A) :
    Gauge B (c.comp p + h.comp B.rangeRestrict) ↔ c = 0 ∧ Extends B h := by
  constructor
  · intro hg
    obtain ⟨hz, _⟩ := (gauge_iff B _).mp hg
    have hc : c = 0 := (split_restrict B p hp c h).symm.trans hz
    refine ⟨hc, (pullback_gauge_iff B h).mp ?_⟩
    simpa [hc] using hg
  · rintro ⟨rfl, he⟩
    simpa using (pullback_gauge_iff B h).mpr he

/-- Equality modulo gauge in the split presentation: cycle coordinates agree
exactly; image coordinates agree modulo restrictions from the target. -/
theorem split_equiv_iff (c c' : B.ker →+ A) (h h' : B.range →+ A) :
    Gauge B ((c.comp p + h.comp B.rangeRestrict) - (c'.comp p + h'.comp B.rangeRestrict)) ↔
      c = c' ∧ Extends B (h - h') := by
  rw [add_sub_add_comm, ← AddMonoidHom.sub_comp, ← AddMonoidHom.sub_comp,
    split_gauge_iff B p hp, sub_eq_zero]

end NCV.QuotientXVII
