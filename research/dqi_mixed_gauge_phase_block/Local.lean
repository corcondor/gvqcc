import Std
namespace MixedGauge

theorem mulFour {K : Type} (m : K → K → K)
    (ma : ∀ a b c, m (m a b) c = m a (m b c))
    (mc : ∀ a b, m a b = m b a) (a b c d : K) :
    m (m a b) (m c d) = m (m a c) (m b d) := by
  calc
    m (m a b) (m c d) = m a (m b (m c d)) := ma _ _ _
    _ = m a (m (m b c) d) := by rw [ma b c d]
    _ = m a (m (m c b) d) := by rw [mc b c]
    _ = m a (m c (m b d)) := by rw [ma c b d]
    _ = m (m a c) (m b d) := (ma _ _ _).symm

theorem mixedUpdate {K : Type} (m : K → K → K) (one : K)
    (ma : ∀ a b c, m (m a b) c = m a (m b c))
    (mc : ∀ a b, m a b = m b a)
    (mi : ∀ a, m one a = a)
    (a ai di v : K) (ha : m a ai = one) :
    m (m a di) (m v ai) = m v di := by
  calc
    m (m a di) (m v ai) = m (m a di) (m ai v) := by rw [mc v ai]
    _ = m (m a ai) (m di v) := mulFour m ma mc _ _ _ _
    _ = m di v := by rw [ha, mi]
    _ = m v di := mc _ _

theorem mixedPhase {K : Type} (m : K → K → K)
    (ma : ∀ a b c, m (m a b) c = m a (m b c))
    (mc : ∀ a b, m a b = m b a) (u v ai di : K) :
    m (m u di) (m v ai) = m (m u v) (m ai di) := by
  calc
    m (m u di) (m v ai) = m (m u v) (m di ai) := mulFour m ma mc _ _ _ _
    _ = m (m u v) (m ai di) := by rw [mc di ai]

theorem normalizeRestore {K : Type} (m : K → K → K) (one : K)
    (ma : ∀ a b c, m (m a b) c = m a (m b c))
    (mi : ∀ a, m a one = a) (v a ai : K) (ha : m ai a = one) :
    m (m v ai) a = v := by rw [ma, ha, mi]

theorem blockAdjugate {K : Type} (add m : K → K → K) (zero : K)
    (mc : ∀ a b, m a b = m b a)
    (self : ∀ x, add x x = zero)
    (ac : ∀ x y, add x y = add y x)
    (a b c : K) :
    add (m a c) (m b b) = add (m a c) (m b b) ∧
    add (m a b) (m b a) = zero ∧
    add (m b c) (m c b) = zero ∧
    add (m b b) (m c a) = add (m a c) (m b b) := by
  constructor
  · rfl
  constructor
  · rw [mc b a, self]
  constructor
  · rw [mc c b, self]
  · rw [mc c a, ac]

theorem measurementDebt (phase coin value : Bool) :
    Bool.xor (Bool.xor phase (coin && value)) (coin && value) = phase := by
  cases phase <;> cases coin <;> cases value <;> decide

theorem jointMeasurementDebt (m a b : Bool) :
    (m && Bool.xor a b) = Bool.xor (m && a) (m && b) := by
  cases m <;> cases a <;> cases b <;> decide

#print axioms mulFour
#print axioms mixedUpdate
#print axioms mixedPhase
#print axioms normalizeRestore
#print axioms blockAdjugate
#print axioms measurementDebt
#print axioms jointMeasurementDebt
end MixedGauge
