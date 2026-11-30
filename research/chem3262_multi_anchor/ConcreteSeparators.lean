import Std
set_option warningAsError true
namespace ConcreteSeparators

-- The six nontrivial formal two-anchor systems from iter4.
-- Each separator is one coordinate of the compressed two-copy quotient.
def valid (bit target : Nat) (cols : List Nat) : Bool :=
  target.testBit bit && cols.all (fun c => !(c.testBit bit))

def selectedParity (bit : Nat) : List Nat → List Bool → Bool
  | c :: cs, m :: ms => (m && c.testBit bit) ^^ selectedParity bit cs ms
  | _, _ => false

theorem no_column_bit (bit : Nat) (cols : List Nat) (m : List Bool)
    (h : ∀ c, c ∈ cols → c.testBit bit = false) :
    selectedParity bit cols m = false := by
  induction cols generalizing m with
  | nil => rfl
  | cons c cs ih =>
    cases m with
    | nil => rfl
    | cons x xs =>
      have hc : c.testBit bit = false := h c (by simp)
      have hs : ∀ d, d ∈ cs → d.testBit bit = false := by
        intro d hd
        exact h d (by simp [hd])
      simp only [selectedParity, hc, ih xs hs]
      cases x <;> decide

theorem separator_impossible (bit target : Nat) (cols : List Nat) (m : List Bool)
    (h : ∀ c, c ∈ cols → c.testBit bit = false)
    (ht : target.testBit bit = true) :
    selectedParity bit cols m ≠ target.testBit bit := by
  rw [no_column_bit bit cols m h, ht]
  decide

theorem bank2 : valid 127 0x80000000000000000000000000000200
  [0x509380000000000021,0x1424e0000000000008400000000509380000000000021] = true := by decide
theorem bank8 : valid 106 0x400000000000000000000000001
  [0x200000,0x4000000000,0x8000000000000000000000000040000000,0x40000000000000000000000000200000000,0x11000040000000000000000000088000200000] = true := by decide
theorem bank13a : valid 130 0x400000000000000000000000000000200
  [0x4000000000000000000000000000000000000,0x4000000000000000000000000020000000000,0x800000000000000000000000000000000000000] = true := by decide
theorem bank13b : valid 130 0x400000000000000000000000000000400
  [0x4000000000000000000000000000000000000,0x4000000000000000000000000020000000000,0x800000000000000000000000000000000000000] = true := by decide
theorem bank13c : valid 152 0x100000000000000000000000000000000006000
  [0x800000000000000000000000000000000000000,0x800000000000000000000000004000000000000,0x1000000000000000000000000000000000000000] = true := by decide
theorem bank13d : valid 152 0x100000000000000000000000000000000800000
  [0x800000000000000000000000000000000000000,0x800000000000000000000000004000000000000,0x1000000000000000000000000000000000000000] = true := by decide

#print axioms no_column_bit
#print axioms separator_impossible
#print axioms bank2
#print axioms bank8
#print axioms bank13a
#print axioms bank13b
#print axioms bank13c
#print axioms bank13d
end ConcreteSeparators
