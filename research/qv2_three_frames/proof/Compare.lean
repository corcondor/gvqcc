import Std
namespace QV2.ClassicalComparison

def original (a b r : Bool) : Bool := if xor a b then a else r

-- Active branch of the borrowed-bit cell. Its final clear of t belongs to
-- the following cell in both programs. On a disabled branch neither runs.
theorem borrowed_bit (a b r : Bool) :
    let borrowed := xor b a
    let result := if borrowed then a else r
    (xor borrowed a, result, false) = (b, original a b r, false) := by
  cases a <;> cases b <;> cases r <;> rfl

end QV2.ClassicalComparison
