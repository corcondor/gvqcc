import Std

namespace C44.TripleTransport

/-- Three target directions U, V and U XOR V. Entries are evaluated per
    input and per output bit, so U and V may be arbitrary output masks. -/
def injected (u v x y z : Bool) : Bool :=
  Bool.xor (Bool.xor (u && x) (v && y)) (Bool.xor u v && z)

theorem two_differences (u v x y z : Bool) :
    injected u v x y z = Bool.xor (u && Bool.xor x z) (v && Bool.xor y z) := by
  cases u <;> cases v <;> cases x <;> cases y <;> cases z <;> decide

theorem common_trace_cancels (u v trace : Bool) :
    injected u v trace trace trace = false := by
  cases u <;> cases v <;> cases trace <;> decide

theorem group_support {A G : Type} (g : A → G) (target : G)
    (x y z : A → Bool) (u v : Bool)
    (outside : ∀ a, g a ≠ target → x a = z a ∧ y a = z a)
    (a : A) (ha : g a ≠ target) :
    injected u v (x a) (y a) (z a) = false := by
  obtain ⟨hx,hy⟩ := outside a ha
  rw [hx,hy,common_trace_cancels]

/-- A common change to all three activation histories has no effect on
    the combined output. This permits the two endpoint traces to differ. -/
theorem endpoint_agreement (u v x y z m : Bool) :
    injected u v (Bool.xor x m) (Bool.xor y m) (Bool.xor z m) =
    injected u v x y z := by
  cases u <;> cases v <;> cases x <;> cases y <;> cases z <;> cases m <;> decide

end C44.TripleTransport

#print axioms C44.TripleTransport.two_differences
#print axioms C44.TripleTransport.common_trace_cancels
#print axioms C44.TripleTransport.group_support
#print axioms C44.TripleTransport.endpoint_agreement
