import Std
namespace Joint126
def bx (a b : Bool) : Bool := a != b

theorem complement_expand (a b c d : Bool) :
    (bx a c && bx b d) =
      bx (bx (bx (a && b) (c && b)) (a && d)) (c && d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem cancel_left (a b c : Bool) (h : bx a b = bx a c) : b = c := by
  cases a <;> cases b <;> cases c <;> simp_all [bx]

theorem dirty_fanout (a b x y : Bool) :
    bx (bx y x) (bx x (a && b)) = bx y (a && b) := by
  cases a <;> cases b <;> cases x <;> cases y <;> decide

theorem block_injective {V : Type} (add : V → V → V)
    (cancel : ∀ a b c, add a b = add a c → b = c)
    (A B : V → V) (hB : Function.Injective B) :
    Function.Injective (fun p : V × V => (add (A p.1) (B p.2), B p.1)) := by
  rintro ⟨x,y⟩ ⟨u,v⟩ h
  have hx : x = u := hB (congrArg Prod.snd h)
  subst u
  have hy : y = v := hB (cancel (A x) (B y) (B v) (congrArg Prod.fst h))
  subst v
  rfl

#print axioms complement_expand
#print axioms cancel_left
#print axioms dirty_fanout
#print axioms block_injective
end Joint126
