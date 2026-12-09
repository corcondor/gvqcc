-- Local Boolean defect laws, not whole-KMB formal refinement.
def bx : Bool → Bool → Bool
  | false, y => y
  | true, y => !y

def ba : Bool → Bool → Bool
  | false, _ => false
  | true, y => y

def defect {α : Type} (f : α → Bool) (x y : α) : Bool :=
  bx (f x) (f y)

theorem xor_telescope (a b c : Bool) :
    bx a c = bx (bx a b) (bx b c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem defect_telescope {α : Type} (f : α → Bool) (x y z : α) :
    defect f x z = bx (defect f x y) (defect f y z) :=
  xor_telescope (f x) (f y) (f z)

theorem defect_chain {α β : Type} (f : α → β) (g : β → Bool) (x y : α) :
    defect (g ∘ f) x y = defect g (f x) (f y) := rfl

theorem product_defect (a b da db : Bool) :
    bx (ba (bx a da) (bx b db)) (ba a b) =
    bx (bx (ba a db) (ba b da)) (ba da db) := by
  cases a <;> cases b <;> cases da <;> cases db <;> rfl

theorem guarded_defect (a b p : Bool) :
    bx a (if p then b else a) = ba p (bx a b) := by
  cases a <;> cases b <;> cases p <;> rfl

theorem shared_product (p q r : Bool) :
    bx (ba p q) (ba p r) = ba p (bx q r) := by
  cases p <;> cases q <;> cases r <;> rfl

theorem shared_direction (d a b : Bool) :
    bx (ba d a) (ba d b) = ba d (bx a b) := by
  cases d <;> cases a <;> cases b <;> rfl

theorem hmr_defect (x p d m g : Bool) :
    ba m (bx x (ba g (ba d p))) =
    bx (ba m x) (ba (ba m g) (ba d p)) := by
  cases x <;> cases p <;> cases d <;> cases m <;> cases g <;> rfl

theorem commuting_pulses
    (x da db p q pa qb : Bool)
    (hp : ba q (bx p pa) = false)
    (hq : ba p (bx q qb) = false) :
    bx (bx x (ba db q)) (ba da (if q then pa else p)) =
    bx (bx x (ba da p)) (ba db (if p then qb else q)) := by
  cases x <;> cases da <;> cases db <;> cases p <;> cases q <;>
    cases pa <;> cases qb <;> simp [bx, ba] at *

#print axioms defect_telescope
#print axioms defect_chain
#print axioms product_defect
#print axioms guarded_defect
#print axioms shared_product
#print axioms shared_direction
#print axioms hmr_defect
#print axioms commuting_pulses
