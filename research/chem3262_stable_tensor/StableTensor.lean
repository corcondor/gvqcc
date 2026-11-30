import Std
set_option warningAsError true
set_option maxRecDepth 100000
set_option maxHeartbeats 0
namespace StableTensor

abbrev F (α : Type) := α → Bool
def bx := Bool.xor

structure Term (α β : Type) where
  left : F α
  right : F α
  weight : F β

def polar {α β : Type} (t : Term α β) (j : β) (i x : α) : Bool :=
  t.weight j && bx (t.left i && t.right x) (t.right i && t.left x)

def flatten {α β : Type} (ts : List (Term α β)) (j : β) (i x : α) : Bool :=
  match ts with
  | [] => false
  | t::rest => bx (polar t j i x) (flatten rest j i x)

def factors {α β : Type} (ts : List (Term α β)) : List (F α) :=
  match ts with
  | [] => []
  | t::rest => t.right :: t.left :: factors rest

def coefficients {α β : Type} (ts : List (Term α β)) (j : β) (i : α) :
    List (Bool × F α) :=
  match ts with
  | [] => []
  | t::rest => (t.weight j && t.left i,t.right) ::
      (t.weight j && t.right i,t.left) :: coefficients rest j i

def eval {α : Type} (cs : List (Bool × F α)) (x : α) : Bool :=
  match cs with
  | [] => false
  | (c,f)::rest => bx (c && f x) (eval rest x)

theorem polar_distribute (m a b c d e : Bool) :
    bx (m && bx (a && b) (c && d)) e =
    bx ((m && a) && b) (bx ((m && c) && d) e) := by
  cases m <;> cases a <;> cases b <;> cases c <;> cases d <;> cases e <;> decide

/-- Every row of every output slice is a linear combination of the SAME
    two factor vectors per product, even if output weights differ. -/
theorem flatten_span {α β : Type} (ts : List (Term α β)) (j : β) (i x : α) :
    flatten ts j i x = eval (coefficients ts j i) x := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    simp only [flatten, coefficients, eval, polar, ih]
    exact polar_distribute (t.weight j) (t.left i) (t.right x)
      (t.right i) (t.left x) (eval (coefficients ts j i) x)

theorem coefficient_factors {α β : Type} (ts : List (Term α β)) (j : β) (i : α) :
    (coefficients ts j i).map Prod.snd = factors ts := by
  induction ts with
  | nil => rfl
  | cons t ts ih => simp [coefficients, factors, ih]

theorem factor_count {α β : Type} (ts : List (Term α β)) :
    (factors ts).length = 2 * ts.length := by
  induction ts with
  | nil => rfl
  | cons t ts ih => simp [factors, ih] <;> omega

/-- The dimension inequality is a separate premise: this is the arithmetic
    consequence of the ordinary generator-count bound on a span. -/
theorem lower_bound_from_generator_bound {α β : Type} (ts : List (Term α β))
    (r : Nat) (h : r ≤ (factors ts).length) :
    (r+1)/2 ≤ ts.length := by
  rw [factor_count] at h
  omega

theorem dirty_fanout (a b t u : Bool) :
    bx (bx u t) (bx t (a && b)) = bx u (a && b) := by
  cases a <;> cases b <;> cases t <;> cases u <;> decide

theorem product_basis_pivot (a b m n : Bool) :
    bx (a && m) (b && n) =
    bx ((bx a b) && m) (b && bx n m) := by
  cases a <;> cases b <;> cases m <;> cases n <;> decide

theorem shared_factor (a b c : Bool) :
    bx (a && b) (a && c) = (a && bx b c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem two_anchor_rep (p q : Bool) :
    bx p p = false ∧ bx q q = false := by
  cases p <;> cases q <;> decide

theorem same_residue_pair (x y r : Bool) :
    bx (bx x r) (bx y r) = bx x y := by
  cases x <;> cases y <;> cases r <;> decide

/-- Exact GF(2) elimination on a packed binary matrix. Each pivot eliminates
    its column from all rows, including the pivot row itself. -/
def elim (fuel : Nat) (rs : List Nat) : Nat :=
  match fuel with
  | 0 => 0
  | n+1 =>
    match rs.find? (fun r => r.testBit n) with
    | none => elim n rs
    | some p => 1 + elim n (rs.map fun r => if r.testBit n then Nat.xor r p else r)

def minor2 : List Nat :=
  [13545532364644426624, 2990702683533155952, 14399452796320745144, 14771919471176916532,
   12287936372256485934, 10489734139829883422, 2956870637141254658, 12536275198320489221,
   3748781974212176001, 11473396989530487039, 5221938910895431694, 15792388478128755466,
   736155040177498810, 1436276584981010385, 2104345056941376832, 9746213576101532032,
   6706346882450383162, 9576687990187281616, 17853338943516499406, 9381920002640347562,
   10181158805835271285, 2502797269038011549, 6432746984240994738, 762585616452865142,
   8926739363248961856, 8145200774504670360, 17035078365012145220, 13191034909588236091,
   6303021013477621661, 830222219762806744, 14848942263007581070, 3306087160026642294,
   4271812977312684479, 6922718258810245355, 7948511006776298410, 4133617685609851001,
   2496905180582056576, 13527214647753058515, 12735310647645581130, 11350830729329155139,
   4973667515173126714, 12899221227224533005, 3855776585001563153, 7017537640033733924,
   14032868668756070720, 15902474467118541905, 11039304178162746312, 6603123918167901308,
   17850188180488888106, 720373643725667447, 16549537433423397962, 4161891252577603918,
   3932542876906305851, 17398300343766089829, 18398411639860683902, 15061671842594053837,
   15989952633764542883, 11028773993780848243, 8710021866059368233, 6080818859181867878,
   17375094764250639524, 17156777552613367170, 6646664705237691236, 6015090669023180400]

/-- Concrete compressed minor exported from #422 Bank 2, [7824,10079].
    The extraction from the KMB and the general correctness of elim are
    not formalized by this computational certificate. -/
theorem minor2_certificate : minor2.length = 64 ∧ elim 64 minor2 = 64 := by decide

theorem observed_counts : (64+1)/2 = (32 : Nat) ∧
    10 * (64 + 2016) = (20800 : Nat) := by decide

#print axioms polar_distribute
#print axioms flatten_span
#print axioms coefficient_factors
#print axioms factor_count
#print axioms lower_bound_from_generator_bound
#print axioms dirty_fanout
#print axioms product_basis_pivot
#print axioms shared_factor
#print axioms two_anchor_rep
#print axioms same_residue_pair
#print axioms minor2_certificate
#print axioms observed_counts
end StableTensor
