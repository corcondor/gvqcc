import Std
set_option maxRecDepth 20000
set_option maxHeartbeats 4000000
namespace DeferredMonomial

def parity : List Bool → Bool
  | [] => false
  | x :: xs => x ^^ parity xs

def mon : List Bool → Bool
  | [] => true
  | x :: xs => x && mon xs

theorem xor_interchange (a b c d : Bool) :
    ((a ^^ b) ^^ (c ^^ d)) = ((a ^^ c) ^^ (b ^^ d)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem mon_append (xs ys : List Bool) :
    mon (xs ++ ys) = (mon xs && mon ys) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.cons_append, mon, ih]
    cases x <;> rfl

theorem mon_extend (x y z : Bool) :
    ((x && y) && z) = (x && (y && z)) := by
  cases x <;> cases y <;> cases z <;> decide

theorem hmr_erase_debt (p v coin : Bool) :
    ((p ^^ (coin && v)) ^^ (coin && v)) = p := by
  cases p <;> cases v <;> cases coin <;> decide

theorem merge_same_monomial (m n v : Bool) :
    ((m && v) ^^ (n && v)) = ((m ^^ n) && v) := by
  cases m <;> cases n <;> cases v <;> decide

theorem split_debt (m a b : Bool) :
    (m && (a && b)) = ((m && a) && b) := by
  cases m <;> cases a <;> cases b <;> decide

def ledger (ev : List (Bool × Bool)) : Bool :=
  parity (ev.map (fun p => p.1 && p.2))

theorem deferred_repayment (phase : Bool) (ev : List (Bool × Bool)) :
    ((phase ^^ ledger ev) ^^ ledger ev) = phase := by
  cases phase <;> cases ledger ev <;> decide

theorem parity_map_xor (ev : List (Bool × Bool)) :
    parity (ev.map (fun p => p.1 ^^ p.2)) =
      (parity (ev.map Prod.fst) ^^ parity (ev.map Prod.snd)) := by
  induction ev with
  | nil => rfl
  | cons p ps ih =>
    simp only [List.map_cons, parity]
    rw [ih]
    exact xor_interchange p.1 p.2 (parity (ps.map Prod.fst)) (parity (ps.map Prod.snd))

theorem total_phase (old newDebt : List (Bool × Bool))
    (h : parity (old.map Prod.fst) = parity (newDebt.map Prod.fst))
    (hd : parity (newDebt.map Prod.snd) = false) :
    parity (newDebt.map (fun p => p.1 ^^ p.2)) = parity (old.map Prod.fst) := by
  rw [parity_map_xor, hd, ← h]
  cases parity (old.map Prod.fst) <;> decide

theorem mobius_one_bit (x a b : Bool) :
    (if x then b else a) = (a ^^ (x && (a ^^ b))) := by
  cases x <;> cases a <;> cases b <;> decide

theorem mobius_inverse (a b : Bool) :
    ((b ^^ a) ^^ a) = b := by
  cases a <;> cases b <;> decide

theorem phase_distribute (h a b c : Bool) :
    (h && a && (b ^^ c)) = ((h && a && b) ^^ (h && a && c)) := by
  cases h <;> cases a <;> cases b <;> cases c <;> decide

def aOrder : List Nat := [1,2,4,8,3,7,15,5,13,9,11,6,14,10,12]
def highSchedule : List Nat :=
  [0,16,32,48] ++ aOrder.flatMap (fun a => [a,a+16,a+48,a+32])

theorem schedule_coverage :
    highSchedule.length = 64 ∧
      (List.range 64).all (fun m => highSchedule.count m == 1) = true := by decide

theorem high_products :
    (highSchedule.filter (fun m => !([0,1,2,4,8,16,32] : List Nat).contains m)).length = 57 := by decide

def mono (m : Nat) : List Bool → Bool
  | [] => true
  | x :: xs => (if m % 2 == 1 then x else true) && mono (m / 2) xs

def bits3 (v : Nat) : List Bool := [v % 2 == 1, v / 2 % 2 == 1, v / 4 % 2 == 1]

/-- Concrete six-bit product table, all 4096 pairs (mask,input).
    This proves the Boolean split, not its native-wire allocation. -/
theorem split3_table :
    (List.range 64).all (fun m =>
      (List.range 64).all (fun x =>
        mono m (bits3 x ++ bits3 (x/8)) ==
          (mono (m%8) (bits3 x) && mono (m/8) (bits3 (x/8))))) = true := by decide

theorem resource_receipt :
    (57 + 57 + 8 + 12*63)*35 = 30730 ∧
      57+3 = 60 ∧ 840+60 = 900 ∧
      31920 - 30730 = 1190 ∧
      63105 - 2*30730 = 1645 := by decide

#print axioms xor_interchange
#print axioms mon_append
#print axioms mon_extend
#print axioms hmr_erase_debt
#print axioms merge_same_monomial
#print axioms split_debt
#print axioms deferred_repayment
#print axioms parity_map_xor
#print axioms total_phase
#print axioms mobius_one_bit
#print axioms mobius_inverse
#print axioms phase_distribute
#print axioms schedule_coverage
#print axioms high_products
#print axioms split3_table
#print axioms resource_receipt
end DeferredMonomial
