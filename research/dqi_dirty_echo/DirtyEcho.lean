import Std
set_option warningAsError true
set_option maxHeartbeats 0
set_option maxRecDepth 20000
namespace DirtyEcho

def bx := Bool.xor

/-- The borrowed data need not be zero. The second lookup restores it. -/
theorem restore_dirty (d v : Bool) : bx (bx d v) v = d := by
  cases d <;> cases v <;> decide

theorem echo_scalar (p u d v : Bool) :
    bx (bx p (u && d)) (u && bx d v) = bx p (u && v) := by
  cases p <;> cases u <;> cases d <;> cases v <;> decide

theorem echo_three (p a f d v : Bool) :
    bx (bx p (a && f && d)) (a && f && bx d v) =
      bx p (a && f && v) := by
  cases p <;> cases a <;> cases f <;> cases d <;> cases v <;> decide

theorem clean_omission (p u v : Bool) :
    bx (bx p (u && false)) (u && bx false v) = bx p (u && v) := by
  cases p <;> cases u <;> cases v <;> decide

theorem xor_interchange (a b c d : Bool) :
    bx (bx a b) (bx c d) = bx (bx a c) (bx b d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

def parity : List Bool → Bool
  | [] => false
  | a::xs => bx a (parity xs)

theorem parity_pair (xs : List (Bool × Bool)) :
    parity (xs.map (fun p => bx p.1 p.2)) =
      bx (parity (xs.map Prod.fst)) (parity (xs.map Prod.snd)) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.map_cons,parity]
    rw [ih]
    exact xor_interchange x.1 x.2 (parity (xs.map Prod.fst)) (parity (xs.map Prod.snd))

structure Entry where
  control : Bool
  dirty : Bool
  value : Bool

def before (e : Entry) : Bool := e.control && e.dirty
def after (e : Entry) : Bool := e.control && bx e.dirty e.value
def target (e : Entry) : Bool := e.control && e.value

theorem entry_echo (e : Entry) : bx (before e) (after e) = target e := by
  rcases e with ⟨u,d,v⟩
  cases u <;> cases d <;> cases v <;> decide

/-- Complete arbitrary-list phase echo, not just an isolated product. -/
theorem vector_echo (es : List Entry) :
    bx (parity (es.map before)) (parity (es.map after)) =
      parity (es.map target) := by
  induction es with
  | nil => rfl
  | cons e es ih =>
    simp only [List.map_cons,parity]
    rw [xor_interchange, entry_echo, ih]

theorem merged_measurement (m n v : Bool) :
    bx (m && v) (n && v) = (bx m n && v) := by
  cases m <;> cases n <;> cases v <;> decide

theorem split_repayment (p m n a b : Bool) :
    bx (bx (bx p (m && (a && b))) (n && (a && b)))
      (bx m n && a && b) = p := by
  cases p <;> cases m <;> cases n <;> cases a <;> cases b <;> decide

theorem cached_repayment (p m a b : Bool) :
    bx (bx p (m && (a && b))) (m && a && b) = p := by
  cases p <;> cases m <;> cases a <;> cases b <;> decide

theorem mobius_bit (x a b : Bool) :
    (if x then b else a) = bx a (x && bx a b) := by
  cases x <;> cases a <;> cases b <;> decide

theorem mobius_involution (a b : Bool) :
    bx (bx b a) a = b := restore_dirty b a

def pop (m : Nat) : Nat :=
  ((List.range 8).filter (fun i => m.testBit i)).length

def cachePlain : List Nat :=
  [3,5,6,7,9,10,11,12,13,14,15,63,95,111,127,191,223,239,
   241,242,243,244,245,246,247,248,249,250,251,252,253,254,255]
def cacheLedger : List Nat :=
  [3,5,6,7,9,10,11,12,13,14,15,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,
   96,127,160,191,192,224,255]
def basisLedger : List Nat :=
  [3,5,6,7,9,10,11,12,13,14,15,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,
   96,160,192,224]

def maskPrefix (m i : Nat) : Nat := m % (2^(i+1))
def transient (cs : List Nat) (m : Nat) : Nat :=
  ((List.range 8).filter (fun i =>
    m.testBit i && (pop (maskPrefix m i) >= 2) &&
      !(cs.contains (maskPrefix m i)))).length

/-- This checks the exact canonical DFS paths of both physical variants. -/
theorem plain_path_budget :
    (List.range 256).all (fun m => transient cachePlain m <= 3) = true := by decide

theorem ledger_path_budget :
    (List.range 256).all (fun m => transient cacheLedger m <= 3) = true := by decide

theorem cache_counts :
    cachePlain.length = 33 ∧ cacheLedger.length = 33 ∧ basisLedger.length = 30 ∧
      (List.range 256).all (fun m => cachePlain.count m <= 1 && cacheLedger.count m <= 1) = true := by decide

theorem half_basis_complete :
    (List.range 256).all (fun m =>
      if pop m >= 2 && (m/32 == 0 || m%32 == 0) then
        basisLedger.contains m && cacheLedger.contains m
      else true) = true := by decide

def factorAvailable (m : Nat) : Bool := pop m == 1 || basisLedger.contains m

theorem mixed_repayment_available :
    (List.range 256).all (fun m =>
      if m%32 != 0 && m/32 != 0 then
        factorAvailable (m%32) && factorAvailable ((m/32)*32)
      else true) = true := by decide

def evaluate (m x : Nat) : Bool := (Nat.land m x) == m

/-- All 256 high masks and 256 high input words; the two factors cover disjoint halves. -/
theorem split5_3 :
    (List.range 256).all (fun m =>
      (List.range 256).all (fun x =>
        evaluate m x == (evaluate (m%32) (x%32) && evaluate (m/32) (x/32)))) = true := by decide

def lowNeededBefore (m : Nat) : Bool :=
  (List.range 16).any (fun z => z != 7 && z != 15 && (Nat.land z m == m))

theorem low_product_counts :
    ((List.range 16).filter (fun m => pop m >= 2)).length = 11 ∧
    ((List.range 16).filter (fun m => pop m >= 2 && lowNeededBefore m)).length = 9 := by decide

theorem high_product_count :
    ((List.range 256).filter (fun m => pop m >= 2)).length = 247 := by decide

theorem paid_receipt :
    (2*247-33+9+11)*35 = (16835 : Nat) ∧
      (2*12*15-24)*35 = (11760 : Nat) ∧
      16835+11760 = (28595 : Nat) ∧
      30730-28595 = (2135 : Nat) ∧
      31920-28595 = (3325 : Nat) := by decide

theorem width_receipt :
    840+24+33+3 = (900 : Nat) ∧ 12*16-24 <= (840-24 : Nat) := by decide

#print axioms restore_dirty
#print axioms echo_scalar
#print axioms echo_three
#print axioms clean_omission
#print axioms xor_interchange
#print axioms parity_pair
#print axioms entry_echo
#print axioms vector_echo
#print axioms merged_measurement
#print axioms split_repayment
#print axioms cached_repayment
#print axioms mobius_bit
#print axioms mobius_involution
#print axioms plain_path_budget
#print axioms ledger_path_budget
#print axioms cache_counts
#print axioms half_basis_complete
#print axioms mixed_repayment_available
#print axioms split5_3
#print axioms low_product_counts
#print axioms high_product_count
#print axioms paid_receipt
#print axioms width_receipt
end DirtyEcho
