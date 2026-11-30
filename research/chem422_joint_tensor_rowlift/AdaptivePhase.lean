import Std
set_option warningAsError true
set_option maxHeartbeats 0
set_option maxRecDepth 20000
namespace AdaptivePhase

abbrev Term := Bool × Bool × Bool

def phase : List Term → Bool
  | [] => false
  | (c,f,_) :: xs => (c && f) ^^ phase xs

def relation : List Term → Bool
  | [] => false
  | (c,_,l) :: xs => (c && l) ^^ relation xs

def lifted (p : Bool) : List Term → Bool
  | [] => false
  | (c,f,l) :: xs => (c && (f ^^ (l && p))) ^^ lifted p xs

/-- Row/column elimination under the observed classical linear relation. -/
theorem contract (p : Bool) (xs : List Term) :
    (phase xs ^^ (relation xs && p)) = lifted p xs := by
  induction xs with
  | nil => cases p <;> rfl
  | cons t xs ih =>
    rcases t with ⟨c,f,l⟩
    simp only [phase, relation, lifted]
    rw [← ih]
    generalize phase xs = a
    generalize relation xs = b
    cases p <;> cases c <;> cases f <;> cases l <;> cases a <;> cases b <;> decide

theorem eliminate_pivot (p cp : Bool) (xs : List Term)
    (h : cp = relation xs) :
    (phase xs ^^ (cp && p)) = lifted p xs := by
  rw [h]
  exact contract p xs

theorem affine_remainder (c u v : Bool) :
    (c && (u ^^ v)) = ((c && u) ^^ (c && v)) := by
  cases c <;> cases u <;> cases v <;> decide

theorem measured_repay (a b m p : Bool) :
    ((p ^^ (m && (a && b))) ^^ (m && a && b)) = p := by
  cases a <;> cases b <;> cases m <;> cases p <;> decide

theorem disabled_slot (m p : Bool) : p ^^ (m && false) = p := by
  cases m <;> cases p <;> decide

theorem copied_control (x : Bool) : ((false ^^ x) ^^ x) = false := by
  cases x <;> decide

def evalMon (is : List Nat) (x : Nat → Bool) : Bool :=
  is.all x

theorem permuted_monomial (p : Nat → Nat) (is : List Nat) (x : Nat → Bool) :
    evalMon (is.map p) x = evalMon is (fun i => x (p i)) := by
  induction is with
  | nil => rfl
  | cons i is ih =>
    change (x (p i) && evalMon (is.map p) x) = (x (p i) && evalMon is (fun j => x (p j)))
    rw [ih]

/-- Two joint cache columns, not two independent cache directions.
    The high-high correction must be retained. -/
theorem joint_columns (f0 f1 h0 h1 : Bool) (h : f0 && f1 = false) :
    (((f0 ^^ h1) && (f1 ^^ h0)) ^^ (h0 && h1)) =
      ((f0 && h0) ^^ (f1 && h1)) := by
  cases f0 <;> cases f1 <;> cases h0 <;> cases h1 <;> simp_all

abbrev Entry := Nat × Nat × Nat × Nat
def aff (a x : Nat) : Bool :=
  (List.range 3).foldl (fun c i =>
    c ^^ (Nat.testBit a (i+1) && Nat.testBit x i)) (Nat.testBit a 0)
def mon (m x : Nat) : Bool :=
  (List.range 3).all (fun i => !Nat.testBit m i || Nat.testBit x i)
def idx (m : Nat) : Nat :=
  if m = 3 then 0 else if m = 5 then 1 else if m = 6 then 2 else 3

def evalEntries (es : List Entry) (x : Nat) : Nat → Bool :=
  es.foldl (fun s e =>
    let a := if e.1 = 7 then s e.2.1 else aff e.2.1 x
    let b := aff e.2.2.1 x
    fun i => if i = e.1 then a && b else s i) (fun _ => false)

def checkTemplate (rel pivot : Nat) (es : List Entry) : Bool :=
  ((es.map (fun e => e.1)) == ([3,5,6,7].filter (fun m => m != pivot))) &&
  ((List.range 8).all (fun x =>
    es.all (fun e =>
      let m := e.1
      ((evalEntries es x m) ^^ aff e.2.2.2 x) ==
        (mon m x ^^ (Nat.testBit rel (idx m) && mon pivot x)))))

def permMask (p : List Nat) (m : Nat) : Nat :=
  (List.range 6).foldl
    (fun z i => if Nat.testBit m i then Nat.xor z (2^(p[i]?.getD 0)) else z) 0

def checkPart (p : List Nat) : Bool :=
  (p.length == 6) && ((List.range 6).all (fun j => p.contains j)) &&
  ((List.range 64).all (fun m =>
    (List.range 6).all (fun i =>
      Nat.testBit (permMask p m) (p[i]?.getD 0) == Nat.testBit m i)))

theorem static_budget :
    3990 + 280 + 26460 = (30730 : Nat) ∧
    35 * 8 = (280 : Nat) ∧ 3827 > (3799 : Nat) ∧
    3799 > (3260 : Nat) := by decide

theorem template_0 : checkTemplate 0 0 [(3,2,4,0),(5,2,8,0),(6,4,8,0),(7,6,2,0)] = true := by decide
theorem template_1 : checkTemplate 1 3 [(5,2,8,0),(6,4,8,0),(7,5,4,0)] = true := by decide
theorem template_2 : checkTemplate 2 5 [(3,2,4,0),(6,4,8,0),(7,3,8,0)] = true := by decide
theorem template_3 : checkTemplate 3 3 [(5,2,13,2),(6,4,8,0),(7,5,4,0)] = true := by decide
theorem template_4 : checkTemplate 4 6 [(3,2,4,0),(5,2,8,0),(7,3,8,0)] = true := by decide
theorem template_5 : checkTemplate 5 3 [(5,2,8,0),(6,4,10,0),(7,5,4,0)] = true := by decide
theorem template_6 : checkTemplate 6 5 [(3,2,4,0),(6,6,8,0),(7,3,8,0)] = true := by decide
theorem template_7 : checkTemplate 7 3 [(5,2,13,2),(6,4,10,0),(7,5,4,0)] = true := by decide
theorem template_8 : checkTemplate 8 7 [(3,2,4,0),(5,2,8,0),(6,4,8,0)] = true := by decide
theorem template_9 : checkTemplate 9 3 [(5,2,9,2),(6,4,8,0),(7,5,4,0)] = true := by decide
theorem template_10 : checkTemplate 10 5 [(3,2,5,2),(6,4,8,0),(7,3,8,0)] = true := by decide
theorem template_11 : checkTemplate 11 3 [(5,2,12,0),(6,4,8,0),(7,5,4,0)] = true := by decide
theorem template_12 : checkTemplate 12 6 [(3,3,4,4),(5,2,8,0),(7,3,8,0)] = true := by decide
theorem template_13 : checkTemplate 13 3 [(5,2,9,2),(6,4,10,0),(7,5,4,0)] = true := by decide
theorem template_14 : checkTemplate 14 5 [(3,2,5,2),(6,6,8,0),(7,3,8,0)] = true := by decide
theorem template_15 : checkTemplate 15 3 [(5,2,12,0),(6,4,10,0),(7,5,4,0)] = true := by decide
theorem partition_0 : checkPart [0,1,2,3,4,5] = true := by decide
theorem partition_1 : checkPart [0,1,3,2,4,5] = true := by decide
theorem partition_2 : checkPart [0,1,4,2,3,5] = true := by decide
theorem partition_3 : checkPart [0,1,5,2,3,4] = true := by decide
theorem partition_4 : checkPart [0,2,3,1,4,5] = true := by decide
theorem partition_5 : checkPart [0,2,4,1,3,5] = true := by decide
theorem partition_6 : checkPart [0,2,5,1,3,4] = true := by decide
theorem partition_7 : checkPart [0,3,4,1,2,5] = true := by decide
theorem partition_8 : checkPart [0,3,5,1,2,4] = true := by decide
theorem partition_9 : checkPart [0,4,5,1,2,3] = true := by decide

#print axioms contract
#print axioms eliminate_pivot
#print axioms affine_remainder
#print axioms measured_repay
#print axioms disabled_slot
#print axioms copied_control
#print axioms permuted_monomial
#print axioms joint_columns
#print axioms static_budget
#print axioms template_0
#print axioms template_1
#print axioms template_2
#print axioms template_3
#print axioms template_4
#print axioms template_5
#print axioms template_6
#print axioms template_7
#print axioms template_8
#print axioms template_9
#print axioms template_10
#print axioms template_11
#print axioms template_12
#print axioms template_13
#print axioms template_14
#print axioms template_15
#print axioms partition_0
#print axioms partition_1
#print axioms partition_2
#print axioms partition_3
#print axioms partition_4
#print axioms partition_5
#print axioms partition_6
#print axioms partition_7
#print axioms partition_8
#print axioms partition_9
end AdaptivePhase
