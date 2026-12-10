import Lean
set_option warningAsError true
set_option maxRecDepth 100000
set_option maxHeartbeats 10000000
theorem middleNoWrap (m s i j k : Nat)
    (hm : 0 < m) (_hs : 0 < s) (hi : i < m)
    (hj : j < m+s-1) (hk : k < s) :
    (i+j) % (m+s-1) = m-1+k ↔ i+j = m-1+k := by
  have htarget : m-1+k < m+s-1 := by omega
  constructor
  · intro h
    by_cases hsmall : i+j < m+s-1
    · rwa [Nat.mod_eq_of_lt hsmall] at h
    · have hge : m+s-1 ≤ i+j := by omega
      have hsub : i+j-(m+s-1) < m+s-1 := by omega
      rw [Nat.mod_eq_sub_mod hge, Nat.mod_eq_of_lt hsub] at h
      omega
  · intro h
    rw [h, Nat.mod_eq_of_lt htarget]
def bx (a b : Bool) : Bool := Bool.xor a b
theorem karatsubaMiddle (a b c d : Bool) :
    bx (bx (a && c) (b && d)) ((bx a b) && (bx c d)) =
    bx (a && d) (b && c) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide
theorem conditionalFanout (a b g : Bool) :
    (g && (a && b)) = ((g && a) && b) := by
  cases a <;> cases b <;> cases g <;> decide
theorem hmrLinearDebt (a b c d m : Bool) :
    bx (m && bx (a && b) (c && d))
       (bx (m && a && b) (m && c && d)) = false := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases m <;> decide
theorem xorRoundtrip (a b : Bool) : bx (bx a b) b = a := by
  cases a <;> cases b <;> decide
def xt (x : Nat) : Nat :=
  Nat.xor ((2*x)%4096) (if x.testBit 11 then 83 else 0)
def fm (a b : Nat) : Nat :=
  ((List.range 12).foldl (fun (st : Nat × Nat) i =>
    (xt st.1, if b.testBit i then Nat.xor st.2 st.1 else st.2)) (a,0)).2
def fp (a n : Nat) : Nat :=
  ((List.range 12).foldl (fun (st : Nat × Nat) i =>
    (fm st.1 st.1, if n.testBit i then fm st.2 st.1 else st.2)) (a,1)).2
def lens : List Nat := [3,5,7,9,13,15,21,35]
def rootFor (n : Nat) := fp 2 (4095/n)
def orderCheck (n : Nat) : Bool :=
  (fp (rootFor n) n == 1) &&
  ((List.range n).drop 1).all (fun k => fp (rootFor n) k != 1)
theorem divisorRoots : lens.all orderCheck = true := by decide
#print axioms middleNoWrap
#print axioms karatsubaMiddle
#print axioms conditionalFanout
#print axioms hmrLinearDebt
#print axioms xorRoundtrip
#print axioms divisorRoots
