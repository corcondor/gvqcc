import Std
set_option warningAsError true
namespace BorrowedANF

def bx := Bool.xor

theorem translate_restore (d p : Bool) : bx (bx d p) p = d := by
  cases d <;> cases p <;> decide

theorem dirty_phase (f c d p : Bool) :
    bx (f && c && d) (f && c && bx d p) = (f && c && p) := by
  cases f <;> cases c <;> cases d <;> cases p <;> decide

theorem xor_interleave (a b c d : Bool) :
    bx (bx a b) (bx c d) = bx (bx a c) (bx b d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

structure Entry where
  coeff : Bool
  dirt : Bool
  product : Bool

def phase (f : Bool) (xs : List Entry) (translated : Bool) : Bool :=
  match xs with
  | [] => false
  | e::es => bx (f && e.coeff && (if translated then bx e.dirt e.product else e.dirt))
      (phase f es translated)

def desired (f : Bool) (xs : List Entry) : Bool :=
  match xs with
  | [] => false
  | e::es => bx (f && e.coeff && e.product) (desired f es)

/-- The two phase evaluations cancel the entire arbitrary borrowed register,
    not just each individual term on a particular computational basis input. -/
theorem phase_pair (f : Bool) (xs : List Entry) :
    bx (phase f xs false) (phase f xs true) = desired f xs := by
  induction xs with
  | nil => rfl
  | cons e es ih =>
    change bx (bx (f && e.coeff && e.dirt) (phase f es false))
      (bx (f && e.coeff && bx e.dirt e.product) (phase f es true)) =
      bx (f && e.coeff && e.product) (desired f es)
    rw [xor_interleave, dirty_phase, ih]

theorem hmr_repay (p a b m : Bool) :
    bx (bx p ((a && b) && m)) (m && a && b) = p := by
  cases p <;> cases a <;> cases b <;> cases m <;> decide

theorem leaf_ccz (p a b v : Bool) :
    bx p ((a && b) && v) = bx p (a && (b && v)) := by
  cases p <;> cases a <;> cases b <;> cases v <;> decide

theorem classical_guard_bilinear (c a b x y : Bool) :
    (c && a && b && bx x y) = bx (c && a && b && x) (c && a && b && y) := by
  cases c <;> cases a <;> cases b <;> cases x <;> cases y <;> decide

def flag (amp : Bool) : List Bool → Bool
  | [] => amp
  | b::bs => flag (amp && b) bs

theorem flag_snoc (amp b : Bool) (bs : List Bool) :
    flag amp (bs ++ [b]) = (flag amp bs && b) := by
  induction bs generalizing amp with
  | nil => rfl
  | cons x xs ih =>
    change flag (amp && x) (xs ++ [b]) = (flag (amp && x) xs && b)
    exact ih (amp && x)

def visit (fuel first mask : Nat) : List Nat :=
  match fuel with
  | 0 => [mask]
  | n+1 => mask :: ((List.range (4-first)).flatMap
      (fun off => visit n (first+off+1) (mask+2^(first+off))))

theorem dfs_order : visit 4 0 0 =
    [0,1,3,7,15,11,5,13,9,2,6,14,10,4,12,8] := by decide

theorem dfs_coverage : (visit 4 0 0).Nodup ∧
    (List.range 16).all (fun x => (visit 4 0 0).contains x) = true := by decide

theorem dfs_count : (visit 4 0 0).length - 1 = 15 := by decide

theorem dictionary_partition :
    2*(2^4-4-1)+15*15 = (2^8-8-1 : Nat) ∧
    22+34+191 = (247 : Nat) := by decide

theorem workspace_count :
    840+56+4 = (900 : Nat) ∧ 191 ≤ (840-24 : Nat) := by decide

theorem paid_count :
    35*(33+26+2*199+2*12*15) = (28595 : Nat) ∧
    35*(56+2*191+2*12*15) = (27930 : Nat) ∧
    30730-27930 = (2800 : Nat) := by decide

theorem hybrid_count :
    35*(56+2*191+2*12*7) = (21210 : Nat) ∧
    35*(2*12*8) = (6720 : Nat) ∧
    21210+6720 = (27930 : Nat) ∧
    35*(56+2*12*7) = (7840 : Nat) := by decide

#print axioms translate_restore
#print axioms dirty_phase
#print axioms xor_interleave
#print axioms phase_pair
#print axioms hmr_repay
#print axioms leaf_ccz
#print axioms classical_guard_bilinear
#print axioms flag_snoc
#print axioms dfs_order
#print axioms dfs_coverage
#print axioms dfs_count
#print axioms dictionary_partition
#print axioms workspace_count
#print axioms paid_count
#print axioms hybrid_count
end BorrowedANF
