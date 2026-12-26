import Mathlib.Data.List.Nodup

/-! A finite certificate for the 108 scalar traces in Part VIII. These are
explicit natural number contractions reduced modulo 10007, not a claim that
Lean has verified the passage from graph gluings to transfer matrices. -/
namespace NCV.RingsVIII

abbrev Row := Nat × Nat × Nat
abbrev Mat := Row × Row × Row

def spin (i j : Nat) := if i = j then (if i = 0 then 2 else if i = 1 then 3 else 1) else 1

def path (i j : Nat) := spin i 0 * spin 0 j + spin i 1 * spin 1 j + spin i 2 * spin 2 j

def term (c i j k : Nat) := path c i * path c j ^ 2 * path c k ^ 3

def star (i j k : Nat) := term 0 i j k + term 1 i j k + term 2 i j k

def even (i j k : Nat) := star i j k * star j k i * star k i j

def entry (flip : Bool) (i j k : Nat) :=
  even i j k * (if flip then even j i k else even i j k)

def pinned (flip : Bool) (i j : Nat) :=
  (entry flip i j 0 + entry flip i j 1 + entry flip i j 2) % 10007

def block (flip : Bool) : Mat :=
  let row (i : Nat) := (pinned flip i 0, pinned flip i 1, pinned flip i 2)
  (row 0, row 1, row 2)

def X : Mat := ((783,7805,9313),(3991,9908,7670),(3120,3856,120))
def Y : Mat := ((783,1504,6826),(1504,9908,1369),(6826,1369,120))

theorem two_blocks : block false = X ∧ block true = Y := by decide +kernel

def mulRow (x : Row) (m : Mat) : Row :=
  let dot (a b c : Nat) := (x.1*a + x.2.1*b + x.2.2*c) % 10007
  (dot m.1.1 m.2.1.1 m.2.2.1, dot m.1.2.1 m.2.1.2.1 m.2.2.2.1,
   dot m.1.2.2 m.2.1.2.2 m.2.2.2.2)

def mul (a b : Mat) : Mat := (mulRow a.1 b, mulRow a.2.1 b, mulRow a.2.2 b)

def readWord : Nat → Nat → Mat
  | 0, _ => ((1,0,0),(0,1,0),(0,0,1))
  | k+1, z => mul (readWord k (z/2)) (if z % 2 == 1 then Y else X)

def residue (z : Nat) :=
  let m := readWord 10 z
  (m.1.1 + m.2.1.2.1 + m.2.2.2.2) % 10007

def words : List Nat :=
  [0, 1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21,
   23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45,
   47, 49, 51, 53, 55, 57, 59, 61, 63, 69, 71, 73,
   75, 77, 79, 83, 85, 87, 89, 91, 93, 95, 99, 101,
   103, 105, 107, 109, 111, 115, 117, 119, 121, 123, 125, 127,
   147, 149, 151, 155, 157, 159, 165, 167, 171, 173, 175, 179,
   181, 183, 187, 189, 191, 205, 207, 213, 215, 219, 221, 223,
   231, 235, 237, 239, 245, 247, 251, 253, 255, 341, 343, 347,
   351, 363, 367, 375, 379, 383, 439, 447, 479, 495, 511, 1023]

def residues : List Nat :=
  [1860, 3661, 339, 4318, 6810, 160, 870, 6473, 4230, 4656, 1151, 8615,
   2940, 1841, 9761, 9233, 5080, 5474, 366, 6039, 7270, 1102, 3893, 6163,
   7442, 7052, 62, 1058, 139, 9709, 3883, 2423, 3079, 9026, 4771, 8776,
   6442, 9325, 6299, 2055, 531, 9413, 7019, 1548, 6172, 8639, 2863, 2144,
   4466, 8970, 2345, 9602, 5945, 99, 1730, 4826, 8168, 8778, 2656, 950,
   3391, 1615, 313, 7842, 7778, 9279, 4113, 1526, 9272, 3073, 2083, 1085,
   4713, 9744, 3364, 7224, 3258, 1546, 6873, 1262, 5857, 4960, 8565, 4662,
   2698, 2159, 4335, 8387, 1554, 5502, 3829, 8115, 4004, 725, 7718, 9896,
   4160, 7006, 9345, 7221, 5889, 2926, 3585, 1924, 6755, 2499, 1360, 4260]

set_option maxRecDepth 5000 in
set_option maxHeartbeats 3000000 in
theorem trace_table : words.map residue = residues := by decide +kernel

theorem traces_distinct : words.length = 108 ∧ (words.map residue).Nodup := by
  rw [trace_table]
  decide +kernel

end NCV.RingsVIII
