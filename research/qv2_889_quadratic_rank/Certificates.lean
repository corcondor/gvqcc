import Lean

/- Exact abstract coefficient certificates for the two blocks extracted from
   SHA256 56098debbd019238f933c75b7c475a962fbcc77cd39428510a2f0f2e2ae896ef.
   The common control is bit 0. Remaining forms use bits 1..12 only.
   Output masks are coordinates in the 24-dimensional direction basis.
   This checks coefficients, not KMB parsing or the whole DQI semantics. -/
namespace QV2QuadraticRank
set_option maxRecDepth 100000
set_option maxHeartbeats 0

def old1 : List (Nat × Nat) := [(2, 1), (4, 2), (8, 4), (16, 8), (32, 16), (64, 32), (128, 64), (256, 128), (512, 256), (1024, 512), (2048, 1024), (4096, 2048), (1284, 4096), (3852, 8192), (7704, 16384), (7216, 32768), (7524, 65536), (6856, 131072), (4244, 262144), (296, 524288), (592, 1048576), (1184, 2097152), (2368, 4194304), (4738, 8388608)]
def old2 : List (Nat × Nat) := [(2, 1), (4, 2), (8, 4), (16, 8), (32, 16), (64, 32), (128, 64), (256, 128), (512, 256), (1024, 512), (2048, 1024), (4096, 2048), (7910, 4096), (808, 8192), (1616, 16384), (3232, 32768), (1958, 65536), (3918, 131072), (122, 262144), (246, 524288), (494, 1048576), (988, 2097152), (1976, 4194304), (3954, 8388608)]
def new1 : List (Nat × Nat) := [(4096, 6641), (1024, 9137), (2048, 25811), (6272, 53335), (7424, 106670), (5632, 233739), (7044, 339970), (1416, 679940), (2832, 1359880), (1184, 2719760), (2368, 5439520), (4738, 8388609)]
def new2 : List (Nat × Nat) := [(4096, 6144), (128, 8275), (256, 16550), (512, 41247), (1024, 82494), (2048, 173103), (3600, 356365), (1696, 1019927), (3392, 1724451), (1124, 3870722), (1976, 7741444), (3954, 10424321)]

def column (ts : List (Nat × Nat)) (i : Nat) : Nat :=
  ts.foldl (fun a t => if t.1.testBit i then Nat.xor a t.2 else a) 0

def cols (ts : List (Nat × Nat)) : List Nat :=
  (List.range 13).map (column ts)

theorem block1_coefficients : cols old1 = cols new1 := by decide
theorem block2_coefficients : cols old2 = cols new2 := by decide
theorem block1_count : old1.length = 24 ∧ new1.length = 12 := by decide
theorem block2_count : old2.length = 24 ∧ new2.length = 12 := by decide

theorem common_control (c a b : Bool) :
  (c && (a ^^ b)) = ((c && a) ^^ (c && b)) := by
  cases c <;> cases a <;> cases b <;> decide

#print axioms block1_coefficients
#print axioms block2_coefficients
#print axioms block1_count
#print axioms block2_count
#print axioms common_control
end QV2QuadraticRank
