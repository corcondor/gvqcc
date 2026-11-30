import Std
set_option warningAsError true
set_option maxRecDepth 20000
set_option maxHeartbeats 0
set_option exponentiation.threshold 3000

namespace Chem3262Geodesic

/-- A reversible basis replacement: a and b are retained controls. -/
theorem replace_involutive (a b t : Bool) :
    (t ^^ (a && b)) ^^ (a && b) = t := by
  cases a <;> cases b <;> cases t <;> decide

/-- A proposed output is correct iff its XOR difference is the product. -/
theorem replace_iff (a b t u : Bool) :
    (t ^^ (a && b) = u) ↔ ((a && b) = (t ^^ u)) := by
  cases a <;> cases b <;> cases t <;> cases u <;> decide

/-- A linear separator annihilates all four elements of a two-generator span. -/
theorem separator_span (a b p : Bool) (ha : a = false)
    (hb : b = false) (hp : p = true) :
    p ≠ false ∧ p ≠ a ∧ p ≠ b ∧ p ≠ (a ^^ b) := by
  simp [ha,hb,hp]

/-- Concrete quotient coordinates from Bank 6, [9094,9264).
    These are independently extracted certificates, not a proof of extraction. -/
def qa : Fin 3 → Bool := fun _ => false
def qb : Fin 3 → Bool := fun _ => false
def qt : Fin 3 → Bool := fun i => i.val == 2
def qp : Fin 3 → Bool := qt

theorem concrete_separator :
    qa 2 = false ∧ qb 2 = false ∧ qt 2 = true ∧ qp 2 = true ∧
    (qt 2 ^^ qp 2) = false := by decide

-- Packed Boolean values on 1219 forward and 1219 backward input rows.
-- Source bank SHA256 53828a0337963ed7848d393e2d45845056f7e8c79fa186f6ca55caac4310f807.
def a : Nat := 0x289068d068d06f2f9090ef2f972f90906f6f9090e8d06f2f176f976f976f972f909068d068906f2f90d0689068d068d068d068d06f2f972f172f972f972f909068d0e8d0ef6f90d0689068906890e8d06f6f976f10d068906f2f972f972f90906f6f972f10d0ef2f972f90906f6f976f972f972f90d0ef2f972f976f909068d06890ef6f176f976f972f976f972f972f976f1090ef2f972f95120d1a0d1a0de5f2121de5f2e5f2120dedf2121d1a0de5e2edf2edf2edf2e5f2120d1a0d120de5f21a0d120d1a0d1a0d1a0d1a0de5f2e5e2e5f2e5f2e5f2120d1a1d1a1dedf21a0d120d120d121d1a0dedf2ede21a0d120de5f2e5f2e5f2120dedf2e5e21a1de5f2e5f2120dedf2edf2e5f2e5f21a1de5f2e5f2edf2120d1a0d121dede2edf2edf2e5f2edf2e5f2e5f2ede2121de5f2e5f2
def b : Nat := 0x2702df425f02df425f425f42df0258fd20fd2702df02d8bd270258fda7425f425f02df42df02df02d8fda7425f42d8bd27425f42df425f4258fd20bda74258fd20bd20fd274258fd20bda0bda70258fd20bda0fd20fda0fda0fda742d8bda7025f02d8bda0bda7025f42df0258fd274258fd270258fd20fd20fd20fda0fda7425f025f025f025f42d8bd27025f025f0258bd27025f0258fd24e05be84be05be84be84be85be04b1fa41fa4e05be05b17a4e04b1fb4e84be84be05be85be05be05b1fb4e84be85b17a4e84be85be84be84b1fa417b4e84b1fa417a41fa4e84b1fa417b417b4e04b1fa417b41fa41fb41fb41fb4e85b17b4e04be05b17b417b4e04be85be04b1fa4e84b1fa4e04b1fa41fa41fa41fb41fb4e84be04be04be04be85b17a4e04be04be04b17a4e04be04b1fa4
def t : Nat := 0xd043511403cda7f67dd3cf658eab825400752cc1c1949454df7e1f479f2043c7c3abe4712f7ff98570b6fff37c0166aa01b54e7f6895a74cc1e878bc665b51fd57fe7f367a70d663f3eec59180d67aedf562f7ca82dd72063c61986597cf643a300db3b3019dc15b70438afbe5c371f2326c1439a1765e1047caf86693c5fd47922f1c978f2318343180e2d892a1c8522b3c80369d4deee64dc591ed0869566818610fd5db3c2321533e23f35cfe0f344f20b6b0728703cdcfc3e32033c569f4b7c33196ce239f14e9d45ae098b04f645c291a69ef6841ce0f82b1dc89d57c3410d5f2dbf35ca5f7cbd8d26a194f86394c73fc99d22a2931f00581784dce31d3e82fbd02ffa088be03261d29e7af9ed144b7f8aa4c4e85189745928195d97de5224c397fe33fcb6910ae7d3eb37778502
def u : Nat := 0x2d047d51083c957d77dd73f4cfe8a8b5606a52ccd41901684af5f199feb0133e6c3af6075af7b09ac7db4fff7f805efa805b1ca7b98b4d76dc3387a64167a58ff5efc72340e51db61faeccc9380d2f7eff7baf11a8fdf7b043eb9e84c9517643ec024b1630897b17a006a8aff631305d330bc6418ac745cc0451afebe9ac7f943122becb6ff026c1d335092f9e280b87329ec80326d6cec360dc5016d9869c86c386191d0f538020113e423f2ccfe9f6e4124966b7c032dc9efc373a0a3c5f7f1966371965ea30e34a954ca6006b461607c731a32e16c60ee4ea2f07cc7515d9451f5b3fbb35c34578b83d2b018efc7190c28f29cf27129316e00a1224cef7fd7c62a9d026f7a863a237c132dc60fde8b44edf8714d6ec59807450c85bbdd53600216377bcd3be56d30f47d3e2d73580a2

theorem packed_actual_step :
    Nat.xor t (Nat.land a b) = u := by decide

theorem actual_step_width :
    a < 2^2438 ∧ b < 2^2438 ∧ t < 2^2438 ∧ u < 2^2438 := by decide

theorem rank_distance_budget :
    132 - 129 = (3 : Nat) ∧
    131 - 129 = (2 : Nat) ∧
    3262 - 2 = (3260 : Nat) := by decide

#print axioms replace_involutive
#print axioms replace_iff
#print axioms separator_span
#print axioms concrete_separator
#print axioms packed_actual_step
#print axioms actual_step_width
#print axioms rank_distance_budget
end Chem3262Geodesic
