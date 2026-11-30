import Std
set_option warningAsError true
set_option maxHeartbeats 0
set_option maxRecDepth 20000

namespace TensorCertificate

-- Source: PR387 fused_residual/rank99.txt and primitives.py;
-- rank99.txt SHA-256 9b655d50dbc3870fe1b113459c1d95b67b4eb78f098804edd903a92d23280385.
-- The kernels are those of the actual distinct detector (clean KMB SHA-256
-- 3c5498c1723c1dff8be63c6277b51cc4996982bbbe0f45402bc575500bedddcd).
-- The checks below concern tensor basis pairs and quotient counts, not all KMB operations.

def extTerms : List (Nat × Nat) := [
  (1538133, 6926691),
  (16135390, 7110293),
  (14765195, 380918),
  (896151, 5644631),
  (2197660, 3867437),
  (2892811, 7152250),
  (1758402, 5733816),
  (14138434, 6876556),
  (13461632, 4165684),
  (6102703, 4216046),
  (11845318, 12833906),
  (15310953, 8618140),
  (10996399, 2947266),
  (4753878, 15792236),
  (15680377, 14418094),
  (16438272, 3353630),
  (16529168, 6258738),
  (451344, 7121964),
  (1302603, 9137485),
  (5590774, 4223495),
  (4632253, 13311818),
  (11451417, 12497940),
  (5393466, 11593755),
  (16576547, 941071),
  (12409938, 15768092),
  (459468, 12927813),
  (12213918, 3529049),
  (14134651, 2360335),
  (617686, 16039553),
  (14598573, 13679246),
  (290209, 3308716),
  (8601294, 815032),
  (8868719, 4068116),
  (13877466, 16306489),
  (9064984, 15640986),
  (5870274, 1472675),
  (12404309, 5067683),
  (12781158, 10650232),
  (8273971, 15716827),
  (10477217, 12548585),
  (13000834, 12870938),
  (5881379, 8068339),
  (2267380, 6743906),
  (354020, 9751848),
  (2620944, 15870538),
  (9568981, 16182969),
  (16239508, 4805662),
  (6670657, 12565159),
  (10901303, 1071493),
  (1582730, 6369057),
  (12480957, 7435940),
  (3429858, 2652991),
  (15723806, 13552643),
  (14399740, 15120188),
  (12627293, 3324450),
  (15693068, 4123713),
  (3135569, 808547),
  (7356049, 6103589),
  (1957462, 13330182),
  (7200967, 9848099),
  (11572172, 16091975),
  (15903578, 10097472),
  (4339862, 7313415),
  (6406679, 6085638),
  (12914886, 11748962),
  (10801873, 15702628),
  (4784263, 4656186),
  (8121312, 68074),
  (3337063, 4589008),
  (2671248, 11685768),
  (12516134, 11116468),
  (9845174, 1822780),
  (3955713, 6784055),
  (4310384, 13336593),
  (8231281, 11273254),
  (6607981, 9230993),
  (15908924, 12116877),
  (9835601, 3422492),
  (5802092, 7562140),
  (11732300, 9977146),
  (15437088, 15425190),
  (164933, 3465033),
  (7989154, 11967879),
  (8086503, 8536782),
  (2005433, 13617415),
  (1609876, 10533899),
  (395565, 7304460),
  (1842684, 1450380),
  (6387510, 15546306),
  (8219338, 16455246),
  (15123480, 651140),
  (10309210, 4598940),
  (8096322, 5227288),
  (1016700, 9893825),
  (2367340, 7505540),
  (2858000, 14971205),
  (15288164, 3451416),
  (12144950, 11252317),
  (5248594, 10426437)
]
def baseTerms : List (Nat × Nat) := [
  (272, 1447),
  (820, 439),
  (318, 415),
  (608, 2315),
  (233, 2313),
  (510, 762),
  (714, 1430),
  (592, 3494),
  (2282, 301),
  (48, 1875),
  (729, 1070),
  (393, 1755),
  (701, 1900),
  (218, 2936),
  (2016, 2420),
  (1877, 2355),
  (1906, 2314),
  (81, 3794),
  (1776, 1958),
  (1697, 3283),
  (321, 2933),
  (2162, 2384),
  (723, 3125),
  (119, 845),
  (515, 2791),
  (2617, 3352),
  (156, 1263),
  (2286, 3548),
  (3165, 460),
  (3726, 3284),
  (3982, 3570),
  (1636, 225),
  (1947, 1272),
  (3855, 1022),
  (999, 1457),
  (3423, 3672),
  (4027, 3519),
  (3879, 99),
  (3943, 3),
  (3439, 1197),
  (484, 3785),
  (2300, 1275)
]

def elim (v p mask : Nat) : Nat :=
  if Nat.testBit v p then Nat.xor v mask else v

-- Unpacked quotient coordinates: eliminated pivots are zero.
-- Packing the surviving coordinates is a linear isomorphism.
def qExt (v : Nat) : Nat :=
  elim (elim v 22 4656186) 16 68074

def qBase (v : Nat) : Nat :=
  elim (elim (elim v 11 2313) 10 1272) 1 3

def gf12Aux : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | n+1, a, b =>
    let next := if Nat.testBit a 11 then Nat.xor (2*a) 4179 else 2*a
    Nat.xor (if Nat.testBit b 0 then a else 0) (gf12Aux n next (b/2))

def gf12 (a b : Nat) : Nat := gf12Aux 12 a b

def gf24 (a b : Nat) : Nat :=
  let u := a % 4096
  let v := a / 4096
  let x := b % 4096
  let y := b / 4096
  let p := gf12 u x
  let q := gf12 v y
  let t := gf12 (Nat.xor u v) (Nat.xor x y)
  Nat.xor p (gf12 3169 q) + 4096 * Nat.xor t p

def evalTensor (q : Nat → Nat) (terms : List (Nat × Nat)) (i j : Nat) : Nat :=
  terms.foldl (fun acc term =>
    if Nat.testBit term.1 i && Nat.testBit term.1 j
      then Nat.xor acc (q term.2) else acc) 0

def extRow (i : Nat) : Bool :=
  (List.range 24).all fun j => evalTensor qExt extTerms i j == qExt (gf24 (2^i) (2^j))
def baseRow (i : Nat) : Bool :=
  (List.range 12).all fun j => evalTensor qBase baseTerms i j == qBase (gf12 (2^i) (2^j))

theorem kernel_zeros :
    qExt 68074 = 0 ∧ qExt 4656186 = 0 ∧
    qBase 3 = 0 ∧ qBase 1272 = 0 ∧ qBase 2313 = 0 := by decide

theorem retained_counts :
    (extTerms.filter (fun t => qExt t.2 != 0)).length = 96 ∧
    (baseTerms.filter (fun t => qBase t.2 != 0)).length = 36 := by decide

#print axioms kernel_zeros
#print axioms retained_counts

theorem ext_row_0 : extRow 0 = true := by decide
#print axioms ext_row_0

theorem ext_row_1 : extRow 1 = true := by decide
#print axioms ext_row_1

theorem ext_row_2 : extRow 2 = true := by decide
#print axioms ext_row_2

theorem ext_row_3 : extRow 3 = true := by decide
#print axioms ext_row_3

theorem ext_row_4 : extRow 4 = true := by decide
#print axioms ext_row_4

theorem ext_row_5 : extRow 5 = true := by decide
#print axioms ext_row_5

theorem ext_row_6 : extRow 6 = true := by decide
#print axioms ext_row_6

theorem ext_row_7 : extRow 7 = true := by decide
#print axioms ext_row_7

theorem ext_row_8 : extRow 8 = true := by decide
#print axioms ext_row_8

theorem ext_row_9 : extRow 9 = true := by decide
#print axioms ext_row_9

theorem ext_row_10 : extRow 10 = true := by decide
#print axioms ext_row_10

theorem ext_row_11 : extRow 11 = true := by decide
#print axioms ext_row_11

theorem ext_row_12 : extRow 12 = true := by decide
#print axioms ext_row_12

theorem ext_row_13 : extRow 13 = true := by decide
#print axioms ext_row_13

theorem ext_row_14 : extRow 14 = true := by decide
#print axioms ext_row_14

theorem ext_row_15 : extRow 15 = true := by decide
#print axioms ext_row_15

theorem ext_row_16 : extRow 16 = true := by decide
#print axioms ext_row_16

theorem ext_row_17 : extRow 17 = true := by decide
#print axioms ext_row_17

theorem ext_row_18 : extRow 18 = true := by decide
#print axioms ext_row_18

theorem ext_row_19 : extRow 19 = true := by decide
#print axioms ext_row_19

theorem ext_row_20 : extRow 20 = true := by decide
#print axioms ext_row_20

theorem ext_row_21 : extRow 21 = true := by decide
#print axioms ext_row_21

theorem ext_row_22 : extRow 22 = true := by decide
#print axioms ext_row_22

theorem ext_row_23 : extRow 23 = true := by decide
#print axioms ext_row_23

theorem base_row_0 : baseRow 0 = true := by decide
#print axioms base_row_0

theorem base_row_1 : baseRow 1 = true := by decide
#print axioms base_row_1

theorem base_row_2 : baseRow 2 = true := by decide
#print axioms base_row_2

theorem base_row_3 : baseRow 3 = true := by decide
#print axioms base_row_3

theorem base_row_4 : baseRow 4 = true := by decide
#print axioms base_row_4

theorem base_row_5 : baseRow 5 = true := by decide
#print axioms base_row_5

theorem base_row_6 : baseRow 6 = true := by decide
#print axioms base_row_6

theorem base_row_7 : baseRow 7 = true := by decide
#print axioms base_row_7

theorem base_row_8 : baseRow 8 = true := by decide
#print axioms base_row_8

theorem base_row_9 : baseRow 9 = true := by decide
#print axioms base_row_9

theorem base_row_10 : baseRow 10 = true := by decide
#print axioms base_row_10

theorem base_row_11 : baseRow 11 = true := by decide
#print axioms base_row_11
end TensorCertificate
