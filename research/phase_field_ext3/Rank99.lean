import Std
namespace PhaseFieldExt3
set_option maxRecDepth 100000
set_option maxHeartbeats 0

def mulLoop : Nat → Nat → Nat → Nat → Nat
  | 0, _, _, c => c
  | n+1, a, b, c =>
    mulLoop n (if Nat.testBit a 11 then Nat.xor (a*2) 4179 else a*2)
      (b/2) (if Nat.testBit b 0 then Nat.xor c a else c)
def mul12 (a b : Nat) : Nat := mulLoop 12 a b 0
def mul24 (a b : Nat) : Nat :=
  let u := a % 4096
  let v := a / 4096
  let x := b % 4096
  let y := b / 4096
  let p := mul12 u x
  let q := mul12 v y
  let t := mul12 (Nat.xor u v) (Nat.xor x y)
  Nat.xor p (mul12 3169 q) + 4096 * Nat.xor t p
def rank99 : List (Nat × Nat) := [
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
def tensorEval (i j : Nat) : Nat :=
  rank99.foldl (fun z t => if Nat.testBit t.1 i && Nat.testBit t.1 j
    then Nat.xor z t.2 else z) 0

theorem term_count : rank99.length = 99 := by decide
theorem row0 : ((List.range 24).all (fun j => tensorEval 0 j == mul24 (2^0) (2^j))) = true := by decide
theorem row1 : ((List.range 24).all (fun j => tensorEval 1 j == mul24 (2^1) (2^j))) = true := by decide
theorem row2 : ((List.range 24).all (fun j => tensorEval 2 j == mul24 (2^2) (2^j))) = true := by decide
theorem row3 : ((List.range 24).all (fun j => tensorEval 3 j == mul24 (2^3) (2^j))) = true := by decide
theorem row4 : ((List.range 24).all (fun j => tensorEval 4 j == mul24 (2^4) (2^j))) = true := by decide
theorem row5 : ((List.range 24).all (fun j => tensorEval 5 j == mul24 (2^5) (2^j))) = true := by decide
theorem row6 : ((List.range 24).all (fun j => tensorEval 6 j == mul24 (2^6) (2^j))) = true := by decide
theorem row7 : ((List.range 24).all (fun j => tensorEval 7 j == mul24 (2^7) (2^j))) = true := by decide
theorem row8 : ((List.range 24).all (fun j => tensorEval 8 j == mul24 (2^8) (2^j))) = true := by decide
theorem row9 : ((List.range 24).all (fun j => tensorEval 9 j == mul24 (2^9) (2^j))) = true := by decide
theorem row10 : ((List.range 24).all (fun j => tensorEval 10 j == mul24 (2^10) (2^j))) = true := by decide
theorem row11 : ((List.range 24).all (fun j => tensorEval 11 j == mul24 (2^11) (2^j))) = true := by decide
theorem row12 : ((List.range 24).all (fun j => tensorEval 12 j == mul24 (2^12) (2^j))) = true := by decide
theorem row13 : ((List.range 24).all (fun j => tensorEval 13 j == mul24 (2^13) (2^j))) = true := by decide
theorem row14 : ((List.range 24).all (fun j => tensorEval 14 j == mul24 (2^14) (2^j))) = true := by decide
theorem row15 : ((List.range 24).all (fun j => tensorEval 15 j == mul24 (2^15) (2^j))) = true := by decide
theorem row16 : ((List.range 24).all (fun j => tensorEval 16 j == mul24 (2^16) (2^j))) = true := by decide
theorem row17 : ((List.range 24).all (fun j => tensorEval 17 j == mul24 (2^17) (2^j))) = true := by decide
theorem row18 : ((List.range 24).all (fun j => tensorEval 18 j == mul24 (2^18) (2^j))) = true := by decide
theorem row19 : ((List.range 24).all (fun j => tensorEval 19 j == mul24 (2^19) (2^j))) = true := by decide
theorem row20 : ((List.range 24).all (fun j => tensorEval 20 j == mul24 (2^20) (2^j))) = true := by decide
theorem row21 : ((List.range 24).all (fun j => tensorEval 21 j == mul24 (2^21) (2^j))) = true := by decide
theorem row22 : ((List.range 24).all (fun j => tensorEval 22 j == mul24 (2^22) (2^j))) = true := by decide
theorem row23 : ((List.range 24).all (fun j => tensorEval 23 j == mul24 (2^23) (2^j))) = true := by decide
theorem hmr_return (m a b : Bool) : ((m && (a && b)) ^^ ((m && a) && b)) = false := by
  cases m <;> cases a <;> cases b <;> rfl
theorem bound_improves : (4098:Nat)^3 < 2^37 := by decide
theorem cost900 : 3*2*99 + 2*54 - 2*16 - 2 = (668:Nat) := by decide
theorem cost888 : 3*2*99 + 2*54 - 2*10 - 2 = (680:Nat) := by decide
#print axioms term_count
#print axioms row0
#print axioms row1
#print axioms row2
#print axioms row3
#print axioms row4
#print axioms row5
#print axioms row6
#print axioms row7
#print axioms row8
#print axioms row9
#print axioms row10
#print axioms row11
#print axioms row12
#print axioms row13
#print axioms row14
#print axioms row15
#print axioms row16
#print axioms row17
#print axioms row18
#print axioms row19
#print axioms row20
#print axioms row21
#print axioms row22
#print axioms row23
#print axioms hmr_return
#print axioms bound_improves
#print axioms cost900
#print axioms cost888
end PhaseFieldExt3
