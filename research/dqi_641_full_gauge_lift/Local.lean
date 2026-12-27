import Std

set_option maxRecDepth 100000
set_option maxHeartbeats 0

namespace GaugeLift

-- The exact extracted CRT factorization; coefficients are bits of a Nat.
def pmul (a b : Nat) : Nat :=
  (List.range (b.log2 + 1)).foldl
    (fun z i => if b.testBit i then z ^^^ (a <<< i) else z) 0

def prem (a b : Nat) : Nat :=
  (List.range (a.log2 + 1)).foldl
    (fun r _ => if r == 0 || r.log2 < b.log2 then r
                else r ^^^ (b <<< (r.log2 - b.log2))) a

def pgcd (a b : Nat) : Nat :=
  ((List.range 26).foldl
    (fun (x,y) _ => if y == 0 then (x,y) else (y,prem x y)) (a,b)).1

def frob (f n : Nat) : Nat :=
  (List.range n).foldl (fun a _ => prem (pmul a a) f) 2

def factors : List Nat :=
  [0x1053c9f,0x11546eb,0x1190097,0x11f1ddf,0x1434891,
   0x151e14f,0x15e82c7,0x1915c3b,0x19a1ed1,0x1ab24b5,
   0x1ac5edf,0x1ad3f0d,0x1c98679,0x1e7f115,0x1ee4597]

def minimal : Nat :=
  0x105a9ed1cf7b548fc8b87b1a848c2e5800944699541e3f92dd1c2c55ba74a6f5fb19de1bce9281642076baffb0b

theorem productCertificate : factors.foldl pmul 1 = minimal := by decide

theorem degreeCertificate : minimal.log2 = 360 := by decide

def rabin (f : Nat) : Bool :=
  f.log2 == 24 && frob f 24 == 2 &&
    pgcd f (frob f 12 ^^^ 2) == 1 &&
    pgcd f (frob f 8 ^^^ 2) == 1

-- Checks the concrete hypotheses of the degree-24 Rabin irreducibility
-- criterion. This does not formalize the criterion's general theorem.
theorem rabinCertificate : factors.all rabin = true := by decide

theorem distinctCertificate : factors.Nodup := by decide

-- A chart exchange with a live gauge coordinate, unlike the projection
-- alone, restores both the quotient row and the actual original value.
theorem pivotFanout (g z u r a : Bool) :
    Bool.xor (Bool.xor z a)
      (Bool.xor (Bool.xor (Bool.xor g a) u) (Bool.xor r u)) =
    Bool.xor z (Bool.xor g r) := by
  cases g <;> cases z <;> cases u <;> cases r <;> cases a <;> decide

theorem pivotExchange (g z r : Bool) :
    Bool.xor g (Bool.xor z (Bool.xor g r)) = Bool.xor z r := by
  cases g <;> cases z <;> cases r <;> decide

theorem dirtyLedgerFanout (g z a b h : Bool) :
    Bool.xor (Bool.xor z g) (Bool.xor g (h && a && b)) =
    Bool.xor z (h && a && b) := by
  cases g <;> cases z <;> cases a <;> cases b <;> cases h <;> decide

theorem guardInactive (g z a : Bool) :
    Bool.xor (Bool.xor g (false && a)) z = Bool.xor g z := by
  cases g <;> cases z <;> cases a <;> decide

theorem phaseInvariant (q m g : Bool) :
    (Bool.xor q (false && g) && m) = (q && m) := by
  cases q <;> cases m <;> cases g <;> decide

#print axioms productCertificate
#print axioms degreeCertificate
#print axioms rabinCertificate
#print axioms distinctCertificate
#print axioms pivotFanout
#print axioms pivotExchange
#print axioms dirtyLedgerFanout
#print axioms guardInactive
#print axioms phaseInvariant

end GaugeLift
