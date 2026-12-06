import Std
namespace GVQCC.ForneyFourAND
def invTable (a b c : Bool) : Bool × Bool × Bool :=
  match a,b,c with
  | false,false,false => (false,false,false)
  | true,false,false => (true,false,false)
  | false,true,false => (false,true,true)
  | true,true,false => (false,false,true)
  | false,false,true => (true,true,false)
  | true,false,true => (true,true,true)
  | false,true,true => (false,true,false)
  | true,true,true => (true,false,true)

def fourAND (a b c r : Bool) : Bool × Bool × Bool :=
  let p0 := b && a
  let p1 := Bool.xor (Bool.xor (Bool.xor a b) c) p0 && r
  let p2 := Bool.xor a p1 && Bool.xor (Bool.xor a b) r
  let p3 := Bool.xor b p1 && Bool.xor a r
  (Bool.xor (Bool.xor a p0) p2,
   Bool.xor (Bool.xor (Bool.xor a p1) p2) p3,
   Bool.xor (Bool.xor (Bool.xor a p0) p1) p2)

theorem gated_inverse (a b c r : Bool) :
    fourAND a b c r =
      (r && (invTable a b c).1, r && (invTable a b c).2.1,
       r && (invTable a b c).2.2) := by
  cases a <;> cases b <;> cases c <;> cases r <;> decide

theorem phase_repay (x y coin : Bool) :
    Bool.xor ((x && y) && coin) (x && y && coin) = false := by
  cases x <;> cases y <;> cases coin <;> decide

theorem adjoint_xor (x y a b : Bool) :
    (x && y && Bool.xor a b) =
      Bool.xor (x && y && a) (x && y && b) := by
  cases x <;> cases y <;> cases a <;> cases b <;> decide

end GVQCC.ForneyFourAND
#print axioms GVQCC.ForneyFourAND.gated_inverse
#print axioms GVQCC.ForneyFourAND.phase_repay
#print axioms GVQCC.ForneyFourAND.adjoint_xor
