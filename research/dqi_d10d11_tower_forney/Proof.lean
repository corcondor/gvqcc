import Std
namespace GVQCC.D10D11TowerForney

-- The concrete GF(8) basis is (1,936,1199) embedded in GF(4096)/0x1053.
-- The eight inverse words, obtained by field exponent 6, are 0,1,6,4,3,7,2,5.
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

def qinv (a b c : Bool) : Bool × Bool × Bool :=
  (Bool.xor (Bool.xor (Bool.xor a c) (a && b))
    (Bool.xor (a && c) (b && c)),
   Bool.xor (Bool.xor (Bool.xor b c) (a && b)) (b && c),
   Bool.xor (Bool.xor b (a && c)) (b && c))

theorem quadratic_inverse (a b c : Bool) :
    qinv a b c = invTable a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem root_transfer (r a b c : Bool) :
    qinv (r && a) (r && b) (r && c) =
    (r && (qinv a b c).1, r && (qinv a b c).2.1,
     r && (qinv a b c).2.2) := by
  cases r <;> cases a <;> cases b <;> cases c <;> decide

theorem hmr_product (a b m : Bool) :
    Bool.xor ((a && b) && m) (a && b && m) = false := by
  cases a <;> cases b <;> cases m <;> decide

theorem hmr_scatter (a b m n : Bool) :
    Bool.xor ((a && b) && Bool.xor m n)
      (Bool.xor (a && b && m) (a && b && n)) = false := by
  cases a <;> cases b <;> cases m <;> cases n <;> decide

theorem phase_adjoint (a b n m : Bool) :
    (a && b && n && m) = (a && b && (n && m)) := by
  cases a <;> cases b <;> cases n <;> cases m <;> decide

theorem phase_adjoint_sum (a b n m : Bool) :
    (a && b && Bool.xor n m) =
      Bool.xor (a && b && n) (a && b && m) := by
  cases a <;> cases b <;> cases n <;> cases m <;> decide

end GVQCC.D10D11TowerForney
#print axioms GVQCC.D10D11TowerForney.quadratic_inverse
#print axioms GVQCC.D10D11TowerForney.root_transfer
#print axioms GVQCC.D10D11TowerForney.hmr_product
#print axioms GVQCC.D10D11TowerForney.hmr_scatter
#print axioms GVQCC.D10D11TowerForney.phase_adjoint
#print axioms GVQCC.D10D11TowerForney.phase_adjoint_sum
