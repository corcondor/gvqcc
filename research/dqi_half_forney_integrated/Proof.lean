import Std
namespace GVQCC.HalfForneyIntegrated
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
theorem inverse_cube (a b c : Bool) : qinv a b c = invTable a b c := by
  cases a <;> cases b <;> cases c <;> decide
theorem hmr_scatter (a b m n : Bool) :
    Bool.xor ((a && b) && Bool.xor m n)
      (Bool.xor (a && b && m) (a && b && n)) = false := by
  cases a <;> cases b <;> cases m <;> cases n <;> decide
theorem scan_mask (r a b m n : Bool) :
    Bool.xor (r && a && m) (r && b && n) =
      (r && Bool.xor (a && m) (b && n)) := by
  cases r <;> cases a <;> cases b <;> cases m <;> cases n <;> decide
theorem reset_product (a b m : Bool) :
    Bool.xor ((a && b) && m) (a && b && m) = false := by
  cases a <;> cases b <;> cases m <;> decide
end GVQCC.HalfForneyIntegrated
#print axioms GVQCC.HalfForneyIntegrated.inverse_cube
#print axioms GVQCC.HalfForneyIntegrated.hmr_scatter
#print axioms GVQCC.HalfForneyIntegrated.scan_mask
#print axioms GVQCC.HalfForneyIntegrated.reset_product
