import Std

namespace C44.QuadraticLoaders

abbrev Response := Bool → Bool → Bool → Bool → Bool

def delta (g : Bool → Bool) := Bool.xor (g false) (g true)

def fourth (f : Response) := delta (fun a => delta (fun b => delta (fun c => delta (fun d => f a b c d))))

theorem deltaAdd (f g : Bool → Bool) :
    delta (fun x => Bool.xor (f x) (g x)) = Bool.xor (delta f) (delta g) := by
  change ((f false ^^ g false) ^^ (f true ^^ g true)) = ((f false ^^ f true) ^^ (g false ^^ g true))
  cases f false <;> cases f true <;> cases g false <;> cases g true <;> decide

theorem linear (f g : Response) :
    fourth (fun a b c d => Bool.xor (f a b c d) (g a b c d)) =
      Bool.xor (fourth f) (fourth g) := by
  simp only [fourth,deltaAdd]

theorem missingInput (f0 f1 f2 f3 : Bool → Bool → Bool → Bool) :
    fourth (fun a b c d => Bool.xor (f0 b c d) (Bool.xor (f1 a c d) (Bool.xor (f2 a b d) (f3 a b c)))) = false := by
  let A : Response := fun _ b c d => f0 b c d
  let B : Response := fun a _ c d => f1 a c d
  let C : Response := fun a b _ d => f2 a b d
  let D : Response := fun a b c _ => f3 a b c
  change fourth (fun a b c d => Bool.xor (A a b c d) (Bool.xor (B a b c d) (Bool.xor (C a b c d) (D a b c d)))) = false
  rw [linear A (fun a b c d => Bool.xor (B a b c d) (Bool.xor (C a b c d) (D a b c d))), linear B (fun a b c d => Bool.xor (C a b c d) (D a b c d)), linear C D]
  simp [fourth,delta,A,B,C,D]

/-- Single output bit from every physical subset at the certified row. -/
def observed : Response
  | false, false, false, false => false
  | true, false, false, false => false
  | false, true, false, false => true
  | true, true, false, false => false
  | false, false, true, false => false
  | true, false, true, false => true
  | false, true, true, false => true
  | true, true, true, false => false
  | false, false, false, true => true
  | true, false, false, true => false
  | false, true, false, true => true
  | true, true, false, true => false
  | false, false, true, true => false
  | true, false, true, true => true
  | false, true, true, true => true
  | true, true, true, true => false

theorem actualQuartic : fourth observed = true := by decide

theorem requiresAllFour :
    ¬ ∃ f0 f1 f2 f3 : Bool → Bool → Bool → Bool,
        observed = fun a b c d => Bool.xor (f0 b c d) (Bool.xor (f1 a c d) (Bool.xor (f2 a b d) (f3 a b c))) := by
  rintro ⟨f0,f1,f2,f3,h⟩
  have hx := actualQuartic
  rw [h, missingInput] at hx
  contradiction

end C44.QuadraticLoaders
#print axioms C44.QuadraticLoaders.requiresAllFour
