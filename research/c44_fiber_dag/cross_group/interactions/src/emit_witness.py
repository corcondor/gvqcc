"""Emit the first quartic witness and a proof obligation for its 16 endpoint tapes."""
from pathlib import Path
import numpy as np,json,sys
parent,root=map(Path,sys.argv[1:3])
p=json.loads((root/'moebius4'/'patches.json').read_text());h=json.loads((root/'mobius.json').read_text())[-1]['example']
z=np.load(parent);ps=[p[k] for k in h['keys']];row=h['row'];bits=sorted(h['xor_by_word'],key=int);word=int(bits[0]);bit=(h['xor_by_word'][bits[0]]&-h['xor_by_word'][bits[0]]).bit_length()-1
vals=[None]*16;vals[0]=z['angle_words'][row].tolist()
for size in range(1,5):
 a=np.load(root/f'moebius{size}'/'cases.npz');keys=a['choices'];words=a['words']
 for m in range(1,16):
  ix=[j for i,j in enumerate(h['keys'])if m>>i&1]
  if len(ix)!=size:continue
  j,=np.flatnonzero(np.all(keys==ix,axis=1));vals[m]=words[j].tolist()
r=dict(id=0,bank=ps[0]['bank'],rows=[row],group=(row-76)//127,patches=ps,words=[vals[-1]])
(root/'row77_recipe.json').write_text(json.dumps([r],indent=2))
record=dict(row=row,bank=ps[0]['bank'],sites=h['sites'],addresses_checked=[row],word_index=word,witness_bit=bit,subsets=[dict(mask=i,words=v)for i,v in enumerate(vals)],fourth=h['xor_by_word'])
(root/'row77_subsets.json').write_text(json.dumps(record,separators=(',',':')))
def app(f,args):return f+' '+' '.join(args)
fn='fun a b c d => ';cases='\n'.join('  | '+', '.join('true'if m>>k&1 else 'false'for k in range(4))+' => '+('true'if v[word]>>bit&1 else 'false')for m,v in enumerate(vals))
(root/'QuarticWitness.lean').write_text('''import Std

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
'''+cases+'''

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
''')
