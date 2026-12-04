import Std

/- Standalone exact execution of the C44 ANGLE KMB v2 instruction subset.
   One Nat encodes a wire's Boolean value on all 1219 legal addresses. A
   fresh coefficient is allocated for each HMR occurrence, even if outcomes
   share a classical slot. This executable is a finite checker. -/
namespace C44.CheckAngleKMB

abbrev Bytes := ByteArray

def le (b : Bytes) (off count : Nat) : Nat := Id.run do
  let mut value := 0
  for i in [:count] do
    value := value ||| (b[off + i]!.toNat <<< (8*i))
  return value

def require (p : Bool) (msg : String) : IO Unit :=
  unless p do throw (IO.userError msg)

structure Op where
  tag : Nat
  p : Nat := 0
  q : Nat := 0
  t : Nat := 0
  slot : Nat := 0
  deriving Inhabited

structure Tape where
  ops : Array Op
  width : Nat
  outcomes : Nat
  paid : Nat
  erasures : Nat

def load (file : System.FilePath) : IO Tape := do
  let b ← IO.FS.readBinFile file
  require (b.size ≥ 104 && le b 16 4 == 2) "bad KMB header"
  require (le b 0 8 == 0x26d329c3d5c750d7 && le b 8 8 == 0xbfb8f234689fcce3) "bad KMB signature"
  let nq := le b 20 4
  let nc := le b 24 4
  require (46 ≤ nq && nq ≤ 128 && 0 < nc && le b 28 4 == 6) "bad ANGLE header"
  let mut pos := 104
  let mut cols : Array (Option Bytes) := Array.replicate 12 none
  let mut names : Array String := #[]
  while pos < b.size do
    require (pos+16 ≤ b.size) "short section header"
    let kind := le b pos 8
    let len := le b (pos+8) 8
    pos := pos+16
    require (kind ≤ 11 && pos+len ≤ b.size) "invalid section"
    let payload := b.extract pos (pos+len)
    pos := pos+len
    if kind == 0 then
      require (len ≥ 8) "short public register"
      let nl := le payload 0 4
      let count := le payload 4 4
      require (8+nl+4*count == len) "invalid register byte count"
      let some name := String.fromUTF8? (payload.extract 8 (8+nl)) | throw (IO.userError "invalid name")
      let regs := #["selection","word_0","word_1","word_2","word_3","word_4"]
      let some idx := regs.idxOf? name | throw (IO.userError "unsupported register")
      require (!(names.contains name) && count == (if idx == 0 then 11 else 7)) "bad ABI width"
      let start := if idx == 0 then 0 else 11+7*(idx-1)
      for j in [:count] do
        require (le payload (8+nl+4*j) 4 == 0x80000000 + start + j) "unsupported physical ABI layout"
      names := names.push name
    else
      require (cols[kind]!.isNone) "duplicate section"
      cols := cols.set! kind (some payload)
  require (names.size == 6) "missing public register"
  for k in [1:10] do
    require (cols[k]!.isSome) "missing operand column"
  require ((cols[10]!.getD ByteArray.empty).size == 0 &&
    (cols[11]!.getD ByteArray.empty).data.all (· == 0)) "unsupported extension"
  let col := cols.map (·.getD ByteArray.empty)
  let mut atPos := Array.replicate 10 0
  let mut ops := #[]
  let mut paid := 0
  let mut erasures := 0
  let mut n2 := 0
  let mut n1 := 0
  let mut ncond := 0
  for byte in col[1]!.data do
    let tag := byte.toNat
    let base := tag % 128
    let controlled := tag ≥ 128
    let dep := base == 80 || controlled
    require ([0,16,17,32,33,34,48,49,80].contains base &&
      (!controlled || [0,16,32].contains base)) "unsupported or conditionally paid opcode"
    let arity := base / 16 % 4
    let wireCols : Array Nat := match arity with
      | 0 => #[]
      | 1 => #[7]
      | 2 => #[5,6]
      | _ => #[2,3,4]
    let mut w := #[]
    for k in wireCols do
      let p := atPos[k]!
      require (p+4 ≤ col[k]!.size) "truncated wire column"
      let v := le col[k]! p 4
      require (v < nq && !(w.contains v)) "wire range or alias"
      w := w.push v
      atPos := atPos.set! k (p+4)
    let mut slot := 0
    if dep then
      let k := if controlled then 9 else 8
      let p := atPos[k]!
      require (p+4 ≤ col[k]!.size) "truncated outcome column"
      slot := le col[k]! p 4
      require (slot < nc) "slot out of range"
      atPos := atPos.set! k (p+4)
    paid := paid + (if arity == 3 then 1 else 0)
    erasures := erasures + (if base == 80 then 1 else 0)
    ncond := ncond + (if controlled then 1 else 0)
    n1 := n1 + (if arity == 1 then 1 else 0)
    n2 := n2 + (if arity == 2 then 1 else 0)
    ops := ops.push ⟨tag,w[0]?.getD 0,w[1]?.getD 0,w[2]?.getD 0,slot⟩
  for k in [2:10] do require (atPos[k]! == col[k]!.size) "unused column bytes"
  let counts := #[ops.size,paid,n2,n1,erasures,ncond]
  for i in [:6] do require (le b (32+8*i) 8 == counts[i]!) "header count mismatch"
  return ⟨ops,nq,nc,paid,erasures⟩

def rows : Nat := 1219

def tables (words : Bytes) : IO (Array (Array Nat)) := do
  require (words.size == rows*75 && words.data.all (· < 128)) "bad dense angle_words"
  let mut endpoints := #[Array.replicate 35 0]
  for k in [:15] do
    let mut curr := Array.replicate 35 0
    for row in [:rows] do
      for j in [:5] do
        let word := words[75*row+5*k+j]!.toNat
        for bit in [:7] do
          if word.testBit bit then
            let q := 7*j+bit
            curr := curr.set! q (curr[q]! ||| (1 <<< row))
    endpoints := endpoints.push curr
  return endpoints

def initial (words : Array Nat) (width : Nat) : Array Nat := Id.run do
  let mut s := Array.replicate width 0
  for j in [:11] do
    let mut v := 0
    for x in [:rows] do
      if x.testBit j then v := v ||| (1 <<< x)
    s := s.set! j v
  for j in [:35] do s := s.set! (11+j) words[j]!
  return s

def check (tape : Tape) (before after : Array Nat) : IO Unit := do
  let mask := (1 <<< rows) - 1
  let mut s := initial before tape.width
  let expected := initial after tape.width
  let mut debt : Array Nat := #[]
  let mut slots : Array (Option Nat) := Array.replicate tape.outcomes none
  let mut constPhase := 0
  for op in tape.ops do
    let base := op.tag % 128
    match base with
    | 17 => s := s.set! op.p (s[op.p]! ^^^ mask)
    | 33 => s := s.set! op.q (s[op.p]! ^^^ s[op.q]!)
    | 34 =>
      let v := s[op.p]!
      s := s.set! op.p s[op.q]!
      s := s.set! op.q v
    | 49 => s := s.set! op.t (s[op.t]! ^^^ (s[op.p]! &&& s[op.q]!))
    | 80 =>
      slots := slots.set! op.slot (some debt.size)
      debt := debt.push s[op.p]!
      s := s.set! op.p 0
    | _ =>
      let v := match base with
        | 0 => mask
        | 16 => s[op.p]!
        | 32 => s[op.p]! &&& s[op.q]!
        | _ => s[op.p]! &&& s[op.q]! &&& s[op.t]!
      if op.tag < 128 then constPhase := constPhase ^^^ v
      else
        let some d := slots[op.slot]! | throw (IO.userError "phase before outcome")
        debt := debt.set! d (debt[d]! ^^^ v)
  require (s == expected) "selection, angle words, or scratch mismatch"
  require (constPhase == 0 && debt.all (· == 0)) "nonzero HMR/constant phase coefficient"

def verifyDirectory (dir wordsPath : System.FilePath) : IO Unit := do
  let target ← tables (← IO.FS.readBinFile wordsPath)
  let mut sumPaid := 0
  let mut sumErased := 0
  let mut sumOps := 0
  for k in [:15] do
    let f := dir / s!"angle_k_{k}.kmb"
    let tape ← load f
    check tape target[k]! target[k+1]!
    check tape target[k+1]! target[k]!
    sumPaid := sumPaid+tape.paid
    sumErased := sumErased+tape.erasures
    sumOps := sumOps+tape.ops.size
    IO.println s!"bank {k} PASS, {tape.ops.size} operations, {tape.paid} paid, {tape.erasures} HMR"
  IO.println s!"PASS {rows*30} transitions, {rows*2*sumErased} HMR/address coefficients, {sumPaid} paid/pass, {sumOps} ops/pass"

end C44.CheckAngleKMB

def main (args : List String) : IO Unit := do
  match args with
  | [dir, words] => C44.CheckAngleKMB.verifyDirectory dir words
  | _ => throw (IO.userError "Expected the KMB directory and row-major uint8 angle_words file")
