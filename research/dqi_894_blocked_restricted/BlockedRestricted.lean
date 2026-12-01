import Std
set_option maxHeartbeats 0
set_option maxRecDepth 20000
namespace BlockedRestricted
def fs : List Nat := [12297829382473034410,14757395258967641292,17361641481138401520,18374966859414961920,18446462603027742720,18446744069414584320,14093508597339848618,11919338485043576048,6533150319584463932,4358865267966935894,15828563603730329756,13637383089954962660]
def dot : List Nat → Nat → Nat
  | [], _ => 0
  | x::xs, m => (if m % 2 == 1 then x else 0) ^^^ dot xs (m/2)
def pairs : List (Nat × Nat) := [(8,577),(1168,2336),(3468,1181),(1790,2334),(38,4086),(3947,1955),(963,2835),(3205,1095),(3,3933),(2260,2837)]
def cols : List Nat := fs ++ pairs.map (fun (a,b) => dot fs a &&& dot fs b)
def coeffs : List Nat := [3340407,2947173,2859848,16305,409210,502221]
theorem transferred_support : coeffs.map (dot cols) = [3324723101518003542,6237791075456687224,517445725282100380,6551495814566314752,4384174048584331264,16687750282603740160] := by decide
theorem gf64_cost : (6 + 3 + pairs.length = 19) ∧ (19 < (21 : Nat)) := by decide
theorem cache_cost : (66 : Nat) - 2 = 64 := by decide
def bx (a b : Bool) : Bool := Bool.xor a b
theorem phase_split (e h g : Bool) : bx (e && bx h g) (e && g) = (e && h) := by
  cases e <;> cases h <;> cases g <;> decide
theorem repay (a b m phase : Bool) : bx (bx phase (m && a && b)) (m && a && b) = phase := by
  cases a <;> cases b <;> cases m <;> cases phase <;> decide
theorem laurent_gain : (153 - 59 : Nat) * 4 * 42 = 15792 := by decide
theorem dual_cache_gain : (66 - 64 : Nat) * 71 * 2 = 284 := by decide
theorem joint_total_gain : (87 - 71 : Nat) * 64 * 2 + 15792 = 17840 := by decide
theorem dual_dense : ([230009,234389,249617,280661] : List Nat).map (fun x => x - 284) = [229725,234105,249333,280377] := by decide
theorem joint_dense : ([247509,251881,267085,298097] : List Nat).map (fun x => x - 17840) = [229669,234041,249245,280257] := by decide
theorem width : (840 : Nat) + 10 + 44 = 894 := by decide
#print axioms transferred_support
#print axioms gf64_cost
#print axioms cache_cost
#print axioms phase_split
#print axioms repay
#print axioms laurent_gain
#print axioms dual_cache_gain
#print axioms joint_total_gain
#print axioms dual_dense
#print axioms joint_dense
#print axioms width
end BlockedRestricted
