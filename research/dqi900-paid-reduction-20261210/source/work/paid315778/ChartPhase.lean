import Std

namespace ChartPhase

def parity : List Bool → Bool
  | [] => false
  | bit :: bits => bit ^^ parity bits

theorem parity_of_xor (entries : List α) (f g : α → Bool) :
    parity (entries.map (fun j => f j ^^ g j)) =
      (parity (entries.map f) ^^ parity (entries.map g)) := by
  induction entries with
  | nil => rfl
  | cons j js ih =>
    simp only [List.map_cons, parity, ih]
    cases f j <;> cases g j <;> cases parity (List.map f js) <;>
      cases parity (List.map g js) <;> decide

theorem parity_of_false (entries : List α) :
    parity (entries.map (fun _ => false)) = false := by
  induction entries with
  | nil => rfl
  | cons j js ih => simp [parity, ih]

theorem parity_of_and (entries : List α) (f : α → Bool) (gate : Bool) :
    parity (entries.map (fun j => f j && gate)) = (parity (entries.map f) && gate) := by
  cases gate
  · simp [parity_of_false]
  · simp

theorem swap_parity (rows : List α) (columns : List β) (f : α → β → Bool) :
    parity (rows.map (fun i => parity (columns.map (f i)))) =
      parity (columns.map (fun j => parity (rows.map (fun i => f i j)))) := by
  induction rows with
  | nil => simp [parity, parity_of_false]
  | cons i rest ih =>
    simp only [List.map_cons, parity, ih]
    exact (parity_of_xor columns (f i) (fun j => parity (rest.map (fun k => f k j)))).symm

theorem mask_pullback (rows : List α) (columns : List β)
    (matrix : α → β → Bool) (x : β → Bool) (mask : α → Bool) :
    parity (rows.map (fun i => parity (columns.map (fun j => matrix i j && x j)) && mask i)) =
      parity (columns.map (fun j => parity (rows.map (fun i => matrix i j && mask i)) && x j)) := by
  have regroup (i : α) (j : β) : ((matrix i j && x j) && mask i) =
      ((matrix i j && mask i) && x j) := by
    cases matrix i j <;> cases x j <;> cases mask i <;> decide
  calc
    _ = parity (rows.map (fun i => parity (columns.map (fun j => (matrix i j && x j) && mask i)))) := by
      apply congrArg parity
      apply List.map_congr_left
      exact fun i _ => (parity_of_and columns (fun j => matrix i j && x j) (mask i)).symm
    _ = parity (columns.map (fun j => parity (rows.map (fun i => (matrix i j && mask i) && x j)))) := by
      simp only [regroup]
      exact swap_parity rows columns (fun i j => (matrix i j && mask i) && x j)
    _ = _ := by
      apply congrArg parity
      apply List.map_congr_left
      exact fun j _ => parity_of_and rows (fun i => matrix i j && mask i) (x j)

theorem field_index_round_trip (j shift : Fin 4095) :
    (64 * (64 * (j.val + shift.val) % 4095) + (4095 - shift.val)) % 4095 = j.val := by
  have boundJ := j.isLt
  have boundShift := shift.isLt
  have adjust : 64 * (64 * (j.val + shift.val)) + (4095 - shift.val) =
      j.val + 4095 * (j.val + shift.val + 1) := by omega
  calc
    _ = ((64 * (64 * (j.val + shift.val) % 4095)) % 4095 + (4095 - shift.val) % 4095) % 4095 :=
      Nat.add_mod _ _ _
    _ = ((64 * (64 * (j.val + shift.val))) % 4095 + (4095 - shift.val) % 4095) % 4095 := by
      rw [Nat.mul_mod_mod]
    _ = (64 * (64 * (j.val + shift.val)) + (4095 - shift.val)) % 4095 := (Nat.add_mod _ _ _).symm
    _ = _ := by rw [adjust, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt boundJ]

#print axioms mask_pullback
#print axioms field_index_round_trip

end ChartPhase
