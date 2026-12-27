import Std

/- Run with `lean +v4.35.0 experiments/erdos357/Witness.lean`.
   This checks a lower bound only. It does not rely on search.py or values.csv. -/
namespace Gap12

/-- Enumerate every nonempty contiguous block by its start and length. -/
def blockSums (xs : List Nat) : List Nat :=
  (List.range xs.length).flatMap fun i =>
    (List.range (xs.length - i)).map fun j =>
      ((xs.drop i).take (j + 1)).sum

def smallGaps : List Nat → Bool
  | x :: y :: rest =>
    (y == x + 1 || y == x + 2) && smallGaps (y :: rest)
  | _ => true

def Valid (n : Nat) (xs : List Nat) : Prop :=
  (∀ x ∈ xs, 1 ≤ x ∧ x ≤ n) ∧ smallGaps xs = true ∧ (blockSums xs).Nodup

def example35 : List Nat :=
  [67, 69, 70, 71, 72, 73, 74, 75, 77, 78, 79, 80, 81, 82, 84, 85, 86,
   88, 89, 90, 92, 93, 94, 96, 98, 99, 100, 102, 103, 105, 107, 108, 110, 111, 112]

set_option maxRecDepth 8192 in
set_option maxHeartbeats 4000000 in
theorem witness : Valid 112 example35 ∧ example35.length = 35 ∧
    (blockSums example35).length = 630 ∧ example35.length ^ 2 > 9 * 112 := by
  unfold Valid
  decide +kernel

#print axioms witness
end Gap12
