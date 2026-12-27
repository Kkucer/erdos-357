import Std

namespace Ordered357

def weight (H : Nat → Int) (i : Nat) := H (i+1) - H i

theorem telescope (H : Nat → Int) (i t : Nat) :
    ((List.range t).map (fun r => weight H (i+r))).sum = H (i+t)-H i := by
  induction t with
  | zero => simp
  | succ t ih =>
    rw [List.range_succ, List.map_append, List.sum_append, ih]
    simp [weight, Nat.add_assoc]
    omega

theorem prefixBound (H F : Nat → Int) (i t : Nat)
    (step : H i = min (F i) (H (i+1))) (pos : 0 < weight H i)
    (bound : H (i+t) ≤ F (i+t)) :
    ((List.range t).map (fun r => weight H (i+r))).sum ≤ F (i+t)-F i := by
  rw [telescope]
  unfold weight at pos
  omega

/-- All masses scaled by 100, lengths by a; cover is the total long length. -/
theorem retained (p good total bad short cover : Int)
    (hp : 0 ≤ p) (mean : 15*p ≤ total) (low : bad ≤ 22*short)
    (deficit : 198*short ≤ 42*cover) (overlap : cover ≤ 2*p)
    (cap : total-bad ≤ 220*good) : p ≤ 44*good := by omega

/-- x is the longer rank increment, y the shorter; S is the common span. -/
theorem splitMean (x y S : Int) (ratio : 100*x=199*y)
    (lower : 9*x ≤ 5*S) (upper : S ≤ 4*y) :
    50*S ≤ 101*x ∧ 179*y ≤ 50*S := by omega

structure Start (a : Int) (p : Nat) where
  gapSum : Nat → Int
  lower : ∀ t : Nat, 9*(a*t) ≤ 5*gapSum t
  upper : ∀ t : Nat, gapSum t ≤ 4*(a*t)
  ordered : ∀ t u : Nat, 0 < t → t < u → u ≤ p →
    50*gapSum t ≤ 101*(a*t) → 179*(a*u) ≤ 50*gapSum u → False

/-- The order of the two later matches must agree in both coordinates. -/
theorem lastOccurrence (a : Int) (p : Nat) (i j : Start a p) (x y z w : Nat)
    (boundZ : z ≤ p) (boundY : y ≤ p)
    (pos : 0 < x) (pos' : 0 < w)
    (order : (x < z ∧ y < w) ∨ (x = z ∧ y = w) ∨ (z < x ∧ w < y))
    (span : i.gapSum x = j.gapSum y) (span' : i.gapSum z = j.gapSum w)
    (first : 100*x=199*y) (second : 100*w=199*z) : False := by
  have scale : ∀ r s : Nat, 100*r=199*s → 100*(a*r)=199*(a*s) := by
    intro r s h
    have e : 100*(r:Int)=199*(s:Int) := by omega
    have := congrArg (fun z : Int => a*z) e
    grind
  have h := splitMean _ _ (i.gapSum x) (scale x y first) (i.lower x) (by rw [span]; exact j.upper y)
  have k := splitMean _ _ (j.gapSum w) (scale w z second) (j.lower w) (by rw [← span']; exact i.upper z)
  rcases order with a|b|c
  · exact i.ordered x z pos a.1 boundZ h.1 (by omega)
  · omega
  · exact j.ordered w y pos' c.2 boundY k.1 (by omega)

theorem shortMatches (r s t : Int)
    (h : (s=2*t ∧ 60*r+60=72*t+12) ∨ (s=2*t+1 ∧ 60*r+60=72*t+48)) :
    5*r-3*s = -4 := by omega

theorem filler (r s : Int) : 30*r+30 ≠ 66*s+33 := by omega

/-- Each chosen long interval begins at the next uncovered short interval.
    The previous frontier is strictly before the end of that short interval. -/
theorem frontier (old start stop finish : Int)
    (uncovered : old < stop) (he : stop ≤ finish) :
    old < finish ∧ finish-start ≤ (finish-old)+(stop-start) := by omega

theorem improved (short cover p : Int) (gap : 4*short ≤ cover)
    (bound : cover ≤ p+short) : 3*short ≤ p := by omega

#print axioms telescope
#print axioms prefixBound
#print axioms retained
#print axioms splitMean
#print axioms lastOccurrence
#print axioms shortMatches
#print axioms filler
#print axioms frontier
#print axioms improved
end Ordered357
