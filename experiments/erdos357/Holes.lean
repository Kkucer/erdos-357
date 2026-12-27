import Std

namespace Holes357

/-- Removing and then restoring the same template prefix cancels its sum. -/
theorem shift (m p R d S x t u prefixSum : Int) :
    m*p*R + d*S - (m*t*x + prefixSum) + (m*u*x + prefixSum) =
      m*p*R + d*S + m*x*(u-t) := by grind

private theorem indexBound (A g p i : Int) (hg : 0 < g)
    (lo : A ≤ A + g*i) (hi : A + g*i ≤ A + g*p) : 0 ≤ i ∧ i ≤ p := by
  constructor
  · apply Int.le_of_mul_le_mul_left _ hg
    omega
  · apply Int.le_of_mul_le_mul_left _ hg
    omega

/-- A shared interval of length c*q*r forces an intersection of the two
    finite progressions. The two witnesses are a Bezout certificate and
    the common residue condition B-A=c*h. -/
theorem intersect (A B c q r p L h u v : Int)
    (hc : 0 < c) (hq : 0 < q) (hr : 0 < r)
    (bez : q*u + r*v = 1) (res : B-A = c*h)
    (la : A ≤ L) (lb : B ≤ L)
    (ha : L + c*q*r ≤ A + c*q*p) (hb : L + c*q*r ≤ B + c*r*p) :
    ∃ i j : Int, 0 ≤ i ∧ i ≤ p ∧ 0 ≤ j ∧ j ≤ p ∧ A+c*q*i = B+c*r*j := by
  let z := A+c*q*(u*h)
  let M := c*q*r
  let k := (z-L)/M
  let w := L+(z-L)%M
  have pos : 0 < M := Int.mul_pos (Int.mul_pos hc hq) hr
  have low : L ≤ w := by
    have := Int.emod_nonneg (z-L) (by omega : M ≠ 0)
    omega
  have high : w ≤ L+c*q*r := by
    have := Int.emod_lt_of_pos (z-L) pos
    change L + (z-L)%M ≤ L+M
    omega
  have eq : w = z-M*k := by
    unfold w k
    rw [Int.emod_def]
    omega
  have left : w = A+c*q*(u*h-r*k) := by
    rw [eq]
    unfold z M
    grind
  have base : z = B+c*r*(-v*h) := by
    have e := congrArg (fun x : Int => c*h*x) bez
    unfold z
    grind
  have right : w = B+c*r*(-v*h-q*k) := by
    rw [eq, base]
    unfold M
    grind
  have ia := indexBound A (c*q) p (u*h-r*k) (Int.mul_pos hc hq)
    (by rw [← left]; omega) (by rw [← left]; omega)
  have ib := indexBound B (c*r) p (-v*h-q*k) (Int.mul_pos hc hr)
    (by rw [← right]; omega) (by rw [← right]; omega)
  exact ⟨_, _, ia.1, ia.2, ib.1, ib.2, left.symm.trans right⟩

#print axioms shift
#print axioms intersect
end Holes357
