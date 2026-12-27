import Std

namespace Critical357

/-- In integer units the walk starts at 2*n. Count surviving paths. -/
def alive (n : Nat) (x lo hi : Int) : Nat → Nat
  | 0 => if hi < 2*lo then 1 else 0
  | t+1 => if hi < 2*lo then
      alive n (x-1) (min lo (x-1)) hi t + alive n (x+1) lo (max hi (x+1)) t
    else 0

def energy (n : Nat) (x : Int) : Int := 4*(n:Int)*n - (x-2*n)*(x-2*n)

theorem paths (n t : Nat) (x lo hi : Int) : (alive n x lo hi t : Int) ≤ 2^t := by
  induction t generalizing x lo hi with
  | zero => rw [alive]; split <;> simp
  | succ t ih =>
    rw [alive, Int.pow_succ]
    have p : 0 ≤ (2:Int)^t := Int.pow_nonneg (by decide)
    have := ih (x-1) (min lo (x-1)) hi
    have := ih (x+1) lo (max hi (x+1))
    split <;> omega

theorem combine (t a b p u v w : Int) (ha : t*a ≤ p*u) (hb : t*b ≤ p*v)
    (aa : a ≤ p) (bb : b ≤ p) (eq : u+v = 2*w-2) :
    (t+1)*(a+b) ≤ p*2*w := by
  have e := congrArg (fun z : Int => p*z) eq
  rw [Int.mul_add, Int.mul_sub, ← Int.mul_assoc] at e
  rw [Int.add_mul, Int.one_mul, Int.mul_add]
  omega

theorem bound (n t : Nat) (x lo hi : Int)
    (left : lo ≤ 2*n) (right : 2*(n:Int) ≤ hi)
    (lx : lo ≤ x) (hx : x ≤ hi) (l : (n:Int) ≤ lo) (r : hi ≤ 4*n) :
    (t:Int) * alive n x lo hi t ≤ (2:Int)^t * energy n x := by
  induction t generalizing x lo hi with
  | zero =>
    have h := Int.mul_nonneg (show 0 ≤ x by omega) (show 0 ≤ 4*(n:Int)-x by omega)
    unfold energy
    simp; grind
  | succ t ih =>
    rw [alive]
    split
    · have half : energy n (x-1) + energy n (x+1) = 2*energy n x-2 := by
        unfold energy; grind
      have down := ih (x-1) (min lo (x-1)) hi (by omega) right (by omega)
        (by omega) (by omega) r
      have up := ih (x+1) lo (max hi (x+1)) left (by omega) (by omega)
        (by omega) l (by omega)
      rw [Int.pow_succ, Int.natCast_succ, Int.natCast_add]
      exact combine _ _ _ _ _ _ _ down up (paths ..) (paths ..) half
    · simp only [Int.natCast_zero, Int.mul_zero]
      apply Int.mul_nonneg (Int.pow_nonneg (by decide))
      have h := Int.mul_nonneg (show 0 ≤ x by omega) (show 0 ≤ 4*(n:Int)-x by omega)
      unfold energy
      grind

theorem shifted (h i j u v : Int) (hp : h ≠ 0) (diff : i-j = u-v)
    (eq : 3*h*j-2*h*i = 3*h*v-2*h*u) : i = u ∧ j = v := by
  have e := congrArg (fun z : Int => 2*h*z) diff
  have : j = v := Int.eq_of_mul_eq_mul_left hp (by grind)
  omega

theorem paired (p n f g xa ya xb yb xc yc : Int)
    (a : 10*xa=19*ya) (b : 10*yb=19*xb)
    (left : xa ≤ p) (right : yb ≤ p)
    (onlyA : xa-xc ≤ 4*(ya-yc)) (onlyB : yb-yc ≤ 4*(xb-xc))
    (common : 2*(n-f-g) ≤ xc+yc) : 19*(n-f-g) ≤ 7*p := by
  omega

#print axioms paired
#print axioms bound
#print axioms shifted
end Critical357
