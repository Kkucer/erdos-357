import Std

namespace Arc357

theorem liftDifference (u v g N n t R A B h S z m : Int)
    (modulus : m=8*N*R) (eqn : u*(N+n)-v*(N+t)=h*S+B-A+8*z*g*N) :
    (u*(N+n)*R+A*R)-(v*(N+t)*R+B*R)=h*S*R+z*g*m := by
  rw [modulus]
  have := congrArg (fun x : Int => x*R) eqn
  grind

theorem bottom (K w pure excess : Int) (size : 2*K ≤ w)
    (cover : w-K+1-pure ≤ excess) : w ≤ 2*(excess+pure) := by omega

theorem retained (K r bad upper : Int) (hk : 2 ≤ K) (hr : 0 ≤ r)
    (hb : 25*K*bad ≤ r) (hu : (16*K+4)*upper ≤ (16*K+1)*r) :
    r ≤ 10*K*(r-bad-upper) := by
  have h : 3*r ≤ (16*K+4)*(r-upper) := by grind
  have hn : 0 ≤ r-upper := by
    apply Int.le_of_mul_le_mul_left _ (show 0 < 16*K+4 by omega)
    rw [Int.mul_zero]; omega
  have := Int.mul_le_mul_of_nonneg_right hk hn
  grind

theorem shortScale (x y i j : Int) (source : i ≤ x) (target : 49*y ≤ 100*j)
    (ratio : 17*y=19*x) (size : 0 < x) : 10*i < 19*j := by omega

theorem longScale (x y i j err : Int) (source : 2*i ≤ x+2*err)
    (target : 49*y ≤ 200*j+400*err) (ratio : 17*y=19*x)
    (size : 0 < x) (small : 1000*err ≤ x) : 10*i < 19*j := by omega

theorem separate (r a b I J s t : Int) (hr : 0 < r)
    (gap : a+b < a*J-b*I) (hs : s ≤ (a+b)*r) (ht : 0 ≤ t) :
    s < r*(a*J-b*I)+t := by
  have := Int.mul_lt_mul_of_pos_right gap hr
  rw [Int.mul_comm r]
  omega

theorem parity (x y : Int) : 2*x+1 ≠ 2*y := by omega

#print axioms liftDifference
#print axioms bottom
#print axioms retained
#print axioms shortScale
#print axioms longScale
#print axioms separate
#print axioms parity
end Arc357
