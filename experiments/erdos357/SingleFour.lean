import Std

namespace SingleFour357

theorem bezout (p : Int) :
    (1-12*p)*(44*p+1)+8*p*(66*p-4)=1 := by grind

theorem grid (N a b c H R x f : Int)
    (h : N+a+4*(N+b)=8*N+22*H-c) (bottom : x+f=c*R) :
    (N+a)*R+x+4*(N+b)*R+f=8*N*R+22*H*R := by
  have := congrArg (fun z : Int => z*R) h
  grind

theorem reverse (i j k l : Int) (hi : i < k) (hj : l < j) :
    66*(l+4)-44*k < 66*(j+4)-44*i := by omega

theorem spacing (a b c d e : Int) :
    (b+c+d+e)-(a+b+c+d)=(b-a)+(c-b)+(d-c)+(e-d) := by omega

theorem empty (left right K z : Int) :
    (left < z-K+1 ∧ z < right) ↔
    (0 ≤ z-(left+K) ∧ z-(left+K) < max 0 (right-left-K)) := by omega

theorem tail (a b c d G : Int) :
    max 0 (a+b+c+d-4*G) ≤ max 0 (a-G)+max 0 (b-G)+max 0 (c-G)+max 0 (d-G) := by
  omega

theorem many (K r P E H : Int) (hk : 0 ≤ K) (pure : r < 100*K*P)
    (small : 200*K*E ≤ r) (cover : 4*P ≤ E+K*H) : 7*r < 200*K*K*H := by
  have := Int.mul_le_mul_of_nonneg_left cover hk
  grind

theorem obstruct (x f : Int) (hx : x%8=1 ∨ x%8=3 ∨ x%8=5 ∨ x%8=0)
    (hf : f%8=1 ∨ f%8=2 ∨ f%8=4 ∨ f%8=6) : (x+f)%8 ≠ 0 := by omega

#print axioms bezout
#print axioms grid
#print axioms reverse
#print axioms spacing
#print axioms empty
#print axioms tail
#print axioms many
#print axioms obstruct
end SingleFour357
