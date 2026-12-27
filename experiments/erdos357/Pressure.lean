import Std
namespace Pressure357

theorem witness (t q m b c : Nat) (ht : 20 ≤ t) (he : 19*t < 64*q)
    (hc : 40*c ≤ 40+t) (hq : q ≤ 2*c+m) (hb : b ≤ c+1) : b < m := by omega

theorem peel (h d₀ d₁ d₂ d₃ d₄ d₅ d₆ n b c : Nat)
    (a : d₀ ≤ 2*h) (a₁ : d₁ ≤ 5*d₀) (a₂ : d₂ ≤ 5*d₁) (a₃ : d₃ ≤ 5*d₂)
    (a₄ : d₄ ≤ 5*d₃) (a₅ : d₅ ≤ 5*d₄) (a₆ : d₆ ≤ 5*d₅)
    (bad : b ≤ h) (cover : 4*n ≤ 21*d₆ + 16*b + c) :
    4*n ≤ 656266*h + c := by omega

theorem separate (s t a b x y u v : Int) (hst : s<t) (e : s=b-a) (f : t=v-u)
    (ex : -2 < x-128*(b-a) ∧ x-128*(b-a) < 2)
    (ey : -2 < y-128*(v-u) ∧ y-128*(v-u) < 2) : x<y := by omega

theorem affine (p d k j l h z w q r s : Int)
    (hz : w-z = 2*k*h+h*h-q*d) :
    (6*p*d*(k+h)+p*w+(16*d+(k+h))*l+s) - (6*p*d*k+p*z+(16*d+k)*j+r) =
    (6*p*h+16*(l-j)-p*q)*d+(2*p*h+l-j)*k+(p*h*h+h*l+s-r) := by
  have hw : w = z+(2*k*h+h*h-q*d) := by omega
  rw [hw]; grind

theorem slope (p h t u v : Int) (hu : -p<u ∧ u<p) (hv : -p<v ∧ v<p)
    (eq : 2*p*h+u=2*p*t+v) : h=t ∧ u=v := by
  have hp : 0 < 2*p := by omega
  rcases Int.lt_trichotomy h t with a|a|a
  · have := Int.mul_le_mul_of_nonneg_left (show h+1≤t by omega) (Int.le_of_lt hp)
    rw [Int.mul_add, Int.mul_one] at this; omega
  · subst t; omega
  · have := Int.mul_le_mul_of_nonneg_left (show t+1≤h by omega) (Int.le_of_lt hp)
    rw [Int.mul_add, Int.mul_one] at this; omega

#print axioms witness
#print axioms peel
#print axioms separate
#print axioms affine
#print axioms slope
end Pressure357
