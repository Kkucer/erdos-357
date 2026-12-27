import Std
namespace CRTWindows357

theorem compatible (i j T q K : Int) :
    (2*q*j*(T+q*j)+j*K)-(2*q*i*(T+q*i)+i*K)=
    (j-i)*(q*((T+2*q*i)+(T+2*q*j))+K) := by grind

theorem commonDivisor (i j g T q K : Int) (h : g ∣ j-i) :
    g ∣ (2*q*j*(T+q*j)+j*K)-(2*q*i*(T+q*i)+i*K) := by
  rw [compatible]; exact Int.dvd_mul_of_dvd_left h

theorem align (a b R x T t q i K : Int) (ht : t=T+2*q*i)
    (hx : t*x=R-(2*q*i*(T+q*i)+i*K)) :
    a*((x+t)^2-x^2)+b*t=2*a*R+a*T^2+b*T+i*(b*(2*q)-2*a*K) := by
  have h : a*((x+t)^2-x^2)=2*a*(t*x)+a*t^2 := by grind
  rw [h,hx,ht]; grind

theorem interval (tm R D : Int) (lo : tm≤3*R) (hi : 2*R≤tm)
    (d : -tm≤8*D ∧ 8*D≤tm) : 0≤R-D ∧ 8*(R-D)≤5*tm := by omega

theorem compress (x y p q b r s : Int) (hx : -2*b≤x-p ∧ x-p≤2*b)
    (hy : -2*b≤y-q ∧ y-q≤2*b) (near : p-q≤r) (gap : 4*b+r<s) : x-y<s := by omega

theorem seam : (2388:Nat)-709=5851-4172 := by decide

#print axioms compatible
#print axioms commonDivisor
#print axioms align
#print axioms interval
#print axioms compress
#print axioms seam
end CRTWindows357
