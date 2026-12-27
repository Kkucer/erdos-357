import Std
namespace Overlap357

theorem model (a d v x J b f R : Int) (h : R = v*x+d*v^2+J*v+f) :
    a*((x+2*d*v)^2-x^2)+b*(2*d*v) =
      4*a*d*R + 2*d*((b-2*a*J)*v-2*a*f) := by
  rw [h]; grind

theorem shift (d v w h y J fv fw fu fz g : Int) (hw : w=v+h)
    (p : g ∣ fu-fv-v*(y+J-d*v)) (q : g ∣ fz-fw-w*(y+2*d*h+J-d*w)) :
    g ∣ w*(fu-fv)-v*(fz-fw)+d*h*v*w := by
  have id : w*(fu-fv)-v*(fz-fw)+d*h*v*w =
      (fu-fv-v*(y+J-d*v))*w-(fz-fw-w*(y+2*d*h+J-d*w))*v := by rw [hw]; grind
  rw [id]; exact Int.dvd_sub (Int.dvd_mul_of_dvd_left p) (Int.dvd_mul_of_dvd_left q)

theorem quadratic (d v h fv fw fu fz : Int) :
    (v+h)*(fu-fv)-v*(fz-fw)+d*h*v*(v+h) =
    d*h*v^2+(fu-fz+(fw-fv)+d*h^2)*v-h*fv+h*fu := by grind

theorem difference (d h a b v l f f' : Int) :
    (d*h*(v+l)^2+a*(v+l)-h*f'+b)-(d*h*v^2+a*v-h*f+b) =
    2*d*h*l*v+d*h*l^2+a*l-h*(f'-f) := by grind

theorem overlap (q r s t x g : Int) (p : q ∣ x-r) (u : s ∣ x-t)
    (a : g ∣ q) (b : g ∣ s) : g ∣ r-t := by
  have h := Int.dvd_sub (Int.dvd_trans b u) (Int.dvd_trans a p)
  rwa [show x-t-(x-r)=r-t by omega] at h

#print axioms model
#print axioms shift
#print axioms quadratic
#print axioms difference
#print axioms overlap
end Overlap357
