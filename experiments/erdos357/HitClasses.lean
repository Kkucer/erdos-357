import Std
namespace HitClasses357

theorem compatible (g t u v w J M z y : Int) (ht : g ∣ t) (hu : g ∣ u)
    (hm : g ∣ M) : g ∣ (t*(v+J)+M*z)-(u*(w+J)+M*y) := by
  exact Int.dvd_sub (Int.dvd_add (Int.dvd_mul_of_dvd_left ht)
    (Int.dvd_mul_of_dvd_left hm)) (Int.dvd_add (Int.dvd_mul_of_dvd_left hu)
    (Int.dvd_mul_of_dvd_left hm))

theorem model (A J M z R t x b : Int)
    (hx : 2*t*x+t^2+2*J*t+2*M*z=2*R) :
    A*((x+t)^2-x^2)+b*t=2*A*R+((b-2*A*J)*t-2*A*M*z) := by
  have hh := congrArg (fun s : Int => A*s) hx
  grind

theorem count (hits weightedTotal u scale : Int) (a : 3*hits ≥ 2*u-6*scale)
    (b : weightedTotal ≤ u+scale) (large : u ≥ 15*scale) :
    2*hits ≥ weightedTotal := by omega

theorem overloaded (rows : List Nat) (cap : Nat) (h : cap*rows.length < rows.sum) :
    ∃ x ∈ rows, cap < x := by
  induction rows with
  | nil => simp at h
  | cons a xs ih =>
    simp only [List.length_cons, Nat.mul_add, Nat.mul_one, List.sum_cons] at h
    by_cases ha : cap < a
    · exact ⟨a, by simp, ha⟩
    · obtain ⟨x,hx,hc⟩ := ih (by omega)
      exact ⟨x,List.mem_cons_of_mem _ hx,hc⟩

#print axioms compatible
#print axioms model
#print axioms count
#print axioms overloaded
end HitClasses357
