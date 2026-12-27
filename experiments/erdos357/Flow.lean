import Std
namespace Flow357

def points : List Nat :=
  [0,3,4,5,7,8,10,11,13,14,17,18,20,21,23,24,26,27,29,31,
   32,35,36,37,38,41,42,43,44,47,49,50,51,54,55,56,57,60,61,62]

def windows (w : Nat) : List Nat :=
  let line := points ++ points.map (· + 64)
  (List.range 40).map fun i => ((line.drop i).take w).sum

def avoids (v : Nat) : Bool :=
  let short := (windows v).map (· % (64*v))
  (windows (4*v)).all fun x => !(short.contains ((64*v - x%(64*v))%(64*v)))

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
theorem small : avoids 1 = true ∧ avoids 4 = true := by decide +kernel

def drift (i : Nat) : Int :=
  200 * Int.ofNat (points.take i).sum - 160 * Int.ofNat i * (Int.ofNat i-1) - 65 * Int.ofNat i

theorem extrema : drift 40 = 0 ∧
    (List.range 41).all (fun i => decide (-65 ≤ drift i ∧ drift i ≤ 345)) = true := by
  decide +kernel

theorem large (i j v e : Int) (even : v%2=0) (hv : 16≤v) (he : -820≤e ∧ e≤820) :
    ¬12800*v ∣ v*(1280*i+320*j+2720*v-475)+e := by
  rintro ⟨k,hk⟩
  let d := 1280*i+320*j+2720*v-475-12800*k
  have eq : v*d = -e := by unfold d; grind
  have alt : d ≤ -155 ∨ 165 ≤ d := by unfold d; omega
  rcases alt with neg | pos
  · have := Int.mul_le_mul_of_nonneg_left neg (show 0 ≤ v by omega)
    omega
  · have := Int.mul_le_mul_of_nonneg_left pos (show 0 ≤ v by omega)
    omega

theorem potential (x y D : Nat) (hy : y≤D) (hit : Bool)
    (h : hit=false → y<x) : (if hit then D+1 else 0)+x ≥ 1+y := by
  cases hit <;> simp_all <;> omega

theorem leakage (N out hits D gap : Nat) (h : N≤(D+1)*hits+gap+out)
    (hg : gap≤D*out) : N≤(D+1)*(hits+out) := by
  rw [Nat.mul_add, Nat.add_mul D 1 out, Nat.one_mul]
  omega

theorem three (a b c d : Int) (h : (b+4*a)%64=0)
    (i : (c+4*b)%64=0) (j : (d+4*c)%64=0) : d%64=0 := by omega

theorem boundary (v n : Int) :
    (4*v-1)*n+4*((v-1)*n)=(8*v-5)*n := by grind

theorem insertGap (v n i y : Int) (h : v ∣ n) :
    64*v ∣ (y + 64*n*(i/(160*n))) - y := by
  obtain ⟨k,hk⟩ := h
  exact ⟨k*(i/(160*n)), by grind⟩

#print axioms insertGap
#print axioms three
#print axioms boundary
#print axioms small
#print axioms extrema
#print axioms large
#print axioms potential
#print axioms leakage
end Flow357
