import Mathlib.Data.Real.Basic
import Mathlib.Data.Finset.Prod
import Mathlib.Data.Fintype.Perm
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Combinatorics.SimpleGraph.Triangle.Tripartite
import Mathlib.Combinatorics.SimpleGraph.Triangle.Removal

namespace ShiftEnergy357
open Finset

theorem energyRoot (x y z : ℝ) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (h : x^2 ≤ x*y + z^2) : x ≤ y+z := by
  by_contra! hb
  nlinarith [mul_nonneg hz hy, mul_pos (show 0 < x-y-z by linarith)
    (show 0 < x+z by linarith)]

theorem iterate (b : ℕ → ℝ) (z : ℝ) (hz : 0 ≤ z) (hb : ∀ i, 0 ≤ b i)
    (k : ℕ) (step : ∀ i < k, b (i+1)^2 ≤ b (i+1)*b i + z^2) :
    b k ≤ b 0 + k*z := by
  induction k with
  | zero => simp
  | succ k ih =>
    have h := energyRoot _ _ _ (hb k) hz (step k (Nat.lt_succ_self k))
    have h' := ih (fun i hi => step i (Nat.lt_succ_of_lt hi))
    rw [Nat.cast_succ, add_mul, one_mul]
    linarith

theorem shorter (n k r s a gap : ℝ) (hn : 0 < n) (hk : k ≤ n/4)
    (ha : n/2 ≤ a) (hrs : 1 ≤ r-s) (close : r*a < s*(a+gap)+k) :
    n*(r-s)/4 ≤ s*gap := by
  nlinarith [mul_nonneg (show 0 ≤ r-s by linarith) (show 0 ≤ a-n/2 by linarith),
    mul_nonneg hn.le (show 0 ≤ r-s-1 by linarith)]

theorem removeNear (r far : ℝ) (hr : r ≤ 2) (hf : far ≤ r) :
    r^2 - far^2 ≤ 4*(r-far) := by
  nlinarith [mul_nonneg (show 0 ≤ 4-r-far by linarith) (sub_nonneg.mpr hf)]

variable {G : Type*} [AddCommGroup G] [Fintype G] [DecidableEq G]

noncomputable def weights {k : ℕ} (f : G → ℝ) (x : Fin k → G) := ∏ i, f (x i)

noncomputable def fiber (k : ℕ) (f : G → ℝ) (s : G) :=
  ∑ y : Fin k → G, if ∑ i, y i = s then weights f y else 0

theorem permLower {k : ℕ} (f : G → ℝ) (hf : ∀ i, 0 ≤ f i)
    (x : Fin k → G) (hx : Function.Injective x) :
    (k.factorial : ℝ) * weights f x ≤ fiber k f (∑ i, x i) := by
  classical
  let p : Equiv.Perm (Fin k) → (Fin k → G) := fun σ i => x (σ i)
  have hp : Function.Injective p := by
    intro σ τ h
    exact Equiv.ext fun i => hx (congrFun h i)
  let F := fun y : Fin k → G => if ∑ i, y i = ∑ i, x i then weights f y else 0
  have he (σ : Equiv.Perm (Fin k)) : F (p σ) = weights f x := by
    dsimp only [F, p]
    rw [if_pos (Equiv.sum_comp σ x)]
    exact Equiv.prod_comp σ (fun i => f (x i))
  calc
    _ = ∑ σ : Equiv.Perm (Fin k), F (p σ) := by
      simp [he, Fintype.card_perm]
    _ = ∑ y ∈ univ.image p, F y := (sum_image hp.injOn).symm
    _ ≤ ∑ y, F y := by
      apply sum_le_sum_of_subset_of_nonneg (subset_univ _)
      intro y _ _
      dsimp [F]
      split
      · exact prod_nonneg (fun i _ => hf (y i))
      · exact le_rfl
    _ = _ := rfl

theorem factorialMoment (k : ℕ) (f : G → ℝ) (hf : ∀ i, 0 ≤ f i) :
    (k.factorial : ℝ) * ∑ x ∈ (univ : Finset (Fin k → G)).filter Function.Injective,
      weights f x ^ 2 ≤ ∑ s, fiber k f s ^ 2 := by
  classical
  have hw (x : Fin k → G) : 0 ≤ weights f x := prod_nonneg (fun i _ => hf (x i))
  have hn (s : G) : 0 ≤ fiber k f s := by
    unfold fiber
    apply sum_nonneg
    intro x _
    split
    · exact hw x
    · exact le_rfl
  rw [mul_sum]
  calc
    _ ≤ ∑ x ∈ (univ : Finset (Fin k → G)).filter Function.Injective,
        weights f x * fiber k f (∑ i, x i) := by
      apply sum_le_sum
      intro x hx
      have h := mul_le_mul_of_nonneg_left (permLower f hf x (mem_filter.mp hx).2) (hw x)
      nlinarith
    _ ≤ ∑ x : Fin k → G, weights f x * fiber k f (∑ i, x i) :=
      sum_le_sum_of_subset_of_nonneg (subset_univ _) (fun x _ _ => mul_nonneg (hw x) (hn _))
    _ = ∑ s, fiber k f s ^ 2 := by
      symm
      simp_rw [sq, show ∀ s, fiber k f s * fiber k f s =
          ∑ x : Fin k → G, (if ∑ i, x i = s then weights f x else 0) * fiber k f s from
        fun s => sum_mul _ _ _]
      rw [sum_comm]
      simp [ite_mul]

theorem fiberLoss {ι : Type*} (s : Finset ι) (d : ι → ℝ)
    (hd : ∀ i ∈ s, 0 ≤ d i) : ∑ i ∈ s, (d i)^2 ≤ (∑ i ∈ s, d i)^2 := by
  calc
    _ ≤ ∑ i ∈ s, d i * (∑ j ∈ s, d j) := by
      apply sum_le_sum
      intro i hi
      rw [sq]
      exact mul_le_mul_of_nonneg_left (single_le_sum hd hi) (hd i hi)
    _ = _ := by rw [← sum_mul, sq]

theorem pathLoss (D : ℕ → ℝ) (r : ℝ) (h0 : D 1 = 0)
    (step : ∀ i : ℕ, D (i+2) ≤ 2*D (i+1)+2^i*r) (j : ℕ) :
    D (j+2) ≤ (j+1:ℝ)*2^j*r := by
  induction j with
  | zero => simpa [h0] using step 0
  | succ j ih =>
    have h := step (j+1)
    rw [Nat.cast_succ, pow_succ]
    rw [pow_succ] at h
    linarith

theorem clipStep (a b c d : ℝ) (h : a ≤ b) (h' : b-c ≤ d) (hd : 0 ≤ d) :
    0 ≤ a-min a c ∧ a-min a c ≤ d := by
  rcases le_total a c with hl | hl
  · rw [min_eq_left hl]; constructor <;> linarith
  · rw [min_eq_right hl]; constructor <;> linarith

theorem residualBudget {ι : Type*} (s : Finset ι) (r l : ι → ℝ) (d u D R : ℝ)
    (hd : 0 ≤ d) (hu : 0 ≤ u) (hr : ∀ i ∈ s, 0 ≤ r i)
    (bound : ∀ i ∈ s, 0 < r i → r i ≤ l i + d*u)
    (mass : ∑ i ∈ s, r i ≤ u^2) (norm : ∑ i ∈ s, (r i)^2 = R^2)
    (dual : ∑ i ∈ s, r i * l i ≤ 2*D*R) : R^2 ≤ 2*D*R + d*u^3 := by
  rw [← norm]
  calc
    _ ≤ ∑ i ∈ s, (r i * l i + r i * (d*u)) := by
      apply sum_le_sum
      intro i hi
      rcases (hr i hi).eq_or_lt with hz | hp
      · simp [← hz]
      · rw [sq, ← mul_add]
        exact mul_le_mul_of_nonneg_left (bound i hi hp) hp.le
    _ ≤ _ := by
      rw [sum_add_distrib, ← sum_mul]
      linarith [mul_le_mul_of_nonneg_right mass (mul_nonneg hd hu)]

theorem cubeGap (R D b c : ℝ) (hd : 0 ≤ D) (hb : 0 ≤ b)
    (lo : c ≤ R) (small : b ≤ c/2) (budget : R^2 ≤ 2*D*R + b^2) :
    c/4 ≤ D := by
  have h := energyRoot R (2*D) b (by linarith) hb (by linarith)
  linarith

/- The exterior segment argument in §19, with arbitrary nonnegative quadrature
   weights. The lower floors and the positive overlap are hypotheses. -/
theorem exteriorPoint (a b t m : ℝ) (ht : 0 ≤ t) (hm : 0 ≤ m)
    (ha : -t ≤ a) (hb : -(m*t) ≤ b) :
    2*m*max (a*b) 0 ≤ 2*m*(a*b) + (if |a| ≤ t then a^2 else 0) +
      m^2*b^2 + 2*m^2*a^2 := by
  have h1 := mul_nonneg (sq_nonneg m) (sq_nonneg a)
  have h2 := mul_nonneg (sq_nonneg m) (sq_nonneg b)
  rcases le_total 0 (a*b) with hp | hp
  · rw [max_eq_left hp]
    split <;> nlinarith [sq_nonneg a]
  rw [max_eq_right hp]
  split
  · nlinarith [sq_nonneg (a + m*b)]
  · next h =>
      have hta : t ≤ a := by
        by_contra! hl
        exact h (abs_le.mpr ⟨ha, hl.le⟩)
      have h3 : 0 ≤ b + m*a := by linarith [mul_le_mul_of_nonneg_left hta hm]
      nlinarith [mul_nonneg (mul_nonneg hm (ht.trans hta)) h3]

theorem exteriorDiagonal {ι : Type*} (s : Finset ι) (w a b : ι → ℝ) (t m : ℝ)
    (ht : 0 ≤ t) (hm : 0 ≤ m) (hw : ∀ i ∈ s, 0 ≤ w i)
    (ha : ∀ i ∈ s, -t ≤ a i) (hb : ∀ i ∈ s, -(m*t) ≤ b i)
    (na : ∑ i ∈ s, w i * (a i)^2 ≤ 1) (nb : ∑ i ∈ s, w i * (b i)^2 ≤ 1)
    (orth : ∑ i ∈ s, w i * (a i*b i) = 0)
    (peak : 2*m ≤ ∑ i ∈ s, w i * max (a i*b i) 0) :
    m^2 ≤ ∑ i ∈ s, w i * (if |a i| ≤ t then (a i)^2 else 0) := by
  have h : (∑ i ∈ s, 2*m*(w i * max (a i*b i) 0)) ≤
      ∑ i ∈ s, (2*m*(w i * (a i*b i)) + w i*(if |a i| ≤ t then (a i)^2 else 0) +
        m^2*(w i*(b i)^2) + 2*m^2*(w i*(a i)^2)) := by
    apply sum_le_sum
    intro i hi
    linarith [mul_le_mul_of_nonneg_left
      (exteriorPoint _ _ _ _ ht hm (ha i hi) (hb i hi)) (hw i hi)]
  simp only [sum_add_distrib, ← mul_sum, orth, mul_zero, zero_add] at h
  linarith [mul_le_mul_of_nonneg_left peak (show 0 ≤ 2*m by linarith),
    mul_le_mul_of_nonneg_left na (sq_nonneg m), mul_le_mul_of_nonneg_left nb (sq_nonneg m)]

theorem blockSquares {ι : Type*} (s : Finset ι) (a d : ι → ℝ) (b : ℝ)
    (ha : ∀ i ∈ s, -d i ≤ a i) (hd : ∀ i ∈ s, 0 ≤ d i)
    (hb : ∀ i ∈ s, |a i| ≤ b) :
    ∑ i ∈ s, (a i)^2 ≤ b*((∑ i ∈ s, a i) + 2*(∑ i ∈ s, d i)) := by
  rw [mul_sum, ← sum_add_distrib, mul_sum]
  apply sum_le_sum
  intro i hi
  have h : |a i| ≤ a i + 2*d i := abs_le.mpr (by constructor <;> linarith [ha i hi, hd i hi])
  rw [← sq_abs, sq]
  exact mul_le_mul (hb i hi) h (abs_nonneg _) ((abs_nonneg _).trans (hb i hi))

theorem tripleRankWidth (n b H Δ l r y : ℝ) (hb : n/2 ≤ b)
    (hl : b*l ≤ y) (hr : y ≤ b*r + 3*H*Δ) (ord : r ≤ l) :
    n*(l-r) ≤ 6*H*Δ := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hb) (sub_nonneg.mpr ord)]

theorem projectedEnergy {ι : Type*} (s : Finset ι) (f D : ι → ℝ) (k E : ℝ)
    (h : ∑ i ∈ s, (f i)^2 * D i ≤ k*(∑ i ∈ s, (f i)^2) + E) :
    (1-2*k)*(∑ i ∈ s, (f i)^2) ≤ (∑ i ∈ s, (f i)^2 * (1-D i)^2) + 2*E := by
  have h' : ∑ i ∈ s, ((f i)^2 - 2*((f i)^2 * D i)) ≤
      ∑ i ∈ s, (f i)^2 * (1-D i)^2 := by
    apply sum_le_sum
    intro i _
    nlinarith [sq_nonneg (f i * D i)]
  rw [sum_sub_distrib, ← mul_sum] at h'
  linarith

/- §29: two rational slopes in the same interval. The final integrality
   step is separate so the interval estimates can use real bounds. -/
theorem slopeDetBound (b c r s p q L K T : ℝ)
    (hs : 0 ≤ s) (hst : s ≤ T) (hq : 0 ≤ q) (hqt : q ≤ T)
    (hr : |r*b-s*c| ≤ L) (hp : |p*b-q*c| ≤ K) :
    |(r*q-p*s)*b| ≤ T*(L+K) := by
  have hL := (abs_nonneg _).trans hr
  have hK := (abs_nonneg _).trans hp
  rw [abs_le] at hr hp ⊢
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left hr.1 hq, mul_le_mul_of_nonneg_left hp.2 hs,
      mul_le_mul_of_nonneg_right hqt hL, mul_le_mul_of_nonneg_right hst hK]
  · nlinarith [mul_le_mul_of_nonneg_left hr.2 hq, mul_le_mul_of_nonneg_left hp.1 hs,
      mul_le_mul_of_nonneg_right hqt hL, mul_le_mul_of_nonneg_right hst hK]

theorem slopeDetZero (r s p q : ℤ) (b : ℝ) (hb : 0 < b)
    (h : |((r*q-p*s : ℤ) : ℝ)*b| < b) : r*q = p*s := by
  rw [abs_mul, abs_of_pos hb] at h
  have h' : |((r*q-p*s : ℤ) : ℝ)| < 1 := by
    exact (mul_lt_mul_iff_left₀ hb).mp (by simpa only [one_mul] using h)
  have hi : |r*q-p*s| < (1:ℤ) := by exact_mod_cast h'
  rw [abs_lt] at hi
  omega

theorem localCap (x u d b : ℝ) (h : b ≤ u*(x+2*d)) :
    b-x^2 ≤ u^2/4+2*u*d := by
  nlinarith [sq_nonneg (x-u/2)]

theorem coverSecondMoment {ι : Type*} (s : Finset ι) (f : ι → ℝ) :
    (∑ i ∈ s, f i)^2 ≤ (s.card : ℝ) * ∑ i ∈ s, (f i)^2 := by
  have h : 0 ≤ ∑ i ∈ s, ∑ j ∈ s, (f i - f j)^2 :=
    sum_nonneg fun _ _ => sum_nonneg fun _ _ => sq_nonneg _
  simp only [sub_sq, sum_add_distrib, sum_sub_distrib, sum_const, nsmul_eq_mul,
    ← mul_sum, ← sum_mul] at h
  nlinarith

/- §31: pointwise and aggregate estimates are available on different parts. -/
theorem bandSquareBudget {ι : Type*} (s : Finset ι) (b e : ι → ℝ) (m : ℝ)
    (hb : ∀ i ∈ s, 0 ≤ b i) (h1 : ∀ i ∈ s, b i ≤ 1)
    (he : ∀ i ∈ s, e i ≤ b i) (hm : ∀ i ∈ s, e i ≤ m) :
    ∑ i ∈ s, (b i)^2 ≤ m*(∑ i ∈ s, b i) + ∑ i ∈ s, (b i - e i) := by
  rw [mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i hi
  nlinarith [mul_le_mul_of_nonneg_right (hm i hi) (hb i hi),
    mul_nonneg (sub_nonneg.mpr (h1 i hi)) (sub_nonneg.mpr (he i hi))]

theorem primeCountVariance {ι : Type*} (s : Finset ι) (v : ι → ℝ) (l u : ℝ)
    (hl : 0 ≤ l) (h1 : s.card*l-u ≤ ∑ i ∈ s, v i)
    (h2 : ∑ i ∈ s, (v i)^2 ≤ s.card*(l+l^2)) :
    ∑ i ∈ s, (v i-l)^2 ≤ s.card*l+2*l*u := by
  simp only [sub_sq, sum_add_distrib, sum_sub_distrib, sum_const, nsmul_eq_mul,
    ← sum_mul, ← mul_sum]
  nlinarith [mul_le_mul_of_nonneg_left h1 hl]

theorem weightExponent : (11/9 : ℝ)^2 < 2 ∧
    (11/9 : ℝ)^2 - 1 + (2*(9/11) - 2) + ((9/11)^2 - 1) < -(1/5) := by
  constructor <;> norm_num

def window (S : ℕ → ℤ) (i r : ℕ) := S (i+r) - S i

theorem incrementExchange (S : ℕ → ℤ) (j s u : ℕ) :
    window S (j+u) s - window S j s = window S (j+s) u - window S j u := by
  unfold window
  rw [Nat.add_right_comm j u s]
  ring

theorem incrementSeparation (S : ℕ → ℤ) (j s u h : ℕ)
    (step : ∀ i < h, (u : ℤ) ≤ window S (j+s+i+u) 1 - window S (j+s+i) 1) :
    (h : ℤ)*u ≤ (window S (j+u) (s+h) - window S j (s+h)) -
      (window S (j+u) s - window S j s) := by
  induction h with
  | zero => simp
  | succ h ih =>
    have prev := ih (fun i hi => step i (Nat.lt_succ_of_lt hi))
    have last := step h (Nat.lt_succ_self h)
    unfold window at prev last ⊢
    rw [Nat.cast_succ]
    simp only [Nat.add_assoc, Nat.add_left_comm, Nat.add_comm]
      at prev last ⊢
    linarith

/- §36. Only steps whose indices are below m are assumed increasing.
   No assumption is made about any extension of the finite prefix list. -/
theorem windowStepGap (S : ℕ → ℤ) (m : ℕ)
    (inc : ∀ a, a+1 < m → window S a 1 < window S (a+1) 1)
    (a u : ℕ) (ha : a+u < m) : (u : ℤ) ≤ window S (a+u) 1 - window S a 1 := by
  induction u with
  | zero => simp
  | succ u ih =>
    have prev := ih (by omega)
    have last := inc (a+u) (by omega)
    change ((u+1 : ℕ) : ℤ) ≤ window S (a+u+1) 1 - window S a 1
    omega

theorem rowKeyUnique (S : ℕ → ℤ) (m : ℕ)
    (inc : ∀ a, a+1 < m → window S a 1 < window S (a+1) 1)
    (unique : ∀ i r i' r', 0 < r → 0 < r' → i+r ≤ m → i'+r' ≤ m →
      window S i r = window S i' r' → i = i' ∧ r = r')
    (i r s i' r' s' j u : ℕ) (hu : 0 < u) (hr : 0 < r) (hr' : 0 < r')
    (hi : i+r ≤ m) (hi' : i'+r' ≤ m) (hj : j+u+s ≤ m) (hj' : j+u+s' ≤ m)
    (hk : window S j s - window S i r = window S j s' - window S i' r')
    (hl : window S (j+u) s - window S i r = window S (j+u) s' - window S i' r') :
    i = i' ∧ r = r' ∧ s = s' := by
  have strict : ∀ a b : ℕ, a < b → j+u+b ≤ m →
      window S (j+u) a - window S j a < window S (j+u) b - window S j b := by
    intro a b hab hb
    have h := incrementSeparation S j a u (b-a) (fun t ht =>
      windowStepGap S m inc (j+a+t) u (by omega))
    rw [Nat.add_sub_of_le hab.le] at h
    have pos : (0 : ℤ) < ((b-a : ℕ) : ℤ) * u := mul_pos (by omega) (by omega)
    omega
  have eq : s = s' := by
    rcases lt_trichotomy s s' with h | h | h
    · have := strict s s' h hj'
      omega
    · exact h
    · have := strict s' s h hj
      omega
  subst s'
  have h := unique i r i' r' hr hr' hi hi' (by omega)
  exact ⟨h.1, h.2, rfl⟩

theorem rowCount {ι : Type*} (rows : Finset ι) (hits : ι → ℝ) (a b c : ℝ)
    (ha : (rows.card : ℝ) ≤ a) (ha0 : 0 ≤ a) (hc : 0 ≤ c) (hab : a*b ≤ c^2)
    (pairs : ∑ i ∈ rows, (hits i)^2 ≤ (∑ i ∈ rows, hits i) + b) :
    ∑ i ∈ rows, hits i ≤ a+c := by
  apply energyRoot _ _ _ ha0 hc
  have h := coverSecondMoment rows hits
  have nonneg : 0 ≤ ∑ i ∈ rows, (hits i)^2 := sum_nonneg fun _ _ => sq_nonneg _
  nlinarith [mul_le_mul_of_nonneg_right ha nonneg, mul_le_mul_of_nonneg_left pairs ha0]

theorem bandTail {ι : Type*} (s : Finset ι) (b : ι → ℝ) (t budget : ℝ)
    (high : ∀ i ∈ s, t ≤ b i)
    (bound : ∑ i ∈ s, b i ≤ budget + t/2*s.card) :
    ∑ i ∈ s, b i ≤ 2*budget := by
  have h : ∑ _i ∈ s, t ≤ ∑ i ∈ s, b i := sum_le_sum high
  rw [sum_const, nsmul_eq_mul] at h
  nlinarith

/- §41: the closed boundary is retained even when the two intervals touch. -/
def overlap (x a y b : ℝ) := max 0 (min (x+a) (y+b) - max (x-a) (y-b))

theorem overlapExpand (x a y b δ : ℝ) :
    overlap x (a+δ) y (b+δ) =
    max 0 (min (x+a) (y+b) - max (x-a) (y-b) + 2*δ) := by
  unfold overlap
  rw [← add_assoc x a δ, ← add_assoc y b δ, min_add_add_right,
    ← sub_sub x a δ, ← sub_sub y b δ, max_sub_sub_right]
  congr 1
  ring

theorem overlapClosed (x a y b δ : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hd : 0 ≤ δ) (h : |x-y| ≤ a+b) :
    overlap x (a+δ) y (b+δ) - overlap x a y b = 2*δ := by
  rw [abs_le] at h
  have hs : 0 ≤ min (x+a) (y+b) - max (x-a) (y-b) := by
    apply sub_nonneg.mpr
    exact max_le (le_min (by linarith) (by linarith)) (le_min (by linarith) (by linarith))
  rw [overlapExpand, overlap, max_eq_right (by linarith :
    0 ≤ min (x+a) (y+b) - max (x-a) (y-b) + 2*δ), max_eq_right hs]
  ring

theorem overlapOutside (x a y b δ : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (h : a+b < |x-y|) :
    overlap x (a+δ) y (b+δ) - overlap x a y b = max 0 (a+b+2*δ-|x-y|) := by
  rw [overlapExpand, overlap]
  have hs : min (x+a) (y+b) - max (x-a) (y-b) = a+b-|x-y| := by
    rcases lt_abs.mp h with h' | h'
    · rw [min_eq_right (by linarith : y+b ≤ x+a), max_eq_left (by linarith : y-b ≤ x-a),
        abs_of_nonneg (by linarith [abs_nonneg (x-y)] : 0 ≤ x-y)]
      ring
    · rw [min_eq_left (by linarith : x+a ≤ y+b), max_eq_right (by linarith : x-a ≤ y-b),
        abs_of_nonpos (by linarith [abs_nonneg (x-y)] : x-y ≤ 0)]
      ring
  rw [hs, max_eq_left (sub_nonpos.mpr h.le), sub_zero]
  congr 1
  ring

/- §44: combine the local sum with the cubic moment of cell maxima. -/
theorem clusterFourth {ι : Type*} (s : Finset ι) (f : ι → ℝ) (m b : ℝ)
    (hm : 0 ≤ m) (hf : ∀ i ∈ s, 0 ≤ f i ∧ f i ≤ m) (h : ∑ i ∈ s, f i ≤ b) :
    ∑ i ∈ s, (f i)^4 ≤ m^3*b := by
  refine le_trans ?_ (mul_le_mul_of_nonneg_left h (pow_nonneg hm 3))
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [show (4 : ℕ) = 3+1 by rfl, pow_succ]
  exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (hf i hi).1 (hf i hi).2 3) (hf i hi).1

/- §45: weighted fourth moment, with the mass of a single cell capped by t. -/
theorem cellFourth {ι : Type*} (s : Finset ι) (p f : ι → ℝ) (t : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i ∧ p i ≤ t) (mass : ∑ i ∈ s, p i ≤ 1) :
    (∑ i ∈ s, p i*f i)^4 ≤ t * ∑ i ∈ s, (f i)^4 := by
  have cs : ∀ g : ι → ℝ, (∑ i ∈ s, p i*g i)^2 ≤ ∑ i ∈ s, p i*(g i)^2 := by
    intro g
    let a := ∑ i ∈ s, p i*g i
    have h : 0 ≤ ∑ i ∈ s, (p i*(g i)^2 - 2*a*(p i*g i) + a^2*p i) := by
      apply sum_nonneg
      intro i hi
      nlinarith [mul_nonneg (hp i hi).1 (sq_nonneg (g i-a))]
    rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum] at h
    change a^2 ≤ _
    nlinarith [mul_le_mul_of_nonneg_left mass (sq_nonneg a)]
  have h := pow_le_pow_left₀ (sq_nonneg _) (cs f) 2
  have h' := cs (fun i => (f i)^2)
  simp only [← pow_mul] at h h'
  refine le_trans (le_trans h h') ?_
  rw [mul_sum]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hp i hi).2 (by
    change 0 ≤ (f i)^(2*2)
    rw [pow_mul]
    exact sq_nonneg _)

/- §46: the two directed comparisons retain equality. -/
theorem boxCompare (x y b : ℤ) (hb : 0 ≤ b) :
    (if |x-y| ≤ b then (1 : ℤ) else 0) =
      (if 0 ≤ b+x-y then 1 else 0) + (if 0 ≤ b-x+y then 1 else 0) - 1 := by
  simp only [abs_le]
  split_ifs <;> omega

theorem boxRange (x y b w : ℤ) (hb : 0 ≤ b) (hw : b ≤ w)
    (h : |x-y| < 2*w) : |b+x-y| < 4*w ∧ |b-x+y| < 4*w := by
  simp only [abs_lt] at h ⊢
  omega

/- §§47–48: a common test direction, with weights on disjoint pieces. -/
theorem phasePieces {ι : Type*} (s : Finset ι) (z w : ι → ℝ) (a : ℝ)
    (ha : 0 ≤ a) (hz : ∑ i ∈ s, (z i)^2 ≤ a)
    (hw : ∑ i ∈ s, (w i)^2 ≤ 1+a) :
    (∑ i ∈ s, z i * w i)^2 ≤ a*(1+a) := by
  refine (sum_mul_sq_le_sq_mul_sq s z w).trans ?_
  exact mul_le_mul hz hw (sum_nonneg fun i _ => sq_nonneg _) ha

theorem cornerEdge (a b c d s : ℝ) :
    a*b*c*d - s^4 = (a-s)*b*c*d + s*(b-s)*c*d + s^2*(c-s)*d + s^3*(d-s) := by
  ring

/- §49: starts l = i-t, for 0 ≤ t < ceil(q/2), cover the short pair. -/
theorem slidingCover (i j q m t : ℕ) (hij : i ≤ j) (hlen : 2*(j-i) ≤ q)
    (hleft : q ≤ i) (hright : i+q ≤ m) (ht : 2*t < q) :
    i-t ≤ i ∧ j < i-t+q ∧ i-t+q ≤ m ∧ i-(i-t) = t := by
  omega

theorem phaseLoss (y e a b : ℝ) (he : 0 ≤ e) (hb : 0 ≤ b)
    (hy : 0 ≤ y) (ha : b*(max (y-e) 0)^2 ≤ a) : b*y^2 ≤ 2*a + 2*b*e^2 := by
  have h : y^2 ≤ 2*(max (y-e) 0)^2+2*e^2 := by
    rcases le_total (y-e) 0 with h | h
    · rw [max_eq_right h]
      nlinarith [sq_le_sq' (show -e ≤ y by linarith) (show y ≤ e by linarith)]
    · rw [max_eq_left h]
      nlinarith [sq_nonneg (y-2*e)]
  nlinarith [mul_le_mul_of_nonneg_left h hb]

/- §50: an arbitrary shifted band, retaining the uniform coefficient error. -/
theorem residualBand {ι : Type*} (s : Finset ι) (w r v : ι → ℝ) (d : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∀ i ∈ s, |r i-v i| ≤ d) :
    ∑ i ∈ s, w i*(r i)^2 ≤ 2*(∑ i ∈ s, w i*(v i)^2) + 2*d^2*(∑ i ∈ s, w i) := by
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i hi
  have h' := abs_le.mp (h i hi)
  have h'' : (r i)^2 ≤ 2*(v i)^2 + 2*d^2 := by
    nlinarith [sq_nonneg (r i-2*v i), sq_le_sq' h'.1 h'.2]
  nlinarith [mul_le_mul_of_nonneg_left h'' (hw i hi)]

/- §§52–53: pair the error at x with the input at y. -/
theorem kernelCross (a b u v w : ℝ) (hw : 0 ≤ w) :
    2*w*(a*u)*(b*v) ≤ w*((a*v)^2 + (b*u)^2) := by
  nlinarith [mul_nonneg hw (sq_nonneg (a*v-b*u))]

/- §§54–55: extend the middle window at either end. -/
theorem extendBoth (S : ℕ → ℤ) (i r : ℕ) :
    window S i (r+1) = window S (i+1) r + window S i 1 ∧
    window S (i+1) (r+1) = window S (i+1) r + window S (i+1+r) 1 := by
  unfold window
  rw [show i+(r+1) = i+1+r by omega, show i+1+(r+1) = i+1+r+1 by omega]
  constructor <;> ring

theorem extensionGap (S : ℕ → ℤ) (m i r : ℕ)
    (inc : ∀ a, a+1 < m → window S a 1 < window S (a+1) 1)
    (h : i+1+r < m) :
    (r : ℤ)+1 ≤ window S (i+1) (r+1) - window S i (r+1) := by
  have hs := windowStepGap S m inc i (1+r) (by omega)
  rw [← Nat.add_assoc] at hs
  obtain ⟨hl, hr⟩ := extendBoth S i r
  omega

/- §56: the later window has the larger steps. -/
theorem lengthGap (u v a g q x y : ℝ) (hx : x ≤ u*a)
    (hy : v*(a+g) ≤ y) (close : y-x ≤ q) :
    v*g-q ≤ (u-v)*a := by
  linarith

theorem deleteEnds (x y a b q g : ℤ) (close : |x-y| ≤ q) (gap : g ≤ b-a) :
    g-q ≤ |(x-a)-(y-b)| := by
  have h := le_abs_self ((x-a)-(y-b))
  rw [abs_le] at close
  omega

/- §§57–58: a bound on each step controls the whole trajectory. -/
theorem windowAdvance (S : ℕ → ℤ) (b r t : ℕ) :
    window S (b+(t+1)) r - window S (b+t) r =
      window S (b+t+r) 1 - window S (b+t) 1 := by
  rw [← Nat.add_assoc, incrementExchange]

theorem driftSum (k : ℕ → ℤ) (v : ℤ) (t : ℕ)
    (h : ∀ i < t, |k (i+1)-k i| ≤ v) :
    |k t-k 0| ≤ (t : ℤ)*v := by
  induction t with
  | zero => simp
  | succ t ih =>
    have h₁ := abs_le.mp (ih (fun i hi => h i (by omega)))
    have h₂ := abs_le.mp (h t (by omega))
    rw [abs_le, Nat.cast_succ, add_mul, one_mul]
    omega

theorem endpointDrift (d e x y u v a b : ℤ) (h : |d-e| ≤ b)
    (hx : 0 ≤ x ∧ x ≤ a) (hy : 0 ≤ y ∧ y ≤ a)
    (hu : 0 ≤ u ∧ u ≤ a) (hv : 0 ≤ v ∧ v ≤ a) :
    |(d+x-y)-(e+u-v)| ≤ b+2*a := by
  rw [abs_le] at h ⊢
  omega

/- §59: equality persists even for different lengths. -/
theorem constantGap (S : ℕ → ℤ) (b d r s t : ℕ) (k : ℤ)
    (init : window S d s - window S b r = k)
    (h : ∀ i < t, window S (d+i+s) 1 - window S (d+i) 1 =
      window S (b+i+r) 1 - window S (b+i) 1) :
    window S (d+t) s - window S (b+t) r = k := by
  induction t with
  | zero => simpa using init
  | succ t ih =>
    have hp := ih (fun i hi => h i (by omega))
    have hstep := h t (by omega)
    have hd := windowAdvance S d s t
    have hb := windowAdvance S b r t
    omega

theorem countResidues (w m : ℤ) (hw : |w| ≤ 3) (hm : |m| ≤ 1)
    (h₁ : 10 ∣ w) (h₂ : 4 ∣ 2*m) : w = 0 ∧ m = 0 := by
  rw [abs_le] at hw hm
  omega

/- §60: compare two partner windows at the same start j. -/
theorem partnerCurvature (S : ℕ → ℤ) (m j s u H : ℕ)
    (inc : ∀ a, a+1 < m → window S a 1 < window S (a+1) 1)
    (bound : j+s+u+H ≤ m) (p₀ p₁ p₂ p₃ z₁ z₂ E : ℤ)
    (h₀ : |window S j s - p₀ - z₂| ≤ E)
    (h₁ : |window S (j+H) s - p₁ - z₂| ≤ E)
    (h₂ : |window S j (s+u) - p₂ - z₁| ≤ E)
    (h₃ : |window S (j+H) (s+u) - p₃ - z₁| ≤ E) :
    (H : ℤ)*u - 4*E ≤ (p₃-p₂) - (p₁-p₀) := by
  have step := incrementSeparation S j s H u (fun i hi =>
    windowStepGap S m inc (j+s+i) H (by omega))
  rw [mul_comm] at step
  simp only [abs_le] at h₀ h₁ h₂ h₃
  omega

/- §§61–63. Finite sums evaluated at two different shifts. -/
def slide (f : ℕ → ℝ) (n t : ℕ) := ∑ i ∈ range n, f (t+i)

theorem slideSplit (f : ℕ → ℝ) (n k t : ℕ) :
    slide f (n+k) t = slide f n t + slide f k (t+n) := by
  unfold slide
  rw [sum_range_add]
  simp only [Nat.add_assoc]

theorem slideExchange (f : ℕ → ℝ) (n k t : ℕ) :
    slide f n (t+k) - slide f n t = slide f k (t+n) - slide f k t := by
  have h := slideSplit f n k t
  rw [Nat.add_comm n k, slideSplit] at h
  linarith

theorem slideDelta (f : ℕ → ℝ) (n k t : ℕ) :
    slide (fun x => f (x+k) - f x) n t = slide f k (t+n) - slide f k t := by
  rw [← slideExchange]
  unfold slide
  rw [sum_sub_distrib]
  simp only [Nat.add_right_comm t k]

theorem smoothDirection (f : ℕ → ℝ) (h g v t : ℕ)
    (shift : slide f h (t+v) = slide f g t) :
    slide (slide f h) v (t+1) - slide (slide f h) v t = slide f g t - slide f h t := by
  rw [slideExchange]
  simpa [slide, sum_range_one] using congrArg (fun x => x - slide f h t) shift

theorem twoSlideError (f : ℕ → ℝ) (s v w u g : ℕ) (E : ℝ)
    (one : ∀ t < s, |slide f (w+u) (t+v) - slide f g t| ≤ E)
    (two : ∀ t < v, |slide f w (t+s) - slide f (w+u) t| ≤ E) :
    |(∑ t ∈ range s, (slide f g t - slide f (w+u) t)) -
      ∑ t ∈ range v, slide f u (t+s+w)| ≤ ((s : ℝ)+v)*E := by
  have bound (n : ℕ) (a : ℕ → ℝ) (ha : ∀ t < n, |a t| ≤ E) :
      |∑ t ∈ range n, a t| ≤ (n : ℝ)*E := by
    induction n with
    | zero => simp
    | succ n ih =>
      rw [sum_range_succ, Nat.cast_succ]
      have hp := abs_le.mp (ih (fun i hi => ha i (by omega)))
      have hn := abs_le.mp (ha n (by omega))
      rw [abs_le]
      constructor <;> linarith
  have h₁ := abs_le.mp (bound s _ one)
  have h₂ := abs_le.mp (bound v _ two)
  have eq := slideExchange (slide f (w+u)) s v 0
  simp only [slide, zero_add, Nat.add_comm v _, Nat.add_comm s _] at eq
  have split : (∑ t ∈ range v, slide f (w+u) (t+s)) =
      (∑ t ∈ range v, slide f w (t+s)) + ∑ t ∈ range v, slide f u (t+s+w) := by
    simp only [slideSplit, sum_add_distrib]
  simp only [sum_sub_distrib] at h₁ h₂ ⊢
  simp only [slide] at h₁ h₂ split ⊢
  rw [abs_le]
  constructor <;> linarith

/- §65. The two shorter windows and the cost of expanding about fixed centers. -/
theorem shortPair (S : ℕ → ℤ) (d s w u t : ℕ) :
    window S (d+(w+u)+t) s - window S (d+t) (s+u) =
      window S (d+(s+u)+t) w - window S (d+t) (w+u) := by
  unfold window
  simp only [Nat.add_left_comm, Nat.add_comm]
  ring

theorem centerGrowth (S : ℕ → ℤ) (m d s w u : ℕ)
    (inc : ∀ a, a+1 < m → window S a 1 < window S (a+1) 1)
    (bound : d+(s+u)+w+2 ≤ m) :
    (2 : ℤ)*s+u ≤ (window S (d+(s+u)) (w+2) - window S d (w+u+2)) -
      (window S (d+(s+u)+1) w - window S (d+1) (w+u)) := by
  have left := windowStepGap S m inc d (s+u) (by omega)
  have right := windowStepGap S m inc (d+1+(w+u)) s (by omega)
  unfold window at left right ⊢
  simp only [Nat.add_assoc, Nat.add_left_comm, Nat.add_comm] at left right ⊢
  rw [show (1 : ℕ)+1 = 2 by rfl] at right
  omega

/- §§66–70. An increment word is the sequence of first differences of
   the moving window. The hypotheses below are local to the finite list. -/
def stepDiff (A : ℕ → ℤ) (i h : ℕ) := A (i+h) - A i

theorem twinMatches (A : ℕ → ℤ) (d e h w p L : ℕ)
    (h₁ : ∀ t < L, stepDiff A (d+t) h = stepDiff A (e+t) w)
    (h₂ : ∀ t < L, stepDiff A (d+t) h = stepDiff A (e+p+t) w)
    (t : ℕ) (ht : t+p < L) :
    stepDiff A (d+t+p) h = stepDiff A (d+t) h := by
  rw [Nat.add_assoc, h₁ (t+p) ht, h₂ t (by omega), show e+(t+p) = e+p+t by omega]

theorem periodSubtract (A : ℕ → ℤ) (d h k p : ℕ)
    (h₁ : stepDiff A (d+p) h = stepDiff A d h)
    (h₂ : stepDiff A (d+p) (h+k) = stepDiff A d (h+k)) :
    stepDiff A (d+h+p) k = stepDiff A (d+h) k := by
  unfold stepDiff at *
  rw [show d+p+(h+k) = d+h+p+k by omega, ← Nat.add_assoc] at h₂
  rw [show d+p+h = d+h+p by omega] at h₁
  omega

theorem periodTile (A : ℕ → ℤ) (x k p a b : ℕ)
    (hh : ∀ i < a, ∀ j < b,
      stepDiff A (x+i*k+j*p+p) k = stepDiff A (x+i*k+j*p) k) :
    stepDiff A (x+b*p) (a*k) = stepDiff A x (a*k) := by
  induction a with
  | zero => simp [stepDiff]
  | succ a ih =>
    have prev := ih (fun i hi => hh i (by omega))
    have last : ∀ v ≤ b, stepDiff A (x+a*k+v*p) k = stepDiff A (x+a*k) k := by
      intro v
      induction v with
      | zero => simp
      | succ v hv =>
        intro h
        rw [Nat.succ_mul, ← Nat.add_assoc, hh a (by omega) v (by omega), hv (by omega)]
    have endStep := last b le_rfl
    unfold stepDiff at prev endStep ⊢
    rw [Nat.succ_mul, ← Nat.add_assoc, ← Nat.add_assoc x (a*k) k]
    rw [show x+a*k+b*p = x+b*p+a*k by omega] at endStep
    omega

theorem blockSecond (S : ℕ → ℤ) (x r l : ℕ)
    (h : ∀ i < l, stepDiff (fun y => window S y 1) (x+i+r) r =
      stepDiff (fun y => window S y 1) (x+i) r) :
    window S (x+r+r) l - window S (x+r) l = window S (x+r) l - window S x l := by
  induction l with
  | zero => simp [window]
  | succ l ih =>
    have prev := ih (fun i hi => h i (by omega))
    have last := h l (by omega)
    unfold stepDiff at last
    simp only [window, Nat.add_assoc, Nat.add_left_comm, Nat.add_comm] at prev last ⊢
    omega

theorem oddExpansion (S : ℕ → ℤ) (x r q : ℕ)
    (center : ℤ) (base : window S (x+q*r) r = center)
    (symm : ∀ i < q, window S (x+i*r) r + window S (x+(2*q-i)*r) r = 2*center) :
    window S x ((2*q+1)*r) = (2*(q : ℤ)+1)*center := by
  induction q generalizing x with
  | zero => simpa using base
  | succ q ih =>
    have outer := symm 0 (Nat.succ_pos q)
    have inner := ih (x+r) (by rw [Nat.succ_mul] at base; convert base using 2; omega)
      (by
        intro i hi
        have pair := symm (i+1) (by omega)
        rw [show 2*(q+1)-(i+1) = (2*q-i)+1 by omega, Nat.succ_mul, Nat.succ_mul] at pair
        rw [show x+r+i*r = x+(i*r+r) by omega,
            show x+r+(2*q-i)*r = x+((2*q-i)*r+r) by omega]
        exact pair)
    simp only [Nat.zero_mul, Nat.add_zero, Nat.sub_zero] at outer
    rw [show 2*(q+1) = (2*q+1)+1 by omega, Nat.succ_mul] at outer
    rw [show 2*(q+1)+1 = ((2*q+1)+1)+1 by omega, Nat.succ_mul, Nat.succ_mul, Nat.cast_succ]
    unfold window at inner outer ⊢
    rw [show x+r+(2*q+1)*r = x+((2*q+1)*r+r) by omega] at inner
    rw [← Nat.add_assoc x ((2*q+1)*r+r) r]
    linarith

theorem oddQuotient (S : ℕ → ℤ) (m r i j x y a b : ℕ) (q : ℤ)
    (hr : 0 < r)
    (unique : ∀ i j s t, 0 < s → 0 < t → i+s ≤ m → j+t ≤ m →
      window S i s = window S j t → i = j ∧ s = t)
    (hi : i+r ≤ m) (hj : j+r ≤ m)
    (hx : x+(2*b+1)*r ≤ m) (hy : y+(2*a+1)*r ≤ m)
    (qi : window S i r = (2*(a : ℤ)+1)*q) (qj : window S j r = (2*(b : ℤ)+1)*q)
    (cx : window S x ((2*b+1)*r) = (2*(b : ℤ)+1)*window S i r)
    (cy : window S y ((2*a+1)*r) = (2*(a : ℤ)+1)*window S j r) :
    i = j ∧ a = b := by
  have eq : window S x ((2*b+1)*r) = window S y ((2*a+1)*r) := by
    rw [cx, cy, qi, qj]
    ring
  have lengths := (unique x y _ _ (Nat.mul_pos (by omega) hr)
      (Nat.mul_pos (by omega) hr) hx hy eq).2
  have same := Nat.eq_of_mul_eq_mul_right hr lengths
  have ab : a = b := by omega
  subst b
  exact ⟨(unique i j r r hr hr hi hj (qi.trans qj.symm)).1, rfl⟩

/- §§71–74. Finite form of the estimate on folded cells.  A cell with
   zero supremum is allowed; no division by it is needed. -/
theorem foldedPair (a b u v s t : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hs : 0 ≤ s) (ht : 0 ≤ t)
    (h₁ : a ≤ u*s) (h₂ : b ≤ v*t) :
    2*a*b ≤ u*(b*t) + v*(a*s) := by
  have hab := mul_le_mul h₁ h₂ hb (mul_nonneg hu hs)
  have prod := mul_le_mul_of_nonneg_left hab (mul_nonneg ha hb)
  have sq : (2*a*b)^2 ≤ (u*(b*t)+v*(a*s))^2 := by
    nlinarith only [prod, sq_nonneg (u*(b*t)-v*(a*s))]
  have hp := add_nonneg (mul_nonneg hu (mul_nonneg hb ht))
    (mul_nonneg hv (mul_nonneg ha hs))
  nlinarith

theorem foldedCells {ι : Type*} (s : Finset ι) (a u f : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ a i ∧ 0 ≤ u i ∧ 0 ≤ f i ∧ a i ≤ u i*f i) :
    (∑ i ∈ s, a i)^2 ≤ (∑ i ∈ s, u i)*(∑ i ∈ s, a i*f i) := by
  have pairs : (∑ i ∈ s, ∑ j ∈ s, 2*a i*a j) ≤
      ∑ i ∈ s, ∑ j ∈ s, (u i*(a j*f j)+u j*(a i*f i)) := by
    apply sum_le_sum
    intro i hi
    apply sum_le_sum
    intro j hj
    obtain ⟨ai, ui, fi, bi⟩ := h i hi
    obtain ⟨aj, uj, fj, bj⟩ := h j hj
    exact foldedPair _ _ _ _ _ _ ai aj ui uj fi fj bi bj
  simp only [sum_add_distrib, ← mul_sum, ← sum_mul] at pairs
  nlinarith

theorem matchNonzero (s z a : ℝ) (hs : 0 < s) (hz : 2 < |z|)
    (ha : 1/2 ≤ a) (hb : a ≤ 1) (l : ℤ)
    (matchNear : |z*a-s*l| ≤ 1) : l ≠ 0 ∧ s-1 ≤ |z| := by
  have hpos : 0 ≤ a := by linarith
  have nz : l ≠ 0 := by
    intro eq
    rw [eq, Int.cast_zero, mul_zero, sub_zero, abs_mul, abs_of_nonneg hpos] at matchNear
    nlinarith
  have hl : 1 ≤ |(l : ℝ)| := by
    rcases lt_or_gt_of_ne nz with neg | pos
    · have t : (l : ℝ) ≤ -1 := by exact_mod_cast (show l ≤ -1 by omega)
      linarith [neg_le_abs (l : ℝ)]
    · have t : (1 : ℝ) ≤ l := by exact_mod_cast (show 1 ≤ l by omega)
      linarith [le_abs_self (l : ℝ)]
  have tri := abs_sub (z*a) (z*a-s*l)
  rw [sub_sub_cancel, abs_mul, abs_of_pos hs, abs_mul, abs_of_nonneg hpos] at tri
  exact ⟨nz, by nlinarith [mul_le_mul_of_nonneg_left hb (abs_nonneg z)]⟩

theorem discardedWindow (f g b : ℝ) (hf : 0 ≤ f) (h : f ≤ g+b) :
    f^2 ≤ 2*f*g+b^2 := by
  nlinarith [mul_le_mul_of_nonneg_left h hf, sq_nonneg (f-b)]

theorem localMass (m a e c u v : ℝ) (hc : 0 ≤ c) (hu : 0 ≤ u)
    (hv : 0 ≤ v) (h : a^2 ≤ c*(a*u + v^2)) (hm : m ≤ 2*a+e) :
    m ≤ 2*(c*u+(c+1)*v)+e := by
  have hh : a^2 ≤ a*(c*u)+((c+1)*v)^2 := by
    nlinarith [mul_nonneg (show 0 ≤ (c+1)^2-c by nlinarith) (sq_nonneg v)]
  linarith [energyRoot _ _ _ (mul_nonneg hc hu)
    (mul_nonneg (show 0 ≤ c+1 by linarith) hv) hh]

/- §§76–80. Period separation, integer projections, and recovery of a
   coefficient using a bounded number of operations. -/
theorem hitSeparation (p q u x y : ℝ) (hu : 1 ≤ u) (hp : p+10 ≤ q)
    (hx : |x-u*p| ≤ 4) (hy : |y-u*q| ≤ 4) : x < y := by
  rw [abs_le] at hx hy
  nlinarith [mul_le_mul_of_nonneg_left hp (show 0 ≤ u by linarith)]

theorem hitProjection (x y z b p u t : ℝ) (hu : 0 ≤ u) (ht : u ≤ t)
    (hx : |x-b| ≤ 2) (hy : |y-(b+u*p)| ≤ 2) (hz : |z-(b+t*p)| ≤ 2) :
    |(u-t)*x+t*y-u*z| ≤ 4*t := by
  have l := mul_le_mul_of_nonneg_left (abs_le.mp hx).1 (sub_nonneg.mpr ht)
  have r := mul_le_mul_of_nonneg_left (abs_le.mp hx).2 (sub_nonneg.mpr ht)
  have m₁ := mul_le_mul_of_nonneg_left (abs_le.mp hy).1 (hu.trans ht)
  have m₂ := mul_le_mul_of_nonneg_left (abs_le.mp hy).2 (hu.trans ht)
  have m₃ := mul_le_mul_of_nonneg_left (abs_le.mp hz).1 hu
  have m₄ := mul_le_mul_of_nonneg_left (abs_le.mp hz).2 hu
  rw [abs_le]
  constructor <;> linarith

theorem pathProjection (x y x' y' r : ℝ) :
    (y'+r*x)-(y'+r*x')+(y+r*x') = y+r*x := by ring

theorem triangleCard (D V L R : Finset ℝ) (a b : ℝ → ℝ)
    (repr : ∀ d ∈ D, a d - b d = d)
    (left : ∀ d ∈ D, ∀ v ∈ V, a d - v ∈ L)
    (right : ∀ d ∈ D, ∀ v ∈ V, v - b d ∈ R) :
    D.card * V.card ≤ L.card * R.card := by
  rw [← card_product, ← card_product]
  apply card_le_card_of_injOn (fun p : ℝ × ℝ => (a p.1-p.2,p.2-b p.1))
  · intro p hp
    have h := mem_product.mp hp
    exact mem_product.mpr ⟨left _ h.1 _ h.2, right _ h.1 _ h.2⟩
  · intro p hp q hq eq
    have h₁ : a p.1-p.2 = a q.1-q.2 := congrArg Prod.fst eq
    have h₂ : p.2-b p.1 = q.2-b q.1 := congrArg Prod.snd eq
    have h : p.1 = q.1 := by
      linarith [repr _ (mem_product.mp hp).1, repr _ (mem_product.mp hq).1]
    rw [h] at h₁
    exact Prod.ext h (by linarith)

theorem projectionRatio (a c z : ℝ) (ha : a = z-1) (hc : c*(1+z) = -1) :
    a = c*(-a^2-2*a) := by
  subst a
  linarith [congrArg (fun y : ℝ => (z-1)*y) hc]

theorem recoverScale (a b h p q : ℝ) (ha : p = -a^2-2*a)
    (hb : q = -b^2-2*b) (hh : h*b = a) :
    p-h^2*q = 2*(h-1)*a := by
  rw [ha, hb, ← hh]
  ring

/- §§81–85. Squared positive part on a finite spectral decomposition,
   truncation, and aggregation over arbitrarily chosen frequencies. -/
theorem excessTangent (x y : ℝ) :
    2 * max x 0 * y - (max x 0)^2 ≤ (max y 0)^2 := by
  have h := mul_le_mul_of_nonneg_left (le_max_left y 0) (le_max_right x 0)
  nlinarith only [h, sq_nonneg (max y 0 - max x 0)]

theorem spectralExcess {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (w : ι → κ → ℝ) (x : ι → ℝ) (y : κ → ℝ)
    (hw : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ w i j)
    (row : ∀ i ∈ s, ∑ j ∈ t, w i j = 1)
    (col : ∀ j ∈ t, ∑ i ∈ s, w i j ≤ 1)
    (h : ∀ i ∈ s, x i ≤ ∑ j ∈ t, w i j * y j) :
    ∑ i ∈ s, (max (x i) 0)^2 ≤ ∑ j ∈ t, (max (y j) 0)^2 := by
  calc
    _ ≤ ∑ i ∈ s, ∑ j ∈ t, w i j * (max (y j) 0)^2 := by
      apply sum_le_sum
      intro i hi
      let a := max (x i) 0
      have ha : 0 ≤ a := le_max_right _ _
      have eq : a * x i = a^2 := by
        unfold a
        rcases le_total (x i) 0 with hl | hl
        · rw [max_eq_right hl]; ring
        · rw [max_eq_left hl]; ring
      calc
        _ ≤ 2*a*(∑ j ∈ t, w i j * y j) - a^2 * (∑ j ∈ t, w i j) := by
          rw [row i hi]
          change a^2 ≤ _
          nlinarith only [eq, mul_le_mul_of_nonneg_left (h i hi) ha]
        _ ≤ _ := by
          rw [mul_sum, mul_sum, ← sum_sub_distrib]
          apply sum_le_sum
          intro j hj
          have bound := mul_le_mul_of_nonneg_left (excessTangent (x i) (y j)) (hw i hi j hj)
          unfold a
          linarith only [bound]
    _ ≤ _ := by
      rw [sum_comm]
      apply sum_le_sum
      intro j hj
      rw [← sum_mul]
      simpa only [one_mul] using
        mul_le_mul_of_nonneg_right (col j hj) (sq_nonneg (max (y j) 0))

theorem modeLoss (x d a : ℝ) (hx : 0 ≤ x) (hd : 0 ≤ d) :
    (max (x-a) 0)^2 ≤ 2*(max (x*(1-d)-a) 0)^2 + 2*(x*d)^2 := by
  let t := max (x*(1-d)-a) 0
  have ht : 0 ≤ t := le_max_right _ _
  have hs : max (x-a) 0 ≤ t+x*d := by
    apply max_le
    · have h : x*(1-d)-a ≤ t := le_max_left _ _
      linarith
    · exact add_nonneg ht (mul_nonneg hx hd)
  change _ ≤ 2*t^2 + _
  nlinarith only [sq_le_sq' (show -(t+x*d) ≤ max (x-a) 0 by
    linarith [le_max_right (x-a) (0 : ℝ), mul_nonneg hx hd]) hs, sq_nonneg (t-x*d)]

theorem sampledCap (c a v : ℝ) (h : c ≤ v + 3*a) (hc : 6*a < c) :
    c ≤ 2*v := by linarith

theorem adaptiveMass (h a : ℝ) (hh : 0 ≤ h) :
    h^2 ≤ (max (h-a) 0)^2 + 2*h*a := by
  rcases le_total (h-a) 0 with hl | hl
  · rw [max_eq_right hl]
    nlinarith [mul_nonpos_of_nonneg_of_nonpos hh hl]
  · rw [max_eq_left hl]
    nlinarith [sq_nonneg a]

theorem farDeficit (s k d z near far : ℝ) (hs : 0 ≤ s) (hk : 1-2*d ≤ k)
    (hz : s*k-near-far ≤ z) : s-far ≤ z+2*s*d+near := by
  nlinarith [mul_le_mul_of_nonneg_left hk hs]

theorem exceptionalCard {ι : Type*} (s : Finset ι) (f : ι → ℝ) (e a b : ℝ)
    (h : ∀ i ∈ s, e ≤ (f i)^2) (bound : ∑ i ∈ s, (f i)^2 ≤ a+b*s.card) :
    (e-b)*s.card ≤ a := by
  have le := sum_le_sum h
  rw [sum_const, nsmul_eq_mul] at le
  linarith

/- §§86–90. Centering, subgroup coefficients, and the lower bound on
   the mean obtained from a positive-part bound on squared mass. -/
theorem centeredTrace (v q b e t : ℝ) :
    v^2*(q-b) + 2*v*t + e - v^2*q = e + 2*v*t - b*v^2 := by ring

theorem subgroupSquare (i g r : ℝ) (hi : i^2 = i) (hg : g^2 = g)
    (hig : i*g = i) : (i-r*g)^2 = (1-2*r)*i+r^2*g := by
  calc
    _ = i^2-2*r*(i*g)+r^2*g^2 := by ring
    _ = _ := by rw [hi, hg, hig]; ring

theorem farSign (total near diag r w : ℝ)
    (ht : total = diag+(1-r)^2*w) (hn : near = r*(1-r)*w) :
    diag - (total-near) = (1-r)*(2*r-1)*w := by
  rw [ht, hn]
  ring

theorem cubeSum (q : ℕ) :
    4 * ∑ i ∈ range q, (i : ℝ)^3 = (q : ℝ)^2*((q : ℝ)-1)^2 := by
  induction q with
  | zero => simp
  | succ q ih =>
    rw [sum_range_succ, mul_add, ih, Nat.cast_succ]
    ring

theorem triangularMass (q : ℕ) :
    (q : ℝ)^3 + 2 * ∑ i ∈ range q, (i : ℝ)^3 = ((q : ℝ)^4+(q : ℝ)^2)/2 := by
  linarith only [cubeSum q]

theorem lowerMeanLoss (a x : ℝ) (hx : 0 ≤ x) :
    (max (a-x) 0)^2 ≤ max (a^2-x^2) 0 := by
  rcases le_total (a-x) 0 with hl | hl
  · rw [max_eq_right hl, zero_pow (by decide : 2 ≠ 0)]
    exact le_max_right _ _
  · rw [max_eq_left hl]
    exact le_trans (by nlinarith [mul_nonneg hx hl] : (a-x)^2 ≤ a^2-x^2) (le_max_left _ _)

/- §§91–95. Restrictions on simultaneous Gram tests, and the
   three-point bound for the clipped spectrum. -/
theorem differenceBudget {ι : Type*} (s : Finset ι) (t : Finset ℤ)
    (d : ι → ℤ) (f : ℤ → ℝ) (hd : Set.InjOn d s)
    (ht : ∀ i ∈ s, d i ∈ t) :
    ∑ i ∈ s, (f (d i))^2 ≤ ∑ j ∈ t, (f j)^2 := by
  have sub : s.image d ⊆ t := by
    intro j hj
    obtain ⟨i, hi, rfl⟩ := mem_image.mp hj
    exact ht i hi
  calc
    _ = ∑ j ∈ s.image d, (f j)^2 := (sum_image hd).symm
    _ ≤ _ := sum_le_sum_of_subset_of_nonneg sub (fun j _ _ => sq_nonneg (f j))

theorem gramRow {ι : Type*} (s : Finset ι) (A : ι → ι → ℝ) (z : ι → ℝ)
    (b : ℝ) (ha : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ A i j)
    (hs : ∀ i ∈ s, ∀ j ∈ s, A i j = A j i)
    (hb : ∀ i ∈ s, ∑ j ∈ s, A i j ≤ b) :
    ∑ i ∈ s, ∑ j ∈ s, A i j * z i * z j ≤ b * ∑ i ∈ s, (z i)^2 := by
  have row : ∑ i ∈ s, ∑ j ∈ s, A i j * (z i)^2 ≤ b * ∑ i ∈ s, (z i)^2 := by
    rw [mul_sum]
    apply sum_le_sum
    intro i hi
    rw [← sum_mul]
    exact mul_le_mul_of_nonneg_right (hb i hi) (sq_nonneg _)
  have col : ∑ i ∈ s, ∑ j ∈ s, A i j * (z j)^2 ≤ b * ∑ i ∈ s, (z i)^2 := by
    rw [sum_comm]
    refine le_trans (le_of_eq ?_) row
    refine sum_congr rfl fun j hj => sum_congr rfl fun i hi => ?_
    rw [hs i hi j hj]
  apply le_of_mul_le_mul_left _ (show (0 : ℝ) < 2 by norm_num)
  refine le_trans ?_ (by linarith only [row, col] :
    (∑ i ∈ s, ∑ j ∈ s, A i j * (z i)^2) + (∑ i ∈ s, ∑ j ∈ s, A i j * (z j)^2) ≤ _)
  rw [mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i hi
  rw [mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro j hj
  nlinarith only [mul_nonneg (ha i hi j hj) (sq_nonneg (z i - z j))]

theorem halfKernelLoss (a b x : ℝ) (hab : a = b*x^2) :
    b-a = b*(1-x^2) := by rw [hab]; ring

theorem heightExcess (x h : ℝ) :
    (max (x-h) 0)^2 = x*max (x-h) 0 - h*max (x-h) 0 := by
  rcases le_total (x-h) 0 with hl | hl
  · rw [max_eq_right hl]; ring
  · rw [max_eq_left hl]; ring

theorem threeHeights (x y z h : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (tx : x ≤ h) (ty : y ≤ h) (tz : z ≤ h) :
    x*y+y*z-x*z ≤ h*y := by
  rcases le_total (x+z) h with hl | hl
  · nlinarith only [mul_le_mul_of_nonneg_right hl hy, mul_nonneg hx hz]
  · nlinarith only [mul_nonneg (sub_nonneg.mpr ty) (sub_nonneg.mpr hl),
      mul_nonneg (sub_nonneg.mpr tx) (sub_nonneg.mpr tz)]

theorem threeCorrelation {ι : Type*} (s : Finset ι) (p : Equiv.Perm ι)
    (hp : ∀ i, p i ∈ s ↔ i ∈ s) (x : ι → ℝ) (h : ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i ∧ x i ≤ h) :
    2*(∑ i ∈ s, x i * x (p i)) - (∑ i ∈ s, x i * x (p (p i))) ≤
      h * ∑ i ∈ s, x i := by
  have shift (f : ι → ℝ) : ∑ i ∈ s, f (p i) = ∑ i ∈ s, f i := by
    apply sum_bij (fun i _ => p i)
    · exact fun i hi => (hp i).mpr hi
    · exact fun _ _ _ _ he => p.injective he
    · intro i hi
      exact ⟨p.symm i, (hp _).mp (by simpa using hi), p.apply_symm_apply i⟩
    · intros; rfl
  have le := sum_le_sum (s := s) (fun i hi => threeHeights (x i) (x (p i)) (x (p (p i))) h
    (hx i hi).1 (hx _ ((hp _).mpr hi)).1 (hx _ ((hp _).mpr ((hp _).mpr hi))).1
    (hx i hi).2 (hx _ ((hp _).mpr hi)).2 (hx _ ((hp _).mpr ((hp _).mpr hi))).2)
  rw [sum_sub_distrib, sum_add_distrib, ← mul_sum, shift x,
    shift (fun i => x i * x (p i))] at le
  linarith only [le]

/- §§96–100. Integer shifts, two-value coefficients, moments and carries. -/
theorem integerShiftCost (b : ℤ) (p : ℝ) :
    (1-2*p)*b+p^2 ≤ ((b : ℝ)-p)^2 := by
  rcases le_or_gt b 0 with h | h
  · have h' : (b : ℝ) ≤ 0 := by exact_mod_cast h
    nlinarith [sq_nonneg (b : ℝ)]
  · have h' : (1 : ℝ) ≤ b := by exact_mod_cast (show 1 ≤ b by omega)
    nlinarith [mul_nonneg (show 0 ≤ (b : ℝ)-1 by linarith) (by linarith : 0 ≤ (b : ℝ))]

theorem signedShiftFilter (c : ℝ) : (2*c-1)^2-1 = -4*c*(1-c) := by ring

theorem binarySkew (p : ℝ) :
    p*(1-p)^3 + (1-p)*(-p)^3 = p*(1-p)*(1-2*p) := by ring

theorem smoothedResidual (d b e : ℝ) (hd : d^2=b*d) :
    (d+e)^2-b*(d+e) = (2*d-b)*e+e^2 := by linarith only [hd]

theorem fourthToSixth {ι : Type*} (s : Finset ι) (w x : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, w i * (x i)^4)^2 ≤
      (∑ i ∈ s, w i * (x i)^2) * ∑ i ∈ s, w i * (x i)^6 := by
  let a := ∑ i ∈ s, w i * (x i)^2
  let b := ∑ i ∈ s, w i * (x i)^4
  let c := ∑ i ∈ s, w i * (x i)^6
  have ha : 0 ≤ a := sum_nonneg fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)
  change b^2 ≤ a*c
  rcases ha.eq_or_lt with h | h
  · have hz : b = 0 := by
      apply sum_eq_zero
      intro i hi
      have h0 := (sum_eq_zero_iff_of_nonneg (s := s)
        (fun j hj => mul_nonneg (hw j hj) (sq_nonneg (x j)))).mp h.symm i hi
      calc
        _ = w i * (x i)^2 * (x i)^2 := by ring
        _ = 0 := by rw [h0, zero_mul]
    rw [← h, hz]; simp
  · have h0 : 0 ≤ ∑ i ∈ s, (b^2*(w i*(x i)^2) - 2*a*b*(w i*(x i)^4) +
        a^2*(w i*(x i)^6)) := by
      apply sum_nonneg
      intro i hi
      exact le_trans (mul_nonneg (hw i hi) (sq_nonneg (b*x i-a*(x i)^3)))
        (le_of_eq (by ring))
    rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, ← mul_sum] at h0
    change 0 ≤ b^2*a-2*a*b*b+a^2*c at h0
    exact le_of_mul_le_mul_left (by linarith only [h0] : a*b^2 ≤ a*(a*c)) h

theorem tripleCarry (f x y z : ℝ) (hf : 0 ≤ f) (h : f ≤ x+y+z) :
    f^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (y-z), sq_nonneg (x-z)]

/- §§101–105. Short differences, shifted point groups, and bounded tests. -/
theorem gapMoment {ι : Type*} (s : Finset ι) (z : ι → ℝ) (u R : ℝ) (k : ℕ)
    (hz : ∀ i ∈ s, 0 ≤ z i ∧ z i ≤ u) (h : ∑ i ∈ s, z i ^ 2 ≤ R)
    (hu : 0 ≤ u) : ∑ i ∈ s, z i ^ (2+k) ≤ R * u^k := by
  refine le_trans ?_ (mul_le_mul_of_nonneg_right h (pow_nonneg hu k))
  rw [sum_mul]
  apply sum_le_sum
  intro i hi
  rw [pow_add]
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (hz i hi).1 (hz i hi).2 k) (sq_nonneg _)

theorem gapComb (n a l m h y : ℤ) (ha : n ≤ 2*a) (hm : 0 ≤ m)
    (hl : 8*m*l ≤ n) (hh : |h| < l) (hy : 8*|y| < 3*n) : |y-m*h| < a := by
  have hb := mul_le_mul_of_nonneg_left (abs_lt.mp hh).1.le hm
  have hc := mul_le_mul_of_nonneg_left (abs_lt.mp hh).2.le hm
  rw [mul_neg] at hb
  rw [mul_assoc] at hl
  have hp := le_abs_self y
  have hn := neg_le_abs y
  rw [abs_lt]
  omega

theorem capTest (x e c : ℝ) (hx : 0 ≤ x) (he : x ≤ e) (hc : x ≤ c) :
    x^2 ≤ c*e := by
  rw [sq]
  exact mul_le_mul hc he hx (hx.trans hc)

theorem shiftEnvelope {ι : Type*} (s : Finset ι) (x y w : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∀ i ∈ s, (x i)^2 + (y i)^2 ≤ (w i)^2) :
    (∑ i ∈ s, x i)^2 + (∑ i ∈ s, y i)^2 ≤ (∑ i ∈ s, w i)^2 := by
  simp only [sq, sum_mul, mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i hi
  apply sum_le_sum
  intro j hj
  have hmul := mul_le_mul (h i hi) (h j hj)
    (add_nonneg (sq_nonneg _) (sq_nonneg _)) (sq_nonneg _)
  have hd : (x i*x j+y i*y j)^2 ≤ (w i*w j)^2 := by
    nlinarith only [hmul, sq_nonneg (x i*y j-y i*x j)]
  nlinarith only [hd, mul_nonneg (hw i hi) (hw j hj)]

theorem shiftedTransfer {ι : Type*} (s : Finset ι) (r e : ι → ℝ) (a b : ℝ)
    (hr : ∑ i ∈ s, (r i)^2 ≤ a) (he : ∑ i ∈ s, (e i)^2 ≤ b) :
    (∑ i ∈ s, r i * |e i|)^2 ≤ a*b := by
  refine (sum_mul_sq_le_sq_mul_sq s r (fun i => |e i|)).trans ?_
  simp only [sq_abs]
  exact mul_le_mul hr he (sum_nonneg fun _ _ => sq_nonneg _)
    ((sum_nonneg fun _ _ => sq_nonneg _).trans hr)

theorem boundedSingularTest {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (a : ι → κ → ℝ) (x : ι → ℝ) (y : κ → ℝ) (σ : ℝ)
    (h : ∑ i ∈ s, ∑ j ∈ t, x i * a i j * y j = σ) :
    ∑ i ∈ s, ∑ j ∈ t, (σ*x i) * a i j * (σ*y j) = σ^3 := by
  calc
    _ = σ^2 * (∑ i ∈ s, ∑ j ∈ t, x i * a i j * y j) := by
      simp only [mul_sum]
      exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by ring
    _ = _ := by rw [h]; ring

/- §106. Pass from within-row coincidences to all pairs of nearby cells. -/
theorem rowCellPairs {ι κ : Type*} (rows : Finset ι) (cells : Finset κ)
    (c : ι → κ → ℝ) (A : κ → κ → ℝ)
    (ha : ∀ i ∈ cells, ∀ j ∈ cells, 0 ≤ A i j)
    (hs : ∀ i ∈ cells, ∀ j ∈ cells, A i j = A j i)
    (hb : ∀ i ∈ cells, ∑ j ∈ cells, A i j ≤ 3) :
    ∑ i ∈ cells, ∑ j ∈ cells, A i j * (∑ x ∈ rows, c x i) * (∑ x ∈ rows, c x j) ≤
      3 * rows.card * ∑ x ∈ rows, ∑ j ∈ cells, (c x j)^2 := by
  refine (gramRow cells A (fun j => ∑ x ∈ rows, c x j) 3 ha hs hb).trans ?_
  rw [mul_assoc, sum_comm (s := rows), mul_sum (s := cells) (a := (rows.card : ℝ))]
  exact mul_le_mul_of_nonneg_left (sum_le_sum fun j _ =>
    coverSecondMoment rows (fun x => c x j)) (by norm_num)

/- §§107–110. Decoding the inserted segment and estimating repeated incidences. -/
theorem insertedLength (A i j u v : ℕ) (hu : u < A) (hv : v < A)
    (he : i*A+u = j*A+v) : i = j := by
  rcases lt_trichotomy i j with h | h | h
  · have h' := Nat.mul_le_mul_right A (show i+1 ≤ j by omega)
    rw [Nat.add_mul, one_mul] at h'
    omega
  · exact h
  · have h' := Nat.mul_le_mul_right A (show j+1 ≤ i by omega)
    rw [Nat.add_mul, one_mul] at h'
    omega

theorem incidenceSquare {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (a : ι → κ → ℝ) (c : κ → ℝ) (H L : ℝ) (hH : 0 ≤ H)
    (ha : ∀ i ∈ s, ∀ j ∈ t, a i j ^ 2 = a i j)
    (hr : ∀ i ∈ s, ∑ j ∈ t, a i j ≤ H) (hc : ∀ j ∈ t, ∑ i ∈ s, a i j ≤ L) :
    ∑ i ∈ s, (∑ j ∈ t, a i j * c j)^2 ≤ H * L * ∑ j ∈ t, c j ^ 2 := by
  calc
    _ ≤ ∑ i ∈ s, H * ∑ j ∈ t, a i j * c j ^ 2 := by
      apply sum_le_sum
      intro i hi
      have cs := sum_mul_sq_le_sq_mul_sq t (a i) (fun j => a i j * c j)
      have e1 : ∑ j ∈ t, a i j * (a i j * c j) = ∑ j ∈ t, a i j * c j := by
        exact sum_congr rfl fun j hj => by rw [← mul_assoc, ← sq, ha i hi j hj]
      have e2 : ∑ j ∈ t, (a i j * c j)^2 = ∑ j ∈ t, a i j * c j ^ 2 := by
        exact sum_congr rfl fun j hj => by rw [mul_pow, ha i hi j hj]
      rw [e1] at cs
      rw [← e2]
      refine cs.trans (mul_le_mul_of_nonneg_right ?_ (sum_nonneg fun _ _ => sq_nonneg _))
      exact le_trans (le_of_eq (sum_congr rfl fun j hj => ha i hi j hj)) (hr i hi)
    _ ≤ _ := by
      rw [← mul_sum, mul_assoc, sum_comm (s := s)]
      apply mul_le_mul_of_nonneg_left _ hH
      rw [mul_sum]
      apply sum_le_sum
      intro j hj
      rw [← sum_mul]
      exact mul_le_mul_of_nonneg_right (hc j hj) (sq_nonneg _)

/- §§111–115. Shared first corners, outward increments and forbidden intervals. -/
theorem sharedCorner (x z left right y : ℤ) (k : ℤ) (h : k = y-(x-z)) :
    x-z+k = y ∧ x-(z+left)+k = y-left ∧ (x+right)-z+k = y+right ∧
      (x+right)-(z+left)+k = y+right-left := by
  omega

theorem outerStartRange {ι : Type*} (s : Finset ι) (hs : s.Nonempty)
    (a : ℕ → ℤ) (ha : StrictMono a) (u v : ι → ℕ) (p q L : ℕ)
    (hu : ∀ i ∈ s, u i < p+L) (hv : ∀ i ∈ s, q ≤ v i)
    (he : ∑ i ∈ s, a (u i) = ∑ i ∈ s, a (v i)) : q < p+L := by
  by_contra! h
  have hlt : ∀ i ∈ s, a (u i) < a (v i) := fun i hi =>
    ha ((hu i hi).trans_le (h.trans (hv i hi)))
  obtain ⟨j, hj⟩ := hs
  exact (sum_lt_sum (fun i hi => (hlt i hi).le) ⟨j, hj, hlt j hj⟩).ne he

theorem completionError (N a b p e : ℝ) (hb : 0 ≤ b) (hb' : b ≤ 1)
    (hp : 0 ≤ p) (hp' : p ≤ 1) (he : |N-p*a*b| ≤ e) :
    |N-p^3| ≤ e + |a-p| + |b-p| := by
  have h₁ := mul_le_mul_of_nonneg_right (mul_le_one₀ hp' hb hb') (abs_nonneg (a-p))
  have h₂ := mul_le_mul_of_nonneg_right (mul_le_one₀ hp' hp hp') (abs_nonneg (b-p))
  rw [show N-p^3 = N-p*a*b + p*b*(a-p) + p*p*(b-p) by ring]
  refine (abs_add_le _ _).trans (add_le_add ((abs_add_le _ _).trans (add_le_add he ?_)) ?_)
  · rw [abs_mul, abs_of_nonneg (mul_nonneg hp hb)]
    simpa only [one_mul] using h₁
  · rw [abs_mul, abs_of_nonneg (mul_nonneg hp hp)]
    simpa only [one_mul] using h₂

theorem survivingRoot {ι κ : Type*} (roots : Finset ι) (zones : Finset κ)
    (cost : ι → κ → ℕ) (B L : ℕ)
    (hz : ∀ j ∈ zones, ∑ i ∈ roots, cost i j ≤ B)
    (h : zones.card * B < roots.card * L) :
    ∃ i ∈ roots, ∑ j ∈ zones, cost i j < L := by
  by_contra! hbad
  have h₁ := sum_le_sum (s := roots) hbad
  have h₂ := sum_le_sum (s := zones) hz
  rw [sum_comm (s := roots)] at h₁
  simp only [sum_const, smul_eq_mul] at h₁ h₂
  exact (not_lt_of_ge (h₁.trans h₂)) h

/- §§116–120. Common rank coordinate and the short-shift kernel. -/
theorem sameRankShift (l l' L L' a a' b b' k k' : ℤ)
    (hd : L-l = L'-l') (hy : a+k = a'+k') (hv : b+k = b'+k') :
    L-L' = l-l' ∧ a-a' = k'-k ∧ b-b' = k'-k := by
  omega

theorem stepBoundary (u k k' n : ℤ) (hu : n ≤ 2*u) (hk : n ≤ 2*k)
    (hk' : k' ≤ n) (h : u = k'-k) : 2*u = n ∧ 2*k = n ∧ k' = n := by
  omega

theorem shortShiftKernel {ι : Type*} (s : Finset ι) (w : ι → ι → ℝ)
    (a : ι → ℝ) (B : ℝ) (ha : ∀ i ∈ s, 0 ≤ a i)
    (hw : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ w i j)
    (hs : ∀ i ∈ s, ∀ j ∈ s, w i j = w j i)
    (hb : ∀ i ∈ s, ∑ j ∈ s, w i j * a j ≤ B) :
    ∑ i ∈ s, ∑ j ∈ s, w i j * (a i)^2 * (a j)^2 ≤ B * ∑ i ∈ s, (a i)^3 := by
  let f := fun i j => w i j * a j * (a i)^3
  have hpair : 2 * (∑ i ∈ s, ∑ j ∈ s, w i j * (a i)^2 * (a j)^2) ≤
      ∑ i ∈ s, ∑ j ∈ s, (f i j + f j i) := by
    simp only [mul_sum]
    apply sum_le_sum
    intro i hi
    apply sum_le_sum
    intro j hj
    dsimp only [f]
    rw [hs j hj i hi]
    have h := mul_nonneg (mul_nonneg (mul_nonneg (hw i hi j hj) (ha i hi))
      (ha j hj)) (sq_nonneg (a i-a j))
    linarith only [h]
  simp only [sum_add_distrib] at hpair
  have flip : (∑ i ∈ s, ∑ j ∈ s, f j i) = ∑ i ∈ s, ∑ j ∈ s, f i j := sum_comm
  rw [flip] at hpair
  have hrow : (∑ i ∈ s, ∑ j ∈ s, f i j) ≤ B * ∑ i ∈ s, (a i)^3 := by
    rw [mul_sum]
    apply sum_le_sum
    intro i hi
    dsimp only [f]
    rw [← sum_mul]
    exact mul_le_mul_of_nonneg_right (hb i hi) (pow_nonneg (ha i hi) _)
  linarith only [hpair, hrow]

theorem twoBlockLoss (a b : ℝ) : (a+b)^2 ≤ 2*(a^2+b^2) := by
  nlinarith [sq_nonneg (a-b)]

theorem rootZoneLoss {ι : Type*} (s : Finset ι) (u : ι → ℝ) (W E : ℝ)
    (hs : (s.card : ℝ) ≤ W) (he : ∑ i ∈ s, (u i)^2 ≤ E) :
    (∑ i ∈ s, u i)^2 ≤ W * E := by
  exact (coverSecondMoment s u).trans (mul_le_mul hs he
    (sum_nonneg fun _ _ => sq_nonneg _) ((Nat.cast_nonneg _).trans hs))

/- §§125–130. Recover two separated wings from one unlabelled side. -/
theorem recoverWings (S : ℕ → ℤ) (m : ℕ)
    (uniq : ∀ a b c d, a < b → b ≤ m → c < d → d ≤ m →
      S b-S a = S d-S c → a = c ∧ b = d)
    (u i j t U I J T : ℕ) (k K y v z : ℤ)
    (h₁ : u < i ∧ i < j ∧ j < t ∧ t ≤ m)
    (h₂ : U < I ∧ I < J ∧ J < T ∧ T ≤ m)
    (r₁ : S j-S i+k = y ∧ S t-S u+k = v)
    (r₂ : S J-S I+K = y ∧ S T-S U+K = v)
    (s₁ : S j-S u+k = z ∨ S t-S i+k = z)
    (s₂ : S J-S U+K = z ∨ S T-S I+K = z) :
    u = U ∧ i = I ∧ j = J ∧ t = T ∧ k = K := by
  have hs : (S i-S u = S I-S U ∧ S t-S j = S T-S J) ∨
      (S i-S u = S T-S J ∧ S t-S j = S I-S U) := by omega
  rcases hs with ⟨h, g⟩ | ⟨h, g⟩
  · obtain ⟨rfl, rfl⟩ := uniq u i U I h₁.1 (by omega) h₂.1 (by omega) h
    obtain ⟨rfl, rfl⟩ := uniq j t J T h₁.2.2.1 h₁.2.2.2 h₂.2.2.1 h₂.2.2.2 g
    omega
  · have a := uniq u i J T h₁.1 (by omega) h₂.2.2.1 h₂.2.2.2 h
    have b := uniq j t U I h₁.2.2.1 h₁.2.2.2 h₂.1 (by omega) g
    omega

theorem packetSeries (T C d s : ℤ) (t : ℕ) :
    2 * (∑ j ∈ range t, (T + C * (s + (j : ℤ)*d))) =
      (t : ℤ) * (2*T + C*(2*s + d*((t : ℤ)-1))) := by
  induction t with
  | zero => simp
  | succ t ih =>
    rw [sum_range_succ, mul_add, ih, Nat.cast_succ]
    ring

theorem packetResidue (D C G H d e s u a b t r : ℤ) (ht : 0 < t)
    (hC : 0 < C) (hg : 0 < H-G) (hgap : H-G < C) (hr : d-e = 2*r) :
    t*(2*(D-a*C-G)+C*(2*s+d*(t-1))) ≠
      t*(2*(D-b*C-H)+C*(2*u+e*(t-1))) := by
  intro h
  have hh := mul_left_cancel₀ ht.ne' h
  have he : H-G = C*(a-b+u-s-r*(t-1)) := by
    rw [show d = e + 2*r by omega] at hh
    linarith only [hh]
  have pos : 0 < a-b+u-s-r*(t-1) := by
    by_contra! hn
    exact (not_le_of_gt hg) (he.le.trans (mul_nonpos_of_nonneg_of_nonpos hC.le hn))
  have hle := mul_le_mul_of_nonneg_left (show 1 ≤ a-b+u-s-r*(t-1) by omega) hC.le
  omega

theorem packetParity (o x y : ℤ) : 50*x ≠ (33*y*50+67)*(2*o+1) := by
  intro h
  have hh : 50*x = 2*(1650*y*o+825*y+67*o+33)+1 := by
    rw [h]
    ring
  omega

theorem shortTranslate (A : ℕ → ℤ) (l i j : ℕ) (hl : 0 < l)
    (inc : ∀ t, i ≤ t → t < j → (l : ℤ) ≤ A (t+1)-A t)
    (hij : i ≤ j) (h : A j-A i < (l : ℤ)) : i = j := by
  have bound : ∀ t, i < t → t ≤ j → (l : ℤ) ≤ A t-A i := by
    intro t
    induction t with
    | zero => omega
    | succ t ih =>
      intro ht hj
      have step := inc t (by omega) (by omega)
      by_cases hi : i = t
      · subst t; omega
      · have := ih (by omega) (by omega)
        omega
  by_contra hn
  exact (not_le_of_gt h) (bound j (by omega) le_rfl)

/- §§131–135. Integer packet totals, rational comparisons and a cycle. -/
theorem roundedTail (k l : ℕ) :
    (∑ i ∈ range l, (if k ≤ i then (1 : ℤ) else 0)) = ((l-k : ℕ) : ℤ) := by
  induction l with
  | zero => simp
  | succ l ih =>
    rw [sum_range_succ, ih]
    split <;> omega

theorem roundedPacket (l r : ℕ) (D : ℤ) (hr : r ≤ l) :
    (∑ i ∈ range l, (D + 2*(i : ℤ) - ((l : ℤ)-1) +
      (if l-r ≤ i then (1 : ℤ) else 0))) = l*D + (r : ℤ) := by
  rw [sum_add_distrib, roundedTail, show l-(l-r) = r by omega]
  have h := packetSeries (D-((l : ℤ)-1)) 2 1 0 l
  have hs : (∑ i ∈ range l, (D + 2*(i : ℤ) - ((l : ℤ)-1))) =
      ∑ i ∈ range l, (D-((l : ℤ)-1) + 2*(0+(i : ℤ)*1)) := by
    apply sum_congr rfl
    intro i _
    ring
  rw [hs]
  linarith only [h]

theorem roundedStrict (l r i j : ℕ) (D : ℤ) (hij : i < j) :
    D + 2*(i : ℤ) - ((l : ℤ)-1) + (if l-r ≤ i then (1 : ℤ) else 0) <
    D + 2*(j : ℤ) - ((l : ℤ)-1) + (if l-r ≤ j then (1 : ℤ) else 0) := by
  split <;> split <;> omega

theorem equalFractionWindow (u v l m a b : ℤ) (hl : 0 < l)
    (hu : 0 < u) (hu' : u ≤ l) (h : u*m = v*l) (bezout : a*l+b*m = 1) :
    u = l ∧ v = m := by
  have eq : u = (a*u+b*v)*l := by
    calc
      u = u*(a*l+b*m) := by rw [bezout, mul_one]
      _ = a*u*l+b*(u*m) := by ring
      _ = (a*u+b*v)*l := by rw [h]; ring
  have pos : 0 < a*u+b*v := by
    by_contra! hn
    have := mul_nonpos_of_nonpos_of_nonneg hn hl.le
    omega
  have ge := mul_le_mul_of_nonneg_right (show 1 ≤ a*u+b*v by omega) hl.le
  have e : u = l := by omega
  rw [e, mul_comm v] at h
  exact ⟨e, (mul_left_cancel₀ hl.ne' h).symm⟩

theorem squareCycle (a b c d r s t u : ℝ) (ha : a ≠ 0) (hb : b ≠ 0)
    (hr : r*a = c) (hs : s*b = c) (ht : t*b = d) (hu : u*a = d) :
    r*t = s*u := by
  apply mul_right_cancel₀ (mul_ne_zero ha hb)
  calc
    r*t*(a*b) = (r*a)*(t*b) := by ring
    _ = (s*b)*(u*a) := by rw [hr, hs, ht, hu]
    _ = s*u*(a*b) := by ring

theorem signedLocalization (x y g z e E : ℤ) (he : 0 < e)
    (hx : |g-e*x| ≤ E) (hy : |g-e*y| ≤ E) (hz : z ≤ y-x) :
    e*z ≤ 2*E := by
  have h₁ := (abs_le.mp hx).2
  have h₂ := (abs_le.mp hy).1
  have h₃ := mul_le_mul_of_nonneg_left hz he.le
  linarith only [h₁, h₂, h₃]

/- §§138–140. The two gaps determine the unordered pair of wings. -/
theorem gapPair (A B a b : ℤ) (hD : A+B = a+b) (hE : |A-B| = |a-b|) :
    (A = a ∧ B = b) ∨ (A = b ∧ B = a) := by
  rcases le_total 0 (A-B) with h | h
  · rw [abs_of_nonneg h] at hE
    rcases le_total 0 (a-b) with g | g
    · rw [abs_of_nonneg g] at hE; omega
    · rw [abs_of_nonpos g] at hE; omega
  · rw [abs_of_nonpos h] at hE
    rcases le_total 0 (a-b) with g | g
    · rw [abs_of_nonneg g] at hE; omega
    · rw [abs_of_nonpos g] at hE; omega

theorem totalDiameter (D I k K N M n : ℤ)
    (h : N = D+2*I+2*k) (g : M = D+2*I+2*K)
    (hk : n ≤ 2*k ∧ k ≤ n) (hK : n ≤ 2*K ∧ K ≤ n) :
    N-M = 2*(k-K) ∧ |N-M| ≤ n := by
  rw [abs_le]
  omega

theorem jointRankEnergy {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (count : ι → κ → ℝ) (J : ℝ)
    (h : (∑ x ∈ s, ∑ i ∈ t, (count x i)^2) ≤ J) :
    ∑ x ∈ s, (∑ i ∈ t, count x i)^2 ≤ t.card * J := by
  calc
    _ ≤ ∑ x ∈ s, (t.card : ℝ) * ∑ i ∈ t, (count x i)^2 :=
      sum_le_sum fun x _ => coverSecondMoment t (count x)
    _ ≤ _ := by
      rw [← mul_sum]
      exact mul_le_mul_of_nonneg_left h (Nat.cast_nonneg _)

theorem rampTotal (l r : ℕ) (U : ℤ) (hr : r ≤ l) :
    2 * (∑ i ∈ range l, (U + (i : ℤ) + (if l-r ≤ i then (1 : ℤ) else 0))) =
      (l : ℤ)*(2*U + (l : ℤ)-1) + 2*(r : ℤ) := by
  rw [sum_add_distrib, roundedTail, show l-(l-r) = r by omega, mul_add]
  have h := packetSeries U 1 1 0 l
  simp only [zero_add, mul_one, one_mul] at h
  linarith only [h]

/- §§141–150. Centered tables, distinct lengths and output localization. -/
theorem totalStep (x y k k' n : ℤ) (hx : n ≤ 2*x) (hy : x < y)
    (hk : k ≤ n) (hk' : n ≤ 2*k') : 2*k < x+y+2*k' := by omega

theorem centerTable (u i j t k N : ℤ) (h : N = (j-i+k)+(t-u+k)) :
    2*k = N+(i+u)-(j+t) ∧ 2*(j-i+k) = N-(i-u)-(t-j) ∧
    2*(j-u+k) = N+(i-u)-(t-j) ∧ 2*(t-i+k) = N-(i-u)+(t-j) ∧
    2*(t-u+k) = N+(i-u)+(t-j) := by omega

theorem orderedTable (b l x y L R : ℤ) (hl : 0 < l) (hb : 2*l ≤ b)
    (hx : 1 ≤ x) (hL : l ≤ L) (hu : 8*L ≤ b*x)
    (hr : R > 0 → 0 < y) (hR : b*y ≤ R) (hc : 4*|L-R| ≤ l) :
    0 < y ∧ 4*y < x := by
  have hr' := le_abs_self (L-R)
  have hl' := neg_le_abs (L-R)
  have hbx := mul_le_mul_of_nonneg_left hx (show 0 ≤ b by omega)
  have hp : 0 < R := by omega
  refine ⟨hr hp, ?_⟩
  by_contra! h
  have h' := mul_le_mul_of_nonneg_left h (show 0 ≤ b by omega)
  linarith only [h', hu, hR, hl', hc, hL, hl]

theorem fourLengths (a c a' c' b l : ℤ)
    (hb : 4*l ≤ b) (ha : l < a ∧ a < 3*l) (ha' : l < a' ∧ a' < 3*l)
    (hc : 2*b-l < c) (ht : 0 < c'-c ∧ 4*(c'-c) < a'-a) :
    0 < c'-a' ∧ c'-a' < c-a ∧ c-a < a+c ∧ a+c < a'+c' := by omega

theorem tableGap (n x y A B : ℤ) (hn : 0 < n) (hx : 1 ≤ x)
    (hy : 4*y < x) (ha : n*x ≤ A) (hb : B ≤ 2*n*y) : n ≤ 2*(A-B) := by
  have u := mul_le_mul_of_nonneg_left hx hn.le
  have v := mul_le_mul_of_nonneg_left hy.le hn.le
  linarith only [u, v, ha, hb]

theorem tableEliminate (s t z h g w k E : ℤ) (hs : 0 ≤ s) (ht : 0 ≤ t)
    (hu : |s*z-h*w-k| ≤ E) (hv : |t*z-g*w-k| ≤ E) :
    |(s-t)*k-(t*h-s*g)*w| ≤ (t+s)*E := by
  obtain ⟨u,v⟩ := abs_le.mp hu
  obtain ⟨a,b⟩ := abs_le.mp hv
  apply abs_le.mpr
  constructor
  · linarith only [mul_le_mul_of_nonneg_left u ht, mul_le_mul_of_nonneg_left b hs]
  · linarith only [mul_le_mul_of_nonneg_left v ht, mul_le_mul_of_nonneg_left a hs]

theorem alignedColumns (N Z k s v : ℤ) (h : 2*k = N-Z) :
    2*(k+s) = (N+2*s)-Z ∧ (v+k)+s = v+(k+s) := by omega

section Removal
open SimpleGraph SimpleGraph.TripartiteFromTriangles
open SimpleGraph.TripartiteFromTriangles.Graph

def translatedTriples (A : Finset (G × G)) : Finset (G × G × G) :=
  (univ ×ˢ A).map ⟨fun p => (p.1, p.1+p.2.1, p.1+(p.2.1+p.2.2)), by
    rintro ⟨x,h,k⟩ ⟨x',h',k'⟩ e
    simp only [Prod.mk.injEq] at e
    obtain ⟨rfl,e₁,e₂⟩ := e
    obtain rfl := add_left_cancel e₁
    obtain rfl := add_left_cancel (add_left_cancel e₂)
    rfl⟩

omit [DecidableEq G] in
theorem memTranslated (A : Finset (G × G)) (a b c : G) :
    (a,b,c) ∈ translatedTriples A ↔ (b-a,c-b) ∈ A := by
  simp only [translatedTriples, mem_map, mem_product, mem_univ, true_and, Prod.exists]
  constructor
  · rintro ⟨x,h,k,hk,rfl,rfl,rfl⟩
    simpa [← add_assoc] using hk
  · intro h
    refine ⟨a,b-a,c-b,h,?_⟩
    change (a,a+(b-a),a+((b-a)+(c-b))) = (a,b,c)
    simp

omit [DecidableEq G] in
theorem translatedDisjoint (A : Finset (G × G))
    (hh : ∀ h k k', (h,k) ∈ A → (h,k') ∈ A → k = k')
    (hk : ∀ k h h', (h,k) ∈ A → (h',k) ∈ A → h = h')
    (hy : ∀ h k h' k', (h,k) ∈ A → (h',k') ∈ A → h+k = h'+k' → h = h') :
    ExplicitDisjoint (translatedTriples A) := by
  constructor <;> simp only [memTranslated]
  · intro a b c a' u v
    exact sub_right_inj.mp (hk _ _ _ u v)
  · intro a b c b' u v
    exact sub_left_inj.mp (hy _ _ _ _ u v (by simp [add_comm]))
  · intro a b c c' u v
    exact sub_left_inj.mp (hh _ _ _ u v)

def recombined (A : Finset (G × G)) : Finset (G × G) :=
  ((A.image Prod.fst) ×ˢ (A.image Prod.snd)).filter
    fun p => p.1+p.2 ∈ A.image (fun z => z.1+z.2)

theorem translatedCover (A : Finset (G × G)) :
    (graph (translatedTriples A)).cliqueFinset 3 ⊆
      (translatedTriples (recombined A)).map toTriangle := by
  intro s hs
  obtain ⟨x,y,z,hxy,hxz,hyz,rfl⟩ := SimpleGraph.is3Clique_iff.mp (mem_cliqueFinset_iff.mp hs)
  obtain ⟨a,b,c,e,hab,hac,hbc⟩ := graph_triple hxy hxz hyz
  obtain ⟨c',hc'⟩ := in₀₁_iff.mp hab
  obtain ⟨b',hb'⟩ := in₀₂_iff.mp hac
  obtain ⟨a',ha'⟩ := in₁₂_iff.mp hbc
  refine mem_map.mpr ⟨(a,b,c), (memTranslated _ _ _ _).mpr ?_, e⟩
  refine mem_filter.mpr ⟨mem_product.mpr ⟨mem_image.mpr ⟨_,(memTranslated _ _ _ _).mp hc',rfl⟩,
    mem_image.mpr ⟨_,(memTranslated _ _ _ _).mp ha',rfl⟩⟩, ?_⟩
  exact mem_image.mpr ⟨_,(memTranslated _ _ _ _).mp hb',by simp [add_comm]⟩

theorem removalCount (A : Finset (G × G)) [ExplicitDisjoint (translatedTriples A)]
    (ε : ℝ) (h : ε * ((Fintype.card G + Fintype.card G + Fintype.card G) ^ 2 : ℕ) ≤
      ((Fintype.card G * A.card : ℕ) : ℝ)) :
    triangleRemovalBound ε * (Fintype.card (G ⊕ G ⊕ G) : ℝ)^3 ≤
      ((Fintype.card G * (recombined A).card : ℕ) : ℝ) := by
  have hf : (graph (translatedTriples A)).FarFromTriangleFree ε := by
    apply farFromTriangleFree
    simpa only [translatedTriples, card_map, card_product, card_univ] using h
  refine hf.le_card_cliqueFinset.trans ?_
  have u := card_le_card (translatedCover A)
  simp only [card_map, translatedTriples, card_product, card_univ] at u
  exact Nat.cast_le.mpr u
end Removal

theorem gapCurvature (h z k a b c d : ℤ) (u : z-h = b-a) (v : k-z = d-c) :
    h+k-2*z = (d-b)-(c-a) := by omega

theorem middleInjective (h k z h' k' z' : ℤ) (u : h+k-2*z = h'+k'-2*z')
    (v : h+k = h'+k') : z = z' := by omega

theorem oppositeShift (h k x y : ℤ) (s : h+k = x+y) :
    h+(k-y) = x ∧ k-(x-h) = y ∧ (h < x ↔ y < k) := by omega

theorem commonTranslateCount (T : Finset ℤ) (h x : ℤ) :
    ((T.image (fun t => h-t)).filter (fun u => x-u ∈ T)).card =
      (T.filter (fun t => t+(x-h) ∈ T)).card := by
  apply card_bij' (fun u _ => h-u) (fun t _ => h-t)
  · intro u hu
    obtain ⟨v,w⟩ := mem_filter.mp hu
    obtain ⟨t,ht,rfl⟩ := mem_image.mp v
    exact mem_filter.mpr ⟨by simpa using ht, by convert w using 1; ring⟩
  · intro t ht
    obtain ⟨v,w⟩ := mem_filter.mp ht
    exact mem_filter.mpr ⟨mem_image.mpr ⟨t,v,rfl⟩, by convert w using 1; ring⟩
  · intro u _; simp
  · intro t _; simp

theorem twoTiltTimes (h h' d d' t i j : ℤ) (ne : i ≠ j)
    (hi : h'+i*d' = h+i*d+i*t) (hj : h'+j*d' = h+j*d+j*t) :
    h' = h ∧ d' = d+t := by
  have hz : (i-j)*(d'-d-t) = 0 := by linarith only [hi,hj]
  have u := (mul_eq_zero.mp hz).resolve_left (sub_ne_zero.mpr ne)
  have v : d' = d+t := by omega
  rw [v] at hi
  exact ⟨by linarith only [hi],v⟩

theorem kernelFace {ι V W : Type*} [Fintype ι] [DecidableEq ι]
    [AddCommGroup V] [AddCommGroup W] (L : V →+ W) (E : Set V)
    (inj : Set.InjOn L E) (u v : ι → V) (i : ι)
    (hu : ∑ j, u j ∈ E) (hv : ∑ j, v j ∈ E)
    (ku : L (u i) = 0) (kv : L (v i) = 0)
    (face : ∀ j, j ≠ i → u j = v j) : u = v := by
  have rest : ∑ j ∈ univ.erase i, u j = ∑ j ∈ univ.erase i, v j :=
    sum_congr rfl fun j hj => face j (mem_erase.mp hj).1
  have su := add_sum_erase univ u (mem_univ i)
  have sv := add_sum_erase univ v (mem_univ i)
  have eq := inj hu hv (by rw [← su, ← sv, rest, map_add, map_add, ku, kv])
  rw [← su, ← sv, rest] at eq
  funext j
  by_cases h : j = i
  · subst j; exact add_right_cancel eq
  · exact face j h

theorem liftGrid (q H X h x z u v : ℤ) :
    q*(H+(v-u)*X)+(h+(v-u)*x+v*z) = (q*H+h)-u*(q*X+x)+v*(q*X+x+z) := by ring

theorem diagonalTilt (h x y a b j e : ℤ) :
    h-j*x+j*y+e = (h-j*a+j*b+e)+j*((y-x)-(b-a)) := by ring

theorem largeTranslation (h b s t n r : ℤ) (band : |h-b| ≤ n)
    (gap : n*r ≤ 2*|s-t|) : n*r-2*n ≤ 2*|h-b+s-t| := by
  have hi := le_abs_self (h-b+s-t)
  have lo := neg_le_abs (h-b+s-t)
  obtain ⟨p,q⟩ := abs_le.mp band
  rcases le_total 0 (s-t) with hst|hst
  · rw [abs_of_nonneg hst] at gap; omega
  · rw [abs_of_nonpos hst] at gap; omega

/- §§169–175: finite estimates used in the weighted shift counts. -/
theorem differenceSquareCap {ι : Type*} (A : Finset ι) (w : ι → ℝ) (M : ℝ)
    (hw : ∀ i ∈ A, |w i| ≤ M) :
    (∑ i ∈ A, w i ^ 2) ≤ M * ∑ i ∈ A, |w i| := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  simpa only [← sq, sq_abs] using mul_le_mul_of_nonneg_right (hw i hi) (abs_nonneg (w i))

theorem endpointAverage {ι : Type*} (A : Finset ι) (w : ι → ι → ℝ) (z : ι → ℝ)
    (K : ℝ) (hw : ∀ i ∈ A, ∀ j ∈ A, 0 ≤ w i j)
    (row : ∀ i ∈ A, ∑ j ∈ A, w i j ≤ K)
    (col : ∀ j ∈ A, ∑ i ∈ A, w i j ≤ K) :
    (∑ i ∈ A, ∑ j ∈ A, w i j * (z i * z j)) ≤ K * ∑ i ∈ A, z i ^ 2 := by
  have h : (∑ i ∈ A, ∑ j ∈ A, w i j * (z i * z j)) ≤
      ∑ i ∈ A, ∑ j ∈ A, (w i j * z i ^ 2 + w i j * z j ^ 2) / 2 := by
    apply sum_le_sum
    intro i hi
    apply sum_le_sum
    intro j hj
    linarith only [mul_nonneg (hw i hi j hj) (sq_nonneg (z i - z j))]
  have a : (∑ i ∈ A, ∑ j ∈ A, w i j * z i ^ 2) ≤ K * ∑ i ∈ A, z i ^ 2 := by
    rw [mul_sum]
    apply sum_le_sum
    intro i hi
    rw [← sum_mul]
    exact mul_le_mul_of_nonneg_right (row i hi) (sq_nonneg _)
  have b : (∑ i ∈ A, ∑ j ∈ A, w i j * z j ^ 2) ≤ K * ∑ j ∈ A, z j ^ 2 := by
    rw [sum_comm, mul_sum]
    apply sum_le_sum
    intro j hj
    rw [← sum_mul]
    exact mul_le_mul_of_nonneg_right (col j hj) (sq_nonneg _)
  simp only [← sum_div, sum_add_distrib] at h
  linarith only [h,a,b]

theorem rootBlockDefect {ι : Type*} (A : Finset ι) (x : ι → ℝ) (y : ℝ)
    (mean : (∑ i ∈ A, x i ^ 2) = A.card * y ^ 2) :
    (∑ i ∈ A, (x i - y) ^ 2) = 2*y*(A.card*y - ∑ i ∈ A, x i) := by
  simp only [sub_sq, sum_add_distrib, sum_sub_distrib, sum_const, nsmul_eq_mul,
    ← sum_mul, ← mul_sum, mean]
  ring

theorem shiftedSlopeError (x s a b z d ε : ℝ)
    (hz : |z-a*x| ≤ ε) (hd : |d-b*(x+s)| ≤ ε) :
    |(z-d)-((a-b)*x-b*s)| ≤ 2*ε := by
  obtain ⟨hz₁,hz₂⟩ := abs_le.mp hz
  obtain ⟨hd₁,hd₂⟩ := abs_le.mp hd
  apply abs_le.mpr
  constructor <;> linarith

theorem slopeFiberWidth (x y a b s w ε : ℝ)
    (hx : |(a-b)*x-b*s-w| ≤ ε) (hy : |(a-b)*y-b*s-w| ≤ ε) :
    |a-b| * |x-y| ≤ 2*ε := by
  rw [← abs_mul]
  obtain ⟨hx₁,hx₂⟩ := abs_le.mp hx
  obtain ⟨hy₁,hy₂⟩ := abs_le.mp hy
  apply abs_le.mpr
  constructor <;> linarith

/- §§176–184. Centers, changes of order and equal-value subdivision. -/
theorem spreadCost (a b k : ℝ) (h : 0 ≤ b-a) (hk : 0 < k) :
    2 * min k (b-a) / k ≤ 2 * (b-a) / k ∧ 0 ≤ 2 * min k (b-a) / k := by
  exact ⟨div_le_div_of_nonneg_right (by linarith [min_le_right k (b-a)]) hk.le,
    div_nonneg (mul_nonneg (by norm_num) (le_min hk.le h)) hk.le⟩

theorem directedCross (k z d : ℤ) :
    (0 < k ∧ k + d - z < 0) ↔ (0 < k ∧ k < z - d) := by omega

theorem centerMeanError (l x y a b m ε : ℝ)
    (outer : (l+2)*y = l*x+a+b) (ha : |a+b-2*m| ≤ 2*ε)
    (hx : |x-m| ≤ ε) : |(l+2)*(y-x)| ≤ 4*ε := by
  obtain ⟨a₁,a₂⟩ := abs_le.mp ha
  obtain ⟨x₁,x₂⟩ := abs_le.mp hx
  apply abs_le.mpr
  constructor <;> linarith

theorem meanMotion (l x y a d : ℝ) (h : (l+1)*y = l*x+a)
    (h₁ : x ≤ a) (h₂ : a ≤ x+d) :
    0 ≤ (l+1)*(y-x) ∧ (l+1)*(y-x) ≤ d := by constructor <;> linarith

theorem fejerDefectOrder (L K x : ℝ) (hl : 0 < L) (hk : L ≤ K)
    (hx : 0 ≤ x) : max 0 (1-x/L) ≤ max 0 (1-x/K) := by
  exact max_le_max le_rfl (sub_le_sub_left (div_le_div_of_nonneg_left hx hl hk) _)

theorem equalValuePiece (s u v x t n : ℝ)
    (hu : 0 ≤ s+t*x-u) (hu' : s+t*x-u ≤ n)
    (hv : 0 ≤ s+(t+1)*x-v) (hv' : s+(t+1)*x-v ≤ n) :
    |v-u-x| ≤ n := by
  apply abs_le.mpr
  constructor <;> linarith

theorem recoverPieceEnds (s u h x r t n : ℝ) (ht : 0 ≤ t) (hr : t ≤ r)
    (hu : |s+t*x-u| ≤ n) (hh : |h-x| ≤ n) :
    |s-(u-t*h)| ≤ (t+1)*n ∧ |s+r*x-(u+(r-t)*h)| ≤ (r-t+1)*n := by
  obtain ⟨hu₁,hu₂⟩ := abs_le.mp hu
  obtain ⟨hh₁,hh₂⟩ := abs_le.mp hh
  have d := sub_nonneg.mpr hr
  constructor <;> apply abs_le.mpr <;> constructor <;>
    linarith [mul_le_mul_of_nonneg_left hh₁ ht, mul_le_mul_of_nonneg_left hh₂ ht,
      mul_le_mul_of_nonneg_left hh₁ d, mul_le_mul_of_nonneg_left hh₂ d]

/- §§186–193. Finite estimates used before any limiting argument. -/
theorem groupedSquare {ι : Type*} (A : Finset ι) (x : ι → ℝ) :
    (∑ i ∈ A, x i)^2 ≤ A.card * ∑ i ∈ A, (x i)^2 := by
  have h : 0 ≤ ∑ i ∈ A, ∑ j ∈ A, (x i - x j)^2 :=
    sum_nonneg fun i _ => sum_nonneg fun j _ => sq_nonneg _
  simp only [sub_sq, sum_add_distrib, sum_sub_distrib, sum_const, nsmul_eq_mul,
    ← sum_mul, ← mul_sum] at h
  nlinarith only [h]

theorem shiftedWindowError (w d a l t u v : ℝ)
    (hw : |w-l*a| ≤ u) (hd : |d-t*a| ≤ v) :
    |w-d-(l-t)*a| ≤ u+v := by
  obtain ⟨hw₁,hw₂⟩ := abs_le.mp hw
  obtain ⟨hd₁,hd₂⟩ := abs_le.mp hd
  apply abs_le.mpr
  constructor <;> linarith

theorem integerJitter (l v a b : ℝ) (h : (l+v)*b = l*a) :
    |l+v| * |a-b| = |v| * |a| := by
  rw [← abs_mul, ← abs_mul]
  congr 1
  linarith

theorem harmonicPair (m y h a : ℝ) :
    m*y/a - m*(y+h)/a = -(m*h)/a := by ring

theorem spectralCharge {ι : Type*} (A : Finset ι) (w : ι → ℝ) (d K : ℝ)
    (hd : ∀ i ∈ A, d ≤ w i) (hk : ∑ i ∈ A, w i ≤ K) :
    A.card * d ≤ K := by
  have h := (sum_le_sum hd).trans hk
  simpa only [sum_const, nsmul_eq_mul] using h

theorem keepFrequency (x y z d : ℝ) (hx : d ≤ x)
    (hy : |x-y| ≤ d/2) (hz : |y-z| ≤ d/4) : d/4 ≤ z := by
  linarith [(abs_le.mp hy).2, (abs_le.mp hz).2]

#print axioms groupedSquare
#print axioms shiftedWindowError
#print axioms integerJitter
#print axioms harmonicPair
#print axioms spectralCharge
#print axioms keepFrequency
#print axioms spreadCost
#print axioms directedCross
#print axioms centerMeanError
#print axioms meanMotion
#print axioms fejerDefectOrder
#print axioms equalValuePiece
#print axioms recoverPieceEnds
#print axioms differenceSquareCap
#print axioms endpointAverage
#print axioms rootBlockDefect
#print axioms shiftedSlopeError
#print axioms slopeFiberWidth
#print axioms twoTiltTimes
#print axioms kernelFace
#print axioms liftGrid
#print axioms diagonalTilt
#print axioms largeTranslation
#print axioms gapCurvature
#print axioms middleInjective
#print axioms oppositeShift
#print axioms commonTranslateCount
#print axioms memTranslated
#print axioms translatedDisjoint
#print axioms translatedCover
#print axioms removalCount
#print axioms totalStep
#print axioms centerTable
#print axioms orderedTable
#print axioms fourLengths
#print axioms tableGap
#print axioms tableEliminate
#print axioms alignedColumns
#print axioms gapPair
#print axioms totalDiameter
#print axioms jointRankEnergy
#print axioms rampTotal
#print axioms signedLocalization
#print axioms roundedTail
#print axioms roundedPacket
#print axioms roundedStrict
#print axioms equalFractionWindow
#print axioms squareCycle
#print axioms recoverWings
#print axioms packetSeries
#print axioms packetResidue
#print axioms packetParity
#print axioms shortTranslate
#print axioms sameRankShift
#print axioms stepBoundary
#print axioms shortShiftKernel
#print axioms twoBlockLoss
#print axioms rootZoneLoss
#print axioms sharedCorner
#print axioms outerStartRange
#print axioms completionError
#print axioms survivingRoot
#print axioms insertedLength
#print axioms incidenceSquare
#print axioms rowCellPairs
#print axioms gapMoment
#print axioms gapComb
#print axioms capTest
#print axioms shiftEnvelope
#print axioms shiftedTransfer
#print axioms boundedSingularTest
#print axioms integerShiftCost
#print axioms signedShiftFilter
#print axioms binarySkew
#print axioms smoothedResidual
#print axioms fourthToSixth
#print axioms tripleCarry
#print axioms differenceBudget
#print axioms gramRow
#print axioms halfKernelLoss
#print axioms heightExcess
#print axioms threeHeights
#print axioms threeCorrelation
#print axioms centeredTrace
#print axioms subgroupSquare
#print axioms farSign
#print axioms cubeSum
#print axioms triangularMass
#print axioms lowerMeanLoss
#print axioms excessTangent
#print axioms spectralExcess
#print axioms modeLoss
#print axioms sampledCap
#print axioms adaptiveMass
#print axioms farDeficit
#print axioms exceptionalCard
#print axioms hitSeparation
#print axioms hitProjection
#print axioms pathProjection
#print axioms triangleCard
#print axioms projectionRatio
#print axioms recoverScale
#print axioms foldedPair
#print axioms foldedCells
#print axioms matchNonzero
#print axioms discardedWindow
#print axioms localMass
#print axioms twinMatches
#print axioms periodSubtract
#print axioms periodTile
#print axioms blockSecond
#print axioms oddExpansion
#print axioms oddQuotient
#print axioms slideSplit
#print axioms slideExchange
#print axioms slideDelta
#print axioms smoothDirection
#print axioms twoSlideError
#print axioms shortPair
#print axioms centerGrowth
#print axioms windowAdvance
#print axioms driftSum
#print axioms endpointDrift
#print axioms constantGap
#print axioms countResidues
#print axioms partnerCurvature
#print axioms kernelCross
#print axioms extendBoth
#print axioms extensionGap
#print axioms lengthGap
#print axioms deleteEnds
#print axioms phasePieces
#print axioms cornerEdge
#print axioms slidingCover
#print axioms phaseLoss
#print axioms residualBand
#print axioms boxCompare
#print axioms boxRange
#print axioms cellFourth
#print axioms overlapExpand
#print axioms overlapClosed
#print axioms overlapOutside
#print axioms clusterFourth
#print axioms windowStepGap
#print axioms rowKeyUnique
#print axioms rowCount
#print axioms bandTail
#print axioms weightExponent
#print axioms incrementExchange
#print axioms incrementSeparation
#print axioms bandSquareBudget
#print axioms primeCountVariance
#print axioms slopeDetBound
#print axioms slopeDetZero
#print axioms localCap
#print axioms coverSecondMoment
#print axioms blockSquares
#print axioms tripleRankWidth
#print axioms projectedEnergy
#print axioms exteriorPoint
#print axioms exteriorDiagonal
#print axioms energyRoot
#print axioms iterate
#print axioms shorter
#print axioms removeNear
#print axioms permLower
#print axioms factorialMoment
#print axioms fiberLoss
#print axioms pathLoss
#print axioms clipStep
#print axioms residualBudget
#print axioms cubeGap
end ShiftEnergy357
