import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace MixedSpectrum357

theorem cancellation (p u v : ℝ) :
    (2*p/3+p^2/3)-2*(5*p/12+7*p^2/12+u^2/12)+
    (p/3+2*p^2/3+u^2/6+v^2/24) = p*(1-p)/6+v^2/24 := by ring

theorem residual (p mass squares : ℝ) (hm : mass ≤ 1) (hp : 0 ≤ p)
    (hs : squares ≤ p*mass) : p*(1-mass) ≤ p-squares ∧ 0 ≤ p-squares := by
  constructor <;> nlinarith

theorem multipleGap (p z K S : ℝ) (hs : 0 < S)
    (h : (K+1)*p-S*(p-z) ≤ 1) : ((K+1)*p-1)/S ≤ p-z := by
  apply (div_le_iff₀ hs).mpr
  nlinarith

theorem smallMass (p D k rational moving total large : ℝ)
    (hr : D = p-rational) (hm : moving ≤ (1-k)*D)
    (ht : total = 2*p/3) (hl : large ≤ 2*(rational+moving)/3) :
    2*k*D/3 ≤ total-large := by nlinarith

#print axioms cancellation
#print axioms residual
#print axioms multipleGap
#print axioms smallMass
end MixedSpectrum357
