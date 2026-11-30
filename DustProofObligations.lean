import Mathlib

/- Draft proof obligations, not compiled in this environment. -/
namespace DustProofObligations

theorem pivot_weights_nonnegative (l z r : ℝ)
    (hlr : l < r) (hlz : l ≤ z) (hzr : z ≤ r) :
    0 ≤ (r - z) / (r - l) ∧ 0 ≤ (z - l) / (r - l) := by
  exact ⟨div_nonneg (sub_nonneg.mpr hzr) (sub_nonneg.mpr (le_of_lt hlr)),
    div_nonneg (sub_nonneg.mpr hlz) (sub_nonneg.mpr (le_of_lt hlr))⟩

theorem pivot_count (l z r : ℝ) (hlr : l < r) :
    (r - z) / (r - l) + (z - l) / (r - l) = 1 := by
  have h : r - l ≠ 0 := ne_of_gt (sub_pos.mpr hlr)
  field_simp [h] <;> ring

theorem pivot_mass (l z r : ℝ) (hlr : l < r) :
    ((r - z) / (r - l)) * l + ((z - l) / (r - l)) * r = z := by
  have h : r - l ≠ 0 := ne_of_gt (sub_pos.mpr hlr)
  field_simp [h] <;> ring

theorem pivot_quadratic_bias (l z r : ℝ) (hlr : l < r) :
    ((r - z) / (r - l)) * l^2 + ((z - l) / (r - l)) * r^2 - z^2 =
      (z - l) * (r - z) := by
  have h : r - l ≠ 0 := ne_of_gt (sub_pos.mpr hlr)
  field_simp [h] <;> ring

theorem coalescence_mass (x y : ℝ) : (x + y) - x - y = 0 := by ring

theorem coalescence_rayleigh (x y : ℝ) : (x+y)^2-x^2-y^2=2*x*y := by ring

end DustProofObligations
#print axioms DustProofObligations.pivot_weights_nonnegative
#print axioms DustProofObligations.pivot_count
#print axioms DustProofObligations.pivot_mass
#print axioms DustProofObligations.pivot_quadratic_bias
#print axioms DustProofObligations.coalescence_mass
#print axioms DustProofObligations.coalescence_rayleigh
