import Mathlib

/- Kernel verification and axiom evidence are produced by verify.sh. -/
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

theorem pivot_quadratic_bias_bound (l z r : ℝ)
    (hlr : l < r) (hlz : l ≤ z) (hzr : z ≤ r) :
    let bias := ((r-z)/(r-l))*l^2 + ((z-l)/(r-l))*r^2-z^2
    0 ≤ bias ∧ bias ≤ (r-l)^2/4 := by
  dsimp
  rw [pivot_quadratic_bias l z r hlr]
  constructor
  · exact mul_nonneg (sub_nonneg.mpr hlz) (sub_nonneg.mpr hzr)
  · nlinarith [sq_nonneg ((z-l)-(r-z))]

/-- Finite aggregation of individually count-preserving remaps. -/
theorem aggregate_count {ι : Type*} [Fintype ι]
    (events left right : ι → ℝ)
    (h : ∀ i, left i + right i = 1) :
    (∑ i : ι, (events i * left i + events i * right i)) = (∑ i : ι, events i) := by
  apply Finset.sum_congr rfl
  intro i _
  rw [← mul_add, h i, mul_one]

/-- Finite aggregation of individually mass-preserving remaps. -/
theorem aggregate_mass {ι : Type*} [Fintype ι]
    (events l z r left right : ι → ℝ)
    (h : ∀ i, left i * l i + right i * r i = z i) :
    (∑ i : ι, (events i * (left i * l i) + events i * (right i * r i))) =
      (∑ i : ι, events i * z i) := by
  apply Finset.sum_congr rfl
  intro i _
  rw [← mul_add, h i]

/-- A gross-loss bound is sufficient for nonnegative explicit updates. -/
theorem positive_population_step (n loss gain : ℝ)
    (h : loss ≤ n) (hg : 0 ≤ gain) : 0 ≤ n-loss+gain := by
  linarith

end DustProofObligations
#print axioms DustProofObligations.pivot_weights_nonnegative
#print axioms DustProofObligations.pivot_count
#print axioms DustProofObligations.pivot_mass
#print axioms DustProofObligations.pivot_quadratic_bias
#print axioms DustProofObligations.coalescence_mass
#print axioms DustProofObligations.coalescence_rayleigh
#print axioms DustProofObligations.pivot_quadratic_bias_bound
#print axioms DustProofObligations.aggregate_count
#print axioms DustProofObligations.aggregate_mass
#print axioms DustProofObligations.positive_population_step
