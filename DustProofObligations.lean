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

/-- Two equal-amplitude coherent contributions: Cartesian complex representation.
The bound does not depend on a choice of trigonometric parametrization. -/
theorem coherent_pair_bound (c s : ℝ) (h : c^2+s^2=1) :
    0 ≤ (1+c)^2+s^2 ∧ (1+c)^2+s^2 ≤ 4 := by
  have hc : c ≤ 1 := by nlinarith [sq_nonneg s]
  constructor
  · positivity
  · nlinarith

/-- The conditional cross-section blend preserves normalization when each
component is normalized. Abstract scalar identity used by the phase tree. -/
theorem blend_normalization (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : 0 < a+b) : a/(a+b)+b/(a+b)=1 := by
  field_simp [ne_of_gt h] <;> ring

/-- Convex phase compression preserves any affine angular moment. -/
theorem blend_moment (w p q a b : ℝ) :
    (1-w)*(a*p)+w*(a*q)+b = a*((1-w)*p+w*q)+b := by ring

/-- Local error is controlled by the scattering-weighted component errors. -/
theorem blend_error_bound (w x y ex ey : ℝ)
    (hw : 0 ≤ w) (hw1 : w ≤ 1)
    (hx : |x| ≤ ex) (hy : |y| ≤ ey) :
    |(1-w)*x+w*y| ≤ (1-w)*ex+w*ey := by
  have hw0 : 0 ≤ 1-w := sub_nonneg.mpr hw1
  calc
    |(1-w)*x+w*y| ≤ |(1-w)*x|+|w*y| := abs_add_le _ _
    _ = (1-w)*|x|+w*|y| := by rw [abs_mul, abs_mul, abs_of_nonneg hw0, abs_of_nonneg hw]
    _ ≤ (1-w)*ex+w*ey :=
      add_le_add (mul_le_mul_of_nonneg_left hx hw0) (mul_le_mul_of_nonneg_left hy hw)

/-- Weighted optical coefficients retain the single-particle energy identity. -/
theorem aggregate_optical_balance {ι : Type*} [Fintype ι]
    (w e a s : ι → ℝ) (h : ∀ i, e i = a i+s i) :
    (∑ i : ι, w i*e i) = (∑ i : ι, w i*a i)+(∑ i : ι, w i*s i) := by
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  rw [h i, mul_add]

/-- One discrete mass fraction gives the corresponding number density. -/
theorem mass_fraction_reconstruction (c f m : ℝ) (hm : 0 < m) :
    (c*f/m)*m = c*f := by
  field_simp [ne_of_gt hm]

/-- Finite mass-fraction conversion preserves total concentration. -/
theorem cloud_mass_reconstruction {ι : Type*} [Fintype ι]
    (c : ℝ) (f m : ι → ℝ) (hm : ∀ i, 0 < m i)
    (hf : (∑ i : ι, f i) = 1) :
    (∑ i : ι, (c*f i/m i)*m i) = c := by
  calc
    (∑ i : ι, (c*f i/m i)*m i) = (∑ i : ι, c*f i) := by
      apply Finset.sum_congr rfl
      intro i _
      exact mass_fraction_reconstruction c (f i) (m i) (hm i)
    _ = c * (∑ i : ι, f i) := by rw [Finset.mul_sum]
    _ = c := by rw [hf, mul_one]

/-- Solid fraction is a ratio of mass concentration and intrinsic density. -/
theorem cloud_solid_fraction (c ρ : ℝ) (hρ : 0 < ρ)
    (hc : 0 ≤ c) (hcρ : c ≤ ρ) :
    0 ≤ c/ρ ∧ c/ρ ≤ 1 := by
  constructor
  · exact div_nonneg hc (le_of_lt hρ)
  · exact (div_le_iff₀ hρ).2 (by simpa using hcρ)

/-- Scaling the representative volume does not change density. -/
theorem population_volume_scaling (n v : ℝ) (hv : 0 < v) :
    n*v/v = n := by field_simp [ne_of_gt hv]

/-- Number-weighted optical coefficients do not depend on the representative volume.
The cross sections are supplied, not proved to solve Maxwell's equations. -/
theorem population_optics_scaling {ι : Type*} [Fintype ι]
    (n σ : ι → ℝ) (v : ℝ) (hv : 0 < v) :
    (∑ i : ι, (n i*v)*σ i/v) = (∑ i : ι, n i*σ i) := by
  apply Finset.sum_congr rfl
  intro i _
  field_simp [ne_of_gt hv]

theorem optical_depth_nonnegative (β l : ℝ) (hb : 0 ≤ β) (hl : 0 ≤ l) :
    0 ≤ β*l := mul_nonneg hb hl

/-- Direct (uncollided) Beer–Lambert transmission for nonnegative optical depth. -/
theorem direct_transmission_bounds (τ : ℝ) (h : 0 ≤ τ) :
    0 < Real.exp (-τ) ∧ Real.exp (-τ) ≤ 1 := by
  constructor
  · exact Real.exp_pos _
  · calc
      Real.exp (-τ) ≤ Real.exp 0 := Real.exp_le_exp.mpr (by linarith)
      _ = 1 := Real.exp_zero

theorem direct_transmission_composition (a b : ℝ) :
    Real.exp (-(a+b)) = Real.exp (-a)*Real.exp (-b) := by
  rw [← Real.exp_add]
  congr 1
  ring

theorem direct_transmission_monotone (a b : ℝ) (h : a ≤ b) :
    Real.exp (-b) ≤ Real.exp (-a) :=
  Real.exp_le_exp.mpr (by linarith)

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

#print axioms DustProofObligations.coherent_pair_bound
#print axioms DustProofObligations.blend_normalization
#print axioms DustProofObligations.blend_moment
#print axioms DustProofObligations.blend_error_bound
#print axioms DustProofObligations.aggregate_optical_balance

#print axioms DustProofObligations.mass_fraction_reconstruction
#print axioms DustProofObligations.cloud_mass_reconstruction
#print axioms DustProofObligations.cloud_solid_fraction
#print axioms DustProofObligations.population_volume_scaling
#print axioms DustProofObligations.population_optics_scaling
#print axioms DustProofObligations.optical_depth_nonnegative
#print axioms DustProofObligations.direct_transmission_bounds
#print axioms DustProofObligations.direct_transmission_composition
#print axioms DustProofObligations.direct_transmission_monotone
