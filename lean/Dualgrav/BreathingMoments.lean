module

public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.Tactic

/-!
# Moments of a breathing mode in a uniform halo

This formalises the exact initial moments for the breathing-mode distribution of
Banik, Widrow and Dodelson (2017), section 2.2, in a uniform halo of vertical
frequency `ω` and velocity dispersion `σ`.

In energy–angle coordinates `(E, θ)`, the phase-space area element is
`dz dv = (1 / ω) dE dθ`, with `E ∈ (0, ∞)` and `θ ∈ [0, 2π]`. `energy_eq` and
`jacobian_eq` check the coordinates and the size of this factor. The moments are
stated as integrals over `E` and `θ`. That these equal integrals over `z` and `v` is
the usual change of variables, which is not proved here. The steady isothermal
background is `f0` and the breathing perturbation is `f1 = ε E (df0 / dE) cos(2θ - γ)`.

This matches the symbolic check in `tests/test_symbolic.py`. The sign of `ε cos γ` is
`+` in `mean_speed_sq` and `-` in `mean_height_sq`, the opposite of the paper's section
2.2. Both terms are zero at `γ = π / 2`, the phase simulated in
`scripts/banik_figures.py`.
-/

@[expose] public section

open MeasureTheory Filter Topology

namespace Dualgrav.BreathingMoments

/-- Steady isothermal distribution in energy–angle coordinates. -/
noncomputable def f0 (ω σ E : ℝ) : ℝ :=
  ω / (2 * Real.pi * σ ^ 2) * Real.exp (-E / σ ^ 2)

/-- First-order breathing perturbation `ε E (df₀/dE) cos(2θ - γ)`. -/
noncomputable def f1 (ω σ ε γ E θ : ℝ) : ℝ :=
  -(ε * E / σ ^ 2) * f0 ω σ E * Real.cos (2 * θ - γ)

/-- Vertical height `z = √(2E) / ω cos θ` in a uniform halo. -/
noncomputable def height (ω E θ : ℝ) : ℝ :=
  Real.sqrt (2 * E) / ω * Real.cos θ

/-- Vertical velocity `v = -√(2E) sin θ` in a uniform halo. -/
noncomputable def speed (E θ : ℝ) : ℝ :=
  -Real.sqrt (2 * E) * Real.sin θ

/-! ### Small derivative and integrability helpers -/

private theorem hasDerivAt_neg_div (σ E : ℝ) :
    HasDerivAt (fun x : ℝ => -x / σ ^ 2) (-1 / σ ^ 2) E := by
  convert (hasDerivAt_id' E).neg.div_const (σ ^ 2) using 1

private theorem hasDerivAt_exp_neg_div (σ E : ℝ) :
    HasDerivAt (fun x : ℝ => Real.exp (-x / σ ^ 2))
      (Real.exp (-E / σ ^ 2) * (-1 / σ ^ 2)) E :=
  (hasDerivAt_neg_div σ E).exp

private theorem hasDerivAt_mul_const_id (c x : ℝ) :
    HasDerivAt (fun t : ℝ => c * t) c x := by
  simpa using (hasDerivAt_id' x).const_mul c

/-! ### Energy–angle coordinates -/

/-- `E` is the energy of a star at this height and velocity in a uniform halo. -/
theorem energy_eq (ω E θ : ℝ) (hω : ω ≠ 0) (hE : 0 ≤ E) :
    speed E θ ^ 2 / 2 + ω ^ 2 * height ω E θ ^ 2 / 2 = E := by
  have hroot : Real.sqrt (2 * E) ^ 2 = 2 * E := Real.sq_sqrt (by linarith)
  have hpyth := Real.sin_sq_add_cos_sq θ
  unfold speed height
  field_simp
  linear_combination (Real.sin θ ^ 2 + Real.cos θ ^ 2) * hroot + 2 * E * hpyth

private theorem hasDerivAt_sqrt_two_mul {E : ℝ} (hE : 0 < E) :
    HasDerivAt (fun x : ℝ => Real.sqrt (2 * x)) (1 / Real.sqrt (2 * E)) E := by
  have hne : 2 * E ≠ 0 := by positivity
  refine ((hasDerivAt_mul_const_id 2 E).sqrt hne).congr_deriv ?_
  field_simp

/-- The Jacobian determinant of `(E, θ) ↦ (z, v)` is `-1 / ω`, so an area `dz dv` is
`dE dθ / ω`. -/
theorem jacobian_eq (ω E θ : ℝ) (hE : 0 < E) :
    deriv (fun x => height ω x θ) E * deriv (speed E) θ -
      deriv (height ω E) θ * deriv (fun x => speed x θ) E = -1 / ω := by
  have hr : Real.sqrt (2 * E) ≠ 0 := (Real.sqrt_pos.mpr (by positivity)).ne'
  have hzE : HasDerivAt (fun x => height ω x θ)
      (1 / Real.sqrt (2 * E) / ω * Real.cos θ) E :=
    ((hasDerivAt_sqrt_two_mul hE).div_const ω).mul_const _
  have hvE : HasDerivAt (fun x => speed x θ) (-(1 / Real.sqrt (2 * E)) * Real.sin θ) E :=
    (hasDerivAt_sqrt_two_mul hE).neg.mul_const _
  have hzθ : HasDerivAt (height ω E) (Real.sqrt (2 * E) / ω * -Real.sin θ) θ :=
    (Real.hasDerivAt_cos θ).const_mul _
  have hvθ : HasDerivAt (speed E) (-Real.sqrt (2 * E) * Real.cos θ) θ :=
    (Real.hasDerivAt_sin θ).const_mul _
  rw [hzE.deriv, hvE.deriv, hzθ.deriv, hvθ.deriv]
  have hcancel : 1 / Real.sqrt (2 * E) * Real.sqrt (2 * E) = 1 := one_div_mul_cancel hr
  have hpyth := Real.sin_sq_add_cos_sq θ
  linear_combination
    (-(Real.sin θ ^ 2 + Real.cos θ ^ 2) / ω) * hcancel - 1 / ω * hpyth

/-! ### Derivative form of `f1` -/

theorem hasDerivAt_f0 (ω σ E : ℝ) :
    HasDerivAt (f0 ω σ) (-(f0 ω σ E / σ ^ 2)) E := by
  have h := (hasDerivAt_exp_neg_div σ E).const_mul (ω / (2 * Real.pi * σ ^ 2))
  refine h.congr_deriv ?_
  unfold f0
  ring

theorem f1_eq_deriv (ω σ ε γ E θ : ℝ) :
    f1 ω σ ε γ E θ = ε * E * deriv (f0 ω σ) E * Real.cos (2 * θ - γ) := by
  rw [(hasDerivAt_f0 ω σ E).deriv]
  unfold f1
  ring

/-! ### Phase integrals over `[0, 2π]` -/

private theorem integral_cos_two_sub (γ : ℝ) :
    ∫ θ in (0 : ℝ)..2 * Real.pi, Real.cos (2 * θ - γ) = 0 := by
  have hderiv : ∀ θ ∈ Set.uIcc (0 : ℝ) (2 * Real.pi),
      HasDerivAt (fun t : ℝ => Real.sin (2 * t - γ) / 2) (Real.cos (2 * θ - γ)) θ := by
    intro θ _
    have hlin : HasDerivAt (fun t : ℝ => 2 * t - γ) 2 θ :=
      (hasDerivAt_mul_const_id 2 θ).sub_const γ
    have h := ((Real.hasDerivAt_sin (2 * θ - γ)).comp θ hlin).div_const 2
    refine h.congr_deriv ?_
    ring
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv
    ((by fun_prop : Continuous _).intervalIntegrable _ _)]
  have harg : 2 * (2 * Real.pi) - γ = (2 * 0 - γ) + (2 : ℤ) * (2 * Real.pi) := by
    push_cast; ring
  rw [harg, Real.sin_add_int_mul_two_pi]
  ring

private theorem integral_cos_two :
    ∫ θ in (0 : ℝ)..2 * Real.pi, Real.cos (2 * θ) = 0 := by
  simpa using integral_cos_two_sub 0

private theorem integral_sin_two :
    ∫ θ in (0 : ℝ)..2 * Real.pi, Real.sin (2 * θ) = 0 := by
  have hderiv : ∀ θ ∈ Set.uIcc (0 : ℝ) (2 * Real.pi),
      HasDerivAt (fun t : ℝ => -Real.cos (2 * t) / 2) (Real.sin (2 * θ)) θ := by
    intro θ _
    have h := ((Real.hasDerivAt_cos (2 * θ)).comp θ (hasDerivAt_mul_const_id 2 θ)).neg.div_const 2
    refine h.congr_deriv ?_
    ring
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv
    ((by fun_prop : Continuous _).intervalIntegrable _ _)]
  have harg : (2 * (2 * Real.pi) : ℝ) = 0 + (2 : ℤ) * (2 * Real.pi) := by
    push_cast; ring
  rw [harg, Real.cos_add_int_mul_two_pi]
  simp only [mul_zero]
  ring

private theorem integral_cos_two_sub_mul_cos_two (γ : ℝ) :
    ∫ θ in (0 : ℝ)..2 * Real.pi, Real.cos (2 * θ - γ) * Real.cos (2 * θ) =
      Real.pi * Real.cos γ := by
  let F : ℝ → ℝ := fun t =>
    Real.cos γ * t / 2 + Real.cos γ * Real.sin (4 * t) / 8 -
      Real.sin γ * Real.cos (4 * t) / 8
  have hderiv : ∀ θ ∈ Set.uIcc (0 : ℝ) (2 * Real.pi),
      HasDerivAt F (Real.cos (2 * θ - γ) * Real.cos (2 * θ)) θ := by
    intro θ _
    have h4 := hasDerivAt_mul_const_id 4 θ
    have h1 : HasDerivAt (fun t : ℝ => Real.cos γ * t / 2) (Real.cos γ / 2) θ :=
      (hasDerivAt_mul_const_id (Real.cos γ) θ).div_const 2
    have h2 : HasDerivAt (fun t : ℝ => Real.cos γ * Real.sin (4 * t) / 8)
        (Real.cos γ * (Real.cos (4 * θ) * 4) / 8) θ :=
      (((Real.hasDerivAt_sin (4 * θ)).comp θ h4).const_mul (Real.cos γ)).div_const 8
    have h3 : HasDerivAt (fun t : ℝ => Real.sin γ * Real.cos (4 * t) / 8)
        (Real.sin γ * (-Real.sin (4 * θ) * 4) / 8) θ :=
      (((Real.hasDerivAt_cos (4 * θ)).comp θ h4).const_mul (Real.sin γ)).div_const 8
    refine ((h1.add h2).sub h3).congr_deriv ?_
    have h4eq : 4 * θ = 2 * (2 * θ) := by ring
    rw [h4eq, Real.cos_sub, Real.cos_two_mul, Real.sin_two_mul]
    ring
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv
    ((by fun_prop : Continuous _).intervalIntegrable _ _)]
  dsimp [F]
  have hsin : Real.sin (4 * (2 * Real.pi)) = 0 := by
    have : 4 * (2 * Real.pi) = 0 + (4 : ℤ) * (2 * Real.pi) := by push_cast; ring
    rw [this, Real.sin_add_int_mul_two_pi, Real.sin_zero]
  have hcos : Real.cos (4 * (2 * Real.pi)) = 1 := by
    have : 4 * (2 * Real.pi) = 0 + (4 : ℤ) * (2 * Real.pi) := by push_cast; ring
    rw [this, Real.cos_add_int_mul_two_pi, Real.cos_zero]
  rw [hsin, hcos]
  simp only [mul_zero, Real.sin_zero, Real.cos_zero]
  ring

private theorem integral_cos_two_sub_mul_sin_two (γ : ℝ) :
    ∫ θ in (0 : ℝ)..2 * Real.pi, Real.cos (2 * θ - γ) * Real.sin (2 * θ) =
      Real.pi * Real.sin γ := by
  let F : ℝ → ℝ := fun t =>
    Real.sin γ * t / 2 - Real.sin γ * Real.sin (4 * t) / 8 -
      Real.cos γ * Real.cos (4 * t) / 8
  have hderiv : ∀ θ ∈ Set.uIcc (0 : ℝ) (2 * Real.pi),
      HasDerivAt F (Real.cos (2 * θ - γ) * Real.sin (2 * θ)) θ := by
    intro θ _
    have h4 := hasDerivAt_mul_const_id 4 θ
    have h1 : HasDerivAt (fun t : ℝ => Real.sin γ * t / 2) (Real.sin γ / 2) θ :=
      (hasDerivAt_mul_const_id (Real.sin γ) θ).div_const 2
    have h2 : HasDerivAt (fun t : ℝ => Real.sin γ * Real.sin (4 * t) / 8)
        (Real.sin γ * (Real.cos (4 * θ) * 4) / 8) θ :=
      (((Real.hasDerivAt_sin (4 * θ)).comp θ h4).const_mul (Real.sin γ)).div_const 8
    have h3 : HasDerivAt (fun t : ℝ => Real.cos γ * Real.cos (4 * t) / 8)
        (Real.cos γ * (-Real.sin (4 * θ) * 4) / 8) θ :=
      (((Real.hasDerivAt_cos (4 * θ)).comp θ h4).const_mul (Real.cos γ)).div_const 8
    refine ((h1.sub h2).sub h3).congr_deriv ?_
    have h4eq : 4 * θ = 2 * (2 * θ) := by ring
    rw [h4eq, Real.cos_sub, Real.cos_two_mul, Real.sin_two_mul]
    have hpyth := Real.sin_sq_add_cos_sq (2 * θ)
    linear_combination -Real.sin γ * hpyth
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv
    ((by fun_prop : Continuous _).intervalIntegrable _ _)]
  dsimp [F]
  have hsin : Real.sin (4 * (2 * Real.pi)) = 0 := by
    have : 4 * (2 * Real.pi) = 0 + (4 : ℤ) * (2 * Real.pi) := by push_cast; ring
    rw [this, Real.sin_add_int_mul_two_pi, Real.sin_zero]
  have hcos : Real.cos (4 * (2 * Real.pi)) = 1 := by
    have : 4 * (2 * Real.pi) = 0 + (4 : ℤ) * (2 * Real.pi) := by push_cast; ring
    rw [this, Real.cos_add_int_mul_two_pi, Real.cos_zero]
  rw [hsin, hcos]
  simp only [mul_zero, Real.sin_zero, Real.cos_zero]
  ring

/-! ### Energy integrals over `(0, ∞)` -/

private theorem tendsto_pow_mul_exp_div (k : ℕ) {σ : ℝ} (hσ : 0 < σ) :
    Tendsto (fun E : ℝ => E ^ k * Real.exp (-E / σ ^ 2)) atTop (𝓝 0) := by
  have ha : 0 < (σ ^ 2)⁻¹ := inv_pos.mpr (pow_pos hσ 2)
  have h := (Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero k).comp
    (Filter.tendsto_id.const_mul_atTop ha)
  have hscaled := h.const_mul ((σ ^ 2) ^ k)
  rw [mul_zero] at hscaled
  refine hscaled.congr fun E => ?_
  have hne : σ ^ 2 ≠ 0 := (pow_pos hσ 2).ne'
  simp only [Function.comp_def, id_eq]
  have hexp : -((σ ^ 2)⁻¹ * E) = -E / σ ^ 2 := by ring
  rw [hexp, ← mul_assoc, ← mul_pow, ← mul_assoc, mul_inv_cancel₀ hne, one_mul]

private noncomputable def antideriv0 (σ E : ℝ) : ℝ :=
  -σ ^ 2 * Real.exp (-E / σ ^ 2)

private noncomputable def antideriv1 (σ E : ℝ) : ℝ :=
  -(σ ^ 2 * E + σ ^ 4) * Real.exp (-E / σ ^ 2)

private noncomputable def antideriv2 (σ E : ℝ) : ℝ :=
  -(σ ^ 2 * E ^ 2 + 2 * σ ^ 4 * E + 2 * σ ^ 6) * Real.exp (-E / σ ^ 2)

private theorem hasDerivAt_antideriv0 {σ : ℝ} (hσ : 0 < σ) (E : ℝ) :
    HasDerivAt (antideriv0 σ) (Real.exp (-E / σ ^ 2)) E := by
  have hne : σ ^ 2 ≠ 0 := (pow_pos hσ 2).ne'
  refine ((hasDerivAt_exp_neg_div σ E).const_mul (-σ ^ 2)).congr_deriv ?_
  field_simp [hne]

private theorem hasDerivAt_antideriv1 {σ : ℝ} (hσ : 0 < σ) (E : ℝ) :
    HasDerivAt (antideriv1 σ) (E * Real.exp (-E / σ ^ 2)) E := by
  have hne : σ ^ 2 ≠ 0 := (pow_pos hσ 2).ne'
  have hpoly : HasDerivAt (fun x : ℝ => -(σ ^ 2 * x + σ ^ 4)) (-σ ^ 2) E :=
    ((hasDerivAt_mul_const_id (σ ^ 2) E).add_const (σ ^ 4)).neg
  refine (hpoly.mul (hasDerivAt_exp_neg_div σ E)).congr_deriv ?_
  field_simp [hne]
  ring

private theorem hasDerivAt_antideriv2 {σ : ℝ} (hσ : 0 < σ) (E : ℝ) :
    HasDerivAt (antideriv2 σ) (E ^ 2 * Real.exp (-E / σ ^ 2)) E := by
  have hne : σ ^ 2 ≠ 0 := (pow_pos hσ 2).ne'
  have ha : HasDerivAt (fun x : ℝ => σ ^ 2 * x ^ 2) (σ ^ 2 * (2 * E ^ 1)) E :=
    (hasDerivAt_pow 2 E).const_mul (σ ^ 2)
  have hb : HasDerivAt (fun x : ℝ => 2 * σ ^ 4 * x) (2 * σ ^ 4) E :=
    hasDerivAt_mul_const_id (2 * σ ^ 4) E
  have hpoly : HasDerivAt (fun x : ℝ => -(σ ^ 2 * x ^ 2 + 2 * σ ^ 4 * x + 2 * σ ^ 6))
      (-(σ ^ 2 * (2 * E ^ 1) + 2 * σ ^ 4)) E :=
    ((ha.add hb).add_const (2 * σ ^ 6)).neg
  refine (hpoly.mul (hasDerivAt_exp_neg_div σ E)).congr_deriv ?_
  field_simp [hne]
  ring

private theorem tendsto_antideriv0 {σ : ℝ} (hσ : 0 < σ) :
    Tendsto (antideriv0 σ) atTop (𝓝 0) := by
  have h0 := (tendsto_pow_mul_exp_div 0 hσ).const_mul (-σ ^ 2)
  rw [mul_zero] at h0
  exact h0.congr fun E => by unfold antideriv0; ring

private theorem tendsto_antideriv1 {σ : ℝ} (hσ : 0 < σ) :
    Tendsto (antideriv1 σ) atTop (𝓝 0) := by
  have h1 := (tendsto_pow_mul_exp_div 1 hσ).const_mul (-σ ^ 2)
  have h0 := (tendsto_pow_mul_exp_div 0 hσ).const_mul (-σ ^ 4)
  have hsum := h1.add h0
  rw [mul_zero, mul_zero, add_zero] at hsum
  exact hsum.congr fun E => by unfold antideriv1; ring

private theorem tendsto_antideriv2 {σ : ℝ} (hσ : 0 < σ) :
    Tendsto (antideriv2 σ) atTop (𝓝 0) := by
  have h2 := (tendsto_pow_mul_exp_div 2 hσ).const_mul (-σ ^ 2)
  have h1 := (tendsto_pow_mul_exp_div 1 hσ).const_mul (-2 * σ ^ 4)
  have h0 := (tendsto_pow_mul_exp_div 0 hσ).const_mul (-2 * σ ^ 6)
  have hsum := (h2.add h1).add h0
  rw [mul_zero, mul_zero, mul_zero, add_zero, add_zero] at hsum
  exact hsum.congr fun E => by unfold antideriv2; ring

private theorem integral_exp_Ioi {σ : ℝ} (hσ : 0 < σ) :
    ∫ E in Set.Ioi (0 : ℝ), Real.exp (-E / σ ^ 2) = σ ^ 2 := by
  rw [integral_Ioi_of_hasDerivAt_of_nonneg (by unfold antideriv0; fun_prop)
    (fun E _ => hasDerivAt_antideriv0 hσ E)
    (fun E _ => (Real.exp_pos _).le) (tendsto_antideriv0 hσ)]
  simp [antideriv0]

private theorem integral_mul_exp_Ioi {σ : ℝ} (hσ : 0 < σ) :
    ∫ E in Set.Ioi (0 : ℝ), E * Real.exp (-E / σ ^ 2) = σ ^ 4 := by
  rw [integral_Ioi_of_hasDerivAt_of_nonneg (by unfold antideriv1; fun_prop)
    (fun E _ => hasDerivAt_antideriv1 hσ E)
    (fun E hE => mul_nonneg hE.le (Real.exp_pos _).le) (tendsto_antideriv1 hσ)]
  simp [antideriv1]

private theorem integral_sq_mul_exp_Ioi {σ : ℝ} (hσ : 0 < σ) :
    ∫ E in Set.Ioi (0 : ℝ), E ^ 2 * Real.exp (-E / σ ^ 2) = 2 * σ ^ 6 := by
  rw [integral_Ioi_of_hasDerivAt_of_nonneg (by unfold antideriv2; fun_prop)
    (fun E _ => hasDerivAt_antideriv2 hσ E)
    (fun E _ => mul_nonneg (sq_nonneg E) (Real.exp_pos _).le) (tendsto_antideriv2 hσ)]
  simp [antideriv2]

private theorem integrableOn_mul_exp_Ioi {σ : ℝ} (hσ : 0 < σ) :
    IntegrableOn (fun E : ℝ => E * Real.exp (-E / σ ^ 2)) (Set.Ioi 0) :=
  integrableOn_Ioi_deriv_of_nonneg (by unfold antideriv1; fun_prop)
    (fun E _ => hasDerivAt_antideriv1 hσ E)
    (fun E hE => mul_nonneg hE.le (Real.exp_pos _).le) (tendsto_antideriv1 hσ)

private theorem integrableOn_sq_mul_exp_Ioi {σ : ℝ} (hσ : 0 < σ) :
    IntegrableOn (fun E : ℝ => E ^ 2 * Real.exp (-E / σ ^ 2)) (Set.Ioi 0) :=
  integrableOn_Ioi_deriv_of_nonneg (by unfold antideriv2; fun_prop)
    (fun E _ => hasDerivAt_antideriv2 hσ E)
    (fun E _ => mul_nonneg (sq_nonneg E) (Real.exp_pos _).le) (tendsto_antideriv2 hσ)

/-! ### Exact initial moments -/

/-- The perturbed distribution has total mass `1` (the breathing mode adds no mass). -/
public theorem mass_eq_one (ω σ ε γ : ℝ) (hω : 0 < ω) (hσ : 0 < σ) :
    ∫ E in Set.Ioi (0 : ℝ),
      (∫ θ in (0 : ℝ)..2 * Real.pi, (f0 ω σ E + f1 ω σ ε γ E θ)) / ω = 1 := by
  have hinner : ∀ E : ℝ,
      (∫ θ in (0 : ℝ)..2 * Real.pi, (f0 ω σ E + f1 ω σ ε γ E θ)) / ω =
        (1 / σ ^ 2) * Real.exp (-E / σ ^ 2) := by
    intro E
    unfold f1
    rw [intervalIntegral.integral_add
        ((by fun_prop : Continuous _).intervalIntegrable _ _)
        ((by fun_prop : Continuous _).intervalIntegrable _ _),
      intervalIntegral.integral_const, intervalIntegral.integral_const_mul,
      integral_cos_two_sub]
    unfold f0
    have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
    have hω0 : ω ≠ 0 := hω.ne'
    have hσ0 : σ ≠ 0 := hσ.ne'
    simp only [smul_eq_mul, mul_zero, add_zero, sub_zero]
    field_simp [hpi, hω0, hσ0]
  simp_rw [hinner]
  rw [integral_const_mul, integral_exp_Ioi hσ]
  have hσ0 : σ ≠ 0 := hσ.ne'
  field_simp [hσ0]

/-- Mean squared velocity `⟨v²⟩ = σ² (1 + ε cos γ)`. -/
public theorem mean_speed_sq (ω σ ε γ : ℝ) (hω : 0 < ω) (hσ : 0 < σ) :
    ∫ E in Set.Ioi (0 : ℝ),
      (∫ θ in (0 : ℝ)..2 * Real.pi,
        (f0 ω σ E + f1 ω σ ε γ E θ) * speed E θ ^ 2) / ω =
      σ ^ 2 * (1 + ε * Real.cos γ) := by
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  have hω0 : ω ≠ 0 := hω.ne'
  have hσ0 : σ ≠ 0 := hσ.ne'
  have hinner : ∀ E ∈ Set.Ioi (0 : ℝ),
      (∫ θ in (0 : ℝ)..2 * Real.pi,
        (f0 ω σ E + f1 ω σ ε γ E θ) * speed E θ ^ 2) / ω =
        (1 / σ ^ 2) * (E * Real.exp (-E / σ ^ 2)) +
        (ε * Real.cos γ / (2 * σ ^ 4)) * (E ^ 2 * Real.exp (-E / σ ^ 2)) := by
    intro E hE
    have hsq : ∀ θ : ℝ, speed E θ ^ 2 = E * (1 - Real.cos (2 * θ)) := by
      intro θ
      unfold speed
      have h2E : 0 ≤ 2 * E := by linarith [hE.out]
      have hsin : Real.sin θ ^ 2 = (1 - Real.cos (2 * θ)) / 2 := by
        rw [Real.cos_two_mul]
        have := Real.sin_sq_add_cos_sq θ
        linarith
      calc
        (-Real.sqrt (2 * E) * Real.sin θ) ^ 2
            = Real.sqrt (2 * E) ^ 2 * Real.sin θ ^ 2 := by ring
        _ = (2 * E) * ((1 - Real.cos (2 * θ)) / 2) := by rw [Real.sq_sqrt h2E, hsin]
        _ = E * (1 - Real.cos (2 * θ)) := by ring
    have hexpand : ∀ θ : ℝ,
        (f0 ω σ E + f1 ω σ ε γ E θ) * speed E θ ^ 2 =
          (f0 ω σ E * E) * 1 -
          (f0 ω σ E * E) * Real.cos (2 * θ) -
          (ε * E ^ 2 / σ ^ 2 * f0 ω σ E) * Real.cos (2 * θ - γ) +
          (ε * E ^ 2 / σ ^ 2 * f0 ω σ E) * (Real.cos (2 * θ - γ) * Real.cos (2 * θ)) := by
      intro θ
      rw [hsq θ]
      unfold f1
      ring
    simp_rw [hexpand]
    rw [intervalIntegral.integral_add
        ((by fun_prop : Continuous _).intervalIntegrable _ _)
        ((by fun_prop : Continuous _).intervalIntegrable _ _),
      intervalIntegral.integral_sub
        ((by fun_prop : Continuous _).intervalIntegrable _ _)
        ((by fun_prop : Continuous _).intervalIntegrable _ _),
      intervalIntegral.integral_sub
        ((by fun_prop : Continuous _).intervalIntegrable _ _)
        ((by fun_prop : Continuous _).intervalIntegrable _ _),
      intervalIntegral.integral_const_mul,
      intervalIntegral.integral_const_mul,
      intervalIntegral.integral_const_mul,
      intervalIntegral.integral_const_mul,
      intervalIntegral.integral_const,
      integral_cos_two,
      integral_cos_two_sub,
      integral_cos_two_sub_mul_cos_two]
    unfold f0
    simp only [smul_eq_mul, mul_one, mul_zero, sub_zero]
    field_simp [hpi, hω0, hσ0]
  rw [setIntegral_congr_fun measurableSet_Ioi hinner]
  rw [integral_add ((integrableOn_mul_exp_Ioi hσ).const_mul _)
        ((integrableOn_sq_mul_exp_Ioi hσ).const_mul _),
    integral_const_mul, integral_const_mul,
    integral_mul_exp_Ioi hσ, integral_sq_mul_exp_Ioi hσ]
  field_simp [hσ0]

/-- Mean squared height `⟨z²⟩ = (σ² / ω²) (1 - ε cos γ)`. -/
public theorem mean_height_sq (ω σ ε γ : ℝ) (hω : 0 < ω) (hσ : 0 < σ) :
    ∫ E in Set.Ioi (0 : ℝ),
      (∫ θ in (0 : ℝ)..2 * Real.pi,
        (f0 ω σ E + f1 ω σ ε γ E θ) * height ω E θ ^ 2) / ω =
      σ ^ 2 / ω ^ 2 * (1 - ε * Real.cos γ) := by
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  have hω0 : ω ≠ 0 := hω.ne'
  have hσ0 : σ ≠ 0 := hσ.ne'
  have hinner : ∀ E ∈ Set.Ioi (0 : ℝ),
      (∫ θ in (0 : ℝ)..2 * Real.pi,
        (f0 ω σ E + f1 ω σ ε γ E θ) * height ω E θ ^ 2) / ω =
        (1 / (ω ^ 2 * σ ^ 2)) * (E * Real.exp (-E / σ ^ 2)) -
        (ε * Real.cos γ / (2 * ω ^ 2 * σ ^ 4)) * (E ^ 2 * Real.exp (-E / σ ^ 2)) := by
    intro E hE
    have hsq : ∀ θ : ℝ, height ω E θ ^ 2 = E / ω ^ 2 * (1 + Real.cos (2 * θ)) := by
      intro θ
      unfold height
      have h2E : 0 ≤ 2 * E := by linarith [hE.out]
      have hcos : Real.cos θ ^ 2 = (1 + Real.cos (2 * θ)) / 2 := by
        rw [Real.cos_two_mul]
        ring
      calc
        (Real.sqrt (2 * E) / ω * Real.cos θ) ^ 2
            = Real.sqrt (2 * E) ^ 2 / ω ^ 2 * Real.cos θ ^ 2 := by ring
        _ = (2 * E) / ω ^ 2 * ((1 + Real.cos (2 * θ)) / 2) := by rw [Real.sq_sqrt h2E, hcos]
        _ = E / ω ^ 2 * (1 + Real.cos (2 * θ)) := by ring
    have hexpand : ∀ θ : ℝ,
        (f0 ω σ E + f1 ω σ ε γ E θ) * height ω E θ ^ 2 =
          (f0 ω σ E * E / ω ^ 2) * 1 +
          (f0 ω σ E * E / ω ^ 2) * Real.cos (2 * θ) -
          (ε * E ^ 2 / (ω ^ 2 * σ ^ 2) * f0 ω σ E) * Real.cos (2 * θ - γ) -
          (ε * E ^ 2 / (ω ^ 2 * σ ^ 2) * f0 ω σ E) *
            (Real.cos (2 * θ - γ) * Real.cos (2 * θ)) := by
      intro θ
      rw [hsq θ]
      unfold f1
      ring
    simp_rw [hexpand]
    rw [intervalIntegral.integral_sub
        ((by fun_prop : Continuous _).intervalIntegrable _ _)
        ((by fun_prop : Continuous _).intervalIntegrable _ _),
      intervalIntegral.integral_sub
        ((by fun_prop : Continuous _).intervalIntegrable _ _)
        ((by fun_prop : Continuous _).intervalIntegrable _ _),
      intervalIntegral.integral_add
        ((by fun_prop : Continuous _).intervalIntegrable _ _)
        ((by fun_prop : Continuous _).intervalIntegrable _ _),
      intervalIntegral.integral_const_mul,
      intervalIntegral.integral_const_mul,
      intervalIntegral.integral_const_mul,
      intervalIntegral.integral_const_mul,
      intervalIntegral.integral_const,
      integral_cos_two,
      integral_cos_two_sub,
      integral_cos_two_sub_mul_cos_two]
    unfold f0
    simp only [smul_eq_mul, mul_one, mul_zero, add_zero, sub_zero]
    field_simp [hpi, hω0, hσ0]
  rw [setIntegral_congr_fun measurableSet_Ioi hinner]
  rw [integral_sub ((integrableOn_mul_exp_Ioi hσ).const_mul _)
        ((integrableOn_sq_mul_exp_Ioi hσ).const_mul _),
    integral_const_mul, integral_const_mul,
    integral_mul_exp_Ioi hσ, integral_sq_mul_exp_Ioi hσ]
  field_simp [hω0, hσ0]

/-- Mean product of height and velocity `⟨z v⟩ = ε σ² sin γ / ω`. -/
public theorem mean_height_speed (ω σ ε γ : ℝ) (hω : 0 < ω) (hσ : 0 < σ) :
    ∫ E in Set.Ioi (0 : ℝ),
      (∫ θ in (0 : ℝ)..2 * Real.pi,
        (f0 ω σ E + f1 ω σ ε γ E θ) * (height ω E θ * speed E θ)) / ω =
      ε * σ ^ 2 * Real.sin γ / ω := by
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  have hω0 : ω ≠ 0 := hω.ne'
  have hσ0 : σ ≠ 0 := hσ.ne'
  have hinner : ∀ E ∈ Set.Ioi (0 : ℝ),
      (∫ θ in (0 : ℝ)..2 * Real.pi,
        (f0 ω σ E + f1 ω σ ε γ E θ) * (height ω E θ * speed E θ)) / ω =
        (ε * Real.sin γ / (2 * ω * σ ^ 4)) * (E ^ 2 * Real.exp (-E / σ ^ 2)) := by
    intro E hE
    have hzv : ∀ θ : ℝ, height ω E θ * speed E θ = -(E / ω) * Real.sin (2 * θ) := by
      intro θ
      unfold height speed
      have h2E : 0 ≤ 2 * E := by linarith [hE.out]
      calc
        Real.sqrt (2 * E) / ω * Real.cos θ * (-Real.sqrt (2 * E) * Real.sin θ)
            = -(Real.sqrt (2 * E) ^ 2) / ω * (Real.sin θ * Real.cos θ) := by ring
        _ = -(2 * E) / ω * (Real.sin θ * Real.cos θ) := by rw [Real.sq_sqrt h2E]
        _ = -(E / ω) * Real.sin (2 * θ) := by rw [Real.sin_two_mul]; ring
    have hexpand : ∀ θ : ℝ,
        (f0 ω σ E + f1 ω σ ε γ E θ) * (height ω E θ * speed E θ) =
          -(f0 ω σ E * E / ω) * Real.sin (2 * θ) +
          (ε * E ^ 2 / (ω * σ ^ 2) * f0 ω σ E) *
            (Real.cos (2 * θ - γ) * Real.sin (2 * θ)) := by
      intro θ
      rw [hzv θ]
      unfold f1
      ring
    simp_rw [hexpand]
    rw [intervalIntegral.integral_add
        ((by fun_prop : Continuous _).intervalIntegrable _ _)
        ((by fun_prop : Continuous _).intervalIntegrable _ _),
      intervalIntegral.integral_const_mul,
      intervalIntegral.integral_const_mul,
      integral_sin_two,
      integral_cos_two_sub_mul_sin_two]
    unfold f0
    simp only [mul_zero, zero_add]
    field_simp [hpi, hω0, hσ0]
  rw [setIntegral_congr_fun measurableSet_Ioi hinner]
  rw [integral_const_mul, integral_sq_mul_exp_Ioi hσ]
  field_simp [hω0, hσ0]

end Dualgrav.BreathingMoments
