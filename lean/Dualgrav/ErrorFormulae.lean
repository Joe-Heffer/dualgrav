module

public import Dualgrav.RigidMotion
public import Mathlib.Analysis.Calculus.ContDiff.Basic
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Tactic

/-!
# Error formulae of the steady-state estimators

The written derivation is `docs/methods/error-formulae.md`. `f z v t` is the density of
one population at height `z`, velocity `v` and time `t`, and `a z t` is the true
acceleration. Nothing is assumed about what produces `a`. The estimators are those
defined in `Dualgrav.RigidMotion`.
-/

@[expose] public section

open MeasureTheory Filter Topology
open Dualgrav.RigidMotion (dz dv number pressure jeansRaw jeansCentral leastSquares)

namespace Dualgrav.ErrorFormulae

/-- The snapshot of `f` at time `t`. -/
def snap (f : ℝ → ℝ → ℝ → ℝ) (t : ℝ) : ℝ → ℝ → ℝ := fun z v => f z v t

/-- `∂f/∂t` at fixed height and velocity. -/
noncomputable def dt (f : ℝ → ℝ → ℝ → ℝ) (z v t : ℝ) : ℝ := deriv (f z v) t

/-- The collisionless Boltzmann equation in one dimension. -/
def Boltzmann (f : ℝ → ℝ → ℝ → ℝ) (a : ℝ → ℝ → ℝ) : Prop :=
  ∀ z v t, dt f z v t + v * dz (snap f t) z v + a z t * dv (snap f t) z v = 0

/-- Smoothness and decay. `f` has continuous first derivatives. Near each height and
time, `f`, `∂f/∂z` and `∂f/∂t`, each times `1 + v²`, stay below one function of velocity
that has a finite integral. -/
structure Regular (f : ℝ → ℝ → ℝ → ℝ) : Prop where
  smooth : ContDiff ℝ 1 fun p : ℝ × ℝ × ℝ => f p.1 p.2.1 p.2.2
  decay : ∀ z t, ∃ bound : ℝ → ℝ, Integrable bound ∧ ∀ᶠ p : ℝ × ℝ in 𝓝 (z, t), ∀ v,
    (1 + v ^ 2) * |f p.1 v p.2| ≤ bound v ∧
    (1 + v ^ 2) * |dz (snap f p.2) p.1 v| ≤ bound v ∧
    (1 + v ^ 2) * |dt f p.1 v p.2| ≤ bound v

/-- `ν u`, the flow of stars through a height. -/
noncomputable def flux (G : ℝ → ℝ → ℝ) (z : ℝ) : ℝ := ∫ v, v * G z v

/-- `u`, the mean velocity. -/
noncomputable def mean (G : ℝ → ℝ → ℝ) (z : ℝ) : ℝ := flux G z / number G z

variable {f : ℝ → ℝ → ℝ → ℝ} {a : ℝ → ℝ → ℝ}

/-! ### Slopes and moments -/

theorem Regular.slopes (r : Regular f) (z v t : ℝ) :
    HasDerivAt (fun y => f y v t) (dz (snap f t) z v) z ∧
    HasDerivAt (fun w => f z w t) (dv (snap f t) z v) v ∧
    HasDerivAt (f z v) (dt f z v t) t := by
  have hf : Differentiable ℝ fun p : ℝ × ℝ × ℝ => f p.1 p.2.1 p.2.2 :=
    r.smooth.differentiable one_ne_zero
  refine ⟨DifferentiableAt.hasDerivAt ?_, DifferentiableAt.hasDerivAt ?_,
    DifferentiableAt.hasDerivAt ?_⟩
  · exact (hf (z, v, t)).comp (f := fun y : ℝ => (y, v, t)) z (by fun_prop)
  · exact (hf (z, v, t)).comp (f := fun w : ℝ => (z, w, t)) v (by fun_prop)
  · exact (hf (z, v, t)).comp (f := fun s : ℝ => (z, v, s)) t (by fun_prop)

theorem Regular.continuous_slopes (r : Regular f) (z t : ℝ) :
    Continuous (fun v => f z v t) ∧ Continuous (dz (snap f t) z) ∧
    Continuous fun v => dt f z v t := by
  have hf : Differentiable ℝ fun p : ℝ × ℝ × ℝ => f p.1 p.2.1 p.2.2 :=
    r.smooth.differentiable one_ne_zero
  have hc : Continuous (fderiv ℝ fun p : ℝ × ℝ × ℝ => f p.1 p.2.1 p.2.2) :=
    r.smooth.continuous_fderiv one_ne_zero
  have alongZ : ∀ v, HasDerivAt (fun y : ℝ => (y, v, t)) ((1, 0, 0) : ℝ × ℝ × ℝ) z := fun v =>
    (hasDerivAt_id' z).prodMk ((hasDerivAt_const z v).prodMk (hasDerivAt_const z t))
  have alongT : ∀ v, HasDerivAt (fun s : ℝ => (z, v, s)) ((0, 0, 1) : ℝ × ℝ × ℝ) t := fun v =>
    (hasDerivAt_const t z).prodMk ((hasDerivAt_const t v).prodMk (hasDerivAt_id' t))
  have ez : dz (snap f t) z = fun v =>
      fderiv ℝ (fun p : ℝ × ℝ × ℝ => f p.1 p.2.1 p.2.2) (z, v, t) (1, 0, 0) :=
    by
    ext v
    have h := (hf (z, v, t)).hasFDerivAt.comp_hasDerivAt (f := fun y => (y, v, t)) z (alongZ v)
    exact h.deriv
  have et : (fun v => dt f z v t) = fun v =>
      fderiv ℝ (fun p : ℝ × ℝ × ℝ => f p.1 p.2.1 p.2.2) (z, v, t) (0, 0, 1) :=
    by
    ext v
    have h := (hf (z, v, t)).hasFDerivAt.comp_hasDerivAt (f := fun s => (z, v, s)) t (alongT v)
    exact h.deriv
  refine ⟨hf.continuous.comp (f := fun v : ℝ => (z, v, t)) (by fun_prop), ?_, ?_⟩
  · rw [ez]
    exact (hc.comp (f := fun v : ℝ => (z, v, t)) (by fun_prop)).clm_apply continuous_const
  · rw [et]
    exact (hc.comp (f := fun v : ℝ => (z, v, t)) (by fun_prop)).clm_apply continuous_const

/-- A moment with weight `m`, no larger than `1 + v²`, can be differentiated under the
integral, in height and in time. -/
theorem Regular.moment (r : Regular f) {m : ℝ → ℝ} (hm : Continuous m)
    (small : ∀ v, |m v| ≤ 1 + v ^ 2) (z t : ℝ) :
    Integrable (fun v => m v * f z v t) ∧
    Integrable (fun v => m v * dz (snap f t) z v) ∧
    Integrable (fun v => m v * dt f z v t) ∧
    HasDerivAt (fun y => ∫ v, m v * f y v t) (∫ v, m v * dz (snap f t) z v) z ∧
    HasDerivAt (fun s => ∫ v, m v * f z v s) (∫ v, m v * dt f z v t) t := by
  obtain ⟨bound, hb, near⟩ := r.decay z t
  have up : ∀ {x v : ℝ}, (1 + v ^ 2) * |x| ≤ bound v → ‖m v * x‖ ≤ bound v := by
    intro x v h
    rw [Real.norm_eq_abs, abs_mul]
    exact (mul_le_mul_of_nonneg_right (small v) (abs_nonneg x)).trans h
  have int : Integrable fun v => m v * f z v t :=
    hb.mono' (hm.mul (r.continuous_slopes z t).1).aestronglyMeasurable
      (.of_forall fun v => up (near.self_of_nhds v).1)
  have nearZ : ∀ᶠ y in 𝓝 z, ∀ v, (1 + v ^ 2) * |dz (snap f t) y v| ≤ bound v :=
    ((Continuous.prodMk_left t).tendsto z).eventually near |>.mono fun y h v => (h v).2.1
  have nearT : ∀ᶠ s in 𝓝 t, ∀ v, (1 + v ^ 2) * |dt f z v s| ≤ bound v :=
    ((Continuous.prodMk_right z).tendsto t).eventually near |>.mono fun s h v => (h v).2.2
  have inZ := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume)
    (F := fun y v => m v * f y v t) (F' := fun y v => m v * dz (snap f t) y v) nearZ
    (.of_forall fun y => (hm.mul (r.continuous_slopes y t).1).aestronglyMeasurable) int
    (hm.mul (r.continuous_slopes z t).2.1).aestronglyMeasurable
    (.of_forall fun v y hy => up (hy v)) hb
    (.of_forall fun v y _ => (r.slopes y v t).1.const_mul (m v))
  have inT := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume)
    (F := fun s v => m v * f z v s) (F' := fun s v => m v * dt f z v s) nearT
    (.of_forall fun s => (hm.mul (r.continuous_slopes z s).1).aestronglyMeasurable) int
    (hm.mul (r.continuous_slopes z t).2.2).aestronglyMeasurable
    (.of_forall fun v s hs => up (hs v)) hb
    (.of_forall fun v s _ => (r.slopes z v s).2.2.const_mul (m v))
  exact ⟨int, inZ.1, inT.1, inZ.2, inT.2⟩

theorem small_one (v : ℝ) : |(1 : ℝ)| ≤ 1 + v ^ 2 := by
  rw [abs_one]
  nlinarith [sq_nonneg v]

theorem small_id (v : ℝ) : |v| ≤ 1 + v ^ 2 := by
  rw [← sq_abs v]
  nlinarith [sq_nonneg (|v| - 1), abs_nonneg v]

theorem small_sq (v : ℝ) : |v ^ 2| ≤ 1 + v ^ 2 := by
  rw [abs_of_nonneg (sq_nonneg v)]
  linarith

/-- Slopes of the number density, the flow and the pressure. -/
theorem Regular.number_flux_pressure (r : Regular f) (z t : ℝ) :
    HasDerivAt (number (snap f t)) (∫ v, dz (snap f t) z v) z ∧
    HasDerivAt (fun s => number (snap f s) z) (∫ v, dt f z v t) t ∧
    HasDerivAt (flux (snap f t)) (∫ v, v * dz (snap f t) z v) z ∧
    HasDerivAt (fun s => flux (snap f s) z) (∫ v, v * dt f z v t) t ∧
    HasDerivAt (pressure (snap f t)) (∫ v, v ^ 2 * dz (snap f t) z v) z := by
  obtain ⟨-, -, -, z0, t0⟩ := r.moment continuous_const small_one z t
  obtain ⟨-, -, -, z1, t1⟩ := r.moment continuous_id small_id z t
  obtain ⟨-, -, -, z2, -⟩ := r.moment (continuous_pow 2) small_sq z t
  simp only [one_mul] at z0 t0
  exact ⟨z0, t0, z1, t1, z2⟩

/-! ### Continuity and momentum equations -/

/-- **Continuity equation:** `∂ν/∂t + ∂(νu)/∂z = 0`. -/
theorem continuity (r : Regular f) (eq : Boltzmann f a) (z t : ℝ) :
    deriv (fun s => number (snap f s) z) t + deriv (flux (snap f t)) z = 0 := by
  obtain ⟨-, t0, z1, -, -⟩ := r.number_flux_pressure z t
  obtain ⟨i0, -, it, -, -⟩ := r.moment continuous_const small_one z t
  obtain ⟨-, iz, -, -, -⟩ := r.moment continuous_id small_id z t
  simp only [one_mul] at i0 it
  simp only [id] at iz
  rw [t0.deriv, z1.deriv, ← integral_add it iz]
  have pt : ∀ v, dt f z v t + v * dz (snap f t) z v = -a z t * dv (snap f t) z v :=
    fun v => by linear_combination eq z v t
  by_cases ha : a z t = 0
  · simp [pt, ha]
  have iv : Integrable (dv (snap f t) z) := by
    refine ((it.add iz).const_mul (-(a z t)⁻¹)).congr (.of_forall fun v => ?_)
    simp only [Pi.add_apply, pt]
    field_simp
  simp only [pt]
  rw [integral_const_mul, integral_eq_zero_of_hasDerivAt_of_integrable
    (fun v => (r.slopes z v t).2.1) iv i0, mul_zero]

/-- **Momentum equation:** `∂(νu)/∂t + ∂(ν⟨v²⟩)/∂z = a ν`. -/
theorem momentum (r : Regular f) (eq : Boltzmann f a) (z t : ℝ) :
    deriv (fun s => flux (snap f s) z) t + deriv (pressure (snap f t)) z
      = a z t * number (snap f t) z := by
  obtain ⟨-, -, -, t1, z2⟩ := r.number_flux_pressure z t
  obtain ⟨i0, -, -, -, -⟩ := r.moment continuous_const small_one z t
  obtain ⟨i1, -, it, -, -⟩ := r.moment continuous_id small_id z t
  obtain ⟨-, iz, -, -, -⟩ := r.moment (continuous_pow 2) small_sq z t
  simp only [id] at i1 it
  rw [t1.deriv, z2.deriv, ← integral_add it iz]
  have pt : ∀ v, v * dt f z v t + v ^ 2 * dz (snap f t) z v
      = -a z t * (v * dv (snap f t) z v) :=
    fun v => by linear_combination v * eq z v t
  by_cases ha : a z t = 0
  · simp [pt, ha]
  have iv : Integrable fun v => v * dv (snap f t) z v := by
    refine ((it.add iz).const_mul (-(a z t)⁻¹)).congr (.of_forall fun v => ?_)
    simp only [Pi.add_apply, pt]
    field_simp
  have parts : ∫ v, v * dv (snap f t) z v = -∫ v, 1 * f z v t :=
    integral_mul_deriv_eq_deriv_mul_of_integrable (u := fun v => v) (u' := fun _ => 1)
      (fun v _ => hasDerivAt_id v) (fun v _ => (r.slopes z v t).2.1) iv i0 i1
  simp only [pt]
  rw [integral_const_mul, parts, number]
  simp [snap]

/-! ### Jeans -/

/-- **Error of the Jeans estimate from `⟨v²⟩`:** `-∂u/∂t - u ∂(ln ν)/∂t`. -/
theorem jeansRaw_error (r : Regular f) (eq : Boltzmann f a) (z t : ℝ)
    (stars : number (snap f t) z ≠ 0) :
    jeansRaw (snap f t) z - a z t
      = -deriv (fun s => mean (snap f s) z) t
        - mean (snap f t) z * deriv (fun s => Real.log (number (snap f s) z)) t := by
  obtain ⟨-, t0, -, t1, -⟩ := r.number_flux_pressure z t
  have hu := (t1.fun_div t0 stars).deriv
  have hl := (t0.log stars).deriv
  have hm := momentum r eq z t
  rw [t1.deriv] at hm
  simp only [mean]
  rw [hu, hl, jeansRaw]
  field_simp
  linear_combination number (snap f t) z * hm

/-- **Error of the Jeans estimate from the variance:** `-∂u/∂t - u ∂u/∂z`. -/
theorem jeansCentral_error (r : Regular f) (eq : Boltzmann f a) (z t : ℝ)
    (stars : number (snap f t) z ≠ 0) :
    jeansCentral (snap f t) z - a z t
      = -deriv (fun s => mean (snap f s) z) t
        - mean (snap f t) z * deriv (mean (snap f t)) z := by
  obtain ⟨z0, t0, z1, t1, z2⟩ := r.number_flux_pressure z t
  have hut := (t1.fun_div t0 stars).deriv
  have huz : deriv (mean (snap f t)) z = _ := (z1.fun_div z0 stars).deriv
  have hp := (z2.fun_sub ((z1.fun_pow 2).fun_div z0 stars)).deriv
  have hm := momentum r eq z t
  have hc := continuity r eq z t
  rw [t1.deriv, z2.deriv] at hm
  rw [t0.deriv, z1.deriv] at hc
  have e : jeansCentral (snap f t) z = deriv (fun y => pressure (snap f t) y
      - flux (snap f t) y ^ 2 / number (snap f t) y) z / number (snap f t) z := rfl
  rw [e, hp, huz]
  simp only [mean]
  rw [hut]
  field_simp
  linear_combination number (snap f t) z ^ 2 * hm
    - number (snap f t) z * flux (snap f t) z * hc

/-! ### Least squares -/

/-- **Error of the least-squares estimate,** for any weight `W` and any way `μ` of adding
over velocity, such as an integral or a sum over a grid. It needs no decay. The
Boltzmann equation is needed only at this height and time. -/
theorem weightedFit_error (μ : Measure ℝ) (W ft fz fv : ℝ → ℝ) (a : ℝ)
    (eq : ∀ v, ft v + v * fz v + a * fv v = 0)
    (fixed : ∫ v, fv v ^ 2 * W v ∂μ ≠ 0)
    (cross : Integrable (fun v => ft v * fv v * W v) μ) :
    -(∫ v, v * fz v * fv v * W v ∂μ) / (∫ v, fv v ^ 2 * W v ∂μ) - a
      = (∫ v, ft v * fv v * W v ∂μ) / ∫ v, fv v ^ 2 * W v ∂μ := by
  have square : Integrable (fun v => fv v ^ 2 * W v) μ :=
    not_imp_comm.mp integral_undef fixed
  have top : ∫ v, v * fz v * fv v * W v ∂μ
      = -(∫ v, ft v * fv v * W v ∂μ) - a * ∫ v, fv v ^ 2 * W v ∂μ := by
    rw [← integral_const_mul, ← integral_neg,
      ← integral_sub (f := fun v => -(ft v * fv v * W v)) cross.neg (square.const_mul a)]
    congr 1
    ext v
    linear_combination (fv v * W v) * eq v
  rw [top]
  field_simp
  ring

/-- The same for the estimator `leastSquares`, whose weight is a function `g` of the
density, such as `1/f` with a limit where `f` is small. -/
theorem leastSquares_error (eq : Boltzmann f a) (g : ℝ → ℝ) (z t : ℝ)
    (fixed : ∫ v, dv (snap f t) z v ^ 2 * g (f z v t) ≠ 0)
    (cross : Integrable fun v => dt f z v t * dv (snap f t) z v * g (f z v t)) :
    leastSquares g (snap f t) z - a z t
      = (∫ v, dt f z v t * dv (snap f t) z v * g (f z v t))
        / ∫ v, dv (snap f t) z v ^ 2 * g (f z v t) :=
  weightedFit_error volume (fun v => g (f z v t)) (fun v => dt f z v t)
    (dz (snap f t) z) (dv (snap f t) z) (a z t) (fun v => eq z v t) fixed cross

/-! ### The assumptions can be met

A disc that swings through the plane satisfies every assumption, and its error is not
zero. The assumptions therefore do not contradict each other. -/

/-- A Gaussian disc whose centre is at height `sin t` and moves at velocity `cos t`. -/
noncomputable def swinging (z v t : ℝ) : ℝ :=
  Real.exp (-((z - Real.sin t) ^ 2 + (v - Real.cos t) ^ 2) / 2)

theorem swinging_slopes (z v t : ℝ) :
    dz (snap swinging t) z v = -(z - Real.sin t) * swinging z v t ∧
    dv (snap swinging t) z v = -(v - Real.cos t) * swinging z v t ∧
    dt swinging z v t = ((z - Real.sin t) * Real.cos t - (v - Real.cos t) * Real.sin t)
      * swinging z v t := by
  have hz : HasDerivAt (fun y => y - Real.sin t) 1 z := (hasDerivAt_id' z).sub_const _
  have hv : HasDerivAt (fun w => w - Real.cos t) 1 v := (hasDerivAt_id' v).sub_const _
  have hs := (Real.hasDerivAt_sin t).const_sub z
  have hc := (Real.hasDerivAt_cos t).const_sub v
  refine ⟨?_, ?_, ?_⟩
  · refine (((((hz.fun_pow 2).add_const ((v - Real.cos t) ^ 2)).fun_neg).div_const
      2).exp).deriv.trans ?_
    simp only [swinging]
    push_cast
    ring
  · refine (((((hv.fun_pow 2).const_add ((z - Real.sin t) ^ 2)).fun_neg).div_const
      2).exp).deriv.trans ?_
    simp only [swinging]
    push_cast
    ring
  · refine (((((hs.fun_pow 2).fun_add (hc.fun_pow 2)).fun_neg).div_const
      2).exp).deriv.trans ?_
    simp only [swinging]
    push_cast
    ring

theorem swinging_boltzmann : Boltzmann swinging fun z _ => -z := by
  intro z v t
  obtain ⟨hz, hv, ht⟩ := swinging_slopes z v t
  rw [hz, hv, ht]
  ring

theorem swinging_regular : Regular swinging := by
  refine ⟨?_, fun z t => ?_⟩
  · have := Real.contDiff_sin (n := 1)
    have := Real.contDiff_cos (n := 1)
    unfold swinging
    fun_prop
  let gauss : ℝ → ℝ := fun v => Real.exp (1 / 2) * Real.exp (-(1 / 4) * v ^ 2)
  refine ⟨fun v => (1 + v ^ 2) * ((|z| + 4 + v ^ 2) * gauss v), ?_, ?_⟩
  · have power : ∀ n : ℕ, Integrable fun v : ℝ => v ^ n * Real.exp (-(1 / 4) * v ^ 2) := by
      intro n
      have := integrable_rpow_mul_exp_neg_mul_sq (b := 1 / 4) (by norm_num) (s := (n : ℝ))
        (by linarith [n.cast_nonneg (α := ℝ)])
      simpa only [Real.rpow_natCast] using this
    refine ((((power 0).const_mul (|z| + 4)).add ((power 2).const_mul (|z| + 5))).add
      (power 4)).const_mul (Real.exp (1 / 2)) |>.congr (.of_forall fun v => ?_)
    simp only [Pi.add_apply, gauss]
    ring
  have near : ∀ᶠ p : ℝ × ℝ in 𝓝 (z, t), |p.1| < |z| + 1 :=
    (continuous_abs.comp continuous_fst).continuousAt.eventually_lt continuousAt_const
      (by simp)
  filter_upwards [near] with p hp v
  obtain ⟨hz, -, ht⟩ := swinging_slopes p.1 v p.2
  have hs := Real.abs_sin_le_one p.2
  have hc := Real.abs_cos_le_one p.2
  have small : swinging p.1 v p.2 ≤ gauss v := by
    simp only [swinging, gauss, ← Real.exp_add]
    refine Real.exp_le_exp.mpr ?_
    nlinarith [sq_nonneg (p.1 - Real.sin p.2), sq_nonneg (v - 2 * Real.cos p.2),
      Real.sin_sq_add_cos_sq p.2, sq_nonneg (Real.sin p.2)]
  have pos : 0 < swinging p.1 v p.2 := Real.exp_pos _
  have hX : |p.1 - Real.sin p.2| ≤ |z| + 2 := by linarith [abs_sub p.1 (Real.sin p.2)]
  have hW : |v - Real.cos p.2| ≤ |v| + 1 := by linarith [abs_sub v (Real.cos p.2)]
  have hv : |v| ≤ 1 + v ^ 2 := small_id v
  have weight : ∀ {x : ℝ}, |x| ≤ |z| + 4 + v ^ 2 →
      (1 + v ^ 2) * |x * swinging p.1 v p.2| ≤ (1 + v ^ 2) * ((|z| + 4 + v ^ 2) * gauss v) := by
    intro x hx
    rw [abs_mul, abs_of_pos pos]
    gcongr
  refine ⟨?_, ?_, ?_⟩
  · have := weight (x := 1) (by rw [abs_one]; nlinarith [abs_nonneg z, sq_nonneg v])
    simpa using this
  · rw [hz]
    exact weight (by rw [abs_neg]; nlinarith [sq_nonneg v])
  · rw [ht]
    refine weight ((abs_sub _ _).trans ?_)
    rw [abs_mul, abs_mul]
    have h1 := mul_le_of_le_one_right (abs_nonneg (p.1 - Real.sin p.2)) hc
    have h2 := mul_le_of_le_one_right (abs_nonneg (v - Real.cos p.2)) hs
    linarith

/-- The mean velocity is `cos t` at every height, and the error from the variance is
`sin t`. -/
theorem swinging_error (z t : ℝ) :
    jeansCentral (snap swinging t) z - -z = Real.sin t := by
  have split : ∀ y s v, swinging y v s
      = Real.exp (-(y - Real.sin s) ^ 2 / 2) * Real.exp (-(1 / 2) * (v - Real.cos s) ^ 2) := by
    intro y s v
    rw [swinging, ← Real.exp_add]
    congr 1
    ring
  have total : ∀ y s, 0 < number (snap swinging s) y := by
    intro y s
    have i := (swinging_regular.moment continuous_const small_one y s).1
    simp only [one_mul] at i
    exact integral_pos_of_integrable_nonneg_ne_zero (x := 0)
      (swinging_regular.continuous_slopes y s).1 i (fun v => (Real.exp_pos _).le)
      (Real.exp_pos _).ne'
  have hu : ∀ y s, mean (snap swinging s) y = Real.cos s := by
    intro y s
    have i0 := (swinging_regular.moment continuous_const small_one y s).1
    have i1 := (swinging_regular.moment continuous_id small_id y s).1
    simp only [one_mul] at i0
    simp only [id] at i1
    have odd : ∫ v, (v - Real.cos s) * swinging y v s = 0 := by
      have := integral_sub_right_eq_self (μ := volume) (fun w : ℝ =>
        w * (Real.exp (-(y - Real.sin s) ^ 2 / 2) * Real.exp (-(1 / 2) * w ^ 2))) (Real.cos s)
      simp only [split]
      rw [this]
      exact RigidMotion.integral_eq_zero_of_odd fun w => by rw [neg_sq]; ring
    have expand : ∫ v, (v - Real.cos s) * swinging y v s
        = flux (snap swinging s) y - Real.cos s * number (snap swinging s) y := by
      simp only [sub_mul]
      rw [integral_sub i1 (i0.const_mul _), integral_const_mul]
      rfl
    rw [mean, div_eq_iff (total y s).ne']
    linarith
  have := jeansCentral_error swinging_regular swinging_boltzmann z t (total z t).ne'
  have flat : mean (snap swinging t) = fun _ => Real.cos t := funext fun y => hu y t
  simp only [hu, flat] at this
  simpa using this

end Dualgrav.ErrorFormulae
