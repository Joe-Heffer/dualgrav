module

public import Mathlib.Analysis.Calculus.Deriv.Basic
public import Mathlib.MeasureTheory.Integral.Bochner.Set
public import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Prod
import Mathlib.Analysis.Calculus.Deriv.Shift
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.MeasureTheory.Group.Integral
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.Tactic

/-!
# A uniformly kicked disc moves as a rigid body

The written proof is `docs/methods/rigid-motion.md`. `F k x w` is the starting
density of population `k`, weighted by mass, at height `x` and velocity `w`. The
disc's centre is at height `Z t` and moves at velocity `V t`. The constant `c` is
`2πG`. The halo pulls with acceleration `h z`, which is `-q * z` for a uniform halo
with `q = 4πGρ`.
-/

@[expose] public section

open MeasureTheory Set

namespace Dualgrav.RigidMotion

variable {ι : Type*} [Fintype ι]

/-- `∂G/∂z` at fixed velocity. -/
noncomputable def dz (G : ℝ → ℝ → ℝ) (z v : ℝ) : ℝ := deriv (fun y => G y v) z

/-- `∂G/∂v` at fixed height. -/
noncomputable def dv (G : ℝ → ℝ → ℝ) (z v : ℝ) : ℝ := deriv (G z) v

/-- Mass density at a height, added over populations. -/
noncomputable def density (F : ι → ℝ → ℝ → ℝ) (z : ℝ) : ℝ := ∑ k, ∫ v, F k z v

/-- The disc's own pull: `c` times the mass above minus the mass below. -/
noncomputable def discPull (c : ℝ) (n : ℝ → ℝ) (z : ℝ) : ℝ :=
  c * ((∫ y in Ioi z, n y) - ∫ y in Iio z, n y)

/-- Total acceleration from the disc `F` and the halo `h`. -/
noncomputable def accel (c : ℝ) (h : ℝ → ℝ) (F : ι → ℝ → ℝ → ℝ) (z : ℝ) : ℝ :=
  discPull c (density F) z + h z

/-- `f k z v t` is smooth enough, and solves the collisionless Boltzmann equation for
every population in the gravity of all of them and the halo. -/
def IsSolution (c : ℝ) (h : ℝ → ℝ) (f : ι → ℝ → ℝ → ℝ → ℝ) : Prop :=
  (∀ k, Differentiable ℝ fun p : ℝ × ℝ × ℝ => f k p.1 p.2.1 p.2.2) ∧
  ∀ k z v t, deriv (f k z v) t + v * dz (fun y w => f k y w t) z v
    + accel c h (fun l y w => f l y w t) z * dv (fun y w => f k y w t) z v = 0

/-- The disc is in equilibrium: the constant solution. -/
def IsSteady (c : ℝ) (h : ℝ → ℝ) (F : ι → ℝ → ℝ → ℝ) : Prop :=
  IsSolution c h fun k z v _ => F k z v

/-- The starting disc, moved to height `Z t` and velocity `V t` without changing shape. -/
def rigid (F : ι → ℝ → ℝ → ℝ) (Z V : ℝ → ℝ) (k : ι) (z v t : ℝ) : ℝ :=
  F k (z - Z t) (v - V t)

/-! ### Gravity moves with the disc -/

theorem density_shift (F : ι → ℝ → ℝ → ℝ) (a b z : ℝ) :
    density (fun k y w => F k (y - a) (w - b)) z = density F (z - a) :=
  Finset.sum_congr rfl fun k _ => integral_sub_right_eq_self (F k (z - a)) b

theorem discPull_shift (c : ℝ) (n : ℝ → ℝ) (a z : ℝ) :
    discPull c (fun y => n (y - a)) z = discPull c n (z - a) := by
  have key : ∀ s : Set ℝ, MeasurableSet s →
      ∫ y in (fun y => y - a) ⁻¹' s, n (y - a) = ∫ y in s, n y := fun s hs =>
    (measurePreserving_sub_right volume a).setIntegral_preimage_emb
      (MeasurableEquiv.subRight a).measurableEmbedding n s
  have h1 := key (Ioi (z - a)) measurableSet_Ioi
  have h2 := key (Iio (z - a)) measurableSet_Iio
  have e1 : (fun y => y - a) ⁻¹' Ioi (z - a) = Ioi z := by ext y; simp
  have e2 : (fun y => y - a) ⁻¹' Iio (z - a) = Iio z := by ext y; simp
  rw [e1] at h1
  rw [e2] at h2
  rw [discPull, discPull, h1, h2]

/-- The moving disc's gravity is the starting disc's, moved, plus the halo's. -/
theorem accel_rigid (c : ℝ) (h : ℝ → ℝ) (F : ι → ℝ → ℝ → ℝ) (Z V : ℝ → ℝ) (z t : ℝ) :
    accel c h (fun k y w => rigid F Z V k y w t) z
      = accel c h F (z - Z t) + (h z - h (z - Z t)) := by
  have : density (fun k y w => rigid F Z V k y w t) = fun y => density F (y - Z t) :=
    funext fun y => density_shift F (Z t) (V t) y
  rw [accel, this, discPull_shift, accel]
  ring

/-! ### Derivatives of the moving disc -/

theorem dz_shift (G : ℝ → ℝ → ℝ) (a b z v : ℝ) :
    dz (fun y w => G (y - a) (w - b)) z v = dz G (z - a) (v - b) :=
  deriv_comp_sub_const (fun y => G y (v - b)) a z

theorem dv_shift (G : ℝ → ℝ → ℝ) (a b z v : ℝ) :
    dv (fun y w => G (y - a) (w - b)) z v = dv G (z - a) (v - b) :=
  deriv_comp_sub_const (G (z - a)) b v

theorem hasDerivAt_moving {G : ℝ → ℝ → ℝ}
    (hG : Differentiable ℝ fun p : ℝ × ℝ => G p.1 p.2) {p q : ℝ → ℝ} {p' q' t : ℝ}
    (hp : HasDerivAt p p' t) (hq : HasDerivAt q q' t) :
    HasDerivAt (fun s => G (p s) (q s))
      (p' * dz G (p t) (q t) + q' * dv G (p t) (q t)) t := by
  obtain ⟨L, hL⟩ := hG (p t, q t)
  have h1 : dz G (p t) (q t) = L (1, 0) :=
    (hL.comp_hasDerivAt (f := fun y => (y, q t)) (p t) ((hasDerivAt_id' (p t)).prodMk
      (hasDerivAt_const (p t) (q t)))).deriv
  have h2 : dv G (p t) (q t) = L (0, 1) :=
    (hL.comp_hasDerivAt (f := fun w => (p t, w)) (q t)
      ((hasDerivAt_const (q t) (p t)).prodMk (hasDerivAt_id' (q t)))).deriv
  have h3 := hL.comp_hasDerivAt t (hp.prodMk hq)
  have e : ((p', q') : ℝ × ℝ) = p' • ((1, 0) : ℝ × ℝ) + q' • ((0, 1) : ℝ × ℝ) := by
    simp
  have e' : L (p', q') = p' * dz G (p t) (q t) + q' * dv G (p t) (q t) := by
    rw [e, map_add, map_smul, map_smul, h1, h2, smul_eq_mul, smul_eq_mul]
  rw [← e']
  exact h3

theorem IsSteady.differentiable {c : ℝ} {h : ℝ → ℝ} {F : ι → ℝ → ℝ → ℝ}
    (hF : IsSteady c h F) (k : ι) : Differentiable ℝ fun p : ℝ × ℝ => F k p.1 p.2 :=
  (hF.1 k).comp (g := fun p : ℝ × ℝ × ℝ => F k p.1 p.2.1)
    (f := fun p : ℝ × ℝ => (p.1, p.2, (0 : ℝ))) (by fun_prop)

theorem IsSteady.eq {c : ℝ} {h : ℝ → ℝ} {F : ι → ℝ → ℝ → ℝ} (hF : IsSteady c h F)
    (k : ι) (x w : ℝ) : w * dz (F k) x w + accel c h F x * dv (F k) x w = 0 := by
  have := hF.2 k x w 0
  simpa using this

/-! ### Rigid motion solves the equations -/

/-- **When rigid motion is a solution, for any halo.** Wherever the velocity slope is
not zero, the change in the halo's pull must equal the acceleration of the centre. -/
theorem rigid_isSolution_iff {c : ℝ} {h : ℝ → ℝ} {F : ι → ℝ → ℝ → ℝ}
    (hF : IsSteady c h F) {Z V A : ℝ → ℝ} (hZ : ∀ t, HasDerivAt Z (V t) t)
    (hV : ∀ t, HasDerivAt V (A t) t) :
    IsSolution c h (rigid F Z V) ↔
      ∀ k x w t, (h (x + Z t) - h x - A t) * dv (F k) x w = 0 := by
  have smooth : ∀ k, Differentiable ℝ
      fun p : ℝ × ℝ × ℝ => rigid F Z V k p.1 p.2.1 p.2.2 := by
    intro k
    have dZ : Differentiable ℝ Z := fun t => (hZ t).differentiableAt
    have dV : Differentiable ℝ V := fun t => (hV t).differentiableAt
    exact (hF.differentiable k).comp
      (f := fun p : ℝ × ℝ × ℝ => (p.1 - Z p.2.2, p.2.1 - V p.2.2)) (by fun_prop)
  have left_side : ∀ k z v t, deriv (rigid F Z V k z v) t
      + v * dz (fun y w => rigid F Z V k y w t) z v
      + accel c h (fun l y w => rigid F Z V l y w t) z
        * dv (fun y w => rigid F Z V k y w t) z v
      = (h z - h (z - Z t) - A t) * dv (F k) (z - Z t) (v - V t) := by
    intro k z v t
    have ht : deriv (rigid F Z V k z v) t = -V t * dz (F k) (z - Z t) (v - V t)
        + -A t * dv (F k) (z - Z t) (v - V t) :=
      (hasDerivAt_moving (hF.differentiable k) ((hZ t).const_sub z)
        ((hV t).const_sub v)).deriv
    have hz : dz (fun y w => rigid F Z V k y w t) z v = dz (F k) (z - Z t) (v - V t) :=
      dz_shift (F k) (Z t) (V t) z v
    have hv : dv (fun y w => rigid F Z V k y w t) z v = dv (F k) (z - Z t) (v - V t) :=
      dv_shift (F k) (Z t) (V t) z v
    rw [ht, hz, hv, accel_rigid]
    linear_combination hF.eq k (z - Z t) (v - V t)
  constructor
  · intro hs k x w t
    have := hs.2 k (x + Z t) (w + V t) t
    rw [left_side] at this
    simpa using this
  · intro hs
    refine ⟨smooth, fun k z v t => ?_⟩
    rw [left_side]
    simpa using hs k (z - Z t) (v - V t) t

/-- A differentiable function on `ℝ` with a finite integral cannot be constant unless it
is zero everywhere. -/
theorem eq_zero_of_dv_eq_zero {G : ℝ → ℝ → ℝ} {x : ℝ}
    (hG : Differentiable ℝ (G x)) (finite : Integrable (G x))
    (flat : ∀ w, dv G x w = 0) (w : ℝ) : G x w = 0 := by
  have const : G x = fun _ => G x w :=
    funext fun u => is_const_of_deriv_eq_zero hG flat u w
  rw [const] at finite
  by_contra hne
  have pos : 0 < ‖G x w‖ := norm_pos_iff.mpr hne
  have hlt := finite.measure_norm_ge_lt_top pos
  have huniv : {u : ℝ | ‖G x w‖ ≤ ‖G x w‖} = univ := by ext u; simp
  rw [huniv] at hlt
  exact hlt.ne Real.volume_univ

/-- **Only a uniform halo allows rigid motion.** If the halo pull `h` is differentiable,
the disc starts at `Z 0 = 0` with `V 0 ≠ 0`, and the displaced disc is a solution, then
`h'` takes the same value at every height where some population has stars (and a finite
integral over velocity). -/
theorem rigid_halo_deriv_const {c : ℝ} {h : ℝ → ℝ} {F : ι → ℝ → ℝ → ℝ}
    (hF : IsSteady c h F) {Z V A : ℝ → ℝ} (hZ : ∀ t, HasDerivAt Z (V t) t)
    (hV : ∀ t, HasDerivAt V (A t) t) (h0 : Z 0 = 0) (hv0 : V 0 ≠ 0)
    (sol : IsSolution c h (rigid F Z V))
    {x₁ x₂ : ℝ} (hh₁ : DifferentiableAt ℝ h x₁) (hh₂ : DifferentiableAt ℝ h x₂)
    {k₁ k₂ : ι} {w₁ w₂ : ℝ}
    (int₁ : Integrable (F k₁ x₁)) (stars₁ : F k₁ x₁ w₁ ≠ 0)
    (int₂ : Integrable (F k₂ x₂)) (stars₂ : F k₂ x₂ w₂ ≠ 0) :
    deriv h x₁ = deriv h x₂ := by
  have cond := (rigid_isSolution_iff hF hZ hV).mp sol
  have eq_of_stars : ∀ {k x w}, Integrable (F k x) → F k x w ≠ 0 →
      ∀ t, A t = h (x + Z t) - h x := by
    intro k x w int stars
    have hdiff : Differentiable ℝ (F k x) :=
      (hF.differentiable k).comp (f := fun u : ℝ => (x, u)) (by fun_prop)
    have hne : ∃ u, dv (F k) x u ≠ 0 := by
      by_contra hall
      exact stars (eq_zero_of_dv_eq_zero hdiff int
        (fun u => by_contra fun hu => hall ⟨u, hu⟩) w)
    obtain ⟨u, hu⟩ := hne
    intro t
    have hzero := (mul_eq_zero.mp (cond k x u t)).resolve_right hu
    linarith
  have hA₁ : A = fun t => h (x₁ + Z t) - h x₁ := funext (eq_of_stars int₁ stars₁)
  have hA₂ : A = fun t => h (x₂ + Z t) - h x₂ := funext (eq_of_stars int₂ stars₂)
  have dA : ∀ {x}, DifferentiableAt ℝ h x → A = (fun t => h (x + Z t) - h x) →
      HasDerivAt A (deriv h x * V 0) 0 := by
    intro x hh hA
    rw [hA]
    have hinner : HasDerivAt (fun t => x + Z t) (V 0) 0 := (hZ 0).const_add x
    have hh' : HasDerivAt h (deriv h x) (x + Z 0) := by
      rw [h0, add_zero]
      exact hh.hasDerivAt
    exact (hh'.comp 0 hinner).sub_const (h x)
  have hd₁ := dA hh₁ hA₁
  have hd₂ := dA hh₂ hA₂
  have heq : deriv h x₁ * V 0 = deriv h x₂ * V 0 := hd₁.unique hd₂
  exact mul_right_cancel₀ hv0 heq

/-- **Rigid motion.** In a uniform halo, the displaced disc solves the equations if its
centre oscillates at the halo frequency, `Z'' = -q Z`. -/
theorem rigid_isSolution {c q : ℝ} {F : ι → ℝ → ℝ → ℝ}
    (hF : IsSteady c (fun z => -q * z) F) {Z V : ℝ → ℝ}
    (hZ : ∀ t, HasDerivAt Z (V t) t) (hV : ∀ t, HasDerivAt V (-q * Z t) t) :
    IsSolution c (fun z => -q * z) (rigid F Z V) :=
  (rigid_isSolution_iff hF hZ hV).mpr fun k x w t => by ring

/-- **A uniform kick.** This solution starts as the steady disc with `kick` added to
every velocity. It does not show that no other solution has the same start. -/
theorem uniform_kick {c ω : ℝ} (hω : ω ≠ 0) {F : ι → ℝ → ℝ → ℝ}
    (hF : IsSteady c (fun z => -ω ^ 2 * z) F) (kick : ℝ) :
    let f := rigid F (fun t => kick / ω * Real.sin (ω * t))
      (fun t => kick * Real.cos (ω * t))
    IsSolution c (fun z => -ω ^ 2 * z) f ∧ ∀ k z v, f k z v 0 = F k z (v - kick) := by
  have inner : ∀ t, HasDerivAt (fun s => ω * s) ω t := fun t => by
    simpa using (hasDerivAt_id t).const_mul ω
  refine ⟨rigid_isSolution hF (fun t => ?_) (fun t => ?_), fun k z v => by simp [rigid]⟩
  · convert ((inner t).sin.const_mul (kick / ω)) using 1
    field_simp
  · convert ((inner t).cos.const_mul kick) using 1
    field_simp

/-! ### Least squares -/

/-- Least-squares steady-state estimate at one height. The weight is any function `g`
of the density, such as `1/f` with a limit where `f` is small. -/
noncomputable def leastSquares (g : ℝ → ℝ) (G : ℝ → ℝ → ℝ) (z : ℝ) : ℝ :=
  -(∫ v, v * dz G z v * dv G z v * g (G z v)) / ∫ v, dv G z v ^ 2 * g (G z v)

theorem integral_eq_zero_of_odd {φ : ℝ → ℝ} (hφ : ∀ w, φ (-w) = -φ w) :
    ∫ w, φ w = 0 := by
  have h1 : ∫ w, φ (-w) = ∫ w, φ w := integral_neg_eq_self φ volume
  simp only [hφ, integral_neg] at h1
  linarith

theorem dz_even {G : ℝ → ℝ → ℝ} (hG : ∀ x w, G x (-w) = G x w) (x w : ℝ) :
    dz G x (-w) = dz G x w := by
  simp only [dz, hG]

theorem dv_odd {G : ℝ → ℝ → ℝ} (hG : ∀ x w, G x (-w) = G x w) (x w : ℝ) :
    dv G x (-w) = -dv G x w := by
  have h1 := deriv_comp_neg (G x) w
  simp only [hG] at h1
  rw [dv, dv, h1, neg_neg]

/-- The least-squares estimate is the gravity that the disc had before it was moved. -/
theorem leastSquares_rigid {c : ℝ} {h : ℝ → ℝ} {F : ι → ℝ → ℝ → ℝ}
    (hF : IsSteady c h F) (Z V : ℝ → ℝ) (g : ℝ → ℝ) (k : ι) (z t : ℝ)
    (even : ∀ x w, F k x (-w) = F k x w)
    (fixed : ∫ w, dv (F k) (z - Z t) w ^ 2 * g (F k (z - Z t) w) ≠ 0)
    (cross : Integrable fun w =>
      dz (F k) (z - Z t) w * dv (F k) (z - Z t) w * g (F k (z - Z t) w)) :
    leastSquares g (fun y w => rigid F Z V k y w t) z = accel c h F (z - Z t) := by
  set x := z - Z t with hx
  have hz : ∀ v, dz (fun y w => rigid F Z V k y w t) z v = dz (F k) x (v - V t) :=
    fun v => dz_shift (F k) (Z t) (V t) z v
  have hv : ∀ v, dv (fun y w => rigid F Z V k y w t) z v = dv (F k) x (v - V t) :=
    fun v => dv_shift (F k) (Z t) (V t) z v
  have bottom : ∫ v, dv (fun y w => rigid F Z V k y w t) z v ^ 2 * g (rigid F Z V k z v t)
      = ∫ w, dv (F k) x w ^ 2 * g (F k x w) := by
    simp only [hv]
    exact integral_sub_right_eq_self (fun w => dv (F k) x w ^ 2 * g (F k x w)) (V t)
  have square : Integrable fun w => dv (F k) x w ^ 2 * g (F k x w) :=
    not_imp_comm.mp integral_undef fixed
  have odd : ∫ w, dz (F k) x w * dv (F k) x w * g (F k x w) = 0 :=
    integral_eq_zero_of_odd fun w => by rw [dz_even even, dv_odd even, even]; ring
  have top : ∫ v, v * dz (fun y w => rigid F Z V k y w t) z v
        * dv (fun y w => rigid F Z V k y w t) z v * g (rigid F Z V k z v t)
      = -accel c h F x * ∫ w, dv (F k) x w ^ 2 * g (F k x w) := by
    simp only [hz, hv]
    calc _ = ∫ v, (fun w => (w + V t) * dz (F k) x w * dv (F k) x w * g (F k x w))
            (v - V t) := by simp [rigid, ← hx]
      _ = ∫ w, (w + V t) * dz (F k) x w * dv (F k) x w * g (F k x w) :=
          integral_sub_right_eq_self
            (fun w => (w + V t) * dz (F k) x w * dv (F k) x w * g (F k x w)) (V t)
      _ = ∫ w, (-accel c h F x * (dv (F k) x w ^ 2 * g (F k x w))
            + V t * (dz (F k) x w * dv (F k) x w * g (F k x w))) := by
          congr 1; ext w
          linear_combination (dv (F k) x w * g (F k x w)) * hF.eq k x w
      _ = _ := by
          rw [integral_add (square.const_mul _) (cross.const_mul _), integral_const_mul,
            integral_const_mul, odd, mul_zero, add_zero]
  rw [leastSquares, top, bottom, neg_mul, neg_neg, mul_div_assoc, div_self fixed, mul_one]

/-- **The least-squares error is `q Z`,** which is `-Z''`. The right side does not
involve the population, the height or the weight. -/
theorem leastSquares_error {c q : ℝ} {F : ι → ℝ → ℝ → ℝ}
    (hF : IsSteady c (fun z => -q * z) F) (Z V : ℝ → ℝ) (g : ℝ → ℝ) (k : ι) (z t : ℝ)
    (even : ∀ x w, F k x (-w) = F k x w)
    (fixed : ∫ w, dv (F k) (z - Z t) w ^ 2 * g (F k (z - Z t) w) ≠ 0)
    (cross : Integrable fun w =>
      dz (F k) (z - Z t) w * dv (F k) (z - Z t) w * g (F k (z - Z t) w)) :
    leastSquares g (fun y w => rigid F Z V k y w t) z
      - accel c (fun z => -q * z) (fun l y w => rigid F Z V l y w t) z = q * Z t := by
  rw [leastSquares_rigid hF Z V g k z t even fixed cross, accel_rigid]
  ring

/-! ### Jeans estimates -/

/-- Number density of one population. -/
noncomputable def number (G : ℝ → ℝ → ℝ) (z : ℝ) : ℝ := ∫ v, G z v

/-- `ν⟨v²⟩` for one population. -/
noncomputable def pressure (G : ℝ → ℝ → ℝ) (z : ℝ) : ℝ := ∫ v, v ^ 2 * G z v

/-- Jeans estimate from `⟨v²⟩`, with the mean not subtracted. -/
noncomputable def jeansRaw (G : ℝ → ℝ → ℝ) (z : ℝ) : ℝ :=
  deriv (pressure G) z / number G z

/-- Jeans estimate from the variance. `ν σ²` is `ν⟨v²⟩ - (ν u)²/ν`. -/
noncomputable def jeansCentral (G : ℝ → ℝ → ℝ) (z : ℝ) : ℝ :=
  deriv (fun y => pressure G y - (∫ v, v * G y v) ^ 2 / number G y) z / number G z

/-- What the Jeans estimates need from a starting population: it is even in velocity,
its moments up to `w²` are finite, and its density and pressure can be
differentiated, the pressure under the integral. -/
structure Moments (G : ℝ → ℝ → ℝ) : Prop where
  even : ∀ x w, G x (-w) = G x w
  zeroth : ∀ x, Integrable (G x)
  first : ∀ x, Integrable fun w => w * G x w
  second : ∀ x, Integrable fun w => w ^ 2 * G x w
  slope : ∀ x, Integrable fun w => w * dv G x w
  number_diff : Differentiable ℝ (number G)
  pressure_deriv : ∀ x, HasDerivAt (pressure G) (∫ w, w ^ 2 * dz G x w) x

/-- The Jeans equation for the starting disc. -/
theorem steady_jeans {c : ℝ} {h : ℝ → ℝ} {F : ι → ℝ → ℝ → ℝ} (hF : IsSteady c h F)
    {k : ι} (m : Moments (F k)) (x : ℝ) :
    HasDerivAt (pressure (F k)) (accel c h F x * number (F k) x) x := by
  have hd : ∀ w, HasDerivAt (F k x) (dv (F k) x w) w := fun w =>
    ((hF.differentiable k).comp (f := fun w : ℝ => (x, w))
      (by fun_prop) w).hasDerivAt
  have parts : ∫ w, w * dv (F k) x w = -∫ w, 1 * F k x w :=
    integral_mul_deriv_eq_deriv_mul_of_integrable (u := fun w => w) (u' := fun _ => 1)
      (fun w _ => hasDerivAt_id w) (fun w _ => hd w) (m.slope x)
      (by simpa [Pi.mul_def] using m.zeroth x) (m.first x)
  have value : ∫ w, w ^ 2 * dz (F k) x w = accel c h F x * number (F k) x := by
    calc _ = ∫ w, -accel c h F x * (w * dv (F k) x w) := by
          congr 1; ext w
          linear_combination w * hF.eq k x w
      _ = _ := by rw [integral_const_mul, parts, number]; simp
  rw [← value]
  exact m.pressure_deriv x

omit [Fintype ι] in
/-- Density, mean flow and pressure of the moving disc. -/
theorem moments_rigid {F : ι → ℝ → ℝ → ℝ} {k : ι} (m : Moments (F k)) (Z V : ℝ → ℝ)
    (t y : ℝ) :
    number (fun y w => rigid F Z V k y w t) y = number (F k) (y - Z t) ∧
    ∫ v, v * rigid F Z V k y v t = V t * number (F k) (y - Z t) ∧
    pressure (fun y w => rigid F Z V k y w t) y
      = pressure (F k) (y - Z t) + V t ^ 2 * number (F k) (y - Z t) := by
  set x := y - Z t with hx
  have odd : ∫ w, w * F k x w = 0 :=
    integral_eq_zero_of_odd fun w => by rw [m.even]; ring
  refine ⟨integral_sub_right_eq_self (F k x) (V t), ?_, ?_⟩
  · calc _ = ∫ v, (fun w => (w + V t) * F k x w) (v - V t) := by simp [rigid, ← hx]
      _ = ∫ w, (w + V t) * F k x w :=
          integral_sub_right_eq_self (fun w => (w + V t) * F k x w) (V t)
      _ = ∫ w, (w * F k x w + V t * F k x w) := by congr 1; ext w; ring
      _ = _ := by
          rw [integral_add (m.first x) ((m.zeroth x).const_mul _), odd,
            integral_const_mul, zero_add, number]
  · calc _ = ∫ v, (fun w => (w + V t) ^ 2 * F k x w) (v - V t) := by
          simp [pressure, rigid, ← hx]
      _ = ∫ w, (w + V t) ^ 2 * F k x w :=
          integral_sub_right_eq_self (fun w => (w + V t) ^ 2 * F k x w) (V t)
      _ = ∫ w, (w ^ 2 * F k x w + (2 * V t * (w * F k x w) + V t ^ 2 * F k x w)) := by
          congr 1; ext w; ring
      _ = _ := by
          have h1 := (m.first x).const_mul (2 * V t)
          have h0 := (m.zeroth x).const_mul (V t ^ 2)
          have h10 : Integrable fun w =>
              2 * V t * (w * F k x w) + V t ^ 2 * F k x w := h1.add h0
          rw [integral_add (m.second x) h10, integral_add h1 h0,
            integral_const_mul, integral_const_mul, odd, mul_zero, zero_add, number,
            pressure]

/-- **The error with the mean subtracted is `q Z`,** as for least squares. -/
theorem jeansCentral_error {c q : ℝ} {F : ι → ℝ → ℝ → ℝ}
    (hF : IsSteady c (fun z => -q * z) F) {k : ι} (m : Moments (F k)) (Z V : ℝ → ℝ)
    (z t : ℝ) (stars : number (F k) (z - Z t) ≠ 0) :
    jeansCentral (fun y w => rigid F Z V k y w t) z
      - accel c (fun z => -q * z) (fun l y w => rigid F Z V l y w t) z = q * Z t := by
  have hp : (fun y => pressure (fun y w => rigid F Z V k y w t) y
      - (∫ v, v * rigid F Z V k y v t) ^ 2 / number (fun y w => rigid F Z V k y w t) y)
      = fun y => pressure (F k) (y - Z t) := by
    ext y
    obtain ⟨h0, h1, h2⟩ := moments_rigid m Z V t y
    rw [h0, h1, h2]
    by_cases hn : number (F k) (y - Z t) = 0
    · simp [hn]
    · field_simp
      ring
  rw [jeansCentral, hp, (moments_rigid m Z V t z).1,
    ((steady_jeans hF m (z - Z t)).comp_sub_const z (Z t)).deriv,
    mul_div_cancel_right₀ _ stars, accel_rigid]
  ring

/-- **The error from `⟨v²⟩` has an extra term,** `V² ∂(ln ν)/∂z`. -/
theorem jeansRaw_error {c q : ℝ} {F : ι → ℝ → ℝ → ℝ}
    (hF : IsSteady c (fun z => -q * z) F) {k : ι} (m : Moments (F k)) (Z V : ℝ → ℝ)
    (z t : ℝ) (stars : number (F k) (z - Z t) ≠ 0) :
    jeansRaw (fun y w => rigid F Z V k y w t) z
      - accel c (fun z => -q * z) (fun l y w => rigid F Z V l y w t) z
      = q * Z t + V t ^ 2 * (deriv (number (F k)) (z - Z t) / number (F k) (z - Z t)) := by
  have hp : pressure (fun y w => rigid F Z V k y w t)
      = fun y => pressure (F k) (y - Z t) + V t ^ 2 * number (F k) (y - Z t) :=
    funext fun y => (moments_rigid m Z V t y).2.2
  have hd := ((steady_jeans hF m (z - Z t)).comp_sub_const z (Z t)).fun_add
    (((m.number_diff (z - Z t)).hasDerivAt.comp_sub_const z (Z t)).const_mul (V t ^ 2))
  rw [jeansRaw, hp, (moments_rigid m Z V t z).1, HasDerivAt.deriv hd, accel_rigid]
  field_simp
  ring

/-- **Two populations get different errors from `⟨v²⟩`** exactly when the disc is moving
and their density gradients, `∂(ln ν)/∂z`, differ. -/
theorem jeansRaw_differs_iff {c q : ℝ} {F : ι → ℝ → ℝ → ℝ}
    (hF : IsSteady c (fun z => -q * z) F) {k l : ι} (mk : Moments (F k))
    (ml : Moments (F l)) (Z V : ℝ → ℝ) (z t : ℝ) (hk : number (F k) (z - Z t) ≠ 0)
    (hl : number (F l) (z - Z t) ≠ 0) :
    jeansRaw (fun y w => rigid F Z V k y w t) z
        ≠ jeansRaw (fun y w => rigid F Z V l y w t) z ↔
      V t ≠ 0 ∧ deriv (number (F k)) (z - Z t) / number (F k) (z - Z t)
        ≠ deriv (number (F l)) (z - Z t) / number (F l) (z - Z t) := by
  have ek := jeansRaw_error hF mk Z V z t hk
  have el := jeansRaw_error hF ml Z V z t hl
  have difference : jeansRaw (fun y w => rigid F Z V k y w t) z
      - jeansRaw (fun y w => rigid F Z V l y w t) z
      = V t ^ 2 * (deriv (number (F k)) (z - Z t) / number (F k) (z - Z t)
        - deriv (number (F l)) (z - Z t) / number (F l) (z - Z t)) := by
    linear_combination ek - el
  rw [← sub_ne_zero, difference, mul_ne_zero_iff, pow_ne_zero_iff two_ne_zero,
    sub_ne_zero]

end Dualgrav.RigidMotion
