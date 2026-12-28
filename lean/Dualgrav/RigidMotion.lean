module

public import Mathlib.Analysis.Calculus.Deriv.Basic
public import Mathlib.MeasureTheory.Integral.Bochner.Set
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
public import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Prod
import Mathlib.Analysis.Calculus.Deriv.Shift
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.MeasureTheory.Group.Integral
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Tactic
import Mathlib.Topology.Order.IntermediateValue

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

/-- **A uniform kick with no halo (`ω = 0`).** The disc drifts at constant velocity `kick`. -/
theorem uniform_kick_zero {c : ℝ} {F : ι → ℝ → ℝ → ℝ}
    (hF : IsSteady c (fun _ => 0) F) (kick : ℝ) :
    let f := rigid F (fun t => kick * t) (fun _ => kick)
    IsSolution c (fun _ => 0) f ∧ ∀ k z v, f k z v 0 = F k z (v - kick) := by
  have hh : (fun _ : ℝ => (0 : ℝ)) = fun z => -(0 : ℝ) * z := by ext z; ring
  rw [hh] at hF ⊢
  refine ⟨rigid_isSolution hF (fun t => ?_) (fun t => ?_), fun k z v => by simp [rigid]⟩
  · simpa using (hasDerivAt_id t).const_mul kick
  · simpa using hasDerivAt_const t kick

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

/-! ### Evenness of a steady disc in a uniform halo -/

theorem density_nonneg {F : ι → ℝ → ℝ → ℝ} (hnn : ∀ k x w, 0 ≤ F k x w) (y : ℝ) :
    0 ≤ density F y :=
  Finset.sum_nonneg fun k _ => integral_nonneg fun w => hnn k y w

theorem discPull_eq_total_sub {c : ℝ} {n : ℝ → ℝ} (hn : Integrable n) (x : ℝ) :
    discPull c n x = c * ((∫ y, n y) - 2 * ∫ y in Iic x, n y) := by
  have hunion : Iic x ∪ Ioi x = univ := Iic_union_Ioi
  have hdisj : Disjoint (Iic x) (Ioi x) := Iic_disjoint_Ioi le_rfl
  have hsplit : (∫ y in Iic x, n y) + ∫ y in Ioi x, n y = ∫ y, n y := by
    rw [← setIntegral_union hdisj measurableSet_Ioi hn.integrableOn hn.integrableOn,
      hunion, setIntegral_univ]
  have hio : ∫ y in Iio x, n y = ∫ y in Iic x, n y := by
    exact setIntegral_congr_set Iio_ae_eq_Iic
  rw [discPull, hio]
  congr 1
  linarith

theorem discPull_antitone {c : ℝ} (hc : 0 ≤ c) {n : ℝ → ℝ} (hn : Integrable n)
    (hnn : ∀ y, 0 ≤ n y) : Antitone (discPull c n) := by
  intro x₁ x₂ hle
  rw [discPull_eq_total_sub hn x₁, discPull_eq_total_sub hn x₂]
  have hmono : ∫ y in Iic x₁, n y ≤ ∫ y in Iic x₂, n y :=
    setIntegral_mono_set hn.integrableOn (Filter.Eventually.of_forall hnn)
      (Filter.Eventually.of_forall fun y hy => le_trans hy hle)
  nlinarith

theorem discPull_continuous {c : ℝ} {n : ℝ → ℝ} (hn : Integrable n) :
    Continuous (discPull c n) := by
  have heq : discPull c n = fun x =>
      c * ((∫ y, n y) - 2 * ((∫ y in Iic (0 : ℝ), n y) + ∫ y in (0 : ℝ)..x, n y)) := by
    ext x
    rw [discPull_eq_total_sub hn x]
    have hdiff : ∫ y in (0 : ℝ)..x, n y = (∫ y in Iic x, n y) - ∫ y in Iic (0 : ℝ), n y := by
      rcases le_total 0 x with hx | hx
      · rw [intervalIntegral.integral_of_le hx]
        have hu : Iic 0 ∪ Ioc 0 x = Iic x := Iic_union_Ioc_eq_Iic hx
        have hd : Disjoint (Iic (0 : ℝ)) (Ioc 0 x) := Iic_disjoint_Ioc le_rfl
        have hadd := setIntegral_union hd measurableSet_Ioc hn.integrableOn hn.integrableOn
        rw [hu] at hadd
        linarith
      · rw [intervalIntegral.integral_of_ge hx]
        have hu : Iic x ∪ Ioc x 0 = Iic (0 : ℝ) := Iic_union_Ioc_eq_Iic hx
        have hd : Disjoint (Iic x) (Ioc x 0) := Iic_disjoint_Ioc le_rfl
        have hadd := setIntegral_union hd measurableSet_Ioc hn.integrableOn hn.integrableOn
        rw [hu] at hadd
        linarith
    congr 1
    linarith
  rw [heq]
  have hprim : Continuous fun x : ℝ => ∫ y in (0 : ℝ)..x, n y :=
    intervalIntegral.continuous_primitive (fun a b => hn.intervalIntegrable) 0
  fun_prop

theorem abs_discPull_le {c : ℝ} (hc : 0 ≤ c) {n : ℝ → ℝ} (hn : Integrable n)
    (hnn : ∀ y, 0 ≤ n y) (x : ℝ) : |discPull c n x| ≤ c * ∫ y, n y := by
  rw [discPull_eq_total_sub hn x, abs_mul, abs_of_nonneg hc]
  have h0 : 0 ≤ ∫ y in Iic x, n y := setIntegral_nonneg measurableSet_Iic fun y _ => hnn y
  have hle : ∫ y in Iic x, n y ≤ ∫ y, n y := by
    have h := setIntegral_mono_set (s := Iic x) (t := univ) hn.integrableOn
      (Filter.Eventually.of_forall hnn) (Filter.Eventually.of_forall fun _ _ => Set.mem_univ _)
    rwa [setIntegral_univ] at h
  have habs : |(∫ y, n y) - 2 * ∫ y in Iic x, n y| ≤ ∫ y, n y := by
    rw [abs_le]
    constructor <;> linarith
  exact mul_le_mul_of_nonneg_left habs hc

/-- **Evenness lemma.** A non-negative steady disc with finite total mass in a uniform
halo (`q > 0`) is even in velocity for every population. -/
theorem steady_even {c q : ℝ} (hc : 0 ≤ c) (hq : 0 < q) {F : ι → ℝ → ℝ → ℝ}
    (hF : IsSteady c (fun z => -q * z) F)
    (nonneg : ∀ k x w, 0 ≤ F k x w)
    (finite : Integrable (density F)) (k : ι) (x w : ℝ) :
    F k x (-w) = F k x w := by
  by_cases hw : w = 0
  · simp [hw]
  set a₀ : ℝ → ℝ := accel c (fun z => -q * z) F with ha₀_def
  have ha₀_eq : ∀ y, a₀ y = discPull c (density F) y - q * y := by
    intro y; rw [ha₀_def, accel]; ring
  have hnn : ∀ y, 0 ≤ density F y := density_nonneg nonneg
  have ha₀_cont : Continuous a₀ := by
    have : a₀ = fun y => discPull c (density F) y - q * y := funext ha₀_eq
    rw [this]
    exact (discPull_continuous finite).sub (continuous_const.mul continuous_id)
  have ha₀_strictAnti : StrictAnti a₀ := by
    intro x₁ x₂ hlt
    rw [ha₀_eq x₁, ha₀_eq x₂]
    have hd := discPull_antitone hc finite hnn hlt.le
    nlinarith
  -- Find the unique zero x₀ of a₀ via IVT.
  set M : ℝ := c * ∫ y, density F y with hM_def
  have hM_nn : 0 ≤ M := mul_nonneg hc (integral_nonneg hnn)
  set L₀ : ℝ := -(M + 1) / q
  set R₀ : ℝ := (M + 1) / q
  have hLR₀ : L₀ ≤ R₀ := by
    apply div_le_div_of_nonneg_right _ hq.le
    linarith
  have ha₀_L : 0 ≤ a₀ L₀ := by
    rw [ha₀_eq]
    have hb := (abs_le.mp (abs_discPull_le hc finite hnn L₀)).1
    have hqL : q * L₀ = -(M + 1) := by dsimp [L₀]; field_simp
    linarith
  have ha₀_R : a₀ R₀ ≤ 0 := by
    rw [ha₀_eq]
    have hb := (abs_le.mp (abs_discPull_le hc finite hnn R₀)).2
    have hqR : q * R₀ = M + 1 := by dsimp [R₀]; field_simp
    linarith
  have hex₀ : ∃ x₀ ∈ Icc L₀ R₀, a₀ x₀ = 0 :=
    intermediate_value_Icc' hLR₀ ha₀_cont.continuousOn ⟨ha₀_R, ha₀_L⟩
  obtain ⟨x₀, _, hx₀⟩ := hex₀
  -- Define the effective potential Φ with Φ x₀ = 0 and Φ' = -a₀.
  set Φ : ℝ → ℝ := fun y => -∫ s in x₀..y, a₀ s with hΦ_def
  have hΦ_deriv : ∀ y, HasDerivAt Φ (-a₀ y) y := by
    intro y
    exact (intervalIntegral.integral_hasDerivAt_right
      (ha₀_cont.intervalIntegrable x₀ y)
      (ha₀_cont.stronglyMeasurableAtFilter _ _)
      ha₀_cont.continuousAt).neg
  have hΦ_cont : Continuous Φ := continuous_iff_continuousAt.mpr fun y => (hΦ_deriv y).continuousAt
  have hΦ_strictMono : StrictMonoOn Φ (Ici x₀) := by
    apply strictMonoOn_of_deriv_pos (convex_Ici x₀) hΦ_cont.continuousOn
    intro y hy
    rw [(hΦ_deriv y).deriv]
    rw [interior_Ici] at hy
    have hlt := ha₀_strictAnti hy
    linarith
  have hΦ_strictAnti : StrictAntiOn Φ (Iic x₀) := by
    apply strictAntiOn_of_deriv_neg (convex_Iic x₀) hΦ_cont.continuousOn
    intro y hy
    rw [(hΦ_deriv y).deriv]
    rw [interior_Iic] at hy
    have hgt := ha₀_strictAnti hy
    linarith
  -- Energy level E = w²/2 + Φ x > Φ x.
  set E : ℝ := w ^ 2 / 2 + Φ x with hE_def
  have hE_gt : Φ x < E := by
    have : 0 < w ^ 2 / 2 := by positivity
    linarith
  -- Find a turning point xp > max x₀ x with Φ xp = E.
  set x₁ : ℝ := max x₀ x + 1
  have hx₁_gt : x₀ < x₁ := by
    have := le_max_left x₀ x; linarith
  have hδ_pos : 0 < -a₀ x₁ := by
    have := ha₀_strictAnti hx₁_gt; linarith
  set δ : ℝ := -a₀ x₁
  set R : ℝ := x₁ + max 0 ((E - Φ x₁) / δ)
  have hx₁_le_R : x₁ ≤ R := by
    dsimp [R]; linarith [le_max_left (0 : ℝ) ((E - Φ x₁) / δ)]
  have hΦ_R : E ≤ Φ R := by
    have hdiff : δ * (R - x₁) ≤ Φ R - Φ x₁ := by
      have hderiv_lower : ∀ y ∈ interior (Icc x₁ R),
          0 ≤ deriv (fun s => Φ s - δ * s) y := by
        intro y hy
        rw [interior_Icc] at hy
        have hd : HasDerivAt (fun s => Φ s - δ * s) (-a₀ y - δ) y :=
          (hΦ_deriv y).sub ((hasDerivAt_id y).const_mul δ |>.congr_deriv (by ring))
        rw [hd.deriv]
        have hlt := ha₀_strictAnti hy.1
        linarith
      have hmono : MonotoneOn (fun s => Φ s - δ * s) (Icc x₁ R) := by
        apply monotoneOn_of_deriv_nonneg (convex_Icc x₁ R)
        · exact (hΦ_cont.sub (continuous_const.mul continuous_id)).continuousOn
        · intro y _
          exact ((hΦ_deriv y).sub ((hasDerivAt_id y).const_mul δ)).differentiableAt.differentiableWithinAt
        · exact hderiv_lower
      have hle := hmono ⟨le_rfl, hx₁_le_R⟩ ⟨hx₁_le_R, le_rfl⟩ hx₁_le_R
      linarith
    have hgap : E - Φ x₁ ≤ δ * (R - x₁) := by
      have hmax : (E - Φ x₁) / δ ≤ R - x₁ := by
        dsimp [R]; linarith [le_max_right (0 : ℝ) ((E - Φ x₁) / δ)]
      exact (div_le_iff₀ hδ_pos).mp hmax |>.trans_eq (by ring)
    linarith
  set xₐ : ℝ := max x₀ x
  have hxₐ_le_R : xₐ ≤ R := by linarith
  have hΦ_xₐ_le_E : Φ xₐ ≤ E := by
    rcases le_total x₀ x with hx | hx
    · have : xₐ = x := max_eq_right hx
      rw [this]; exact hE_gt.le
    · have : xₐ = x₀ := max_eq_left hx
      rw [this]
      exact (hΦ_strictAnti.antitoneOn hx le_rfl hx).trans hE_gt.le
  obtain ⟨xp, hxp_mem, hΦ_xp⟩ :=
    intermediate_value_Icc hxₐ_le_R hΦ_cont.continuousOn ⟨hΦ_xₐ_le_E, hΦ_R⟩
  have hx_lt_xp : x < xp := by
    have hx_le : x ≤ xp := (le_max_right x₀ x).trans hxp_mem.1
    refine lt_of_le_of_ne hx_le ?_
    rintro rfl
    linarith
  have hΦ_lt_E : ∀ y ∈ Ioo x xp, Φ y < E := by
    intro y hy
    rcases le_total x₀ y with hy0 | hy0
    · have hxp_ge : x₀ ≤ xp := (le_max_left x₀ x).trans hxp_mem.1
      exact (hΦ_strictMono hy0 hxp_ge hy.2).trans_eq hΦ_xp
    · have hx_le0 : x ≤ x₀ := hy.1.le.trans hy0
      exact (hΦ_strictAnti.antitoneOn hx_le0 hy0 hy.1.le).trans_lt hE_gt
  -- Along both branches v = ±√(2(E - Φ y)), F k is constant on [x, xp].
  have branch_eq : ∀ s : ℝ, s ^ 2 = 1 → F k x (s * Real.sqrt (2 * (E - Φ x))) = F k xp 0 := by
    intro s hs
    set g : ℝ → ℝ := fun y => F k y (s * Real.sqrt (2 * (E - Φ y)))
    have hg_cont : ContinuousOn g (Icc x xp) := by
      have hF_cont : Continuous fun p : ℝ × ℝ => F k p.1 p.2 := (hF.differentiable k).continuous
      have harg : Continuous fun y : ℝ => (y, s * Real.sqrt (2 * (E - Φ y))) := by fun_prop
      exact (hF_cont.comp harg).continuousOn
    have hg_deriv : ∀ y ∈ Ioo x xp, HasDerivAt g 0 y := by
      intro y hy
      have hpos : 0 < 2 * (E - Φ y) := by linarith [hΦ_lt_E y hy]
      have hinner : HasDerivAt (fun y => 2 * (E - Φ y)) (2 * a₀ y) y := by
        simpa using ((hΦ_deriv y).const_sub E).const_mul 2
      set u : ℝ := Real.sqrt (2 * (E - Φ y))
      have hu_pos : 0 < u := Real.sqrt_pos.mpr hpos
      have hv_deriv : HasDerivAt (fun y => s * Real.sqrt (2 * (E - Φ y)))
          (s * (2 * a₀ y / (2 * u))) y :=
        (hinner.sqrt hpos.ne').const_mul s
      have hd := hasDerivAt_moving (hF.differentiable k) (hasDerivAt_id y) hv_deriv
      have hzero : 1 * dz (F k) y (s * u) + s * (2 * a₀ y / (2 * u)) * dv (F k) y (s * u) = 0 := by
        have hsu_ne : s * u ≠ 0 := by
          apply mul_ne_zero _ hu_pos.ne'
          intro hs0; rw [hs0] at hs; norm_num at hs
        have hmul : (s * u) * (1 * dz (F k) y (s * u)
            + s * (2 * a₀ y / (2 * u)) * dv (F k) y (s * u))
            = (s * u) * dz (F k) y (s * u) + a₀ y * dv (F k) y (s * u) := by
          have : s * u * (s * (2 * a₀ y / (2 * u))) = a₀ y := by
            field_simp
            rw [hs, one_mul]
          linear_combination this * dv (F k) y (s * u)
        rw [hF.eq k y (s * u)] at hmul
        exact (mul_eq_zero.mp hmul).resolve_left hsu_ne
      exact hd.congr_deriv hzero
    obtain ⟨m, hm, hslope⟩ := exists_hasDerivAt_eq_slope g (fun y => 0) hx_lt_xp hg_cont hg_deriv
    have hge : g x = g xp := by
      have : (g xp - g x) / (xp - x) = 0 := hslope.symm
      have hsub : g xp - g x = 0 := (div_eq_zero_iff.mp this).resolve_right (sub_ne_zero.mpr hx_lt_xp.ne')
      linarith
    simpa [g, hΦ_xp] using hge
  have hpos_branch := branch_eq 1 (by norm_num)
  have hneg_branch := branch_eq (-1) (by norm_num)
  have hsqrt : Real.sqrt (2 * (E - Φ x)) = |w| := by
    have : 2 * (E - Φ x) = w ^ 2 := by rw [hE_def]; ring
    rw [this, Real.sqrt_sq_eq_abs]
  have habs_eq : F k x (-|w|) = F k x |w| := by
    calc F k x (-|w|) = F k x ((-1) * Real.sqrt (2 * (E - Φ x))) := by rw [hsqrt]; ring_nf
      _ = F k xp 0 := hneg_branch
      _ = F k x (1 * Real.sqrt (2 * (E - Φ x))) := hpos_branch.symm
      _ = F k x |w| := by rw [hsqrt]; ring_nf
  rcases le_total 0 w with hw0 | hw0
  · rw [abs_of_nonneg hw0] at habs_eq; exact habs_eq
  · rw [abs_of_nonpos hw0, neg_neg] at habs_eq; exact habs_eq.symm

/-! ### Uniqueness in the Lagrangian picture (Theorem 2) -/

/-- The disc's pull on a star at height `z`, from a measure `μ` of stars at heights `pos`. -/
noncomputable def discForce {Ω : Type*} [MeasurableSpace Ω] (c : ℝ) (μ : Measure Ω)
    (pos : Ω → ℝ) (z : ℝ) : ℝ :=
  c * ((μ {j | z < pos j}).toReal - (μ {j | pos j < z}).toReal)

/-- Grönwall bound on `[0, T]`: if `D` is continuous and non-negative on `[0, T]` with
`D t ≤ A * t + C * ∫ s in 0..t, D s` (`A, C ≥ 0`), then
`D t ≤ A * T * (1 + C * T * exp (C * T))`. -/
theorem gronwall_linear {D : ℝ → ℝ} {A C T : ℝ} (hA : 0 ≤ A) (hC : 0 ≤ C) (hT : 0 ≤ T)
    (hcont : ContinuousOn D (Icc 0 T))
    (hbound : ∀ t ∈ Icc 0 T, D t ≤ A * t + C * ∫ s in (0 : ℝ)..t, D s)
    {t : ℝ} (ht : t ∈ Icc 0 T) :
    D t ≤ A * T * (1 + C * T * Real.exp (C * T)) := by
  set G : ℝ → ℝ := fun u => ∫ s in (0 : ℝ)..u, D s
  set H : ℝ → ℝ := fun u => Real.exp (-C * u) * G u - A * T * u
  have hG_deriv : ∀ u ∈ Ioo 0 T, HasDerivAt G (D u) u := by
    intro u hu
    have hcont_at : ContinuousAt D u := hcont.continuousAt (Icc_mem_nhds hu.1 hu.2)
    have hint : IntervalIntegrable D volume 0 u :=
      (hcont.mono (Icc_subset_Icc_right hu.2.le)).intervalIntegrable_of_Icc hu.1.le
    exact intervalIntegral.integral_hasDerivAt_right hint
      ((hcont.mono Ioo_subset_Icc_self).stronglyMeasurableAtFilter isOpen_Ioo u hu) hcont_at
  have hG_cont : ContinuousOn G (Icc 0 T) := by
    have hint : ∀ a ∈ Icc 0 T, ∀ b ∈ Icc 0 T, IntervalIntegrable D volume a b := by
      intro a ha b hb
      rcases le_total a b with hab | hab
      · exact (hcont.mono (Icc_subset_Icc ha.1 hb.2)).intervalIntegrable_of_Icc hab
      · exact ((hcont.mono (Icc_subset_Icc hb.1 ha.2)).intervalIntegrable_of_Icc hab).symm
    intro u hu
    have h0 : ContinuousWithinAt G (Icc 0 T) u := by
      rw [Metric.continuousWithinAt_iff]
      intro ε hε
      obtain ⟨B, hB⟩ := isCompact_Icc.exists_bound_of_continuousOn hcont
      set M : ℝ := max 1 B
      have hM_pos : 0 < M := lt_of_lt_of_le zero_lt_one (le_max_left _ _)
      refine ⟨ε / M, div_pos hε hM_pos, fun v hv hdist => ?_⟩
      have hsub : G v - G u = ∫ s in u..v, D s := by
        dsimp [G]
        have := intervalIntegral.integral_add_adjacent_intervals
          (hint 0 ⟨le_rfl, hT⟩ u hu) (hint u hu v hv)
        linarith
      rw [Real.dist_eq, hsub]
      calc |∫ s in u..v, D s| = ‖∫ s in u..v, D s‖ := rfl
        _ ≤ M * |v - u| := by
            apply intervalIntegral.norm_integral_le_of_norm_le_const
            intro s hs
            have hs_mem : s ∈ Icc 0 T := by
              rw [uIoc_eq_union] at hs
              rcases hs with hs | hs
              · exact ⟨hu.1.trans hs.1.le, hs.2.trans hv.2⟩
              · exact ⟨hv.1.trans hs.1.le, hs.2.trans hu.2⟩
            exact (hB s hs_mem).trans (le_max_right _ _)
        _ < M * (ε / M) := mul_lt_mul_of_pos_left (by rwa [Real.dist_eq] at hdist) hM_pos
        _ = ε := mul_div_cancel₀ ε hM_pos.ne'
    exact h0
  have hH_cont : ContinuousOn H (Icc 0 T) := by
    exact ((Real.continuous_exp.comp (continuous_const.mul continuous_id)).continuousOn.mul
      hG_cont).sub (continuous_const.mul continuous_id).continuousOn
  have hH_anti : AntitoneOn H (Icc 0 T) := by
    apply antitoneOn_of_deriv_nonpos (convex_Icc 0 T) hH_cont
    · intro u hu
      rw [interior_Icc] at hu
      have hd_exp : HasDerivAt (fun s => Real.exp (-C * s)) (-C * Real.exp (-C * u)) u := by
        simpa [mul_comm] using ((hasDerivAt_id u).const_mul (-C)).exp
      exact ((hd_exp.mul (hG_deriv u hu)).sub ((hasDerivAt_id u).const_mul (A * T))).differentiableAt.differentiableWithinAt
    · intro u hu
      rw [interior_Icc] at hu
      have hd_exp : HasDerivAt (fun s => Real.exp (-C * s)) (-C * Real.exp (-C * u)) u := by
        simpa [mul_comm] using ((hasDerivAt_id u).const_mul (-C)).exp
      have hd_H : HasDerivAt H
          (Real.exp (-C * u) * (D u - C * G u) - A * T) u := by
        have hraw := (hd_exp.mul (hG_deriv u hu)).sub ((hasDerivAt_id u).const_mul (A * T))
        refine hraw.congr_deriv ?_
        ring
      rw [hd_H.deriv]
      have hb := hbound u ⟨hu.1.le, hu.2.le⟩
      have hexp_le : Real.exp (-C * u) ≤ 1 := Real.exp_le_one_iff.mpr (by nlinarith [hu.1])
      have hexp_nn : 0 ≤ Real.exp (-C * u) := (Real.exp_pos _).le
      have h1 : D u - C * G u ≤ A * u := by linarith
      have h2 : A * u ≤ A * T := mul_le_mul_of_nonneg_left hu.2.le hA
      have h3 : Real.exp (-C * u) * (D u - C * G u) ≤ Real.exp (-C * u) * (A * T) :=
        mul_le_mul_of_nonneg_left (h1.trans h2) hexp_nn
      have h4 : Real.exp (-C * u) * (A * T) ≤ 1 * (A * T) :=
        mul_le_mul_of_nonneg_right hexp_le (mul_nonneg hA hT)
      linarith
  have hHt_le : H t ≤ H 0 := hH_anti ⟨le_rfl, hT⟩ ht ht.1
  have hH0 : H 0 = 0 := by simp [H, G]
  have hGt_le : G t ≤ A * T * T * Real.exp (C * T) := by
    have h1 : Real.exp (-C * t) * G t ≤ A * T * t := by dsimp [H] at hHt_le hH0; linarith
    have h2 : G t ≤ A * T * t * Real.exp (C * t) := by
      have hm := mul_le_mul_of_nonneg_right h1 (Real.exp_pos (C * t)).le
      have hcancel : Real.exp (-C * t) * G t * Real.exp (C * t) = G t := by
        rw [mul_right_comm, ← Real.exp_add]
        simp
      linarith
    have h3 : A * T * t * Real.exp (C * t) ≤ A * T * T * Real.exp (C * T) := by
      apply mul_le_mul
      · exact mul_le_mul_of_nonneg_left ht.2 (mul_nonneg hA hT)
      · exact Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left ht.2 hC)
      · exact (Real.exp_pos _).le
      · exact mul_nonneg (mul_nonneg hA hT) hT
    exact h2.trans h3
  have hbt := hbound t ht
  have hAt : A * t ≤ A * T := mul_le_mul_of_nonneg_left ht.2 hA
  have hCG : C * G t ≤ C * (A * T * T * Real.exp (C * T)) :=
    mul_le_mul_of_nonneg_left hGt_le hC
  linarith

/-- Grönwall's lemma: a non-negative continuous function on `[0, T]` with
`D t ≤ C * ∫ s in 0..t, D s` must vanish on `[0, T]`. -/
theorem gronwall_zero {D : ℝ → ℝ} {C T : ℝ} (hC : 0 ≤ C) (hT : 0 ≤ T)
    (hcont : ContinuousOn D (Icc 0 T)) (hnonneg : ∀ t ∈ Icc 0 T, 0 ≤ D t)
    (hbound : ∀ t ∈ Icc 0 T, D t ≤ C * ∫ s in (0 : ℝ)..t, D s)
    {t : ℝ} (ht : t ∈ Icc 0 T) : D t = 0 := by
  have hle := gronwall_linear (le_refl 0) hC hT hcont (by simpa using hbound) ht
  simp only [zero_mul] at hle
  exact le_antisymm hle (hnonneg t ht)

theorem abs_discForce_le {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω} [IsFiniteMeasure μ]
    (c : ℝ) (pos : Ω → ℝ) (z : ℝ) :
    |discForce c μ pos z| ≤ |c| * (μ univ).toReal := by
  rw [discForce, abs_mul]
  have h1 : 0 ≤ (μ {j | z < pos j}).toReal := ENNReal.toReal_nonneg
  have h2 : 0 ≤ (μ {j | pos j < z}).toReal := ENNReal.toReal_nonneg
  have hle1 : (μ {j | z < pos j}).toReal ≤ (μ univ).toReal :=
    ENNReal.toReal_mono (measure_ne_top μ univ) (measure_mono (subset_univ _))
  have hle2 : (μ {j | pos j < z}).toReal ≤ (μ univ).toReal :=
    ENNReal.toReal_mono (measure_ne_top μ univ) (measure_mono (subset_univ _))
  have habs : |(μ {j | z < pos j}).toReal - (μ {j | pos j < z}).toReal| ≤ (μ univ).toReal :=
    abs_le.mpr ⟨by linarith, by linarith⟩
  exact mul_le_mul_of_nonneg_left habs (abs_nonneg c)

/-- **Bridge from `discForce` to `discPull`.** If the mass of stars in any measurable set `s`
is given by the Lebesgue integral of a non-negative integrable density `n`, then `discForce`
equals `discPull`. -/
theorem discForce_eq_discPull {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω}
    (c : ℝ) {pos : Ω → ℝ} {n : ℝ → ℝ}
    (hn_nn : ∀ y, 0 ≤ n y) (hn_int : Integrable n)
    (hdens : ∀ s : Set ℝ, MeasurableSet s →
      μ (pos ⁻¹' s) = ∫⁻ y in s, ENNReal.ofReal (n y)) (z : ℝ) :
    discForce c μ pos z = discPull c n z := by
  have hset : ∀ s : Set ℝ, MeasurableSet s →
      (μ (pos ⁻¹' s)).toReal = ∫ y in s, n y := by
    intro s hs
    rw [hdens s hs,
      ← ofReal_integral_eq_lintegral_ofReal hn_int.integrableOn
        (Filter.Eventually.of_forall hn_nn),
      ENNReal.toReal_ofReal (setIntegral_nonneg hs fun y _ => hn_nn y)]
  have h1 : {j | z < pos j} = pos ⁻¹' Ioi z := rfl
  have h2 : {j | pos j < z} = pos ⁻¹' Iio z := rfl
  rw [discForce, discPull, h1, h2, hset (Ioi z) measurableSet_Ioi,
    hset (Iio z) measurableSet_Iio]

/-- **Density bound implies the `hbounded` hypothesis of `lagrangian_unique`.** If the mass
of stars in any measurable set `s` is given by `n` with `n ≤ ρ_max` (`0 ≤ ρ_max`), then the
mass in any closed ball of radius `r ≥ 0` is at most `2 * ρ_max * r`. -/
theorem measure_ball_le_of_density {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω}
    {pos : Ω → ℝ} {n : ℝ → ℝ} {ρ_max : ℝ}
    (hρ : 0 ≤ ρ_max) (hn_le : ∀ y, n y ≤ ρ_max)
    (hdens : ∀ s : Set ℝ, MeasurableSet s →
      μ (pos ⁻¹' s) = ∫⁻ y in s, ENNReal.ofReal (n y))
    (y r : ℝ) (hr : 0 ≤ r) :
    (μ {j | |pos j - y| ≤ r}).toReal ≤ 2 * ρ_max * r := by
  have hpre : {j | |pos j - y| ≤ r} = pos ⁻¹' Icc (y - r) (y + r) := by
    ext j
    simp only [mem_ofPred_eq, mem_preimage, mem_Icc, abs_sub_le_iff]
    constructor <;> intro h <;> constructor <;> linarith
  rw [hpre, hdens (Icc (y - r) (y + r)) measurableSet_Icc]
  have hle : ∫⁻ x in Icc (y - r) (y + r), ENNReal.ofReal (n x)
      ≤ ENNReal.ofReal (2 * ρ_max * r) := by
    calc ∫⁻ x in Icc (y - r) (y + r), ENNReal.ofReal (n x)
        ≤ ∫⁻ _ in Icc (y - r) (y + r), ENNReal.ofReal ρ_max :=
          lintegral_mono fun x => ENNReal.ofReal_le_ofReal (hn_le x)
      _ = ENNReal.ofReal ρ_max * volume (Icc (y - r) (y + r)) := by
          rw [setLIntegral_const]
      _ = ENNReal.ofReal ρ_max * ENNReal.ofReal ((y + r) - (y - r)) := by
          rw [Real.volume_Icc]
      _ = ENNReal.ofReal (2 * ρ_max * r) := by
          rw [← ENNReal.ofReal_mul hρ]; congr 1; ring
  exact ENNReal.toReal_le_of_le_ofReal (by positivity) hle

private theorem discForce_eq_integral_sgn {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω}
    [IsFiniteMeasure μ] (c : ℝ) {pos : Ω → ℝ} (hpos : Measurable pos) (z : ℝ) :
    discForce c μ pos z = c * ∫ j, ((if z < pos j then (1 : ℝ) else 0)
      - (if pos j < z then (1 : ℝ) else 0)) ∂μ := by
  have hm1 : MeasurableSet {j | z < pos j} := measurableSet_lt measurable_const hpos
  have hm2 : MeasurableSet {j | pos j < z} := measurableSet_lt hpos measurable_const
  have hi1 : Integrable (fun j => if z < pos j then (1 : ℝ) else 0) μ := by
    have : (fun j => if z < pos j then (1 : ℝ) else 0) = ({j | z < pos j}).indicator 1 := by
      ext j; simp [Set.indicator]
    rw [this]
    exact (integrable_const (1 : ℝ)).indicator hm1
  have hi2 : Integrable (fun j => if pos j < z then (1 : ℝ) else 0) μ := by
    have : (fun j => if pos j < z then (1 : ℝ) else 0) = ({j | pos j < z}).indicator 1 := by
      ext j; simp [Set.indicator]
    rw [this]
    exact (integrable_const (1 : ℝ)).indicator hm2
  have hv1 : ∫ j, (if z < pos j then (1 : ℝ) else 0) ∂μ = (μ {j | z < pos j}).toReal := by
    have : (fun j => if z < pos j then (1 : ℝ) else 0) = ({j | z < pos j}).indicator 1 := by
      ext j; simp [Set.indicator]
    rw [this, integral_indicator_one hm1, Measure.real_def]
  have hv2 : ∫ j, (if pos j < z then (1 : ℝ) else 0) ∂μ = (μ {j | pos j < z}).toReal := by
    have : (fun j => if pos j < z then (1 : ℝ) else 0) = ({j | pos j < z}).indicator 1 := by
      ext j; simp [Set.indicator]
    rw [this, integral_indicator_one hm2, Measure.real_def]
  rw [discForce, integral_sub hi1 hi2, hv1, hv2]

private theorem abs_sgn_diff_le (x₁ y₁ x₂ y₂ : ℝ) :
    |((if x₁ < y₁ then (1 : ℝ) else 0) - (if y₁ < x₁ then (1 : ℝ) else 0))
      - ((if x₂ < y₂ then (1 : ℝ) else 0) - (if y₂ < x₂ then (1 : ℝ) else 0))|
    ≤ 2 * ((if |y₁ - x₁| ≤ 2 * |x₁ - x₂| then (1 : ℝ) else 0)
         + (if |y₁ - x₁| ≤ 2 * |y₁ - y₂| then (1 : ℝ) else 0)) := by
  have hclose : ¬(x₁ < y₁ ∧ x₂ < y₂) → ¬(y₁ < x₁ ∧ y₂ < x₂) → ¬(x₁ = y₁ ∧ x₂ = y₂) →
      |y₁ - x₁| ≤ 2 * |x₁ - x₂| ∨ |y₁ - x₁| ≤ 2 * |y₁ - y₂| := by
    intro h1 h2 h3
    have hsum : |y₁ - x₁| ≤ |x₁ - x₂| + |y₁ - y₂| := by
      rcases lt_trichotomy x₁ y₁ with hlt | heq | hgt
      · have hle : y₂ ≤ x₂ := le_of_not_gt fun hx => h1 ⟨hlt, hx⟩
        rw [abs_of_pos (sub_pos.mpr hlt)]
        have : y₁ - x₁ ≤ (y₁ - y₂) + (x₂ - x₁) := by linarith
        calc y₁ - x₁ ≤ (y₁ - y₂) + (x₂ - x₁) := this
          _ ≤ |y₁ - y₂| + |x₂ - x₁| := add_le_add (le_abs_self _) (le_abs_self _)
          _ = |x₁ - x₂| + |y₁ - y₂| := by rw [abs_sub_comm x₂ x₁]; ring
      · rw [heq, sub_self, abs_zero]
        positivity
      · have hle : x₂ ≤ y₂ := le_of_not_gt fun hx => h2 ⟨hgt, hx⟩
        rw [abs_of_neg (sub_neg.mpr hgt)]
        have : -(y₁ - x₁) ≤ (x₁ - x₂) + (y₂ - y₁) := by linarith
        calc -(y₁ - x₁) ≤ (x₁ - x₂) + (y₂ - y₁) := this
          _ ≤ |x₁ - x₂| + |y₂ - y₁| := add_le_add (le_abs_self _) (le_abs_self _)
          _ = |x₁ - x₂| + |y₁ - y₂| := by rw [abs_sub_comm y₂ y₁]
    rcases le_total |x₁ - x₂| |y₁ - y₂| with h | h
    · right; linarith
    · left; linarith
  by_cases h1 : x₁ < y₁ ∧ x₂ < y₂
  · simp [h1.1, h1.2, not_lt.mpr h1.1.le, not_lt.mpr h1.2.le]
    positivity
  · by_cases h2 : y₁ < x₁ ∧ y₂ < x₂
    · simp [h2.1, h2.2, not_lt.mpr h2.1.le, not_lt.mpr h2.2.le]
      positivity
    · by_cases h3 : x₁ = y₁ ∧ x₂ = y₂
      · simp [h3.1, h3.2]
      · have hc := hclose h1 h2 h3
        have hleft : |((if x₁ < y₁ then (1 : ℝ) else 0) - (if y₁ < x₁ then (1 : ℝ) else 0))
            - ((if x₂ < y₂ then (1 : ℝ) else 0) - (if y₂ < x₂ then (1 : ℝ) else 0))| ≤ 2 := by
          split_ifs <;> norm_num
        rcases hc with hc | hc
        · simp only [hc, ite_true]
          have hnn : 0 ≤ (if |y₁ - x₁| ≤ 2 * |y₁ - y₂| then (1 : ℝ) else 0) := by split_ifs <;> norm_num
          linarith
        · simp only [hc, ite_true]
          have hnn : 0 ≤ (if |y₁ - x₁| ≤ 2 * |x₁ - x₂| then (1 : ℝ) else 0) := by split_ifs <;> norm_num
          linarith

/-- Joint measurability of a Carathéodory function `f : Ω × ℝ → ℝ` (measurable in `i` for
each `t`, continuous in `t` for each `i`). -/
private theorem measurable_caratheodory {Ω : Type*} [MeasurableSpace Ω] {f : Ω → ℝ → ℝ}
    (hmeas : ∀ t, Measurable fun i => f i t) (hcont : ∀ i, Continuous (f i)) :
    Measurable fun p : Ω × ℝ => f p.1 p.2 := by
  let approx : ℕ → Ω × ℝ → ℝ := fun n p =>
    f p.1 ((⌊p.2 * (2 : ℝ) ^ n⌋ : ℝ) / (2 : ℝ) ^ n)
  have hm_approx : ∀ n, Measurable (approx n) := by
    intro n
    have hfloor : ∀ k : ℤ, MeasurableSet {p : Ω × ℝ | ⌊p.2 * (2 : ℝ) ^ n⌋ = k} := by
      intro k
      have : {p : Ω × ℝ | ⌊p.2 * (2 : ℝ) ^ n⌋ = k} =
          (fun p : Ω × ℝ => p.2 * (2 : ℝ) ^ n) ⁻¹' Ico (k : ℝ) (k + 1) := by
        ext p; simp [Int.floor_eq_iff]
      rw [this]
      exact (measurable_snd.mul_const _) measurableSet_Ico
    intro s hs
    have hpre : approx n ⁻¹' s =
        ⋃ k : ℤ, ({p : Ω × ℝ | ⌊p.2 * (2 : ℝ) ^ n⌋ = k} ∩
          {p : Ω × ℝ | f p.1 ((k : ℝ) / (2 : ℝ) ^ n) ∈ s}) := by
      ext p; simp [approx]
    rw [hpre]
    apply MeasurableSet.iUnion
    intro k
    exact (hfloor k).inter ((hmeas _).comp measurable_fst hs)
  refine measurable_of_tendsto_metrizable hm_approx (tendsto_pi_nhds.mpr fun p => ?_)
  apply (hcont p.1).continuousAt.tendsto.comp
  rw [Metric.tendsto_atTop]
  intro ε hε
  obtain ⟨N, hN⟩ := exists_pow_lt_of_lt_one hε (by norm_num : (1 / 2 : ℝ) < 1)
  refine ⟨N, fun n hn => ?_⟩
  rw [Real.dist_eq]
  have hpow_pos : (0 : ℝ) < (2 : ℝ) ^ n := by positivity
  have h1 : (⌊p.2 * (2 : ℝ) ^ n⌋ : ℝ) ≤ p.2 * (2 : ℝ) ^ n := Int.floor_le _
  have h2 : p.2 * (2 : ℝ) ^ n < (⌊p.2 * (2 : ℝ) ^ n⌋ : ℝ) + 1 := Int.lt_floor_add_one _
  have hsub : |((⌊p.2 * (2 : ℝ) ^ n⌋ : ℝ) / (2 : ℝ) ^ n) - p.2| < (1 / 2 : ℝ) ^ n := by
    rw [abs_of_nonpos]
    · have : p.2 - (⌊p.2 * (2 : ℝ) ^ n⌋ : ℝ) / (2 : ℝ) ^ n < 1 / (2 : ℝ) ^ n := by
        rw [sub_lt_iff_lt_add, ← add_div, lt_div_iff₀ hpow_pos]
        linarith
      simpa [one_div_pow] using this
    · rw [sub_nonpos, div_le_iff₀ hpow_pos]
      exact h1
  exact hsub.trans_le ((pow_le_pow_of_le_one (by norm_num) (by norm_num) hn).trans hN.le)

/-- `L¹` Lipschitz bound for the disc's self-gravity between two configurations, when the
first configuration has mass density at most `ρ_max`. -/
theorem discForce_L1_le {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω} [IsFiniteMeasure μ]
    (c : ℝ) {ρ_max : ℝ} (hρ : 0 ≤ ρ_max) {pos₁ pos₂ : Ω → ℝ}
    (hpos₁ : Measurable pos₁) (hpos₂ : Measurable pos₂)
    (hbounded : ∀ y r, 0 ≤ r → (μ {j | |pos₁ j - y| ≤ r}).toReal ≤ 2 * ρ_max * r)
    (hint : Integrable (fun i => |pos₁ i - pos₂ i|) μ) :
    ∫ i, |discForce c μ pos₁ (pos₁ i) - discForce c μ pos₂ (pos₂ i)| ∂μ
      ≤ 16 * |c| * ρ_max * ∫ i, |pos₁ i - pos₂ i| ∂μ := by
  set δ : Ω → ℝ := fun i => |pos₁ i - pos₂ i|
  have hδ_meas : Measurable δ := continuous_abs.measurable.comp (hpos₁.sub hpos₂)
  let S : Ω → Ω → ℝ := fun i j =>
    (if |pos₁ j - pos₁ i| ≤ 2 * δ i then (1 : ℝ) else 0)
    + (if |pos₁ j - pos₁ i| ≤ 2 * δ j then (1 : ℝ) else 0)
  have hpoint : ∀ i, |discForce c μ pos₁ (pos₁ i) - discForce c μ pos₂ (pos₂ i)|
      ≤ 2 * |c| * ∫ j, S i j ∂μ := by
    intro i
    rw [discForce_eq_integral_sgn c hpos₁ (pos₁ i),
        discForce_eq_integral_sgn c hpos₂ (pos₂ i), ← mul_sub, abs_mul]
    have hi_s1 : Integrable (fun j => (if pos₁ i < pos₁ j then (1 : ℝ) else 0)
        - (if pos₁ j < pos₁ i then (1 : ℝ) else 0)) μ := by
      refine Integrable.sub ?_ ?_
      · have : (fun j => if pos₁ i < pos₁ j then (1 : ℝ) else 0) = ({j | pos₁ i < pos₁ j}).indicator 1 := by ext j; simp [Set.indicator]
        rw [this]; exact (integrable_const _).indicator (measurableSet_lt measurable_const hpos₁)
      · have : (fun j => if pos₁ j < pos₁ i then (1 : ℝ) else 0) = ({j | pos₁ j < pos₁ i}).indicator 1 := by ext j; simp [Set.indicator]
        rw [this]; exact (integrable_const _).indicator (measurableSet_lt hpos₁ measurable_const)
    have hi_s2 : Integrable (fun j => (if pos₂ i < pos₂ j then (1 : ℝ) else 0)
        - (if pos₂ j < pos₂ i then (1 : ℝ) else 0)) μ := by
      refine Integrable.sub ?_ ?_
      · have : (fun j => if pos₂ i < pos₂ j then (1 : ℝ) else 0) = ({j | pos₂ i < pos₂ j}).indicator 1 := by ext j; simp [Set.indicator]
        rw [this]; exact (integrable_const _).indicator (measurableSet_lt measurable_const hpos₂)
      · have : (fun j => if pos₂ j < pos₂ i then (1 : ℝ) else 0) = ({j | pos₂ j < pos₂ i}).indicator 1 := by ext j; simp [Set.indicator]
        rw [this]; exact (integrable_const _).indicator (measurableSet_lt hpos₂ measurable_const)
    have hi_S : Integrable (S i) μ := by
      refine Integrable.add ?_ ?_
      · have : (fun j => if |pos₁ j - pos₁ i| ≤ 2 * δ i then (1 : ℝ) else 0)
            = ({j | |pos₁ j - pos₁ i| ≤ 2 * δ i}).indicator 1 := by ext j; simp [Set.indicator]
        rw [this]
        exact (integrable_const _).indicator (measurableSet_le (continuous_abs.measurable.comp (hpos₁.sub_const _)) measurable_const)
      · have : (fun j => if |pos₁ j - pos₁ i| ≤ 2 * δ j then (1 : ℝ) else 0)
            = ({j | |pos₁ j - pos₁ i| ≤ 2 * δ j}).indicator 1 := by ext j; simp [Set.indicator]
        rw [this]
        exact (integrable_const _).indicator (measurableSet_le (continuous_abs.measurable.comp (hpos₁.sub_const _)) (hδ_meas.const_mul 2))
    rw [← integral_sub hi_s1 hi_s2]
    calc |c| * |∫ j, (((if pos₁ i < pos₁ j then (1 : ℝ) else 0) - (if pos₁ j < pos₁ i then (1 : ℝ) else 0))
            - ((if pos₂ i < pos₂ j then (1 : ℝ) else 0) - (if pos₂ j < pos₂ i then (1 : ℝ) else 0))) ∂μ|
        ≤ |c| * ∫ j, |((if pos₁ i < pos₁ j then (1 : ℝ) else 0) - (if pos₁ j < pos₁ i then (1 : ℝ) else 0))
            - ((if pos₂ i < pos₂ j then (1 : ℝ) else 0) - (if pos₂ j < pos₂ i then (1 : ℝ) else 0))| ∂μ :=
          mul_le_mul_of_nonneg_left abs_integral_le_integral_abs (abs_nonneg c)
      _ ≤ |c| * ∫ j, 2 * S i j ∂μ := by
          apply mul_le_mul_of_nonneg_left _ (abs_nonneg c)
          exact integral_mono (hi_s1.sub hi_s2).abs (hi_S.const_mul 2)
            fun j => abs_sgn_diff_le (pos₁ i) (pos₁ j) (pos₂ i) (pos₂ j)
      _ = 2 * |c| * ∫ j, S i j ∂μ := by
          rw [integral_const_mul]; ring
  -- Bound the double lintegral via Tonelli.
  have hdouble_enn : ∫⁻ i, ∫⁻ j, ENNReal.ofReal (S i j) ∂μ ∂μ
      ≤ ∫⁻ i, ENNReal.ofReal (8 * ρ_max * δ i) ∂μ := by
    have hsplit : ∀ i j, ENNReal.ofReal (S i j)
        = ENNReal.ofReal (if |pos₁ j - pos₁ i| ≤ 2 * δ i then (1 : ℝ) else 0)
        + ENNReal.ofReal (if |pos₁ j - pos₁ i| ≤ 2 * δ j then (1 : ℝ) else 0) := by
      intro i j
      exact ENNReal.ofReal_add (by split_ifs <;> norm_num) (by split_ifs <;> norm_num)
    have h1_meas : AEMeasurable
        (fun p : Ω × Ω => ENNReal.ofReal (if |pos₁ p.2 - pos₁ p.1| ≤ 2 * δ p.1 then (1 : ℝ) else 0))
        (μ.prod μ) := by
      apply Measurable.aemeasurable
      exact ENNReal.measurable_ofReal.comp <|
        Measurable.ite (measurableSet_le
          (continuous_abs.measurable.comp ((hpos₁.comp measurable_snd).sub (hpos₁.comp measurable_fst)))
          ((hδ_meas.comp measurable_fst).const_mul 2)) measurable_const measurable_const
    have h2_meas : AEMeasurable
        (fun p : Ω × Ω => ENNReal.ofReal (if |pos₁ p.2 - pos₁ p.1| ≤ 2 * δ p.2 then (1 : ℝ) else 0))
        (μ.prod μ) := by
      apply Measurable.aemeasurable
      exact ENNReal.measurable_ofReal.comp <|
        Measurable.ite (measurableSet_le
          (continuous_abs.measurable.comp ((hpos₁.comp measurable_snd).sub (hpos₁.comp measurable_fst)))
          ((hδ_meas.comp measurable_snd).const_mul 2)) measurable_const measurable_const
    have heval : ∀ i, ∫⁻ j, ENNReal.ofReal (if |pos₁ j - pos₁ i| ≤ 2 * δ i then (1 : ℝ) else 0) ∂μ
        ≤ ENNReal.ofReal (4 * ρ_max * δ i) := by
      intro i
      have hm : MeasurableSet {j | |pos₁ j - pos₁ i| ≤ 2 * δ i} :=
        measurableSet_le (continuous_abs.measurable.comp (hpos₁.sub_const _)) measurable_const
      have hind : (fun j => ENNReal.ofReal (if |pos₁ j - pos₁ i| ≤ 2 * δ i then (1 : ℝ) else 0))
          = ({j | |pos₁ j - pos₁ i| ≤ 2 * δ i}).indicator 1 := by
        ext j; by_cases h : |pos₁ j - pos₁ i| ≤ 2 * δ i <;> simp [Set.indicator, h]
      rw [hind, lintegral_indicator_one hm]
      have hbd := hbounded (pos₁ i) (2 * δ i) (by positivity)
      rw [← ENNReal.ofReal_toReal (measure_ne_top μ _)]
      exact ENNReal.ofReal_le_ofReal (by linarith)
    calc ∫⁻ i, ∫⁻ j, ENNReal.ofReal (S i j) ∂μ ∂μ
        = ∫⁻ i, (∫⁻ j, ENNReal.ofReal (if |pos₁ j - pos₁ i| ≤ 2 * δ i then (1 : ℝ) else 0) ∂μ
            + ∫⁻ j, ENNReal.ofReal (if |pos₁ j - pos₁ i| ≤ 2 * δ j then (1 : ℝ) else 0) ∂μ) ∂μ := by
          congr 1; ext i
          simp_rw [hsplit i]
          exact lintegral_add_left' (Measurable.aemeasurable (ENNReal.measurable_ofReal.comp (Measurable.ite (measurableSet_le (continuous_abs.measurable.comp (hpos₁.sub_const _)) measurable_const) measurable_const measurable_const))) _
      _ = (∫⁻ i, ∫⁻ j, ENNReal.ofReal (if |pos₁ j - pos₁ i| ≤ 2 * δ i then (1 : ℝ) else 0) ∂μ ∂μ)
          + (∫⁻ i, ∫⁻ j, ENNReal.ofReal (if |pos₁ j - pos₁ i| ≤ 2 * δ j then (1 : ℝ) else 0) ∂μ ∂μ) := by
          apply lintegral_add_left'
          exact h1_meas.lintegral_prod_right'
      _ = (∫⁻ i, ∫⁻ j, ENNReal.ofReal (if |pos₁ j - pos₁ i| ≤ 2 * δ i then (1 : ℝ) else 0) ∂μ ∂μ)
          + (∫⁻ j, ∫⁻ i, ENNReal.ofReal (if |pos₁ j - pos₁ i| ≤ 2 * δ j then (1 : ℝ) else 0) ∂μ ∂μ) := by
          congr 1
          exact lintegral_lintegral_swap h2_meas
      _ ≤ (∫⁻ i, ENNReal.ofReal (4 * ρ_max * δ i) ∂μ)
          + (∫⁻ j, ENNReal.ofReal (4 * ρ_max * δ j) ∂μ) := by
          apply add_le_add (lintegral_mono heval)
          apply lintegral_mono
          intro j
          have hsym : ∀ i, |pos₁ j - pos₁ i| = |pos₁ i - pos₁ j| := fun i => abs_sub_comm _ _
          simp_rw [hsym]
          exact heval j
      _ = ∫⁻ i, ENNReal.ofReal (8 * ρ_max * δ i) ∂μ := by
          rw [← lintegral_add_left (f := fun i => ENNReal.ofReal (4 * ρ_max * δ i)) (ENNReal.measurable_ofReal.comp (hδ_meas.const_mul _))]
          congr 1; ext i
          rw [← ENNReal.ofReal_add (by positivity) (by positivity)]
          ring_nf
  -- Convert the ENNReal bound back to Bochner integrals.
  have hS_nn : ∀ i j, 0 ≤ S i j := fun i j => by dsimp [S]; split_ifs <;> norm_num
  have hLHS_enn : ∫⁻ i, ENNReal.ofReal |discForce c μ pos₁ (pos₁ i) - discForce c μ pos₂ (pos₂ i)| ∂μ
      ≤ ENNReal.ofReal (16 * |c| * ρ_max) * ∫⁻ i, ENNReal.ofReal (δ i) ∂μ := by
    have hpt_enn : ∀ i,
        ENNReal.ofReal |discForce c μ pos₁ (pos₁ i) - discForce c μ pos₂ (pos₂ i)|
        ≤ ENNReal.ofReal (2 * |c|) * ∫⁻ j, ENNReal.ofReal (S i j) ∂μ := by
      intro i
      have hi_S : Integrable (S i) μ := by
        refine Integrable.add ?_ ?_
        · have : (fun j => if |pos₁ j - pos₁ i| ≤ 2 * δ i then (1 : ℝ) else 0)
              = ({j | |pos₁ j - pos₁ i| ≤ 2 * δ i}).indicator 1 := by ext j; simp [Set.indicator]
          rw [this]
          exact (integrable_const _).indicator (measurableSet_le (continuous_abs.measurable.comp (hpos₁.sub_const _)) measurable_const)
        · have : (fun j => if |pos₁ j - pos₁ i| ≤ 2 * δ j then (1 : ℝ) else 0)
              = ({j | |pos₁ j - pos₁ i| ≤ 2 * δ j}).indicator 1 := by ext j; simp [Set.indicator]
          rw [this]
          exact (integrable_const _).indicator (measurableSet_le (continuous_abs.measurable.comp (hpos₁.sub_const _)) (hδ_meas.const_mul 2))
      calc ENNReal.ofReal |discForce c μ pos₁ (pos₁ i) - discForce c μ pos₂ (pos₂ i)|
          ≤ ENNReal.ofReal (2 * |c| * ∫ j, S i j ∂μ) := ENNReal.ofReal_le_ofReal (hpoint i)
        _ = ENNReal.ofReal (2 * |c|) * ENNReal.ofReal (∫ j, S i j ∂μ) :=
            ENNReal.ofReal_mul (by positivity)
        _ = ENNReal.ofReal (2 * |c|) * ∫⁻ j, ENNReal.ofReal (S i j) ∂μ := by
            rw [← ofReal_integral_eq_lintegral_ofReal hi_S (Filter.Eventually.of_forall (hS_nn i))]
    calc ∫⁻ i, ENNReal.ofReal |discForce c μ pos₁ (pos₁ i) - discForce c μ pos₂ (pos₂ i)| ∂μ
        ≤ ∫⁻ i, ENNReal.ofReal (2 * |c|) * ∫⁻ j, ENNReal.ofReal (S i j) ∂μ ∂μ :=
          lintegral_mono hpt_enn
      _ = ENNReal.ofReal (2 * |c|) * ∫⁻ i, ∫⁻ j, ENNReal.ofReal (S i j) ∂μ ∂μ :=
          lintegral_const_mul' _ _ ENNReal.ofReal_ne_top
      _ ≤ ENNReal.ofReal (2 * |c|) * ∫⁻ i, ENNReal.ofReal (8 * ρ_max * δ i) ∂μ :=
          mul_le_mul_right hdouble_enn _
      _ = ENNReal.ofReal (2 * |c|) * (ENNReal.ofReal (8 * ρ_max) * ∫⁻ i, ENNReal.ofReal (δ i) ∂μ) := by
          congr 1
          have : (fun i => ENNReal.ofReal (8 * ρ_max * δ i))
              = fun i => ENNReal.ofReal (8 * ρ_max) * ENNReal.ofReal (δ i) := by
            ext i; exact ENNReal.ofReal_mul (by positivity)
          rw [this, lintegral_const_mul' _ _ ENNReal.ofReal_ne_top]
      _ = ENNReal.ofReal (16 * |c| * ρ_max) * ∫⁻ i, ENNReal.ofReal (δ i) ∂μ := by
          rw [← mul_assoc, ← ENNReal.ofReal_mul (by positivity)]
          congr 2; ring
  have hdisc_meas : ∀ (pos : Ω → ℝ), Measurable pos → Measurable fun i => discForce c μ pos (pos i) := by
    intro pos hpos
    have h1 : Measurable fun i => (μ {j | pos i < pos j}).toReal := by
      have hm : Measurable fun p : Ω × Ω =>
          ENNReal.ofReal (if pos p.1 < pos p.2 then (1 : ℝ) else 0) :=
        ENNReal.measurable_ofReal.comp <|
          Measurable.ite (measurableSet_lt (hpos.comp measurable_fst) (hpos.comp measurable_snd))
            measurable_const measurable_const
      have heq : (fun i => (μ {j | pos i < pos j}).toReal)
          = fun i => (∫⁻ j, ENNReal.ofReal (if pos i < pos j then (1 : ℝ) else 0) ∂μ).toReal := by
        ext i
        have hind : (fun j => ENNReal.ofReal (if pos i < pos j then (1 : ℝ) else 0))
            = ({j | pos i < pos j}).indicator 1 := by
          ext j; by_cases h : pos i < pos j <;> simp [Set.indicator, h]
        rw [hind, lintegral_indicator_one (measurableSet_lt measurable_const hpos)]
      rw [heq]
      exact ENNReal.measurable_toReal.comp hm.lintegral_prod_right'
    have h2 : Measurable fun i => (μ {j | pos j < pos i}).toReal := by
      have hm : Measurable fun p : Ω × Ω =>
          ENNReal.ofReal (if pos p.2 < pos p.1 then (1 : ℝ) else 0) :=
        ENNReal.measurable_ofReal.comp <|
          Measurable.ite (measurableSet_lt (hpos.comp measurable_snd) (hpos.comp measurable_fst))
            measurable_const measurable_const
      have heq : (fun i => (μ {j | pos j < pos i}).toReal)
          = fun i => (∫⁻ j, ENNReal.ofReal (if pos j < pos i then (1 : ℝ) else 0) ∂μ).toReal := by
        ext i
        have hind : (fun j => ENNReal.ofReal (if pos j < pos i then (1 : ℝ) else 0))
            = ({j | pos j < pos i}).indicator 1 := by
          ext j; by_cases h : pos j < pos i <;> simp [Set.indicator, h]
        rw [hind, lintegral_indicator_one (measurableSet_lt hpos measurable_const)]
      rw [heq]
      exact ENNReal.measurable_toReal.comp hm.lintegral_prod_right'
    exact (h1.sub h2).const_mul c
  have hlhs_int : Integrable (fun i => |discForce c μ pos₁ (pos₁ i) - discForce c μ pos₂ (pos₂ i)|) μ := by
    refine Integrable.of_bound (continuous_abs.measurable.comp ((hdisc_meas pos₁ hpos₁).sub (hdisc_meas pos₂ hpos₂))).aestronglyMeasurable
      (2 * |c| * (μ univ).toReal) (Filter.Eventually.of_forall fun i => ?_)
    rw [Real.norm_eq_abs, abs_abs]
    calc |discForce c μ pos₁ (pos₁ i) - discForce c μ pos₂ (pos₂ i)|
        ≤ |discForce c μ pos₁ (pos₁ i)| + |discForce c μ pos₂ (pos₂ i)| := abs_sub _ _
      _ ≤ |c| * (μ univ).toReal + |c| * (μ univ).toReal :=
          add_le_add (abs_discForce_le c pos₁ _) (abs_discForce_le c pos₂ _)
      _ = 2 * |c| * (μ univ).toReal := by ring
  rw [← ofReal_integral_eq_lintegral_ofReal hlhs_int (Filter.Eventually.of_forall fun _ => abs_nonneg _),
      ← ofReal_integral_eq_lintegral_ofReal hint (Filter.Eventually.of_forall fun _ => abs_nonneg _),
      ← ENNReal.ofReal_mul (by positivity)] at hLHS_enn
  exact (ENNReal.ofReal_le_ofReal_iff (by positivity)).mp hLHS_enn

/-- **Uniqueness (Theorem 2, Lagrangian form).** Two solutions starting from the same
star positions and velocities in a uniform halo and their own self-gravity must agree
for almost every star (and therefore give the same disc gravity everywhere and the same
orbit for every star), provided the first solution has bounded density. -/
theorem lagrangian_unique {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω} [IsFiniteMeasure μ]
    (c q : ℝ) {ρ_max : ℝ} (hρ : 0 ≤ ρ_max)
    {z₁ v₁ z₂ v₂ : Ω → ℝ → ℝ}
    (hmeas_z₁ : ∀ t ≥ 0, Measurable fun i => z₁ i t)
    (hmeas_v₁ : ∀ t ≥ 0, Measurable fun i => v₁ i t)
    (hmeas_z₂ : ∀ t ≥ 0, Measurable fun i => z₂ i t)
    (hmeas_v₂ : ∀ t ≥ 0, Measurable fun i => v₂ i t)
    (hinit_z : ∀ i, z₁ i 0 = z₂ i 0)
    (hinit_v : ∀ i, v₁ i 0 = v₂ i 0)
    (hz₁ : ∀ i t, HasDerivAt (z₁ i) (v₁ i t) t)
    (hv₁ : ∀ i t, HasDerivAt (v₁ i) (discForce c μ (fun j => z₁ j t) (z₁ i t) - q * z₁ i t) t)
    (hz₂ : ∀ i t, HasDerivAt (z₂ i) (v₂ i t) t)
    (hv₂ : ∀ i t, HasDerivAt (v₂ i) (discForce c μ (fun j => z₂ j t) (z₂ i t) - q * z₂ i t) t)
    (hbounded : ∀ t ≥ 0, ∀ y r, 0 ≤ r → (μ {j | |z₁ j t - y| ≤ r}).toReal ≤ 2 * ρ_max * r)
    {T : ℝ} (hT : 0 ≤ T) :
    (∀ t ∈ Icc 0 T, (∀ᵐ i ∂μ, z₁ i t = z₂ i t ∧ v₁ i t = v₂ i t)) ∧
    (∀ t ∈ Icc 0 T, ∀ z, discForce c μ (fun j => z₁ j t) z = discForce c μ (fun j => z₂ j t) z) ∧
    (∀ i, ∀ t ∈ Icc 0 T, z₁ i t = z₂ i t ∧ v₁ i t = v₂ i t) := by
  set M : ℝ := (μ univ).toReal
  set δ : Ω → ℝ → ℝ := fun i t => |z₁ i t - z₂ i t|
  set ε : Ω → ℝ → ℝ := fun i t => |v₁ i t - v₂ i t|
  set d : Ω → ℝ → ℝ := fun i t => δ i t + ε i t
  set Δa : Ω → ℝ → ℝ := fun i t =>
    discForce c μ (fun j => z₁ j t) (z₁ i t) - discForce c μ (fun j => z₂ j t) (z₂ i t)
  have hcont_z₁ : ∀ i, Continuous (z₁ i) := fun i => continuous_iff_continuousAt.mpr fun t => (hz₁ i t).continuousAt
  have hcont_v₁ : ∀ i, Continuous (v₁ i) := fun i => continuous_iff_continuousAt.mpr fun t => (hv₁ i t).continuousAt
  have hcont_z₂ : ∀ i, Continuous (z₂ i) := fun i => continuous_iff_continuousAt.mpr fun t => (hz₂ i t).continuousAt
  have hcont_v₂ : ∀ i, Continuous (v₂ i) := fun i => continuous_iff_continuousAt.mpr fun t => (hv₂ i t).continuousAt
  have hcont_δ : ∀ i, Continuous (δ i) := fun i => ((hcont_z₁ i).sub (hcont_z₂ i)).abs
  have hcont_ε : ∀ i, Continuous (ε i) := fun i => ((hcont_v₁ i).sub (hcont_v₂ i)).abs
  have hcont_d : ∀ i, Continuous (d i) := fun i => (hcont_δ i).add (hcont_ε i)
  -- Measurability of s ↦ Δa i s (difference of derivatives of continuous functions plus q * z).
  have hmeas_Δa_t : ∀ i, Measurable (Δa i) := by
    intro i
    have hderiv_v₁ : Measurable (deriv (v₁ i)) := measurable_deriv (v₁ i)
    have hderiv_v₂ : Measurable (deriv (v₂ i)) := measurable_deriv (v₂ i)
    have heq : Δa i = fun t => (deriv (v₁ i) t + q * z₁ i t) - (deriv (v₂ i) t + q * z₂ i t) := by
      ext t
      rw [(hv₁ i t).deriv, (hv₂ i t).deriv]
      dsimp [Δa]; ring
    rw [heq]
    exact (hderiv_v₁.add ((hcont_z₁ i).measurable.const_mul q)).sub
      (hderiv_v₂.add ((hcont_z₂ i).measurable.const_mul q))
  have hΔa_bd : ∀ i t, |Δa i t| ≤ 2 * |c| * M := by
    intro i t
    calc |Δa i t| ≤ |discForce c μ (fun j => z₁ j t) (z₁ i t)|
            + |discForce c μ (fun j => z₂ j t) (z₂ i t)| := abs_sub _ _
      _ ≤ |c| * M + |c| * M := add_le_add (abs_discForce_le c _ _) (abs_discForce_le c _ _)
      _ = 2 * |c| * M := by ring
  -- Integral inequalities for each star i on [0, T].
  have hδ_int : ∀ i, ∀ t ∈ Icc 0 T, δ i t ≤ ∫ s in (0 : ℝ)..t, ε i s := by
    intro i t ht
    have hsub : z₁ i t - z₂ i t = ∫ s in (0 : ℝ)..t, (v₁ i s - v₂ i s) := by
      have hd : ∀ s ∈ uIcc (0 : ℝ) t, HasDerivAt (fun u => z₁ i u - z₂ i u) (v₁ i s - v₂ i s) s :=
        fun s _ => (hz₁ i s).sub (hz₂ i s)
      have hint : IntervalIntegrable (fun s => v₁ i s - v₂ i s) volume 0 t :=
        ((hcont_v₁ i).sub (hcont_v₂ i)).intervalIntegrable 0 t
      rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd hint, hinit_z i, sub_self, sub_zero]
    rw [show δ i t = |z₁ i t - z₂ i t| from rfl, hsub]
    exact intervalIntegral.abs_integral_le_integral_abs ht.1
  have hε_int : ∀ i, ∀ t ∈ Icc 0 T,
      ε i t ≤ ∫ s in (0 : ℝ)..t, (|Δa i s| + |q| * δ i s) := by
    intro i t ht
    set rhs : ℝ → ℝ := fun s => Δa i s - q * (z₁ i s - z₂ i s)
    have hmeas_rhs : Measurable rhs :=
      (hmeas_Δa_t i).sub (((hcont_z₁ i).sub (hcont_z₂ i)).measurable.const_mul q)
    have hbdd_rhs : ∃ B, ∀ s ∈ Icc 0 t, ‖rhs s‖ ≤ B := by
      obtain ⟨Bz, hBz⟩ := isCompact_Icc.exists_bound_of_continuousOn
        (((hcont_z₁ i).sub (hcont_z₂ i)).continuousOn : ContinuousOn _ (Icc 0 t))
      refine ⟨2 * |c| * M + |q| * Bz, fun s hs => ?_⟩
      rw [Real.norm_eq_abs]
      calc |Δa i s - q * (z₁ i s - z₂ i s)|
          ≤ |Δa i s| + |q| * |z₁ i s - z₂ i s| := by
            rw [← abs_mul]; exact abs_sub _ _
        _ ≤ 2 * |c| * M + |q| * Bz := by
            apply add_le_add (hΔa_bd i s)
            exact mul_le_mul_of_nonneg_left (hBz s hs) (abs_nonneg q)
    obtain ⟨B, hB⟩ := hbdd_rhs
    have hint_rhs : IntervalIntegrable rhs volume 0 t := by
      rw [intervalIntegrable_iff_integrableOn_Ioc_of_le ht.1]
      exact IntegrableOn.of_bound (measure_Ioc_lt_top)
        hmeas_rhs.aestronglyMeasurable B (ae_restrict_of_forall_mem measurableSet_Ioc fun s hs =>
          hB s ⟨hs.1.le, hs.2⟩)
    have hint_abs_Δa : IntervalIntegrable (fun s => |Δa i s|) volume 0 t := by
      rw [intervalIntegrable_iff_integrableOn_Ioc_of_le ht.1]
      exact IntegrableOn.of_bound measure_Ioc_lt_top (continuous_abs.measurable.comp (hmeas_Δa_t i)).aestronglyMeasurable
        (2 * |c| * M) (Filter.Eventually.of_forall fun s => by
          rw [Real.norm_eq_abs, abs_abs]; exact hΔa_bd i s)
    have hint_qδ : IntervalIntegrable (fun s => |q| * δ i s) volume 0 t :=
      ((hcont_δ i).const_mul |q|).intervalIntegrable 0 t
    have hsub : v₁ i t - v₂ i t = ∫ s in (0 : ℝ)..t, rhs s := by
      have hd : ∀ s ∈ uIcc (0 : ℝ) t, HasDerivAt (fun u => v₁ i u - v₂ i u) (rhs s) s := by
        intro s _
        convert (hv₁ i s).sub (hv₂ i s) using 1
        dsimp [rhs, Δa]; ring
      rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd hint_rhs, hinit_v i, sub_self, sub_zero]
    rw [show ε i t = |v₁ i t - v₂ i t| from rfl, hsub]
    calc |∫ s in (0 : ℝ)..t, rhs s|
        ≤ ∫ s in (0 : ℝ)..t, |rhs s| := intervalIntegral.abs_integral_le_integral_abs ht.1
      _ ≤ ∫ s in (0 : ℝ)..t, (|Δa i s| + |q| * δ i s) := by
          apply intervalIntegral.integral_mono_on ht.1 hint_rhs.abs (hint_abs_Δa.add hint_qδ)
          intro s _
          dsimp [rhs, δ]
          rw [← abs_mul]
          exact abs_sub _ _
  -- Step 1: Uniform bound on d i t over all stars i and t ∈ [0, T].
  set A₀ : ℝ := 2 * |c| * M
  set C₀ : ℝ := 1 + |q|
  set B₀ : ℝ := A₀ * T * (1 + C₀ * T * Real.exp (C₀ * T))
  have hB₀_nn : 0 ≤ B₀ := by positivity
  have hd_unif : ∀ i, ∀ t ∈ Icc 0 T, d i t ≤ B₀ := by
    intro i t ht
    refine gronwall_linear (by positivity) (by positivity) hT
      (hcont_d i).continuousOn ?_ ht
    intro s hs
    have h1 := hδ_int i s hs
    have h2 := hε_int i s hs
    have hint_ε : IntervalIntegrable (ε i) volume 0 s := (hcont_ε i).intervalIntegrable 0 s
    have hint_Δa : IntervalIntegrable (fun u => |Δa i u|) volume 0 s := by
      rw [intervalIntegrable_iff_integrableOn_Ioc_of_le hs.1]
      exact IntegrableOn.of_bound measure_Ioc_lt_top (continuous_abs.measurable.comp (hmeas_Δa_t i)).aestronglyMeasurable
        A₀ (Filter.Eventually.of_forall fun u => by rw [Real.norm_eq_abs, abs_abs]; exact hΔa_bd i u)
    have hint_qδ : IntervalIntegrable (fun u => |q| * δ i u) volume 0 s :=
      ((hcont_δ i).const_mul |q|).intervalIntegrable 0 s
    have hcomb : (∫ u in (0 : ℝ)..s, ε i u) + ∫ u in (0 : ℝ)..s, (|Δa i u| + |q| * δ i u)
        = ∫ u in (0 : ℝ)..s, (ε i u + |Δa i u| + |q| * δ i u) := by
      rw [← intervalIntegral.integral_add hint_ε (hint_Δa.add hint_qδ)]
      congr 1; ext u; ring
    have hstep : ∫ u in (0 : ℝ)..s, (ε i u + |Δa i u| + |q| * δ i u)
        ≤ ∫ u in (0 : ℝ)..s, (A₀ + C₀ * d i u) := by
      apply intervalIntegral.integral_mono_on hs.1
        ((hint_ε.add (hint_Δa.add hint_qδ)).congr fun u _ => by ring)
        ((intervalIntegrable_const (c := A₀)).add ((hcont_d i).const_mul C₀ |>.intervalIntegrable 0 s))
      intro u _
      have hΔu := hΔa_bd i u
      have hδu : 0 ≤ δ i u := abs_nonneg _
      have hεu : 0 ≤ ε i u := abs_nonneg _
      dsimp [d, C₀, A₀]
      nlinarith [abs_nonneg q]
    have hrhs_eval : ∫ u in (0 : ℝ)..s, (A₀ + C₀ * d i u) = A₀ * s + C₀ * ∫ u in (0 : ℝ)..s, d i u := by
      rw [intervalIntegral.integral_add intervalIntegrable_const ((hcont_d i).const_mul C₀ |>.intervalIntegrable 0 s),
          intervalIntegral.integral_const, intervalIntegral.integral_const_mul]
      simp [smul_eq_mul]; ring
    calc d i s = δ i s + ε i s := rfl
      _ ≤ (∫ u in (0 : ℝ)..s, ε i u) + ∫ u in (0 : ℝ)..s, (|Δa i u| + |q| * δ i u) := add_le_add h1 h2
      _ = ∫ u in (0 : ℝ)..s, (ε i u + |Δa i u| + |q| * δ i u) := hcomb
      _ ≤ ∫ u in (0 : ℝ)..s, (A₀ + C₀ * d i u) := hstep
      _ = A₀ * s + C₀ * ∫ u in (0 : ℝ)..s, d i u := hrhs_eval
  -- Step 2: Integrated gap D t = ∫ i, d i t ∂μ satisfies D t ≤ C * ∫ s in 0..t, D s.
  set D : ℝ → ℝ := fun t => ∫ i, d i t ∂μ
  set C : ℝ := 1 + |q| + 16 * |c| * ρ_max
  have hmeas_d : ∀ t ≥ 0, Measurable fun i => d i t := fun t ht =>
    (continuous_abs.measurable.comp ((hmeas_z₁ t ht).sub (hmeas_z₂ t ht))).add (continuous_abs.measurable.comp ((hmeas_v₁ t ht).sub (hmeas_v₂ t ht)))
  have hint_d : ∀ t ∈ Icc 0 T, Integrable (fun i => d i t) μ := fun t ht =>
    Integrable.of_bound (hmeas_d t ht.1).aestronglyMeasurable B₀
      (Filter.Eventually.of_forall fun i => by
        rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
        exact hd_unif i t ht)
  have hD_cont : ContinuousOn D (Icc 0 T) := by
    refine MeasureTheory.continuousOn_of_dominated
      (bound := fun _ => B₀)
      (fun t ht => (hmeas_d t ht.1).aestronglyMeasurable)
      (fun t ht => Filter.Eventually.of_forall fun i => by
        rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
        exact hd_unif i t ht)
      (integrable_const B₀)
      (Filter.Eventually.of_forall fun i => (hcont_d i).continuousOn)
  have hD_nn : ∀ t ∈ Icc 0 T, 0 ≤ D t := fun t _ => integral_nonneg fun _ => by positivity
  -- Joint measurability of Δa on Ω × [0, T] (via joint measurability of z₁, z₂ on Ω × [0, ∞)).
  have hz₁_joint : Measurable fun p : Ω × ℝ => z₁ p.1 (max 0 p.2) :=
    measurable_caratheodory (fun t => hmeas_z₁ (max 0 t) (le_max_left _ _))
      (fun i => (hcont_z₁ i).comp (continuous_const.max continuous_id))
  have hz₂_joint : Measurable fun p : Ω × ℝ => z₂ p.1 (max 0 p.2) :=
    measurable_caratheodory (fun t => hmeas_z₂ (max 0 t) (le_max_left _ _))
      (fun i => (hcont_z₂ i).comp (continuous_const.max continuous_id))
  have hΔa_joint : Measurable fun p : Ω × ℝ => |Δa p.1 (max 0 p.2)| := by
    have hdf : ∀ (z : Ω → ℝ → ℝ), Measurable (fun p : Ω × ℝ => z p.1 (max 0 p.2)) →
        Measurable fun p : Ω × ℝ => discForce c μ (fun j => z j (max 0 p.2)) (z p.1 (max 0 p.2)) := by
      intro z hz
      have h1 : Measurable fun p : (Ω × ℝ) × Ω =>
          ENNReal.ofReal (if z p.1.1 (max 0 p.1.2) < z p.2 (max 0 p.1.2) then (1 : ℝ) else 0) :=
        ENNReal.measurable_ofReal.comp <|
          Measurable.ite (measurableSet_lt (hz.comp measurable_fst)
            (hz.comp (measurable_snd.prodMk (measurable_snd.comp measurable_fst))))
            measurable_const measurable_const
      have h2 : Measurable fun p : (Ω × ℝ) × Ω =>
          ENNReal.ofReal (if z p.2 (max 0 p.1.2) < z p.1.1 (max 0 p.1.2) then (1 : ℝ) else 0) :=
        ENNReal.measurable_ofReal.comp <|
          Measurable.ite (measurableSet_lt
            (hz.comp (measurable_snd.prodMk (measurable_snd.comp measurable_fst)))
            (hz.comp measurable_fst))
            measurable_const measurable_const
      have heq : (fun p : Ω × ℝ => discForce c μ (fun j => z j (max 0 p.2)) (z p.1 (max 0 p.2)))
          = fun p => c * ((∫⁻ j, ENNReal.ofReal (if z p.1 (max 0 p.2) < z j (max 0 p.2) then (1 : ℝ) else 0) ∂μ).toReal
            - (∫⁻ j, ENNReal.ofReal (if z j (max 0 p.2) < z p.1 (max 0 p.2) then (1 : ℝ) else 0) ∂μ).toReal) := by
        ext p
        rw [discForce]
        congr 2
        · have hmz : Measurable fun j => z j (max 0 p.2) :=
            hz.comp (measurable_id.prodMk measurable_const)
          have hind : (fun j => ENNReal.ofReal (if z p.1 (max 0 p.2) < z j (max 0 p.2) then (1 : ℝ) else 0))
              = ({j | z p.1 (max 0 p.2) < z j (max 0 p.2)}).indicator 1 := by
            ext j; by_cases h : z p.1 (max 0 p.2) < z j (max 0 p.2) <;> simp [Set.indicator, h]
          rw [hind, lintegral_indicator_one (measurableSet_lt measurable_const hmz)]
        · have hmz : Measurable fun j => z j (max 0 p.2) :=
            hz.comp (measurable_id.prodMk measurable_const)
          have hind : (fun j => ENNReal.ofReal (if z j (max 0 p.2) < z p.1 (max 0 p.2) then (1 : ℝ) else 0))
              = ({j | z j (max 0 p.2) < z p.1 (max 0 p.2)}).indicator 1 := by
            ext j; by_cases h : z j (max 0 p.2) < z p.1 (max 0 p.2) <;> simp [Set.indicator, h]
          rw [hind, lintegral_indicator_one (measurableSet_lt hmz measurable_const)]
      rw [heq]
      exact ((ENNReal.measurable_toReal.comp h1.lintegral_prod_right').sub
        (ENNReal.measurable_toReal.comp h2.lintegral_prod_right')).const_mul c
    exact continuous_abs.measurable.comp ((hdf z₁ hz₁_joint).sub (hdf z₂ hz₂_joint))
  have hd_joint : Measurable fun p : Ω × ℝ => d p.1 (max 0 p.2) :=
    measurable_caratheodory (fun t => hmeas_d (max 0 t) (le_max_left _ _))
      (fun i => (hcont_d i).comp (continuous_const.max continuous_id))
  -- Apply Grönwall to D on [0, T].
  have hD_bound : ∀ t ∈ Icc 0 T, D t ≤ C * ∫ s in (0 : ℝ)..t, D s := by
    intro t ht
    let F_int : Ω × ℝ → ℝ := fun p => |Δa p.1 (max 0 p.2)| + (1 + |q|) * d p.1 (max 0 p.2)
    have hF_meas : Measurable F_int := hΔa_joint.add (hd_joint.const_mul (1 + |q|))
    have hF_int_prod : Integrable F_int (μ.prod (volume.restrict (Ioc 0 t))) := by
      refine Integrable.of_bound hF_meas.aestronglyMeasurable (A₀ + (1 + |q|) * B₀) ?_
      filter_upwards [Measure.quasiMeasurePreserving_snd.ae (ae_restrict_mem measurableSet_Ioc)] with p hp
      rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
      have hmax : max 0 p.2 = p.2 := max_eq_right hp.1.le
      dsimp [F_int]
      rw [hmax]
      exact add_le_add (hΔa_bd p.1 p.2)
        (mul_le_mul_of_nonneg_left (hd_unif p.1 p.2 ⟨hp.1.le, hp.2.trans ht.2⟩) (by positivity))
    have hpt : ∀ i, d i t ≤ ∫ s in Ioc 0 t, F_int (i, s) := by
      intro i
      have h1 := hδ_int i t ht
      have h2 := hε_int i t ht
      rw [intervalIntegral.integral_of_le ht.1] at h1 h2
      have hε_i : IntegrableOn (ε i) (Ioc 0 t) :=
        ((hcont_ε i).intervalIntegrable 0 t |> (intervalIntegrable_iff_integrableOn_Ioc_of_le ht.1).mp)
      have hΔ_i : IntegrableOn (fun s => |Δa i s| + |q| * δ i s) (Ioc 0 t) := by
        refine IntegrableOn.of_bound measure_Ioc_lt_top
          ((continuous_abs.measurable.comp (hmeas_Δa_t i)).add ((hcont_δ i).measurable.const_mul |q|)).aestronglyMeasurable
          (A₀ + |q| * B₀) (ae_restrict_of_forall_mem measurableSet_Ioc fun s hs => ?_)
        rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
        have hδle : δ i s ≤ B₀ := (le_add_of_nonneg_right (abs_nonneg _)).trans
          (hd_unif i s ⟨hs.1.le, hs.2.trans ht.2⟩)
        exact add_le_add (hΔa_bd i s) (mul_le_mul_of_nonneg_left hδle (abs_nonneg q))
      have hF_i : IntegrableOn (fun s => F_int (i, s)) (Ioc 0 t) := by
        refine IntegrableOn.of_bound measure_Ioc_lt_top
          (hF_meas.comp (measurable_const.prodMk measurable_id)).aestronglyMeasurable
          (A₀ + (1 + |q|) * B₀) (ae_restrict_of_forall_mem measurableSet_Ioc fun s hs => ?_)
        rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
        dsimp [F_int]; rw [max_eq_right hs.1.le]
        exact add_le_add (hΔa_bd i s)
          (mul_le_mul_of_nonneg_left (hd_unif i s ⟨hs.1.le, hs.2.trans ht.2⟩) (by positivity))
      calc d i t = δ i t + ε i t := rfl
        _ ≤ (∫ s in Ioc 0 t, ε i s) + ∫ s in Ioc 0 t, (|Δa i s| + |q| * δ i s) := add_le_add h1 h2
        _ = ∫ s in Ioc 0 t, (ε i s + (|Δa i s| + |q| * δ i s)) := by
            rw [← integral_add hε_i hΔ_i]
        _ ≤ ∫ s in Ioc 0 t, F_int (i, s) := by
            apply setIntegral_mono_on (hε_i.add hΔ_i) hF_i measurableSet_Ioc
            intro s hs
            dsimp [F_int, d]
            rw [max_eq_right hs.1.le]
            have hδs : 0 ≤ δ i s := abs_nonneg _
            have hεs : 0 ≤ ε i s := abs_nonneg _
            nlinarith [abs_nonneg q]
    have hslice : ∀ s ∈ Ioc 0 t, ∫ i, F_int (i, s) ∂μ ≤ C * D s := by
      intro s hs
      have hmax : max 0 s = s := max_eq_right hs.1.le
      have hΔ_s_int : Integrable (fun i => |Δa i s|) μ := by
        have hm_s : Measurable fun i => |Δa i s| := by
          have heq_fn : (fun i => |Δa i s|) =
              (fun p : Ω × ℝ => |Δa p.1 (max 0 p.2)|) ∘ (fun i => (i, s)) := by
            ext i; dsimp [Function.comp]; rw [hmax]
          rw [heq_fn]
          exact hΔa_joint.comp (measurable_id.prodMk measurable_const)
        refine Integrable.of_bound hm_s.aestronglyMeasurable
          A₀ (Filter.Eventually.of_forall fun i => by
            rw [Real.norm_eq_abs, abs_abs]; exact hΔa_bd i s)
      have hδ_s_int : Integrable (fun i => δ i s) μ :=
        Integrable.of_bound (continuous_abs.measurable.comp ((hmeas_z₁ s hs.1.le).sub (hmeas_z₂ s hs.1.le))).aestronglyMeasurable
          B₀ (Filter.Eventually.of_forall fun i => by
            rw [Real.norm_eq_abs, abs_abs]
            exact (le_add_of_nonneg_right (abs_nonneg _)).trans
              (hd_unif i s ⟨hs.1.le, hs.2.trans ht.2⟩))
      have hd_s_int : Integrable (fun i => d i s) μ := hint_d s ⟨hs.1.le, hs.2.trans ht.2⟩
      have hL1 : ∫ i, |Δa i s| ∂μ ≤ 16 * |c| * ρ_max * ∫ i, δ i s ∂μ :=
        discForce_L1_le c hρ (hmeas_z₁ s hs.1.le) (hmeas_z₂ s hs.1.le) (hbounded s hs.1.le) hδ_s_int
      have hδ_le_D : ∫ i, δ i s ∂μ ≤ D s :=
        integral_mono hδ_s_int hd_s_int fun i => le_add_of_nonneg_right (abs_nonneg _)
      have heq : (fun i => F_int (i, s)) = fun i => |Δa i s| + (1 + |q|) * d i s := by
        ext i; dsimp [F_int]; rw [hmax]
      rw [heq, integral_add hΔ_s_int (hd_s_int.const_mul _), integral_const_mul]
      have hcoef : 0 ≤ 16 * |c| * ρ_max := by positivity
      calc ∫ i, |Δa i s| ∂μ + (1 + |q|) * D s
          ≤ 16 * |c| * ρ_max * ∫ i, δ i s ∂μ + (1 + |q|) * D s := by linarith
        _ ≤ 16 * |c| * ρ_max * D s + (1 + |q|) * D s := by nlinarith
        _ = C * D s := by dsimp [C]; ring
    calc D t = ∫ i, d i t ∂μ := rfl
      _ ≤ ∫ i, (∫ s in Ioc 0 t, F_int (i, s)) ∂μ :=
          integral_mono (hint_d t ht) hF_int_prod.integral_prod_left hpt
      _ = ∫ s in Ioc 0 t, (∫ i, F_int (i, s) ∂μ) := integral_integral_swap hF_int_prod
      _ ≤ ∫ s in Ioc 0 t, C * D s := by
          apply setIntegral_mono_on hF_int_prod.integral_prod_right
            ((hD_cont.mono (Icc_subset_Icc_right ht.2)).const_mul C
              |>.intervalIntegrable_of_Icc ht.1
              |> (intervalIntegrable_iff_integrableOn_Ioc_of_le ht.1).mp)
            measurableSet_Ioc hslice
      _ = C * ∫ s in (0 : ℝ)..t, D s := by
          rw [integral_const_mul, intervalIntegral.integral_of_le ht.1]
  have hD_zero : ∀ t ∈ Icc 0 T, D t = 0 :=
    fun t ht => gronwall_zero (by positivity) hT hD_cont hD_nn hD_bound ht
  -- Conclusion 1: a.e. equality of trajectories.
  have hae : ∀ t ∈ Icc 0 T, ∀ᵐ i ∂μ, z₁ i t = z₂ i t ∧ v₁ i t = v₂ i t := by
    intro t ht
    have hzero := (integral_eq_zero_iff_of_nonneg (fun i => by positivity) (hint_d t ht)).mp
      (hD_zero t ht)
    filter_upwards [hzero] with i hi
    have hi' : δ i t + ε i t = 0 := hi
    have hδ0 : δ i t = 0 := by
      linarith [hi', abs_nonneg (v₁ i t - v₂ i t), abs_nonneg (z₁ i t - z₂ i t)]
    have hε0 : ε i t = 0 := by
      linarith [hi', abs_nonneg (v₁ i t - v₂ i t), abs_nonneg (z₁ i t - z₂ i t)]
    exact ⟨sub_eq_zero.mp (abs_eq_zero.mp hδ0), sub_eq_zero.mp (abs_eq_zero.mp hε0)⟩
  -- Conclusion 2: the disc gravity agrees at every height z and time t ∈ [0, T].
  have hforce : ∀ t ∈ Icc 0 T, ∀ z,
      discForce c μ (fun j => z₁ j t) z = discForce c μ (fun j => z₂ j t) z := by
    intro t ht z
    have hz_ae : ∀ᵐ j ∂μ, z₁ j t = z₂ j t := (hae t ht).mono fun _ h => h.1
    have hset1 : {j | z < z₁ j t} =ᵐ[μ] {j | z < z₂ j t} := by
      filter_upwards [hz_ae] with j hj
      rw [hj]
    have hset2 : {j | z₁ j t < z} =ᵐ[μ] {j | z₂ j t < z} := by
      filter_upwards [hz_ae] with j hj
      rw [hj]
    rw [discForce, discForce, measure_congr hset1, measure_congr hset2]
  -- Conclusion 3: every star then follows the same orbit (since discForce₁ is Lipschitz).
  have hlip : ∀ t ∈ Icc 0 T, ∀ x y,
      |discForce c μ (fun j => z₁ j t) x - discForce c μ (fun j => z₁ j t) y|
        ≤ 4 * |c| * ρ_max * |x - y| := by
    intro t ht x y
    rw [discForce_eq_integral_sgn c (hmeas_z₁ t ht.1) x,
        discForce_eq_integral_sgn c (hmeas_z₁ t ht.1) y, ← mul_sub, abs_mul]
    have hix : Integrable (fun j => (if x < z₁ j t then (1 : ℝ) else 0)
        - (if z₁ j t < x then (1 : ℝ) else 0)) μ := by
      refine Integrable.sub ?_ ?_
      · have : (fun j => if x < z₁ j t then (1 : ℝ) else 0) = ({j | x < z₁ j t}).indicator 1 := by ext j; simp [Set.indicator]
        rw [this]; exact (integrable_const _).indicator (measurableSet_lt measurable_const (hmeas_z₁ t ht.1))
      · have : (fun j => if z₁ j t < x then (1 : ℝ) else 0) = ({j | z₁ j t < x}).indicator 1 := by ext j; simp [Set.indicator]
        rw [this]; exact (integrable_const _).indicator (measurableSet_lt (hmeas_z₁ t ht.1) measurable_const)
    have hiy : Integrable (fun j => (if y < z₁ j t then (1 : ℝ) else 0)
        - (if z₁ j t < y then (1 : ℝ) else 0)) μ := by
      refine Integrable.sub ?_ ?_
      · have : (fun j => if y < z₁ j t then (1 : ℝ) else 0) = ({j | y < z₁ j t}).indicator 1 := by ext j; simp [Set.indicator]
        rw [this]; exact (integrable_const _).indicator (measurableSet_lt measurable_const (hmeas_z₁ t ht.1))
      · have : (fun j => if z₁ j t < y then (1 : ℝ) else 0) = ({j | z₁ j t < y}).indicator 1 := by ext j; simp [Set.indicator]
        rw [this]; exact (integrable_const _).indicator (measurableSet_lt (hmeas_z₁ t ht.1) measurable_const)
    have hm : MeasurableSet {j | |z₁ j t - x| ≤ |x - y|} :=
      measurableSet_le (continuous_abs.measurable.comp ((hmeas_z₁ t ht.1).sub_const _)) measurable_const
    have hind_int : Integrable (fun j => if |z₁ j t - x| ≤ |x - y| then (2 : ℝ) else 0) μ := by
      have : (fun j => if |z₁ j t - x| ≤ |x - y| then (2 : ℝ) else 0)
          = ({j | |z₁ j t - x| ≤ |x - y|}).indicator (fun _ => 2) := by ext j; simp [Set.indicator]
      rw [this]; exact (integrable_const _).indicator hm
    rw [← integral_sub hix hiy]
    calc |c| * |∫ j, (((if x < z₁ j t then (1 : ℝ) else 0) - (if z₁ j t < x then (1 : ℝ) else 0))
            - ((if y < z₁ j t then (1 : ℝ) else 0) - (if z₁ j t < y then (1 : ℝ) else 0))) ∂μ|
        ≤ |c| * ∫ j, |((if x < z₁ j t then (1 : ℝ) else 0) - (if z₁ j t < x then (1 : ℝ) else 0))
            - ((if y < z₁ j t then (1 : ℝ) else 0) - (if z₁ j t < y then (1 : ℝ) else 0))| ∂μ :=
          mul_le_mul_of_nonneg_left abs_integral_le_integral_abs (abs_nonneg c)
      _ ≤ |c| * ∫ j, (if |z₁ j t - x| ≤ |x - y| then (2 : ℝ) else 0) ∂μ := by
          apply mul_le_mul_of_nonneg_left _ (abs_nonneg c)
          apply integral_mono (hix.sub hiy).abs hind_int
          intro j
          by_cases h1 : x < z₁ j t ∧ y < z₁ j t
          · simp [h1.1, h1.2, not_lt.mpr h1.1.le, not_lt.mpr h1.2.le]; positivity
          · by_cases h2 : z₁ j t < x ∧ z₁ j t < y
            · simp [h2.1, h2.2, not_lt.mpr h2.1.le, not_lt.mpr h2.2.le]; positivity
            · by_cases h3 : x = z₁ j t ∧ y = z₁ j t
              · simp [h3.1, h3.2]
              · have hc : |z₁ j t - x| ≤ |x - y| := by
                  rcases lt_trichotomy x (z₁ j t) with hlt | heq | hgt
                  · have hle : z₁ j t ≤ y := le_of_not_gt fun hy => h1 ⟨hlt, hy⟩
                    rw [abs_of_pos (sub_pos.mpr hlt), abs_of_neg (by linarith)]; linarith
                  · rw [heq, sub_self, abs_zero]; exact abs_nonneg _
                  · have hle : y ≤ z₁ j t := le_of_not_gt fun hy => h2 ⟨hgt, hy⟩
                    rw [abs_of_neg (sub_neg.mpr hgt), abs_of_pos (by linarith)]; linarith
                have h2bd : |((if x < z₁ j t then (1 : ℝ) else 0) - (if z₁ j t < x then (1 : ℝ) else 0))
                    - ((if y < z₁ j t then (1 : ℝ) else 0) - (if z₁ j t < y then (1 : ℝ) else 0))| ≤ 2 := by
                  split_ifs <;> norm_num
                simpa [hc] using h2bd
      _ = |c| * (2 * (μ {j | |z₁ j t - x| ≤ |x - y|}).toReal) := by
          congr 1
          have : (fun j => if |z₁ j t - x| ≤ |x - y| then (2 : ℝ) else 0)
              = fun j => 2 * ({j | |z₁ j t - x| ≤ |x - y|}).indicator (1 : Ω → ℝ) j := by
            ext j; by_cases h : |z₁ j t - x| ≤ |x - y| <;> simp [Set.indicator, h]
          rw [this, integral_const_mul, integral_indicator_one hm, Measure.real_def]
      _ ≤ |c| * (2 * (2 * ρ_max * |x - y|)) := by
          apply mul_le_mul_of_nonneg_left _ (abs_nonneg c)
          linarith [hbounded t ht.1 x |x - y| (abs_nonneg _)]
      _ = 4 * |c| * ρ_max * |x - y| := by ring
  have hall : ∀ i, ∀ t ∈ Icc 0 T, z₁ i t = z₂ i t ∧ v₁ i t = v₂ i t := by
    intro i t ht
    set C₁ : ℝ := 1 + |q| + 4 * |c| * ρ_max
    have hzero : d i t = 0 := by
      refine gronwall_zero (C := C₁) (by positivity) hT (hcont_d i).continuousOn
        (fun s _ => by positivity) ?_ ht
      intro s hs
      have h1 := hδ_int i s hs
      have h2 := hε_int i s hs
      have hΔ_le : ∀ u ∈ Icc 0 s, |Δa i u| ≤ 4 * |c| * ρ_max * δ i u := by
        intro u hu
        have huT : u ∈ Icc 0 T := ⟨hu.1, hu.2.trans hs.2⟩
        dsimp [Δa, δ]
        rw [← hforce u huT (z₂ i u)]
        exact hlip u huT (z₁ i u) (z₂ i u)
      have hint_ε : IntervalIntegrable (ε i) volume 0 s := (hcont_ε i).intervalIntegrable 0 s
      have hint_Δa : IntervalIntegrable (fun u => |Δa i u|) volume 0 s := by
        rw [intervalIntegrable_iff_integrableOn_Ioc_of_le hs.1]
        exact IntegrableOn.of_bound measure_Ioc_lt_top (continuous_abs.measurable.comp (hmeas_Δa_t i)).aestronglyMeasurable
          A₀ (Filter.Eventually.of_forall fun u => by rw [Real.norm_eq_abs, abs_abs]; exact hΔa_bd i u)
      have hint_qδ : IntervalIntegrable (fun u => |q| * δ i u) volume 0 s :=
        ((hcont_δ i).const_mul |q|).intervalIntegrable 0 s
      have hstep : (∫ u in (0 : ℝ)..s, ε i u) + ∫ u in (0 : ℝ)..s, (|Δa i u| + |q| * δ i u)
          ≤ ∫ u in (0 : ℝ)..s, C₁ * d i u := by
        rw [← intervalIntegral.integral_add hint_ε (hint_Δa.add hint_qδ)]
        apply intervalIntegral.integral_mono_on hs.1
          (hint_ε.add (hint_Δa.add hint_qδ))
          ((hcont_d i).const_mul C₁ |>.intervalIntegrable 0 s)
        intro u hu
        have hΔu := hΔ_le u hu
        have hδu : 0 ≤ δ i u := abs_nonneg _
        have hεu : 0 ≤ ε i u := abs_nonneg _
        have hcρ : 0 ≤ 4 * |c| * ρ_max := by positivity
        dsimp [d, C₁]
        nlinarith [abs_nonneg q, hcρ]
      rw [intervalIntegral.integral_const_mul] at hstep
      calc d i s = δ i s + ε i s := rfl
        _ ≤ (∫ u in (0 : ℝ)..s, ε i u) + ∫ u in (0 : ℝ)..s, (|Δa i u| + |q| * δ i u) := add_le_add h1 h2
        _ ≤ C₁ * ∫ u in (0 : ℝ)..s, d i u := hstep
    have hzero' : δ i t + ε i t = 0 := hzero
    have hδ0 : δ i t = 0 := by
      linarith [hzero', abs_nonneg (v₁ i t - v₂ i t), abs_nonneg (z₁ i t - z₂ i t)]
    have hε0 : ε i t = 0 := by
      linarith [hzero', abs_nonneg (v₁ i t - v₂ i t), abs_nonneg (z₁ i t - z₂ i t)]
    exact ⟨sub_eq_zero.mp (abs_eq_zero.mp hδ0), sub_eq_zero.mp (abs_eq_zero.mp hε0)⟩
  exact ⟨hae, hforce, hall⟩

/-- **Uniqueness for all times (Theorem 2, `t ∈ ℝ`).** Extends `lagrangian_unique` to
negative times by time reversal `t ↦ -t, v ↦ -v`. -/
theorem lagrangian_unique_all {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω} [IsFiniteMeasure μ]
    (c q : ℝ) {ρ_max : ℝ} (hρ : 0 ≤ ρ_max)
    {z₁ v₁ z₂ v₂ : Ω → ℝ → ℝ}
    (hmeas_z₁ : ∀ t, Measurable fun i => z₁ i t)
    (hmeas_v₁ : ∀ t, Measurable fun i => v₁ i t)
    (hmeas_z₂ : ∀ t, Measurable fun i => z₂ i t)
    (hmeas_v₂ : ∀ t, Measurable fun i => v₂ i t)
    (hinit_z : ∀ i, z₁ i 0 = z₂ i 0)
    (hinit_v : ∀ i, v₁ i 0 = v₂ i 0)
    (hz₁ : ∀ i t, HasDerivAt (z₁ i) (v₁ i t) t)
    (hv₁ : ∀ i t, HasDerivAt (v₁ i) (discForce c μ (fun j => z₁ j t) (z₁ i t) - q * z₁ i t) t)
    (hz₂ : ∀ i t, HasDerivAt (z₂ i) (v₂ i t) t)
    (hv₂ : ∀ i t, HasDerivAt (v₂ i) (discForce c μ (fun j => z₂ j t) (z₂ i t) - q * z₂ i t) t)
    (hbounded : ∀ t, ∀ y r, 0 ≤ r → (μ {j | |z₁ j t - y| ≤ r}).toReal ≤ 2 * ρ_max * r) :
    (∀ t, ∀ᵐ i ∂μ, z₁ i t = z₂ i t ∧ v₁ i t = v₂ i t) ∧
    (∀ t z, discForce c μ (fun j => z₁ j t) z = discForce c μ (fun j => z₂ j t) z) ∧
    (∀ i t, z₁ i t = z₂ i t ∧ v₁ i t = v₂ i t) := by
  have hnonneg : ∀ T ≥ 0,
      (∀ t ∈ Icc 0 T, ∀ᵐ i ∂μ, z₁ i t = z₂ i t ∧ v₁ i t = v₂ i t) ∧
      (∀ t ∈ Icc 0 T, ∀ z, discForce c μ (fun j => z₁ j t) z = discForce c μ (fun j => z₂ j t) z) ∧
      (∀ i, ∀ t ∈ Icc 0 T, z₁ i t = z₂ i t ∧ v₁ i t = v₂ i t) :=
    fun T hT => lagrangian_unique c q hρ (fun t _ => hmeas_z₁ t) (fun t _ => hmeas_v₁ t)
      (fun t _ => hmeas_z₂ t) (fun t _ => hmeas_v₂ t) hinit_z hinit_v hz₁ hv₁ hz₂ hv₂
      (fun t _ => hbounded t) hT
  have hrev : ∀ T ≥ 0,
      (∀ s ∈ Icc 0 T, ∀ᵐ i ∂μ, z₁ i (-s) = z₂ i (-s) ∧ -v₁ i (-s) = -v₂ i (-s)) ∧
      (∀ s ∈ Icc 0 T, ∀ z,
        discForce c μ (fun j => z₁ j (-s)) z = discForce c μ (fun j => z₂ j (-s)) z) ∧
      (∀ i, ∀ s ∈ Icc 0 T, z₁ i (-s) = z₂ i (-s) ∧ -v₁ i (-s) = -v₂ i (-s)) :=
    fun T hT => lagrangian_unique (z₁ := fun i s => z₁ i (-s)) (v₁ := fun i s => -v₁ i (-s))
      (z₂ := fun i s => z₂ i (-s)) (v₂ := fun i s => -v₂ i (-s)) c q hρ
      (fun s _ => hmeas_z₁ (-s)) (fun s _ => (hmeas_v₁ (-s)).neg)
      (fun s _ => hmeas_z₂ (-s)) (fun s _ => (hmeas_v₂ (-s)).neg)
      (fun i => by rw [neg_zero]; exact hinit_z i)
      (fun i => by rw [neg_zero]; exact congrArg Neg.neg (hinit_v i))
      (fun i s => ((hz₁ i (-s)).comp s (hasDerivAt_id s).neg).congr_deriv (by ring))
      (fun i s => ((hv₁ i (-s)).comp s (hasDerivAt_id s).neg).neg.congr_deriv (by ring))
      (fun i s => ((hz₂ i (-s)).comp s (hasDerivAt_id s).neg).congr_deriv (by ring))
      (fun i s => ((hv₂ i (-s)).comp s (hasDerivAt_id s).neg).neg.congr_deriv (by ring))
      (fun s _ => hbounded (-s)) hT
  refine ⟨fun t => ?_, fun t z => ?_, fun i t => ?_⟩
  · rcases le_total 0 t with ht | ht
    · exact (hnonneg t ht).1 t ⟨ht, le_rfl⟩
    · have h := (hrev (-t) (neg_nonneg.mpr ht)).1 (-t) ⟨neg_nonneg.mpr ht, le_rfl⟩
      rw [neg_neg] at h
      exact h.mono fun _ hi => ⟨hi.1, neg_inj.mp hi.2⟩
  · rcases le_total 0 t with ht | ht
    · exact (hnonneg t ht).2.1 t ⟨ht, le_rfl⟩ z
    · have h := (hrev (-t) (neg_nonneg.mpr ht)).2.1 (-t) ⟨neg_nonneg.mpr ht, le_rfl⟩ z
      rwa [neg_neg] at h
  · rcases le_total 0 t with ht | ht
    · exact (hnonneg t ht).2.2 i t ⟨ht, le_rfl⟩
    · have h := (hrev (-t) (neg_nonneg.mpr ht)).2.2 i (-t) ⟨neg_nonneg.mpr ht, le_rfl⟩
      rw [neg_neg] at h
      exact ⟨h.1, neg_inj.mp h.2⟩

end Dualgrav.RigidMotion
