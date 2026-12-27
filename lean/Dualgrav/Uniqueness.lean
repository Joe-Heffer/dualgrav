module

public import Dualgrav.RigidMotion
public import Mathlib.Analysis.Calculus.ContDiff.Basic
public import Mathlib.MeasureTheory.Measure.Haar.OfBasis
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.MeasureTheory.Measure.Haar.NormedSpace
import Mathlib.Tactic

/-!
# When one snapshot fixes the acceleration

The written proof is `docs/methods/uniqueness.md`. `E` is the space of positions and of
velocities, such as `ℝ` in the toy models. `Ω` is the region that the snapshot covers.
`f k x v` is the density of population `k`. An acceleration is a function `Ω → E`, so
two of them are equal when they agree at every position in the region.

A slope at a point where the function has none is zero in Lean. The joint test does not
assume that slopes exist, so it is the user of the theorem who must supply an `f` that
has them.
-/

@[expose] public section

open MeasureTheory Set

namespace Dualgrav.Uniqueness

variable {ι E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {Ω : Set E}

/-- `u · ∇ₓ G`, at position `x` and velocity `v`. -/
noncomputable def slopeX (G : E → E → ℝ) (x v u : E) : ℝ := fderiv ℝ (fun y => G y v) x u

/-- `u · ∇ᵥ G`, at position `x` and velocity `v`. -/
noncomputable def slopeV (G : E → E → ℝ) (x v u : E) : ℝ := fderiv ℝ (G x) v u

/-- One rate of change `∂f/∂t` for each population. -/
abbrev Rates (ι : Type*) (Ω : Set E) := ι → Ω → E → ℝ

/-- The rates `b · ∇ᵥ fₖ` that a change `b` in acceleration can hide behind. -/
noncomputable def hidden (f : ι → E → E → ℝ) : (Ω → E) →ₗ[ℝ] Rates ι Ω where
  toFun b k x v := slopeV (f k) x v (b x)
  map_add' b c := by ext; simp [slopeV]
  map_smul' r b := by ext; simp [slopeV]

/-- `a` fits the snapshot: with some allowed rates, every population obeys the
collisionless Boltzmann equation. -/
def Fits (f : ι → E → E → ℝ) (G : Submodule ℝ (Rates ι Ω)) (a : Ω → E) : Prop :=
  ∃ g ∈ G, ∀ k (x : Ω) v, g k x v + slopeX (f k) x v v + slopeV (f k) x v (a x) = 0

/-- The set `N` in the written proof: allowed changes in acceleration that allowed rates
can hide. `B` holds the allowed changes. -/
noncomputable def undetected (f : ι → E → E → ℝ) (B : Submodule ℝ (Ω → E))
    (G : Submodule ℝ (Rates ι Ω)) : Submodule ℝ (Ω → E) := B ⊓ G.comap (hidden f)

/-! ### The joint test -/

/-- **Every acceleration that fits.** If `a` fits, the others that fit and differ from it
by an allowed change are exactly those that differ by a member of `undetected`. -/
theorem fits_iff {f : ι → E → E → ℝ} (B : Submodule ℝ (Ω → E))
    {G : Submodule ℝ (Rates ι Ω)} {a : Ω → E} (ha : Fits f G a) (a' : Ω → E) :
    (a' - a ∈ B ∧ Fits f G a') ↔ a' - a ∈ undetected f B G := by
  obtain ⟨g, hg, eq⟩ := ha
  have split : ∀ k (x : Ω) v,
      hidden f (a' - a) k x v = slopeV (f k) x v (a' x) - slopeV (f k) x v (a x) := by
    intro k x v
    simp [hidden, slopeV]
  refine and_congr_right fun _ => ⟨?_, fun h => ?_⟩
  · rintro ⟨g', hg', eq'⟩
    have : hidden f (a' - a) = g - g' := by
      ext k x v
      rw [split, Pi.sub_apply, Pi.sub_apply, Pi.sub_apply]
      linear_combination eq' k x v - eq k x v
    change hidden f (a' - a) ∈ G
    rw [this]
    exact G.sub_mem hg hg'
  · refine ⟨g - hidden f (a' - a), G.sub_mem hg h, fun k x v => ?_⟩
    rw [Pi.sub_apply, Pi.sub_apply, Pi.sub_apply, split]
    linear_combination eq k x v

/-- **A pass means at most one.** The allowed accelerations are `a₀` plus a member of
`B`. This does not assume that any of them fits. -/
theorem at_most_one {f : ι → E → E → ℝ} {B : Submodule ℝ (Ω → E)}
    {G : Submodule ℝ (Rates ι Ω)} (test : undetected f B G = ⊥) (a₀ : Ω → E)
    {a a' : Ω → E} (ha : a - a₀ ∈ B) (ha' : a' - a₀ ∈ B) (fit : Fits f G a)
    (fit' : Fits f G a') : a' = a := by
  have hB : a' - a ∈ B := by simpa using B.sub_mem ha' ha
  have := (fits_iff B fit a').mp ⟨hB, fit'⟩
  rwa [test, Submodule.mem_bot, sub_eq_zero] at this

/-- **The joint test.** If at least one allowed acceleration fits, it is the only one
exactly when no change except zero is undetected. -/
theorem unique_iff {f : ι → E → E → ℝ} {B : Submodule ℝ (Ω → E)}
    {G : Submodule ℝ (Rates ι Ω)} (a₀ : Ω → E)
    (some_fit : ∃ a, a - a₀ ∈ B ∧ Fits f G a) :
    (∃! a, a - a₀ ∈ B ∧ Fits f G a) ↔ undetected f B G = ⊥ := by
  constructor
  · rintro ⟨a, ⟨ha, fit⟩, only⟩
    rw [Submodule.eq_bot_iff]
    intro b hb
    have h := (fits_iff B fit (a + b)).mpr (by simpa using hb)
    have := only (a + b) ⟨by simpa [add_sub_right_comm] using B.add_mem ha hb.1, h.2⟩
    simpa using this
  · intro test
    obtain ⟨a, ha, fit⟩ := some_fit
    exact ⟨a, ⟨ha, fit⟩, fun a' h => at_most_one test a₀ ha h.1 fit h.2⟩

/-- If one population passes with the rates that `G` allows it alone, all of them
together pass. -/
theorem joint_passes_of_single {f : ι → E → E → ℝ} {B : Submodule ℝ (Ω → E)}
    {G : Submodule ℝ (Rates ι Ω)} (j : ι)
    (single : undetected (fun _ : Unit => f j) B
      (G.map (LinearMap.funLeft ℝ (Ω → E → ℝ) fun _ : Unit => j)) = ⊥) :
    undetected f B G = ⊥ := by
  rw [Submodule.eq_bot_iff] at single ⊢
  exact fun b hb => single b ⟨hb.1, hidden f b, hb.2, rfl⟩

/-- If the allowed rates include those of one unknown acceleration `c` that all
populations share, the test fails. -/
theorem fails_of_shared_acceleration {f : ι → E → E → ℝ} {B : Submodule ℝ (Ω → E)}
    {G : Submodule ℝ (Rates ι Ω)} {c : Ω → E} (hc : c ∈ B) (nonzero : c ≠ 0)
    (shared : hidden f c ∈ G) : undetected f B G ≠ ⊥ :=
  fun test => nonzero ((Submodule.eq_bot_iff _).mp test c ⟨hc, shared⟩)

/-! ### Steady state -/

section Steady

variable [MeasurableSpace E] [BorelSpace E]

/-- A density with a finite integral cannot be constant along a direction, unless it is
zero everywhere. -/
theorem eq_zero_of_slope_eq_zero (μ : Measure E) [μ.IsAddHaarMeasure] {φ : E → ℝ}
    (hφ : Differentiable ℝ φ) (finite : Integrable φ μ) {b : E} (hb : b ≠ 0)
    (flat : ∀ v, fderiv ℝ φ v b = 0) (v : E) : φ v = 0 := by
  have const : ∀ w (s : ℝ), φ (w + s • b) = φ w := by
    intro w s
    have hd : ∀ r : ℝ, HasDerivAt (fun r : ℝ => φ (w + r • b)) 0 r := by
      intro r
      have line : HasDerivAt (fun r : ℝ => w + r • b) b r := by
        simpa using ((hasDerivAt_id r).smul_const b).const_add w
      have := (hφ (w + r • b)).hasFDerivAt.comp_hasDerivAt r line
      rwa [flat] at this
    have := is_const_of_deriv_eq_zero (fun r => (hd r).differentiableAt)
      (fun r => (hd r).deriv) s 0
    simpa using this
  by_contra hne
  have pos : 0 < |φ v| / 2 := by positivity
  obtain ⟨r, hr, near⟩ := Metric.continuousAt_iff.mp
    (continuous_abs.comp hφ.continuous).continuousAt (|φ v| / 2) pos
  have hbn : 0 < ‖b‖ := norm_pos_iff.mpr hb
  let step : ℝ := 2 * r / ‖b‖
  let ball : ℕ → Set E := fun n => Metric.ball (v + ((n : ℝ) * step) • b) r
  have big : (⋃ n, ball n) ⊆ {w | |φ v| / 2 ≤ ‖φ w‖} := by
    refine iUnion_subset fun n w hw => ?_
    have h1 : dist (w + (-((n : ℝ) * step)) • b) v < r := by
      rw [dist_eq_norm]
      rw [Metric.mem_ball, dist_eq_norm] at hw
      convert hw using 2
      rw [neg_smul]
      abel
    have h2 := near h1
    simp only [Function.comp_apply, const, Real.dist_eq] at h2
    have h3 := (abs_lt.mp h2).1
    rw [mem_ofPred_eq, Real.norm_eq_abs]
    linarith
  have apart : Pairwise (Function.onFun Disjoint ball) := by
    intro m n hmn
    refine Metric.ball_disjoint_ball ?_
    have hmn' : (1 : ℝ) ≤ |(m : ℝ) - n| := by
      have : (1 : ℤ) ≤ |(m : ℤ) - n| := Int.one_le_abs (sub_ne_zero.mpr (by exact_mod_cast hmn))
      exact_mod_cast this
    have : dist (v + ((m : ℝ) * step) • b) (v + ((n : ℝ) * step) • b)
        = |(m : ℝ) - n| * (2 * r) := by
      rw [dist_add_left, dist_eq_norm, ← sub_smul, ← sub_mul, norm_smul, Real.norm_eq_abs,
        abs_mul, abs_of_pos (show 0 < step by positivity), mul_assoc]
      congr 1
      exact div_mul_cancel₀ _ hbn.ne'
    rw [this]
    nlinarith
  have infinite : μ (⋃ n, ball n) = ⊤ := by
    rw [measure_iUnion apart fun n => measurableSet_ball]
    simp only [ball, Measure.addHaar_ball_center]
    exact ENNReal.tsum_const_eq_top_of_ne_zero (Metric.measure_ball_pos μ 0 hr).ne'
  have := (measure_mono big).trans_lt (finite.measure_norm_ge_lt_top pos)
  exact absurd infinite this.ne

/-- **Steady state.** With zero rates only, the test passes if the positions where some
population has stars are dense in the region, and allowed changes are continuous. -/
theorem steady_passes (μ : Measure E) [μ.IsAddHaarMeasure] {f : ι → E → E → ℝ}
    {B : Submodule ℝ (Ω → E)} (continuous : ∀ b ∈ B, Continuous b)
    (smooth : ∀ k (x : Ω), Differentiable ℝ (f k x))
    (finite : ∀ k (x : Ω), Integrable (f k x) μ)
    (stars : Dense {x : Ω | ∃ k v, f k x v ≠ 0}) :
    undetected f B ⊥ = ⊥ := by
  rw [Submodule.eq_bot_iff]
  rintro b ⟨hb, h0⟩
  have h0 : hidden f b = 0 := by simpa using h0
  refine Continuous.ext_on stars (continuous b hb) continuous_const ?_
  rintro x ⟨k, v, hv⟩
  by_contra hne
  exact hv (eq_zero_of_slope_eq_zero μ (smooth k x) (finite k x) hne
    (fun w => congrFun (congrFun (congrFun h0 k) x) w) v)

end Steady

/-! ### Populations that share contours -/

/-- The rates `Fₖ'(Q) h`, for `h = ∂Q/∂t` in the class `H`. -/
noncomputable def sharedMap (F : ι → ℝ → ℝ) (Q : E → E → ℝ) :
    (Ω → E → ℝ) →ₗ[ℝ] Rates ι Ω where
  toFun h k x v := deriv (F k) (Q x v) * h x v
  map_add' h h' := by ext; simp [mul_add]
  map_smul' r h := by ext; simp [mul_left_comm]

/-- The class of those rates. -/
noncomputable def sharedRates (F : ι → ℝ → ℝ) (Q : E → E → ℝ)
    (H : Submodule ℝ (Ω → E → ℝ)) : Submodule ℝ (Rates ι Ω) := H.map (sharedMap F Q)

/-- Every continuous function of position and velocity. -/
def continuousRates (Ω : Set E) : Submodule ℝ (Ω → E → ℝ) where
  carrier := {h | Continuous fun p : Ω × E => h p.1 p.2}
  zero_mem' := continuous_const
  add_mem' h h' := h.add h'
  smul_mem' r _ h := h.const_smul r

/-- The populations are functions `Fₖ` of the same `Q`, and all have a first
derivative. -/
structure SharedContours (f : ι → E → E → ℝ) (F : ι → ℝ → ℝ) (Q : E → E → ℝ)
    (Ω : Set E) : Prop where
  eq : ∀ k x v, f k x v = F k (Q x v)
  F_diff : ∀ k, Differentiable ℝ (F k)
  Q_diff : ∀ x ∈ Ω, ∀ v, DifferentiableAt ℝ (fun p : E × E => Q p.1 p.2) (x, v)

section Shared

variable {f : ι → E → E → ℝ} {F : ι → ℝ → ℝ} {Q : E → E → ℝ}

theorem hasFDerivAt_partial
    (hQ : ∀ x ∈ Ω, ∀ v, DifferentiableAt ℝ (fun p : E × E => Q p.1 p.2) (x, v))
    (x : Ω) (v : E) :
    HasFDerivAt (fun y => Q y v)
      ((fderiv ℝ (fun p : E × E => Q p.1 p.2) (x, v)).comp (.inl ℝ E E)) (x : E) ∧
    HasFDerivAt (Q x)
      ((fderiv ℝ (fun p : E × E => Q p.1 p.2) (x, v)).comp (.inr ℝ E E)) v :=
  ⟨(hQ x x.2 v).hasFDerivAt.comp (f := fun y => (y, v)) (x : E)
      (hasFDerivAt_prodMk_left (x : E) v),
    (hQ x x.2 v).hasFDerivAt.comp (f := fun w => ((x : E), w)) v (hasFDerivAt_prodMk_right (x : E) v)⟩

theorem SharedContours.slopes (s : SharedContours f F Q Ω) (k : ι) (x : Ω) (v u : E) :
    slopeX (f k) x v u = deriv (F k) (Q x v) * slopeX Q x v u ∧
    slopeV (f k) x v u = deriv (F k) (Q x v) * slopeV Q x v u := by
  obtain ⟨hx, hv⟩ := hasFDerivAt_partial s.Q_diff x v
  have hF := (s.F_diff k (Q x v)).hasDerivAt
  constructor
  · have := hF.comp_hasFDerivAt (x : E) hx
    rw [slopeX, slopeX, hx.fderiv, show (fun y => f k y v) = F k ∘ fun y => Q y v from
      funext fun y => s.eq k y v, this.fderiv]
    rfl
  · have := hF.comp_hasFDerivAt v hv
    rw [slopeV, slopeV, hv.fderiv, show f k x = F k ∘ Q x from
      funext fun w => s.eq k x w, this.fderiv]
    rfl

/-- **A free `∂Q/∂t` hides everything.** Every continuous acceleration fits, for any
number of populations. -/
theorem free_contours_fit (s : SharedContours f F Q Ω) (open_region : IsOpen Ω)
    (Q_smooth : ContDiffOn ℝ 1 (fun p : E × E => Q p.1 p.2) (Ω ×ˢ univ))
    {a : Ω → E} (ha : Continuous a) :
    Fits f (sharedRates F Q (continuousRates Ω)) a := by
  let h : Ω → E → ℝ := fun x v => -slopeX Q x v v - slopeV Q x v (a x)
  have slope : Continuous fun p : Ω × E =>
      fderiv ℝ (fun p : E × E => Q p.1 p.2) ((p.1 : E), p.2) :=
    (Q_smooth.continuousOn_fderiv_of_isOpen (open_region.prod isOpen_univ)
      le_rfl).comp_continuous (by fun_prop) fun p => ⟨p.1.2, mem_univ _⟩
  have hh : h ∈ continuousRates Ω := by
    have e : (fun p : Ω × E => h p.1 p.2) = fun p : Ω × E =>
        -fderiv ℝ (fun p : E × E => Q p.1 p.2) ((p.1 : E), p.2) (p.2, 0)
          - fderiv ℝ (fun p : E × E => Q p.1 p.2) ((p.1 : E), p.2) (0, a p.1) := by
      ext p
      obtain ⟨hx, hv⟩ := hasFDerivAt_partial s.Q_diff p.1 p.2
      simp only [h, slopeX, slopeV, hx.fderiv, hv.fderiv]
      rfl
    change Continuous fun p : Ω × E => h p.1 p.2
    rw [e]
    exact (slope.clm_apply (by fun_prop)).neg.sub (slope.clm_apply (by fun_prop))
  refine ⟨_, ⟨h, hh, rfl⟩, fun k x v => ?_⟩
  rw [(s.slopes k x v v).1, (s.slopes k x v (a x)).2]
  change deriv (F k) (Q x v) * h x v + _ + _ = 0
  simp only [h]
  ring

/-- What the test reduces to when one population's density always varies with `Q`. The
right side does not mention any population. -/
theorem mem_undetected_shared_iff (s : SharedContours f F Q Ω) (B : Submodule ℝ (Ω → E))
    (H : Submodule ℝ (Ω → E → ℝ)) (j : ι) (varies : ∀ (x : Ω) v, deriv (F j) (Q x v) ≠ 0)
    (b : Ω → E) :
    b ∈ undetected f B (sharedRates F Q H) ↔
      b ∈ B ∧ (fun (x : Ω) v => slopeV Q x v (b x)) ∈ H := by
  refine and_congr_right fun _ => ⟨?_, fun hb => ⟨_, hb, ?_⟩⟩
  · rintro ⟨h, hh, eq⟩
    suffices (fun (x : Ω) v => slopeV Q x v (b x)) = h from this ▸ hh
    ext x v
    have : deriv (F j) (Q x v) * h x v = slopeV (f j) x v (b x) :=
      congrFun (congrFun (congrFun eq j) x) v
    rw [(s.slopes j x v (b x)).2] at this
    exact (mul_left_cancel₀ (varies x v) this).symm
  · ext k x v
    exact ((s.slopes k x v (b x)).2).symm

/-- **Extra populations do not help,** even if `∂Q/∂t` is limited to a class `H`. The
joint test gives the same result as the test on population `j` alone. -/
theorem extra_populations_do_not_help (s : SharedContours f F Q Ω)
    (B : Submodule ℝ (Ω → E)) (H : Submodule ℝ (Ω → E → ℝ)) (j : ι)
    (varies : ∀ (x : Ω) v, deriv (F j) (Q x v) ≠ 0) :
    undetected f B (sharedRates F Q H)
      = undetected (fun _ : Unit => f j) B (sharedRates (fun _ : Unit => F j) Q H) := by
  have alone : SharedContours (fun _ : Unit => f j) (fun _ : Unit => F j) Q Ω :=
    ⟨fun _ => s.eq j, fun _ => s.F_diff j, s.Q_diff⟩
  ext b
  rw [mem_undetected_shared_iff s B H j varies, mem_undetected_shared_iff alone B H () varies]

end Shared

/-! ### Pointwise estimates in one dimension -/

open RigidMotion (dz dv)

/-- The steady-state estimate from one point in height and velocity. -/
noncomputable def pointwise (G : ℝ → ℝ → ℝ) (z v : ℝ) : ℝ := -v * dz G z v / dv G z v

/-- **Pointwise estimates agree.** The right side does not involve the population. -/
theorem pointwise_eq {F : ℝ → ℝ} {Q : ℝ → ℝ → ℝ} {z v : ℝ}
    (hF : DifferentiableAt ℝ F (Q z v)) (hz : DifferentiableAt ℝ (fun y => Q y v) z)
    (hv : DifferentiableAt ℝ (Q z) v) (varies : dv (fun y w => F (Q y w)) z v ≠ 0) :
    pointwise (fun y w => F (Q y w)) z v = pointwise Q z v := by
  have ez : dz (fun y w => F (Q y w)) z v = deriv F (Q z v) * dz Q z v :=
    (hF.hasDerivAt.comp z hz.hasDerivAt).deriv
  have ev : dv (fun y w => F (Q y w)) z v = deriv F (Q z v) * dv Q z v :=
    (hF.hasDerivAt.comp v hv.hasDerivAt).deriv
  rw [ev] at varies
  have h1 := left_ne_zero_of_mul varies
  have h2 := right_ne_zero_of_mul varies
  rw [pointwise, pointwise, ez, ev]
  field_simp

/-- **They share the error** `(∂Q/∂t)/(∂Q/∂v)`, if contours are shared over time and the
population obeys the Boltzmann equation with acceleration `a` at this point. -/
theorem pointwise_error {F : ℝ → ℝ} {Q : ℝ → ℝ → ℝ → ℝ} {z v t a : ℝ}
    (hF : DifferentiableAt ℝ F (Q z v t))
    (hv : DifferentiableAt ℝ (fun w => Q z w t) v) (ht : DifferentiableAt ℝ (Q z v) t)
    (varies : dv (fun y w => F (Q y w t)) z v ≠ 0)
    (boltzmann : deriv (fun s => F (Q z v s)) t + v * dz (fun y w => F (Q y w t)) z v
      + a * dv (fun y w => F (Q y w t)) z v = 0) :
    pointwise (fun y w => F (Q y w t)) z v - a
      = deriv (Q z v) t / dv (fun y w => Q y w t) z v := by
  have et : deriv (fun s => F (Q z v s)) t = deriv F (Q z v t) * deriv (Q z v) t :=
    (hF.hasDerivAt.comp t ht.hasDerivAt).deriv
  have ev : dv (fun y w => F (Q y w t)) z v
      = deriv F (Q z v t) * dv (fun y w => Q y w t) z v :=
    (hF.hasDerivAt.comp v hv.hasDerivAt).deriv
  have h := varies
  rw [ev] at h
  have h1 := left_ne_zero_of_mul h
  have h2 := right_ne_zero_of_mul h
  have : pointwise (fun y w => F (Q y w t)) z v - a
      = deriv (fun s => F (Q z v s)) t / dv (fun y w => F (Q y w t)) z v := by
    rw [pointwise, eq_div_iff varies, sub_mul, div_mul_cancel₀ _ varies]
    linear_combination -boltzmann
  rw [this, et, ev, mul_div_mul_left _ _ h1]

end Dualgrav.Uniqueness
