module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Algebra.BigOperators.Field
import Mathlib.Tactic

/-!
# The shared-potential fit is a weighted average

At one position and one time, population `k` at velocity `j` gives a steady-state
remainder `g k j + a * s k j`. Here `s k j` is `∂f_k/∂v`, `g k j` is `v ∂f_k/∂z`
and `a` is the acceleration. The weight `c k j` in the loss is not negative. For
example, it is 1 or `1/f_k`. Sums over velocity are finite, as in the code.
-/

@[expose] public section

namespace Dualgrav.SharedFit

variable {K V : Type*} [Fintype K] [Fintype V]

/-- Squared loss of one population for a trial acceleration `a`. -/
def loss (c g s : V → ℝ) (a : ℝ) : ℝ := ∑ j, c j * (g j + a * s j) ^ 2

/-- How strongly one population fixes the acceleration. -/
def strength (c s : V → ℝ) : ℝ := ∑ j, c j * s j ^ 2

/-- The answer of one population. It has no meaning if `strength c s = 0`. -/
noncomputable def answer (c g s : V → ℝ) : ℝ := -(∑ j, c j * g j * s j) / strength c s

/-- Loss of the shared fit, which adds the populations. -/
def sharedLoss (c g s : K → V → ℝ) (a : ℝ) : ℝ := ∑ k, loss (c k) (g k) (s k) a

/-- Share of population `k` in the shared answer. -/
noncomputable def share (c s : K → V → ℝ) (k : K) : ℝ :=
  strength (c k) (s k) / ∑ l, strength (c l) (s l)

/-- Average of the single-population answers, weighted by `share`. -/
noncomputable def sharedAnswer (c g s : K → V → ℝ) : ℝ :=
  ∑ k, share c s k * answer (c k) (g k) (s k)

theorem strength_nonneg {c : V → ℝ} (hc : ∀ j, 0 ≤ c j) (s : V → ℝ) :
    0 ≤ strength c s :=
  Finset.sum_nonneg fun j _ => mul_nonneg (hc j) (sq_nonneg _)

/-- A population whose slopes `∂f/∂v` are all zero, or have zero weight, has a loss
that does not depend on the acceleration. -/
theorem loss_eq_of_strength_eq_zero {c : V → ℝ} (hc : ∀ j, 0 ≤ c j) (g s : V → ℝ)
    (h : strength c s = 0) (a b : ℝ) : loss c g s a = loss c g s b := by
  have hz := (Finset.sum_eq_zero_iff_of_nonneg
    fun j _ => mul_nonneg (hc j) (sq_nonneg (s j))).mp h
  refine Finset.sum_congr rfl fun j hj => ?_
  rcases mul_eq_zero.mp (hz j hj) with h0 | h0
  · simp [h0]
  · simp [pow_eq_zero_iff (two_ne_zero) |>.mp h0]

/-- The loss of one population is a parabola about its answer. -/
theorem loss_eq {c : V → ℝ} (hc : ∀ j, 0 ≤ c j) (g s : V → ℝ) (a : ℝ) :
    loss c g s a = loss c g s (answer c g s) + strength c s * (a - answer c g s) ^ 2 := by
  by_cases h : strength c s = 0
  · rw [loss_eq_of_strength_eq_zero hc g s h a (answer c g s), h]; ring
  · have expand : ∀ b, loss c g s b =
        (∑ j, c j * g j ^ 2) + 2 * b * (∑ j, c j * g j * s j) + b ^ 2 * strength c s := by
      intro b
      simp only [loss, strength, Finset.mul_sum, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun j _ => by ring
    have key : answer c g s * strength c s = -∑ j, c j * g j * s j := by
      rw [answer, div_mul_cancel₀ _ h]
    rw [expand a, expand (answer c g s)]
    linear_combination (2 * a - 2 * answer c g s) * key

theorem share_nonneg {c : K → V → ℝ} (hc : ∀ k j, 0 ≤ c k j) (s : K → V → ℝ) (k : K) :
    0 ≤ share c s k :=
  div_nonneg (strength_nonneg (hc k) _)
    (Finset.sum_nonneg fun l _ => strength_nonneg (hc l) _)

theorem sum_share {c s : K → V → ℝ} (h : 0 < ∑ k, strength (c k) (s k)) :
    ∑ k, share c s k = 1 := by
  simp only [share, ← Finset.sum_div]
  exact div_self h.ne'

/-- A population that does not fix the acceleration alone has no share. -/
theorem share_eq_zero {c s : K → V → ℝ} {k : K} (h : strength (c k) (s k) = 0) :
    share c s k = 0 := by
  simp [share, h]

/-- The shared loss is a parabola about the weighted average of the answers. -/
theorem sharedLoss_eq {c : K → V → ℝ} (hc : ∀ k j, 0 ≤ c k j) (g s : K → V → ℝ)
    (h : 0 < ∑ k, strength (c k) (s k)) (a : ℝ) :
    sharedLoss c g s a = sharedLoss c g s (sharedAnswer c g s) +
      (∑ k, strength (c k) (s k)) * (a - sharedAnswer c g s) ^ 2 := by
  set D := ∑ k, strength (c k) (s k) with hD
  have key : D * sharedAnswer c g s =
      ∑ k, strength (c k) (s k) * answer (c k) (g k) (s k) := by
    rw [sharedAnswer, Finset.mul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [share, ← hD]
    field_simp
  have expand : ∀ b, sharedLoss c g s b =
      (∑ k, (loss (c k) (g k) (s k) (answer (c k) (g k) (s k))
        + strength (c k) (s k) * answer (c k) (g k) (s k) ^ 2))
      - 2 * b * (D * sharedAnswer c g s) + b ^ 2 * D := by
    intro b
    rw [key, hD, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib,
      ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [loss_eq (hc k) (g k) (s k) b]
    ring
  rw [expand a, expand (sharedAnswer c g s)]
  ring

/-- **The shared fit is a weighted average.** An acceleration minimises the shared
loss if and only if it is the average of the single-population answers, weighted by
`share`. By `share_nonneg` and `sum_share` this is a convex combination. -/
theorem minimises_iff {c : K → V → ℝ} (hc : ∀ k j, 0 ≤ c k j) (g s : K → V → ℝ)
    (h : 0 < ∑ k, strength (c k) (s k)) (a : ℝ) :
    (∀ b, sharedLoss c g s a ≤ sharedLoss c g s b) ↔ a = sharedAnswer c g s := by
  constructor
  · intro ha
    have h1 := ha (sharedAnswer c g s)
    rw [sharedLoss_eq hc g s h a] at h1
    have h2 : (a - sharedAnswer c g s) ^ 2 ≤ 0 := by
      by_contra hlt
      have := mul_pos h (not_le.mp hlt)
      linarith
    exact sub_eq_zero.mp (pow_eq_zero_iff two_ne_zero |>.mp (le_antisymm h2 (sq_nonneg _)))
  · rintro rfl b
    rw [sharedLoss_eq hc g s h b]
    have := mul_nonneg h.le (sq_nonneg (b - sharedAnswer c g s))
    linarith

/-- If no population fixes the acceleration, every acceleration fits equally well. -/
theorem sharedLoss_eq_of_strength_eq_zero {c : K → V → ℝ} (hc : ∀ k j, 0 ≤ c k j)
    (g s : K → V → ℝ) (h : ∑ k, strength (c k) (s k) = 0) (a b : ℝ) :
    sharedLoss c g s a = sharedLoss c g s b := by
  have hz := (Finset.sum_eq_zero_iff_of_nonneg
    fun k _ => strength_nonneg (hc k) (s k)).mp h
  exact Finset.sum_congr rfl fun k hk =>
    loss_eq_of_strength_eq_zero (hc k) (g k) (s k) (hz k hk) a b

/-- A weighted average of any number of errors is smaller in size than every error
with a positive weight only if two of those errors have opposite signs. -/
theorem opposite_signs_of_beats_all (w e : K → ℝ) (hw : ∀ k, 0 ≤ w k)
    (hsum : ∑ k, w k = 1) (hbeat : ∀ k, 0 < w k → |∑ l, w l * e l| < |e k|) :
    ∃ i j, 0 < w i ∧ 0 < w j ∧ e i < 0 ∧ 0 < e j := by
  -- If no weighted error is negative, the average cannot be below all of them.
  have one_sided : ∀ d : K → ℝ, (∀ k, 0 < w k → |∑ l, w l * d l| < |d k|) →
      ∃ i, 0 < w i ∧ d i < 0 := by
    intro d hd
    by_contra hno
    push Not at hno
    obtain ⟨k, -, hk⟩ : ∃ k ∈ Finset.univ, 0 < w k :=
      Finset.exists_lt_of_sum_lt (by simp [hsum] : ∑ _k : K, (0 : ℝ) < ∑ k, w k)
    have hlt : ∑ l, w l * (∑ m, w m * d m) < ∑ l, w l * d l := by
      refine Finset.sum_lt_sum (fun l _ => ?_) ⟨k, Finset.mem_univ k, ?_⟩
      · rcases (hw l).eq_or_lt with h0 | hl
        · simp [← h0]
        · have := hd l hl
          rw [abs_of_nonneg (hno l hl)] at this
          exact mul_le_mul_of_nonneg_left ((le_abs_self _).trans this.le) hl.le
      · have := hd k hk
        rw [abs_of_nonneg (hno k hk)] at this
        exact mul_lt_mul_of_pos_left ((le_abs_self _).trans_lt this) hk
    rw [← Finset.sum_mul, hsum, one_mul] at hlt
    exact lt_irrefl _ hlt
  obtain ⟨i, hi, hei⟩ := one_sided e hbeat
  obtain ⟨j, hj, hej⟩ := one_sided (fun k => -e k) (by
    intro k hk
    simpa [mul_neg, Finset.sum_neg_distrib] using hbeat k hk)
  exact ⟨i, j, hi, hj, hei, neg_lt_zero.mp hej⟩

/-- **The shared fit beats every population only if errors have opposite signs.**
`a` minimises the shared loss and `truth` is the true acceleration. Populations that
do not fix the acceleration alone are left out, because they have no answer. -/
theorem beats_all_only_if_opposite_signs {c : K → V → ℝ} (hc : ∀ k j, 0 ≤ c k j)
    (g s : K → V → ℝ) (h : 0 < ∑ k, strength (c k) (s k)) (a truth : ℝ)
    (ha : ∀ b, sharedLoss c g s a ≤ sharedLoss c g s b)
    (hbeat : ∀ k, 0 < strength (c k) (s k) →
      |a - truth| < |answer (c k) (g k) (s k) - truth|) :
    ∃ i j, 0 < strength (c i) (s i) ∧ 0 < strength (c j) (s j) ∧
      answer (c i) (g i) (s i) < truth ∧ truth < answer (c j) (g j) (s j) := by
  have pos : ∀ k, 0 < share c s k → 0 < strength (c k) (s k) := by
    intro k hk
    refine (strength_nonneg (hc k) (s k)).lt_of_ne fun h0 => ?_
    rw [share_eq_zero h0.symm] at hk
    exact lt_irrefl _ hk
  have error_eq : ∑ k, share c s k * (answer (c k) (g k) (s k) - truth) = a - truth := by
    rw [(minimises_iff hc g s h a).mp ha, sharedAnswer]
    simp only [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, sum_share h, one_mul]
  obtain ⟨i, j, hi, hj, hei, hej⟩ := opposite_signs_of_beats_all (share c s)
    (fun k => answer (c k) (g k) (s k) - truth) (share_nonneg hc s) (sum_share h)
    (fun k hk => by rw [error_eq]; exact hbeat k (pos k hk))
  exact ⟨i, j, pos i hi, pos j hj, sub_neg.mp hei, sub_pos.mp hej⟩

/-- An acceleration minimises one population's loss if and only if it equals `answer`. -/
theorem loss_minimises_iff {c : V → ℝ} (hc : ∀ j, 0 ≤ c j) (g s : V → ℝ)
    (h : 0 < strength c s) (a : ℝ) :
    (∀ b, loss c g s a ≤ loss c g s b) ↔ a = answer c g s := by
  constructor
  · intro ha
    have h1 := ha (answer c g s)
    rw [loss_eq hc g s a] at h1
    have h2 : (a - answer c g s) ^ 2 ≤ 0 := by
      by_contra hlt
      have := mul_pos h (not_le.mp hlt)
      linarith
    exact sub_eq_zero.mp (pow_eq_zero_iff two_ne_zero |>.mp (le_antisymm h2 (sq_nonneg _)))
  · rintro rfl b
    rw [loss_eq hc g s b]
    have := mul_nonneg h.le (sq_nonneg (b - answer c g s))
    linarith

/-- If `a` minimises the shared loss and each `a_pop k` minimises population `k`'s loss
whenever population `k` fixes the acceleration, then `a` is the `share`-weighted average
of `a_pop`. Populations with `strength (c k) (s k) = 0` carry zero share. -/
theorem minimises_sharedLoss_eq_weighted_average {c : K → V → ℝ} (hc : ∀ k j, 0 ≤ c k j)
    (g s : K → V → ℝ) (h : 0 < ∑ k, strength (c k) (s k)) (a : ℝ) (a_pop : K → ℝ)
    (ha : ∀ b, sharedLoss c g s a ≤ sharedLoss c g s b)
    (hpop : ∀ k, 0 < strength (c k) (s k) →
      ∀ b, loss (c k) (g k) (s k) (a_pop k) ≤ loss (c k) (g k) (s k) b) :
    a = ∑ k, share c s k * a_pop k := by
  rw [(minimises_iff hc g s h a).mp ha, sharedAnswer]
  refine Finset.sum_congr rfl fun k _ => ?_
  rcases (strength_nonneg (hc k) (s k)).eq_or_lt with h0 | hpos
  · rw [share_eq_zero h0.symm, zero_mul, zero_mul]
  · rw [(loss_minimises_iff (hc k) (g k) (s k) hpos (a_pop k)).mp (hpop k hpos)]

/-- The pointwise steady-state estimate `-g j / s j` at velocity `j`
(i.e. `-v_j (∂f/∂z) / (∂f/∂v)`). It has no meaning when `s j = 0`. -/
noncomputable def pointwiseAnswer (g s : V → ℝ) (j : V) : ℝ := -g j / s j

/-- Share of velocity `j` in the single-population answer. -/
noncomputable def velocityShare (c s : V → ℝ) (j : V) : ℝ :=
  c j * s j ^ 2 / strength c s

theorem velocityShare_nonneg {c : V → ℝ} (hc : ∀ j, 0 ≤ c j) (s : V → ℝ) (j : V) :
    0 ≤ velocityShare c s j :=
  div_nonneg (mul_nonneg (hc j) (sq_nonneg _)) (strength_nonneg hc s)

theorem sum_velocityShare {c s : V → ℝ} (h : 0 < strength c s) :
    ∑ j, velocityShare c s j = 1 := by
  simp only [velocityShare, ← Finset.sum_div]
  exact div_self h.ne'

/-- A velocity with zero weight or zero slope `∂f/∂v` has no share. -/
theorem velocityShare_eq_zero {c s : V → ℝ} {j : V} (h : c j * s j ^ 2 = 0) :
    velocityShare c s j = 0 := by
  simp [velocityShare, h]

/-- **The single-population answer is a weighted average of the pointwise estimates.**
By `velocityShare_nonneg` and `sum_velocityShare` this is a convex combination.
Terms with `s j = 0` carry zero share and drop out. -/
theorem answer_eq_sum_pointwise (c g s : V → ℝ) (h : 0 < strength c s) :
    answer c g s = ∑ j, velocityShare c s j * pointwiseAnswer g s j := by
  apply mul_right_cancel₀ h.ne'
  rw [answer, div_mul_cancel₀ _ h.ne', Finset.sum_mul, ← Finset.sum_neg_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  by_cases hs : s j = 0
  · simp [velocityShare, pointwiseAnswer, hs]
  · rw [velocityShare, pointwiseAnswer]
    have h1 : c j * s j ^ 2 / strength c s * (-g j / s j) * strength c s
        = (c j * s j ^ 2 / strength c s * strength c s) * (-g j / s j) := by ring
    rw [h1, div_mul_cancel₀ _ h.ne', ← mul_div_assoc,
      show c j * s j ^ 2 * -g j = -(c j * g j * s j) * s j by ring,
      mul_div_cancel_right₀ _ hs]

open scoped Classical in
/-- Same decomposition as `answer_eq_sum_pointwise`, restricted to velocities with
`0 < c j * s j ^ 2`, where `pointwiseAnswer g s j = -g j / s j` is well defined. -/
theorem answer_eq_sum_pointwise_pos {c : V → ℝ} (hc : ∀ j, 0 ≤ c j) (g s : V → ℝ)
    (h : 0 < strength c s) :
    answer c g s =
      ∑ j ∈ Finset.univ.filter (fun j => 0 < c j * s j ^ 2),
        velocityShare c s j * pointwiseAnswer g s j := by
  rw [answer_eq_sum_pointwise c g s h]
  refine (Finset.sum_subset (Finset.filter_subset _ _) fun j _ hj => ?_).symm
  have hle : c j * s j ^ 2 ≤ 0 :=
    not_lt.mp fun hpos => hj (Finset.mem_filter.mpr ⟨Finset.mem_univ j, hpos⟩)
  have h0 : c j * s j ^ 2 = 0 := le_antisymm hle (mul_nonneg (hc j) (sq_nonneg _))
  rw [velocityShare_eq_zero h0, zero_mul]

/-- **Discrete general least-squares error formula.** If the residuals `r j` satisfy the
one-dimensional Boltzmann equation `r j + g j + truth * s j = 0` at every velocity
(with `r j = ∂f/∂t`, `g j = v_j ∂f/∂z`, `s j = ∂f/∂v`), then the error of `answer` is
`∑ j, c j * r j * s j` divided by `strength c s`. -/
theorem answer_error (c g s r : V → ℝ) (truth : ℝ)
    (hboltz : ∀ j, r j + g j + truth * s j = 0)
    (h : strength c s ≠ 0) :
    answer c g s - truth = (∑ j, c j * r j * s j) / strength c s := by
  have hnum : -(∑ j, c j * g j * s j) - truth * strength c s = ∑ j, c j * r j * s j := by
    rw [strength, Finset.mul_sum, ← Finset.sum_neg_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun j _ => ?_
    linear_combination -(c j * s j) * hboltz j
  calc answer c g s - truth
      = -(∑ j, c j * g j * s j) / strength c s - truth * strength c s / strength c s := by
        rw [answer, mul_div_cancel_right₀ truth h]
    _ = (-(∑ j, c j * g j * s j) - truth * strength c s) / strength c s :=
        (sub_div _ _ _).symm
    _ = (∑ j, c j * r j * s j) / strength c s := by rw [hnum]

/-- **Opposite-sign errors do not guarantee beating every population.**
With two populations of equal weight and errors `4` and `-1`, the shared fit is `3/2`,
which is strictly larger in size than the second population's error `|-1| = 1`. -/
theorem opposite_signs_not_sufficient :
    ∃ (c g s : Fin 2 → Unit → ℝ) (a truth : ℝ),
      (∀ k j, 0 ≤ c k j) ∧
      0 < ∑ k, strength (c k) (s k) ∧
      (∀ b, sharedLoss c g s a ≤ sharedLoss c g s b) ∧
      0 < strength (c 0) (s 0) ∧
      0 < strength (c 1) (s 1) ∧
      answer (c 1) (g 1) (s 1) < truth ∧
      truth < answer (c 0) (g 0) (s 0) ∧
      ∃ k, 0 < strength (c k) (s k) ∧
        |answer (c k) (g k) (s k) - truth| ≤ |a - truth| := by
  let c : Fin 2 → Unit → ℝ := fun _ _ => 1
  let s : Fin 2 → Unit → ℝ := fun _ _ => 1
  let g : Fin 2 → Unit → ℝ := fun k _ => Fin.cases (-4 : ℝ) (fun _ => 1) k
  have hc : ∀ k j, 0 ≤ c k j := fun _ _ => zero_le_one
  have hg0 : ∀ j : Unit, g 0 j = -4 := fun _ => rfl
  have hg1 : ∀ j : Unit, g 1 j = 1 := fun _ => rfl
  have hstr : ∀ k, strength (c k) (s k) = 1 := fun _ => by
    simp only [strength, Fintype.sum_unique, c, s]; norm_num
  have hans0 : answer (c 0) (g 0) (s 0) = 4 := by
    rw [answer, hstr 0, Fintype.sum_unique, hg0]; dsimp [c, s]; norm_num
  have hans1 : answer (c 1) (g 1) (s 1) = -1 := by
    rw [answer, hstr 1, Fintype.sum_unique, hg1]; dsimp [c, s]; norm_num
  have hsum_pos : 0 < ∑ k, strength (c k) (s k) := by
    rw [Fin.sum_univ_two, hstr 0, hstr 1]; norm_num
  refine ⟨c, g, s, (3 : ℝ) / 2, 0, hc, hsum_pos, ?_, ?_, ?_, ?_, ?_, ⟨1, ?_, ?_⟩⟩
  · rw [minimises_iff hc g s hsum_pos, sharedAnswer, Fin.sum_univ_two, share, share,
      Fin.sum_univ_two, hstr 0, hstr 1, hans0, hans1]
    norm_num
  · rw [hstr 0]; norm_num
  · rw [hstr 1]; norm_num
  · rw [hans1]; norm_num
  · rw [hans0]; norm_num
  · rw [hstr 1]; norm_num
  · rw [hans1]; norm_num

end Dualgrav.SharedFit
