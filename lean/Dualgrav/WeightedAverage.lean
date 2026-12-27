module

public import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith

namespace Dualgrav.WeightedAverage

/-- A strict weighted average of two real errors beats both in absolute value
only if the two errors have opposite signs. -/
public theorem beats_both_only_if_opposite_signs
    (e₁ e₂ w : ℝ)
    (hw0 : 0 < w)
    (hw1 : w < 1)
    (h1 : |w * e₁ + (1 - w) * e₂| < |e₁|)
    (h2 : |w * e₁ + (1 - w) * e₂| < |e₂|) :
    e₁ * e₂ < 0 := by
  have h1w : 0 < 1 - w := sub_pos.mpr hw1
  rcases le_or_gt 0 e₁ with he₁ | he₁
  · rcases le_or_gt 0 e₂ with he₂ | he₂
    · have havg : 0 ≤ w * e₁ + (1 - w) * e₂ :=
        add_nonneg (mul_nonneg hw0.le he₁) (mul_nonneg h1w.le he₂)
      rw [abs_of_nonneg havg, abs_of_nonneg he₁] at h1
      rw [abs_of_nonneg havg, abs_of_nonneg he₂] at h2
      have h1' : (1 - w) * e₂ < (1 - w) * e₁ := by linarith
      have h2' : w * e₁ < w * e₂ := by linarith
      have : e₂ < e₁ := lt_of_mul_lt_mul_left h1' h1w.le
      have : e₁ < e₂ := lt_of_mul_lt_mul_left h2' hw0.le
      linarith
    · rcases eq_or_lt_of_le he₁ with rfl | he₁pos
      · rw [abs_zero] at h1
        exact absurd h1 (not_lt.mpr (abs_nonneg _))
      · exact mul_neg_of_pos_of_neg he₁pos he₂
  · rcases le_or_gt 0 e₂ with he₂ | he₂
    · rcases eq_or_lt_of_le he₂ with rfl | he₂pos
      · rw [abs_zero] at h2
        exact absurd h2 (not_lt.mpr (abs_nonneg _))
      · exact mul_neg_of_neg_of_pos he₁ he₂pos
    · have havg : w * e₁ + (1 - w) * e₂ ≤ 0 :=
        add_nonpos (mul_nonpos_of_nonneg_of_nonpos hw0.le he₁.le)
          (mul_nonpos_of_nonneg_of_nonpos h1w.le he₂.le)
      rw [abs_of_nonpos havg, abs_of_nonpos he₁.le] at h1
      rw [abs_of_nonpos havg, abs_of_nonpos he₂.le] at h2
      have h1' : (1 - w) * e₁ < (1 - w) * e₂ := by linarith
      have h2' : w * e₂ < w * e₁ := by linarith
      have : e₁ < e₂ := lt_of_mul_lt_mul_left h1' h1w.le
      have : e₂ < e₁ := lt_of_mul_lt_mul_left h2' hw0.le
      linarith

end Dualgrav.WeightedAverage
