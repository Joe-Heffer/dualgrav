module

public import Mathlib.Basic.Real.Basic
import Dualgrav.SharedFit
import Mathlib.Tactic

namespace Dualgrav.WeightedAverage

/-- A weighted average of two real errors beats both in absolute value
only if the two errors have opposite signs. -/
public theorem beats_both_only_if_opposite_signs
    (e₁ e₂ w : ℝ)
    (hw0 : 0 ≤ w)
    (hw1 : w ≤ 1)
    (h1 : |w * e₁ + (1 - w) * e₂| < |e₁|)
    (h2 : |w * e₁ + (1 - w) * e₂| < |e₂|) :
    e₁ * e₂ < 0 := by
  let wf : Fin 2 → ℝ := Fin.cases w fun _ => 1 - w
  let ef : Fin 2 → ℝ := Fin.cases e₁ fun _ => e₂
  have hwf0 : wf 0 = w := rfl
  have hwf1 : wf 1 = 1 - w := rfl
  have hef0 : ef 0 = e₁ := rfl
  have hef1 : ef 1 = e₂ := rfl
  have hwf : ∀ k, 0 ≤ wf k := by
    intro k
    fin_cases k
    · exact hw0
    · exact sub_nonneg.mpr hw1
  have hsum : ∑ k, wf k = 1 := by
    rw [Fin.sum_univ_two, hwf0, hwf1]
    ring
  have havg : ∑ l, wf l * ef l = w * e₁ + (1 - w) * e₂ := by
    rw [Fin.sum_univ_two, hwf0, hwf1, hef0, hef1]
  have hbeat : ∀ k, 0 < wf k → |∑ l, wf l * ef l| < |ef k| := by
    intro k _
    rw [havg]
    fin_cases k
    · exact h1
    · exact h2
  obtain ⟨i, j, -, -, hei, hej⟩ :=
    Dualgrav.SharedFit.opposite_signs_of_beats_all wf ef hwf hsum hbeat
  fin_cases i <;> fin_cases j
  · have h' : e₁ < 0 ∧ 0 < e₁ := ⟨hei, hej⟩; linarith
  · have h' : e₁ < 0 ∧ 0 < e₂ := ⟨hei, hej⟩; exact mul_neg_of_neg_of_pos h'.1 h'.2
  · have h' : e₂ < 0 ∧ 0 < e₁ := ⟨hei, hej⟩; exact mul_neg_of_pos_of_neg h'.2 h'.1
  · have h' : e₂ < 0 ∧ 0 < e₂ := ⟨hei, hej⟩; linarith

end Dualgrav.WeightedAverage
