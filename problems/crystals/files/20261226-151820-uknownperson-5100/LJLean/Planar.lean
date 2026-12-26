import Mathlib.Analysis.SpecialFunctions.Complex.Arg
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Tactic

/-! # Close pairs among five or six points of a disc -/

open Real Finset

namespace LJ.Shell

/-- Among `n ≥ 3` directions in the plane, two differ by at most `2π/n`. -/
lemma close_angles {n : ℕ} (hn : 3 ≤ n) (z : Fin n → ℂ) :
    ∃ i j, i ≠ j ∧ ‖z i‖ * ‖z j‖ * cos (2 * π / n) ≤ (z i * (starRingEnd ℂ) (z j)).re := by
  have hn0 : (0:ℝ) < n := by exact_mod_cast (by omega : 0 < n)
  have hpi := pi_pos
  set o : Fin n := ⟨0, by omega⟩
  set α : ℝ := 2 * π / n with hα
  have hα0 : 0 < α := by positivity
  have hn3 : (3:ℝ) ≤ n := by exact_mod_cast hn
  have hαπ : α ≤ π := by
    rw [hα, div_le_iff₀ hn0]; nlinarith
  have hnα : n * α = 2 * π := by rw [hα]; field_simp
  -- angles relative to the first direction, in `[0, 2π)`
  let θ : Fin n → ℝ := fun i => toIcoMod (by positivity : (0:ℝ) < 2 * π) 0 ((z i).arg - (z o).arg)
  have hθ0 : ∀ i, 0 ≤ θ i := fun i => (toIcoMod_mem_Ico _ 0 _).1
  have hθ1 : ∀ i, θ i < 2 * π := fun i => by simpa using (toIcoMod_mem_Ico (by positivity : (0:ℝ) < 2 * π) 0 ((z i).arg - (z o).arg)).2
  have hθo : θ o = 0 := by simp [θ, toIcoMod_apply_left]
  have hz : ∀ i j, (z i * (starRingEnd ℂ) (z j)).re = ‖z i‖ * ‖z j‖ * cos (θ i - θ j) := by
    intro i j
    have hc : cos (θ i - θ j) = cos ((z i).arg - (z j).arg) := by
      simp only [θ, toIcoMod, zsmul_eq_mul]
      have : ((z i).arg - (z o).arg - (toIcoDiv (by positivity : (0:ℝ) < 2 * π) 0 ((z i).arg - (z o).arg) : ℝ) * (2 * π)
          - ((z j).arg - (z o).arg - (toIcoDiv (by positivity : (0:ℝ) < 2 * π) 0 ((z j).arg - (z o).arg) : ℝ) * (2 * π)))
          = ((z i).arg - (z j).arg)
            - ((toIcoDiv (by positivity : (0:ℝ) < 2 * π) 0 ((z i).arg - (z o).arg)
              - toIcoDiv (by positivity : (0:ℝ) < 2 * π) 0 ((z j).arg - (z o).arg) : ℤ) : ℝ) * (2 * π) := by
        push_cast; ring
      rw [this, cos_sub_int_mul_two_pi]
    rw [hc, cos_sub]
    have h1 := Complex.norm_mul_cos_arg (z i)
    have h2 := Complex.norm_mul_sin_arg (z i)
    have h3 := Complex.norm_mul_cos_arg (z j)
    have h4 := Complex.norm_mul_sin_arg (z j)
    simp only [Complex.mul_re, Complex.conj_re, Complex.conj_im]
    rw [← h1, ← h2, ← h3, ← h4]; ring
  have fin : ∀ i j, i ≠ j → |θ i - θ j| ≤ α → ∃ i j, i ≠ j ∧
      ‖z i‖ * ‖z j‖ * cos α ≤ (z i * (starRingEnd ℂ) (z j)).re := by
    intro i j hij h
    refine ⟨i, j, hij, ?_⟩
    rw [hz, ← cos_abs (θ i - θ j)]
    have := cos_le_cos_of_nonneg_of_le_pi (abs_nonneg _) hαπ h
    exact mul_le_mul_of_nonneg_left this (by positivity)
  by_cases h1 : ∃ i, i ≠ o ∧ θ i ≤ α
  · obtain ⟨i, hi, h⟩ := h1
    exact fin i o hi (by rw [hθo, sub_zero, abs_of_nonneg (hθ0 i)]; exact h)
  by_cases h2 : ∃ i, i ≠ o ∧ 2 * π - α ≤ θ i
  · obtain ⟨i, hi, h⟩ := h2
    refine ⟨i, o, hi, ?_⟩
    rw [hz, hθo, sub_zero, ← cos_two_pi_sub (θ i)]
    have := cos_le_cos_of_nonneg_of_le_pi (by linarith [hθ1 i] : 0 ≤ 2 * π - θ i) hαπ
      (by linarith)
    exact mul_le_mul_of_nonneg_left this (by positivity)
  push Not at h1 h2
  -- the remaining `n - 1` angles lie in `n - 2` sectors
  have hmaps : ∀ i ∈ univ.erase o, ⌊θ i / α⌋₊ ∈ Ico 1 (n - 1) := by
    intro i hi
    have hi := ne_of_mem_erase hi
    rw [mem_Ico]
    constructor
    · exact Nat.le_floor (by rw [Nat.cast_one, le_div_iff₀ hα0, one_mul]; exact (h1 i hi).le)
    · rw [Nat.floor_lt (div_nonneg (hθ0 i) hα0.le), div_lt_iff₀ hα0, Nat.cast_sub (by omega)]
      have := h2 i hi
      push_cast
      nlinarith
  obtain ⟨i, hi, j, hj, hij, he⟩ := exists_ne_map_eq_of_card_lt_of_maps_to
    (by rw [card_erase_of_mem (mem_univ o), Nat.card_Ico, card_univ, Fintype.card_fin]; omega) hmaps
  refine fin i j hij ?_
  have a1 := Nat.floor_le (div_nonneg (hθ0 i) hα0.le)
  have a2 := Nat.lt_floor_add_one (θ i / α)
  have b1 := Nat.floor_le (div_nonneg (hθ0 j) hα0.le)
  have b2 := Nat.lt_floor_add_one (θ j / α)
  have he' : ((⌊θ i / α⌋₊ : ℕ) : ℝ) = ⌊θ j / α⌋₊ := by exact_mod_cast he
  rw [he'] at a1 a2
  have : |θ i / α - θ j / α| ≤ 1 := by rw [abs_le]; constructor <;> linarith
  rw [← sub_div, abs_div, abs_of_pos hα0, div_le_one hα0] at this
  exact this

lemma cos_two_fifths : (0.309:ℝ) ≤ cos (2 * π / (5:ℕ)) := by
  have h : 2 * π / (5:ℕ) = 2 * (π / 5) := by push_cast; ring
  rw [h, cos_two_mul, cos_pi_div_five]
  have h5 : (2.236:ℝ) ≤ √5 := Real.le_sqrt_of_sq_le (by norm_num)
  nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 5 by norm_num)]

lemma dist_sq (z w : ℂ) : ‖z - w‖ ^ 2 = ‖z‖ ^ 2 + ‖w‖ ^ 2 - 2 * (z * (starRingEnd ℂ) w).re := by
  rw [← Complex.normSq_eq_norm_sq, ← Complex.normSq_eq_norm_sq, ← Complex.normSq_eq_norm_sq,
    Complex.normSq_sub]

/-- Six points of a disc of squared radius `Q` contain two at squared distance at most `Q`. -/
lemma six {Q : ℝ} (z : Fin 6 → ℂ) (h : ∀ i, ‖z i‖ ^ 2 ≤ Q) :
    ∃ i j, i ≠ j ∧ ‖z i - z j‖ ^ 2 ≤ Q := by
  obtain ⟨i, j, hij, hc⟩ := close_angles (by norm_num) z
  refine ⟨i, j, hij, ?_⟩
  have h3 : 2 * π / ((6:ℕ):ℝ) = π / 3 := by push_cast; ring
  rw [h3, cos_pi_div_three] at hc
  rw [dist_sq]
  have hi := h i
  have hj := h j
  have p := norm_nonneg (z i)
  have q := norm_nonneg (z j)
  rcases le_total ‖z i‖ ‖z j‖ with hl | hl
  · nlinarith [mul_nonneg p (sub_nonneg.2 hl)]
  · nlinarith [mul_nonneg q (sub_nonneg.2 hl)]

/-- Five points of a disc of squared radius `Q` contain two at squared distance at most
`1.382 Q`. -/
lemma five {Q : ℝ} (z : Fin 5 → ℂ) (h : ∀ i, ‖z i‖ ^ 2 ≤ Q) :
    ∃ i j, i ≠ j ∧ ‖z i - z j‖ ^ 2 ≤ 1.382 * Q := by
  obtain ⟨i, j, hij, hc⟩ := close_angles (by norm_num) z
  refine ⟨i, j, hij, ?_⟩
  have h5 := mul_le_mul_of_nonneg_left cos_two_fifths (mul_nonneg (norm_nonneg (z i)) (norm_nonneg (z j)))
  rw [dist_sq]
  have hi := h i
  have hj := h j
  have p := norm_nonneg (z i)
  have q := norm_nonneg (z j)
  rcases le_total ‖z i‖ ‖z j‖ with hl | hl
  · nlinarith [mul_nonneg p (sub_nonneg.2 hl), mul_self_nonneg (‖z i‖ - ‖z j‖)]
  · nlinarith [mul_nonneg q (sub_nonneg.2 hl), mul_self_nonneg (‖z i‖ - ‖z j‖)]

end LJ.Shell
