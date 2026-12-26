import LJLean.DualFreq
import LJLean.DualNumber
import LJLean.TwoPoint
import LJStability.Stability

/-! The two-point method cannot prove a lower bound above `-8.941643`. -/

open scoped RealInnerProductSpace

namespace LJ

lemma value_real :
    (Dual.shells.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ)
        * (((Dual.c : ℝ) ^ 12)⁻¹ / (s.n / Dual.q : ℝ) ^ 12
          - 2 * ((Dual.c : ℝ) ^ 6)⁻¹ / (s.n / Dual.q : ℝ) ^ 6)).sum
      + (Dual.D / Dual.q) * (((Dual.c : ℝ) ^ 12)⁻¹ / (9 * 6 ^ 9)
        - 2 * ((Dual.c : ℝ) ^ 6)⁻¹ / (3 * 6 ^ 3)) = (Dual.value : ℝ) := by
  unfold Dual.value
  rw [Rat.cast_add, Rat.cast_list_sum, List.map_map]
  congr 1
  · congr 1
    refine List.map_congr_left fun s _ => ?_
    simp only [Function.comp, Dual.term]
    push_cast; ring
  · push_cast; ring

/-- **Limit of the two-point method.** If `H` is a continuous positive definite function on `ℝ³`
with `H(x) ≤ V(|x|)` for `x ≠ 0`, the bound `-H(0)/2` that it proves for the energy per particle
is at most `-8.941643`. -/
theorem two_point_limit {H : E3 → ℝ} (h : IsPD H) (hc : Continuous H)
    (hV : ∀ x, x ≠ 0 → H x ≤ V ‖x‖) : -(H 0) / 2 ≤ -(8941643 / 1000000 : ℝ) := by
  have c0 : (0:ℝ) < Dual.c := by norm_num [Dual.c]
  have h' : IsPD fun x => H ((Dual.c : ℝ) • x) := by
    intro n y w
    have := h n (fun i => (Dual.c : ℝ) • y i) w
    simpa only [← smul_sub] using this
  have key := dual_limit Dual.D_nonneg Dual.shells_ok Dual.n_pos (fun κ hκ => Dual.Phi_nonneg hκ)
    (a := ((Dual.c : ℝ) ^ 12)⁻¹) (b := ((Dual.c : ℝ) ^ 6)⁻¹) h' (by fun_prop) (fun x hx => by
      have hn : 0 < ‖x‖ := norm_pos_iff.2 hx
      refine (hV _ (smul_ne_zero c0.ne' hx)).trans (le_of_eq ?_)
      rw [norm_smul, Real.norm_of_nonneg c0.le, V]
      field_simp)
  rw [add_assoc, value_real, smul_zero] at key
  have hv : (Dual.value : ℝ) ≤ -(2 * 8941643 / 1000000) := by
    have := (Rat.cast_le (K := ℝ)).2 Dual.value_le
    push_cast at this; exact this
  linarith

/-- The same statement with Mathlib notions only. -/
theorem two_point_method_limit (H : EuclideanSpace ℝ (Fin 3) → ℝ) (hc : Continuous H)
    (hpd : ∀ (n : ℕ) (y : Fin n → EuclideanSpace ℝ (Fin 3)) (c : Fin n → ℝ),
      0 ≤ ∑ i, ∑ j, c i * c j * H (y i - y j))
    (hV : ∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6) :
    -(H 0) / 2 ≤ -(8.941643 : ℝ) := by
  have := two_point_limit hpd hc hV
  norm_num at this ⊢
  linarith

#print axioms two_point_method_limit

end LJ
