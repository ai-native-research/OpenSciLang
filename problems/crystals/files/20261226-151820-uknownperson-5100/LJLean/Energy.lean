import LJStability.Stability

/-!
# Lower bounds for the energy from a positive definite function and local corrections

This generalises `LJStability/Stability.lean` of H. Pérez-Sánchez (MIT License) from one fixed
certificate to an arbitrary coefficient list, scale `2`, and an additional pair function `G` whose
sum over all ordered pairs is at most `K N`.
-/

open MeasureTheory Set Real
open scoped RealInnerProductSpace

namespace LJ.Lower

/-- Radial weight `k² p(k) e^{-k}` for the coefficient list `p`. -/
noncomputable def W (p : List ℤ) (k : ℝ) : ℝ := ev (0 :: 0 :: p) k * exp (-k)

variable {p : List ℤ}

lemma W_continuous : Continuous (W p) := by
  unfold W; exact (ev_continuous _).mul (by fun_prop)

lemma W_nonneg (hp : ∀ k, 0 ≤ k → 0 ≤ ev p k) {k : ℝ} (hk : 0 ≤ k) : 0 ≤ W p k := by
  have h : ev (0 :: 0 :: p) k = k ^ 2 * ev p k := by simp; ring
  unfold W; rw [h]
  have := hp k hk
  positivity

lemma W_int (m : ℕ) : IntegrableOn (fun k => k ^ m * W p k) (Ioi 0) := by
  refine (int_list (0 :: 0 :: p) m (f := fun _ => 1) continuous_const (by simp)).congr_fun
    (fun k _ => ?_) measurableSet_Ioi
  simp only [W]; ring

noncomputable def H (p : List ℤ) (x : E3) : ℝ := ∫ ξ : E3, W p ‖ξ‖ * cos ⟪x, ξ⟫

lemma W_integrable : Integrable (fun ξ : E3 => W p ‖ξ‖) := by
  rw [integrable_fun_norm_addHaar (volume : Measure E3)]
  simpa using W_int (p := p) 2

lemma H_zero : H p 0 = 4 * π * orig (0 :: 0 :: p) 0 := by
  have h := integral_fun_norm_addHaar (volume : Measure E3) (W p)
  have hb : (volume : Measure E3).real (Metric.ball 0 1) = π * 4 / 3 := by
    simp [Measure.real, EuclideanSpace.volume_ball_fin_three]
    positivity
  have hm := orig_list (0 :: 0 :: p) 0
  simp only [H, inner_zero_left, cos_zero, mul_one]
  rw [h, hb]
  simp only [finrank_euclideanSpace, Fintype.card_fin, smul_eq_mul, nsmul_eq_mul]
  have : ∫ y in Ioi (0:ℝ), y ^ (3 - 1) * W p y = orig (0 :: 0 :: p) 0 := by
    rw [← hm]
    refine integral_congr_ae (Filter.Eventually.of_forall fun k => ?_)
    simp only [W]; ring
  rw [this]; push_cast; ring

/-- `H(x) (1 + |x|²)^m = 4 π T(|x|²)`. -/
lemma H_closed {x : E3} (hx : x ≠ 0) :
    H p x * (1 + ‖x‖ ^ 2) ^ (p.length + 3) = 4 * π * ev (sumG (0 :: 0 :: p) 0) (‖x‖ ^ 2) := by
  have hr : 0 < ‖x‖ := norm_pos_iff.2 hx
  have h := radial_fourier (W p) W_continuous (by simpa using W_int (p := p) 1) (W_int 2) hx
  rw [H, h]
  have hI : ∫ k in Ioi 0, k * sin (‖x‖ * k) * W p k
      = ∫ k in Ioi 0, k ^ (0 + 1) * ev (0 :: 0 :: p) k * exp (-k) * sin (‖x‖ * k) :=
    integral_congr_ae (Filter.Eventually.of_forall fun k => by simp only [W]; ring)
  have hs := sin_list ‖x‖ (0 :: 0 :: p) 0
  rw [← hI] at hs
  have e : 0 + (0 :: 0 :: p).length + 1 = p.length + 3 := by simp
  rw [e] at hs
  rw [mul_assoc, hs]; field_simp

lemma H_integrable (x : E3) : Integrable (fun ξ : E3 => W p ‖ξ‖ * cos ⟪x, ξ⟫) :=
  W_integrable.mul_bdd (c := 1)
    (by fun_prop : Continuous fun ξ : E3 => cos ⟪x, ξ⟫).aestronglyMeasurable
    (Filter.Eventually.of_forall fun _ => by simpa using abs_cos_le_one _)

lemma H_posdef (hp : ∀ k, 0 ≤ k → 0 ≤ ev p k) {N : ℕ} (y : Fin N → E3) :
    0 ≤ ∑ i, ∑ j, H p (y i - y j) := by
  have e : ∑ i, ∑ j, H p (y i - y j)
      = ∫ ξ : E3, W p ‖ξ‖ * ((∑ i, cos ⟪y i, ξ⟫) ^ 2 + (∑ i, sin ⟪y i, ξ⟫) ^ 2) := by
    simp only [H]
    have h1 : ∀ i, ∑ j, ∫ ξ : E3, W p ‖ξ‖ * cos ⟪y i - y j, ξ⟫
        = ∫ ξ : E3, ∑ j, W p ‖ξ‖ * cos ⟪y i - y j, ξ⟫ := fun i =>
      (integral_finsetSum _ fun j _ => H_integrable (y i - y j)).symm
    simp_rw [h1]
    rw [← integral_finsetSum _ fun i _ =>
      integrable_finsetSum _ fun j _ => H_integrable (y i - y j)]
    refine integral_congr_ae (Filter.Eventually.of_forall fun ξ => ?_)
    simp only [inner_sub_left, cos_sub, ← Finset.mul_sum, Finset.sum_add_distrib, sq,
      Finset.sum_mul_sum]
  rw [e]
  exact integral_nonneg fun ξ => mul_nonneg (W_nonneg hp (norm_nonneg _)) (by positivity)

/-- **Energy bound.** `hB` is the pair inequality in the variable `y = (r/2)²`. -/
theorem energy_bound (hp : ∀ k, 0 ≤ k → 0 ≤ ev p k) {den : ℝ} (hden : 0 < den) {G : ℝ → ℝ} {K : ℝ}
    {N : ℕ} (x : Fin N → E3) (hx : Function.Injective x)
    (hB : ∀ r : ℝ, 0 < r → ev (sumG (0 :: 0 :: p) 0) ((r / 2) ^ 2)
      ≤ den * (V r + G r) * (1 + (r / 2) ^ 2) ^ (p.length + 3))
    (hG : ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), G (dist (x i) (x j)) ≤ K * N) :
    -((orig (0 :: 0 :: p) 0 : ℝ) / (2 * den) + K / 2) * N
      ≤ ∑ i, ∑ j ∈ Finset.Ioi i, V (dist (x i) (x j)) := by
  set y : Fin N → E3 := fun i => (1 / 2 : ℝ) • x i with hy
  have hpair : ∀ i j, i ≠ j →
      H p (y i - y j) ≤ 4 * π * den * (V (dist (x i) (x j)) + G (dist (x i) (x j))) := by
    intro i j hij
    have hne : y i - y j ≠ 0 := by
      rw [hy, ← smul_sub]
      exact smul_ne_zero (by norm_num) (sub_ne_zero.2 (hx.ne hij))
    have hn : ‖y i - y j‖ = dist (x i) (x j) / 2 := by
      rw [hy, ← smul_sub, norm_smul, dist_eq_norm, Real.norm_of_nonneg (by norm_num)]
      ring
    have h1 := H_closed (p := p) hne
    have h2 := hB (dist (x i) (x j)) (dist_pos.2 (hx.ne hij))
    rw [hn] at h1
    have hP : 0 < (1 + (dist (x i) (x j) / 2) ^ 2) ^ (p.length + 3) := by positivity
    refine le_of_mul_le_mul_right ?_ hP
    rw [h1]
    calc _ ≤ 4 * π * (den * (V (dist (x i) (x j)) + G (dist (x i) (x j)))
          * (1 + (dist (x i) (x j) / 2) ^ 2) ^ (p.length + 3)) := by gcongr
      _ = _ := by ring
  have hdiag : ∑ i, ∑ j, H p (y i - y j)
      = N * H p 0 + ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), H p (y i - y j) := by
    have : ∀ i, ∑ j, H p (y i - y j)
        = H p 0 + ∑ j ∈ ({i}ᶜ : Finset (Fin N)), H p (y i - y j) := by
      intro i
      rw [← Finset.sum_add_sum_compl ({i} : Finset (Fin N))]; simp
    simp_rw [this, Finset.sum_add_distrib]; simp
  have hoff : ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), H p (y i - y j)
      ≤ ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)),
        4 * π * den * (V (dist (x i) (x j)) + G (dist (x i) (x j))) :=
    Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j hj =>
      hpair i j (by simpa [eq_comm] using hj)
  have hsym : ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), V (dist (x i) (x j))
      = 2 * ∑ i, ∑ j ∈ Finset.Ioi i, V (dist (x i) (x j)) := by
    have := (Finset.sum_sum_Ioi_add_eq_sum_sum_off_diag
      (fun i j => V (dist (x j) (x i)))).symm
    simp only [Finset.mul_sum]
    first | rw [← this] | rw [this] | skip
    refine Finset.sum_congr rfl fun i _ => ?_
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [dist_comm (x j) (x i)]; ring
  have hpos := H_posdef hp y
  rw [hdiag, H_zero] at hpos
  have hsplit : ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)),
        4 * π * den * (V (dist (x i) (x j)) + G (dist (x i) (x j)))
      = 4 * π * den * (2 * ∑ i, ∑ j ∈ Finset.Ioi i, V (dist (x i) (x j))
        + ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), G (dist (x i) (x j))) := by
    rw [← hsym, ← Finset.sum_add_distrib, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_add_distrib, Finset.mul_sum]
  rw [hsplit] at hoff
  set E := ∑ i, ∑ j ∈ Finset.Ioi i, V (dist (x i) (x j))
  set g := ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), G (dist (x i) (x j))
  have h1 : 0 ≤ 4 * π * den * (N * (orig (0 :: 0 :: p) 0 / den) + 2 * E + g) := by
    have e : 4 * π * den * (N * ((orig (0 :: 0 :: p) 0 : ℝ) / den) + 2 * E + g)
        = N * (4 * π * orig (0 :: 0 :: p) 0) + 4 * π * den * (2 * E + g) := by
      field_simp; ring
    rw [e]; linarith
  have h2 := nonneg_of_mul_nonneg_right h1 (by positivity)
  have e : (orig (0 :: 0 :: p) 0 : ℝ) / (2 * den) = orig (0 :: 0 :: p) 0 / den / 2 := by
    field_simp
  rw [e]; linarith

end LJ.Lower
