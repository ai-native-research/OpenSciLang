import LJStability.Radial
import LJStability.Moments
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Sinc

/-! The mean of `cos ⟪x, ξ⟫` over a sphere in `ℝ³` is `sinc`. -/

open MeasureTheory Set Real
open scoped RealInnerProductSpace

namespace LJ

abbrev S2 := Metric.sphere (0 : E3) 1

/-- Surface measure on the unit sphere (total mass `4 π`). -/
noncomputable abbrev σ : Measure S2 := (volume : Measure E3).toSphere

lemma σ_univ : σ.real univ = 4 * π := by
  rw [Measure.toSphere_real_apply_univ]
  have hb : (volume : Measure E3).real (Metric.ball 0 1) = π * 4 / 3 := by
    simp [Measure.real, EuclideanSpace.volume_ball_fin_three]
    positivity
  rw [hb]; simp; ring

/-- Polar coordinates. -/
lemma polar (f : E3 → ℝ) (hf : Integrable f) :
    ∫ x, f x = ∫ ρ in Ioi (0:ℝ), ρ ^ 2 * ∫ ω : S2, f (ρ • (ω : E3)) ∂σ := by
  have hmp := (volume : Measure E3).measurePreserving_homeomorphUnitSphereProd
  have he := (homeomorphUnitSphereProd E3).measurableEmbedding
  let F : S2 × Ioi (0:ℝ) → ℝ := fun p => f ((p.2 : ℝ) • (p.1 : E3))
  have hF : ∀ x : ({(0)}ᶜ : Set E3), F (homeomorphUnitSphereProd E3 x) = f x := by
    intro x
    have hx : ‖(x : E3)‖ ≠ 0 := norm_ne_zero_iff.2 x.2
    simp only [F, homeomorphUnitSphereProd_apply_snd_coe, homeomorphUnitSphereProd_apply_fst_coe]
    rw [smul_smul, mul_inv_cancel₀ hx, one_smul]
  have hFi : Integrable F (σ.prod (Measure.volumeIoiPow 2)) := by
    have h1 : Integrable (F ∘ homeomorphUnitSphereProd E3) ((volume : Measure E3).comap (↑)) := by
      have : F ∘ homeomorphUnitSphereProd E3 = f ∘ ((↑) : ({(0)}ᶜ : Set E3) → E3) := funext hF
      rw [this, ← integrableOn_iff_comap_subtypeVal (measurableSet_singleton _).compl]
      exact hf.integrableOn
    have := (hmp.integrable_comp_emb he (g := F)).1 h1
    simpa using this
  calc ∫ x, f x = ∫ x : ({(0)}ᶜ : Set E3), f x ∂((volume : Measure E3).comap (↑)) := by
        rw [integral_subtype_comap (measurableSet_singleton _).compl f, restrict_compl_singleton]
    _ = ∫ p, F p ∂(σ.prod (Measure.volumeIoiPow 2)) := by
        simp_rw [← hF]
        have := hmp.integral_comp he F
        simpa using this
    _ = ∫ ρ : Ioi (0:ℝ), (∫ ω : S2, f ((ρ:ℝ) • (ω : E3)) ∂σ) ∂(Measure.volumeIoiPow 2) := by
        rw [integral_prod_symm _ hFi]
    _ = _ := by
        simp only [Measure.volumeIoiPow, ENNReal.ofReal]
        rw [integral_withDensity_eq_integral_smul
          ((measurable_subtype_coe.pow_const _).real_toNNReal),
          integral_subtype_comap measurableSet_Ioi fun a : ℝ =>
            Real.toNNReal (a ^ 2) • ∫ ω : S2, f (a • (ω : E3)) ∂σ]
        refine setIntegral_congr_fun measurableSet_Ioi fun x hx => ?_
        simp only [NNReal.smul_def, Real.coe_toNNReal _ (pow_nonneg (le_of_lt hx) _), smul_eq_mul]

/-- `∫_{S²} cos ⟪ρ ω, ξ⟫ dσ(ω)`. -/
noncomputable def sph (ξ : E3) (ρ : ℝ) : ℝ := ∫ ω : S2, cos ⟪ρ • (ω : E3), ξ⟫ ∂σ

lemma sph_continuous (ξ : E3) : Continuous (sph ξ) := by
  unfold sph
  refine continuous_of_dominated (bound := fun _ => 1) (fun ρ => ?_) (fun ρ => ?_)
    (integrable_const _) ?_
  · exact (by fun_prop : Continuous fun ω : S2 => cos ⟪ρ • (ω : E3), ξ⟫).aestronglyMeasurable
  · exact Filter.Eventually.of_forall fun ω => by simpa using abs_cos_le_one _
  · exact Filter.Eventually.of_forall fun ω => by fun_prop

lemma sph_le (ξ : E3) (ρ : ℝ) : |sph ξ ρ| ≤ 4 * π := by
  have := norm_integral_le_of_norm_le_const (μ := σ) (C := 1)
    (f := fun ω : S2 => cos ⟪ρ • (ω : E3), ξ⟫)
    (Filter.Eventually.of_forall fun ω => by simpa using abs_cos_le_one _)
  rw [one_mul, σ_univ] at this
  exact this

lemma exp_abs_int (n : ℕ) : IntegrableOn (fun k : ℝ => k ^ n * exp (-|k|)) (Ioi 0) := by
  refine (int_pow_exp n).congr_fun (fun k hk => ?_) measurableSet_Ioi
  simp only [abs_of_pos (show (0:ℝ) < k from hk)]

theorem sph_eq {ξ : E3} (hξ : ξ ≠ 0) {ρ : ℝ} (hρ : 0 < ρ) :
    sph ξ ρ = 4 * π * sinc (ρ * ‖ξ‖) := by
  have hn : 0 < ‖ξ‖ := norm_pos_iff.2 hξ
  -- difference of the two sides, times `ρ²`
  let φ : ℝ → ℝ := fun ρ => ρ ^ 2 * sph ξ ρ - 4 * π / ‖ξ‖ * (ρ * sin (‖ξ‖ * ρ))
  have hφ : Continuous φ := by
    have := sph_continuous ξ
    fun_prop
  let C : ℝ := 4 * π + 4 * π / ‖ξ‖
  have hC : 0 ≤ C := by positivity
  have hφb : ∀ ρ, 0 < ρ → |φ ρ| ≤ C * (ρ ^ 2 + ρ) := by
    intro ρ hρ
    have h1 := sph_le ξ ρ
    have h2 := abs_sin_le_one (‖ξ‖ * ρ)
    calc |φ ρ| ≤ |ρ ^ 2 * sph ξ ρ| + |4 * π / ‖ξ‖ * (ρ * sin (‖ξ‖ * ρ))| := abs_sub _ _
      _ = ρ ^ 2 * |sph ξ ρ| + 4 * π / ‖ξ‖ * (ρ * |sin (‖ξ‖ * ρ)|) := by
          rw [abs_mul, abs_mul, abs_mul, abs_of_pos hρ, abs_of_nonneg (sq_nonneg ρ),
            abs_of_pos (by positivity : 0 < 4 * π / ‖ξ‖)]
      _ ≤ ρ ^ 2 * (4 * π) + 4 * π / ‖ξ‖ * (ρ * 1) := by gcongr
      _ ≤ _ := by
          have : 0 ≤ 4 * π / ‖ξ‖ := by positivity
          simp only [C]; nlinarith [mul_nonneg this (sq_nonneg ρ), mul_pos pi_pos hρ]
  let W : ℝ → ℝ := fun ρ => φ ρ * exp (-|ρ|)
  have hW : Continuous W := by fun_prop
  have hWi : ∀ n : ℕ, IntegrableOn (fun k => k ^ n * W k) (Ioi 0) := by
    intro n
    have h1 : IntegrableOn (fun k : ℝ => C * (k ^ (n + 2) * exp (-|k|) + k ^ (n + 1) * exp (-|k|)))
        (Ioi 0) := ((exp_abs_int (n + 2)).add (exp_abs_int (n + 1))).const_mul C
    refine Integrable.mono' h1 (by fun_prop : Continuous fun k => k ^ n * W k).aestronglyMeasurable ?_
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with k hk
    have hk : 0 < k := hk
    simp only [W, norm_mul, norm_pow, Real.norm_eq_abs, abs_exp]
    rw [abs_of_pos hk]
    calc k ^ n * (|φ k| * exp (-k)) ≤ k ^ n * (C * (k ^ 2 + k) * exp (-k)) := by
          gcongr; exact hφb k hk
      _ = _ := by ring
  have h1 := radial_fourier W hW (by simpa using hWi 1) (hWi 2) hξ
  have hWE : Integrable (fun x : E3 => W ‖x‖) := by
    rw [integrable_fun_norm_addHaar (volume : Measure E3)]
    simpa using hWi 2
  have h2 := polar (fun x : E3 => W ‖x‖ * cos ⟪ξ, x⟫)
    (hWE.mul_bdd (c := 1) (by fun_prop : Continuous fun x : E3 => cos ⟪ξ, x⟫).aestronglyMeasurable
      (Filter.Eventually.of_forall fun _ => by simpa using abs_cos_le_one _))
  have h3 : ∀ ρ ∈ Ioi (0:ℝ), ρ ^ 2 * ∫ ω : S2, W ‖ρ • (ω : E3)‖ * cos ⟪ξ, ρ • (ω : E3)⟫ ∂σ
      = ρ ^ 2 * (W ρ * sph ξ ρ) := by
    intro ρ hρ
    have hρ : 0 < ρ := hρ
    have : ∀ ω : S2, ‖ρ • (ω : E3)‖ = ρ := fun ω => by
      rw [norm_smul, norm_eq_of_mem_sphere ω, mul_one, Real.norm_of_nonneg hρ.le]
    simp_rw [this, integral_const_mul, sph, real_inner_comm ξ]
  rw [setIntegral_congr_fun measurableSet_Ioi h3, h1] at h2
  have i1 : IntegrableOn (fun ρ => ρ ^ 2 * (W ρ * sph ξ ρ)) (Ioi 0) := by
    have h : IntegrableOn (fun ρ => ρ ^ 2 * W ρ * sph ξ ρ) (Ioi 0) :=
      (hWi 2).mul_bdd (c := 4 * π) (sph_continuous ξ).aestronglyMeasurable
        (Filter.Eventually.of_forall fun ρ => sph_le ξ ρ)
    exact h.congr_fun (fun ρ _ => by ring) measurableSet_Ioi
  have i2 : IntegrableOn (fun k => k * sin (‖ξ‖ * k) * W k) (Ioi 0) := by
    have h : IntegrableOn (fun k => k ^ 1 * W k * sin (‖ξ‖ * k)) (Ioi 0) :=
      (hWi 1).mul_bdd (c := 1)
        (by fun_prop : Continuous fun k => sin (‖ξ‖ * k)).aestronglyMeasurable
        (Filter.Eventually.of_forall fun ρ => by simpa using abs_sin_le_one _)
    exact h.congr_fun (fun ρ _ => by ring) measurableSet_Ioi
  have h4 : ∫ ρ in Ioi (0:ℝ), φ ρ ^ 2 * exp (-|ρ|) = 0 := by
    have : ∀ ρ, φ ρ ^ 2 * exp (-|ρ|)
        = ρ ^ 2 * (W ρ * sph ξ ρ) - 4 * π / ‖ξ‖ * (ρ * sin (‖ξ‖ * ρ) * W ρ) := by
      intro ρ; simp only [W, φ]; ring
    simp_rw [this]
    rw [integral_sub i1 (i2.const_mul _), integral_const_mul, ← h2, sub_self]
  have i3 : IntegrableOn (fun ρ => φ ρ ^ 2 * exp (-|ρ|)) (Ioi 0) := by
    refine (i1.sub (i2.const_mul (4 * π / ‖ξ‖))).congr_fun (fun ρ _ => ?_) measurableSet_Ioi
    simp only [W, φ, Pi.sub_apply]; ring
  have h5 := (integral_eq_zero_iff_of_nonneg (fun ρ => by positivity) i3).1 h4
  have h6 : EqOn (fun ρ => φ ρ ^ 2 * exp (-|ρ|)) (fun _ => 0) (Ioi 0) :=
    Measure.eqOn_open_of_ae_eq h5 isOpen_Ioi (by fun_prop) (by fun_prop)
  have h7 : φ ρ = 0 := by
    have := h6 (show ρ ∈ Ioi (0:ℝ) from hρ)
    simp only [mul_eq_zero, (exp_pos _).ne', or_false] at this
    exact pow_eq_zero_iff (two_ne_zero) |>.1 this
  rw [sinc_of_ne_zero (by positivity)]
  simp only [φ] at h7
  have h8 : ρ ^ 2 * sph ξ ρ = ρ ^ 2 * (4 * π * (sin (ρ * ‖ξ‖) / (ρ * ‖ξ‖))) := by
    rw [mul_comm ρ ‖ξ‖]
    have : ρ ^ 2 * (4 * π * (sin (‖ξ‖ * ρ) / (‖ξ‖ * ρ))) = 4 * π / ‖ξ‖ * (ρ * sin (‖ξ‖ * ρ)) := by
      field_simp
    rw [this]; linarith
  exact mul_left_cancel₀ (by positivity) h8

end LJ
