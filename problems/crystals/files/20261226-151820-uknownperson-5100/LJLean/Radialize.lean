import LJLean.PosDef

/-! Radial averages, and the two families of inequalities satisfied by positive definite
functions. -/

open MeasureTheory Set Real
open scoped RealInnerProductSpace

namespace LJ

/-- Mean over the sphere of radius `ρ`. -/
noncomputable def avg (f : E3 → ℝ) (ρ : ℝ) : ℝ := (4 * π)⁻¹ * ∫ ω : S2, f (ρ • (ω : E3)) ∂σ

lemma avg_zero (f : E3 → ℝ) : avg f 0 = f 0 := by
  have h : ∫ _ : S2, f 0 ∂σ = 4 * π * f 0 := by rw [integral_const, σ_univ, smul_eq_mul]
  simp only [avg, zero_smul, h]
  field_simp

lemma avg_int {f : E3 → ℝ} (hf : Continuous f) (ρ : ℝ) :
    Integrable (fun ω : S2 => f (ρ • (ω : E3))) σ :=
  (by fun_prop : Continuous fun ω : S2 => f (ρ • (ω : E3))).integrable_of_hasCompactSupport
    (HasCompactSupport.of_compactSpace _)

lemma avg_mono {f : E3 → ℝ} (hf : Continuous f) {ρ C : ℝ}
    (h : ∀ ω : S2, f (ρ • (ω : E3)) ≤ C) : avg f ρ ≤ C := by
  have h1 : ∫ ω : S2, f (ρ • (ω : E3)) ∂σ ≤ ∫ _ : S2, C ∂σ :=
    integral_mono (avg_int hf ρ) (integrable_const _) h
  rw [integral_const, σ_univ, smul_eq_mul] at h1
  calc avg f ρ ≤ (4 * π)⁻¹ * (4 * π * C) := by unfold avg; gcongr
    _ = C := by field_simp

lemma avg_abs {f : E3 → ℝ} {C : ℝ} (h : ∀ x, |f x| ≤ C) (ρ : ℝ) :
    |avg f ρ| ≤ C := by
  have h1 := norm_integral_le_of_norm_le_const (μ := σ) (C := C) (f := fun ω : S2 => f (ρ • (ω : E3)))
    (Filter.Eventually.of_forall fun ω => h _)
  rw [σ_univ, Real.norm_eq_abs] at h1
  rw [avg, abs_mul, abs_of_pos (by positivity : 0 < (4 * π)⁻¹)]
  calc _ ≤ (4 * π)⁻¹ * (C * (4 * π)) := by gcongr
    _ = C := by field_simp

lemma avg_continuous {f : E3 → ℝ} (hf : Continuous f) {C : ℝ} (h : ∀ x, |f x| ≤ C) :
    Continuous (avg f) := by
  unfold avg
  refine continuous_const.mul ?_
  exact continuous_of_dominated (bound := fun _ => C)
    (fun ρ => (by fun_prop : Continuous fun ω : S2 => f (ρ • (ω : E3))).aestronglyMeasurable)
    (fun ρ => Filter.Eventually.of_forall fun ω => h _) (integrable_const _)
    (Filter.Eventually.of_forall fun ω => by fun_prop)

/-- Pairing of the radial average with a weight. -/
noncomputable def T (f : E3 → ℝ) (m : ℝ → ℝ) : ℝ := ∫ ρ in Ioi (0:ℝ), m ρ * avg f ρ

lemma avg_tendsto {F : ℝ → E3 → ℝ} {f : E3 → ℝ} {C : ℝ}
    (hF : ∀ᶠ c in Filter.atTop, Continuous (F c) ∧ ∀ x, |F c x| ≤ C)
    (h : ∀ x, Filter.Tendsto (fun c => F c x) Filter.atTop (nhds (f x))) (ρ : ℝ) :
    Filter.Tendsto (fun c => avg (F c) ρ) Filter.atTop (nhds (avg f ρ)) := by
  unfold avg
  refine Filter.Tendsto.const_mul _ ?_
  refine tendsto_integral_filter_of_dominated_convergence (fun _ => C) ?_ ?_ (integrable_const _) ?_
  · filter_upwards [hF] with c hc
    have := hc.1
    exact (by fun_prop : Continuous fun ω : S2 => F c (ρ • (ω : E3))).aestronglyMeasurable
  · filter_upwards [hF] with c hc
    exact Filter.Eventually.of_forall fun ω => hc.2 _
  · exact Filter.Eventually.of_forall fun ω => h _

lemma T_tendsto {F : ℝ → E3 → ℝ} {f : E3 → ℝ} {C : ℝ}
    (hF : ∀ᶠ c in Filter.atTop, Continuous (F c) ∧ ∀ x, |F c x| ≤ C)
    (h : ∀ x, Filter.Tendsto (fun c => F c x) Filter.atTop (nhds (f x))) {m : ℝ → ℝ}
    (hm : IntegrableOn m (Ioi 0)) :
    Filter.Tendsto (fun c => T (F c) m) Filter.atTop (nhds (T f m)) := by
  unfold T
  refine tendsto_integral_filter_of_dominated_convergence (fun ρ => ‖m ρ‖ * C) ?_ ?_
    (hm.norm.mul_const C) ?_
  · filter_upwards [hF] with c hc
    exact hm.aestronglyMeasurable.mul (avg_continuous hc.1 hc.2).aestronglyMeasurable
  · filter_upwards [hF] with c hc
    refine Filter.Eventually.of_forall fun ρ => ?_
    rw [norm_mul]; gcongr; exact avg_abs hc.2 ρ
  · exact Filter.Eventually.of_forall fun ρ => (avg_tendsto hF h ρ).const_mul _

/-! ### Transforms of nonnegative densities -/

lemma ae_ne_zero : ∀ᵐ w : E3, w ≠ 0 := by simp [ae_iff, measure_singleton]

/-- `∫ g(w) cos(2π⟪v, w⟫) dw`. -/
noncomputable def tr (g : E3 → ℝ) (v : E3) : ℝ := ∫ w, g w * cos (2 * π * ⟪v, w⟫)

lemma tr_continuous {g : E3 → ℝ} (hg : Integrable g) : Continuous (tr g) := by
  unfold tr
  refine continuous_of_dominated (bound := fun w => ‖g w‖) (fun v => ?_) (fun v => ?_) hg.norm ?_
  · exact hg.aestronglyMeasurable.mul
      (by fun_prop : Continuous fun w : E3 => cos (2 * π * ⟪v, w⟫)).aestronglyMeasurable
  · refine Filter.Eventually.of_forall fun w => ?_
    rw [norm_mul]
    exact mul_le_of_le_one_right (norm_nonneg _) (by simpa using abs_cos_le_one _)
  · exact Filter.Eventually.of_forall fun w => by fun_prop

lemma tr_zero (g : E3 → ℝ) : tr g 0 = ∫ w, g w := by simp [tr]

lemma tr_abs {g : E3 → ℝ} (hg : Integrable g) (h0 : ∀ w, 0 ≤ g w) (v : E3) :
    |tr g v| ≤ tr g 0 := by
  rw [tr_zero]
  refine norm_integral_le_of_norm_le (f := fun w => g w * cos (2 * π * ⟪v, w⟫)) hg (Filter.Eventually.of_forall fun w => ?_)
  rw [norm_mul, Real.norm_of_nonneg (h0 w)]
  exact mul_le_of_le_one_right (h0 w) (by simpa using abs_cos_le_one _)

lemma avg_tr {g : E3 → ℝ} (hg : Integrable g) {ρ : ℝ} (hρ : 0 ≤ ρ) :
    avg (tr g) ρ = ∫ w, g w * sinc (ρ * (2 * π * ‖w‖)) := by
  rcases hρ.eq_or_lt with rfl | hρ
  · rw [avg_zero, tr_zero]; simp
  have hint : Integrable (Function.uncurry fun (ω : S2) (w : E3) =>
      g w * cos (2 * π * ⟪ρ • (ω : E3), w⟫)) (σ.prod volume) := by
    have h1 : Integrable (fun p : S2 × E3 => g p.2) (σ.prod volume) := hg.comp_snd σ
    refine h1.mul_bdd (c := 1) ?_ (Filter.Eventually.of_forall fun p => by
      simpa using abs_cos_le_one _)
    exact (by fun_prop : Continuous fun p : S2 × E3 =>
      cos (2 * π * ⟪ρ • (p.1 : E3), p.2⟫)).aestronglyMeasurable
  unfold avg tr
  rw [integral_integral_swap hint, ← integral_const_mul]
  refine integral_congr_ae ?_
  filter_upwards [ae_ne_zero] with w hw
  rw [integral_const_mul]
  have h2 : ∫ ω : S2, cos (2 * π * ⟪ρ • (ω : E3), w⟫) ∂σ = sph ((2 * π) • w) ρ := by
    unfold sph; congr 1; ext ω; rw [inner_smul_right (𝕜 := ℝ)]
  rw [h2, sph_eq (smul_ne_zero (by positivity) hw) hρ, norm_smul, Real.norm_of_nonneg (by positivity)]
  field_simp

lemma T_tr {g : E3 → ℝ} (hg : Integrable g) {m : ℝ → ℝ} (hm : IntegrableOn m (Ioi 0)) :
    T (tr g) m = ∫ w, g w * ∫ ρ in Ioi (0:ℝ), m ρ * sinc (ρ * (2 * π * ‖w‖)) := by
  have h1 : T (tr g) m = ∫ ρ in Ioi (0:ℝ), ∫ w, m ρ * (g w * sinc (ρ * (2 * π * ‖w‖))) := by
    unfold T
    refine setIntegral_congr_fun measurableSet_Ioi fun ρ hρ => ?_
    rw [avg_tr hg (le_of_lt hρ), integral_const_mul]
  have hint : Integrable (Function.uncurry fun (ρ : ℝ) (w : E3) =>
      m ρ * (g w * sinc (ρ * (2 * π * ‖w‖)))) ((volume.restrict (Ioi 0)).prod volume) := by
    have h1 : Integrable (fun p : ℝ × E3 => m p.1 * g p.2 * sinc (p.1 * (2 * π * ‖p.2‖)))
        ((volume.restrict (Ioi 0)).prod volume) := by
      refine (Integrable.mul_prod hm hg).mul_bdd (c := 1) ?_
        (Filter.Eventually.of_forall fun p => abs_sinc_le_one _)
      exact (continuous_sinc.comp (by fun_prop : Continuous fun p : ℝ × E3 =>
        p.1 * (2 * π * ‖p.2‖))).aestronglyMeasurable
    refine h1.congr (Filter.Eventually.of_forall fun p => ?_)
    simp only [Function.uncurry]; ring
  rw [h1, integral_integral_swap hint]
  congr 1; ext w
  rw [← integral_const_mul]
  congr 1; ext ρ; ring

/-! ### The two weights -/

/-- `ρ² e^{-δρ}`. -/
noncomputable def mE (δ ρ : ℝ) : ℝ := ρ ^ 2 * exp (-(δ * ρ))

lemma mE_int {δ : ℝ} (hδ : 0 < δ) : IntegrableOn (mE δ) (Ioi 0) := by
  have h := (integrableOn_Ioi_comp_mul_left_iff (fun k : ℝ => k ^ 2 * exp (-k)) 0 hδ).2
    (by simpa using int_pow_exp 2)
  have h2 : IntegrableOn (fun ρ => (δ ^ 2)⁻¹ * ((δ * ρ) ^ 2 * exp (-(δ * ρ)))) (Ioi 0) :=
    Integrable.const_mul h _
  refine h2.congr_fun (fun ρ _ => ?_) measurableSet_Ioi
  simp only [mE]; field_simp

lemma mE_sinc {δ k : ℝ} (hδ : 0 < δ) (hk : 0 < k) :
    0 ≤ ∫ ρ in Ioi (0:ℝ), mE δ ρ * sinc (ρ * k) := by
  have h1 : ∫ ρ in Ioi (0:ℝ), mE δ ρ * sinc (ρ * k)
      = ∫ ρ in Ioi (0:ℝ), (k * δ)⁻¹ * ((δ * ρ) ^ 1 * exp (-(δ * ρ)) * sin (k / δ * (δ * ρ))) := by
    refine setIntegral_congr_fun measurableSet_Ioi fun ρ hρ => ?_
    have hρ : 0 < ρ := hρ
    simp only [mE]
    rw [sinc_of_ne_zero (by positivity), show k / δ * (δ * ρ) = ρ * k by field_simp]
    field_simp
  rw [h1, integral_const_mul,
    integral_comp_mul_left_Ioi (fun s => s ^ 1 * exp (-s) * sin (k / δ * s)) 0 hδ, mul_zero]
  have h2 : 0 ≤ Js (k / δ) 1 := by
    have h := (closed (k / δ) 1).2
    simp [SC, fact, add, smul] at h
    have hp : (0:ℝ) < (1 + (k / δ) ^ 2) ^ (1 + 1) := by positivity
    have : 0 ≤ Js (k / δ) 1 * (1 + (k / δ) ^ 2) ^ (1 + 1) := by
      rw [h]; positivity
    exact nonneg_of_mul_nonneg_left this hp
  unfold Js at h2
  exact mul_nonneg (by positivity) (smul_nonneg (by positivity) h2)

/-- `ρ²` on `(0, 6]`. -/
noncomputable def m6 (ρ : ℝ) : ℝ := (Iic (6:ℝ)).indicator (fun ρ => ρ ^ 2) ρ

lemma m6_eq (f : ℝ → ℝ) : ∫ ρ in Ioi (0:ℝ), m6 ρ * f ρ = ∫ ρ in (0:ℝ)..6, ρ ^ 2 * f ρ := by
  rw [intervalIntegral.integral_of_le (by norm_num), ← Ioi_inter_Iic, inter_comm,
    ← Measure.restrict_restrict measurableSet_Iic, ← integral_indicator measurableSet_Iic]
  congr 1; ext ρ
  by_cases h : ρ ∈ Iic (6:ℝ) <;> simp only [m6, indicator, h, ite_true, ite_false, zero_mul]

lemma m6_int : IntegrableOn m6 (Ioi 0) := by
  unfold m6 IntegrableOn
  rw [integrable_indicator_iff measurableSet_Iic, IntegrableOn, Measure.restrict_restrict
    measurableSet_Iic, inter_comm, Ioi_inter_Iic]
  exact ((by fun_prop : Continuous fun ρ : ℝ => ρ ^ 2).integrableOn_Icc).mono_set Ioc_subset_Icc_self

lemma m6_sinc {k : ℝ} (hk : 0 < k) :
    ∫ ρ in Ioi (0:ℝ), m6 ρ * sinc (ρ * k) = (sin (6 * k) - 6 * k * cos (6 * k)) / k ^ 3 := by
  rw [m6_eq]
  have h1 : ∫ ρ in (0:ℝ)..6, ρ ^ 2 * sinc (ρ * k) = ∫ ρ in (0:ℝ)..6, ρ * sin (ρ * k) / k := by
    refine intervalIntegral.integral_congr fun ρ _ => ?_
    by_cases h : ρ = 0
    · simp [h]
    · rw [sinc_of_ne_zero (by positivity)]; field_simp
  rw [h1]
  have hd : ∀ ρ ∈ uIcc (0:ℝ) 6, HasDerivAt
      (fun ρ => (sin (ρ * k) - ρ * k * cos (ρ * k)) / k ^ 3) (ρ * sin (ρ * k) / k) ρ := by
    intro ρ _
    have e : HasDerivAt (fun ρ : ℝ => ρ * k) k ρ := by simpa using (hasDerivAt_id ρ).mul_const k
    convert (e.sin.sub (e.mul e.cos)).div_const (k ^ 3) using 1
    field_simp; ring
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd
    ((by fun_prop : Continuous fun ρ : ℝ => ρ * sin (ρ * k) / k).intervalIntegrable _ _)]
  simp

end LJ
