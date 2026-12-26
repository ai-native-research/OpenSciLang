import LJLean.Sphere
import Mathlib.Probability.Independence.Basic
import Mathlib.Analysis.Fourier.Inversion

/-! Positive definite functions on `ℝ³`: integral form and Fourier transform. -/

open MeasureTheory Set Real
open scoped RealInnerProductSpace

namespace LJ

/-- Positive definite function: all matrices `(H (yᵢ - yⱼ))` have nonnegative quadratic form. -/
def IsPD (H : E3 → ℝ) : Prop :=
  ∀ (n : ℕ) (y : Fin n → E3) (c : Fin n → ℝ), 0 ≤ ∑ i, ∑ j, c i * c j * H (y i - y j)

/-- A bounded measurable kernel that is nonnegative on all finite samples has nonnegative
double integral: take the expectation over `n` independent samples and let `n → ∞`. -/
lemma double_integral_nonneg {X : Type*} [MeasurableSpace X] (P : Measure X)
    [IsProbabilityMeasure P] (K : X → X → ℝ) (hK : Measurable (Function.uncurry K)) {C : ℝ}
    (hC : ∀ x y, |K x y| ≤ C) (h : ∀ (n : ℕ) (x : Fin n → X), 0 ≤ ∑ i, ∑ j, K (x i) (x j)) :
    0 ≤ ∫ x, ∫ y, K x y ∂P ∂P := by
  set J := ∫ x, ∫ y, K x y ∂P ∂P with hJ
  set d := ∫ x, K x x ∂P with hd
  have key : ∀ n : ℕ, 0 ≤ (n:ℝ) * d + (n * n - n) * J := by
    intro n
    let Pn : Measure (Fin n → X) := Measure.pi fun _ => P
    have hint : ∀ i j : Fin n, Integrable (fun x : Fin n → X => K (x i) (x j)) Pn := by
      intro i j
      have hm : Measurable fun x : Fin n → X => K (x i) (x j) :=
        hK.comp (f := fun x : Fin n → X => (x i, x j))
          ((measurable_pi_apply i).prodMk (measurable_pi_apply j))
      exact Integrable.of_bound (C := C) hm.aestronglyMeasurable
        (Filter.Eventually.of_forall fun x => hC _ _)
    have h1 : 0 ≤ ∫ x, ∑ i, ∑ j, K (x i) (x j) ∂Pn := integral_nonneg fun x => h n x
    rw [integral_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => hint i j] at h1
    simp_rw [integral_finsetSum _ fun j _ => hint _ j] at h1
    have hii : ∀ i : Fin n, ∫ x, K (x i) (x i) ∂Pn = d := by
      intro i
      have hm := measurePreserving_eval (fun _ : Fin n => P) i
      have hKm : AEStronglyMeasurable (fun x => K x x) (Measure.map (Function.eval i) Pn) :=
        (hK.comp (measurable_id.prodMk measurable_id)).aestronglyMeasurable
      have := integral_map (μ := Pn) (f := fun x => K x x) (φ := Function.eval i)
        (measurable_pi_apply i).aemeasurable hKm
      rw [hm.map_eq] at this
      exact this.symm
    have hij : ∀ i j : Fin n, i ≠ j → ∫ x, K (x i) (x j) ∂Pn = J := by
      intro i j hne
      have hind := (ProbabilityTheory.iIndepFun_pi (μ := fun _ : Fin n => P)
        (X := fun _ x => x) (fun _ => aemeasurable_id)).indepFun hne
      have hmap := (ProbabilityTheory.indepFun_iff_map_prod_eq_prod_map_map
        (measurable_pi_apply i).aemeasurable (measurable_pi_apply j).aemeasurable).1 hind
      have e1 := (measurePreserving_eval (fun _ : Fin n => P) i).map_eq
      have e2 := (measurePreserving_eval (fun _ : Fin n => P) j).map_eq
      have hKi : Integrable (Function.uncurry K) (P.prod P) :=
        Integrable.of_bound (C := C) hK.aestronglyMeasurable
          (Filter.Eventually.of_forall fun x => hC _ _)
      have h3 := integral_map ((measurable_pi_apply i).prodMk (measurable_pi_apply j)).aemeasurable
        (μ := Pn) (f := Function.uncurry K) hK.aestronglyMeasurable
      have h4 : Measure.map (fun x : Fin n → X => (x i, x j)) Pn = P.prod P := by
        refine hmap.trans ?_
        congr 1
      rw [h4, integral_prod _ hKi] at h3
      exact h3.symm
    have h2 : ∑ i : Fin n, ∑ j : Fin n, ∫ x, K (x i) (x j) ∂Pn
        = (n:ℝ) * d + (n * n - n) * J := by
      have : ∀ i : Fin n, ∑ j : Fin n, ∫ x, K (x i) (x j) ∂Pn = d + (n - 1) * J := by
        intro i
        rw [← Finset.add_sum_erase _ _ (Finset.mem_univ i), hii,
          Finset.sum_congr rfl fun j hj => hij i j (Finset.ne_of_mem_erase hj).symm]
        have hn : 1 ≤ n := by have := i.2; omega
        simp [Finset.card_erase_of_mem, Nat.cast_sub hn]
      simp_rw [this]; simp; ring
    linarith
  by_contra hneg
  push Not at hneg
  obtain ⟨n, hn⟩ := exists_nat_gt (d / -J + 1)
  have h0 : 0 < -J := by linarith
  have h1 := key (n + 1)
  push_cast at h1
  have h2 : 0 ≤ d + n * J := by
    have : 0 ≤ ((n:ℝ) + 1) * (d + n * J) := by nlinarith
    exact nonneg_of_mul_nonneg_right this (by positivity)
  have h3 : d / -J < n := by linarith
  rw [div_lt_iff₀ h0] at h3
  linarith

namespace IsPD

variable {H : E3 → ℝ}

/-- Even part. -/
noncomputable def ev (H : E3 → ℝ) (x : E3) : ℝ := (H x + H (-x)) / 2

lemma ev_pd (h : IsPD H) : IsPD (ev H) := by
  intro n y c
  have h1 := h n y c
  have h2 := h n (fun i => -y i) c
  have : ∑ i, ∑ j, c i * c j * ev H (y i - y j)
      = (∑ i, ∑ j, c i * c j * H (y i - y j) + ∑ i, ∑ j, c i * c j * H (-y i - -y j)) / 2 := by
    rw [← Finset.sum_add_distrib, Finset.sum_div]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_add_distrib, Finset.sum_div]
    refine Finset.sum_congr rfl fun j _ => ?_
    have e : -(y i - y j) = -y i - -y j := by abel
    rw [ev, e]; ring
  rw [this]; linarith

lemma ev_neg (x : E3) : ev H (-x) = ev H x := by simp [ev]; ring

lemma ev_zero : ev H 0 = H 0 := by simp [ev]

lemma zero_nonneg (h : IsPD H) : 0 ≤ H 0 := by
  simpa using h 1 (fun _ => 0) (fun _ => 1)

lemma abs_le (h : IsPD H) (he : ∀ x, H (-x) = H x) (x : E3) : |H x| ≤ H 0 := by
  have h1 := h 2 ![x, 0] ![1, 1]
  have h2 := h 2 ![x, 0] ![1, -1]
  simp [Fin.sum_univ_two, he] at h1 h2
  exact _root_.abs_le.2 ⟨by linarith, by linarith⟩

end IsPD

/-! ### Fourier transform with a Gaussian factor -/

lemma gauss_int {a : ℝ} (ha : 0 < a) : Integrable fun x : E3 => exp (-a * ‖x‖ ^ 2) := by
  have := (GaussianFourier.integrable_cexp_neg_mul_sq_norm_add (V := E3) (b := (a : ℂ))
    (by simpa using ha) 0 0).re
  refine this.congr (Filter.Eventually.of_forall fun x => ?_)
  simp only [zero_mul, add_zero]
  change (Complex.exp (-(a:ℂ) * (‖x‖:ℂ) ^ 2)).re = _
  rw [show -(a:ℂ) * (‖x‖:ℂ) ^ 2 = ((-a * ‖x‖ ^ 2 : ℝ) : ℂ) by push_cast; ring, Complex.exp_ofReal_re]

lemma gauss_pos {a : ℝ} (ha : 0 < a) : 0 < ∫ x : E3, exp (-a * ‖x‖ ^ 2) := by
  rw [GaussianFourier.integral_rexp_neg_mul_sq_norm ha]; positivity

/-- Weighted form of `double_integral_nonneg` for a Gaussian weight. -/
lemma gauss_double {K : E3 → E3 → ℝ} (hK : Measurable (Function.uncurry K)) {C : ℝ}
    (hC : ∀ x y, |K x y| ≤ C) (h : ∀ (n : ℕ) (x : Fin n → E3), 0 ≤ ∑ i, ∑ j, K (x i) (x j))
    {a : ℝ} (ha : 0 < a) :
    0 ≤ ∫ x, ∫ y, K x y * (exp (-a * ‖x‖ ^ 2) * exp (-a * ‖y‖ ^ 2)) := by
  set z := ∫ x : E3, exp (-a * ‖x‖ ^ 2) with hz
  have hz0 : 0 < z := gauss_pos ha
  have hm : Measurable fun x : E3 => Real.toNNReal (exp (-a * ‖x‖ ^ 2) / z) :=
    (by fun_prop : Continuous fun x : E3 => exp (-a * ‖x‖ ^ 2) / z).measurable.real_toNNReal
  let P : Measure E3 := volume.withDensity fun x => (Real.toNNReal (exp (-a * ‖x‖ ^ 2) / z) : ENNReal)
  have hP : IsProbabilityMeasure P := by
    refine ⟨?_⟩
    rw [withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ]
    have := ofReal_integral_eq_lintegral_ofReal ((gauss_int ha).div_const z)
      (Filter.Eventually.of_forall fun x => by positivity)
    rw [integral_div, ← hz, div_self hz0.ne', ENNReal.ofReal_one] at this
    exact this.symm
  have h1 := double_integral_nonneg P K hK hC h
  have e : ∀ F : E3 → ℝ, ∫ x, F x ∂P = z⁻¹ * ∫ x, F x * exp (-a * ‖x‖ ^ 2) := by
    intro F
    rw [integral_withDensity_eq_integral_smul hm, ← integral_const_mul]
    refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
    simp only [NNReal.smul_def, Real.coe_toNNReal _ (by positivity : 0 ≤ exp (-a * ‖x‖ ^ 2) / z),
      smul_eq_mul]
    ring
  simp_rw [e] at h1
  have h2 : ∀ x, (z⁻¹ * ∫ y, K x y * exp (-a * ‖y‖ ^ 2)) * exp (-a * ‖x‖ ^ 2)
      = z⁻¹ * ∫ y, K x y * (exp (-a * ‖x‖ ^ 2) * exp (-a * ‖y‖ ^ 2)) := by
    intro x
    rw [mul_assoc, ← integral_mul_const]
    congr 2; ext y; ring
  simp_rw [h2] at h1
  rw [integral_const_mul, ← mul_assoc] at h1
  exact nonneg_of_mul_nonneg_right h1 (by positivity)

/-- The Fourier transform of `H(x) e^{-ε|x|²}` is nonnegative. -/
theorem IsPD.fourier_nonneg {H : E3 → ℝ} (h : IsPD H) (hc : Continuous H)
    (he : ∀ x, H (-x) = H x) {ε : ℝ} (hε : 0 < ε) (w : E3) :
    0 ≤ ∫ x, H x * exp (-ε * ‖x‖ ^ 2) * cos ⟪x, w⟫ := by
  let G : E3 → ℝ := fun x => H x * cos ⟪x, w⟫
  have hG : Continuous G := by fun_prop
  have hGb : ∀ x, |G x| ≤ H 0 := fun x => by
    rw [abs_mul]
    calc |H x| * |cos ⟪x, w⟫| ≤ H 0 * 1 :=
          mul_le_mul (h.abs_le he x) (abs_cos_le_one _) (abs_nonneg _) h.zero_nonneg
      _ = _ := mul_one _
  have h1 := gauss_double (K := fun x y => G (x - y))
    (by fun_prop : Continuous (Function.uncurry fun x y => G (x - y))).measurable
    (fun x y => hGb _) (fun n x => by
      have h1 := h n x fun i => cos ⟪x i, w⟫
      have h2 := h n x fun i => sin ⟪x i, w⟫
      have : ∑ i, ∑ j, G (x i - x j) = ∑ i, ∑ j, cos ⟪x i, w⟫ * cos ⟪x j, w⟫ * H (x i - x j)
          + ∑ i, ∑ j, sin ⟪x i, w⟫ * sin ⟪x j, w⟫ * H (x i - x j) := by
        rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun j _ => ?_
        simp only [G, inner_sub_left, cos_sub]; ring
      rw [this]; linarith) (a := 2 * ε) (by positivity)
  have ha : 0 < 2 * ε := by positivity
  have hint : Integrable (Function.uncurry fun x y : E3 =>
      G (x - y) * (exp (-(2 * ε) * ‖x‖ ^ 2) * exp (-(2 * ε) * ‖y‖ ^ 2))) (volume.prod volume) :=
    ((gauss_int ha).mul_prod (gauss_int ha)).bdd_mul (c := H 0)
      (by fun_prop : Continuous fun p : E3 × E3 => G (p.1 - p.2)).aestronglyMeasurable
      (Filter.Eventually.of_forall fun p => hGb _)
  rw [integral_integral_swap hint] at h1
  have e1 : ∀ y : E3, ∫ x, G (x - y) * (exp (-(2 * ε) * ‖x‖ ^ 2) * exp (-(2 * ε) * ‖y‖ ^ 2))
      = ∫ u, G u * (exp (-(2 * ε) * ‖u + y‖ ^ 2) * exp (-(2 * ε) * ‖y‖ ^ 2)) := by
    intro y
    rw [← integral_add_right_eq_self _ y]
    simp
  simp_rw [e1] at h1
  have hq : ∀ u y : E3, exp (-(2 * ε) * ‖u + y‖ ^ 2) * exp (-(2 * ε) * ‖y‖ ^ 2)
      = exp (-ε * ‖u‖ ^ 2) * exp (-(4 * ε) * ‖y + (1 / 2 : ℝ) • u‖ ^ 2) := by
    intro u y
    rw [← exp_add, ← exp_add]; congr 1
    rw [norm_add_sq_real, norm_add_sq_real, norm_smul, inner_smul_right, real_inner_comm u y]
    norm_num; ring
  simp_rw [hq] at h1
  have hint2 : Integrable (Function.uncurry fun y u : E3 =>
      G u * (exp (-ε * ‖u‖ ^ 2) * exp (-(4 * ε) * ‖y + (1 / 2 : ℝ) • u‖ ^ 2)))
      (volume.prod volume) := by
    have hm : Continuous (Function.uncurry fun y u : E3 =>
      G u * (exp (-ε * ‖u‖ ^ 2) * exp (-(4 * ε) * ‖y + (1 / 2 : ℝ) • u‖ ^ 2))) := by fun_prop
    rw [integrable_prod_iff' hm.aestronglyMeasurable]
    have h4 : 0 < 4 * ε := by positivity
    refine ⟨Filter.Eventually.of_forall fun u => ?_, ?_⟩
    · exact (((gauss_int h4).comp_add_right ((1 / 2 : ℝ) • u)).const_mul
        (exp (-ε * ‖u‖ ^ 2))).const_mul (G u)
    · have : ∀ u : E3, ∫ y : E3, ‖G u * (exp (-ε * ‖u‖ ^ 2) *
          exp (-(4 * ε) * ‖y + (1 / 2 : ℝ) • u‖ ^ 2))‖
          = |G u| * exp (-ε * ‖u‖ ^ 2) * ∫ y : E3, exp (-(4 * ε) * ‖y‖ ^ 2) := by
        intro u
        rw [← integral_add_right_eq_self (fun y : E3 => exp (-(4 * ε) * ‖y‖ ^ 2)) ((1 / 2 : ℝ) • u),
          ← integral_const_mul]
        congr 1; ext y
        rw [Real.norm_eq_abs, abs_mul, abs_of_pos (by positivity :
          0 < exp (-ε * ‖u‖ ^ 2) * exp (-(4 * ε) * ‖y + (1 / 2 : ℝ) • u‖ ^ 2))]; ring
      simp only [Function.uncurry]
      simp_rw [this]
      refine Integrable.mul_const ?_ _
      exact (gauss_int hε).bdd_mul (c := H 0) hG.abs.aestronglyMeasurable
        (Filter.Eventually.of_forall fun u => by simpa using hGb u)
  rw [integral_integral_swap hint2] at h1
  have e2 : ∀ u : E3, ∫ y : E3, G u * (exp (-ε * ‖u‖ ^ 2) *
      exp (-(4 * ε) * ‖y + (1 / 2 : ℝ) • u‖ ^ 2))
      = H u * exp (-ε * ‖u‖ ^ 2) * cos ⟪u, w⟫ * ∫ y : E3, exp (-(4 * ε) * ‖y‖ ^ 2) := by
    intro u
    rw [← integral_add_right_eq_self (fun y : E3 => exp (-(4 * ε) * ‖y‖ ^ 2)) ((1 / 2 : ℝ) • u),
      ← integral_const_mul]
    congr 1; ext y; simp only [G]; ring
  simp_rw [e2] at h1
  rw [integral_mul_const] at h1
  exact nonneg_of_mul_nonneg_left h1 (gauss_pos (by positivity))

open scoped FourierTransform in
/-- An even continuous integrable real function is a limit of transforms of the measures
`e^{-|w|²/c} f̂(w) dw`. -/
theorem approx {f : E3 → ℝ} (hf : Integrable f) (hc : Continuous f) (he : ∀ x, f (-x) = f x)
    (v : E3) :
    Filter.Tendsto (fun c : ℝ => ∫ w, exp (-c⁻¹ * ‖w‖ ^ 2) * (∫ x, f x * cos (2 * π * ⟪x, w⟫))
      * cos (2 * π * ⟪v, w⟫)) Filter.atTop (nhds (f v)) := by
  have hf' : Integrable fun x => (f x : ℂ) := hf.ofReal
  have h1 := Real.tendsto_integral_gaussian_smul' hf' (v := v)
    (Complex.continuous_ofReal.comp hc).continuousAt
  have h2 := (Complex.continuous_re.tendsto _).comp h1
  simp only [Complex.ofReal_re] at h2
  refine h2.congr' ?_
  filter_upwards [Filter.Ioi_mem_atTop 0] with c (hc0 : 0 < c)
  have hF : ∀ w : E3, 𝓕 (fun x => (f x : ℂ)) w = ((∫ x, f x * cos (2 * π * ⟪x, w⟫) : ℝ) : ℂ) := by
    intro w
    rw [Real.fourier_eq']
    have i1 : Integrable fun x : E3 => f x * cos (2 * π * ⟪x, w⟫) :=
      hf.mul_bdd (c := 1) (by fun_prop : Continuous fun x : E3 => cos (2 * π * ⟪x, w⟫)).aestronglyMeasurable
        (Filter.Eventually.of_forall fun x => by simpa using abs_cos_le_one _)
    have i2 : Integrable fun x : E3 => f x * sin (2 * π * ⟪x, w⟫) :=
      hf.mul_bdd (c := 1) (by fun_prop : Continuous fun x : E3 => sin (2 * π * ⟪x, w⟫)).aestronglyMeasurable
        (Filter.Eventually.of_forall fun x => by simpa using abs_sin_le_one _)
    have hodd : ∫ x : E3, f x * sin (2 * π * ⟪x, w⟫) = 0 := by
      have := integral_neg_eq_self (fun x : E3 => f x * sin (2 * π * ⟪x, w⟫)) volume
      simp only [he, inner_neg_left, mul_neg, sin_neg, integral_neg] at this
      linarith
    have e : ∀ x : E3, Complex.exp (((-2 * π * ⟪x, w⟫ : ℝ) : ℂ) * Complex.I) • (f x : ℂ)
        = ((f x * cos (2 * π * ⟪x, w⟫) : ℝ) : ℂ) - ((f x * sin (2 * π * ⟪x, w⟫) : ℝ) : ℂ) * Complex.I := by
      intro x
      rw [Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin,
        show -2 * π * ⟪x, w⟫ = -(2 * π * ⟪x, w⟫) by ring, cos_neg, sin_neg, smul_eq_mul]
      push_cast; ring
    simp_rw [e]
    rw [integral_sub i1.ofReal (i2.ofReal.mul_const _), integral_mul_const, integral_complex_ofReal,
      integral_complex_ofReal, hodd]
    simp
  have J : Integrable (fun w : E3 => Complex.exp (-(c:ℂ)⁻¹ * ‖w‖ ^ 2 + 2 * π * Complex.I * ⟪v, w⟫)) :=
    GaussianFourier.integrable_cexp_neg_mul_sq_norm_add (by simpa) _ _
  have hflip : ∫ w : E3, Complex.exp (-(c:ℂ)⁻¹ * ‖w‖ ^ 2 + 2 * π * Complex.I * ⟪v, w⟫)
        • 𝓕 (fun x => (f x : ℂ)) w
      = ∫ w : E3, 𝓕 (fun w : E3 => Complex.exp (-(c:ℂ)⁻¹ * ‖w‖ ^ 2 + 2 * π * Complex.I * ⟪v, w⟫)) w
        • (f w : ℂ) := by
    simpa using! (VectorFourier.integral_fourierIntegral_smul_eq_flip (L := innerₗ E3)
      Real.continuous_fourierChar continuous_inner J hf').symm
  have hg : ∫ w : E3, ((π * c : ℂ) ^ (Module.finrank ℝ E3 / 2 : ℂ)
        * Complex.exp (-π ^ 2 * c * ‖v - w‖ ^ 2)) • (f w : ℂ)
      = ∫ w : E3, Complex.exp (-(c:ℂ)⁻¹ * ‖w‖ ^ 2 + 2 * π * Complex.I * ⟪v, w⟫)
        • 𝓕 (fun x => (f x : ℂ)) w := by
    rw [hflip]
    congr 1; ext w
    rw [fourier_gaussian_innerProductSpace' (by simpa)]
    rw [div_inv_eq_mul, div_inv_eq_mul]
    congr 3; ring
  simp only [Function.comp]
  rw [hg]
  have e3 : ∀ w : E3, Complex.exp (-(c:ℂ)⁻¹ * ‖w‖ ^ 2 + 2 * π * Complex.I * ⟪v, w⟫)
      • 𝓕 (fun x => (f x : ℂ)) w
      = ((exp (-c⁻¹ * ‖w‖ ^ 2) * (∫ x, f x * cos (2 * π * ⟪x, w⟫)) : ℝ) : ℂ)
        * Complex.exp ((2 * π * ⟪v, w⟫ : ℝ) * Complex.I) := by
    intro w
    rw [hF, Complex.exp_add, smul_eq_mul]
    push_cast
    rw [show 2 * (π:ℂ) * Complex.I * (⟪v, w⟫ : ℝ) = 2 * π * (⟪v, w⟫ : ℝ) * Complex.I by ring]
    ring
  simp_rw [e3]
  have i4 : Integrable fun w : E3 =>
      ((exp (-c⁻¹ * ‖w‖ ^ 2) * (∫ x, f x * cos (2 * π * ⟪x, w⟫)) : ℝ) : ℂ)
        * Complex.exp ((2 * π * ⟪v, w⟫ : ℝ) * Complex.I) := by
    simp_rw [← e3]
    refine J.mul_bdd (c := ∫ x, ‖(f x : ℂ)‖) ?_ (Filter.Eventually.of_forall fun w => ?_)
    · exact (VectorFourier.fourierIntegral_continuous Real.continuous_fourierChar
        (L := innerₗ E3) continuous_inner hf').aestronglyMeasurable
    · exact VectorFourier.norm_fourierIntegral_le_integral_norm _ _ _ _ _
  have h5 := (Complex.reCLM.integral_comp_comm i4)
  simp only [Complex.reCLM_apply] at h5
  rw [← h5]
  congr 1; ext w
  rw [Complex.re_ofReal_mul, Complex.exp_ofReal_mul_I_re]

end LJ
