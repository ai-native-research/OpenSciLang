import LJLean.Radialize
import LJLean.CellsSound

/-! From a nonnegative transform to an upper limit for the two-point method. -/

open MeasureTheory Set Real
open scoped RealInnerProductSpace

namespace LJ

open LJ.Dual (Shell Phi)

/-- Pairing of `f` with the dual measure
`δ₀ + ∑ (A n / q²) σ_{n/q} - (D / 4πq) 1_{|x| < 6} dx`. -/
noncomputable def pair (D : ℤ) (S : List Shell) (f : E3 → ℝ) : ℝ :=
  f 0 + (S.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ) * avg f (s.n / Dual.q)).sum
    - (D / Dual.q) * T f m6

/-- The inequalities used on a positive definite function. -/
def Adm (D : ℤ) (S : List Shell) (f : E3 → ℝ) : Prop :=
  0 ≤ pair D S f ∧ ∀ δ, 0 < δ → 0 ≤ T f (mE δ)

lemma tendsto_list_sum {ι : Type*} (S : List ι) {l : Filter ℝ} {F : ℝ → ι → ℝ} {G : ι → ℝ}
    (h : ∀ s ∈ S, Filter.Tendsto (fun c => F c s) l (nhds (G s))) :
    Filter.Tendsto (fun c => (S.map (F c)).sum) l (nhds (S.map G).sum) := by
  induction S with
  | nil => simpa using tendsto_const_nhds
  | cons s S ih =>
    simp only [List.map_cons, List.sum_cons]
    exact (h s (by simp)).add (ih fun t ht => h t (by simp [ht]))

lemma Adm.lim {D : ℤ} {S : List Shell} {F : ℝ → E3 → ℝ} {f : E3 → ℝ} {C : ℝ}
    (hF : ∀ᶠ c in Filter.atTop, Continuous (F c) ∧ ∀ x, |F c x| ≤ C)
    (h : ∀ x, Filter.Tendsto (fun c => F c x) Filter.atTop (nhds (f x)))
    (hA : ∀ᶠ c in Filter.atTop, Adm D S (F c)) : Adm D S f := by
  constructor
  · have h1 : Filter.Tendsto (fun c => pair D S (F c)) Filter.atTop (nhds (pair D S f)) := by
      unfold pair
      exact ((h 0).add (tendsto_list_sum S fun s _ => (avg_tendsto hF h _).const_mul _)).sub
        ((T_tendsto hF h m6_int).const_mul _)
    exact ge_of_tendsto h1 (hA.mono fun c hc => hc.1)
  · intro δ hδ
    exact ge_of_tendsto (T_tendsto hF h (mE_int hδ)) (hA.mono fun c hc => hc.2 δ hδ)

lemma sum_nonneg_radius {S : List Shell} (hS : ∀ s ∈ S, Dual.ShellOK s) {k : ℝ} (hk : 0 < k) :
    (S.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ) * sinc (s.n / Dual.q * k)).sum
      = (S.map fun s => (s.A / Dual.q : ℝ) * sin (8 * k * (s.n / Dual.Q : ℝ))).sum / k := by
  have hq : (0:ℝ) < Dual.q := by norm_num [Dual.q]
  have hQ : (Dual.Q:ℝ) = 8 * Dual.q := by norm_num [Dual.Q, Dual.q]
  rw [div_eq_mul_inv, ← List.sum_map_mul_right]
  congr 1
  refine List.map_congr_left fun s hs => ?_
  have hn : (0:ℝ) ≤ s.n := by exact_mod_cast (hS s hs).2.1
  have e : 8 * k * (s.n / Dual.Q : ℝ) = s.n / Dual.q * k := by rw [hQ]; field_simp
  rw [e]
  rcases hn.eq_or_lt with h0 | h0
  · rw [← h0]; simp
  · rw [sinc_of_ne_zero (by positivity)]; field_simp

/-- Transforms of nonnegative integrable densities satisfy the inequalities. -/
lemma Adm.tr {D : ℤ} {S : List Shell} (hS : ∀ s ∈ S, Dual.ShellOK s)
    (hP : ∀ κ : ℝ, 0 ≤ κ → 0 ≤ Phi D S κ) {g : E3 → ℝ} (hg : Integrable g) (h0 : ∀ w, 0 ≤ g w) :
    Adm D S (tr g) := by
  have hq : (0:ℝ) < Dual.q := by norm_num [Dual.q]
  constructor
  · have i1 : ∀ s : ℝ, Integrable fun w : E3 => g w * sinc (s * (2 * π * ‖w‖)) := fun s =>
      hg.mul_bdd (c := 1) (continuous_sinc.comp (by fun_prop :
        Continuous fun w : E3 => s * (2 * π * ‖w‖))).aestronglyMeasurable
        (Filter.Eventually.of_forall fun w => abs_sinc_le_one _)
    have hsum : ∀ L : List Shell, (∀ s ∈ L, Dual.ShellOK s) →
        Integrable (fun w => g w * (L.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ)
          * sinc (s.n / Dual.q * (2 * π * ‖w‖))).sum) ∧
        (L.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ) * avg (LJ.tr g) (s.n / Dual.q)).sum
        = ∫ w, g w * (L.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ)
          * sinc (s.n / Dual.q * (2 * π * ‖w‖))).sum := by
      intro L hL
      induction L with
      | nil => simp
      | cons s L ih =>
        obtain ⟨j1, j2⟩ := ih fun t ht => hL t (by simp [ht])
        have hn : (0:ℝ) ≤ s.n := by exact_mod_cast (hL s (by simp)).2.1
        have j3 := (i1 (s.n / Dual.q)).const_mul (s.A * s.n / Dual.q ^ 2 : ℝ)
        have e : (fun w => g w * ((s :: L).map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ)
              * sinc (s.n / Dual.q * (2 * π * ‖w‖))).sum)
            = fun w => (s.A * s.n / Dual.q ^ 2 : ℝ) * (g w * sinc (s.n / Dual.q * (2 * π * ‖w‖)))
              + g w * (L.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ)
              * sinc (s.n / Dual.q * (2 * π * ‖w‖))).sum := by
          ext w; simp only [List.map_cons, List.sum_cons]; ring
        rw [e]
        refine ⟨j3.add j1, ?_⟩
        rw [integral_add j3 j1, ← j2, integral_const_mul, ← avg_tr hg (by positivity)]
        simp only [List.map_cons, List.sum_cons]
    obtain ⟨j1, j2⟩ := hsum S hS
    have j4 : Integrable fun w : E3 => g w * ∫ ρ in Ioi (0:ℝ), m6 ρ * sinc (ρ * (2 * π * ‖w‖)) := by
      refine hg.mul_bdd (c := ∫ ρ in Ioi (0:ℝ), ‖m6 ρ‖) ?_ (Filter.Eventually.of_forall fun w => ?_)
      · refine Continuous.aestronglyMeasurable ?_
        refine continuous_of_dominated (bound := fun ρ => ‖m6 ρ‖) (fun w => ?_) (fun w => ?_)
          m6_int.norm ?_
        · exact m6_int.aestronglyMeasurable.mul (continuous_sinc.comp (by fun_prop :
            Continuous fun ρ : ℝ => ρ * (2 * π * ‖w‖))).aestronglyMeasurable
        · refine Filter.Eventually.of_forall fun ρ => ?_
          rw [norm_mul]
          exact mul_le_of_le_one_right (norm_nonneg _) (abs_sinc_le_one _)
        · exact Filter.Eventually.of_forall fun ρ => continuous_const.mul
            (continuous_sinc.comp (by fun_prop))
      · refine norm_integral_le_of_norm_le (f := fun ρ => m6 ρ * sinc (ρ * (2 * π * ‖w‖)))
          m6_int.norm (Filter.Eventually.of_forall fun ρ => ?_)
        rw [norm_mul]
        exact mul_le_of_le_one_right (norm_nonneg _) (abs_sinc_le_one _)
    have j5 : Integrable fun w => g w + g w * (S.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ)
        * sinc (s.n / Dual.q * (2 * π * ‖w‖))).sum := hg.add j1
    unfold pair
    rw [tr_zero, j2, T_tr hg m6_int, ← integral_const_mul, ← integral_add hg j1,
      ← integral_sub j5 (j4.const_mul _)]
    refine integral_nonneg_of_ae ?_
    filter_upwards [ae_ne_zero] with w hw
    have hk : 0 < 2 * π * ‖w‖ := by have := norm_pos_iff.2 hw; positivity
    simp only [Pi.zero_apply]
    rw [m6_sinc hk, sum_nonneg_radius hS hk]
    set k := 2 * π * ‖w‖
    have hp := hP (8 * k) (by positivity)
    unfold Phi at hp
    set s1 := (S.map fun s => (s.A / Dual.q : ℝ) * sin (8 * k * (s.n / Dual.Q : ℝ))).sum
    have e6 : 8 * k * ((6 * Dual.q : ℤ) / Dual.Q : ℝ) = 6 * k := by
      norm_num [Dual.Q, Dual.q]; ring
    rw [e6] at hp
    have : g w + g w * (s1 / k) - D / Dual.q * (g w * ((sin (6 * k) - 6 * k * cos (6 * k)) / k ^ 3))
        = g w * (((8 * k) ^ 3 + 8 * (8 * k) ^ 2 * s1 - 512 * (D / Dual.q) * sin (6 * k)
          + 384 * (D / Dual.q) * (8 * k) * cos (6 * k)) / (512 * k ^ 3)) := by
      field_simp; ring
    rw [this]
    exact mul_nonneg (h0 w) (div_nonneg hp (by positivity))
  · intro δ hδ
    rw [T_tr hg (mE_int hδ)]
    refine integral_nonneg_of_ae ?_
    filter_upwards [ae_ne_zero] with w hw
    have hk : 0 < 2 * π * ‖w‖ := by have := norm_pos_iff.2 hw; positivity
    exact mul_nonneg (h0 w) (mE_sinc hδ hk)

/-- Continuous even positive definite functions satisfy the inequalities. -/
lemma Adm.pd {D : ℤ} {S : List Shell} (hS : ∀ s ∈ S, Dual.ShellOK s)
    (hP : ∀ κ : ℝ, 0 ≤ κ → 0 ≤ Phi D S κ) {H : E3 → ℝ} (h : IsPD H) (hc : Continuous H)
    (he : ∀ x, H (-x) = H x) : Adm D S H := by
  -- the function with a Gaussian factor
  have step : ∀ ε : ℝ, 0 < ε → Adm D S fun x => H x * exp (-ε * ‖x‖ ^ 2) := by
    intro ε hε
    set f : E3 → ℝ := fun x => H x * exp (-ε * ‖x‖ ^ 2) with hf
    have hfc : Continuous f := by fun_prop
    have hfi : Integrable f := (gauss_int hε).bdd_mul (c := H 0) hc.aestronglyMeasurable
      (Filter.Eventually.of_forall fun x => h.abs_le he x)
    have hfe : ∀ x, f (-x) = f x := fun x => by simp [hf, he]
    let G : E3 → ℝ := fun w => ∫ x, f x * cos (2 * π * ⟪x, w⟫)
    have hG0 : ∀ w, 0 ≤ G w := by
      intro w
      have := h.fourier_nonneg hc he hε ((2 * π) • w)
      simp_rw [inner_smul_right] at this
      exact this
    have hGc : Continuous G := by
      have : G = LJ.tr f := by
        ext w; simp only [G, LJ.tr]; congr 1; ext x; rw [real_inner_comm]
      rw [this]; exact tr_continuous hfi
    have hGb : ∀ w, ‖G w‖ ≤ ∫ x, ‖f x‖ := by
      intro w
      refine norm_integral_le_of_norm_le (f := fun x => f x * cos (2 * π * ⟪x, w⟫)) hfi.norm
        (Filter.Eventually.of_forall fun x => ?_)
      rw [norm_mul]
      exact mul_le_of_le_one_right (norm_nonneg _) (by simpa using abs_cos_le_one _)
    have hlim := approx hfi hfc hfe
    have hgi : ∀ c : ℝ, 0 < c → Integrable fun w => exp (-c⁻¹ * ‖w‖ ^ 2) * G w := fun c hc' =>
      (gauss_int (inv_pos.2 hc')).mul_bdd hGc.aestronglyMeasurable (Filter.Eventually.of_forall hGb)
    have hg0 : ∀ c w, 0 ≤ exp (-c⁻¹ * ‖w‖ ^ 2) * G w := fun c w =>
      mul_nonneg (exp_pos _).le (hG0 w)
    refine Adm.lim (F := fun c => LJ.tr fun w => exp (-c⁻¹ * ‖w‖ ^ 2) * G w) (C := f 0 + 1) ?_ hlim ?_
    · filter_upwards [Filter.Ioi_mem_atTop 0, (hlim 0).eventually (gt_mem_nhds (lt_add_one (f 0)))]
        with c hc1 hc2
      exact ⟨tr_continuous (hgi c hc1), fun x => (tr_abs (hgi c hc1) (hg0 c) x).trans hc2.le⟩
    · filter_upwards [Filter.Ioi_mem_atTop 0] with c hc1
      exact Adm.tr hS hP (hgi c hc1) (hg0 c)
  refine Adm.lim (F := fun c x => H x * exp (-c⁻¹ * ‖x‖ ^ 2)) (C := H 0) ?_ ?_ ?_
  · filter_upwards [Filter.Ioi_mem_atTop 0] with c hc1
    refine ⟨by fun_prop, fun x => ?_⟩
    rw [abs_mul, abs_exp]
    have hc1 : 0 < c := hc1
    have h1 : exp (-c⁻¹ * ‖x‖ ^ 2) ≤ 1 := by
      rw [exp_le_one_iff, neg_mul]; exact neg_nonpos.2 (by positivity)
    calc |H x| * exp (-c⁻¹ * ‖x‖ ^ 2) ≤ H 0 * 1 :=
          mul_le_mul (h.abs_le he x) h1 (exp_pos _).le h.zero_nonneg
      _ = _ := mul_one _
  · intro x
    have h1 : Filter.Tendsto (fun c : ℝ => H x * exp (-c⁻¹ * ‖x‖ ^ 2)) Filter.atTop
        (nhds (H x * exp (-0 * ‖x‖ ^ 2))) :=
      ((continuous_exp.tendsto _).comp ((tendsto_inv_atTop_zero.neg).mul_const _)).const_mul _
    simpa using h1
  · filter_upwards [Filter.Ioi_mem_atTop 0] with c hc1
    exact step _ (inv_pos.2 hc1)

/-- `∫_6^∞ ρ² (a ρ⁻¹² - 2 b ρ⁻⁶) dρ`, with integrability. -/
lemma tail_integral (a b : ℝ) :
    IntegrableOn (fun ρ : ℝ => ρ ^ 2 * (a / ρ ^ 12 - 2 * b / ρ ^ 6)) (Ioi 6) ∧
    ∫ ρ in Ioi (6:ℝ), ρ ^ 2 * (a / ρ ^ 12 - 2 * b / ρ ^ 6) = a / (9 * 6 ^ 9) - 2 * b / (3 * 6 ^ 3) := by
  have h1 : IntegrableOn (fun ρ : ℝ => ρ ^ (-10 : ℝ)) (Ioi 6) :=
    integrableOn_Ioi_rpow_of_lt (by norm_num) (by norm_num)
  have h2 : IntegrableOn (fun ρ : ℝ => ρ ^ (-4 : ℝ)) (Ioi 6) :=
    integrableOn_Ioi_rpow_of_lt (by norm_num) (by norm_num)
  have e : EqOn (fun ρ : ℝ => a * ρ ^ (-10 : ℝ) - 2 * b * ρ ^ (-4 : ℝ))
      (fun ρ : ℝ => ρ ^ 2 * (a / ρ ^ 12 - 2 * b / ρ ^ 6)) (Ioi 6) := by
    intro ρ hρ
    have h0 : (0:ℝ) < ρ := lt_trans (by norm_num) hρ
    simp only
    rw [rpow_neg h0.le, rpow_neg h0.le,
      show (10:ℝ) = ((10:ℕ):ℝ) by norm_num, show (4:ℝ) = ((4:ℕ):ℝ) by norm_num, rpow_natCast,
      rpow_natCast]
    field_simp
  have h3 := (h1.const_mul a).sub (h2.const_mul (2 * b))
  refine ⟨IntegrableOn.congr_fun h3 e measurableSet_Ioi, ?_⟩
  rw [← setIntegral_congr_fun measurableSet_Ioi e,
    integral_sub (h1.const_mul a) (h2.const_mul (2 * b)), integral_const_mul, integral_const_mul,
    integral_Ioi_rpow_of_lt (by norm_num) (by norm_num),
    integral_Ioi_rpow_of_lt (by norm_num) (by norm_num)]
  norm_num
  ring

/-- **Upper limit from a dual certificate.** `a = c⁻¹²`, `b = c⁻⁶` in the application. -/
theorem dual_limit {D : ℤ} (hD : 0 ≤ D) {S : List Shell} (hS : ∀ s ∈ S, Dual.ShellOK s)
    (hn : ∀ s ∈ S, 0 < s.n) (hP : ∀ κ : ℝ, 0 ≤ κ → 0 ≤ Phi D S κ) {a b : ℝ} {H : E3 → ℝ}
    (h : IsPD H) (hc : Continuous H)
    (hV : ∀ x, x ≠ 0 → H x ≤ a / ‖x‖ ^ 12 - 2 * b / ‖x‖ ^ 6) :
    0 ≤ H 0 + (S.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ)
        * (a / (s.n / Dual.q : ℝ) ^ 12 - 2 * b / (s.n / Dual.q : ℝ) ^ 6)).sum
      + (D / Dual.q) * (a / (9 * 6 ^ 9) - 2 * b / (3 * 6 ^ 3)) := by
  have hq : (0:ℝ) < Dual.q := by norm_num [Dual.q]
  have hD' : (0:ℝ) ≤ D := by exact_mod_cast hD
  set v : ℝ → ℝ := fun ρ => a / ρ ^ 12 - 2 * b / ρ ^ 6 with hv
  set f := IsPD.ev H with hf
  have fpd := h.ev_pd
  have fc : Continuous f := by unfold f IsPD.ev; fun_prop
  have fe : ∀ x, f (-x) = f x := IsPD.ev_neg
  have fb := fpd.abs_le fe
  obtain ⟨p1, p2⟩ := Adm.pd hS hP fpd fc fe
  have hav : ∀ ρ, 0 < ρ → avg f ρ ≤ v ρ := by
    intro ρ hρ
    refine avg_mono fc fun ω => ?_
    have hnorm : ‖ρ • (ω : E3)‖ = ρ := by
      rw [norm_smul, norm_eq_of_mem_sphere ω, mul_one, Real.norm_of_nonneg hρ.le]
    have h0 : ρ • (ω : E3) ≠ 0 := by rw [← norm_pos_iff, hnorm]; exact hρ
    have h1 := hV _ h0
    have h2 := hV _ (neg_ne_zero.2 h0)
    rw [norm_neg] at h2
    rw [hnorm] at h1 h2
    simp only [f, IsPD.ev, hv]; linarith
  have avc := avg_continuous fc fb
  have avb := avg_abs fb
  obtain ⟨t1, t2⟩ := tail_integral a b
  -- split the exponential weight at `6`
  have hB : 0 ≤ T f m6 + ∫ ρ in Ioi (6:ℝ), ρ ^ 2 * v ρ := by
    have q1 : ∀ c : ℝ, 0 < c → 0 ≤ (∫ ρ in Ioi (0:ℝ), m6 ρ * (exp (-(c⁻¹ * ρ)) * avg f ρ))
        + ∫ ρ in Ioi (6:ℝ), exp (-(c⁻¹ * ρ)) * (ρ ^ 2 * v ρ) := by
      intro c hc0
      have hδ := inv_pos.2 hc0
      have r1 := p2 _ hδ
      have i0 : IntegrableOn (fun ρ => mE c⁻¹ ρ * avg f ρ) (Ioi 0) :=
        Integrable.mul_bdd (mE_int hδ) avc.aestronglyMeasurable (Filter.Eventually.of_forall avb)
      unfold T at r1
      rw [← Ioc_union_Ioi_eq_Ioi (by norm_num : (0:ℝ) ≤ 6),
        setIntegral_union (Ioc_disjoint_Ioi le_rfl) measurableSet_Ioi
          (i0.mono_set Ioc_subset_Ioi_self) (i0.mono_set (Ioi_subset_Ioi (by norm_num)))] at r1
      rw [m6_eq (fun ρ => exp (-(c⁻¹ * ρ)) * avg f ρ), intervalIntegral.integral_of_le (by norm_num)]
      have r2 : ∫ ρ in Ioc (0:ℝ) 6, mE c⁻¹ ρ * avg f ρ
          = ∫ ρ in Ioc (0:ℝ) 6, ρ ^ 2 * (exp (-(c⁻¹ * ρ)) * avg f ρ) := by
        congr 1; ext ρ; simp only [mE]; ring
      have r3 : ∫ ρ in Ioi (6:ℝ), mE c⁻¹ ρ * avg f ρ
          ≤ ∫ ρ in Ioi (6:ℝ), exp (-(c⁻¹ * ρ)) * (ρ ^ 2 * v ρ) := by
        refine setIntegral_mono_on (i0.mono_set (Ioi_subset_Ioi (by norm_num))) ?_
          measurableSet_Ioi fun ρ hρ => ?_
        · refine Integrable.bdd_mul (c := 1) t1
            (by fun_prop : Continuous fun ρ : ℝ => exp (-(c⁻¹ * ρ))).aestronglyMeasurable ?_
          filter_upwards [ae_restrict_mem measurableSet_Ioi] with ρ hρ
          have h0 : (0:ℝ) < ρ := lt_trans (by norm_num) hρ
          rw [Real.norm_eq_abs, abs_exp, exp_le_one_iff]
          exact neg_nonpos.2 (by positivity)
        · have h0 : (0:ℝ) < ρ := lt_trans (by norm_num) hρ
          have := hav ρ h0
          simp only [mE]
          calc ρ ^ 2 * exp (-(c⁻¹ * ρ)) * avg f ρ ≤ ρ ^ 2 * exp (-(c⁻¹ * ρ)) * v ρ := by gcongr
            _ = _ := by ring
      linarith
    have l0 : ∀ ρ : ℝ, Filter.Tendsto (fun c : ℝ => exp (-(c⁻¹ * ρ))) Filter.atTop (nhds 1) := by
      intro ρ
      have : Filter.Tendsto (fun c : ℝ => exp (-(c⁻¹ * ρ))) Filter.atTop
          (nhds (exp (-(0 * ρ)))) :=
        (continuous_exp.tendsto _).comp ((tendsto_inv_atTop_zero.mul_const _).neg)
      simpa using this
    have hexp : ∀ c ρ : ℝ, 0 < c → 0 < ρ → ‖exp (-(c⁻¹ * ρ))‖ ≤ 1 := by
      intro c ρ hc0 hρ
      rw [Real.norm_eq_abs, abs_exp, exp_le_one_iff]
      exact neg_nonpos.2 (by positivity)
    have l1 : Filter.Tendsto (fun c : ℝ => ∫ ρ in Ioi (0:ℝ), m6 ρ * (exp (-(c⁻¹ * ρ)) * avg f ρ))
        Filter.atTop (nhds (∫ ρ in Ioi (0:ℝ), m6 ρ * avg f ρ)) := by
      refine tendsto_integral_filter_of_dominated_convergence (fun ρ => ‖m6 ρ‖ * f 0) ?_ ?_
        (m6_int.norm.mul_const _) ?_
      · exact Filter.Eventually.of_forall fun c => m6_int.aestronglyMeasurable.mul
          (by fun_prop : Continuous fun ρ : ℝ => exp (-(c⁻¹ * ρ)) * avg f ρ).aestronglyMeasurable
      · filter_upwards [Filter.Ioi_mem_atTop 0] with c hc0
        filter_upwards [ae_restrict_mem measurableSet_Ioi] with ρ hρ
        rw [norm_mul, norm_mul]
        gcongr
        calc _ ≤ 1 * f 0 := mul_le_mul (hexp c ρ hc0 hρ) (avb ρ) (abs_nonneg _) zero_le_one
          _ = _ := one_mul _
      · refine Filter.Eventually.of_forall fun ρ => ?_
        simpa using ((l0 ρ).mul_const (avg f ρ)).const_mul (m6 ρ)
    have l2 : Filter.Tendsto (fun c : ℝ => ∫ ρ in Ioi (6:ℝ), exp (-(c⁻¹ * ρ)) * (ρ ^ 2 * v ρ))
        Filter.atTop (nhds (∫ ρ in Ioi (6:ℝ), ρ ^ 2 * v ρ)) := by
      refine tendsto_integral_filter_of_dominated_convergence (fun ρ => ‖ρ ^ 2 * v ρ‖) ?_ ?_
        (Integrable.norm t1) ?_
      · exact Filter.Eventually.of_forall fun c =>
          (by fun_prop : Continuous fun ρ : ℝ => exp (-(c⁻¹ * ρ))).aestronglyMeasurable.mul
            t1.aestronglyMeasurable
      · filter_upwards [Filter.Ioi_mem_atTop 0] with c hc0
        filter_upwards [ae_restrict_mem measurableSet_Ioi] with ρ hρ
        rw [norm_mul]
        exact mul_le_of_le_one_left (norm_nonneg _) (hexp c ρ hc0 (lt_trans (by norm_num) hρ))
      · refine Filter.Eventually.of_forall fun ρ => ?_
        simpa using (l0 ρ).mul_const (ρ ^ 2 * v ρ)
    refine ge_of_tendsto (l1.add l2) ?_
    filter_upwards [Filter.Ioi_mem_atTop 0] with c hc0 using q1 c hc0
  rw [t2] at hB
  have hsum : (S.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ) * avg f (s.n / Dual.q)).sum
      ≤ (S.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ) * v (s.n / Dual.q)).sum := by
    refine List.sum_le_sum fun s hs => ?_
    have h1 : (0:ℝ) ≤ s.A := by exact_mod_cast (hS s hs).1
    have h2 : (0:ℝ) < s.n := by exact_mod_cast hn s hs
    exact mul_le_mul_of_nonneg_left (hav _ (by positivity)) (by positivity)
  have p3 : 0 ≤ pair D S f := p1
  unfold pair at p3
  have hf0 : f 0 = H 0 := IsPD.ev_zero
  rw [hf0] at p3
  have h9 : 0 ≤ (D / Dual.q : ℝ) * (T f m6 + (a / (9 * 6 ^ 9) - 2 * b / (3 * 6 ^ 3))) :=
    mul_nonneg (by positivity) hB
  simp only [hv] at hsum
  nlinarith

end LJ
