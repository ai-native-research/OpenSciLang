import LJLean.Planar
import LJLean.Sphere
import Mathlib.MeasureTheory.Measure.Lebesgue.VolumeOfBalls

/-! # Separated points near one point or near two points -/

open MeasureTheory Metric Finset
open scoped RealInnerProductSpace

namespace LJ.Shell

/-- At most 32 points with mutual distances at least `0.91` lie within distance `1.0042` of a
point. The proof compares volumes of balls. -/
lemma packing {n : ℕ} (o : E3) (p : Fin n → E3) (hp : ∀ i, dist (p i) o ≤ 1.0042)
    (hs : ∀ i j, i ≠ j → (0.91:ℝ) ≤ dist (p i) (p j)) : n ≤ 32 := by
  have hd : Pairwise (Function.onFun Disjoint fun i => ball (p i) 0.455) := by
    intro i j hij
    exact ball_disjoint_ball (by linarith [hs i j hij])
  have hsub : (⋃ i, ball (p i) 0.455) ⊆ ball o 1.4593 := by
    refine Set.iUnion_subset fun i => ball_subset_ball' ?_
    linarith [hp i]
  have hm := measure_mono (μ := (volume : Measure E3)) hsub
  rw [measure_iUnion hd fun i => measurableSet_ball] at hm
  have hv : ∀ (x : E3) (r : ℝ), 0 ≤ r → volume (ball x r) = ENNReal.ofReal (r ^ 3 * (Real.pi * 4 / 3)) := by
    intro x r hr
    rw [EuclideanSpace.volume_ball_fin_three, ← ENNReal.ofReal_pow hr, ← ENNReal.ofReal_mul (by positivity)]
  simp only [hv _ _ (by norm_num : (0:ℝ) ≤ 0.455), hv _ _ (by norm_num : (0:ℝ) ≤ 1.4593),
    tsum_fintype, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul] at hm
  rw [← ENNReal.ofReal_natCast, ← ENNReal.ofReal_mul (by positivity),
    ENNReal.ofReal_le_ofReal_iff (by positivity)] at hm
  have hpi := Real.pi_pos
  have h2 : (n:ℝ) * 0.455 ^ 3 ≤ 1.4593 ^ 3 := by
    have : (n:ℝ) * 0.455 ^ 3 * (Real.pi * 4 / 3) ≤ 1.4593 ^ 3 * (Real.pi * 4 / 3) := by linarith
    exact le_of_mul_le_mul_right this (by positivity)
  have h3 : (n:ℝ) < 33 := by
    by_contra h
    push Not at h
    norm_num at h2
    linarith
  exact_mod_cast (Nat.lt_succ_iff.1 (by exact_mod_cast h3 : n < 33))

/-- Coordinates with respect to an axis `P Q`: an axial coordinate and a complex number. -/
lemma axis {P Q : E3} (hPQ : P ≠ Q) : ∃ (α : E3 → ℝ) (z : E3 → ℂ),
    (∀ x y, dist x y ^ 2 = (α x - α y) ^ 2 + ‖z x - z y‖ ^ 2) ∧
    (∀ x, dist x P ^ 2 = (α x + dist P Q / 2) ^ 2 + ‖z x‖ ^ 2) ∧
    (∀ x, dist x Q ^ 2 = (α x - dist P Q / 2) ^ 2 + ‖z x‖ ^ 2) := by
  have hr : 0 < dist P Q := dist_pos.2 hPQ
  set r := dist P Q with hrdef
  have hu : ‖(1 / r) • (Q - P)‖ = 1 := by
    rw [norm_smul, ← dist_eq_norm, dist_comm, ← hrdef, Real.norm_of_nonneg (by positivity)]
    field_simp
  have ho : Orthonormal ℝ (Set.domRestrict {(0 : Fin 3)} fun _ : Fin 3 => (1 / r) • (Q - P)) := by
    refine ⟨fun i => by simp only [Set.domRestrict]; exact hu, fun i j hij => ?_⟩
    exact absurd (Subsingleton.elim i j) hij
  obtain ⟨e, he⟩ := ho.exists_orthonormalBasis_extension_of_card_eq (by simp)
  have h0 : e 0 = (1 / r) • (Q - P) := he 0 (by simp)
  let M : E3 := (1 / 2 : ℝ) • (P + Q)
  have hn : ∀ x : E3, ‖x‖ ^ 2 = ⟪e 0, x⟫ ^ 2 + ⟪e 1, x⟫ ^ 2 + ⟪e 2, x⟫ ^ 2 := by
    intro x
    have := e.sum_sq_norm_inner_right x
    rw [Fin.sum_univ_three] at this
    simp only [Real.norm_eq_abs, sq_abs] at this
    exact this.symm
  let α : E3 → ℝ := fun x => ⟪e 0, x - M⟫
  let z : E3 → ℂ := fun x => ⟨⟪e 1, x - M⟫, ⟪e 2, x - M⟫⟩
  have hd : ∀ x y, dist x y ^ 2 = (α x - α y) ^ 2 + ‖z x - z y‖ ^ 2 := by
    intro x y
    have hxy : x - y = (x - M) - (y - M) := by abel
    rw [dist_eq_norm, hn, ← Complex.normSq_eq_norm_sq, Complex.normSq_apply, hxy]
    simp only [inner_sub_right, α, z, Complex.sub_re, Complex.sub_im]
    ring
  have hPM : P - M = (-(r / 2)) • e 0 := by
    rw [h0, smul_smul]
    have : -(r / 2) * (1 / r) = -(1 / 2) := by field_simp
    rw [this]; simp only [M]; module
  have hQM : Q - M = (r / 2) • e 0 := by
    rw [h0, smul_smul]
    have : (r / 2) * (1 / r) = 1 / 2 := by field_simp
    rw [this]; simp only [M]; module
  have o00 : ⟪e 0, e 0⟫ = (1:ℝ) := by simp
  have o10 : ⟪e 1, e 0⟫ = (0:ℝ) := e.orthonormal.2 (by decide)
  have o20 : ⟪e 2, e 0⟫ = (0:ℝ) := e.orthonormal.2 (by decide)
  have aP : α P = -(r / 2) := by simp only [α, hPM, real_inner_smul_right, o00]; ring
  have aQ : α Q = r / 2 := by simp only [α, hQM, real_inner_smul_right, o00]; ring
  have zP : z P = 0 := by
    simp only [z, hPM, real_inner_smul_right, o10, o20, mul_zero]; rfl
  have zQ : z Q = 0 := by
    simp only [z, hQM, real_inner_smul_right, o10, o20, mul_zero]; rfl
  refine ⟨α, z, hd, fun x => ?_, fun x => ?_⟩
  · rw [hd, aP, zP, sub_zero]; ring
  · rw [hd, aQ, zQ, sub_zero]

/-- Two centres of a shell `[a, b]` around both `P` and `Q`: closeness in the transverse plane
bounds their distance. -/
lemma centres {n : ℕ} {P Q : E3} {a b ρ κ : ℝ} (ha : 0 < a) (hρ : 0 < ρ)
    (hPQ : ρ ≤ dist P Q) (hκ : 0 ≤ κ)
    (hnum : κ * (b ^ 2 - ρ ^ 2 / 4) + ((b ^ 2 - a ^ 2) / ρ) ^ 2 < 0.91 ^ 2)
    (plane : ∀ (R : ℝ) (z : Fin n → ℂ), (∀ i, ‖z i‖ ^ 2 ≤ R) → ∃ i j, i ≠ j ∧ ‖z i - z j‖ ^ 2 ≤ κ * R)
    (p : Fin n → E3) (h1 : ∀ i, a ≤ dist (p i) P ∧ dist (p i) P ≤ b)
    (h2 : ∀ i, a ≤ dist (p i) Q ∧ dist (p i) Q ≤ b)
    (hs : ∀ i j, i ≠ j → (0.91:ℝ) ≤ dist (p i) (p j)) : False := by
  have hr : 0 < dist P Q := hρ.trans_le hPQ
  obtain ⟨α, z, hd, hP, hQ⟩ := axis (dist_pos.1 hr)
  set r := dist P Q
  have sq : ∀ {x : ℝ}, a ≤ x ∧ x ≤ b → a ^ 2 ≤ x ^ 2 ∧ x ^ 2 ≤ b ^ 2 := fun h =>
    ⟨by nlinarith [h.1], by nlinarith [h.1, h.2]⟩
  have hz : ∀ i, ‖z (p i)‖ ^ 2 ≤ b ^ 2 - r ^ 2 / 4 := by
    intro i
    have e1 := hP (p i); have e2 := hQ (p i)
    have := (sq (h1 i)).2; have := (sq (h2 i)).2
    nlinarith [sq_nonneg (α (p i))]
  have hα : ∀ i, |α (p i)| ≤ (b ^ 2 - a ^ 2) / (2 * r) := by
    intro i
    have e1 := hP (p i); have e2 := hQ (p i)
    have := sq (h1 i); have := sq (h2 i)
    rw [abs_le, le_div_iff₀ (by positivity), ← neg_div, div_le_iff₀ (by positivity)]
    constructor <;> nlinarith
  obtain ⟨i, j, hij, hc⟩ := plane _ (fun i => z (p i)) hz
  have h3 : (α (p i) - α (p j)) ^ 2 ≤ ((b ^ 2 - a ^ 2) / r) ^ 2 := by
    rw [sq_le_sq]
    have hB : 0 ≤ (b ^ 2 - a ^ 2) / r := by
      have := (abs_nonneg _).trans (hα i)
      have e : (b ^ 2 - a ^ 2) / r = 2 * ((b ^ 2 - a ^ 2) / (2 * r)) := by field_simp
      rw [e]; linarith
    rw [abs_of_nonneg hB]
    calc _ ≤ |α (p i)| + |α (p j)| := abs_sub _ _
      _ ≤ (b ^ 2 - a ^ 2) / (2 * r) + (b ^ 2 - a ^ 2) / (2 * r) := add_le_add (hα i) (hα j)
      _ = _ := by field_simp; ring
  have h4 : ((b ^ 2 - a ^ 2) / r) ^ 2 ≤ ((b ^ 2 - a ^ 2) / ρ) ^ 2 := by
    rw [div_pow, div_pow]
    gcongr
  have h5 : κ * (b ^ 2 - r ^ 2 / 4) ≤ κ * (b ^ 2 - ρ ^ 2 / 4) := by
    gcongr
  have h6 := hs i j hij
  have h7 := hd (p i) (p j)
  nlinarith

end LJ.Shell
