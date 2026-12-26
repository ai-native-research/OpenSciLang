import LJLean.Sphere

/-!
# Positive semidefinite kernels attached to unit vectors in `ℝ³`

For unit vectors `x i` write `t i j = ⟪x i, x j⟫`. For a pivot `r`, the components of `x i` and
`x j` orthogonal to `x r` lie in a plane. This gives the two kernels `K₁`, `K₂` used in the
three-point certificates.
-/

open Finset
open scoped RealInnerProductSpace

namespace LJ.Dirs

variable (x : ℕ → E3)

/-- Inner products. -/
noncomputable def t (i j : ℕ) : ℝ := ⟪x i, x j⟫

lemma t_comm (i j : ℕ) : t x i j = t x j i := real_inner_comm _ _

variable {x}

lemma t_self (hx : ∀ i, ‖x i‖ = 1) (i : ℕ) : t x i i = 1 := by
  simp [t, hx i]

lemma t_ge (hx : ∀ i, ‖x i‖ = 1) (i j : ℕ) : -1 ≤ t x i j := by
  have := abs_real_inner_le_norm (x i) (x j)
  rw [hx, hx] at this
  have := (abs_le.1 this).1
  simpa [t] using this

lemma sq_sum (s : Finset ℕ) (v : ℕ → ℝ) : 0 ≤ ∑ i ∈ s, ∑ j ∈ s, v i * v j := by
  rw [← Finset.sum_mul_sum]; exact mul_self_nonneg _

lemma gram (s : Finset ℕ) (v : ℕ → ℝ) : 0 ≤ ∑ i ∈ s, ∑ j ∈ s, v i * v j * t x i j := by
  have : ∑ i ∈ s, ∑ j ∈ s, v i * v j * t x i j = ⟪∑ i ∈ s, v i • x i, ∑ i ∈ s, v i • x i⟫ := by
    simp only [sum_inner, inner_sum, real_inner_smul_left, real_inner_smul_right, t]
    refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
    rw [real_inner_comm]; ring
  rw [this]; exact real_inner_self_nonneg

/-- Coordinates of the projections to the plane orthogonal to `x r`. -/
lemma frame (hx : ∀ i, ‖x i‖ = 1) (r : ℕ) :
    ∃ a b : ℕ → ℝ, ∀ i j, t x i j - t x r i * t x r j = a i * a j + b i * b j := by
  have ho : Orthonormal ℝ (Set.domRestrict {(0 : Fin 3)} fun _ : Fin 3 => x r) := by
    refine ⟨fun i => by simp [Set.domRestrict, hx], fun i j hij => ?_⟩
    exact absurd (Subsingleton.elim i j) hij
  obtain ⟨e, he⟩ := ho.exists_orthonormalBasis_extension_of_card_eq (by simp)
  have h0 : e 0 = x r := he 0 (by simp)
  refine ⟨fun i => ⟪x i, e 1⟫, fun i => ⟪x i, e 2⟫, fun i j => ?_⟩
  have h := e.sum_inner_mul_inner (x i) (x j)
  rw [Fin.sum_univ_three, h0] at h
  simp only [t]
  rw [← h, real_inner_comm (x j) (e 1), real_inner_comm (x j) (e 2), real_inner_comm (x i) (x r)]
  ring

noncomputable def K1 (x : ℕ → E3) (r i j : ℕ) : ℝ := t x i j - t x r i * t x r j

noncomputable def K2 (x : ℕ → E3) (r i j : ℕ) : ℝ :=
  2 * (t x i j - t x r i * t x r j) ^ 2 - (1 - t x r i ^ 2) * (1 - t x r j ^ 2)

lemma K1_psd (hx : ∀ i, ‖x i‖ = 1) (r : ℕ) (s : Finset ℕ) (w : ℕ → ℝ) :
    0 ≤ ∑ i ∈ s, ∑ j ∈ s, w i * w j * K1 x r i j := by
  obtain ⟨a, b, h⟩ := frame hx r
  have : ∑ i ∈ s, ∑ j ∈ s, w i * w j * K1 x r i j
      = (∑ i ∈ s, w i * a i) * (∑ i ∈ s, w i * a i) + (∑ i ∈ s, w i * b i) * (∑ i ∈ s, w i * b i) := by
    simp only [Finset.sum_mul_sum, ← Finset.sum_add_distrib, K1, h]
    refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
    ring
  rw [this]; exact add_nonneg (mul_self_nonneg _) (mul_self_nonneg _)

lemma K2_psd (hx : ∀ i, ‖x i‖ = 1) (r : ℕ) (s : Finset ℕ) (w : ℕ → ℝ) :
    0 ≤ ∑ i ∈ s, ∑ j ∈ s, w i * w j * K2 x r i j := by
  obtain ⟨a, b, h⟩ := frame hx r
  have hd : ∀ i, 1 - t x r i ^ 2 = a i ^ 2 + b i ^ 2 := by
    intro i
    have := h i i
    rw [t_self hx] at this
    linarith
  have : ∑ i ∈ s, ∑ j ∈ s, w i * w j * K2 x r i j
      = (∑ i ∈ s, w i * (a i ^ 2 - b i ^ 2)) * (∑ i ∈ s, w i * (a i ^ 2 - b i ^ 2))
        + (∑ i ∈ s, w i * (2 * a i * b i)) * (∑ i ∈ s, w i * (2 * a i * b i)) := by
    simp only [Finset.sum_mul_sum, ← Finset.sum_add_distrib, K2, h, hd]
    refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
    ring
  rw [this]; exact add_nonneg (mul_self_nonneg _) (mul_self_nonneg _)

/-- The Gram determinant of three unit vectors is nonnegative. -/
lemma det_nonneg (hx : ∀ i, ‖x i‖ = 1) (r i j : ℕ) :
    0 ≤ 1 + 2 * t x r i * t x r j * t x i j - t x r i ^ 2 - t x r j ^ 2 - t x i j ^ 2 := by
  obtain ⟨a, b, h⟩ := frame hx r
  have h1 := h i i
  have h2 := h j j
  have h3 := h i j
  rw [t_self hx] at h1 h2
  have : 1 + 2 * t x r i * t x r j * t x i j - t x r i ^ 2 - t x r j ^ 2 - t x i j ^ 2
      = (a i * b j - b i * a j) ^ 2 := by
    have e : 1 + 2 * t x r i * t x r j * t x i j - t x r i ^ 2 - t x r j ^ 2 - t x i j ^ 2
      = (1 - t x r i * t x r i) * (1 - t x r j * t x r j) - (t x i j - t x r i * t x r j) ^ 2 := by
      ring
    rw [e, h1, h2, h3]; ring
  rw [this]; positivity

end LJ.Dirs
