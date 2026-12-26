import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Tactic

/-! # Regrouping sums over ordered triples by unordered triples and pairs -/

open Finset

namespace LJ.Dirs

/-- Sum over `a < b < c < k`. -/
def T3 (k : ℕ) (f : ℕ → ℕ → ℕ → ℝ) : ℝ := ∑ c ∈ range k, ∑ b ∈ range c, ∑ a ∈ range b, f a b c

/-- Sum over `a < b < k`. -/
def T2 (k : ℕ) (f : ℕ → ℕ → ℝ) : ℝ := ∑ b ∈ range k, ∑ a ∈ range b, f a b

lemma two (k : ℕ) (f : ℕ → ℕ → ℝ) :
    ∑ i ∈ range k, ∑ j ∈ range k, f i j = T2 k (fun a b => f a b + f b a) + ∑ i ∈ range k, f i i := by
  induction k with
  | zero => simp [T2]
  | succ n ih =>
    simp only [T2, sum_range_succ, sum_add_distrib] at ih ⊢
    linarith

lemma three (k : ℕ) (f : ℕ → ℕ → ℕ → ℝ) :
    ∑ r ∈ range k, ∑ i ∈ range k, ∑ j ∈ range k, f r i j
      = T3 k (fun a b c => f a b c + f a c b + f b a c + f b c a + f c a b + f c b a)
        + T2 k (fun a b => f a b b + f b a b + f b b a + f b a a + f a b a + f a a b)
        + ∑ i ∈ range k, f i i i := by
  induction k with
  | zero => simp [T2, T3]
  | succ n ih =>
    have h1 := two n (fun i j => f n i j)
    have h2 := two n (fun i j => f i n j)
    have h3 := two n (fun i j => f i j n)
    simp only [T2, T3, sum_range_succ, sum_add_distrib] at ih h1 h2 h3 ⊢
    linarith

end LJ.Dirs
