import Mathlib.Algebra.BigOperators.Field
import Mathlib.Tactic

/-! # The Caro–Wei bound for a finite graph given by a relation -/

open Finset

namespace LJ.Shell

variable {ι : Type*} [DecidableEq ι]

/-- Degree inside a finite set. -/
noncomputable def deg (R : ι → ι → Prop) (S : Finset ι) (v : ι) : ℕ := by
  classical exact #{w ∈ S | w ≠ v ∧ R v w}

lemma deg_mono (R : ι → ι → Prop) {S T : Finset ι} (h : S ⊆ T) (v : ι) : deg R S v ≤ deg R T v := by
  classical
  unfold deg
  exact card_le_card (filter_subset_filter _ h)

theorem caro_wei (R : ι → ι → Prop) (hR : ∀ u v, R u v → R v u) (S : Finset ι) :
    ∃ I ⊆ S, (∀ u ∈ I, ∀ v ∈ I, u ≠ v → ¬ R u v) ∧
      ∑ v ∈ S, (1:ℝ) / (1 + deg R S v) ≤ #I := by
  classical
  induction S using Finset.strongInduction with
  | H S ih =>
    rcases S.eq_empty_or_nonempty with rfl | hne
    · exact ⟨∅, by simp, by simp, by simp⟩
    obtain ⟨v, hv, hmin⟩ := S.exists_min_image (deg R S) hne
    set M := S.filter fun w => w = v ∨ R v w with hM
    have hvM : v ∈ M := by simp [hM, hv]
    have hMS : M ⊆ S := filter_subset _ _
    have hss : S \ M ⊂ S := by
      refine Finset.ssubset_iff_subset_ne.2 ⟨sdiff_subset, fun h => ?_⟩
      have : v ∈ S \ M := (Finset.ext_iff.1 h v).2 hv
      exact (mem_sdiff.1 this).2 hvM
    obtain ⟨I, hI, hind, hsum⟩ := ih _ hss
    have hvI : v ∉ I := fun h => (mem_sdiff.1 (hI h)).2 hvM
    refine ⟨insert v I, ?_, ?_, ?_⟩
    · exact insert_subset hv (hI.trans sdiff_subset)
    · have hvw : ∀ w ∈ I, ¬ R v w := fun w hw h =>
        (mem_sdiff.1 (hI hw)).2 (by simp [hM, (mem_sdiff.1 (hI hw)).1, h])
      intro a ha b hb hab
      rcases mem_insert.1 ha with hav | ha'
      · subst hav
        rcases mem_insert.1 hb with rfl | hb
        · exact absurd rfl hab
        · exact hvw b hb
      · have ha := ha'
        rcases mem_insert.1 hb with rfl | hb
        · exact fun h => hvw _ ha' (hR _ _ h)
        · exact hind a ha b hb hab
    · rw [card_insert_of_notMem hvI, ← sum_sdiff hMS]
      have hcard : #M = deg R S v + 1 := by
        have : M = insert v (S.filter fun w => w ≠ v ∧ R v w) := by
          ext w
          simp only [hM, mem_filter, mem_insert]
          constructor
          · rintro ⟨h1, h2 | h2⟩
            · exact .inl h2
            · by_cases h : w = v
              · exact .inl h
              · exact .inr ⟨h1, h, h2⟩
          · rintro (rfl | ⟨h1, _, h2⟩)
            · exact ⟨hv, .inl rfl⟩
            · exact ⟨h1, .inr h2⟩
        rw [this, card_insert_of_notMem (by simp)]
        unfold deg; congr
      have h1 : ∑ w ∈ M, (1:ℝ) / (1 + deg R S w) ≤ 1 := by
        calc _ ≤ ∑ _w ∈ M, (1:ℝ) / (1 + deg R S v) := by
              refine sum_le_sum fun w hw => ?_
              have : (deg R S v : ℝ) ≤ deg R S w := by exact_mod_cast hmin w (hMS hw)
              gcongr
          _ = 1 := by
              rw [sum_const, hcard, nsmul_eq_mul]; push_cast
              have : (0:ℝ) < 1 + deg R S v := by positivity
              field_simp; ring
      have h2 : ∑ w ∈ S \ M, (1:ℝ) / (1 + deg R S w)
          ≤ ∑ w ∈ S \ M, (1:ℝ) / (1 + deg R (S \ M) w) := by
        refine sum_le_sum fun w _ => ?_
        have : (deg R (S \ M) w : ℝ) ≤ deg R S w := by exact_mod_cast deg_mono R sdiff_subset w
        gcongr
      push_cast
      linarith

/-- The consequence used for the shells: `2 q n - Σ deg ≤ q (q+1) #I`. -/
theorem caro_wei' (R : ι → ι → Prop) (hR : ∀ u v, R u v → R v u) (S : Finset ι) (q : ℕ) :
    ∃ I ⊆ S, (∀ u ∈ I, ∀ v ∈ I, u ≠ v → ¬ R u v) ∧
      2 * (q:ℝ) * #S - ∑ v ∈ S, (deg R S v : ℝ) ≤ q * (q + 1) * #I := by
  obtain ⟨I, h1, h2, h3⟩ := caro_wei R hR S
  refine ⟨I, h1, h2, ?_⟩
  have : ∀ v ∈ S, 2 * (q:ℝ) - deg R S v ≤ q * (q + 1) * (1 / (1 + deg R S v)) := by
    intro v _
    generalize deg R S v = t
    have hk : (0:ℝ) ≤ ((t:ℝ) - q) * (t - q + 1) := by
      rcases le_or_gt q t with h | h
      · have : (q:ℝ) ≤ t := by exact_mod_cast h
        exact mul_nonneg (by linarith) (by linarith)
      · have : (t:ℝ) + 1 ≤ q := by exact_mod_cast h
        exact mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith)
    have hp : (0:ℝ) < 1 + t := by positivity
    rw [mul_one_div, le_div_iff₀ hp]
    nlinarith
  calc 2 * (q:ℝ) * #S - ∑ v ∈ S, (deg R S v : ℝ) = ∑ v ∈ S, (2 * (q:ℝ) - deg R S v) := by
        rw [sum_sub_distrib, sum_const, nsmul_eq_mul]; ring
    _ ≤ ∑ v ∈ S, (q:ℝ) * (q + 1) * (1 / (1 + deg R S v)) := sum_le_sum this
    _ = (q:ℝ) * (q + 1) * ∑ v ∈ S, (1:ℝ) / (1 + deg R S v) := by rw [mul_sum]
    _ ≤ _ := by gcongr

end LJ.Shell
