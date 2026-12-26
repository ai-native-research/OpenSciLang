import LJLean.Graph.S0
import LJLean.Graph.S1
import LJLean.Graph.S2
import LJLean.Graph.S3

namespace LJ.Dirs

/-- A symmetric relation on eleven points contains one of the excluded patterns. -/
theorem classify {a : ℕ → ℕ → Bool} (ha : ∀ i j, a i j = a j i)
    (hp : ∀ q ∈ pats, ¬ ∃ τ, Emb a 11 q.1 q.2 τ) : False := by
  have h1 : ∃ q ∈ L1, ∃ σ, Emb a 11 1 q σ :=
    ⟨_, List.mem_singleton.2 rfl, fun _ => 0,
      ⟨fun _ _ => by norm_num, fun j hj i hi => by omega, fun j hj i hi => by omega⟩⟩
  have e1 : L1 = (cl1_0).map Prod.fst := by decide +kernel
  have s1 : step pats L2 1 (cl1_0) = true := by
    simp only [step, List.all_append, Bool.and_eq_true]
    exact st1_0
  rw [e1] at h1
  have h2 := step_sound ha hp (by norm_num) s1 h1
  have e2 : L2 = (cl2_0).map Prod.fst := by decide +kernel
  have s2 : step pats L3 2 (cl2_0) = true := by
    simp only [step, List.all_append, Bool.and_eq_true]
    exact st2_0
  rw [e2] at h2
  have h3 := step_sound ha hp (by norm_num) s2 h2
  have e3 : L3 = (cl3_0).map Prod.fst := by decide +kernel
  have s3 : step pats L4 3 (cl3_0) = true := by
    simp only [step, List.all_append, Bool.and_eq_true]
    exact st3_0
  rw [e3] at h3
  have h4 := step_sound ha hp (by norm_num) s3 h3
  have e4 : L4 = (cl4_0).map Prod.fst := by decide +kernel
  have s4 : step pats L5 4 (cl4_0) = true := by
    simp only [step, List.all_append, Bool.and_eq_true]
    exact st4_0
  rw [e4] at h4
  have h5 := step_sound ha hp (by norm_num) s4 h4
  have e5 : L5 = (cl5_0).map Prod.fst := by decide +kernel
  have s5 : step pats L6 5 (cl5_0) = true := by
    simp only [step, List.all_append, Bool.and_eq_true]
    exact st5_0
  rw [e5] at h5
  have h6 := step_sound ha hp (by norm_num) s5 h5
  have e6 : L6 = (cl6_0).map Prod.fst := by decide +kernel
  have s6 : step pats L7 6 (cl6_0) = true := by
    simp only [step, List.all_append, Bool.and_eq_true]
    exact st6_0
  rw [e6] at h6
  have h7 := step_sound ha hp (by norm_num) s6 h6
  have e7 : L7 = (cl7_0++cl7_1).map Prod.fst := by decide +kernel
  have s7 : step pats L8 7 (cl7_0++cl7_1) = true := by
    simp only [step, List.all_append, Bool.and_eq_true]
    exact ⟨st7_0, st7_1⟩
  rw [e7] at h7
  have h8 := step_sound ha hp (by norm_num) s7 h7
  have e8 : L8 = (cl8_0++cl8_1++cl8_2++cl8_3).map Prod.fst := by decide +kernel
  have s8 : step pats L9 8 (cl8_0++cl8_1++cl8_2++cl8_3) = true := by
    simp only [step, List.all_append, Bool.and_eq_true]
    exact ⟨⟨⟨st8_0, st8_1⟩, st8_2⟩, st8_3⟩
  rw [e8] at h8
  have h9 := step_sound ha hp (by norm_num) s8 h8
  have e9 : L9 = (cl9_0++cl9_1++cl9_2++cl9_3).map Prod.fst := by decide +kernel
  have s9 : step pats L10 9 (cl9_0++cl9_1++cl9_2++cl9_3) = true := by
    simp only [step, List.all_append, Bool.and_eq_true]
    exact ⟨⟨⟨st9_0, st9_1⟩, st9_2⟩, st9_3⟩
  rw [e9] at h9
  have h10 := step_sound ha hp (by norm_num) s9 h9
  have e10 : L10 = (cl10_0).map Prod.fst := by decide +kernel
  have s10 : step pats L11 10 (cl10_0) = true := by
    simp only [step, List.all_append, Bool.and_eq_true]
    exact st10_0
  rw [e10] at h10
  have h11 := step_sound ha hp (by norm_num) s10 h10
  obtain ⟨q, hq, _⟩ := h11
  simp [L11] at hq

end LJ.Dirs
