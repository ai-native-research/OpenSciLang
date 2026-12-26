import LJLean.ShellData

/-!
# Lower bound `-9.115582910` for the energy per particle

The bound follows from the certificate in `ShellData`, checked by the kernel, and from the
estimate for shells with a common neighbour (`shell_sum`).
-/

set_option maxRecDepth 1000000

open Finset

namespace LJ.Lower

open LJ LJ.Shell

def allz (l : List ℤ) : Bool := l.all fun a => decide (a = 0)

lemma ev_allz {l : List ℤ} (h : allz l = true) (x : ℝ) : ev l x = 0 := by
  induction l with
  | nil => rfl
  | cons a l ih =>
    simp only [allz, List.all_cons, Bool.and_eq_true, decide_eq_true_eq] at h
    rw [ev_cons, h.1, ih h.2]; simp

lemma ev_eq {p q : List ℤ} (h : allz (add p (smul (-1) q)) = true) (x : ℝ) : ev p x = ev q x := by
  have := ev_allz h x
  rw [ev_add, ev_smul] at this
  push_cast at this
  linarith

lemma rows_ok : rowsOK rowsS = true := by decide +kernel
lemma rows_geom : rowsS.all rowGeom = true := by decide +kernel
lemma den_pos : 0 < denS := by decide +kernel
lemma spec_ok : check pS 0 1 specCuts = true :=
  Fast.checkF_sound (K := 1000) (by decide +kernel)
lemma w_eq : allz (add (sumG (0 :: 0 :: pS) 0) (smul (-1) wS)) = true := by decide +kernel
lemma s_eq : allz (add sS (smul (-1) (add (smul (denS * 2 ^ 51) (pow [1, 1] 84))
    (add (smul (-(denS * 2 ^ 51 * 128)) (0 :: 0 :: 0 :: pow [1, 1] 84))
      (smul (-(2 ^ 51 * 4096)) (0 :: 0 :: 0 :: 0 :: 0 :: 0 :: wS)))))) = true := by decide +kernel
lemma t_eq : allz (add tS (smul (-1) (smul (denS * 4096)
    (0 :: 0 :: 0 :: 0 :: 0 :: 0 :: pow [1, 1] 84)))) = true := by decide +kernel
lemma pieces0_ok : chain rowsS sS tS 0 pieces0 = true :=
  chainF_sound (K := 3900) (vs := vals0) (by decide +kernel)
lemma pieces1_ok : chain rowsS sS tS 93543 pieces1 = true :=
  chainF_sound (K := 3900) (vs := vals1) (by decide +kernel)
lemma pieces2_ok : chain rowsS sS tS 95280 pieces2 = true :=
  chainF_sound (K := 3900) (vs := vals2) (by decide +kernel)
lemma pieces3_ok : chain rowsS sS tS 95757 pieces3 = true :=
  chainF_sound (K := 3900) (vs := vals3) (by decide +kernel)
lemma pieces4_ok : chain rowsS sS tS 97740 pieces4 = true :=
  chainF_sound (K := 3900) (vs := vals4) (by decide +kernel)
lemma pieces5_ok : chain rowsS sS tS 98982 pieces5 = true :=
  chainF_sound (K := 3900) (vs := vals5) (by decide +kernel)
lemma pieces6_ok : chain rowsS sS tS 99755 pieces6 = true :=
  chainF_sound (K := 3900) (vs := vals6) (by decide +kernel)
lemma pieces7_ok : chain rowsS sS tS 101051 pieces7 = true :=
  chainF_sound (K := 3900) (vs := vals7) (by decide +kernel)
lemma pieces8_ok : chain rowsS sS tS 145508 pieces8 = true :=
  chainF_sound (K := 3900) (vs := vals8) (by decide +kernel)
lemma pieces9_ok : chain rowsS sS tS 149254 pieces9 = true :=
  chainF_sound (K := 3900) (vs := vals9) (by decide +kernel)
lemma pieces_ok : chain rowsS sS tS 0 pieces = true :=
  chain_append pieces0_ok (by decide +kernel) <|
  chain_append pieces1_ok (by decide +kernel) <|
  chain_append pieces2_ok (by decide +kernel) <|
  chain_append pieces3_ok (by decide +kernel) <|
  chain_append pieces4_ok (by decide +kernel) <|
  chain_append pieces5_ok (by decide +kernel) <|
  chain_append pieces6_ok (by decide +kernel) <|
  chain_append pieces7_ok (by decide +kernel) <|
  chain_append pieces8_ok (by decide +kernel) pieces9_ok
lemma pieces_last : lastQ 0 pieces = 200000 := by decide +kernel
lemma far_ok : check sS 1 1 farCuts = true :=
  Fast.checkF_sound (K := 1200) (by decide +kernel)
lemma len_p : pS.length = 81 := by decide +kernel
lemma value_ok : orig (0 :: 0 :: pS) 0 * 2 ^ 50 * 10 ^ 9 + 2 * denS * 5 * msum rowsS * 10 ^ 9
    ≤ 9115582910 * (2 * denS * 2 ^ 50) := by decide +kernel

lemma pair_ineq {r : ℝ} (hr : 0 < r) : ev (sumG (0 :: 0 :: pS) 0) ((r / 2) ^ 2)
    ≤ denS * (V r + corr rowsS r / 2 ^ 50) * (1 + (r / 2) ^ 2) ^ (pS.length + 3) := by
  have hden : (0:ℝ) < denS := by exact_mod_cast den_pos
  have eS := ev_eq s_eq ((r / 2) ^ 2)
  have eT := ev_eq t_eq ((r / 2) ^ 2)
  rw [ev_eq w_eq, len_p]
  have eU : ev (pow [1, 1] 84) ((r / 2) ^ 2) = (1 + (r / 2) ^ 2) ^ (81 + 3) := by
    rw [ev_pow]; simp
  have hU : 0 < (1 + (r / 2) ^ 2) ^ (81 + 3) := by positivity
  simp only [ev_add, ev_smul, ev_cons, eU] at eS eT
  generalize (1 + (r / 2) ^ 2) ^ (81 + 3) = U at eS eT hU ⊢
  push_cast at eS eT
  simp only [zero_add] at eS eT
  have hT : 0 ≤ ev tS ((r / 2) ^ 2) := by
    rw [eT]; positivity
  have key : 0 ≤ ev sS ((r / 2) ^ 2) + 2 * corr rowsS r * ev tS ((r / 2) ^ 2) := by
    by_cases h : r * 100000 < 200000
    · refine chain_sound rows_ok hT pieces_ok (by push_cast; positivity) ?_
      rw [pieces_last]; exact_mod_cast h
    · have h2 : 2 ≤ r := by linarith
      have h3 := check_sound far_ok (x := (r / 2) ^ 2) (by push_cast; nlinarith)
      have h4 := mul_nonneg (corr_far rows_ok h2) hT
      linarith
  refine polyform hr rfl ?_
  rw [eS, eT] at key
  refine key.trans_eq ?_
  ring

/-- The bound, given the statement on directions. -/
theorem energy_of_directions (hT : TenDirections) {N : ℕ} (x : Fin N → E3)
    (hx : Function.Injective x) :
    -(9.115582910 : ℝ) * N ≤ ∑ i, ∑ j ∈ Finset.Ioi i, V (dist (x i) (x j)) := by
  have hden : (0:ℝ) < denS := by exact_mod_cast den_pos
  have h := energy_bound (p := pS)
    (fun k hk => check_sound spec_ok (by simpa using hk)) hden
    (G := fun r => corr rowsS r / 2 ^ 50) (K := 10 * msum rowsS / 2 ^ 50) x hx
    (fun r hr => pair_ineq hr) (by
      have := corr_sum hT rows_geom x hx
      simp only [← Finset.sum_div]
      rw [div_mul_eq_mul_div]
      gcongr)
  refine le_trans ?_ h
  have hv : ((orig (0 :: 0 :: pS) 0 : ℤ) : ℝ) * 2 ^ 50 * 10 ^ 9 + 2 * denS * 5 * msum rowsS * 10 ^ 9
      ≤ 9115582910 * (2 * denS * 2 ^ 50) := by exact_mod_cast value_ok
  have : (orig (0 :: 0 :: pS) 0 : ℝ) / (2 * denS) + 10 * msum rowsS / 2 ^ 50 / 2
      ≤ 9.115582910 := by
    rw [div_add_div _ _ (by positivity) (by norm_num), div_le_iff₀ (by positivity)] <;>
    first
      | nlinarith
      | skip
  exact mul_le_mul_of_nonneg_right (neg_le_neg this) (Nat.cast_nonneg N)

end LJ.Lower
