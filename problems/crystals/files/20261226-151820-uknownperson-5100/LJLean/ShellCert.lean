import LJLean.Energy
import LJLean.Fast
import LJLean.Shell

/-!
# Checking the energy certificate with shell corrections

Distances are measured in units of `10⁻⁵`. A row `(a, b, l, u, L, m)` stands for the shell
function `g` with weight `m / 2⁵⁰`.
-/

open Finset
open scoped RealInnerProductSpace

namespace LJ.Lower

open LJ.Shell

structure Row where
  a : ℤ
  b : ℤ
  l : ℤ
  u : ℤ
  L : ℤ
  m : ℤ

/-- Twice the penalty, valid on a closed interval `[P, Q]`. -/
def pen2 (r : Row) (P Q : ℤ) : ℤ :=
  if P < 91000 then 42 else if P < r.l then 5 else if Q ≤ r.u then 0 else if P < 132000 then 5
    else if P < r.L then 4 else 0

/-- Twice a lower bound for `m g` on `[P, Q]`. -/
def val2 (r : Row) (P Q : ℤ) : ℤ := r.m * ((if r.a ≤ P ∧ Q ≤ r.b then 2 else 0) - pen2 r P Q)

def valS (rows : List Row) (P Q : ℤ) : ℤ := (rows.map fun r => val2 r P Q).sum

/-- `p ≥ 0` on `[A/C, H/D]`, checked on consecutive pieces. -/
def segr (p : List ℤ) (H D A C : ℤ) : List (ℤ × ℤ) → Bool
  | [] => decide (H * C ≤ A * D)
  | (B, E) :: l => decide (0 < E) && testIv p A C B E && segr p H D B E l

lemma segr_sound {p : List ℤ} {H D : ℤ} (hD : 0 < D) {l : List (ℤ × ℤ)} {A C : ℤ}
    (hh : segr p H D A C l = true) (hC : 0 < C) {x : ℝ} (hA : (A:ℝ) ≤ x * C) (hx : x * D < H) :
    0 ≤ ev p x := by
  induction l generalizing A C with
  | nil =>
    simp only [segr, decide_eq_true_eq] at hh
    have h1 : (H:ℝ) * C ≤ A * D := by exact_mod_cast hh
    have h2 : (0:ℝ) < C := by exact_mod_cast hC
    have h3 : (0:ℝ) < D := by exact_mod_cast hD
    have := mul_lt_mul_of_pos_right hx h2
    have := mul_le_mul_of_nonneg_right hA h3.le
    linarith
  | cons be l ih =>
    obtain ⟨B, E⟩ := be
    simp only [segr, Bool.and_eq_true, decide_eq_true_eq] at hh
    obtain ⟨⟨hE, ht⟩, hr⟩ := hh
    by_cases hB : x * E < B
    · exact testIv_sound ht hC hE.le hA hB
    · exact ih hr hE (not_lt.1 hB)

/-- Successive distance intervals starting at `P`. -/
def chain (rows : List Row) (S T : List ℤ) : ℤ → List (ℤ × List (ℤ × ℤ)) → Bool
  | _, [] => true
  | P, (Q, cuts) :: l => decide (0 ≤ P) && decide (P < Q)
      && segr (add S (smul (valS rows P Q) T)) (Q ^ 2) 40000000000 (P ^ 2) 40000000000 cuts
      && chain rows S T Q l

def segF (K : ℕ) (p : List ℤ) (H D A C : ℤ) : List (ℤ × ℤ) → Bool
  | [] => decide (H * C ≤ A * D)
  | (B, E) :: l => decide (0 < E) && Fast.testG K p A C B E && segF K p H D B E l

lemma segF_sound {K : ℕ} {p : List ℤ} {H D A C : ℤ} {l : List (ℤ × ℤ)}
    (h : segF K p H D A C l = true) : segr p H D A C l = true := by
  induction l generalizing A C with
  | nil => exact h
  | cons b l ih =>
    simp only [segF, segr, Bool.and_eq_true] at h ⊢
    exact ⟨⟨h.1.1, Fast.testG_sound h.1.2⟩, ih h.2⟩

/-- As `chain`, with the values `valS` supplied as literals. -/
def chainF (K : ℕ) (rows : List Row) (S T : List ℤ) :
    ℤ → List ℤ → List (ℤ × List (ℤ × ℤ)) → Bool
  | _, _, [] => true
  | _, [], _ :: _ => false
  | P, v :: vs, (Q, cuts) :: l => decide (0 ≤ P) && decide (P < Q) && decide (valS rows P Q = v)
      && segF K (add S (smul v T)) (Q ^ 2) 40000000000 (P ^ 2) 40000000000 cuts
      && chainF K rows S T Q vs l

lemma chainF_sound {K : ℕ} {rows : List Row} {S T : List ℤ} {vs : List ℤ}
    {l : List (ℤ × List (ℤ × ℤ))} {P : ℤ}
    (h : chainF K rows S T P vs l = true) : chain rows S T P l = true := by
  induction l generalizing P vs with
  | nil => rfl
  | cons b l ih =>
    cases vs with
    | nil => simp [chainF] at h
    | cons v vs =>
      simp only [chainF, chain, Bool.and_eq_true, decide_eq_true_eq] at h ⊢
      obtain ⟨⟨⟨h1, h2⟩, h3⟩, h4⟩ := h
      exact ⟨⟨h1, by rw [h2]; exact segF_sound h3⟩, ih h4⟩

def lastQ : ℤ → List (ℤ × List (ℤ × ℤ)) → ℤ
  | P, [] => P
  | _, (Q, _) :: l => lastQ Q l

lemma chain_append {rows : List Row} {S T : List ℤ} {l l' : List (ℤ × List (ℤ × ℤ))} {P Q : ℤ}
    (h : chain rows S T P l = true) (e : lastQ P l = Q) (h' : chain rows S T Q l' = true) :
    chain rows S T P (l ++ l') = true := by
  induction l generalizing P with
  | nil => simp only [lastQ] at e; subst e; exact h'
  | cons b l ih =>
    simp only [chain, Bool.and_eq_true, List.cons_append] at h ⊢
    exact ⟨h.1, ih h.2 e⟩

noncomputable def rowG (r : Row) (x : ℝ) : ℝ :=
  g (r.a / 100000) (r.b / 100000) (r.l / 100000) (r.u / 100000) (r.L / 100000) x

/-- The correction, multiplied by `2⁵⁰`. -/
noncomputable def corr (rows : List Row) (x : ℝ) : ℝ := (rows.map fun r => (r.m:ℝ) * rowG r x).sum

lemma row_val {r : Row} (hm : 0 ≤ r.m) (hl : 91000 ≤ r.l) (hlu : r.l ≤ r.u) (hu : r.u < 132000)
    {P Q : ℤ} {x : ℝ} (h1 : (P:ℝ) ≤ x * 100000) (h2 : x * 100000 < Q) :
    (val2 r P Q : ℝ) ≤ 2 * (r.m * rowG r x) := by
  have hm' : (0:ℝ) ≤ r.m := by exact_mod_cast hm
  have hl' : (91000:ℝ) ≤ r.l := by exact_mod_cast hl
  have hlu' : (r.l:ℝ) ≤ r.u := by exact_mod_cast hlu
  have hu' : (r.u:ℝ) < 132000 := by exact_mod_cast hu
  have e1 : ((if r.a ≤ P ∧ Q ≤ r.b then (2:ℤ) else 0 : ℤ) : ℝ)
      ≤ 2 * (if (r.a / 100000 : ℝ) ≤ x ∧ x ≤ r.b / 100000 then 1 else 0) := by
    by_cases h : r.a ≤ P ∧ Q ≤ r.b
    · have i1 : (r.a:ℝ) ≤ P := by exact_mod_cast h.1
      have i2 : (Q:ℝ) ≤ r.b := by exact_mod_cast h.2
      rw [if_pos h, if_pos ⟨by linarith, by linarith⟩]; norm_num
    · rw [if_neg h]
      split_ifs <;> norm_num
  have e2 : 2 * pen (r.l / 100000) (r.u / 100000) (r.L / 100000) x ≤ (pen2 r P Q : ℝ) := by
    have mono : ∀ y : ℝ, pen (r.l / 100000) (r.u / 100000) (r.L / 100000) y ≤ 21 := by
      intro y; unfold pen; split_ifs <;> norm_num
    unfold pen2
    by_cases p1 : P < 91000
    · rw [if_pos p1]; have := mono x; push_cast; linarith
    have q1 : (91000:ℝ) ≤ P := by exact_mod_cast not_lt.1 p1
    have x1 : ¬ x < 0.91 := by rw [not_lt]; linarith
    rw [if_neg p1]
    unfold pen
    rw [if_neg x1]
    by_cases p2 : P < r.l
    · rw [if_pos p2]; split_ifs <;> norm_num
    have q2 : (r.l:ℝ) ≤ P := by exact_mod_cast not_lt.1 p2
    have x2 : ¬ x < r.l / 100000 := by rw [not_lt]; linarith
    rw [if_neg p2, if_neg x2]
    by_cases p3 : Q ≤ r.u
    · have q3 : (Q:ℝ) ≤ r.u := by exact_mod_cast p3
      rw [if_pos p3, if_pos (by linarith : x ≤ r.u / 100000)]; norm_num
    rw [if_neg p3]
    by_cases p4 : P < 132000
    · rw [if_pos p4]; split_ifs <;> norm_num
    have q4 : (132000:ℝ) ≤ P := by exact_mod_cast not_lt.1 p4
    have x3 : ¬ x ≤ r.u / 100000 := by rw [not_le]; linarith
    have x4 : ¬ x < 1.32 := by rw [not_lt]; linarith
    rw [if_neg p4, if_neg x3, if_neg x4]
    by_cases p5 : P < r.L
    · rw [if_pos p5]; split_ifs <;> norm_num
    have q5 : (r.L:ℝ) ≤ P := by exact_mod_cast not_lt.1 p5
    have x5 : ¬ x < r.L / 100000 := by rw [not_lt]; linarith
    rw [if_neg p5, if_neg x5]; norm_num
  have : (val2 r P Q : ℝ) = r.m * (((if r.a ≤ P ∧ Q ≤ r.b then (2:ℤ) else 0 : ℤ) : ℝ) - pen2 r P Q) := by
    unfold val2; push_cast; ring
  rw [this, rowG, g]
  have := mul_le_mul_of_nonneg_left (sub_le_sub e1 e2) hm'
  linarith

def rowsOK (rows : List Row) : Bool := rows.all fun r =>
  decide (0 ≤ r.m) && decide (91000 ≤ r.l) && decide (r.l ≤ r.u) && decide (r.u < 132000)
    && decide (132000 ≤ r.L) && decide (r.L ≤ 200000)

lemma corr_val {rows : List Row} (h : rowsOK rows = true) {P Q : ℤ} {x : ℝ}
    (h1 : (P:ℝ) ≤ x * 100000) (h2 : x * 100000 < Q) :
    (valS rows P Q : ℝ) ≤ 2 * corr rows x := by
  induction rows with
  | nil => simp [valS, corr]
  | cons r l ih =>
    simp only [rowsOK, List.all_cons, Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨⟨⟨⟨⟨a1, a2⟩, a3⟩, a4⟩, _⟩, _⟩, hl⟩ := h
    have i1 := row_val a1 a2 a3 a4 h1 h2
    have i2 := ih hl
    have e1 : valS (r :: l) P Q = val2 r P Q + valS l P Q := by simp [valS]
    have e2 : corr (r :: l) x = r.m * rowG r x + corr l x := by simp [corr]
    rw [e1, e2, Int.cast_add]
    linarith

lemma corr_far {rows : List Row} (h : rowsOK rows = true) {x : ℝ} (hx : 2 ≤ x) :
    0 ≤ corr rows x := by
  induction rows with
  | nil => simp [corr]
  | cons r l ih =>
    simp only [rowsOK, List.all_cons, Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨⟨⟨⟨⟨a1, a2⟩, a3⟩, a4⟩, a5⟩, a6⟩, hl⟩ := h
    have := ih hl
    have a1' : (0:ℝ) ≤ r.m := by exact_mod_cast a1
    have a3' : (r.l:ℝ) ≤ r.u := by exact_mod_cast a3
    have a4' : (r.u:ℝ) < 132000 := by exact_mod_cast a4
    have a6' : (r.L:ℝ) ≤ 200000 := by exact_mod_cast a6
    have hg : 0 ≤ rowG r x := by
      unfold rowG g pen
      rw [if_neg (by linarith : ¬ x < 0.91), if_neg (by linarith : ¬ x < r.l / 100000),
        if_neg (by linarith : ¬ x ≤ r.u / 100000), if_neg (by linarith : ¬ x < 1.32),
        if_neg (by linarith : ¬ x < r.L / 100000), sub_zero]
      split_ifs <;> norm_num
    simp only [corr, List.map_cons, List.sum_cons] at this ⊢
    have := mul_nonneg a1' hg
    linarith

lemma chain_sound {rows : List Row} (hr : rowsOK rows = true) {S T : List ℤ} {x : ℝ}
    (hT : 0 ≤ ev T ((x / 2) ^ 2)) {l : List (ℤ × List (ℤ × ℤ))} {P : ℤ}
    (h : chain rows S T P l = true) (h1 : (P:ℝ) ≤ x * 100000) (h2 : x * 100000 < lastQ P l) :
    0 ≤ ev S ((x / 2) ^ 2) + 2 * corr rows x * ev T ((x / 2) ^ 2) := by
  induction l generalizing P with
  | nil => simp only [lastQ] at h2; linarith
  | cons qc l ih =>
    obtain ⟨Q, cuts⟩ := qc
    simp only [chain, Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨⟨hP, hPQ⟩, hs⟩, hc⟩ := h
    by_cases hx : x * 100000 < Q
    · have hP' : (0:ℝ) ≤ P := by exact_mod_cast hP
      have := segr_sound (by norm_num) hs (by norm_num) (x := (x / 2) ^ 2)
        (by push_cast; nlinarith) (by push_cast; nlinarith)
      rw [ev_add, ev_smul] at this
      have k := mul_le_mul_of_nonneg_right (corr_val hr h1 hx) hT
      linarith
    · exact ih hc (not_lt.1 hx) h2

/-- `V(r) + G(r) ≥ h(r)` in polynomial form. Here `U = (1+y)^m` and `W = Σ …` is the numerator of
the positive definite function. -/
lemma polyform {d v y U W x : ℝ} (hx : 0 < x) (hy : y = (x / 2) ^ 2)
    (h : 0 ≤ (d * 2 ^ 51 * (U - 128 * y ^ 3 * U) - 2 ^ 51 * 4096 * y ^ 6 * W)
      + 2 * v * (d * 4096 * y ^ 6 * U)) :
    W ≤ d * (V x + v / 2 ^ 50) * U := by
  have e6 : x ^ 6 = 64 * y ^ 3 := by rw [hy]; ring
  have e12 : x ^ 12 = 4096 * y ^ 6 := by rw [hy]; ring
  have h12 : 0 < x ^ 12 := by positivity
  have hV : V x * x ^ 12 = 1 - 2 * x ^ 6 := by unfold V; field_simp
  have : (2:ℝ) ^ 51 * x ^ 12 * W ≤ 2 ^ 51 * x ^ 12 * (d * (V x + v / 2 ^ 50) * U) := by
    have e : (2:ℝ) ^ 51 * x ^ 12 * (d * (V x + v / 2 ^ 50) * U)
        = d * 2 ^ 51 * (V x * x ^ 12) * U + 2 * v * d * x ^ 12 * U := by ring
    rw [e, hV, e6, e12]
    linarith
  exact le_of_mul_le_mul_left this (by positivity)

def rowGeom (r : Row) : Bool :=
  decide (91000 < r.a) && decide (r.a < r.b) && decide (r.b ≤ 100420) && decide (91000 ≤ r.l)
  && decide (r.l ≤ r.u) && decide (r.u < 132000) && decide (132000 ≤ r.L) && decide (0 ≤ r.m)
  && decide ((2 * r.b ^ 2) * (4096 - 2231) ≤ 4096 * r.l ^ 2)
  && decide (4096 * (r.a ^ 2 + r.b ^ 2) - 2 * 2231 * r.a * r.b ≤ 4096 * r.l ^ 2)
  && decide (4096 * r.u ^ 2 ≤ (2 * r.a ^ 2) * (4096 - 1859))
  && decide (1859 * r.b ≤ 4096 * r.a)
  && decide ((2 * r.b ^ 2) * (4096 + 428) ≤ 4096 * r.L ^ 2)
  && decide (4 * r.b ^ 2 * 91000 ^ 2 - 91000 ^ 4 + 4 * (r.b ^ 2 - r.a ^ 2) ^ 2 < 4 * 91000 ^ 4)
  && decide (1382 * (4 * r.b ^ 2 * 132000 ^ 2 - 132000 ^ 4) + 4000 * (r.b ^ 2 - r.a ^ 2) ^ 2
      < 4000 * 91000 ^ 2 * 132000 ^ 2)

lemma rowGeom_sound {r : Row} (h : rowGeom r = true) :
    0 ≤ r.m ∧ RowOK (r.a / 100000) (r.b / 100000) (r.l / 100000) (r.u / 100000) (r.L / 100000) := by
  simp only [rowGeom, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨a1, a2⟩, a3⟩, a4⟩, a5⟩, a6⟩, a7⟩, a8⟩, b1⟩, b2⟩, b3⟩, b4⟩, b5⟩, b6⟩, b7⟩ := h
  have a1 : (91000:ℝ) < r.a := by exact_mod_cast a1
  have a2 : (r.a:ℝ) < r.b := by exact_mod_cast a2
  have a3 : (r.b:ℝ) ≤ 100420 := by exact_mod_cast a3
  have a4 : (91000:ℝ) ≤ r.l := by exact_mod_cast a4
  have a5 : (r.l:ℝ) ≤ r.u := by exact_mod_cast a5
  have a6 : (r.u:ℝ) < 132000 := by exact_mod_cast a6
  have a7 : (132000:ℝ) ≤ r.L := by exact_mod_cast a7
  have b1 : (2 * (r.b:ℝ) ^ 2) * (4096 - 2231) ≤ 4096 * r.l ^ 2 := by exact_mod_cast b1
  have b2 : 4096 * ((r.a:ℝ) ^ 2 + r.b ^ 2) - 2 * 2231 * r.a * r.b ≤ 4096 * r.l ^ 2 := by
    exact_mod_cast b2
  have b3 : 4096 * (r.u:ℝ) ^ 2 ≤ (2 * r.a ^ 2) * (4096 - 1859) := by exact_mod_cast b3
  have b4 : 1859 * (r.b:ℝ) ≤ 4096 * r.a := by exact_mod_cast b4
  have b5 : (2 * (r.b:ℝ) ^ 2) * (4096 + 428) ≤ 4096 * r.L ^ 2 := by exact_mod_cast b5
  have b6 : 4 * (r.b:ℝ) ^ 2 * 91000 ^ 2 - 91000 ^ 4 + 4 * (r.b ^ 2 - r.a ^ 2) ^ 2 < 4 * 91000 ^ 4 := by
    exact_mod_cast b6
  have b7 : 1382 * (4 * (r.b:ℝ) ^ 2 * 132000 ^ 2 - 132000 ^ 4) + 4000 * (r.b ^ 2 - r.a ^ 2) ^ 2
      < 4000 * 91000 ^ 2 * 132000 ^ 2 := by exact_mod_cast b7
  refine ⟨a8, ⟨by linarith, by linarith, by linarith, by linarith, by linarith, by linarith,
    by linarith, by linarith, by linarith, by linarith, by linarith, by linarith, ?_, ?_⟩⟩
  · ring_nf at b6 ⊢; linarith
  · ring_nf at b7 ⊢; linarith

def msum (rows : List Row) : ℤ := (rows.map Row.m).sum

lemma corr_sum (hT : TenDirections) {rows : List Row} (h : rows.all rowGeom = true) {N : ℕ}
    (x : Fin N → E3) (hx : Function.Injective x) :
    ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), corr rows (dist (x i) (x j)) ≤ 10 * msum rows * N := by
  induction rows with
  | nil => simp [corr, msum]
  | cons r l ih =>
    simp only [List.all_cons, Bool.and_eq_true] at h
    obtain ⟨hm, hr⟩ := rowGeom_sound h.1
    have hm' : (0:ℝ) ≤ r.m := by exact_mod_cast hm
    have h1 := mul_le_mul_of_nonneg_left (shell_sum hT hr x hx) hm'
    have h2 := ih h.2
    have e1 : msum (r :: l) = r.m + msum l := by simp [msum]
    have e2 : ∀ y, corr (r :: l) y = r.m * rowG r y + corr l y := fun y => by simp [corr]
    simp only [e1, e2, sum_add_distrib, ← mul_sum, Int.cast_add]
    simp only [rowG]
    linarith

end LJ.Lower
