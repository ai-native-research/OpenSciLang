import LJLean.Cells
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.Complex.ExponentialBounds

/-! Correctness of the programs in `Cells.lean`. -/

open Complex (I)

namespace LJ.Dual

/-! ### Positivity on `[-1, 1]` -/

lemma hs_spec (s : ℤ) (l : List ℤ) (x : ℝ) :
    0 < (hs s l).2 ∧ ev (hs s l).1 x = (hs s l).2 * ev l ((x + s) / 2) := by
  induction l with
  | nil => simp [hs]
  | cons a l ih =>
    obtain ⟨h1, h2⟩ := ih
    refine ⟨by simp only [hs]; positivity, ?_⟩
    simp only [hs, ev_add, ev_smul, ev_cons, ev_nil, h2]
    push_cast; ring

lemma abs_ev_le (l : List ℤ) {x : ℝ} (hx : |x| ≤ 1) : |ev l x| ≤ absSum l := by
  induction l with
  | nil => simp [absSum]
  | cons a l ih =>
    have h : (((if 0 ≤ a then a else -a : ℤ)) : ℝ) = |(a : ℝ)| := by
      split_ifs with h
      · rw [abs_of_nonneg (by exact_mod_cast h)]
      · rw [abs_of_neg (by exact_mod_cast not_le.1 h)]; push_cast; ring
    rw [ev_cons, absSum, Int.cast_add, h]
    calc |(a:ℝ) + x * ev l x| ≤ |(a:ℝ)| + |x| * |ev l x| := by
          rw [← abs_mul]; exact abs_add_le _ _
      _ ≤ _ := by nlinarith [abs_nonneg x, abs_nonneg (ev l x)]

lemma quick_sound {p : List ℤ} (h : quick p = true) {x : ℝ} (hx : |x| ≤ 1) : 0 ≤ ev p x := by
  cases p with
  | nil => simp
  | cons a l =>
    have h1 : (absSum l : ℝ) ≤ a := by exact_mod_cast of_decide_eq_true h
    have h2 := abs_ev_le l hx
    have h3 : |x * ev l x| ≤ absSum l := by
      rw [abs_mul]; nlinarith [abs_nonneg x, abs_nonneg (ev l x)]
    rw [ev_cons]; linarith [(abs_le.1 h3).1]

lemma pos_sound {f : ℕ} {p : List ℤ} (h : pos f p = true) {x : ℝ} (hx : |x| ≤ 1) :
    0 ≤ ev p x := by
  induction f generalizing p x with
  | zero => exact quick_sound h hx
  | succ f ih =>
    simp only [pos, Bool.or_eq_true, Bool.and_eq_true] at h
    rcases h with h | ⟨h1, h2⟩
    · exact quick_sound h hx
    · have hx' := abs_le.1 hx
      by_cases h0 : 0 ≤ x
      · have h3 := ih h1 (x := 2 * x - 1) (abs_le.2 ⟨by linarith, by linarith⟩)
        obtain ⟨hp, he⟩ := hs_spec 1 p (2 * x - 1)
        rw [he] at h3
        have := nonneg_of_mul_nonneg_right h3 (by exact_mod_cast hp)
        convert this using 2; push_cast; ring
      · have h3 := ih h2 (x := 2 * x + 1) (abs_le.2 ⟨by linarith, by linarith⟩)
        obtain ⟨hp, he⟩ := hs_spec (-1) p (2 * x + 1)
        rw [he] at h3
        have := nonneg_of_mul_nonneg_right h3 (by exact_mod_cast hp)
        convert this using 2; push_cast; ring

/-! ### Taylor polynomials -/

/-- `∑_{j<m} l!/(l+j)! ζ^j`. -/
noncomputable def E : ℕ → ℕ → ℂ → ℂ
  | 0, _, _ => 0
  | m + 1, l, ζ => 1 + ζ / (l + 1) * E m (l + 1) ζ

lemma E_eq (m l : ℕ) (ζ : ℂ) :
    ζ ^ l / l.factorial * E m l ζ = ∑ j ∈ Finset.range m, ζ ^ (l + j) / (l + j).factorial := by
  induction m generalizing l with
  | zero => simp only [E, mul_zero, Finset.range_zero, Finset.sum_empty]
  | succ m ih =>
    rw [Finset.sum_range_succ', E]
    have h := ih (l + 1)
    have e : ∀ j, l + (j + 1) = l + 1 + j := fun j => by omega
    have h3 : ∑ j ∈ Finset.range m, ζ ^ (l + (j + 1)) / ((l + (j + 1)).factorial : ℂ)
        = ∑ j ∈ Finset.range m, ζ ^ (l + 1 + j) / ((l + 1 + j).factorial : ℂ) :=
      Finset.sum_congr rfl fun j _ => by rw [e j]
    rw [h3, ← h, Nat.factorial_succ, add_zero]
    have h1 : (l.factorial : ℂ) ≠ 0 := by exact_mod_cast l.factorial_ne_zero
    have h2 : (l + 1 : ℂ) ≠ 0 := by exact_mod_cast l.succ_ne_zero
    push_cast
    field_simp
    ring

lemma E_zero (m : ℕ) (ζ : ℂ) : E m 0 ζ = ∑ j ∈ Finset.range m, ζ ^ j / j.factorial := by
  have h := E_eq m 0 ζ
  simp only [pow_zero, Nat.factorial_zero, Nat.cast_one, div_one, one_mul, zero_add] at h
  exact h

lemma tl_length (m : ℕ) (n x y : ℤ) : (tl m n x y).length = m := by
  induction m generalizing x y with
  | zero => rfl
  | succ m ih => simp [tl, ih]

lemma g_pos (m l : ℕ) : 0 < g m l := by
  induction m generalizing l with
  | zero => simp [g]
  | succ m ih => simp only [g, Q]; have := ih (l + 1); positivity

lemma ev_sw_tl (m l : ℕ) (n x y : ℤ) (T : ℝ) :
    ev (sw (tl m n x y) l) T
      = g m l * (((y : ℂ) + x * I) * E m l ((n * T / Q : ℝ) * I)).im := by
  induction m generalizing l x y with
  | zero => simp [tl, sw, E]
  | succ m ih =>
    have hQ : (Q : ℝ) ≠ 0 := by simp [Q]
    have hl : (l + 1 : ℝ) ≠ 0 := by positivity
    simp only [tl, sw, ev_cons, tl_length, ih, E, g]
    set e := E m (l + 1) ((n * T / Q : ℝ) * I)
    have h2 : (((n * T / Q : ℝ) : ℂ) * I) / (l + 1) = ((n * T / Q / (l + 1) : ℝ) : ℂ) * I := by
      push_cast; ring
    rw [h2]
    simp only [Complex.mul_im, Complex.add_re, Complex.add_im, Complex.mul_re,
      Complex.intCast_re, Complex.intCast_im, Complex.I_re, Complex.I_im, Complex.ofReal_re,
      Complex.ofReal_im, Complex.one_re, Complex.one_im]
    push_cast
    field_simp
    ring

lemma ev_sw_add (L L' : List ℤ) (h : L.length = L'.length) (l : ℕ) (T : ℝ) :
    ev (sw (add L L') l) T = ev (sw L l) T + ev (sw L' l) T := by
  have hlen : ∀ (A B : List ℤ), A.length = B.length → (add A B).length = A.length := by
    intro A
    induction A with
    | nil => intro B hB; cases B <;> simp_all [add]
    | cons a A ih => intro B hB; cases B with
      | nil => simp at hB
      | cons b B => simp only [List.length_cons, add] at hB ⊢; rw [ih B (by omega)]
  induction L generalizing L' l with
  | nil => cases L' <;> simp_all [add, sw]
  | cons a L ih => cases L' with
    | nil => simp at h
    | cons b L' =>
      have h' : L.length = L'.length := by simpa using h
      simp only [add, sw, ev_cons, ih L' h', hlen L L' h', ← h']
      push_cast; ring

lemma gN_eq : gN = g N 0 := by decide +kernel
lemma gs_eq : gs = sw (List.replicate N 1) 0 := by decide +kernel

lemma sw_length (L : List ℤ) (l : ℕ) : (sw L l).length = L.length := by
  induction L generalizing l with
  | nil => rfl
  | cons a L ih => simp [sw, ih]

lemma zw_eq (L : List ℤ) (l : ℕ) : zw L (sw (List.replicate L.length 1) l) = sw L l := by
  induction L generalizing l with
  | nil => rfl
  | cons a L ih => simp [sw, zw, ih, List.replicate_succ]

lemma zw_gs {L : List ℤ} (h : L.length = N) : zw L gs = sw L 0 := by
  rw [gs_eq, ← h, zw_eq]

/-! ### Fixed-point states -/

noncomputable def val (z : ℤ × ℤ) : ℂ := ((z.1 / U : ℝ) : ℂ) + ((z.2 / U : ℝ) : ℂ) * I

noncomputable def u : ℝ := 1 / 2 ^ 80

def Good (z : ℤ × ℤ) (θ e : ℝ) : Prop := ‖val z - Complex.exp (θ * I)‖ ≤ e

lemma norm_le_abs (a b : ℝ) : ‖(a : ℂ) + b * I‖ ≤ |a| + |b| := by
  refine (norm_add_le _ _).trans ?_
  simp

lemma div_U (a : ℤ) : |((a / U : ℤ) : ℝ) / U - a / U / U| ≤ u := by
  have hU : (0:ℤ) < U := by norm_num [U]
  have h1 := Int.emod_nonneg a hU.ne'
  have h2 := Int.emod_lt_of_pos a hU
  have h3 := Int.emod_add_mul_ediv a U
  have hU' : (0:ℝ) < U := by exact_mod_cast hU
  have h1' : (0:ℝ) ≤ (a % U : ℤ) := by exact_mod_cast h1
  have h2' : ((a % U : ℤ) : ℝ) < U := by exact_mod_cast h2
  have h3' : ((a % U : ℤ) : ℝ) + U * (a / U : ℤ) = a := by exact_mod_cast h3
  have e : ((a / U : ℤ) : ℝ) / U - a / U / U = -(((a % U : ℤ) : ℝ) / U / U) := by
    rw [← h3']; field_simp; ring
  have hu : u = 1 / U := by norm_num [u, U]
  rw [e, abs_neg, abs_of_nonneg (by positivity), hu]
  gcongr
  rw [div_le_one hU']; exact h2'.le

lemma cm_val (z w : ℤ × ℤ) : ‖val (cm z w) - val z * val w‖ ≤ 2 * u := by
  have h1 := div_U (z.1 * w.1 - z.2 * w.2)
  have h2 := div_U (z.1 * w.2 + z.2 * w.1)
  have hU : (U : ℂ) ≠ 0 := by norm_num [U]
  have e : val (cm z w) - val z * val w
      = (((((z.1 * w.1 - z.2 * w.2) / U : ℤ) : ℝ) / U - (z.1 * w.1 - z.2 * w.2 : ℤ) / U / U : ℝ) : ℂ)
      + ((((z.1 * w.2 + z.2 * w.1) / U : ℤ) : ℝ) / U - (z.1 * w.2 + z.2 * w.1 : ℤ) / U / U : ℝ) * I := by
    simp only [val, cm]
    push_cast
    have := Complex.I_sq
    field_simp
    linear_combination (-(z.2 * w.2 : ℂ)) * this
  rw [e]
  refine (norm_le_abs _ _).trans ?_
  linarith

lemma good_cm {z w : ℤ × ℤ} {θ φ e : ℝ} (hz : Good z θ e) (hw : Good w φ (9 * u))
    (he : e ≤ 1 / 100) : Good (cm z w) (θ + φ) (e + 12 * u) := by
  unfold Good at *
  have hu : 0 < u := by unfold u; positivity
  have hu1 : u ≤ 1 := by unfold u; norm_num
  have he0 : 0 ≤ e := (norm_nonneg _).trans hz
  have n2 : ‖Complex.exp (θ * I)‖ = 1 := Complex.norm_exp_ofReal_mul_I θ
  have n3 : ‖Complex.exp (φ * I)‖ = 1 := Complex.norm_exp_ofReal_mul_I φ
  have nw : ‖val w‖ ≤ 1 + 9 * u := by
    calc ‖val w‖ = ‖Complex.exp (φ * I) + (val w - Complex.exp (φ * I))‖ := by congr 1; ring
      _ ≤ _ := (norm_add_le _ _).trans (by rw [n3]; linarith)
  have ex : Complex.exp ((θ + φ : ℝ) * I) = Complex.exp (θ * I) * Complex.exp (φ * I) := by
    rw [← Complex.exp_add]; congr 1; push_cast; ring
  have e1 : val (cm z w) - Complex.exp ((θ + φ : ℝ) * I)
      = (val (cm z w) - val z * val w) + (val z - Complex.exp (θ * I)) * val w
        + Complex.exp (θ * I) * (val w - Complex.exp (φ * I)) := by rw [ex]; ring
  rw [e1]
  refine (norm_add₃_le).trans ?_
  rw [norm_mul, norm_mul, n2, one_mul]
  have h1 := cm_val z w
  have h2 : ‖val z - Complex.exp (θ * I)‖ * ‖val w‖ ≤ e * (1 + 9 * u) :=
    mul_le_mul hz nw (norm_nonneg _) he0
  nlinarith

lemma E_norm {m : ℕ} {t : ℝ} (ht : |t| ≤ 1) : ‖E m 0 (t * I)‖ ≤ 3 := by
  rw [E_zero]
  refine (norm_sum_le _ _).trans ?_
  have : ∀ j ∈ Finset.range m, ‖((t:ℂ) * I) ^ j / (j.factorial : ℂ)‖ = |t| ^ j / j.factorial := by
    intro j _; simp
  rw [Finset.sum_congr rfl this]
  have h1 := Real.sum_le_exp_of_nonneg (abs_nonneg t) m
  have h2 := Real.exp_le_exp.2 ht
  linarith [Real.exp_one_lt_d9]

lemma E_exp {m : ℕ} (hm : 2 ≤ m) {t : ℝ} (ht : |t| ≤ 3 / 2) :
    ‖Complex.exp (t * I) - E m 0 (t * I)‖ ≤ |t| ^ m / m.factorial * 2 := by
  rw [E_zero]
  have := Complex.exp_bound' (x := t * I) (n := m) (by
    simp only [norm_mul, Complex.norm_real, Complex.norm_I, mul_one, Real.norm_eq_abs]
    rw [div_le_iff₀ (by positivity)]
    have : (2:ℝ) ≤ m := by exact_mod_cast hm
    push_cast; linarith)
  simpa using this

/-- The accuracy of one Taylor expansion. -/
noncomputable def η (e : ℝ) : ℝ := 1 / 2 ^ 41 + 3 * e

lemma taylor {z : ℤ × ℤ} {θ e : ℝ} (hz : Good z θ e) {t : ℝ} (ht : |t| ≤ 3 / 4) :
    ‖val z * E N 0 (t * I) - Complex.exp ((θ + t : ℝ) * I)‖ ≤ η e := by
  unfold Good at hz
  have he0 : 0 ≤ e := (norm_nonneg _).trans hz
  have ex : Complex.exp ((θ + t : ℝ) * I) = Complex.exp (θ * I) * Complex.exp (t * I) := by
    rw [← Complex.exp_add]; congr 1; push_cast; ring
  have e1 : val z * E N 0 (t * I) - Complex.exp ((θ + t : ℝ) * I)
      = (val z - Complex.exp (θ * I)) * E N 0 (t * I)
        - Complex.exp (θ * I) * (Complex.exp (t * I) - E N 0 (t * I)) := by rw [ex]; ring
  rw [e1]
  refine (norm_sub_le _ _).trans ?_
  rw [norm_mul, norm_mul, Complex.norm_exp_ofReal_mul_I, one_mul]
  have h1 := E_norm (m := N) (ht.trans (by norm_num))
  have h2 := E_exp (m := N) (by norm_num [N]) (ht.trans (by norm_num))
  have h3 : |t| ^ N ≤ (3 / 4) ^ N := pow_le_pow_left₀ (abs_nonneg _) ht _
  have h4 : |t| ^ N / N.factorial * 2 ≤ 1 / 2 ^ 41 := by
    have : (N.factorial : ℝ) = 87178291200 := by norm_num [N, Nat.factorial]
    rw [this]; simp only [N] at h3 ⊢
    norm_num at h3 ⊢; linarith
  have h5 := mul_le_mul hz h1 (norm_nonneg _) he0
  unfold η; linarith

/-! ### One cell -/

/-- `512 k³ F(k)` at `k = κ / 8`. -/
noncomputable def Phi (D : ℤ) (S : List Shell) (κ : ℝ) : ℝ :=
  κ ^ 3 + 8 * κ ^ 2 * (S.map fun s => (s.A / q : ℝ) * Real.sin (κ * (s.n / Q : ℝ))).sum
    - 512 * (D / q) * Real.sin (κ * ((6 * q : ℤ) / Q : ℝ))
    + 384 * (D / q) * κ * Real.cos (κ * ((6 * q : ℤ) / Q : ℝ))

lemma sumS_length (N : ℕ) (S : List Shell) (Z : List (ℤ × ℤ)) : (sumS N S Z).length = N := by
  have hlen : ∀ (A B : List ℤ), A.length = B.length → (add A B).length = A.length := by
    intro A
    induction A with
    | nil => intro B hB; cases B <;> simp_all [add]
    | cons a A ih => intro B hB; cases B with
      | nil => simp at hB
      | cons b B => simp only [List.length_cons, add] at hB ⊢; rw [ih B (by omega)]
  induction S generalizing Z with
  | nil => simp [sumS, tl_length]
  | cons s S ih => cases Z with
    | nil => simp [sumS, tl_length]
    | cons z Z => rw [sumS, hlen _ _ (by rw [tl_length, ih]), tl_length]

/-- Shell data: nonnegative weight, radius at most `6`, correct rotation. -/
def ShellOK (s : Shell) : Prop :=
  0 ≤ s.A ∧ 0 ≤ s.n ∧ s.n ≤ 6 * q ∧ Good (s.wc, s.ws) (2 * (s.n / Q : ℝ)) (9 * u) ∧
    s.pc = pack (tl N s.n 0 s.A) ∧ s.ps = pack (tl N s.n s.A 0)

def States (S : List Shell) (Z : List (ℤ × ℤ)) (κ e : ℝ) : Prop :=
  List.Forall₂ (fun s z => ShellOK s ∧ Good z (κ * (s.n / Q : ℝ)) e) S Z

lemma angle_le {n : ℤ} (h0 : 0 ≤ n) (h : n ≤ 6 * q) {T : ℝ} (hT : |T| ≤ 1) :
    |(n * T / Q : ℝ)| ≤ 3 / 4 := by
  have h0' : (0:ℝ) ≤ n := by exact_mod_cast h0
  have h' : (n:ℝ) ≤ 6 * q := by exact_mod_cast h
  have hQ : (Q:ℝ) = 8 * q := by norm_num [Q, q]
  have hq : (0:ℝ) < q := by norm_num [q]
  rw [abs_div, abs_mul, abs_of_nonneg h0', hQ, abs_of_pos (by positivity : (0:ℝ) < 8 * q),
    div_le_iff₀ (by positivity)]
  nlinarith [abs_nonneg T]

lemma val_smul (A : ℤ) (z : ℤ × ℤ) :
    ((A * z.1 : ℤ) : ℂ) + ((A * z.2 : ℤ) : ℂ) * I = (A * U : ℝ) * val z := by
  have hU : (U : ℂ) ≠ 0 := by norm_num [U]
  simp only [val]; push_cast; field_simp

lemma sin_term {A n : ℤ} (h0 : 0 ≤ n) (h : n ≤ 6 * q) {z : ℤ × ℤ} {κ e T : ℝ}
    (hz : Good z (κ * (n / Q : ℝ)) e) (hT : |T| ≤ 1) :
    |ev (sw (tl N n (A * z.2) (A * z.1)) 0) T
      - g N 0 * (A * U) * Real.sin ((κ + T) * (n / Q : ℝ))| ≤ g N 0 * (|(A:ℝ)| * U) * η e := by
  have h1 := taylor hz (angle_le h0 h hT)
  have hg : (0:ℝ) < g N 0 := by exact_mod_cast g_pos N 0
  have hU : (0:ℝ) < U := by norm_num [U]
  have ha : κ * (n / Q : ℝ) + n * T / Q = (κ + T) * (n / Q : ℝ) := by ring
  rw [ha] at h1
  rw [ev_sw_tl, val_smul, mul_assoc (((A * U : ℝ)) : ℂ), Complex.im_ofReal_mul]
  have h2 := (Complex.abs_im_le_norm _).trans h1
  rw [Complex.sub_im, Complex.exp_ofReal_mul_I_im] at h2
  rw [show ∀ a b c d : ℝ, a * (b * c) - a * b * d = a * b * (c - d) by intros; ring, abs_mul,
    abs_mul, abs_mul, abs_of_pos hg, abs_of_pos hU]
  exact mul_le_mul_of_nonneg_left h2 (by positivity)

lemma cos_term {A n : ℤ} (h0 : 0 ≤ n) (h : n ≤ 6 * q) {z : ℤ × ℤ} {κ e T : ℝ}
    (hz : Good z (κ * (n / Q : ℝ)) e) (hT : |T| ≤ 1) :
    |ev (sw (tl N n (A * z.1) (-(A * z.2))) 0) T
      - g N 0 * (A * U) * Real.cos ((κ + T) * (n / Q : ℝ))| ≤ g N 0 * (|(A:ℝ)| * U) * η e := by
  have h1 := taylor hz (angle_le h0 h hT)
  have hg : (0:ℝ) < g N 0 := by exact_mod_cast g_pos N 0
  have hU : (0:ℝ) < U := by norm_num [U]
  have ha : κ * (n / Q : ℝ) + n * T / Q = (κ + T) * (n / Q : ℝ) := by ring
  rw [ha] at h1
  have hv : ((-(A * z.2) : ℤ) : ℂ) + ((A * z.1 : ℤ) : ℂ) * I = (A * U : ℝ) * (I * val z) := by
    rw [mul_left_comm, ← val_smul]
    push_cast; linear_combination (-(A * z.2 : ℂ)) * Complex.I_sq
  rw [ev_sw_tl, hv, mul_assoc (((A * U : ℝ)) : ℂ), Complex.im_ofReal_mul, mul_assoc I,
    Complex.I_mul_im]
  have h2 := (Complex.abs_re_le_norm _).trans h1
  rw [Complex.sub_re, Complex.exp_ofReal_mul_I_re] at h2
  rw [show ∀ a b c d : ℝ, a * (b * c) - a * b * d = a * b * (c - d) by intros; ring, abs_mul,
    abs_mul, abs_mul, abs_of_pos hg, abs_of_pos hU]
  exact mul_le_mul_of_nonneg_left h2 (by positivity)

lemma sum_term {S : List Shell} {Z : List (ℤ × ℤ)} {κ e T : ℝ} (h : States S Z κ e)
    (hT : |T| ≤ 1) :
    |ev (sw (sumS N S Z) 0) T
      - g N 0 * U * (S.map fun s => (s.A : ℝ) * Real.sin ((κ + T) * (s.n / Q : ℝ))).sum|
      ≤ g N 0 * U * (S.map fun s => (s.A : ℝ)).sum * η e := by
  induction h with
  | nil => simp [sumS, ev_sw_tl]
  | @cons s z S Z h1 h2 ih =>
    obtain ⟨⟨hA, h0, h6, -, -⟩, hz⟩ := h1
    have h3 := sin_term (A := s.A) h0 h6 hz hT
    rw [sumS, ev_sw_add _ _ (by rw [tl_length, sumS_length])]
    rw [abs_of_nonneg (by exact_mod_cast hA : (0:ℝ) ≤ s.A)] at h3
    simp only [List.map_cons, List.sum_cons]
    rw [abs_le] at h3 ih ⊢
    constructor <;> nlinarith [h3.1, h3.2, ih.1, ih.2]

lemma states_nonneg {S : List Shell} {Z : List (ℤ × ℤ)} {κ e : ℝ} (h : States S Z κ e) :
    0 ≤ (S.map fun s => (s.A : ℝ)).sum := by
  induction h with
  | nil => simp
  | @cons s z S Z h1 h2 ih =>
    have : (0:ℝ) ≤ s.A := by exact_mod_cast h1.1.1
    simp only [List.map_cons, List.sum_cons]; linarith

/-- Error of the state after `j` rotations, when `M = 2 j + 1`. -/
noncomputable def eM (M : ℤ) : ℝ := 10 * (M + 1) * u

theorem cell_sound {D sA : ℤ} {S : List Shell} {M : ℤ} {z6 : ℤ × ℤ} {Z : List (ℤ × ℤ)}
    (hD : 0 ≤ D) (hM : 0 ≤ M) (hA : ((S.map fun s => (s.A : ℝ)).sum) = sA)
    (hZ : States S Z M (eM M)) (h6 : Good z6 (M * ((6 * q : ℤ) / Q : ℝ)) (eM M))
    (hp : pos 14 (cellPoly D sA (sumS N S Z) M z6) = true) {T : ℝ} (hT : |T| ≤ 1) :
    0 ≤ Phi D S (M + T) := by
  have hq : (0:ℝ) < q := by norm_num [q]
  have hU : (0:ℝ) < U := by norm_num [U]
  have hg : (0:ℝ) < g N 0 := by exact_mod_cast g_pos N 0
  have hu : 0 < u := by unfold u; positivity
  have hM' : (0:ℝ) ≤ M := by exact_mod_cast hM
  have hD' : (0:ℝ) ≤ D := by exact_mod_cast hD
  have q0 : (0:ℤ) ≤ 6 * q := by norm_num [q]
  have a1 := sum_term hZ hT
  have a2 := sin_term (A := -512 * D) q0 le_rfl h6 hT
  have a3 := cos_term (A := 384 * D) q0 le_rfl h6 hT
  have hsA : (0:ℝ) ≤ sA := hA ▸ states_nonneg hZ
  rw [hA] at a1
  have p := pos_sound hp hT
  rw [cellPoly, zw_gs (sumS_length N S Z), zw_gs (tl_length _ _ _ _), zw_gs (tl_length _ _ _ _),
    gN_eq] at p
  simp only [ev_add, ev_mul, ev_cons, ev_nil] at p
  have hη : 0 < η (eM M) := by unfold η eM; positivity
  have b2 : |((-512 * D : ℤ) : ℝ)| = 512 * D := by
    push_cast; rw [neg_mul, abs_neg, abs_of_nonneg (by positivity)]
  have b3 : |((384 * D : ℤ) : ℝ)| = 384 * D := by
    push_cast; rw [abs_of_nonneg (by positivity)]
  rw [b2] at a2; rw [b3] at a3
  set P1 := ev (sw (sumS N S Z) 0) T
  set P2 := ev (sw (tl N (6 * q) (-512 * D * z6.2) (-512 * D * z6.1)) 0) T
  set P3 := ev (sw (tl N (6 * q) (384 * D * z6.1) (-(384 * D * z6.2))) 0) T
  set s1 := (S.map fun s => (s.A : ℝ) * Real.sin ((M + T) * (s.n / Q : ℝ))).sum
  have hs1 : (S.map fun s => (s.A / q : ℝ) * Real.sin ((M + T) * (s.n / Q : ℝ))).sum = s1 / q := by
    rw [div_eq_mul_inv, ← List.sum_map_mul_right]
    congr 1; refine List.map_congr_left fun s _ => ?_
    ring
  unfold Phi
  rw [hs1]
  set s2 := Real.sin ((M + T) * ((6 * q : ℤ) / Q : ℝ))
  set c2 := Real.cos ((M + T) * ((6 * q : ℤ) / Q : ℝ))
  have hT' := abs_le.1 hT
  set κ : ℝ := M + T with hκ
  set G : ℝ := ((g N 0 : ℤ) : ℝ)
  have hκ1 : |κ| ≤ M + 1 := abs_le.2 ⟨by linarith, by linarith⟩
  have hηU : (U:ℝ) * η (eM M) = 2 ^ 39 + 30 * (M + 1) := by
    unfold η eM u; norm_num [U]; ring
  have c1 : |8 * κ ^ 2 * (P1 - G * U * s1)| ≤ 8 * (M + 1) ^ 2 * (G * U * sA * η (eM M)) := by
    rw [abs_mul, abs_of_nonneg (by positivity : 0 ≤ 8 * κ ^ 2)]
    have : κ ^ 2 ≤ (M + 1) ^ 2 := sq_le_sq' (abs_le.1 hκ1).1 (abs_le.1 hκ1).2
    gcongr
  have c3 : |κ * (P3 - G * ((384 * D : ℤ) * U) * c2)|
      ≤ (M + 1) * (G * (384 * D * U) * η (eM M)) := by
    rw [abs_mul]; gcongr
  have key : 0 ≤ G * U * q * (κ ^ 3 + 8 * κ ^ 2 * (s1 / q) - 512 * (D / q) * s2
      + 384 * (D / q) * κ * c2) := by
    have e : G * U * q * (κ ^ 3 + 8 * κ ^ 2 * (s1 / q) - 512 * (D / q) * s2
      + 384 * (D / q) * κ * c2) = G * U * q * κ ^ 3 + 8 * κ ^ 2 * (G * U * s1)
        + G * ((-512 * D : ℤ) * U) * s2 + κ * (G * ((384 * D : ℤ) * U) * c2) := by
      push_cast; field_simp; ring
    rw [e]
    have k1 := (abs_le.1 c1).2
    have k2 := (abs_le.1 a2).2
    have k3 := (abs_le.1 c3).2
    have e4 : 8 * (M + 1) ^ 2 * (G * U * sA * η (eM M)) + G * (512 * D * U) * η (eM M)
        + (M + 1) * (G * (384 * D * U) * η (eM M))
        = (8 * (M + 1) ^ 2 * sA + (512 + 384 * (M + 1)) * D) * G * (2 ^ 39 + 30 * (M + 1)) := by
      rw [← hηU]; ring
    push_cast at p
    have p' : 0 ≤ G * U * q * κ ^ 3 - (8 * (M + 1) ^ 2 * sA + (512 + 384 * (M + 1)) * D) * G
        * (2 ^ 39 + 30 * (M + 1)) + 8 * κ ^ 2 * P1 + P2 + κ * P3 := by
      refine p.trans_eq ?_
      rw [hκ]; ring
    rw [← e4] at p'
    linarith
  exact nonneg_of_mul_nonneg_right key (by positivity)

lemma eM_succ (M : ℤ) : eM M + 12 * u ≤ eM (M + 2) := by
  have hu : 0 < u := by unfold u; positivity
  unfold eM; push_cast; nlinarith

lemma states_step {S : List Shell} {Z : List (ℤ × ℤ)} {M : ℤ} (h : States S Z M (eM M))
    (he : eM M ≤ 1 / 100) : States S (step S Z) (M + 2 : ℤ) (eM (M + 2)) := by
  unfold States at *
  induction h with
  | nil => exact List.Forall₂.nil
  | @cons s z S Z h1 h2 ih =>
    refine List.Forall₂.cons ⟨h1.1, ?_⟩ ih
    have := good_cm h1.2 h1.1.2.2.2.1 he
    unfold Good at this ⊢
    refine le_trans (le_of_eq ?_) (this.trans (eM_succ M))
    congr 4; push_cast; ring

/-! ### Packed coefficients -/

lemma pack_add (L L' : List ℤ) : pack (add L L') = pack L + pack L' := by
  induction L generalizing L' with
  | nil => simp [add, pack]
  | cons a L ih => cases L' with
    | nil => simp [add, pack]
    | cons b L' => simp only [add, pack, ih]; ring

lemma pack_tl (m : ℕ) (n x y x' y' c s : ℤ) :
    pack (tl m n (c * x + s * x') (c * y + s * y')) = c * pack (tl m n x y) + s * pack (tl m n x' y') := by
  induction m generalizing x y x' y' with
  | zero => simp [tl, pack]
  | succ m ih =>
    simp only [tl, pack]
    have h1 : (c * y + s * y') * n = c * (y * n) + s * (y' * n) := by ring
    have h2 : -((c * x + s * x') * n) = c * -(x * n) + s * -(x' * n) := by ring
    rw [h1, h2, ih]; ring

lemma unpack_pack (L : List ℤ) (h : ∀ a ∈ L, |a| < 2 ^ 639) : unpack L.length (pack L) = L := by
  have hB : B = 2 * 2 ^ 639 := by rw [B]; exact pow_succ' 2 639
  induction L with
  | nil => rfl
  | cons a L ih =>
    have h1 := abs_lt.1 (h a (by simp))
    have h2 : (a + B * pack L + 2 ^ 639) = (a + 2 ^ 639) + B * pack L := by ring
    simp only [List.length_cons, unpack, pack, h2, Int.add_mul_emod_self_left]
    rw [Int.add_mul_ediv_left _ _ (by rw [hB]; positivity),
      Int.emod_eq_of_lt (by linarith) (by rw [hB]; linarith),
      Int.ediv_eq_zero_of_lt (by linarith) (by rw [hB]; linarith), zero_add,
      ih fun b hb => h b (by simp [hb])]
    simp

lemma mem_add {K K' : ℤ} : ∀ {L L' : List ℤ}, (∀ a ∈ L, |a| ≤ K) → (∀ a ∈ L', |a| ≤ K') →
    0 ≤ K → 0 ≤ K' → ∀ a ∈ add L L', |a| ≤ K + K'
  | [], L', _, h', h0, _, a, ha => by
    have := h' a (by simpa [add] using ha); linarith
  | x :: L, [], h, _, _, h0, a, ha => by
    have := h a (by simpa [add] using ha); linarith
  | x :: L, y :: L', h, h', h0, h0', a, ha => by
    simp only [add, List.mem_cons] at ha
    rcases ha with rfl | ha
    · exact (abs_add_le _ _).trans (add_le_add (h x (by simp)) (h' y (by simp)))
    · exact mem_add (fun b hb => h b (by simp [hb])) (fun b hb => h' b (by simp [hb])) h0 h0' a ha

lemma mem_tl {K r : ℤ} (hr : 1 ≤ r) (m : ℕ) {n x y : ℤ} (hn : |n| ≤ r) (hK : 0 ≤ K) (hx : |x| ≤ K)
    (hy : |y| ≤ K) : ∀ a ∈ tl m n x y, |a| ≤ K * r ^ m := by
  induction m generalizing x y K with
  | zero => simp [tl]
  | succ m ih =>
    intro a ha
    simp only [tl, List.mem_cons] at ha
    rcases ha with rfl | ha
    · exact hx.trans (le_mul_of_one_le_right hK (one_le_pow₀ hr))
    · have h := ih (K := K * r) (x := y * n) (y := -(x * n)) (by positivity)
        (by rw [abs_mul]; gcongr) (by rw [abs_neg, abs_mul]; gcongr) a ha
      rw [pow_succ']; linarith

lemma good_int {z : ℤ × ℤ} {θ e : ℝ} (hz : Good z θ e) (he : e ≤ 1 / 100) :
    |z.1| ≤ 2 * U ∧ |z.2| ≤ 2 * U := by
  have hU : (0:ℝ) < U := by norm_num [U]
  have h1 : ‖val z‖ ≤ 2 := by
    calc ‖val z‖ = ‖(val z - Complex.exp (θ * I)) + Complex.exp (θ * I)‖ := by congr 1; ring
      _ ≤ _ := norm_add_le _ _
      _ ≤ 2 := by rw [Complex.norm_exp_ofReal_mul_I]; unfold Good at hz; linarith
  have h2 := (Complex.abs_re_le_norm _).trans h1
  have h3 := (Complex.abs_im_le_norm _).trans h1
  simp only [val, Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im, Complex.ofReal_re,
    Complex.ofReal_im, Complex.I_re, Complex.I_im, mul_zero, mul_one, sub_zero, add_zero,
    zero_add, abs_div, abs_of_pos hU, div_le_iff₀ hU] at h2 h3
  exact ⟨by exact_mod_cast h2, by exact_mod_cast h3⟩

lemma sumP_eq {S : List Shell} {Z : List (ℤ × ℤ)} {κ e : ℝ} (h : States S Z κ e) :
    sumP S Z = pack (sumS N S Z) := by
  induction h with
  | nil => simp only [sumP, sumS]; decide +kernel
  | @cons s z S Z h1 h2 ih =>
    obtain ⟨⟨-, -, -, -, hc, hs⟩, -⟩ := h1
    rw [sumP, sumS, pack_add, ih, hc, hs, ← pack_tl]
    congr 3 <;> ring

lemma sumS_mem {S : List Shell} {Z : List (ℤ × ℤ)} {κ e : ℝ} (h : States S Z κ e)
    (he : e ≤ 1 / 100) :
    0 ≤ (S.map Shell.A).sum ∧
      ∀ a ∈ sumS N S Z, |a| ≤ (S.map Shell.A).sum * (2 * U) * (6 * q) ^ N := by
  have hU : 0 < U := by norm_num [U]
  have hq : 1 ≤ 6 * q := by norm_num [q]
  induction h with
  | nil =>
    refine ⟨by simp, fun a ha => ?_⟩
    simpa using mem_tl (K := 0) hq N (n := 0) (x := 0) (y := 0) (by simp; linarith)
      le_rfl (by simp) (by simp) a ha
  | @cons s z S Z h1 h2 ih =>
    obtain ⟨⟨hA, h0, h6, -, -⟩, hz⟩ := h1
    obtain ⟨g1, g2⟩ := good_int hz he
    simp only [List.map_cons, List.sum_cons]
    refine ⟨by linarith [ih.1], fun a ha => ?_⟩
    have e1 : (s.A + (S.map Shell.A).sum) * (2 * U) * (6 * q) ^ N
        = s.A * (2 * U) * (6 * q) ^ N + (S.map Shell.A).sum * (2 * U) * (6 * q) ^ N := by ring
    rw [e1]
    refine mem_add (mem_tl hq N (by rw [abs_of_nonneg h0]; exact h6) (by positivity) ?_ ?_) ih.2
      (by positivity) (mul_nonneg (mul_nonneg ih.1 (by positivity)) (by positivity)) a ha
    · rw [abs_mul, abs_of_nonneg hA]; gcongr
    · rw [abs_mul, abs_of_nonneg hA]; gcongr

lemma unpack_eq {S : List Shell} {Z : List (ℤ × ℤ)} {κ e : ℝ} (h : States S Z κ e)
    (he : e ≤ 1 / 100) (hb : (S.map Shell.A).sum * (2 * U) * (6 * q) ^ N < 2 ^ 639) :
    unpack N (sumP S Z) = sumS N S Z := by
  have h1 := unpack_pack (sumS N S Z) fun a ha => ((sumS_mem h he).2 a ha).trans_lt hb
  rwa [sumS_length, ← sumP_eq h] at h1

theorem run_sound {D sA : ℤ} {w6 : ℤ × ℤ} {S : List Shell} (hD : 0 ≤ D)
    (hA : ((S.map fun s => (s.A : ℝ)).sum) = sA)
    (hb : (S.map Shell.A).sum * (2 * U) * (6 * q) ^ N < 2 ^ 639)
    (h6 : Good w6 (2 * ((6 * q : ℤ) / Q : ℝ)) (9 * u)) :
    ∀ (m : ℕ) (M : ℤ) (z6 : ℤ × ℤ) (Z : List (ℤ × ℤ)), 0 ≤ M → eM (M + 2 * m) ≤ 1 / 100 →
      States S Z M (eM M) → Good z6 (M * ((6 * q : ℤ) / Q : ℝ)) (eM M) →
      run D sA w6 S m M z6 Z = true →
      ∀ κ : ℝ, M - 1 ≤ κ → κ ≤ M + 2 * m - 1 → (m ≠ 0) → 0 ≤ Phi D S κ := by
  have hu : 0 < u := by unfold u; positivity
  intro m
  induction m with
  | zero => intro _ _ _ _ _ _ _ _ _ _ _ h; exact absurd rfl h
  | succ m ih =>
    intro M z6 Z hM he hZ hz hr κ h1 h2 _
    simp only [run, Bool.and_eq_true] at hr
    have hM' : (0:ℝ) ≤ M := by exact_mod_cast hM
    have he' : eM M ≤ 1 / 100 := by
      refine le_trans ?_ he
      unfold eM; push_cast; nlinarith [mul_nonneg (Nat.cast_nonneg (α := ℝ) m) hu.le]
    rw [unpack_eq hZ he' hb] at hr
    by_cases hκ : κ ≤ M + 1
    · have := cell_sound hD hM hA hZ hz hr.1 (T := κ - M)
        (abs_le.2 ⟨by linarith, by linarith⟩)
      simpa using this
    · have hm : m ≠ 0 := by rintro rfl; push_cast at h2; exact hκ (by linarith)
      refine ih (M + 2) _ _ (by omega) (le_trans (le_of_eq ?_) he) (states_step hZ he') ?_ hr.2 κ
        (by push_cast; linarith) (by push_cast at h2 ⊢; linarith) hm
      · congr 1; push_cast; ring
      · have := good_cm hz h6 he'
        unfold Good at this ⊢
        refine le_trans (le_of_eq ?_) (this.trans (eM_succ M))
        congr 4; push_cast; ring

/-! ### Starting values -/

/-- Value at `1`. -/
def ev1 : List ℤ → ℤ
  | [] => 0
  | a :: l => a + ev1 l

def chk0 (n : ℤ) (z : ℤ × ℤ) : Bool :=
  let G := g 24 0
  let c := ev1 (sw (tl 24 n 1 0) 0)
  let s := ev1 (sw (tl 24 n 0 1) 0)
  decide (-7 * G ≤ 5 * (G * z.1 - U * c)) && decide (5 * (G * z.1 - U * c) ≤ 7 * G) &&
  decide (-7 * G ≤ 5 * (G * z.2 - U * s)) && decide (5 * (G * z.2 - U * s) ≤ 7 * G)

def init : List Shell → List (ℤ × ℤ) → Bool
  | s :: S, z :: Z => chk0 s.n z && decide (0 ≤ s.A) && decide (0 ≤ s.n) && decide (s.n ≤ 6 * q)
      && decide (cm z z = (s.wc, s.ws))
      && decide (s.pc = pack (tl N s.n 0 s.A)) && decide (s.ps = pack (tl N s.n s.A 0)) && init S Z
  | [], [] => true
  | _, _ => false

lemma ev1_eq (l : List ℤ) : (ev1 l : ℝ) = ev l 1 := by
  induction l with
  | nil => simp [ev1]
  | cons a l ih => simp [ev1, ih]

lemma chk0_sound {n : ℤ} {z : ℤ × ℤ} (h0 : 0 ≤ n) (h : n ≤ 6 * q) (hc : chk0 n z = true) :
    Good z (n / Q : ℝ) (3 * u) := by
  simp only [chk0, Bool.and_eq_true, decide_eq_true_eq] at hc
  obtain ⟨⟨⟨c1, c2⟩, c3⟩, c4⟩ := hc
  have hG : (0:ℝ) < g 24 0 := by exact_mod_cast g_pos 24 0
  have hU : (0:ℝ) < U := by norm_num [U]
  have hu : u = 1 / U := by norm_num [u, U]
  have e1 := ev_sw_tl 24 0 n 1 0 1
  have e2 := ev_sw_tl 24 0 n 0 1 1
  rw [← ev1_eq] at e1 e2
  have ht := angle_le h0 h (T := 1) (by simp)
  have he := E_exp (m := 24) (by norm_num) (ht.trans (by norm_num))
  simp only [mul_one] at e1 e2 ht he
  set ε := E 24 0 ((n / Q : ℝ) * I)
  have e1' : (ev1 (sw (tl 24 n 1 0) 0) : ℝ) = g 24 0 * ε.re := by rw [e1]; simp
  have e2' : (ev1 (sw (tl 24 n 0 1) 0) : ℝ) = g 24 0 * ε.im := by rw [e2]; simp
  have key : ∀ a : ℤ, ∀ x : ℝ, ∀ w : ℤ, (w : ℝ) = g 24 0 * x → -7 * g 24 0 ≤ 5 * (g 24 0 * a - U * w) →
      5 * (g 24 0 * a - U * w) ≤ 7 * g 24 0 → |(a / U : ℝ) - x| ≤ 7 / 5 * u := by
    intro a x w hw k1 k2
    have k1' : -7 * (g 24 0 : ℝ) ≤ 5 * (g 24 0 * a - U * w) := by exact_mod_cast k1
    have k2' : 5 * (g 24 0 * a - U * w) ≤ 7 * (g 24 0 : ℝ) := by exact_mod_cast k2
    rw [hw] at k1' k2'
    have k3 : -7 ≤ 5 * (a - U * x) := by
      refine le_of_mul_le_mul_left ?_ hG; linarith
    have k4 : 5 * (a - U * x) ≤ 7 := by
      refine le_of_mul_le_mul_left ?_ hG; linarith
    have e : (a / U : ℝ) - x = (a - U * x) * u := by rw [hu]; field_simp
    have hu' : 0 < u := by rw [hu]; positivity
    rw [e, abs_mul, abs_of_pos hu']
    refine mul_le_mul_of_nonneg_right (abs_le.2 ⟨by linarith, by linarith⟩) hu'.le
  have r1 := key _ _ _ e1' c1 c2
  have r2 := key _ _ _ e2' c3 c4
  have r3 : ‖val z - ε‖ ≤ 14 / 5 * u := by
    have : val z - ε = ((z.1 / U - ε.re : ℝ) : ℂ) + ((z.2 / U - ε.im : ℝ) : ℂ) * I := by
      apply Complex.ext <;> simp [val]
    rw [this]; refine (norm_le_abs _ _).trans ?_; linarith
  have r4 : |(n / Q : ℝ)| ^ 24 / (Nat.factorial 24 : ℝ) * 2 ≤ 1 / 5 * u := by
    have h3 : |(n / Q : ℝ)| ^ 24 ≤ (3 / 4) ^ 24 := pow_le_pow_left₀ (abs_nonneg _) ht _
    have : (Nat.factorial 24 : ℝ) = 620448401733239439360000 := by norm_num [Nat.factorial]
    rw [this]; unfold u; norm_num at h3 ⊢; linarith
  unfold Good
  have : val z - Complex.exp ((n / Q : ℝ) * I)
      = (val z - ε) - (Complex.exp ((n / Q : ℝ) * I) - ε) := by ring
  rw [this]
  refine (norm_sub_le _ _).trans ?_
  linarith

lemma good_sq {z : ℤ × ℤ} {θ : ℝ} (hz : Good z θ (3 * u)) : Good (cm z z) (2 * θ) (9 * u) := by
  unfold Good at *
  have hu : 0 < u := by unfold u; positivity
  have hu1 : u ≤ 1 / 100 := by unfold u; norm_num
  have n2 : ‖Complex.exp (θ * I)‖ = 1 := Complex.norm_exp_ofReal_mul_I θ
  have ex : Complex.exp ((2 * θ : ℝ) * I) = Complex.exp (θ * I) * Complex.exp (θ * I) := by
    rw [← Complex.exp_add]; congr 1; push_cast; ring
  have nz : ‖val z + Complex.exp (θ * I)‖ ≤ 2 + 3 * u := by
    calc _ = ‖(val z - Complex.exp (θ * I)) + Complex.exp (θ * I) + Complex.exp (θ * I)‖ := by
          congr 1; ring
      _ ≤ _ := norm_add₃_le
      _ ≤ _ := by rw [n2]; linarith
  have e1 : val (cm z z) - Complex.exp ((2 * θ : ℝ) * I) = (val (cm z z) - val z * val z)
      + (val z - Complex.exp (θ * I)) * (val z + Complex.exp (θ * I)) := by rw [ex]; ring
  rw [e1]
  refine (norm_add_le _ _).trans ?_
  rw [norm_mul]
  have h1 := cm_val z z
  have h2 := mul_le_mul hz nz (norm_nonneg _) (by positivity)
  nlinarith

lemma init_sound {S : List Shell} {Z : List (ℤ × ℤ)} (h : init S Z = true) :
    States S Z 1 (eM 1) := by
  have hu : 0 < u := by unfold u; positivity
  induction S generalizing Z with
  | nil => cases Z with
    | nil => exact List.Forall₂.nil
    | cons z Z => simp [init] at h
  | cons s S ih => cases Z with
    | nil => simp [init] at h
    | cons z Z =>
      simp only [init, Bool.and_eq_true, decide_eq_true_eq] at h
      obtain ⟨⟨⟨⟨⟨⟨⟨h1, h2⟩, h3⟩, h4⟩, h5⟩, h7⟩, h8⟩, h6⟩ := h
      have g1 := chk0_sound h3 h4 h1
      refine List.Forall₂.cons ⟨⟨h2, h3, h4, h5 ▸ good_sq g1, h7, h8⟩, ?_⟩ (ih h6)
      unfold Good at *
      rw [one_mul]
      refine g1.trans ?_
      unfold eM; push_cast; linarith

/-! ### Iterating the state -/

lemma adv_sound {w6 : ℤ × ℤ} {S : List Shell}
    (h6 : Good w6 (2 * ((6 * q : ℤ) / Q : ℝ)) (9 * u)) :
    ∀ (m : ℕ) (M : ℤ) (z6 : ℤ × ℤ) (Z : List (ℤ × ℤ)), 0 ≤ M → eM (M + 2 * m) ≤ 1 / 100 →
      States S Z M (eM M) → Good z6 (M * ((6 * q : ℤ) / Q : ℝ)) (eM M) →
      States S (adv w6 S m z6 Z).2 (M + 2 * m : ℤ) (eM (M + 2 * m)) ∧
      Good (adv w6 S m z6 Z).1 ((M + 2 * m : ℤ) * ((6 * q : ℤ) / Q : ℝ)) (eM (M + 2 * m)) := by
  have hu : 0 < u := by unfold u; positivity
  intro m
  induction m with
  | zero => intro M z6 Z _ _ h1 h2; simp only [adv, Nat.cast_zero, mul_zero, add_zero]; exact ⟨h1, h2⟩
  | succ m ih =>
    intro M z6 Z hM he hZ hz
    have hM' : (0:ℝ) ≤ M := by exact_mod_cast hM
    have he' : eM M ≤ 1 / 100 := by
      refine le_trans ?_ he
      unfold eM; push_cast; nlinarith [mul_nonneg (Nat.cast_nonneg (α := ℝ) m) hu.le]
    have e : M + 2 * ((m + 1 : ℕ) : ℤ) = M + 2 + 2 * m := by push_cast; ring
    rw [e] at he ⊢
    refine ih (M + 2) _ _ (by omega) he (states_step hZ he') ?_
    have := good_cm hz h6 he'
    unfold Good at this ⊢
    refine le_trans (le_of_eq ?_) (this.trans (eM_succ M))
    congr 4; push_cast; ring

/-! ### Frequencies near zero -/

def sum0 (N : ℕ) : List Shell → List ℤ
  | s :: S => add (tl N s.n 0 s.A) (sum0 N S)
  | [] => tl N 0 0 0

def zeroPoly (D sA : ℤ) (S : List Shell) : List ℤ :=
  let G := g N 0
  let G' := G / 2 ^ 41
  add [0, 0, 0, G * q, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -(512 * D * G'), -(384 * D * G'),
      -(8 * sA * G')]
    (add (mul [0, 0, 8] (sw (sum0 N S) 0))
      (add (sw (tl N (6 * q) 0 (-512 * D)) 0) (mul [0, 1] (sw (tl N (6 * q) (384 * D) 0) 0))))

lemma term0 {n : ℤ} (h0 : 0 ≤ n) (h : n ≤ 6 * q) {κ : ℝ} (hκ0 : 0 ≤ κ) (hκ : κ ≤ 2) :
    ‖E N 0 ((n * κ / Q : ℝ) * I) - Complex.exp ((κ * (n / Q : ℝ) : ℝ) * I)‖ ≤ κ ^ 14 / 2 ^ 41 := by
  have h1 := angle_le h0 h (T := 1) (by simp)
  have e : (n * κ / Q : ℝ) = κ * (n * 1 / Q) := by ring
  have h2 : |(n * κ / Q : ℝ)| ≤ κ * (3 / 4) := by
    rw [e, abs_mul, abs_of_nonneg hκ0]; gcongr
  have h3 := E_exp (m := N) (by norm_num [N]) (h2.trans (by linarith))
  rw [show κ * (n / Q : ℝ) = n * κ / Q by ring, norm_sub_rev]
  refine h3.trans ?_
  have h4 : |(n * κ / Q : ℝ)| ^ N ≤ (κ * (3 / 4)) ^ N := pow_le_pow_left₀ (abs_nonneg _) h2 _
  have : (N.factorial : ℝ) = 87178291200 := by norm_num [N, Nat.factorial]
  rw [this]; simp only [N, mul_pow] at h4 ⊢
  have h5 : 0 ≤ κ ^ 14 := by positivity
  norm_num at h4 ⊢; linarith

lemma sin0 {A n : ℤ} (h0 : 0 ≤ n) (h : n ≤ 6 * q) {κ : ℝ} (hκ0 : 0 ≤ κ) (hκ : κ ≤ 2) :
    |ev (sw (tl N n 0 A) 0) κ - g N 0 * A * Real.sin (κ * (n / Q : ℝ))|
      ≤ g N 0 * |(A:ℝ)| * (κ ^ 14 / 2 ^ 41) := by
  have hg : (0:ℝ) < g N 0 := by exact_mod_cast g_pos N 0
  have h2 := (Complex.abs_im_le_norm _).trans (term0 h0 h hκ0 hκ)
  rw [Complex.sub_im, Complex.exp_ofReal_mul_I_im] at h2
  rw [ev_sw_tl]
  have : (((A:ℂ) + ((0:ℤ):ℂ) * I) * E N 0 ((n * κ / Q : ℝ) * I)).im
      = A * (E N 0 ((n * κ / Q : ℝ) * I)).im := by simp
  rw [this, ← mul_assoc, ← mul_sub, abs_mul, abs_mul, abs_of_pos hg]
  exact mul_le_mul_of_nonneg_left h2 (by positivity)

lemma cos0 {A n : ℤ} (h0 : 0 ≤ n) (h : n ≤ 6 * q) {κ : ℝ} (hκ0 : 0 ≤ κ) (hκ : κ ≤ 2) :
    |ev (sw (tl N n A 0) 0) κ - g N 0 * A * Real.cos (κ * (n / Q : ℝ))|
      ≤ g N 0 * |(A:ℝ)| * (κ ^ 14 / 2 ^ 41) := by
  have hg : (0:ℝ) < g N 0 := by exact_mod_cast g_pos N 0
  have h2 := (Complex.abs_re_le_norm _).trans (term0 h0 h hκ0 hκ)
  rw [Complex.sub_re, Complex.exp_ofReal_mul_I_re] at h2
  rw [ev_sw_tl]
  have : ((((0:ℤ):ℂ) + (A:ℂ) * I) * E N 0 ((n * κ / Q : ℝ) * I)).im
      = A * (E N 0 ((n * κ / Q : ℝ) * I)).re := by simp
  rw [this, ← mul_assoc, ← mul_sub, abs_mul, abs_mul, abs_of_pos hg]
  exact mul_le_mul_of_nonneg_left h2 (by positivity)

lemma sum0_length (N : ℕ) (S : List Shell) : (sum0 N S).length = N := by
  have hlen : ∀ (A B : List ℤ), A.length = B.length → (add A B).length = A.length := by
    intro A
    induction A with
    | nil => intro B hB; cases B <;> simp_all [add]
    | cons a A ih => intro B hB; cases B with
      | nil => simp at hB
      | cons b B => simp only [List.length_cons, add] at hB ⊢; rw [ih B (by omega)]
  induction S with
  | nil => simp [sum0, tl_length]
  | cons s S ih => rw [sum0, hlen _ _ (by rw [tl_length, ih]), tl_length]

lemma sum0_spec {S : List Shell} (hS : ∀ s ∈ S, ShellOK s) {κ : ℝ} (hκ0 : 0 ≤ κ) (hκ : κ ≤ 2) :
    |ev (sw (sum0 N S) 0) κ
      - g N 0 * (S.map fun s => (s.A : ℝ) * Real.sin (κ * (s.n / Q : ℝ))).sum|
      ≤ g N 0 * (S.map fun s => (s.A : ℝ)).sum * (κ ^ 14 / 2 ^ 41) := by
  induction S with
  | nil => simp [sum0, ev_sw_tl]
  | cons s S ih =>
    obtain ⟨hA, h0, h6, -, -⟩ := hS s (by simp)
    have h3 := sin0 (A := s.A) h0 h6 hκ0 hκ
    have ih := ih fun t ht => hS t (by simp [ht])
    rw [sum0, ev_sw_add _ _ (by rw [tl_length, sum0_length])]
    rw [abs_of_nonneg (by exact_mod_cast hA : (0:ℝ) ≤ s.A)] at h3
    simp only [List.map_cons, List.sum_cons]
    rw [abs_le] at h3 ih ⊢
    constructor <;> nlinarith [h3.1, h3.2, ih.1, ih.2]

lemma ev_take3 {p : List ℤ} (h : p.take 3 = [0, 0, 0]) (x : ℝ) :
    ev p x = x ^ 3 * ev (p.drop 3) x := by
  match p, h with
  | a :: b :: c :: l, h =>
    simp only [List.take_succ_cons, List.take_zero, List.cons.injEq, and_true] at h
    obtain ⟨rfl, rfl, rfl⟩ := h
    simp; ring

theorem zero_sound {D sA : ℤ} {S : List Shell} (hD : 0 ≤ D)
    (hA : ((S.map fun s => (s.A : ℝ)).sum) = sA) (hS : ∀ s ∈ S, ShellOK s)
    (h1 : (zeroPoly D sA S).take 3 = [0, 0, 0])
    (h2 : testIv ((zeroPoly D sA S).drop 3) 0 1 2 1 = true) {κ : ℝ} (hκ0 : 0 ≤ κ) (hκ : κ < 2) :
    0 ≤ Phi D S κ := by
  have hq : (0:ℝ) < q := by norm_num [q]
  have hg : (0:ℝ) < g N 0 := by exact_mod_cast g_pos N 0
  have hD' : (0:ℝ) ≤ D := by exact_mod_cast hD
  have q0 : (0:ℤ) ≤ 6 * q := by norm_num [q]
  have hG : (g N 0 : ℤ) = 2 ^ 41 * (g N 0 / 2 ^ 41) := by decide +kernel
  have hG' : ((g N 0 : ℤ) : ℝ) = 2 ^ 41 * ((g N 0 / 2 ^ 41 : ℤ) : ℝ) := by exact_mod_cast hG
  have a1 := sum0_spec hS hκ0 hκ.le
  have a2 := sin0 (A := -512 * D) q0 le_rfl hκ0 hκ.le
  have a3 := cos0 (A := 384 * D) q0 le_rfl hκ0 hκ.le
  rw [hA] at a1
  have p : 0 ≤ ev (zeroPoly D sA S) κ := by
    rw [ev_take3 h1]
    exact mul_nonneg (by positivity)
      (testIv_sound h2 (by norm_num) (by norm_num) (by simpa using hκ0) (by simpa using hκ))
  simp only [zeroPoly, ev_add, ev_mul, ev_cons, ev_nil] at p
  have b2 : |((-512 * D : ℤ) : ℝ)| = 512 * D := by
    push_cast; rw [neg_mul, abs_neg, abs_of_nonneg (by positivity)]
  have b3 : |((384 * D : ℤ) : ℝ)| = 384 * D := by
    push_cast; rw [abs_of_nonneg (by positivity)]
  rw [b2] at a2; rw [b3] at a3
  set P1 := ev (sw (sum0 N S) 0) κ
  set P2 := ev (sw (tl N (6 * q) 0 (-512 * D)) 0) κ
  set P3 := ev (sw (tl N (6 * q) (384 * D) 0) 0) κ
  set s1 := (S.map fun s => (s.A : ℝ) * Real.sin (κ * (s.n / Q : ℝ))).sum
  have hs1 : (S.map fun s => (s.A / q : ℝ) * Real.sin (κ * (s.n / Q : ℝ))).sum = s1 / q := by
    rw [div_eq_mul_inv, ← List.sum_map_mul_right]
    congr 1; refine List.map_congr_left fun s _ => ?_
    ring
  unfold Phi
  rw [hs1]
  set s2 := Real.sin (κ * ((6 * q : ℤ) / Q : ℝ))
  set c2 := Real.cos (κ * ((6 * q : ℤ) / Q : ℝ))
  set G : ℝ := ((g N 0 : ℤ) : ℝ)
  set G' : ℝ := ((g N 0 / 2 ^ 41 : ℤ) : ℝ) with hGd
  have key : 0 ≤ G * q * (κ ^ 3 + 8 * κ ^ 2 * (s1 / q) - 512 * (D / q) * s2
      + 384 * (D / q) * κ * c2) := by
    have e : G * q * (κ ^ 3 + 8 * κ ^ 2 * (s1 / q) - 512 * (D / q) * s2
      + 384 * (D / q) * κ * c2) = G * q * κ ^ 3 + 8 * κ ^ 2 * (G * s1)
        + G * (-512 * D : ℤ) * s2 + κ * (G * (384 * D : ℤ) * c2) := by
      push_cast; field_simp; ring
    rw [e]
    have k1 := mul_le_mul_of_nonneg_left (abs_le.1 a1).2 (by positivity : 0 ≤ 8 * κ ^ 2)
    have k2 := (abs_le.1 a2).2
    have k3 := mul_le_mul_of_nonneg_left (abs_le.1 a3).2 hκ0
    have e1 : G * sA * (κ ^ 14 / 2 ^ 41) = G' * sA * κ ^ 14 := by rw [hG']; ring
    have e2 : G * (512 * D) * (κ ^ 14 / 2 ^ 41) = G' * (512 * D) * κ ^ 14 := by rw [hG']; ring
    have e3 : G * (384 * D) * (κ ^ 14 / 2 ^ 41) = G' * (384 * D) * κ ^ 14 := by rw [hG']; ring
    rw [e1] at k1; rw [e2] at k2; rw [e3] at k3
    simp only [Int.cast_neg, Int.cast_mul, ← hGd] at p
    push_cast at p k2 k3 ⊢
    linarith
  exact nonneg_of_mul_nonneg_right key (by positivity)

/-! ### High frequencies -/

theorem tail_sound {D sA : ℤ} {S : List Shell} (hD : 0 ≤ D)
    (hA : ((S.map fun s => (s.A : ℝ)).sum) = sA) (hS : ∀ s ∈ S, ShellOK s) {K : ℝ} (hK : 2560 ≤ K)
    (h : 0 ≤ 100 * (K * q - 8 * sA) - 16 * D) {κ : ℝ} (hκ : K ≤ κ) : 0 ≤ Phi D S κ := by
  have hq : (0:ℝ) < q := by norm_num [q]
  have hD' : (0:ℝ) ≤ D := by exact_mod_cast hD
  have h1 : -(sA / q : ℝ) ≤ (S.map fun s => (s.A / q : ℝ) * Real.sin (κ * (s.n / Q : ℝ))).sum := by
    rw [← hA]
    clear hA h
    induction S with
    | nil => simp
    | cons s S ih =>
      have ih := ih fun t ht => hS t (by simp [ht])
      have h0 : (0:ℝ) ≤ s.A := by exact_mod_cast (hS s (by simp)).1
      have h2 : -(s.A / q : ℝ) ≤ (s.A / q : ℝ) * Real.sin (κ * (s.n / Q : ℝ)) := by
        nlinarith [Real.neg_one_le_sin (κ * (s.n / Q : ℝ)), div_nonneg h0 hq.le]
      simp only [List.map_cons, List.sum_cons]
      rw [add_div]; linarith
  unfold Phi
  set s1 := (S.map fun s => (s.A / q : ℝ) * Real.sin (κ * (s.n / Q : ℝ))).sum
  have h2 := Real.sin_le_one (κ * ((6 * q : ℤ) / Q : ℝ))
  have h3 := Real.neg_one_le_cos (κ * ((6 * q : ℤ) / Q : ℝ))
  set s2 := Real.sin (κ * ((6 * q : ℤ) / Q : ℝ))
  set c2 := Real.cos (κ * ((6 * q : ℤ) / Q : ℝ))
  have hd : (0:ℝ) ≤ D / q := by positivity
  have hk1 : 2560 ≤ κ := hK.trans hκ
  have hK' : 8 * (sA / q : ℝ) + 16 / 100 * (D / q) ≤ κ := by
    refine le_trans ?_ hκ
    rw [← sub_nonneg]
    have : K - (8 * (sA / q : ℝ) + 16 / 100 * (D / q))
        = (100 * (K * q - 8 * sA) - 16 * D) / (100 * q) := by
      field_simp; ring
    rw [this]; positivity
  have t1 : 8 * κ ^ 2 * -(sA / q : ℝ) ≤ 8 * κ ^ 2 * s1 := by gcongr
  have t2 : (D / q : ℝ) * (512 * s2) ≤ (D / q) * (1 / 100 * κ ^ 2) := by
    refine mul_le_mul_of_nonneg_left ?_ hd; nlinarith
  have t3 : 384 * (D / q : ℝ) * κ * -1 ≤ 384 * (D / q) * κ * c2 := by gcongr
  have t4 : (D / q : ℝ) * (384 * κ) ≤ (D / q) * (15 / 100 * κ ^ 2) := by
    refine mul_le_mul_of_nonneg_left ?_ hd; nlinarith
  have t5 : κ ^ 2 * (8 * (sA / q : ℝ) + 16 / 100 * (D / q)) ≤ κ ^ 2 * κ := by gcongr
  nlinarith

end LJ.Dual
