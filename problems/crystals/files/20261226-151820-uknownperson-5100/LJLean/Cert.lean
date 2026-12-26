import LJLean.Gram
import LJLean.Regroup
import LJLean.Role
import LJStability.Poly

/-!
# Three-point certificates excluding a pattern of near and far directions

A pattern prescribes for every pair of `k` unit vectors whether their inner product lies in
`[1859/4096, 2231/4096]` (near) or is at most `-428/4096` (far). A certificate consists of integer
data. `Cert.ok` is the program run by the kernel and `Cert.sound` shows that the pattern cannot be
realised.
-/

open Finset

namespace LJ.Dirs

def dot : List ℤ → List ℤ → ℤ
  | a :: l, b :: m => a * b + dot l m
  | _, _ => 0

lemma dot_comm (l m : List ℤ) : dot l m = dot m l := by
  induction l generalizing m with
  | nil => cases m <;> simp [dot]
  | cons a l ih => cases m with
    | nil => simp [dot]
    | cons b m => simp [dot, ih m]; ring

lemma dot_eq (l m : List ℤ) {n : ℕ} (hl : l.length ≤ n) :
    dot l m = ∑ s ∈ range n, l.getD s 0 * m.getD s 0 := by
  induction l generalizing m n with
  | nil => cases m <;> simp [dot]
  | cons a l ih => cases m with
    | nil => simp [dot]
    | cons b m =>
      obtain ⟨n, rfl⟩ : ∃ n', n = n' + 1 := ⟨n - 1, by simp at hl; omega⟩
      rw [dot, Finset.sum_range_succ', ih m (by simpa using hl)]
      simp; ring

/-- A matrix of inner products of integer vectors is positive semidefinite against every
positive semidefinite kernel. -/
lemma dot_psd (k : ℕ) (R S : ℕ → List ℤ) (u : ℕ → ℝ) (X : ℕ → ℕ → ℝ)
    (hX : ∀ w : ℕ → ℝ, 0 ≤ ∑ i ∈ range k, ∑ j ∈ range k, w i * w j * X i j) :
    0 ≤ ∑ i ∈ range k, ∑ j ∈ range k, (dot (R i) (R j) + dot (S i) (R j) * u i
      + dot (R i) (S j) * u j + dot (S i) (S j) * u i * u j) * X i j := by
  obtain ⟨n, hn⟩ : ∃ n, ∀ i ∈ range k, (R i).length ≤ n ∧ (S i).length ≤ n := by
    refine ⟨∑ i ∈ range k, ((R i).length + (S i).length), fun i hi => ?_⟩
    have : (R i).length + (S i).length ≤ ∑ i ∈ range k, ((R i).length + (S i).length) :=
      Finset.single_le_sum (f := fun i => (R i).length + (S i).length)
        (fun _ _ => Nat.zero_le _) hi
    omega
  have : ∑ i ∈ range k, ∑ j ∈ range k, ((dot (R i) (R j) : ℝ) + dot (S i) (R j) * u i
      + dot (R i) (S j) * u j + dot (S i) (S j) * u i * u j) * X i j
      = ∑ s ∈ range n, ∑ i ∈ range k, ∑ j ∈ range k,
        (((R i).getD s 0 : ℝ) + (S i).getD s 0 * u i) * ((R j).getD s 0 + (S j).getD s 0 * u j)
          * X i j := by
    rw [Finset.sum_comm (s := range n)]
    refine sum_congr rfl fun i hi => ?_
    rw [Finset.sum_comm (s := range n)]
    refine sum_congr rfl fun j _ => ?_
    rw [dot_eq (R i) (R j) (hn i hi).1, dot_eq (S i) (R j) (hn i hi).2,
      dot_eq (R i) (S j) (hn i hi).1, dot_eq (S i) (S j) (hn i hi).2]
    push_cast
    simp only [Finset.sum_mul, ← Finset.sum_add_distrib]
    refine sum_congr rfl fun s _ => ?_
    ring
  rw [this]
  exact Finset.sum_nonneg fun s _ => hX _

/-- Data for a triangle `a < b < c`: bound, subdivision tree, and the polynomials moved between
the triangle and its edges `ab`, `ac`, `bc`. -/
structure TData where
  u : ℤ
  tree : Tr
  s1 : V ℤ
  s2 : V ℤ
  s3 : V ℤ

structure Cert where
  k : ℕ
  rows : List ℕ
  /-- factors of the matrices for `K₁`: pivot, index, power of the inner product -/
  g1 : List (List (List ℤ × List ℤ))
  g2 : List (List (List ℤ × List ℤ))
  q0 : List (List ℤ)
  q1 : List (List ℤ)
  tri : List (List (List TData))
  pr : List (List (ℤ × List (ℤ × ℤ)))

def V0 : V ℤ := ⟨0, 0, 0, 0⟩
def TD0 : TData := ⟨0, .L 0, V0, V0, V0⟩

def sumN : ℕ → (ℕ → ℤ) → ℤ
  | 0, _ => 0
  | n + 1, f => sumN n f + f n

def allN : ℕ → (ℕ → Bool) → Bool
  | 0, _ => true
  | n + 1, f => allN n f && f n

lemma sumN_eq (n : ℕ) (f : ℕ → ℤ) : ((sumN n f : ℤ) : ℝ) = ∑ i ∈ range n, (f i : ℝ) := by
  induction n with
  | zero => simp [sumN]
  | succ n ih => rw [sumN, Finset.sum_range_succ, ← ih]; push_cast; rfl

lemma allN_eq {n : ℕ} {f : ℕ → Bool} (h : allN n f = true) : ∀ i < n, f i = true := by
  induction n with
  | zero => simp
  | succ n ih =>
    simp only [allN, Bool.and_eq_true] at h
    intro i hi
    rcases Nat.lt_succ_iff_lt_or_eq.1 hi with h' | rfl
    · exact ih h.1 i h'
    · exact h.2

/-- `p ≥ 0` on `[A/C, h/4096]`, checked on consecutive pieces. -/
def seg (p : List ℤ) (h A C : ℤ) : List (ℤ × ℤ) → Bool
  | [] => decide (h * C < A * 4096)
  | (B, E) :: l => decide (0 < C) && decide (0 < E) && testIv p A C B E && seg p h B E l

lemma seg_sound {p : List ℤ} {h : ℤ} {l : List (ℤ × ℤ)} {A C : ℤ} (hh : seg p h A C l = true)
    (hC : 0 < C) {x : ℝ} (hA : (A:ℝ) ≤ x * C) (hx : x * 4096 ≤ h) : 0 ≤ ev p x := by
  induction l generalizing A C with
  | nil =>
    simp only [seg, decide_eq_true_eq] at hh
    have h1 : (h:ℝ) * C < A * 4096 := by exact_mod_cast hh
    have h2 : (0:ℝ) < C := by exact_mod_cast hC
    nlinarith
  | cons be l ih =>
    obtain ⟨B, E⟩ := be
    simp only [seg, Bool.and_eq_true, decide_eq_true_eq] at hh
    obtain ⟨⟨⟨_, hE⟩, ht⟩, hr⟩ := hh
    by_cases hB : x * E < B
    · exact testIv_sound ht hC hE.le hA hB
    · exact ih hr hE (not_lt.1 hB)

def nearT (t : ℝ) : Prop := (1859:ℝ) ≤ t * 4096 ∧ t * 4096 ≤ 2231
def farT (t : ℝ) : Prop := t * 4096 ≤ -428

namespace Cert
variable (C : Cert)

def adj (i j : ℕ) : Bool := (C.rows.getD i 0).testBit j

def R1 (r i : ℕ) : List ℤ × List ℤ := (C.g1.getD r []).getD i ([], [])
def R2 (r i : ℕ) : List ℤ × List ℤ := (C.g2.getD r []).getD i ([], [])
def TD (a b c : ℕ) : TData := ((C.tri.getD c []).getD b []).getD a TD0
def PD (a b : ℕ) : ℤ × List (ℤ × ℤ) := (C.pr.getD b []).getD a (0, [])

/-- Polynomial moved from the edge `i < j` to the triangle with third vertex `c`. -/
def sig (c i j : ℕ) : V ℤ :=
  if c < i then (C.TD c i j).s3 else if c < j then (C.TD i c j).s2 else (C.TD i j c).s1

def roleW (role : ℤ → ℤ → ℤ → ℤ → ℤ → ℤ → ℤ → ℤ → P3) (g h g' h' : List ℤ × List ℤ) : P3 :=
  role (2 * dot g.1 h.1) (2 * dot g.1 h.2) (2 * dot g.2 h.1) (2 * dot g.2 h.2)
    (2 * dot g'.1 h'.1) (2 * dot g'.1 h'.2) (2 * dot g'.2 h'.1) (2 * dot g'.2 h'.2)

def sP (s1 s2 s3 : V ℤ) : P3 :=
  ⟨⟨⟨s1.a + s2.a + s3.a, s3.b, s3.c, s3.d⟩, ⟨s2.b, 0, 0, 0⟩, ⟨s2.c, 0, 0, 0⟩, ⟨s2.d, 0, 0, 0⟩⟩,
   ⟨⟨s1.b, 0, 0, 0⟩, V0, V0, V0⟩, ⟨⟨s1.c, 0, 0, 0⟩, V0, V0, V0⟩, ⟨⟨s1.d, 0, 0, 0⟩, V0, V0, V0⟩⟩

lemma sP_eq (s1 s2 s3 : V ℤ) (x y z : ℝ) :
    m3 x y z (sP s1 s2 s3) = m1 x s1 + m1 y s2 + m1 z s3 := by
  simp only [m3, m2, m1, mo, sP, V0]; push_cast; ring

def oV3 : Ops P3 := oV oV2

def triP (a b c : ℕ) : P3 :=
  oV3.add (oV3.add (roleW roleA (C.R1 a b) (C.R1 a c) (C.R2 a b) (C.R2 a c))
      (roleW roleB (C.R1 b a) (C.R1 b c) (C.R2 b a) (C.R2 b c)))
    (oV3.add (roleW roleC (C.R1 c a) (C.R1 c b) (C.R2 c a) (C.R2 c b))
      (sP (C.TD a b c).s1 (C.TD a b c).s2 (C.TD a b c).s3))

def triOK (a b c : ℕ) : Bool :=
  boxOK (C.adj a b) (C.adj a c) (C.adj b c) (C.TD a b c).u (C.triP a b c) (C.TD a b c).tree

/-- Terms `f(r,i,i)` for the pivot `r`. -/
def diag (g h : List ℤ × List ℤ) : List ℤ :=
  let a0 := dot g.1 g.1; let a1 := 2 * dot g.1 g.2; let a2 := dot g.2 g.2
  let b0 := dot h.1 h.1; let b1 := 2 * dot h.1 h.2; let b2 := dot h.2 h.2
  [a0 + b0, a1 + b1, a2 - a0 + b2 - 2 * b0, -a1 - 2 * b1, -a2 - 2 * b2 + b0, b1, b2]

def sigS (i j : ℕ) (f : V ℤ → ℤ) : ℤ :=
  sumN C.k fun c => if c = i ∨ c = j then 0 else f (C.sig c i j)

/-- Bound minus the polynomial of the edge `i < j`. -/
def pairP (i j : ℕ) : List ℤ :=
  add [(C.PD i j).1 - 2 * dot (C.q0.getD i []) (C.q0.getD j []) + C.sigS i j V.a,
      -2 * dot (C.q1.getD i []) (C.q1.getD j []) + C.sigS i j V.b, C.sigS i j V.c, C.sigS i j V.d]
    (smul (-1) (add (diag (C.R1 i j) (C.R2 i j)) (diag (C.R1 j i) (C.R2 j i))))

def pairOK (i j : ℕ) : Bool :=
  seg (C.pairP i j) (hi (C.adj i j)) (lo (C.adj i j)) 4096 (C.PD i j).2

def total : ℤ :=
  sumN C.k (fun c => sumN c fun b => sumN b fun a => (C.TD a b c).u)
    + sumN C.k (fun b => sumN b fun a => (C.PD a b).1)
    + sumN C.k fun i => dot (C.q0.getD i []) (C.q0.getD i []) + dot (C.q1.getD i []) (C.q1.getD i [])

def ok : Bool :=
  allN C.k (fun c => allN c fun b => allN b fun a => C.triOK a b c)
    && allN C.k (fun b => allN b fun a => C.pairOK a b) && decide (C.total < 0)

/-- The realisation problem: `k` unit vectors with the prescribed near and far pairs. -/
def Real (x : ℕ → E3) : Prop :=
  (∀ i, ‖x i‖ = 1) ∧ ∀ j < C.k, ∀ i < j,
    if C.adj i j then nearT (t x i j) else farT (t x i j)

noncomputable def f (x : ℕ → E3) (r i j : ℕ) : ℝ :=
  (dot (C.R1 r i).1 (C.R1 r j).1 + dot (C.R1 r i).2 (C.R1 r j).1 * t x r i
      + dot (C.R1 r i).1 (C.R1 r j).2 * t x r j
      + dot (C.R1 r i).2 (C.R1 r j).2 * t x r i * t x r j) * K1 x r i j
  + (dot (C.R2 r i).1 (C.R2 r j).1 + dot (C.R2 r i).2 (C.R2 r j).1 * t x r i
      + dot (C.R2 r i).1 (C.R2 r j).2 * t x r j
      + dot (C.R2 r i).2 (C.R2 r j).2 * t x r i * t x r j) * K2 x r i j

variable {C} {x : ℕ → E3}

lemma bnds (hx : ∀ i, ‖x i‖ = 1) {b : Bool} {i j : ℕ}
    (h : if b then nearT (t x i j) else farT (t x i j)) :
    ((lo b : ℤ) : ℝ) ≤ t x i j * ((4096 : ℤ) : ℝ) ∧ t x i j * ((4096 : ℤ) : ℝ) ≤ ((hi b : ℤ) : ℝ) := by
  cases b
  · simp only [farT, Bool.false_eq_true, ite_false] at h
    have := t_ge hx i j
    simp only [lo, hi, Bool.false_eq_true, ite_false]
    push_cast
    exact ⟨by linarith, h⟩
  · simp only [nearT, ite_true] at h
    simp only [lo, hi, ite_true]
    push_cast
    exact h

lemma f_symm (r i j : ℕ) : C.f x r i j = C.f x r j i := by
  simp only [f, K1, K2, t_comm x j i, dot_comm (C.R1 r j).1, dot_comm (C.R1 r j).2,
    dot_comm (C.R2 r j).1, dot_comm (C.R2 r j).2]
  ring

lemma f_left (hx : ∀ i, ‖x i‖ = 1) (r j : ℕ) : C.f x r r j = 0 := by
  simp only [f, K1, K2, t_self hx]; ring

lemma f_right (hx : ∀ i, ‖x i‖ = 1) (r i : ℕ) : C.f x r i r = 0 := by
  rw [f_symm, f_left hx]

lemma f_nonneg (hx : ∀ i, ‖x i‖ = 1) (r : ℕ) :
    0 ≤ ∑ i ∈ range C.k, ∑ j ∈ range C.k, C.f x r i j := by
  have h1 := dot_psd C.k (fun i => (C.R1 r i).1) (fun i => (C.R1 r i).2) (fun i => t x r i)
    (fun i j => K1 x r i j) (K1_psd hx r _)
  have h2 := dot_psd C.k (fun i => (C.R2 r i).1) (fun i => (C.R2 r i).2) (fun i => t x r i)
    (fun i j => K2 x r i j) (K2_psd hx r _)
  have := add_nonneg h1 h2
  simp only [← Finset.sum_add_distrib] at this
  exact this

lemma tri_eq (a b c : ℕ) : m3 (t x a b) (t x a c) (t x b c) (C.triP a b c)
    = 2 * (C.f x a b c + C.f x b a c + C.f x c a b)
      + (m1 (t x a b) (C.TD a b c).s1 + m1 (t x a c) (C.TD a b c).s2
        + m1 (t x b c) (C.TD a b c).s3) := by
  have hl := (lin_mo (lin_mo (lin_mo lin_Z (t x b c)) (t x a c)) (t x a b)).add
  have hl' : ∀ p q, m3 (t x a b) (t x a c) (t x b c) (oV3.add p q)
      = m3 (t x a b) (t x a c) (t x b c) p + m3 (t x a b) (t x a c) (t x b c) q := hl
  rw [triP, hl', hl', hl', sP_eq, roleW, roleW, roleW, roleA_eq, roleB_eq, roleC_eq]
  simp only [form, f, K1, K2, t_comm x b a, t_comm x c a, t_comm x c b]
  push_cast
  ring

lemma diag_eq (hx : ∀ i, ‖x i‖ = 1) (r i : ℕ) :
    ev (diag (C.R1 r i) (C.R2 r i)) (t x r i) = C.f x r i i := by
  simp only [diag, f, K1, K2, t_self hx, ev, dot_comm (C.R1 r i).2 (C.R1 r i).1,
    dot_comm (C.R2 r i).2 (C.R2 r i).1]
  push_cast
  ring

lemma sigS_eq (i j : ℕ) (f : V ℤ → ℤ) :
    ((C.sigS i j f : ℤ) : ℝ)
      = ∑ c ∈ range C.k, if c = i ∨ c = j then 0 else ((f (C.sig c i j) : ℤ) : ℝ) := by
  rw [sigS, sumN_eq]
  refine sum_congr rfl fun c _ => ?_
  split_ifs <;> simp

/-- The moved polynomials as a function on ordered triples. -/
noncomputable def mv (C : Cert) (x : ℕ → E3) (r i j : ℕ) : ℝ :=
  if i < j ∧ r ≠ i ∧ r ≠ j then m1 (t x i j) (C.sig r i j) else 0

lemma pair_eq (hx : ∀ i, ‖x i‖ = 1) {i j : ℕ} (hij : i < j) :
    ev (C.pairP i j) (t x i j) = (C.PD i j).1
      - 2 * (dot (C.q0.getD i []) (C.q0.getD j []) + dot (C.q1.getD i []) (C.q1.getD j []) * t x i j)
      - (C.f x i j j + C.f x j i i) + ∑ c ∈ range C.k, mv C x c i j := by
  have hs : ∑ c ∈ range C.k, mv C x c i j = C.sigS i j V.a + C.sigS i j V.b * t x i j
      + C.sigS i j V.c * t x i j ^ 2 + C.sigS i j V.d * t x i j ^ 3 := by
    simp only [sigS_eq, Finset.sum_mul, ← Finset.sum_add_distrib]
    refine sum_congr rfl fun c _ => ?_
    by_cases h : c = i ∨ c = j
    · rw [mv, if_neg (by tauto)]; simp [h]
    · rw [mv, if_pos (by tauto)]; simp only [h, ite_false, m1, mo]
  have h2 := diag_eq (C := C) hx j i
  rw [t_comm x j i] at h2
  rw [pairP, ev_add, ev_smul, ev_add, diag_eq hx i j, h2, hs]
  simp only [ev]
  push_cast
  ring

theorem sound (h : C.ok = true) (x : ℕ → E3) (hr : C.Real x) : False := by
  obtain ⟨hx, hl⟩ := hr
  simp only [ok, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨h3, h2⟩, h0⟩ := h
  have H3 : ∀ c < C.k, ∀ b < c, ∀ a < b, 2 * (C.f x a b c + C.f x b a c + C.f x c a b)
      + (mv C x c a b + mv C x b a c + mv C x a b c) ≤ (C.TD a b c).u := by
    intro c hc b hb a ha
    have hk := allN_eq (allN_eq (allN_eq h3 c hc) b hb) a ha
    have e1 := bnds hx (hl b (hb.trans hc) a ha)
    have e2 := bnds hx (hl c hc a (ha.trans hb))
    have e3 := bnds hx (hl c hc b hb)
    have := box_sound hk e1 e2 e3 (det_nonneg hx a b c)
    rw [tri_eq] at this
    have s1 : mv C x c a b = m1 (t x a b) (C.TD a b c).s1 := by
      rw [mv, if_pos ⟨ha, by omega, by omega⟩, sig, if_neg (by omega), if_neg (by omega)]
    have s2 : mv C x b a c = m1 (t x a c) (C.TD a b c).s2 := by
      rw [mv, if_pos ⟨by omega, by omega, by omega⟩, sig, if_neg (by omega), if_pos (by omega)]
    have s3 : mv C x a b c = m1 (t x b c) (C.TD a b c).s3 := by
      rw [mv, if_pos ⟨by omega, by omega, by omega⟩, sig, if_pos (by omega)]
    rw [s1, s2, s3]; exact this
  have H2 : ∀ b < C.k, ∀ a < b,
      2 * (dot (C.q0.getD a []) (C.q0.getD b []) + dot (C.q1.getD a []) (C.q1.getD b []) * t x a b)
      + (C.f x a b b + C.f x b a a) - ∑ c ∈ range C.k, mv C x c a b ≤ (C.PD a b).1 := by
    intro b hb a ha
    have hk := allN_eq (allN_eq h2 b hb) a ha
    have e1 := bnds hx (hl b hb a ha)
    have := seg_sound hk (by norm_num) e1.1 (by simpa using e1.2)
    rw [pair_eq hx ha] at this
    linarith
  -- the four sums
  have P0 : 0 ≤ ∑ i ∈ range C.k, ∑ j ∈ range C.k, (dot (C.q0.getD i []) (C.q0.getD j []) : ℝ) := by
    have := dot_psd C.k (fun i => C.q0.getD i []) (fun _ => []) (fun _ => 0) (fun _ _ => 1)
      (fun w => by simpa using sq_sum (range C.k) w)
    simpa using this
  have P1 : 0 ≤ ∑ i ∈ range C.k, ∑ j ∈ range C.k,
      (dot (C.q1.getD i []) (C.q1.getD j []) : ℝ) * t x i j := by
    have := dot_psd C.k (fun i => C.q1.getD i []) (fun _ => []) (fun _ => 0) (fun i j => t x i j)
      (fun w => gram (range C.k) w)
    simpa using this
  have P2 : 0 ≤ ∑ r ∈ range C.k, ∑ i ∈ range C.k, ∑ j ∈ range C.k, C.f x r i j :=
    Finset.sum_nonneg fun r _ => f_nonneg hx r
  have M : ∑ r ∈ range C.k, ∑ i ∈ range C.k, ∑ j ∈ range C.k, mv C x r i j
      = T2 C.k fun a b => ∑ c ∈ range C.k, mv C x c a b := by
    rw [Finset.sum_comm]
    have : ∀ i ∈ range C.k, ∑ r ∈ range C.k, ∑ j ∈ range C.k, mv C x r i j
        = ∑ j ∈ range C.k, ∑ r ∈ range C.k, mv C x r i j := fun i _ => Finset.sum_comm
    rw [Finset.sum_congr rfl this, two]
    have z1 : ∑ i ∈ range C.k, ∑ r ∈ range C.k, mv C x r i i = 0 :=
      Finset.sum_eq_zero fun i _ => Finset.sum_eq_zero fun r _ => by simp [mv]
    rw [z1, add_zero]
    refine sum_congr rfl fun b _ => sum_congr rfl fun a ha => ?_
    have hab := mem_range.1 ha
    have : ∑ r ∈ range C.k, mv C x r b a = 0 :=
      Finset.sum_eq_zero fun r _ => by rw [mv, if_neg (by omega)]
    beta_reduce
    rw [this, add_zero]
  rw [three] at M P2
  have M1 : T2 C.k (fun a b => mv C x a b b + mv C x b a b + mv C x b b a + mv C x b a a
      + mv C x a b a + mv C x a a b) = 0 :=
    Finset.sum_eq_zero fun b _ => Finset.sum_eq_zero fun a _ => by simp [mv]
  have M2 : ∑ i ∈ range C.k, mv C x i i i = 0 := Finset.sum_eq_zero fun i _ => by simp [mv]
  rw [M1, M2, add_zero, add_zero] at M
  have M3 : T3 C.k (fun a b c => mv C x a b c + mv C x a c b + mv C x b a c + mv C x b c a
      + mv C x c a b + mv C x c b a)
      = T3 C.k (fun a b c => mv C x c a b + mv C x b a c + mv C x a b c) := by
    refine sum_congr rfl fun c _ => sum_congr rfl fun b hb => sum_congr rfl fun a ha => ?_
    have hb := mem_range.1 hb
    have ha := mem_range.1 ha
    have n1 : mv C x a c b = 0 := by rw [mv, if_neg (by omega)]
    have n2 : mv C x b c a = 0 := by rw [mv, if_neg (by omega)]
    have n3 : mv C x c b a = 0 := by rw [mv, if_neg (by omega)]
    beta_reduce; rw [n1, n2, n3]; ring
  rw [M3] at M
  have F1 : T3 C.k (fun a b c => C.f x a b c + C.f x a c b + C.f x b a c + C.f x b c a
      + C.f x c a b + C.f x c b a)
      = T3 C.k (fun a b c => 2 * (C.f x a b c + C.f x b a c + C.f x c a b)) := by
    refine sum_congr rfl fun c _ => sum_congr rfl fun b _ => sum_congr rfl fun a _ => ?_
    beta_reduce; rw [f_symm a c b, f_symm b c a, f_symm c b a]; ring
  have F2 : T2 C.k (fun a b => C.f x a b b + C.f x b a b + C.f x b b a + C.f x b a a
      + C.f x a b a + C.f x a a b) = T2 C.k (fun a b => C.f x a b b + C.f x b a a) := by
    refine sum_congr rfl fun b _ => sum_congr rfl fun a _ => ?_
    beta_reduce; rw [f_right hx b a, f_left hx b a, f_right hx a b, f_left hx a b]; ring
  have F3 : ∑ i ∈ range C.k, C.f x i i i = 0 := Finset.sum_eq_zero fun i _ => f_left hx i i
  rw [F1, F2, F3, add_zero] at P2
  have P01 := add_nonneg P0 P1
  simp only [← Finset.sum_add_distrib] at P01
  rw [two] at P01
  have S3 : T3 C.k (fun a b c => 2 * (C.f x a b c + C.f x b a c + C.f x c a b))
      + T3 C.k (fun a b c => mv C x c a b + mv C x b a c + mv C x a b c)
      ≤ T3 C.k (fun a b c => ((C.TD a b c).u : ℝ)) := by
    simp only [T3, ← Finset.sum_add_distrib]
    refine sum_le_sum fun c hc => sum_le_sum fun b hb => sum_le_sum fun a ha => ?_
    exact H3 c (mem_range.1 hc) b (mem_range.1 hb) a (mem_range.1 ha)
  have S2 : T2 C.k (fun a b =>
        ((dot (C.q0.getD a []) (C.q0.getD b []) : ℝ) + dot (C.q1.getD a []) (C.q1.getD b []) * t x a b
        + (dot (C.q0.getD b []) (C.q0.getD a []) + dot (C.q1.getD b []) (C.q1.getD a []) * t x b a)))
      + T2 C.k (fun a b => C.f x a b b + C.f x b a a)
      - T2 C.k (fun a b => ∑ c ∈ range C.k, mv C x c a b)
      ≤ T2 C.k (fun a b => ((C.PD a b).1 : ℝ)) := by
    simp only [T2, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    refine sum_le_sum fun b hb => sum_le_sum fun a ha => ?_
    have := H2 b (mem_range.1 hb) a (mem_range.1 ha)
    rw [dot_comm (C.q0.getD b []), dot_comm (C.q1.getD b []), t_comm x b a]
    linarith
  have T0 : ((C.total : ℤ) : ℝ) < 0 := by exact_mod_cast h0
  have Te : ((C.total : ℤ) : ℝ) = T3 C.k (fun a b c => ((C.TD a b c).u : ℝ))
      + T2 C.k (fun a b => ((C.PD a b).1 : ℝ))
      + ∑ i ∈ range C.k, ((dot (C.q0.getD i []) (C.q0.getD i []) : ℝ)
        + dot (C.q1.getD i []) (C.q1.getD i []) * t x i i) := by
    simp only [total, Int.cast_add, sumN_eq, T3, T2, t_self hx, mul_one]
  linarith

end Cert
end LJ.Dirs
