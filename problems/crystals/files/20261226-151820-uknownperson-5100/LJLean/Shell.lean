import LJLean.CaroWei
import LJLean.ShellGeom
import LJLean.Cert

/-!
# The common-neighbour inequality for one shell

For a shell `[a, b]` around every point the sum over ordered pairs of `g` is at most `10 N`.
The bound on the number of directions is the hypothesis `TenDirections`, proved in
`LJLean/Directions.lean`.
-/

open Finset
open scoped RealInnerProductSpace

namespace LJ.Shell

open LJ.Dirs (nearT farT)

set_option maxHeartbeats 1000000

/-- There are no eleven unit vectors whose pairwise inner products are all near or far. -/
def TenDirections : Prop := ∀ y : Fin 11 → E3, (∀ i, ‖y i‖ = 1) →
  (∀ i j, i ≠ j → nearT ⟪y i, y j⟫ ∨ farT ⟪y i, y j⟫) → False

/-- Numerical conditions on a shell `[a, b]` with thresholds `l < u < L`. -/
structure RowOK (a b l u L : ℝ) : Prop where
  ha : 0.91 < a
  hab : a < b
  hb : b ≤ 1.0042
  hl : 0.91 ≤ l
  hlu : l ≤ u
  hu : u < 1.32
  hL : 1.32 ≤ L
  n1 : (2 * b ^ 2) * (4096 - 2231) ≤ 4096 * l ^ 2
  n2 : 4096 * (a ^ 2 + b ^ 2) - 2 * 2231 * a * b ≤ 4096 * l ^ 2
  n3 : 4096 * u ^ 2 ≤ (2 * a ^ 2) * (4096 - 1859)
  n4 : 1859 * b ≤ 4096 * a
  f1 : (2 * b ^ 2) * (4096 + 428) ≤ 4096 * L ^ 2
  c1 : 1 * (b ^ 2 - 0.91 ^ 2 / 4) + ((b ^ 2 - a ^ 2) / 0.91) ^ 2 < 0.91 ^ 2
  c2 : 1.382 * (b ^ 2 - 1.32 ^ 2 / 4) + ((b ^ 2 - a ^ 2) / 1.32) ^ 2 < 0.91 ^ 2

/-- Penalty as a function of the distance. -/
noncomputable def pen (l u L r : ℝ) : ℝ :=
  if r < 0.91 then 21 else if r < l then 5 / 2 else if r ≤ u then 0 else if r < 1.32 then 5 / 2
    else if r < L then 2 else 0

noncomputable def g (a b l u L r : ℝ) : ℝ := (if a ≤ r ∧ r ≤ b then 1 else 0) - pen l u L r

variable {a b l u L : ℝ}

/-- A convex quadratic is largest at an endpoint. -/
lemma corner {a b s q K : ℝ} (hab : a < b) (hs : a ≤ s ∧ s ≤ b)
    (h1 : 4096 * (a ^ 2 + q ^ 2) - 2 * 2231 * a * q ≤ K)
    (h2 : 4096 * (b ^ 2 + q ^ 2) - 2 * 2231 * b * q ≤ K) :
    4096 * (s ^ 2 + q ^ 2) - 2 * 2231 * s * q ≤ K := by
  have e : (b - a) * (4096 * (s ^ 2 + q ^ 2) - 2 * 2231 * s * q)
      = (b - s) * (4096 * (a ^ 2 + q ^ 2) - 2 * 2231 * a * q)
        + (s - a) * (4096 * (b ^ 2 + q ^ 2) - 2 * 2231 * b * q)
        - 4096 * (b - a) * ((s - a) * (b - s)) := by ring
  have k0 : 0 ≤ (b - a) * ((s - a) * (b - s)) := mul_nonneg (by linarith)
    (mul_nonneg (by linarith [hs.1]) (by linarith [hs.2]))
  have k1 := mul_le_mul_of_nonneg_left h1 (by linarith [hs.2] : 0 ≤ b - s)
  have k2 := mul_le_mul_of_nonneg_left h2 (by linarith [hs.1] : 0 ≤ s - a)
  refine le_of_mul_le_mul_left (?_ : (b - a) * _ ≤ (b - a) * K) (by linarith)
  rw [e]; linarith

/-- Points of a shell around `o` without conflicts have directions that are near or far. -/
lemma directions (hT : TenDirections) (h : RowOK a b l u L) (o : E3) (p : Fin 11 → E3)
    (hp : ∀ i, a ≤ dist (p i) o ∧ dist (p i) o ≤ b)
    (hs : ∀ i j, i ≠ j → ¬ (dist (p i) (p j) < l ∨ (u < dist (p i) (p j) ∧ dist (p i) (p j) < L))) :
    False := by
  have h0 := h.ha
  have hpos : ∀ i, 0 < ‖p i - o‖ := fun i => by
    rw [← dist_eq_norm]; linarith [(hp i).1]
  refine hT (fun i => (1 / ‖p i - o‖) • (p i - o)) (fun i => ?_) (fun i j hij => ?_)
  · rw [norm_smul, Real.norm_of_nonneg (by have := hpos i; positivity)]
    have := (hpos i).ne'
    field_simp
  have hi := hp i; have hj := hp j
  have pi := hpos i; have pj := hpos j
  have hc := hs i j hij
  rw [dist_eq_norm] at hi hj
  have hd : dist (p i) (p j) ^ 2 = ‖p i - o‖ ^ 2 + ‖p j - o‖ ^ 2 - 2 * ⟪p i - o, p j - o⟫ := by
    have : p i - p j = (p i - o) - (p j - o) := by abel
    rw [dist_eq_norm, this, norm_sub_sq_real]; ring
  have hr0 : 0 ≤ dist (p i) (p j) := dist_nonneg
  set r := dist (p i) (p j)
  set s := ‖p i - o‖
  set t := ‖p j - o‖
  have hv : ⟪(1 / s) • (p i - o), (1 / t) • (p j - o)⟫ * (2 * s * t) = s ^ 2 + t ^ 2 - r ^ 2 := by
    rw [real_inner_smul_left, real_inner_smul_right, hd]
    field_simp; ring
  set v := ⟪(1 / s) • (p i - o), (1 / t) • (p j - o)⟫
  have hst : 0 < 2 * s * t := by positivity
  have hl := h.hl; have hlu := h.hlu; have hu := h.hu; have hL := h.hL
  have n1 := h.n1; have n2 := h.n2; have n3 := h.n3; have n4 := h.n4; have f1 := h.f1
  have n1' : 4096 * (a ^ 2 + a ^ 2) - 2 * 2231 * a * a ≤ 4096 * l ^ 2 := by
    have : a ^ 2 ≤ b ^ 2 := by have := h.hab; gcongr
    linarith
  have n2' : 4096 * (b ^ 2 + a ^ 2) - 2 * 2231 * b * a ≤ 4096 * l ^ 2 := by linarith
  have n3' : 4096 * (b ^ 2 + b ^ 2) - 2 * 2231 * b * b ≤ 4096 * l ^ 2 := by linarith
  push Not at hc
  rcases le_or_gt r u with hru | hru
  · left
    have hrl := hc.1
    have r1 : l ^ 2 ≤ r ^ 2 := by nlinarith
    have r2 : r ^ 2 ≤ u ^ 2 := by nlinarith
    constructor
    · -- lower bound for the inner product
      have : 1859 * (2 * s * t) ≤ (s ^ 2 + t ^ 2 - r ^ 2) * 4096 := by
        have k1 : 0 ≤ (s - a) * (4096 * (s + a) - 2 * 1859 * t) :=
          mul_nonneg (by linarith [hi.1]) (by linarith [hi.1, hj.2])
        have k2 : 0 ≤ (t - a) * (4096 * (t + a) - 2 * 1859 * a) :=
          mul_nonneg (by linarith [hj.1]) (by linarith [hj.1])
        linarith
      rw [← hv] at this
      have k : 1859 * (2 * s * t) ≤ (v * 4096) * (2 * s * t) := by linarith
      exact le_of_mul_le_mul_right k hst
    · have : (s ^ 2 + t ^ 2 - r ^ 2) * 4096 ≤ 2231 * (2 * s * t) := by
        have h1 := corner h.hab hi n1' n2'
        have h2 := corner h.hab hi (by linarith) n3'
        have := corner (q := s) (K := 4096 * l ^ 2) h.hab hj (by linarith) (by linarith)
        linarith
      rw [← hv] at this
      have k : (v * 4096) * (2 * s * t) ≤ 2231 * (2 * s * t) := by linarith
      exact le_of_mul_le_mul_right k hst
  · right
    have hrL := hc.2 hru
    have r1 : L ^ 2 ≤ r ^ 2 := by nlinarith
    have : (s ^ 2 + t ^ 2 - r ^ 2) * 4096 ≤ -428 * (2 * s * t) := by
      have k1 : s ^ 2 ≤ b ^ 2 := by nlinarith
      have k2 : t ^ 2 ≤ b ^ 2 := by nlinarith
      have k3 : s * t ≤ b ^ 2 := by nlinarith [sq_nonneg (s - t)]
      linarith
    rw [← hv] at this
    have k : (v * 4096) * (2 * s * t) ≤ -428 * (2 * s * t) := by linarith
    exact le_of_mul_le_mul_right k hst

/-- Bound for the number of common centres. -/
noncomputable def mult (r : ℝ) : ℝ := if r < 0.91 then 32 else if r < 1.32 then 5 else 4

lemma pen_bound (h : RowOK a b l u L) (r : ℝ) :
    5 * (if r < 0.91 then 1 else 0) + (if r < l ∨ (u < r ∧ r < L) then 1 / 2 * mult r else 0)
      ≤ pen l u L r := by
  have hl := h.hl; have hlu := h.hlu; have hu := h.hu; have hL := h.hL
  unfold pen mult
  by_cases h1 : r < 0.91
  · have : r < l := by linarith
    simp [h1, this]; norm_num
  · by_cases h2 : r < l
    · have : r < 1.32 := by linarith
      simp [h1, h2, this]; norm_num
    · by_cases h3 : r ≤ u
      · simp [h1, h2, h3, not_lt.2 h3]
      · have h3' := not_le.1 h3
        by_cases h4 : r < 1.32
        · have : r < L := by linarith
          simp [h1, h2, h3, h3', h4, this]; norm_num
        · by_cases h5 : r < L
          · simp [h1, h2, h3, h3', h4, h5]; norm_num
          · simp [h1, h2, h3, h4, h5]

/-- A finite set with more than `n` elements contains `n + 1` distinct points. -/
lemma pick {N : ℕ} (I : Finset (Fin N)) {n : ℕ} (h : n < #I) :
    ∃ f : Fin (n + 1) → Fin N, Function.Injective f ∧ ∀ i, f i ∈ I := by
  obtain ⟨J, hJ, hc⟩ := exists_subset_card_eq (Nat.succ_le_of_lt h)
  exact ⟨J.orderEmbOfFin hc, (J.orderEmbOfFin hc).injective, fun i => hJ (J.orderEmbOfFin_mem hc i)⟩

theorem shell_sum (hT : TenDirections) (h : RowOK a b l u L) {N : ℕ} (x : Fin N → E3)
    (hx : Function.Injective x) :
    ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), g a b l u L (dist (x i) (x j)) ≤ 10 * N := by
  classical
  have ha := h.ha
  let d : Fin N → Fin N → ℝ := fun i j => dist (x i) (x j)
  have dsymm : ∀ i j, d i j = d j i := fun i j => dist_comm _ _
  let A : Fin N → Fin N → Prop := fun i j => a ≤ d i j ∧ d i j ≤ b
  have Ane : ∀ i j, A i j → j ≠ i := by
    rintro i j hA rfl
    have : d j j = 0 := dist_self _
    have := hA.1; linarith
  let cf : Fin N → Fin N → Prop := fun j k => d j k < l ∨ (u < d j k ∧ d j k < L)
  have cfs : ∀ j k, cf j k → cf k j := fun j k hc => by simpa only [cf, dsymm k j] using hc
  let Nb : Fin N → Finset (Fin N) := fun i => univ.filter (A i)
  let S : Fin N → Fin N → Prop := fun i j => d i j < 0.91
  let D : Fin N → ℕ := fun i => deg S univ i
  let q : Fin N → ℝ := fun i => 1 + D i
  have hq : ∀ i, 0 < q i := fun i => by positivity
  -- one centre
  have one : ∀ i, (#(Nb i) : ℝ) ≤ 10 + 5 * D i + ∑ j ∈ Nb i, (deg cf (Nb i) j : ℝ) / (2 * q i) := by
    intro i
    obtain ⟨I, hI, hind, hc⟩ := caro_wei' cf cfs (Nb i) (1 + D i)
    have hI10 : #I ≤ 10 := by
      by_contra hcon
      obtain ⟨f, hf, hfI⟩ := pick I (not_le.1 hcon)
      refine directions hT h (x i) (fun k => x (f k)) (fun k => ?_) (fun k m hkm => ?_)
      · have : A i (f k) := (mem_filter.1 (hI (hfI k))).2
        simpa only [A, dsymm i (f k)] using this
      · exact hind _ (hfI k) _ (hfI m) (hf.ne hkm)
    have hI' : (#I : ℝ) ≤ 10 := by exact_mod_cast hI10
    rw [← Finset.sum_div]
    have hqi := hq i
    have e : ((1 + D i : ℕ) : ℝ) = q i := by simp [q]
    rw [e] at hc
    have hD : (D i : ℝ) = q i - 1 := by simp [q]
    rw [hD, ← sub_le_iff_le_add', le_div_iff₀ (by positivity)]
    have := mul_le_mul_of_nonneg_left hI' (by positivity : 0 ≤ q i * (q i + 1))
    nlinarith
  -- two neighbours
  have two : ∀ j k, j ≠ k → ∑ i ∈ univ.filter (fun i => A i j ∧ A i k), 1 / q i ≤ mult (d j k) := by
    intro j k hjk
    set Cn := univ.filter fun i => A i j ∧ A i k with hCn
    obtain ⟨I, hI, hind, hc⟩ := caro_wei S (fun u v hu => by simpa only [S, dsymm v u] using hu) Cn
    have h1 : ∑ i ∈ Cn, 1 / q i ≤ #I := by
      refine le_trans (sum_le_sum fun i _ => ?_) hc
      have : (deg S Cn i : ℝ) ≤ D i := by exact_mod_cast deg_mono S (subset_univ _) i
      exact one_div_le_one_div_of_le (by positivity) (by simp only [q]; linarith)
    refine h1.trans ?_
    have mem : ∀ i ∈ I, A i j ∧ A i k := fun i hi => (mem_filter.1 (hI hi)).2
    have sep : ∀ i ∈ I, ∀ m ∈ I, i ≠ m → (0.91:ℝ) ≤ dist (x i) (x m) := fun i hi m hm him =>
      not_lt.1 (hind i hi m hm him)
    unfold mult
    split_ifs with c1 c2
    · have : #I ≤ 32 := by
        by_contra hcon
        obtain ⟨f, hf, hfI⟩ := pick I (not_le.1 hcon)
        have := packing (x j) (fun k => x (f k)) (fun k => (mem _ (hfI k)).1.2.trans h.hb)
          (fun k m hkm => sep _ (hfI k) _ (hfI m) (hf.ne hkm))
        omega
      exact_mod_cast this
    · have : #I ≤ 5 := by
        by_contra hcon
        obtain ⟨f, hf, hfI⟩ := pick I (not_le.1 hcon)
        exact centres (P := x j) (Q := x k) (by linarith) (by norm_num : (0:ℝ) < 0.91) (not_lt.1 c1)
          zero_le_one h.c1 (fun R z hz => by simpa using six z hz) (fun k => x (f k))
          (fun k => (mem _ (hfI k)).1) (fun k => (mem _ (hfI k)).2)
          (fun k m hkm => sep _ (hfI k) _ (hfI m) (hf.ne hkm))
      exact_mod_cast this
    · have : #I ≤ 4 := by
        by_contra hcon
        obtain ⟨f, hf, hfI⟩ := pick I (not_le.1 hcon)
        exact centres (P := x j) (Q := x k) (by linarith) (by norm_num : (0:ℝ) < 1.32) (not_lt.1 c2)
          (by norm_num) h.c2 (fun R z hz => five z hz) (fun k => x (f k))
          (fun k => (mem _ (hfI k)).1) (fun k => (mem _ (hfI k)).2)
          (fun k m hkm => sep _ (hfI k) _ (hfI m) (hf.ne hkm))
      exact_mod_cast this
  -- exchange of summation
  have swap : ∑ i, ∑ j ∈ Nb i, (deg cf (Nb i) j : ℝ) / (2 * q i)
      = ∑ j, ∑ k ∈ ({j}ᶜ : Finset (Fin N)), if cf j k then
          1 / 2 * ∑ i ∈ univ.filter (fun i => A i j ∧ A i k), 1 / q i else 0 := by
    have e1 : ∀ i, ∑ j ∈ Nb i, (deg cf (Nb i) j : ℝ) / (2 * q i)
        = ∑ j, ∑ k, if A i j ∧ A i k ∧ k ≠ j ∧ cf j k then 1 / 2 * (1 / q i) else 0 := by
      intro i
      rw [sum_filter]
      refine sum_congr rfl fun j _ => ?_
      by_cases hj : A i j
      · rw [if_pos hj]
        simp only [hj, true_and]
        rw [← sum_filter, sum_const, nsmul_eq_mul]
        have : deg cf (Nb i) j = #(univ.filter fun k => A i k ∧ k ≠ j ∧ cf j k) := by
          unfold deg; simp only [Nb, filter_filter]; congr
        rw [this]; field_simp
      · rw [if_neg hj]; simp [hj]
    rw [sum_congr rfl fun i _ => e1 i, sum_comm]
    refine sum_congr rfl fun j _ => ?_
    rw [sum_comm]
    have : ({j}ᶜ : Finset (Fin N)) = univ.filter fun k => k ≠ j := by ext; simp
    rw [this, sum_filter]
    refine sum_congr rfl fun k _ => ?_
    by_cases hk : k ≠ j
    · by_cases hc : cf j k
      · simp only [hk, hc, if_true, and_true, ne_eq, not_false_eq_true]
        rw [mul_sum, sum_filter]
      · simp [hc]
    · simp [hk]
  have hD : ∀ i, (D i : ℝ) = ∑ j ∈ ({i}ᶜ : Finset (Fin N)), if d i j < 0.91 then (1:ℝ) else 0 := by
    intro i
    have : ({i}ᶜ : Finset (Fin N)) = univ.filter fun k => k ≠ i := by ext; simp
    rw [this, ← sum_filter, filter_filter, sum_const, nsmul_eq_mul, mul_one]
    simp only [D, deg, S]
  have hNb : ∀ i, (#(Nb i) : ℝ) = ∑ j ∈ ({i}ᶜ : Finset (Fin N)),
      if a ≤ d i j ∧ d i j ≤ b then (1:ℝ) else 0 := by
    intro i
    rw [← sum_filter, sum_const, nsmul_eq_mul, mul_one]
    congr 2
    ext j
    simp only [Nb, A, mem_filter, mem_univ, true_and, mem_compl, mem_singleton]
    exact ⟨fun hA => ⟨Ane i j hA, hA⟩, fun hA => hA.2⟩
  have tot := sum_le_sum fun i (_ : i ∈ (univ : Finset (Fin N))) => one i
  rw [sum_add_distrib, sum_add_distrib, swap] at tot
  simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul, hNb, hD, mul_sum] at tot
  have main : ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), pen l u L (d i j)
      ≥ (∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), 5 * (if d i j < 0.91 then (1:ℝ) else 0))
        + ∑ j, ∑ k ∈ ({j}ᶜ : Finset (Fin N)), if cf j k then
          1 / 2 * ∑ i ∈ univ.filter (fun i => A i j ∧ A i k), 1 / q i else 0 := by
    rw [← sum_add_distrib]
    refine sum_le_sum fun j _ => ?_
    rw [← sum_add_distrib]
    refine sum_le_sum fun k hk => le_trans ?_ (pen_bound h (d j k))
    have hjk : j ≠ k := by simpa [eq_comm] using hk
    have := two j k hjk
    by_cases hc : cf j k
    · have hc' : d j k < l ∨ (u < d j k ∧ d j k < L) := hc
      rw [if_pos hc, if_pos hc']
      linarith
    · have hc' : ¬ (d j k < l ∨ (u < d j k ∧ d j k < L)) := hc
      rw [if_neg hc, if_neg hc']
  simp only [mul_sum] at main
  simp only [g, sum_sub_distrib]
  change (∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), if a ≤ d i j ∧ d i j ≤ b then (1:ℝ) else 0)
    - ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), pen l u L (d i j) ≤ 10 * N
  linarith

end LJ.Shell
