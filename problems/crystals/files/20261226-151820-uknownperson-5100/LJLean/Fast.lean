import LJStability.Poly

/-!
# A fast version of the interval test

`testIv p A C B E` asks whether all coefficients of the homogenised polynomial
`Σ aᵢ (A + B u)ⁱ (C + E u)ⁿ⁻ⁱ` are nonnegative. The value at `u = β`, for `β` larger than twice
the sum of the absolute values of the coefficients, contains all of them as digits in base `β`.
So one integer evaluation and `n` divisions suffice.
-/

namespace LJ.Fast

open LJ

def evZ : List ℤ → ℤ → ℤ
  | [], _ => 0
  | a :: l, x => a + x * evZ l x

def ab : List ℤ → ℤ
  | [] => 0
  | a :: l => |a| + ab l

lemma ab_nonneg (p : List ℤ) : 0 ≤ ab p := by
  induction p with
  | nil => exact le_rfl
  | cons a l ih => exact add_nonneg (abs_nonneg a) ih

lemma evZ_add (p q : List ℤ) (x : ℤ) : evZ (add p q) x = evZ p x + evZ q x := by
  induction p generalizing q with
  | nil => simp [add, evZ]
  | cons a p ih =>
    cases q with
    | nil => simp [add, evZ]
    | cons b q => simp only [add, evZ, ih]; ring

lemma evZ_smul (c : ℤ) (p : List ℤ) (x : ℤ) : evZ (smul c p) x = c * evZ p x := by
  induction p with
  | nil => simp [smul, evZ]
  | cons a p ih => simp only [smul, evZ, ih]; ring

lemma evZ_mul (p q : List ℤ) (x : ℤ) : evZ (mul p q) x = evZ p x * evZ q x := by
  induction p with
  | nil => simp [mul, evZ]
  | cons a p ih => simp only [mul, evZ, evZ_add, evZ_smul, ih]; ring

lemma ab_add (p q : List ℤ) : ab (add p q) ≤ ab p + ab q := by
  induction p generalizing q with
  | nil => simp [add, ab]
  | cons a p ih =>
    cases q with
    | nil => simp [add, ab]
    | cons b q =>
      simp only [add, ab]
      linarith [ih q, abs_add_le a b]

lemma ab_smul (c : ℤ) (p : List ℤ) : ab (smul c p) = |c| * ab p := by
  induction p with
  | nil => simp [smul, ab]
  | cons a p ih => simp only [smul, ab, ih, abs_mul]; ring

lemma ab_mul (p q : List ℤ) : ab (mul p q) ≤ ab p * ab q := by
  induction p with
  | nil => simp [mul, ab]
  | cons a p ih =>
    simp only [mul, ab]
    have h1 := ab_add (smul a q) (0 :: mul p q)
    rw [ab_smul] at h1
    simp only [ab, abs_zero, zero_add] at h1
    linarith

/-- `Σ aᵢ nⁱ dᵐ⁻ⁱ`, where `m` is the length of the list. -/
def hF (n : ℤ) (d : ℕ) : List ℤ → ℤ
  | [] => 0
  | a :: l => Int.add (Int.mul a (Int.ofNat (Nat.pow d (Nat.succ l.length)))) (Int.mul n (hF n d l))

def hA (n : ℤ) (d : ℕ) : List ℤ → ℤ
  | [] => 0
  | a :: l => Int.add (Int.mul (Int.ofNat a.natAbs) (Int.ofNat (Nat.pow d (Nat.succ l.length))))
      (Int.mul n (hA n d l))

lemma hF_cons (n : ℤ) (d : ℕ) (a : ℤ) (l : List ℤ) :
    hF n d (a :: l) = a * (d:ℤ) ^ (l.length + 1) + n * hF n d l := by
  show a * ((d ^ (l.length + 1) : ℕ) : ℤ) + n * hF n d l = _
  push_cast; rfl

lemma hA_cons (n : ℤ) (d : ℕ) (a : ℤ) (l : List ℤ) :
    hA n d (a :: l) = |a| * (d:ℤ) ^ (l.length + 1) + n * hA n d l := by
  show ((a.natAbs : ℕ) : ℤ) * ((d ^ (l.length + 1) : ℕ) : ℤ) + n * hA n d l = _
  push_cast; rfl

lemma hom_ev (num den l : List ℤ) (x n : ℤ) (d : ℕ) (hn : evZ num x = n) (hd : evZ den x = d) :
    evZ (hom num den l).2 x = (d:ℤ) ^ l.length ∧ evZ (hom num den l).1 x = hF n d l := by
  induction l with
  | nil => simp [hom, evZ, hF]
  | cons a l ih =>
    obtain ⟨h1, h2⟩ := ih
    refine ⟨?_, ?_⟩
    · simp only [hom, evZ_mul, h1, hd, List.length_cons]; ring
    · simp only [hom, evZ_add, evZ_smul, evZ_mul, h1, h2, hd, hn, hF_cons]; ring

lemma hom_ab (num den l : List ℤ) (n : ℤ) (d : ℕ) (hn : ab num = n) (hd : ab den = d) :
    ab (hom num den l).2 ≤ (d:ℤ) ^ l.length ∧ ab (hom num den l).1 ≤ hA n d l := by
  have hn0 : 0 ≤ n := hn ▸ ab_nonneg num
  have hd0 : (0:ℤ) ≤ d := Int.natCast_nonneg d
  induction l with
  | nil => simp [hom, ab, hA]
  | cons a l ih =>
    obtain ⟨h1, h2⟩ := ih
    have k : ab (mul den (hom num den l).2) ≤ (d:ℤ) ^ (l.length + 1) := by
      refine (ab_mul _ _).trans ?_
      rw [hd, pow_succ']
      exact mul_le_mul_of_nonneg_left h1 hd0
    refine ⟨k, ?_⟩
    simp only [hom, hA_cons]
    refine (ab_add _ _).trans (add_le_add ?_ ?_)
    · rw [ab_smul]; exact mul_le_mul_of_nonneg_left k (abs_nonneg a)
    · refine (ab_mul _ _).trans ?_
      rw [hn]; exact mul_le_mul_of_nonneg_left h2 hn0

/-- All digits of `N` in base `β` are at most `H`. -/
def dig (β H : ℕ) : ℕ → ℕ → Bool
  | 0, N => Nat.beq N 0
  | f + 1, N => Nat.ble (Nat.mod N β) H && dig β H f (Nat.div N β)

lemma dig_sound {β H : ℕ} (hβ : 2 * H < β) {e : List ℤ} (he : ab e ≤ H) {f N : ℕ}
    (hN : (N:ℤ) = evZ e β) (h : dig β H f N = true) : nonneg e = true := by
  induction e generalizing f N with
  | nil => rfl
  | cons a e ih =>
    simp only [ab] at he
    have h0 := ab_nonneg e
    have ha : |a| ≤ H := by linarith
    have hb : (0:ℤ) < β := by exact_mod_cast (by omega : 0 < β)
    have hβ' : 2 * (H:ℤ) < β := by exact_mod_cast hβ
    have hm : N % β ≤ H ∧ dig β H (f - 1) (N / β) = true := by
      cases f with
      | zero =>
        have : N = 0 := Nat.eq_of_beq_eq_true h
        subst this
        simp [dig]
      | succ f =>
        simp only [dig, Bool.and_eq_true] at h
        exact ⟨Nat.le_of_ble_eq_true h.1, h.2⟩
    have e1 : ((N % β : ℕ) : ℤ) + β * ((N / β : ℕ) : ℤ) = a + β * evZ e β := by
      rw [show a + β * evZ e β = evZ (a :: e) β from rfl, ← hN]
      exact_mod_cast Nat.mod_add_div N β
    have r0 : (0:ℤ) ≤ ((N % β : ℕ) : ℤ) := Int.natCast_nonneg _
    have r1 : ((N % β : ℕ) : ℤ) ≤ H := by exact_mod_cast hm.1
    obtain ⟨a1, a2⟩ := abs_le.1 ha
    have q : ((N / β : ℕ) : ℤ) = evZ e β := by
      have : (β:ℤ) * (((N / β : ℕ) : ℤ) - evZ e β) = a - ((N % β : ℕ) : ℤ) := by linarith
      by_contra hne
      rcases lt_or_gt_of_ne hne with g | g
      · have : ((N / β : ℕ) : ℤ) - evZ e β ≤ -1 := by linarith [Int.add_one_le_iff.2 g]
        nlinarith
      · have : 1 ≤ ((N / β : ℕ) : ℤ) - evZ e β := by linarith [Int.add_one_le_iff.2 g]
        nlinarith
    rw [q] at e1
    simp only [nonneg, Bool.and_eq_true, decide_eq_true_eq]
    exact ⟨by linarith, ih (by linarith [abs_nonneg a]) q hm.2⟩

/-- Digits of `N`, with the bound `M`, in base `2 ^ K`. -/
def digK (K f : ℕ) (M N : ℤ) : Bool :=
  decide (0 ≤ N) && Nat.ble (Int.toNat M) (Nat.pow 2 K)
    && dig (Nat.pow 2 (Nat.add K 2)) (Nat.pow 2 K) f (Int.toNat N)

def testF (K : ℕ) (p : List ℤ) (A C B E : ℕ) : Bool :=
  digK K (Nat.succ p.length) (hA (Int.ofNat (Nat.add A B)) (Nat.add C E) p)
    (hF (Int.ofNat (Nat.add A (Nat.mul (Nat.pow 2 (Nat.add K 2)) B)))
      (Nat.add C (Nat.mul (Nat.pow 2 (Nat.add K 2)) E)) p)

lemma testF_sound {K : ℕ} {p : List ℤ} {A C B E : ℕ} (h : testF K p A C B E = true) :
    testIv p A C B E = true := by
  simp only [testF, digK, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨h0, hM⟩, hd⟩ := h
  have hM := Nat.le_of_ble_eq_true hM
  have k1 := (hom_ab [(A:ℤ), B] [(C:ℤ), E] p (Int.ofNat (Nat.add A B)) (Nat.add C E)
    (by simp [ab]) (by simp [ab])).2
  have k2 := (hom_ev [(A:ℤ), B] [(C:ℤ), E] p ((2 ^ (K + 2) : ℕ) : ℤ)
    (Int.ofNat (Nat.add A (Nat.mul (Nat.pow 2 (Nat.add K 2)) B)))
    (Nat.add C (Nat.mul (Nat.pow 2 (Nat.add K 2)) E))
    (by simp [evZ]) (by simp [evZ])).2
  refine dig_sound (β := 2 ^ (K + 2)) (H := 2 ^ K) ?_ ?_ ?_ hd
  · have : 0 < 2 ^ K := by positivity
    rw [pow_add]; omega
  · refine k1.trans ?_
    exact (Int.self_le_toNat _).trans (by exact_mod_cast hM)
  · rw [k2]; exact Int.toNat_of_nonneg h0

end LJ.Fast

namespace LJ.Fast

open LJ

def testG (K : ℕ) (p : List ℤ) (A C B E : ℤ) : Bool :=
  decide (0 ≤ A) && decide (0 ≤ C) && decide (0 ≤ B) && decide (0 ≤ E)
    && testF K p (Int.toNat A) (Int.toNat C) (Int.toNat B) (Int.toNat E)

lemma testG_sound {K : ℕ} {p : List ℤ} {A C B E : ℤ} (h : testG K p A C B E = true) :
    testIv p A C B E = true := by
  simp only [testG, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨hA, hC⟩, hB⟩, hE⟩, h⟩ := h
  have := testF_sound h
  rwa [Int.toNat_of_nonneg hA, Int.toNat_of_nonneg hB, Int.toNat_of_nonneg hC,
    Int.toNat_of_nonneg hE] at this

def checkF (K : ℕ) (p : List ℤ) (A C : ℤ) : List (ℤ × ℤ) → Bool
  | [] => decide (0 < C) && testG K p A C 1 0
  | (B, E) :: l => decide (0 < C) && decide (0 < E) && testG K p A C B E && checkF K p B E l

lemma checkF_sound {K : ℕ} {p : List ℤ} {l : List (ℤ × ℤ)} {A C : ℤ}
    (h : checkF K p A C l = true) : check p A C l = true := by
  induction l generalizing A C with
  | nil =>
    simp only [checkF, check, Bool.and_eq_true] at h ⊢
    exact ⟨h.1, testG_sound h.2⟩
  | cons b l ih =>
    simp only [checkF, check, Bool.and_eq_true] at h ⊢
    exact ⟨⟨h.1.1, testG_sound h.1.2⟩, ih h.2⟩

end LJ.Fast
