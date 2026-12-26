import LJLean.Cert

/-!
# Excluding all near/far graphs on eleven points

Every near/far graph on `k` points that avoids the excluded patterns is isomorphic to one in a
list `L k`. The step from `k` to `k + 1` is checked by a decision tree for each member of `L k`
that asks which old points the new point is near to.
-/

namespace LJ.Dirs

def edge (rows : List ℕ) (i j : ℕ) : Bool := (rows.getD i 0).testBit j

/-- `σ` realises the graph `rows` on `k` points inside the relation `a` on `0, …, n-1`. -/
structure Emb (a : ℕ → ℕ → Bool) (n k : ℕ) (rows : List ℕ) (σ : ℕ → ℕ) : Prop where
  lt : ∀ i < k, σ i < n
  inj : ∀ j < k, ∀ i < j, σ i ≠ σ j
  adj : ∀ j < k, ∀ i < j, a (σ i) (σ j) = edge rows i j

/-- Decision trees. `P p e`: pattern `p` occurs at the points `e`. `N c e`: the graph is the `c`-th
member of the next list. `B i t f`: is the new point near to point `i`? -/
inductive DT
  | P (p : ℕ) (e : List ℕ)
  | N (c : ℕ) (e : List ℕ)
  | B (i : ℕ) (t f : DT)

/-- The pair `u < v ≤ k` is known to have label `b`. Near and far neighbours of the new point `k`
found so far are the bits of `Y` and `Z`. -/
def known (rows : List ℕ) (k Y Z u v : ℕ) (b : Bool) : Bool :=
  if v = k then (if b then Y.testBit u else Z.testBit u) else edge rows u v == b

def leaf (rows : List ℕ) (k Y Z s : ℕ) (pat e : List ℕ) : Bool :=
  allN s fun j => let v := e.getD j 0
    decide (v ≤ k) && allN j fun i => let u := e.getD i 0
      if u < v then known rows k Y Z u v (edge pat i j)
      else decide (v < u) && known rows k Y Z v u (edge pat i j)

def walk (pats : List (ℕ × List ℕ)) (next : List (List ℕ)) (rows : List ℕ) (k : ℕ) :
    ℕ → ℕ → DT → Bool
  | Y, Z, .P p e => match pats[p]? with
    | some q => leaf rows k Y Z q.1 q.2 e
    | none => false
  | Y, Z, .N c e => match next[c]? with
    | some q => leaf rows k Y Z (k + 1) q e
    | none => false
  | Y, Z, .B i t f => decide (i < k) && walk pats next rows k (Y ||| 2 ^ i) Z t
      && walk pats next rows k Y (Z ||| 2 ^ i) f

def step (pats : List (ℕ × List ℕ)) (next : List (List ℕ)) (k : ℕ) (cl : List (List ℕ × DT)) :
    Bool := cl.all fun q => walk pats next q.1 k 0 0 q.2

section
variable {a : ℕ → ℕ → Bool} {n k : ℕ} {rows : List ℕ} {σ : ℕ → ℕ} {w Y Z : ℕ}

/-- What the masks say about the new point `w`. -/
def Inv (a : ℕ → ℕ → Bool) (σ : ℕ → ℕ) (k w Y Z : ℕ) : Prop :=
  ∀ i < k, (Y.testBit i = true → a (σ i) w = true) ∧ (Z.testBit i = true → a (σ i) w = false)

lemma known_sound (h : Emb a n k rows σ) (hI : Inv a σ k w Y Z) {u v : ℕ} {b : Bool} (huv : u < v)
    (hv : v ≤ k) (hk : known rows k Y Z u v b = true) :
    a (if u = k then w else σ u) (if v = k then w else σ v) = b := by
  have hu : u ≠ k := by omega
  rw [if_neg hu]
  unfold known at hk
  by_cases hvk : v = k
  · rw [if_pos hvk] at hk ⊢
    have := hI u (by omega)
    cases b
    · exact this.2 (by simpa using hk)
    · exact this.1 (by simpa using hk)
  · rw [if_neg hvk] at hk ⊢
    rw [h.adj v (by omega) u huv]
    simpa using hk

lemma leaf_sound (ha : ∀ i j, a i j = a j i) (h : Emb a n k rows σ) (hI : Inv a σ k w Y Z)
    (hw : w < n) (hw' : ∀ i < k, σ i ≠ w) {s : ℕ} {pat e : List ℕ}
    (hl : leaf rows k Y Z s pat e = true) : ∃ τ, Emb a n s pat τ := by
  have inj : ∀ u v, u < v → v ≤ k →
      (if u = k then w else σ u) ≠ (if v = k then w else σ v) := by
    intro u v huv hv
    rw [if_neg (by omega : u ≠ k)]
    by_cases hvk : v = k
    · rw [if_pos hvk]; exact hw' u (by omega)
    · rw [if_neg hvk]; exact h.inj v (by omega) u huv
  have key : ∀ j < s, e.getD j 0 ≤ k ∧ ∀ i < j,
      (if e.getD i 0 < e.getD j 0 then known rows k Y Z (e.getD i 0) (e.getD j 0) (edge pat i j)
        else decide (e.getD j 0 < e.getD i 0)
          && known rows k Y Z (e.getD j 0) (e.getD i 0) (edge pat i j)) = true := by
    intro j hj
    have := allN_eq hl j hj
    simp only [Bool.and_eq_true, decide_eq_true_eq] at this
    exact ⟨this.1, fun i hi => allN_eq this.2 i hi⟩
  refine ⟨fun i => if e.getD i 0 = k then w else σ (e.getD i 0), ⟨?_, ?_, ?_⟩⟩
  · intro i hi
    have := (key i hi).1
    beta_reduce
    split_ifs with h1
    · exact hw
    · exact h.lt _ (by omega)
  · intro j hj i hi
    have h1 := (key j hj).2 i hi
    have h2 := (key j hj).1
    have h3 := (key i (hi.trans hj)).1
    by_cases hc : e.getD i 0 < e.getD j 0
    · exact inj _ _ hc h2
    · rw [if_neg hc, Bool.and_eq_true, decide_eq_true_eq] at h1
      exact (inj _ _ h1.1 h3).symm
  · intro j hj i hi
    have h1 := (key j hj).2 i hi
    have h2 := (key j hj).1
    have h3 := (key i (hi.trans hj)).1
    by_cases hc : e.getD i 0 < e.getD j 0
    · rw [if_pos hc] at h1
      exact known_sound h hI hc h2 h1
    · rw [if_neg hc, Bool.and_eq_true, decide_eq_true_eq] at h1
      beta_reduce
      rw [ha]
      exact known_sound h hI h1.1 h3 h1.2

lemma walk_sound (ha : ∀ i j, a i j = a j i) (h : Emb a n k rows σ) (hw : w < n)
    (hw' : ∀ i < k, σ i ≠ w) {pats : List (ℕ × List ℕ)} {next : List (List ℕ)}
    (hp : ∀ q ∈ pats, ¬ ∃ τ, Emb a n q.1 q.2 τ) (T : DT) (hI : Inv a σ k w Y Z)
    (hT : walk pats next rows k Y Z T = true) : ∃ q ∈ next, ∃ τ, Emb a n (k + 1) q τ := by
  induction T generalizing Y Z with
  | P p e =>
    unfold walk at hT
    split at hT
    · rename_i q hq
      exact absurd (leaf_sound ha h hI hw hw' hT) (hp q (List.mem_of_getElem? hq))
    · simp at hT
  | N c e =>
    unfold walk at hT
    split at hT
    · rename_i q hq
      exact ⟨q, List.mem_of_getElem? hq, leaf_sound ha h hI hw hw' hT⟩
    · simp at hT
  | B i t f iht ihf =>
    simp only [walk, Bool.and_eq_true, decide_eq_true_eq] at hT
    obtain ⟨⟨hi, h1⟩, h2⟩ := hT
    cases hc : a (σ i) w
    · refine ihf (fun j hj => ⟨(hI j hj).1, fun hz => ?_⟩) h2
      rw [Nat.testBit_or, Nat.testBit_two_pow, Bool.or_eq_true, decide_eq_true_eq] at hz
      rcases hz with hz | rfl
      · exact (hI j hj).2 hz
      · exact hc
    · refine iht (fun j hj => ⟨fun hz => ?_, (hI j hj).2⟩) h1
      rw [Nat.testBit_or, Nat.testBit_two_pow, Bool.or_eq_true, decide_eq_true_eq] at hz
      rcases hz with hz | rfl
      · exact (hI j hj).1 hz
      · exact hc

theorem step_sound (ha : ∀ i j, a i j = a j i) {pats : List (ℕ × List ℕ)}
    (hp : ∀ q ∈ pats, ¬ ∃ τ, Emb a n q.1 q.2 τ) (hk : k < n) {next : List (List ℕ)}
    {cl : List (List ℕ × DT)} (hs : step pats next k cl = true)
    (h : ∃ q ∈ cl.map Prod.fst, ∃ σ, Emb a n k q σ) : ∃ q ∈ next, ∃ τ, Emb a n (k + 1) q τ := by
  obtain ⟨q, hq, σ, h⟩ := h
  obtain ⟨r, hr, rfl⟩ := List.mem_map.1 hq
  obtain ⟨w, hw, hw'⟩ : ∃ w < n, ∀ i < k, σ i ≠ w := by
    by_contra hcon
    push Not at hcon
    have : Finset.range n ⊆ (Finset.range k).image σ := by
      intro w hw
      obtain ⟨i, hi, e⟩ := hcon w (Finset.mem_range.1 hw)
      exact Finset.mem_image.2 ⟨i, Finset.mem_range.2 hi, e⟩
    have := (Finset.card_le_card this).trans Finset.card_image_le
    simp at this; omega
  exact walk_sound ha h hw hw' hp r.2 (fun i _ => by simp) (List.all_eq_true.1 hs r hr)

end
end LJ.Dirs
