import LJLean.DualLinks
import LJLean.Freq.C0
import LJLean.Freq.C1
import LJLean.Freq.C2
import LJLean.Freq.C3
import LJLean.Freq.C4
import LJLean.Freq.C5
import LJLean.Freq.C6
import LJLean.Freq.C7

/-! The transform of the dual measure is nonnegative at every frequency. -/

namespace LJ.Dual

lemma u_pos : 0 < u := by unfold u; positivity

lemma good6 : Good z6 ((6 * q : ℤ) / Q : ℝ) (3 * u) :=
  chk0_sound (by norm_num [q]) le_rfl init6.1

lemma goodw6 : Good w6 (2 * ((6 * q : ℤ) / Q : ℝ)) (9 * u) := init6.2 ▸ good_sq good6

lemma sA_real : ((shells.map fun s => (s.A : ℝ)).sum) = sA := by
  rw [← sA_ok, Int.cast_list_sum, List.map_map]; rfl

lemma D_nonneg : 0 ≤ D := by norm_num [D]

lemma states1 : States shells start 1 (eM 1) := init_sound init_ok

lemma shells_ok : ∀ s ∈ shells, ShellOK s := by
  intro s hs
  obtain ⟨i, hi, rfl⟩ := List.mem_iff_getElem.1 hs
  have h := List.forall₂_iff_get.1 states1
  exact (h.2 i hi (h.1 ▸ hi)).1

lemma eM_small {M : ℤ} (h : M ≤ 10000) : eM M ≤ 1 / 100 := by
  have : (M : ℝ) ≤ 10000 := by exact_mod_cast h
  unfold eM u
  have h2 : 10 * ((M:ℝ) + 1) * (1 / 2 ^ 80) ≤ 10 * (10000 + 1) * (1 / 2 ^ 80) := by gcongr
  refine h2.trans (by norm_num)

/-- The state at a chunk boundary. -/
def At (M : ℤ) (z : ℤ × ℤ) (Z : List (ℤ × ℤ)) : Prop :=
  States shells Z M (eM M) ∧ Good z (M * ((6 * q : ℤ) / Q : ℝ)) (eM M)

lemma At.next {M : ℤ} {z z' : ℤ × ℤ} {Z Z' : List (ℤ × ℤ)} (h : At M z Z) (m : ℕ) (hM : 0 ≤ M)
    (hs : M + 2 * m ≤ 10000) (hl : adv w6 shells m z Z = (z', Z')) : At (M + 2 * m) z' Z' := by
  have := adv_sound goodw6 m M z Z hM (eM_small hs) h.1 h.2
  rw [hl] at this
  exact this

lemma At.cells {M : ℤ} {z : ℤ × ℤ} {Z : List (ℤ × ℤ)} (h : At M z Z) (m : ℕ) (hm : m ≠ 0)
    (hM : 0 ≤ M) (hs : M + 2 * m ≤ 10000) (hr : run D sA w6 shells m M z Z = true) {κ : ℝ}
    (h1 : (M - 1 : ℝ) ≤ κ) (h2 : κ ≤ M + 2 * m - 1) : 0 ≤ Phi D shells κ :=
  run_sound D_nonneg sA_real bound_ok goodw6 m M z Z hM (eM_small hs) h.1 h.2 hr κ h1 h2 hm

lemma at0 : At 3 a0 b0 := by
  have h : At 1 z6 start := by
    refine ⟨by simpa using states1, ?_⟩
    have := good6
    unfold Good at this ⊢
    rw [Int.cast_one, one_mul]
    refine this.trans ?_
    have := u_pos
    unfold eM; push_cast; linarith
  exact h.next 1 (by norm_num) (by norm_num) link0

lemma at1 : At 43 a1 b1 := at0.next 20 (by norm_num) (by norm_num) link1
lemma at2 : At 83 a2 b2 := at1.next 20 (by norm_num) (by norm_num) link2
lemma at3 : At 123 a3 b3 := at2.next 20 (by norm_num) (by norm_num) link3
lemma at4 : At 163 a4 b4 := at3.next 20 (by norm_num) (by norm_num) link4
lemma at5 : At 203 a5 b5 := at4.next 20 (by norm_num) (by norm_num) link5
lemma at6 : At 243 a6 b6 := at5.next 20 (by norm_num) (by norm_num) link6
lemma at7 : At 283 a7 b7 := at6.next 20 (by norm_num) (by norm_num) link7
lemma at8 : At 323 a8 b8 := at7.next 20 (by norm_num) (by norm_num) link8
lemma at9 : At 363 a9 b9 := at8.next 20 (by norm_num) (by norm_num) link9
lemma at10 : At 403 a10 b10 := at9.next 20 (by norm_num) (by norm_num) link10
lemma at11 : At 443 a11 b11 := at10.next 20 (by norm_num) (by norm_num) link11
lemma at12 : At 483 a12 b12 := at11.next 20 (by norm_num) (by norm_num) link12
lemma at13 : At 523 a13 b13 := at12.next 20 (by norm_num) (by norm_num) link13
lemma at14 : At 563 a14 b14 := at13.next 20 (by norm_num) (by norm_num) link14
lemma at15 : At 603 a15 b15 := at14.next 20 (by norm_num) (by norm_num) link15
lemma at16 : At 643 a16 b16 := at15.next 20 (by norm_num) (by norm_num) link16
lemma at17 : At 683 a17 b17 := at16.next 20 (by norm_num) (by norm_num) link17
lemma at18 : At 723 a18 b18 := at17.next 20 (by norm_num) (by norm_num) link18
lemma at19 : At 763 a19 b19 := at18.next 20 (by norm_num) (by norm_num) link19
lemma at20 : At 803 a20 b20 := at19.next 20 (by norm_num) (by norm_num) link20
lemma at21 : At 843 a21 b21 := at20.next 20 (by norm_num) (by norm_num) link21
lemma at22 : At 883 a22 b22 := at21.next 20 (by norm_num) (by norm_num) link22
lemma at23 : At 923 a23 b23 := at22.next 20 (by norm_num) (by norm_num) link23
lemma at24 : At 963 a24 b24 := at23.next 20 (by norm_num) (by norm_num) link24
lemma at25 : At 1003 a25 b25 := at24.next 20 (by norm_num) (by norm_num) link25
lemma at26 : At 1043 a26 b26 := at25.next 20 (by norm_num) (by norm_num) link26
lemma at27 : At 1083 a27 b27 := at26.next 20 (by norm_num) (by norm_num) link27
lemma at28 : At 1123 a28 b28 := at27.next 20 (by norm_num) (by norm_num) link28
lemma at29 : At 1163 a29 b29 := at28.next 20 (by norm_num) (by norm_num) link29
lemma at30 : At 1203 a30 b30 := at29.next 20 (by norm_num) (by norm_num) link30
lemma at31 : At 1243 a31 b31 := at30.next 20 (by norm_num) (by norm_num) link31
lemma at32 : At 1283 a32 b32 := at31.next 20 (by norm_num) (by norm_num) link32
lemma at33 : At 1323 a33 b33 := at32.next 20 (by norm_num) (by norm_num) link33
lemma at34 : At 1363 a34 b34 := at33.next 20 (by norm_num) (by norm_num) link34
lemma at35 : At 1403 a35 b35 := at34.next 20 (by norm_num) (by norm_num) link35
lemma at36 : At 1443 a36 b36 := at35.next 20 (by norm_num) (by norm_num) link36
lemma at37 : At 1483 a37 b37 := at36.next 20 (by norm_num) (by norm_num) link37
lemma at38 : At 1523 a38 b38 := at37.next 20 (by norm_num) (by norm_num) link38
lemma at39 : At 1563 a39 b39 := at38.next 20 (by norm_num) (by norm_num) link39
lemma at40 : At 1603 a40 b40 := at39.next 20 (by norm_num) (by norm_num) link40
lemma at41 : At 1643 a41 b41 := at40.next 20 (by norm_num) (by norm_num) link41
lemma at42 : At 1683 a42 b42 := at41.next 20 (by norm_num) (by norm_num) link42
lemma at43 : At 1723 a43 b43 := at42.next 20 (by norm_num) (by norm_num) link43
lemma at44 : At 1763 a44 b44 := at43.next 20 (by norm_num) (by norm_num) link44
lemma at45 : At 1803 a45 b45 := at44.next 20 (by norm_num) (by norm_num) link45
lemma at46 : At 1843 a46 b46 := at45.next 20 (by norm_num) (by norm_num) link46
lemma at47 : At 1883 a47 b47 := at46.next 20 (by norm_num) (by norm_num) link47
lemma at48 : At 1923 a48 b48 := at47.next 20 (by norm_num) (by norm_num) link48
lemma at49 : At 1963 a49 b49 := at48.next 20 (by norm_num) (by norm_num) link49
lemma at50 : At 2003 a50 b50 := at49.next 20 (by norm_num) (by norm_num) link50
lemma at51 : At 2043 a51 b51 := at50.next 20 (by norm_num) (by norm_num) link51
lemma at52 : At 2083 a52 b52 := at51.next 20 (by norm_num) (by norm_num) link52
lemma at53 : At 2123 a53 b53 := at52.next 20 (by norm_num) (by norm_num) link53
lemma at54 : At 2163 a54 b54 := at53.next 20 (by norm_num) (by norm_num) link54
lemma at55 : At 2203 a55 b55 := at54.next 20 (by norm_num) (by norm_num) link55
lemma at56 : At 2243 a56 b56 := at55.next 20 (by norm_num) (by norm_num) link56
lemma at57 : At 2283 a57 b57 := at56.next 20 (by norm_num) (by norm_num) link57
lemma at58 : At 2323 a58 b58 := at57.next 20 (by norm_num) (by norm_num) link58
lemma at59 : At 2363 a59 b59 := at58.next 20 (by norm_num) (by norm_num) link59
lemma at60 : At 2403 a60 b60 := at59.next 20 (by norm_num) (by norm_num) link60
lemma at61 : At 2443 a61 b61 := at60.next 20 (by norm_num) (by norm_num) link61
lemma at62 : At 2483 a62 b62 := at61.next 20 (by norm_num) (by norm_num) link62
lemma at63 : At 2523 a63 b63 := at62.next 20 (by norm_num) (by norm_num) link63
lemma at64 : At 2563 a64 b64 := at63.next 20 (by norm_num) (by norm_num) link64
lemma at65 : At 2603 a65 b65 := at64.next 20 (by norm_num) (by norm_num) link65
lemma at66 : At 2643 a66 b66 := at65.next 20 (by norm_num) (by norm_num) link66
lemma at67 : At 2683 a67 b67 := at66.next 20 (by norm_num) (by norm_num) link67
lemma at68 : At 2723 a68 b68 := at67.next 20 (by norm_num) (by norm_num) link68
lemma at69 : At 2763 a69 b69 := at68.next 20 (by norm_num) (by norm_num) link69
lemma at70 : At 2803 a70 b70 := at69.next 20 (by norm_num) (by norm_num) link70
lemma at71 : At 2843 a71 b71 := at70.next 20 (by norm_num) (by norm_num) link71

theorem Phi_nonneg {κ : ℝ} (h0 : 0 ≤ κ) : 0 ≤ Phi D shells κ := by
  by_cases h : κ < 2
  · exact zero_sound D_nonneg sA_real shells_ok zero1 zero2 h0 h
  push Not at h
  by_cases h0 : κ ≤ 42
  · exact at0.cells 20 (by norm_num) (by norm_num) (by norm_num) run0
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h0
  by_cases h1 : κ ≤ 82
  · exact at1.cells 20 (by norm_num) (by norm_num) (by norm_num) run1
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h1
  by_cases h2 : κ ≤ 122
  · exact at2.cells 20 (by norm_num) (by norm_num) (by norm_num) run2
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h2
  by_cases h3 : κ ≤ 162
  · exact at3.cells 20 (by norm_num) (by norm_num) (by norm_num) run3
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h3
  by_cases h4 : κ ≤ 202
  · exact at4.cells 20 (by norm_num) (by norm_num) (by norm_num) run4
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h4
  by_cases h5 : κ ≤ 242
  · exact at5.cells 20 (by norm_num) (by norm_num) (by norm_num) run5
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h5
  by_cases h6 : κ ≤ 282
  · exact at6.cells 20 (by norm_num) (by norm_num) (by norm_num) run6
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h6
  by_cases h7 : κ ≤ 322
  · exact at7.cells 20 (by norm_num) (by norm_num) (by norm_num) run7
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h7
  by_cases h8 : κ ≤ 362
  · exact at8.cells 20 (by norm_num) (by norm_num) (by norm_num) run8
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h8
  by_cases h9 : κ ≤ 402
  · exact at9.cells 20 (by norm_num) (by norm_num) (by norm_num) run9
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h9
  by_cases h10 : κ ≤ 442
  · exact at10.cells 20 (by norm_num) (by norm_num) (by norm_num) run10
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h10
  by_cases h11 : κ ≤ 482
  · exact at11.cells 20 (by norm_num) (by norm_num) (by norm_num) run11
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h11
  by_cases h12 : κ ≤ 522
  · exact at12.cells 20 (by norm_num) (by norm_num) (by norm_num) run12
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h12
  by_cases h13 : κ ≤ 562
  · exact at13.cells 20 (by norm_num) (by norm_num) (by norm_num) run13
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h13
  by_cases h14 : κ ≤ 602
  · exact at14.cells 20 (by norm_num) (by norm_num) (by norm_num) run14
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h14
  by_cases h15 : κ ≤ 642
  · exact at15.cells 20 (by norm_num) (by norm_num) (by norm_num) run15
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h15
  by_cases h16 : κ ≤ 682
  · exact at16.cells 20 (by norm_num) (by norm_num) (by norm_num) run16
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h16
  by_cases h17 : κ ≤ 722
  · exact at17.cells 20 (by norm_num) (by norm_num) (by norm_num) run17
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h17
  by_cases h18 : κ ≤ 762
  · exact at18.cells 20 (by norm_num) (by norm_num) (by norm_num) run18
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h18
  by_cases h19 : κ ≤ 802
  · exact at19.cells 20 (by norm_num) (by norm_num) (by norm_num) run19
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h19
  by_cases h20 : κ ≤ 842
  · exact at20.cells 20 (by norm_num) (by norm_num) (by norm_num) run20
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h20
  by_cases h21 : κ ≤ 882
  · exact at21.cells 20 (by norm_num) (by norm_num) (by norm_num) run21
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h21
  by_cases h22 : κ ≤ 922
  · exact at22.cells 20 (by norm_num) (by norm_num) (by norm_num) run22
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h22
  by_cases h23 : κ ≤ 962
  · exact at23.cells 20 (by norm_num) (by norm_num) (by norm_num) run23
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h23
  by_cases h24 : κ ≤ 1002
  · exact at24.cells 20 (by norm_num) (by norm_num) (by norm_num) run24
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h24
  by_cases h25 : κ ≤ 1042
  · exact at25.cells 20 (by norm_num) (by norm_num) (by norm_num) run25
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h25
  by_cases h26 : κ ≤ 1082
  · exact at26.cells 20 (by norm_num) (by norm_num) (by norm_num) run26
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h26
  by_cases h27 : κ ≤ 1122
  · exact at27.cells 20 (by norm_num) (by norm_num) (by norm_num) run27
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h27
  by_cases h28 : κ ≤ 1162
  · exact at28.cells 20 (by norm_num) (by norm_num) (by norm_num) run28
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h28
  by_cases h29 : κ ≤ 1202
  · exact at29.cells 20 (by norm_num) (by norm_num) (by norm_num) run29
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h29
  by_cases h30 : κ ≤ 1242
  · exact at30.cells 20 (by norm_num) (by norm_num) (by norm_num) run30
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h30
  by_cases h31 : κ ≤ 1282
  · exact at31.cells 20 (by norm_num) (by norm_num) (by norm_num) run31
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h31
  by_cases h32 : κ ≤ 1322
  · exact at32.cells 20 (by norm_num) (by norm_num) (by norm_num) run32
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h32
  by_cases h33 : κ ≤ 1362
  · exact at33.cells 20 (by norm_num) (by norm_num) (by norm_num) run33
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h33
  by_cases h34 : κ ≤ 1402
  · exact at34.cells 20 (by norm_num) (by norm_num) (by norm_num) run34
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h34
  by_cases h35 : κ ≤ 1442
  · exact at35.cells 20 (by norm_num) (by norm_num) (by norm_num) run35
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h35
  by_cases h36 : κ ≤ 1482
  · exact at36.cells 20 (by norm_num) (by norm_num) (by norm_num) run36
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h36
  by_cases h37 : κ ≤ 1522
  · exact at37.cells 20 (by norm_num) (by norm_num) (by norm_num) run37
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h37
  by_cases h38 : κ ≤ 1562
  · exact at38.cells 20 (by norm_num) (by norm_num) (by norm_num) run38
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h38
  by_cases h39 : κ ≤ 1602
  · exact at39.cells 20 (by norm_num) (by norm_num) (by norm_num) run39
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h39
  by_cases h40 : κ ≤ 1642
  · exact at40.cells 20 (by norm_num) (by norm_num) (by norm_num) run40
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h40
  by_cases h41 : κ ≤ 1682
  · exact at41.cells 20 (by norm_num) (by norm_num) (by norm_num) run41
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h41
  by_cases h42 : κ ≤ 1722
  · exact at42.cells 20 (by norm_num) (by norm_num) (by norm_num) run42
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h42
  by_cases h43 : κ ≤ 1762
  · exact at43.cells 20 (by norm_num) (by norm_num) (by norm_num) run43
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h43
  by_cases h44 : κ ≤ 1802
  · exact at44.cells 20 (by norm_num) (by norm_num) (by norm_num) run44
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h44
  by_cases h45 : κ ≤ 1842
  · exact at45.cells 20 (by norm_num) (by norm_num) (by norm_num) run45
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h45
  by_cases h46 : κ ≤ 1882
  · exact at46.cells 20 (by norm_num) (by norm_num) (by norm_num) run46
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h46
  by_cases h47 : κ ≤ 1922
  · exact at47.cells 20 (by norm_num) (by norm_num) (by norm_num) run47
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h47
  by_cases h48 : κ ≤ 1962
  · exact at48.cells 20 (by norm_num) (by norm_num) (by norm_num) run48
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h48
  by_cases h49 : κ ≤ 2002
  · exact at49.cells 20 (by norm_num) (by norm_num) (by norm_num) run49
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h49
  by_cases h50 : κ ≤ 2042
  · exact at50.cells 20 (by norm_num) (by norm_num) (by norm_num) run50
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h50
  by_cases h51 : κ ≤ 2082
  · exact at51.cells 20 (by norm_num) (by norm_num) (by norm_num) run51
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h51
  by_cases h52 : κ ≤ 2122
  · exact at52.cells 20 (by norm_num) (by norm_num) (by norm_num) run52
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h52
  by_cases h53 : κ ≤ 2162
  · exact at53.cells 20 (by norm_num) (by norm_num) (by norm_num) run53
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h53
  by_cases h54 : κ ≤ 2202
  · exact at54.cells 20 (by norm_num) (by norm_num) (by norm_num) run54
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h54
  by_cases h55 : κ ≤ 2242
  · exact at55.cells 20 (by norm_num) (by norm_num) (by norm_num) run55
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h55
  by_cases h56 : κ ≤ 2282
  · exact at56.cells 20 (by norm_num) (by norm_num) (by norm_num) run56
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h56
  by_cases h57 : κ ≤ 2322
  · exact at57.cells 20 (by norm_num) (by norm_num) (by norm_num) run57
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h57
  by_cases h58 : κ ≤ 2362
  · exact at58.cells 20 (by norm_num) (by norm_num) (by norm_num) run58
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h58
  by_cases h59 : κ ≤ 2402
  · exact at59.cells 20 (by norm_num) (by norm_num) (by norm_num) run59
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h59
  by_cases h60 : κ ≤ 2442
  · exact at60.cells 20 (by norm_num) (by norm_num) (by norm_num) run60
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h60
  by_cases h61 : κ ≤ 2482
  · exact at61.cells 20 (by norm_num) (by norm_num) (by norm_num) run61
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h61
  by_cases h62 : κ ≤ 2522
  · exact at62.cells 20 (by norm_num) (by norm_num) (by norm_num) run62
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h62
  by_cases h63 : κ ≤ 2562
  · exact at63.cells 20 (by norm_num) (by norm_num) (by norm_num) run63
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h63
  by_cases h64 : κ ≤ 2602
  · exact at64.cells 20 (by norm_num) (by norm_num) (by norm_num) run64
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h64
  by_cases h65 : κ ≤ 2642
  · exact at65.cells 20 (by norm_num) (by norm_num) (by norm_num) run65
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h65
  by_cases h66 : κ ≤ 2682
  · exact at66.cells 20 (by norm_num) (by norm_num) (by norm_num) run66
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h66
  by_cases h67 : κ ≤ 2722
  · exact at67.cells 20 (by norm_num) (by norm_num) (by norm_num) run67
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h67
  by_cases h68 : κ ≤ 2762
  · exact at68.cells 20 (by norm_num) (by norm_num) (by norm_num) run68
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h68
  by_cases h69 : κ ≤ 2802
  · exact at69.cells 20 (by norm_num) (by norm_num) (by norm_num) run69
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h69
  by_cases h70 : κ ≤ 2842
  · exact at70.cells 20 (by norm_num) (by norm_num) (by norm_num) run70
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h70
  by_cases h71 : κ ≤ 2848
  · exact at71.cells 3 (by norm_num) (by norm_num) (by norm_num) run71
      (by push_cast; linarith) (by push_cast; linarith)
  push Not at h71
  refine tail_sound D_nonneg sA_real shells_ok (K := 2848) (by norm_num) ?_ h71.le
  exact_mod_cast tail_ok

end LJ.Dual
