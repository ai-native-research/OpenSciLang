import LJLean.Graph.All
import LJLean.Pat.C4_51
import LJLean.Pat.C4_63
import LJLean.Pat.C5_0
import LJLean.Pat.C5_992
import LJLean.Pat.C5_1016
import LJLean.Pat.C6_28864
import LJLean.Pat.C6_29459
import LJLean.Pat.C6_32530
import LJLean.Pat.C7_873505
import LJLean.Pat.C7_1049092
import LJLean.Pat.C7_1859588
import LJLean.Pat.C8_218769792
import LJLean.Pat.C8_236192020
import LJLean.Pat.C8_252920332
import LJLean.Pat.C9_64643403919
import LJLean.Pat.C10_14580273651987
import LJLean.Pat.C10_33041267960147
import LJLean.Pat.C10_33041267960083
import LJLean.Pat.C9_64630374698
import LJLean.Pat.C5_960
import LJLean.Pat.C6_31552
import LJLean.Pat.C7_1581344
import LJLean.Pat.C7_1722488
import LJLean.Pat.C7_1795588
import LJLean.Pat.C7_1855616
import LJLean.Pat.C7_1985569
import LJLean.Pat.C7_1990912
import LJLean.Pat.C8_221782404
import LJLean.Pat.C8_227285184
import LJLean.Pat.C8_228081825
import LJLean.Pat.C8_252450884
import LJLean.Pat.C8_252842642
import LJLean.Pat.C8_253233186
import LJLean.Pat.C8_253235336
import LJLean.Pat.C8_253239568
import LJLean.Pat.C8_253372736

/-!
# At most ten directions

There are no eleven unit vectors in `ℝ³` whose pairwise inner products all lie in
`[1859/4096, 2231/4096]` or below `-428/4096`. This covers angles in `[57°, 63°]` and
`[96°, 180°]`.
-/

open scoped RealInnerProductSpace

namespace LJ.Dirs

lemma not_far_of_near {s : ℝ} (h : nearT s) : ¬ farT s := by
  unfold nearT farT at *; intro h2; linarith [h.1]

theorem ten_directions (y : Fin 11 → E3) (hy : ∀ i, ‖y i‖ = 1)
    (h : ∀ i j, i ≠ j → nearT ⟪y i, y j⟫ ∨ farT ⟪y i, y j⟫) : False := by
  classical
  let x : ℕ → E3 := fun n => if hn : n < 11 then y ⟨n, hn⟩ else y 0
  have hx : ∀ n, ‖x n‖ = 1 := fun n => by
    simp only [x]; split_ifs <;> exact hy _
  let a : ℕ → ℕ → Bool := fun i j => decide (nearT (t x i j))
  have ha : ∀ i j, a i j = a j i := fun i j => by simp only [a, t_comm x i j]
  have key : ∀ C : Cert, C.ok = true → ¬ ∃ τ, Emb a 11 C.k C.rows τ := by
    rintro C hC ⟨τ, hτ⟩
    refine C.sound hC (fun n => x (τ n)) ⟨fun n => hx _, fun j hj i hi => ?_⟩
    have e : a (τ i) (τ j) = C.adj i j := hτ.adj j hj i hi
    have hlab : nearT (t x (τ i) (τ j)) ∨ farT (t x (τ i) (τ j)) := by
      have h1 := hτ.lt i (hi.trans hj)
      have h2 := hτ.lt j hj
      have := h ⟨τ i, h1⟩ ⟨τ j, h2⟩ (by simpa using hτ.inj j hj i hi)
      simpa only [t, x, h1, h2, dif_pos] using this
    change if C.adj i j then nearT (t x (τ i) (τ j)) else farT (t x (τ i) (τ j))
    rw [← e]
    by_cases hn : nearT (t x (τ i) (τ j))
    · simp [a, hn]
    · simpa [a, hn] using hlab.resolve_left hn
  refine classify ha fun q hq => ?_
  simp only [pats, List.mem_cons, List.not_mem_nil, or_false] at hq
  rcases hq with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · exact key c4_51 c4_51_ok
  · exact key c4_63 c4_63_ok
  · exact key c5_0 c5_0_ok
  · exact key c5_992 c5_992_ok
  · exact key c5_1016 c5_1016_ok
  · exact key c6_28864 c6_28864_ok
  · exact key c6_29459 c6_29459_ok
  · exact key c6_32530 c6_32530_ok
  · exact key c7_873505 c7_873505_ok
  · exact key c7_1049092 c7_1049092_ok
  · exact key c7_1859588 c7_1859588_ok
  · exact key c8_218769792 c8_218769792_ok
  · exact key c8_236192020 c8_236192020_ok
  · exact key c8_252920332 c8_252920332_ok
  · exact key c9_64643403919 c9_64643403919_ok
  · exact key c10_14580273651987 c10_14580273651987_ok
  · exact key c10_33041267960147 c10_33041267960147_ok
  · exact key c10_33041267960083 c10_33041267960083_ok
  · exact key c9_64630374698 c9_64630374698_ok
  · exact key c5_960 c5_960_ok
  · exact key c6_31552 c6_31552_ok
  · exact key c7_1581344 c7_1581344_ok
  · exact key c7_1722488 c7_1722488_ok
  · exact key c7_1795588 c7_1795588_ok
  · exact key c7_1855616 c7_1855616_ok
  · exact key c7_1985569 c7_1985569_ok
  · exact key c7_1990912 c7_1990912_ok
  · exact key c8_221782404 c8_221782404_ok
  · exact key c8_227285184 c8_227285184_ok
  · exact key c8_228081825 c8_228081825_ok
  · exact key c8_252450884 c8_252450884_ok
  · exact key c8_252842642 c8_252842642_ok
  · exact key c8_253233186 c8_253233186_ok
  · exact key c8_253235336 c8_253235336_ok
  · exact key c8_253239568 c8_253239568_ok
  · exact key c8_253372736 c8_253372736_ok

end LJ.Dirs
