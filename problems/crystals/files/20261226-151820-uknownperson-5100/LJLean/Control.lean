import LJLean.ShellMain
import LJLean.Pat.C5_0

/-! # Controls: the checking programs reject damaged data. -/

set_option maxRecDepth 1000000

namespace LJ

open Lower

/-- The bound cannot be replaced by `-9.115582909`. -/
example : ¬ orig (0 :: 0 :: pS) 0 * 2 ^ 50 * 10 ^ 9 + 2 * denS * 5 * msum rowsS * 10 ^ 9
    ≤ 9115582909 * (2 * denS * 2 ^ 50) := by decide +kernel

/-- Without the shells the space condition fails for distances near `0.98`. -/
example : chainF 3900 [] sS tS 97740 (List.replicate 20 0) pieces4 = false := by decide +kernel

/-- The spectral condition fails without its cuts. -/
example : Fast.checkF 1000 pS 0 1 [] = false := by decide +kernel

/-- A certificate for five far directions does not exclude five near directions. -/
example : ({ Dirs.c5_0 with rows := [30, 29, 27, 23, 15] } : Dirs.Cert).ok = false := by
  decide +kernel

/-- The multipliers of that certificate are needed. -/
example : ({ Dirs.c5_0 with g1 := [] } : Dirs.Cert).ok = false := by decide +kernel

end LJ
