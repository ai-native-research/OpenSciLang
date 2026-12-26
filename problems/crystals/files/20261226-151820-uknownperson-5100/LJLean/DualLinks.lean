import LJLean.DualStates
import LJLean.CellsSound

/-! Kernel checks of the starting values and of the state chain. -/

namespace LJ.Dual

set_option maxRecDepth 100000

theorem init_ok : init shells start = true := by decide +kernel
theorem init6 : chk0 (6 * q) z6 = true ∧ cm z6 z6 = w6 := by decide +kernel
theorem sA_ok : (shells.map Shell.A).sum = sA := by decide +kernel
theorem zero1 : (zeroPoly D sA shells).take 3 = [0, 0, 0] := by decide +kernel
theorem zero2 : testIv ((zeroPoly D sA shells).drop 3) 0 1 2 1 = true := by decide +kernel
theorem tail_ok : 0 ≤ 100 * (2848 * q - 8 * sA) - 16 * D := by decide +kernel
theorem bound_ok : (shells.map Shell.A).sum * (2 * U) * (6 * q) ^ N < 2 ^ 639 := by decide +kernel
theorem link0 : adv w6 shells 1 z6 start = (a0, b0) := by decide +kernel

end LJ.Dual
