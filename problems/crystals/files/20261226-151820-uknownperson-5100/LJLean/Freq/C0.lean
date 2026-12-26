import LJLean.DualStates

/-! Kernel check of the frequency cells, part 1 of 8 (generated). -/

namespace LJ.Dual

set_option maxRecDepth 100000

theorem run0 : run D sA w6 shells 20 3 a0 b0 = true := by decide +kernel
theorem link1 : adv w6 shells 20 a0 b0 = (a1, b1) := by decide +kernel
theorem run1 : run D sA w6 shells 20 43 a1 b1 = true := by decide +kernel
theorem link2 : adv w6 shells 20 a1 b1 = (a2, b2) := by decide +kernel
theorem run2 : run D sA w6 shells 20 83 a2 b2 = true := by decide +kernel
theorem link3 : adv w6 shells 20 a2 b2 = (a3, b3) := by decide +kernel
theorem run3 : run D sA w6 shells 20 123 a3 b3 = true := by decide +kernel
theorem link4 : adv w6 shells 20 a3 b3 = (a4, b4) := by decide +kernel
theorem run4 : run D sA w6 shells 20 163 a4 b4 = true := by decide +kernel
theorem link5 : adv w6 shells 20 a4 b4 = (a5, b5) := by decide +kernel
theorem run5 : run D sA w6 shells 20 203 a5 b5 = true := by decide +kernel
theorem link6 : adv w6 shells 20 a5 b5 = (a6, b6) := by decide +kernel
theorem run6 : run D sA w6 shells 20 243 a6 b6 = true := by decide +kernel
theorem link7 : adv w6 shells 20 a6 b6 = (a7, b7) := by decide +kernel
theorem run7 : run D sA w6 shells 20 283 a7 b7 = true := by decide +kernel
theorem link8 : adv w6 shells 20 a7 b7 = (a8, b8) := by decide +kernel
theorem run8 : run D sA w6 shells 20 323 a8 b8 = true := by decide +kernel
theorem link9 : adv w6 shells 20 a8 b8 = (a9, b9) := by decide +kernel

end LJ.Dual
