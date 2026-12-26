import LJLean.DualLinks

/-! The value of the dual certificate, in rational arithmetic. -/

namespace LJ.Dual

/-- Scale factor of the distances. -/
def c : ℚ := 1000469 / 1000000

def term (s : Shell) : ℚ :=
  (s.A * s.n / q ^ 2) * ((c ^ 12)⁻¹ / (s.n / q) ^ 12 - 2 * (c ^ 6)⁻¹ / (s.n / q) ^ 6)

def value : ℚ :=
  (shells.map term).sum + (D / q) * ((c ^ 12)⁻¹ / (9 * 6 ^ 9) - 2 * (c ^ 6)⁻¹ / (3 * 6 ^ 3))

set_option maxRecDepth 100000 in
theorem value_le : value ≤ -(2 * 8941643 / 1000000) := by decide +kernel

set_option maxRecDepth 100000 in
/-- Control: the certificate does not give a value below `-8.941644`. -/
theorem value_control : ¬ value ≤ -(2 * 8941644 / 1000000) := by decide +kernel

theorem n_pos : ∀ s ∈ shells, 0 < s.n := by decide +kernel

end LJ.Dual
