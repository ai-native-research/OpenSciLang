import LJLean.Tensor

/-! # The three-point polynomials attached to one triangle -/

namespace LJ.Dirs

def roleA (A00 A01 A10 A11 B00 B01 B10 B11 : ℤ) : P3 :=
  ⟨⟨⟨(-B00), (A00), (2 * B00), 0⟩,
    ⟨(-B01), (A01), (2 * B01), 0⟩,
    ⟨(B00), 0, 0, 0⟩,
    ⟨(B01), 0, 0, 0⟩⟩,
   ⟨⟨(-B10), (A10), (2 * B10), 0⟩,
    ⟨(-A00) + (-B11), (A11) + (-4 * B00), (2 * B11), 0⟩,
    ⟨(-A01) + (B10), (-4 * B01), 0, 0⟩,
    ⟨(B11), 0, 0, 0⟩⟩,
   ⟨⟨(B00), 0, 0, 0⟩,
    ⟨(-A10) + (B01), (-4 * B10), 0, 0⟩,
    ⟨(-A11) + (B00), (-4 * B11), 0, 0⟩,
    ⟨(B01), 0, 0, 0⟩⟩,
   ⟨⟨(B10), 0, 0, 0⟩,
    ⟨(B11), 0, 0, 0⟩,
    ⟨(B10), 0, 0, 0⟩,
    ⟨(B11), 0, 0, 0⟩⟩⟩

def roleB (A00 A01 A10 A11 B00 B01 B10 B11 : ℤ) : P3 :=
  ⟨⟨⟨(-B00), (-B01), (B00), (B01)⟩,
    ⟨(A00), (A01), 0, 0⟩,
    ⟨(2 * B00), (2 * B01), 0, 0⟩,
    ⟨0, 0, 0, 0⟩⟩,
   ⟨⟨(-B10), (-A00) + (-B11), (-A01) + (B10), (B11)⟩,
    ⟨(A10), (A11) + (-4 * B00), (-4 * B01), 0⟩,
    ⟨(2 * B10), (2 * B11), 0, 0⟩,
    ⟨0, 0, 0, 0⟩⟩,
   ⟨⟨(B00), (-A10) + (B01), (-A11) + (B00), (B01)⟩,
    ⟨0, (-4 * B10), (-4 * B11), 0⟩,
    ⟨0, 0, 0, 0⟩,
    ⟨0, 0, 0, 0⟩⟩,
   ⟨⟨(B10), (B11), (B10), (B11)⟩,
    ⟨0, 0, 0, 0⟩,
    ⟨0, 0, 0, 0⟩,
    ⟨0, 0, 0, 0⟩⟩⟩

def roleC (A00 A01 A10 A11 B00 B01 B10 B11 : ℤ) : P3 :=
  ⟨⟨⟨(-B00), (-B01), (B00), (B01)⟩,
    ⟨(-B10), (-A00) + (-B11), (-A01) + (B10), (B11)⟩,
    ⟨(B00), (-A10) + (B01), (-A11) + (B00), (B01)⟩,
    ⟨(B10), (B11), (B10), (B11)⟩⟩,
   ⟨⟨(A00), (A01), 0, 0⟩,
    ⟨(A10), (A11) + (-4 * B00), (-4 * B01), 0⟩,
    ⟨0, (-4 * B10), (-4 * B11), 0⟩,
    ⟨0, 0, 0, 0⟩⟩,
   ⟨⟨(2 * B00), (2 * B01), 0, 0⟩,
    ⟨(2 * B10), (2 * B11), 0, 0⟩,
    ⟨0, 0, 0, 0⟩,
    ⟨0, 0, 0, 0⟩⟩,
   ⟨⟨0, 0, 0, 0⟩,
    ⟨0, 0, 0, 0⟩,
    ⟨0, 0, 0, 0⟩,
    ⟨0, 0, 0, 0⟩⟩⟩

/-- Contribution of one pivot, as a function of the three inner products. -/
def form (A00 A01 A10 A11 B00 B01 B10 B11 : ℤ) (u v w : ℝ) : ℝ :=
  (A00 + A10 * u + A01 * v + A11 * u * v) * (w - u * v)
      + (B00 + B10 * u + B01 * v + B11 * u * v) * (2 * (w - u * v) ^ 2 - (1 - u ^ 2) * (1 - v ^ 2))

lemma roleA_eq (A00 A01 A10 A11 B00 B01 B10 B11 : ℤ) (x y z : ℝ) :
    m3 x y z (roleA A00 A01 A10 A11 B00 B01 B10 B11)
      = form A00 A01 A10 A11 B00 B01 B10 B11 x y z := by
  simp only [m3, m2, m1, mo, roleA, form]; push_cast; ring

lemma roleB_eq (A00 A01 A10 A11 B00 B01 B10 B11 : ℤ) (x y z : ℝ) :
    m3 x y z (roleB A00 A01 A10 A11 B00 B01 B10 B11)
      = form A00 A01 A10 A11 B00 B01 B10 B11 x z y := by
  simp only [m3, m2, m1, mo, roleB, form]; push_cast; ring

lemma roleC_eq (A00 A01 A10 A11 B00 B01 B10 B11 : ℤ) (x y z : ℝ) :
    m3 x y z (roleC A00 A01 A10 A11 B00 B01 B10 B11)
      = form A00 A01 A10 A11 B00 B01 B10 B11 y z x := by
  simp only [m3, m2, m1, mo, roleC, form]; push_cast; ring

end LJ.Dirs
