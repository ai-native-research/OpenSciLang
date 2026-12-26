import LJStability.Poly

/-! Integer programs for the frequency check of the two-point dual certificate. -/

namespace LJ.Dual

def U : ℤ := 2 ^ 80
def q : ℤ := 2 ^ 30
/-- Denominator of the angles `n / Q`. -/
def Q : ℤ := 8 * 2 ^ 30

/-- Fixed-point complex multiplication. -/
def cm (z w : ℤ × ℤ) : ℤ × ℤ :=
  ((z.1 * w.1 - z.2 * w.2) / U, (z.1 * w.2 + z.2 * w.1) / U)

/-- Taylor coefficients of `Im ((y + i x) e^{i n X})`, without the factorials. -/
def tl : ℕ → ℤ → ℤ → ℤ → List ℤ
  | 0, _, _, _ => []
  | m + 1, n, x, y => x :: tl m n (y * n) (-(x * n))

def g : ℕ → ℕ → ℤ
  | 0, _ => 1
  | m + 1, l => g m (l + 1) * (Q * (l + 1))

/-- Clear the factorials and the powers of `Q`. -/
def sw : List ℤ → ℕ → List ℤ
  | [], _ => []
  | a :: L, l => (a * g (L.length + 1) l) :: sw L (l + 1)

/-- One shell: weight `A / q`, radius `n / q`, rotation per cell `(wc, ws) / U`,
and the packed Taylor coefficients of `A cos` and `A sin`. -/
structure Shell where
  A : ℤ
  n : ℤ
  wc : ℤ
  ws : ℤ
  pc : ℤ
  ps : ℤ

def step : List Shell → List (ℤ × ℤ) → List (ℤ × ℤ)
  | s :: S, z :: Z => cm z (s.wc, s.ws) :: step S Z
  | _, _ => []

def sumS (N : ℕ) : List Shell → List (ℤ × ℤ) → List ℤ
  | s :: S, z :: Z => add (tl N s.n (s.A * z.2) (s.A * z.1)) (sumS N S Z)
  | _, _ => tl N 0 0 0

/-- Base for packing a list of coefficients into one integer. -/
def B : ℤ := 2 ^ 640

def pack : List ℤ → ℤ
  | [] => 0
  | a :: l => a + B * pack l

/-- Balanced digits in base `B`. -/
def unpack : ℕ → ℤ → List ℤ
  | 0, _ => []
  | m + 1, v => ((v + 2 ^ 639) % B - 2 ^ 639) :: unpack m ((v + 2 ^ 639) / B)

/-- `pack (sumS N S Z)`, computed with two products per shell. -/
def sumP : List Shell → List (ℤ × ℤ) → ℤ
  | s :: S, z :: Z => z.1 * s.pc + z.2 * s.ps + sumP S Z
  | _, _ => 0

/-- Halving substitution `x ↦ (x + s) / 2`. -/
def hs (s : ℤ) : List ℤ → List ℤ × ℤ
  | [] => ([], 1)
  | a :: l => let t := hs s l
    (add [2 * t.2 * a] (add (smul s t.1) (0 :: t.1)), 2 * t.2)

def absSum : List ℤ → ℤ
  | [] => 0
  | a :: l => (if 0 ≤ a then a else -a) + absSum l

def quick : List ℤ → Bool
  | [] => true
  | a :: l => decide (absSum l ≤ a)

/-- Sufficient test for `p ≥ 0` on `[-1, 1]`. -/
def pos : ℕ → List ℤ → Bool
  | 0, p => quick p
  | f + 1, p => quick p || (pos f (hs 1 p).1 && pos f (hs (-1) p).1)

def N : ℕ := 14

/-- `g N 0`, evaluated. -/
def gN : ℤ := 1038164917650701228196421286087119933977430430881599422566218244982632829113311277567278383201623211481603217860810581681777766335371063023301872844800

/-- The multipliers of `sw` for lists of length `N`, evaluated. -/
def gs : List ℤ :=
  [1038164917650701228196421286087119933977430430881599422566218244982632829113311277567278383201623211481603217860810581681777766335371063023301872844800,
   120858302997739662904807050489718086782078076023794643413999379261237665674801831781780159007946868832409756474756936272813212864027715174400,
   7034879119469531748025157168141920514292903013049778727232442427265787594649116030299346836280710345157990026913870607550093721600,
   272989238902209782508246801178200811236666166729983669055022083039154438094279264344342783880447594183419133649590681600,
   7945032525522686264834099017846188835004174812056114578591138212916977880938190045543678101398038974247731200,
   184984703676837642324019666245351285557359801886047110394368372226994900986044435890942767760670720,
   3589175635266537667950996862207370297155960033920265858262784550645444949352423735951360,
   59690719524706741594559726940723573409086759101071691976440813502919543357440,
   868614290443754603541452189394092033167351606259350839193805783040,
   11235556907276035746216103814776314644548519491985735680,
   130799097326538010339905785103052792192303104,
   1384274455449226506434399900270592,
   13429229685660553576448,
   120259084288]

def zw : List ℤ → List ℤ → List ℤ
  | a :: L, b :: L' => (a * b) :: zw L L'
  | _, _ => []

def cellPoly (D sA : ℤ) (L : List ℤ) (M : ℤ) (z6 : ℤ × ℤ) : List ℤ :=
  let G := gN
  let B := G * (U * q)
  let err := (8 * (M + 1) ^ 2 * sA + (512 + 384 * (M + 1)) * D) * G * (2 ^ 39 + 30 * (M + 1))
  add [M ^ 3 * B - err, 3 * M ^ 2 * B, 3 * M * B, B]
    (add (mul [8 * M ^ 2, 16 * M, 8] (zw L gs))
      (add (zw (tl N (6 * q) (-512 * D * z6.2) (-512 * D * z6.1)) gs)
        (mul [M, 1] (zw (tl N (6 * q) (384 * D * z6.1) (-(384 * D * z6.2))) gs))))

/-- Check `m` consecutive cells and return the final state. -/
def run (D sA : ℤ) (w6 : ℤ × ℤ) (S : List Shell) :
    ℕ → ℤ → ℤ × ℤ → List (ℤ × ℤ) → Bool
  | 0, _, _, _ => true
  | m + 1, M, z6, Z => pos 14 (cellPoly D sA (unpack N (sumP S Z)) M z6) &&
      run D sA w6 S m (M + 2) (cm z6 w6) (step S Z)

/-- The state after `m` rotations. -/
def adv (w6 : ℤ × ℤ) (S : List Shell) : ℕ → ℤ × ℤ → List (ℤ × ℤ) → (ℤ × ℤ) × List (ℤ × ℤ)
  | 0, z6, Z => (z6, Z)
  | m + 1, z6, Z => adv w6 S m (cm z6 w6) (step S Z)

end LJ.Dual
