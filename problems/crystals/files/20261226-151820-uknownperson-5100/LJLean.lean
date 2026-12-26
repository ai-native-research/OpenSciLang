import LJLean.Control
import LJLean.DualMain
import LJLean.Directions
import LJLean.ShellMain

/-!
# Two bounds for the Lennard-Jones energy in dimension three

`V r = r⁻¹² - 2 r⁻⁶`; every pair of particles is counted once.

* `LJ.two_point_method_limit`: no lower bound obtained from a continuous positive definite function
  below the potential exceeds `-8.941643` per particle.
* `LJ.energy_ge`: the energy of `N` distinct points is at least `-9.115582910 N`.
* `LJ.Dirs.ten_directions`: the geometric statement used in the second bound.
-/

namespace LJ

/-- The energy of `N` distinct points of `ℝ³` is at least `-9.115582910 N`. -/
theorem energy_ge {N : ℕ} (x : Fin N → EuclideanSpace ℝ (Fin 3)) (hx : Function.Injective x) :
    -(9.115582910 : ℝ) * N ≤
      ∑ i, ∑ j ∈ Finset.Ioi i, (1 / dist (x i) (x j) ^ 12 - 2 / dist (x i) (x j) ^ 6) :=
  Lower.energy_of_directions Dirs.ten_directions x hx

end LJ

#print axioms LJ.two_point_method_limit
#print axioms LJ.Dirs.ten_directions
#print axioms LJ.energy_ge
