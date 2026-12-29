import Std

/- Exact identities for error ratios, stability probes and symplectic
   defect. A finite experiment alone cannot establish a global order. -/
namespace MathKit.Benchmark
open Lean.Grind
variable {K : Type} [Field K]

theorem refinement (c h r : K) (p : Nat) (nonzero : c*h^p ≠ 0) :
    c*(r*h)^p/(c*h^p) = r^p := by
  have product : (r*h)^p = r^p*h^p := by
    induction p with
    | zero => simp only [Semiring.pow_zero]; grind
    | succ k ih =>
      have nz : c*h^k ≠ 0 := by rw [Semiring.pow_succ] at nonzero; grind
      rw [Semiring.pow_succ, Semiring.pow_succ, Semiring.pow_succ, ih nz]
      grind
  rw [product]
  grind

-- The two real coordinates used to probe complex amplification preserve
-- the usual complex modulus under multiplication.
theorem complex_gain (a b x y : K) :
    (a*x-b*y)^2+(b*x+a*y)^2 = (a^2+b^2)*(x^2+y^2) := by grind

theorem imaginary_midpoint (x y u v omega : K)
    (q : 2*(u-x) = -omega*(v+y)) (p : 2*(v-y) = omega*(u+x))
    (nz : (2:K) ≠ 0) : u^2+v^2 = x^2+y^2 := by
  have h := congrArg (· * (u+x)) q
  have k := congrArg (· * (v+y)) p
  grind

-- For one canonical pair the two off-diagonal residuals are opposites.
theorem defect_squared (a b c d : K) :
    (a*d-c*b-1)^2 + (b*c-d*a+1)^2 = 2*(a*d-b*c-1)^2 := by grind

-- One summand of MᵀJM, for arbitrary indices i and j.
theorem skew_entry (qi pi qj pj : K) :
    qi*pj-pi*qj = -(qj*pi-pj*qi) := by grind

-- Forward Euler on a unit oscillator. Reversing the sign of the step
-- amplifies both components by the same factor as the energy drift.
theorem euler_round_trip (q p h : K) :
    let x := q+h*p
    let y := p-h*q
    x-h*y = (1+h^2)*q ∧ y+h*x = (1+h^2)*p ∧
    x^2+y^2 = (1+h^2)*(q^2+p^2) := by
  dsimp
  grind

end MathKit.Benchmark
