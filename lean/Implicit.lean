import Std

/- Exact algebra behind the dense solve, finite differences, Newton corrections
   and implicit time integrators. Statements on converged stages assume the
   residual equations hold exactly. No tolerance or rounding error is implicit. -/
namespace MathKit.Implicit
open Lean.Grind
variable {K : Type} [Field K]

-- A row residual is a·x − b. These operations preserve its zero set.
theorem row_scale (r scale : K) (nz : scale ≠ 0) : r/scale = 0 ↔ r = 0 := by grind

theorem row_elimination (r pivot factor : K) :
    (pivot = 0 ∧ r - factor*pivot = 0) ↔ (pivot = 0 ∧ r = 0) := by grind

theorem eliminate_column (a pivot : K) (nz : pivot ≠ 0) :
    a - (a/pivot)*pivot = 0 := by rw [Field.div_mul_cancel nz]; grind

theorem back_substitution (pivot rhs tail : K) (nz : pivot ≠ 0) :
    pivot*((rhs-tail)/pivot) + tail = rhs := by grind

-- An undamped Newton correction solves any affine residual in one step.
theorem affine_newton (r J : K → K) (x d : K) (affine : ∀ z, r (x+z) = r x + J z)
    (correction : J d = -r x) : r (x+d) = 0 := by rw [affine, correction]; grind

section CharZero
variable [IsCharP K 0]

theorem central_first (x h a b c d : K) (nz : h ≠ 0) :
    let f := fun s => a*s^3 + b*s^2 + c*s + d
    (f (x+h) - f (x-h))/(2*h) = 3*a*x^2+2*b*x+c + a*h^2 := by
  dsimp
  grind

theorem central_second (x h a b c : K) (nz : h ≠ 0) :
    let f := fun s => a*s^2 + b*s + c
    (f (x+h)-2*f x+f (x-h))/h^2 = 2*a := by
  dsimp
  grind

theorem central_mixed (x y h k a b c d e : K) (hx : h ≠ 0) (hy : k ≠ 0) :
    let f := fun s t => a*s^2+b*s*t+c*t^2+d*s+e*t
    (f (x+h) (y+k) - f (x+h) (y-k) - f (x-h) (y+k) + f (x-h) (y-k))/(4*h*k) = b := by
  dsimp
  grind

-- On y′ = λy take z = hλ. Avoid dividing at poles of stability functions.
theorem backward_euler (z y next : K) (stage : next = y + z*next) :
    (1-z)*next = y := by grind

theorem midpoint_trapezoid (z y next : K) (stage : next = y + z*(y+next)/2) :
    (2-z)*next = (2+z)*y := by grind

theorem gauss_legendre (z y r a b next : K) (root : 12*r^2 = 1)
    (first : a = y + z*(a/4 + (1/4-r)*b))
    (second : b = y + z*((1/4+r)*a + b/4))
    (step : next = y + z*(a+b)/2) :
    (12-6*z+z^2)*next = (12+6*z+z^2)*y := by
  have diff : b-a = z*r*(a+b) := by grind
  have add : a+b = 2*y + z*((a+b)/2 - r*(b-a)) := by grind
  rw [diff] at add
  grind

theorem radau (z y a b : K)
    (first : a = y + z*(5*a/12 - b/12))
    (second : b = y + z*(3*a/4 + b/4)) :
    (6-4*z+z^2)*b = (6+2*z)*y := by grind

-- Constant step BDF2 differentiates a quadratic exactly.
omit [IsCharP K 0] in
theorem bdf2_quadratic (t h a b c : K) :
    let f := fun x => a*x^2+b*x+c
    3*f (t+h) - 4*f t + f (t-h) = 2*h*(2*a*(t+h)+b) := by
  dsimp
  grind

theorem bdf2_zero_rhs (past y next : K) (step : 3*next-4*y+past = 0) :
    next-y = (y-past)/3 := by grind

end CharZero
end MathKit.Implicit
