import Std

/- Exact scalar specialisations of the two vector methods. The stability polynomials
   concern y' = λy. Quadrature tests probe the stage times independently. -/
namespace MathKit.Ode
open Lean.Grind
variable {K : Type} [Field K] [IsCharP K 0]

def midpoint (f : K → K → K) (t y h : K) : K :=
  y + h * f (t + h/2) (y + h/2 * f t y)

def rk4 (f : K → K → K) (t y h : K) : K :=
  let k₁ := f t y
  let k₂ := f (t + h/2) (y + h/2 * k₁)
  let k₃ := f (t + h/2) (y + h/2 * k₂)
  let k₄ := f (t + h) (y + h * k₃)
  y + h/6 * (k₁ + 2*k₂ + 2*k₃ + k₄)

def R₂ (z : K) := 1 + z + z^2/2
def R₄ (z : K) := 1 + z + z^2/2 + z^3/6 + z^4/24

omit [IsCharP K 0] in
theorem midpoint_linear (a t y h : K) :
    midpoint (fun _ x => a*x) t y h = R₂ (h*a) * y := by
  unfold midpoint R₂
  grind

theorem rk4_linear (a t y h : K) :
    rk4 (fun _ x => a*x) t y h = R₄ (h*a) * y := by
  unfold rk4 R₄
  grind

-- Multiplying forward and backward amplification factors quantifies loss of reversibility.
theorem midpoint_product (z : K) :
    R₂ z * R₂ (-z) = 1 + z^4/4 := by
  unfold R₂
  grind

theorem rk4_product (z : K) :
    R₄ z * R₄ (-z) = 1 + z^6 * (8 + z^2) / 576 := by
  unfold R₄
  grind

theorem midpoint_affine (a b t y h : K) :
    midpoint (fun s _ => a*s+b) t y h =
      y + a*((t+h)^2-t^2)/2 + b*h := by
  unfold midpoint
  grind

theorem rk4_cubic (a b c d t y h : K) :
    rk4 (fun s _ => a*s^3 + b*s^2 + c*s + d) t y h =
      y + a*((t+h)^4-t^4)/4 + b*((t+h)^3-t^3)/3 + c*((t+h)^2-t^2)/2 + d*h := by
  unfold rk4
  grind

end MathKit.Ode

namespace MathKit.Ode.Tableau

/- Exact rooted-tree order conditions for the coefficients. Pad the
   two-stage method with unused zero rows and zero weights. A maps a
   column of stage values to the increments before multiplication by h. -/
abbrev Column := Rat × Rat × Rat × Rat

def ones : Column := (1, 1, 1, 1)
def product (x y : Column) : Column :=
  (x.1*y.1, x.2.1*y.2.1, x.2.2.1*y.2.2.1, x.2.2.2*y.2.2.2)

def midA (x : Column) : Column := (0, x.1/2, 0, 0)
def midB (x : Column) : Rat := x.2.1

def rkA (x : Column) : Column := (0, x.1/2, x.2.1/2, x.2.2.1)
def rkB (x : Column) : Rat := (x.1 + 2*x.2.1 + 2*x.2.2.1 + x.2.2.2)/6

theorem midpoint_conditions :
    let c := midA ones
    midB ones = 1 ∧ midB c = 1/2 ∧ midB (product c c) ≠ 1/3 := by
  decide +kernel

theorem rk4_conditions :
    let c := rkA ones
    let c₂ := product c c
    rkB ones = 1 ∧ rkB c = 1/2 ∧
    rkB c₂ = 1/3 ∧ rkB (rkA c) = 1/6 ∧
    rkB (product c₂ c) = 1/4 ∧ rkB (product c (rkA c)) = 1/8 ∧
    rkB (rkA c₂) = 1/12 ∧ rkB (rkA (rkA c)) = 1/24 := by
  decide +kernel

end MathKit.Ode.Tableau
