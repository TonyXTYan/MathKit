import Std

/- The integer folding used by the numerical backends and the scalar Euler
   update, plus the nested Heun and RK4 polynomials. The sharp bounds are in the companion
   mathematical physics library. Neither proof models floating-point error. -/
namespace MathKit.Diffusion

def foldMode (n k : Nat) := min k (n-k)

theorem fold_range (n k : Nat) (hk : k < n) :
    foldMode n k ≤ n / 2 ∧ (foldMode n k = 0 ↔ k = 0) := by
  unfold foldMode
  omega

theorem fold_mirror (n k : Nat) (hk : k < n) :
    foldMode n (n-k) = foldMode n k := by
  unfold foldMode
  omega

theorem half_fixed (n : Nat) : foldMode n (n/2) = n/2 := by
  unfold foldMode
  omega

open Lean.Grind

theorem euler_step {K : Type} [Field K] (a dt r : K) :
    a + dt * (-r*a) = (1 - dt*r) * a := by grind

/-- In two cells the two neighbours coincide. At the sharp limit the
    stencil exchanges their values, even for unequal starting values. -/
theorem two_cell_exchange {K : Type} [Field K] (x y share : K)
    (atLimit : 2 * share = 1) :
    x + share * ((y - x) + (y - x)) = y := by
  calc
    _ = x + (2 * share) * (y - x) := by grind
    _ = y := by rw [atLimit]; grind

/-- The quarter-sized stencil used for large values has the same update. -/
theorem scaled_stencil {K : Type} [Field K] (l x r acc share q : K)
    (quarter : 4 * q = 1) :
    4 * (acc * q + share * (l * q - x * (2 * q) + r * q)) =
      acc + share * ((l - x) + (r - x)) := by
  calc
    _ = (4 * q) * (acc + share * ((l - x) + (r - x))) := by grind
    _ = _ := by rw [quarter]; grind

/-- Heun gain as evaluated in the numerical backends. -/
theorem heun_nested {K : Type} [Field K] [IsCharP K 0] (x : K) :
    1 + x * (x / 2 - 1) = 1 - x + x^2 / 2 := by grind

/-- The factor 1/24 enters before the highest powers of x are formed. -/
theorem rk4_nested {K : Type} [Field K] [IsCharP K 0] (x : K) :
    1 + x * (x * (1/2 + x * ((x - 4) / 24)) - 1) =
      1 - x + x^2/2 - x^3/6 + x^4/24 := by grind

end MathKit.Diffusion
