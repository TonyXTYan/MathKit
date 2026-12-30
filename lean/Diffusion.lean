import Std

/- The integer folding used by the numerical backends and the scalar Euler
   update. The real spectrum and sharp modal bound are in the companion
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

end MathKit.Diffusion
