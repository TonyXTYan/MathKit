import Std

/- Exact algebra of the arithmetic–geometric mean and the second-kind correction.
   We supply the geometric mean by its defining square, independently of a root algorithm. -/
namespace MathKit.Elliptic
open Lean.Grind
variable {K : Type} [Field K] [IsCharP K 0]

def mean (a b : K) := (a + b)/2

omit [IsCharP K 0] in
theorem complement (k : K) : (1 - k)*(1 + k) = 1 - k^2 := by grind

theorem gap (a b g : K) (hg : g^2 = a*b) :
    (mean a b - g) * (mean a b + g) = ((a - b)/2)^2 := by
  unfold mean
  grind

-- Write a = x², b = y² and g = xy with x ≥ y ≥ 0.
theorem contraction [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]
    (x y : K) (hx : y ≤ x) (hy : 0 ≤ y) :
    0 ≤ mean (x^2) (y^2) - x*y ∧
    mean (x^2) (y^2) - x*y ≤ (x^2 - y^2)/2 := by
  have hs := OrderedRing.mul_nonneg (show 0 ≤ x-y by grind) (show 0 ≤ x-y by grind)
  have hp := OrderedRing.mul_nonneg hy (show 0 ≤ x-y by grind)
  unfold mean
  grind

-- The code subtracts weighted squared half-gaps. Sum the equivalent differences
-- of squares of the *next* iterates to check the weights and the indexing.
def corrections (a b : Nat → K) : Nat → K
  | 0 => 0
  | n+1 => corrections a b n + 2^n * (a (n+1)^2 - b (n+1)^2)

theorem ratio_invariant (a b r : Nat → K)
    (ha : ∀ n, a (n+1) = mean (a n) (b n))
    (hb : ∀ n, b (n+1)^2 = a n * b n)
    (init : r 0 = (1 + b 0 ^ 2)/2)
    (update : ∀ n, r (n+1) = r n - 2^n * ((a n - b n)/2)^2)
    (n : Nat) : r n + corrections a b n = (1 + b 0 ^ 2)/2 := by
  induction n with
  | zero => rw [corrections, init]; grind
  | succ n ih =>
    rw [update, corrections, ha, hb]
    unfold mean
    grind

end MathKit.Elliptic
