import Std

/- Finite-data statements, independent of asymptotic or ergodic assumptions. -/
namespace MathKit.Diagnostics
open Lean.Grind
variable {K : Type} [Field K]

-- A direction may have any finite set of coordinates. The recorded scales
-- are the lengths before normalisation, for the tangent maps along an orbit.
abbrev Direction (K : Type) := Nat → K
def scale (a : K) (u : Direction K) := fun i => a * u i
structure Stage (K : Type) [Field K] where
  tangent : Direction K → Direction K
  length : K
  nonzero : length ≠ 0
  homogeneous : ∀ a x, tangent (scale a x) = scale a (tangent x)

def propagate (stages : List (Stage K)) (u : Direction K) :=
  stages.foldl (fun x s => s.tangent x) u

def normalised (stages : List (Stage K)) (u : Direction K) :=
  stages.foldl (fun x s => scale s.length⁻¹ (s.tangent x)) u

def stretch (stages : List (Stage K)) := (stages.map Stage.length).prod

-- The full unnormalised tangent is the final direction times the product
-- of discarded lengths. The runtime sums logs to avoid forming this product.
theorem tangent_product (stages : List (Stage K)) (u : Direction K) (a : K) :
    propagate stages (scale a u) = scale (a * stretch stages) (normalised stages u) := by
  induction stages generalizing u a with
  | nil =>
    funext i
    simp only [stretch, List.map_nil, List.prod_nil, propagate, normalised, List.foldl_nil, scale]
    grind
  | cons s tail ih =>
    have undo : s.tangent (scale a u) =
        scale (a*s.length) (scale s.length⁻¹ (s.tangent u)) := by
      rw [s.homogeneous]
      have := s.nonzero
      funext i
      simp only [scale]
      grind
    change propagate tail (s.tangent (scale a u)) =
      scale (a * stretch (s :: tail)) (normalised tail (scale s.length⁻¹ (s.tangent u)))
    rw [undo, ih]
    simp only [stretch, List.map_cons, List.prod_cons, Semiring.mul_assoc]

theorem crossing (x y level : K) (different : y-x ≠ 0) :
    let s := (level-x)/(y-x)
    (1-s)*x+s*y = level := by
  have := Field.div_mul_cancel (x := level-x) different
  dsimp
  grind

-- For an exactly periodic sequence the two adjacent blocks compared
-- against the preceding block have zero differences sample by sample.
omit [Field K] in
theorem repeated_blocks (x : Nat → K) (p : Nat) (periodic : ∀ i, x (i+p) = x i)
    (start i : Nat) : x (start+i+p) = x (start+i) ∧ x (start+i+p+p) = x (start+i+p) :=
  ⟨periodic _, periodic _⟩

-- After omitting skip temporal neighbours in each row, the remaining
-- counts are a triangle with n−skip−1 entries in the first row.
def triangle : Nat → Nat
  | 0 => 0
  | n+1 => n+1 + triangle n

theorem pair_count (n : Nat) : 2 * triangle n = n*(n+1) := by
  induction n with
  | zero => rfl
  | succ n ih => rw [triangle]; grind

theorem correlation_ratio (small large pairs : K) (positive : pairs ≠ 0) (found : small ≠ 0) :
    (large/pairs)/(small/pairs) = large/small := by grind

end MathKit.Diagnostics
