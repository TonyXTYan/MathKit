import Std

/- Algebra of separable drift and kick steps. Exact scalars, one canonical
   pair. Derivatives of a scalar drift and kick are arbitrary shear factors. -/
namespace MathKit.Symplectic
open Lean.Grind
variable {F : Type} [Field F]

abbrev Phase (F : Type) := F × F
abbrev Step (F : Type) := F → Phase F → Phase F

def drift (d : F → F) : Step F := fun h x => (x.1 + h*d x.2, x.2)
def kick (k : F → F) : Step F := fun h x => (x.1, x.2 + h*k x.1)

def area (x y : Phase F) := x.1*y.2 - x.2*y.1
def Preserves (f : Phase F → Phase F) :=
  ∀ x y, area (f x) (f y) = area x y

-- For two tangent vectors the area is the canonical symplectic form.
theorem drift_shear (a : F) : Preserves (drift id a) := by
  intro x y
  simp only [area, drift, id]
  grind

theorem kick_shear (a : F) : Preserves (kick id a) := by
  intro x y
  simp only [area, kick, id]
  grind

theorem compose {f g : Phase F → Phase F} (hf : Preserves f) (hg : Preserves g) :
    Preserves (fun x => g (f x)) := by
  intro x y
  rw [hg, hf]

-- Each Jacobian in the product may have a different coefficient.
def tangent : List (Bool × F) → Phase F → Phase F
  | [] => id
  | (isKick, a) :: rest =>
    fun x => tangent rest (if isKick then kick id a x else drift id a x)

theorem composition_symplectic (stages : List (Bool × F)) : Preserves (tangent stages) := by
  induction stages with
  | nil => exact fun _ _ => rfl
  | cons stage rest ih =>
    rcases stage with ⟨b, a⟩
    cases b
    · exact compose (f := drift id a) (g := tangent rest) (drift_shear a) ih
    · exact compose (f := kick id a) (g := tangent rest) (kick_shear a) ih

def Reversible (f : Step F) := ∀ h x, f (-h) (f h x) = x

theorem drift_inverse (d : F → F) : Reversible (drift d) := by
  intro h x
  apply Prod.ext <;> simp only [drift] <;> grind

theorem kick_inverse (k : F → F) : Reversible (kick k) := by
  intro h x
  apply Prod.ext <;> simp only [kick] <;> grind

-- Kick-first Euler is undone by drift-first Euler with negative step.
theorem euler_adjoint (d k : F → F) (h : F) (x : Phase F) :
    kick k (-h) (drift d (-h) (drift d h (kick k h x))) = x := by
  rw [drift_inverse d, kick_inverse k]

-- Combining adjacent kicks is exact when the position has not changed.
theorem fuse (k : F → F) (a b : F) (x : Phase F) :
    kick k b (kick k a x) = kick k (a+b) x := by
  apply Prod.ext <;> simp only [kick] <;> grind

def scale (f : Step F) (a : F) : Step F := fun h x => f (a*h) x
def symmetric (f g : Step F) : Step F := fun h x => f h (g h (f h x))

theorem scaled {f : Step F} (hf : Reversible f) (a : F) : Reversible (scale f a) := by
  intro h x
  unfold scale
  rw [show a * -h = -(a*h) by grind, hf]

theorem palindrome {f g : Step F} (hf : Reversible f) (hg : Reversible g) :
    Reversible (symmetric f g) := by
  intro h x
  unfold symmetric
  rw [hf, hg, hf]

theorem velocity_verlet (d k : F → F) :
    Reversible (symmetric (scale (kick k) (1/2)) (drift d)) :=
  palindrome (scaled (kick_inverse k) _) (drift_inverse d)

theorem position_verlet (d k : F → F) :
    Reversible (symmetric (scale (drift d) (1/2)) (kick k)) :=
  palindrome (scaled (drift_inverse d) _) (kick_inverse k)

def triple (f : Step F) (a : F) := symmetric (scale f a) (scale f (1-2*a))

theorem yoshida {f : Step F} (hf : Reversible f) (a : F) :
    Reversible (triple f a) :=
  palindrome (scaled hf _) (scaled hf _)

theorem yoshida_six (d k : F → F) (a b : F) :
    Reversible (triple (triple (symmetric (scale (kick k) (1/2)) (drift d)) a) b) :=
  yoshida (yoshida (velocity_verlet d k) a) b

-- Consistency and cancellation of the leading odd error coefficient
-- for Yoshida's two triple compositions.
theorem triple_weights (r : F) (n : Nat) (odd : n % 2 = 1)
    (root : r^n = 2) (denom : 2-r ≠ 0) :
    let a := 1 / (2-r)
    let b := 1 - 2*a
    a+b+a = 1 ∧ 2*a^n + b^n = 0 := by
  intro a b
  have hb : b = (-1)*r*a := by unfold b a; grind
  have hn : ((-1 : F))^n = -1 := by
    have even (m : Nat) : (-1 : F)^(2*m) = 1 := by
      induction m with
      | zero => rw [Nat.mul_zero, Semiring.pow_zero]
      | succ m ih =>
        rw [show 2*(m+1) = 2*m+1+1 by omega, Semiring.pow_succ, Semiring.pow_succ, ih]
        grind
    have split : n = 2*(n/2)+1 := by omega
    conv => lhs; rhs; rw [split]
    rw [Semiring.pow_succ, even]
    grind
  constructor
  · unfold b; grind
  · rw [hb, CommSemiring.mul_pow, CommSemiring.mul_pow, root, hn]; grind

-- Ruth's weights, ordered K D K D K D. The two second moments and one
-- mixed moment are the nontrivial splitting conditions through order three.
theorem ruth_weights :
    let k₁ : Rat := 7/24
    let k₂ : Rat := 3/4
    let k₃ : Rat := -1/24
    let d₁ : Rat := 2/3
    let d₂ : Rat := -2/3
    let d₃ : Rat := 1
    k₁+k₂+k₃ = 1 ∧ d₁+d₂+d₃ = 1 ∧
    d₁*k₁ + d₂*(k₁+k₂) + d₃ = 1/2 ∧
    d₁*k₁^2 + d₂*(k₁+k₂)^2 + d₃ = 1/3 ∧
    k₂*d₁^2 + k₃*(d₁+d₂)^2 = 1/3 := by
  decide +kernel

end MathKit.Symplectic
