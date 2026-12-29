import Std

/- Exact checks of the explicit stages and of the error estimators.
   These are local identities, with no floating-point error model. -/
namespace MathKit.Adaptive
open Lean.Grind
variable {K : Type} [Field K] [IsCharP K 0]

def euler (f : K → K → K) (t y h : K) := y + h * f t y

def twoStage (c b : K) (f : K → K → K) (t y h : K) :=
  let k₁ := f t y
  let k₂ := f (t+c*h) (y+c*h*k₁)
  y + h * ((1-b)*k₁ + b*k₂)

omit [IsCharP K 0] in
theorem euler_linear (a t y h : K) :
    euler (fun _ x => a*x) t y h = (1+h*a)*y := by unfold euler; grind

omit [IsCharP K 0] in
theorem two_stage_linear (a t y h b c : K) :
    twoStage c b (fun _ x => a*x) t y h = (1+h*a+b*c*(h*a)^2)*y := by
  unfold twoStage
  grind

theorem heun_ralston (a t y h : K) :
    let f := fun (_ : K) x => a*x
    let target := (1+h*a+(h*a)^2/2)*y
    twoStage 1 (1/2) f t y h = target ∧ twoStage (2/3) (3/4) f t y h = target := by
  dsimp only
  rw [two_stage_linear, two_stage_linear]
  grind

-- The methods have the same linear amplification, but only Ralston
-- integrates a general quadratic in time exactly.
theorem quadratic_forcing (t y h : K) :
    let f := fun (s _ : K) => s^2
    let target := y + ((t+h)^3-t^3)/3
    twoStage 1 (1/2) f t y h = target + h^3/6 ∧
    twoStage (2/3) (3/4) f t y h = target := by
  dsimp [twoStage]
  grind

-- Modified midpoint with n = 2,4,6. Extrapolate in 1/n².
def extrapolate (s₂ s₄ s₆ : K) :=
  let a := s₄ + (s₄-s₂)/3
  let b := s₆ + 4*(s₆-s₄)/5
  b + (b-a)/8

theorem extrapolation_cancels (limit a b c : K) :
    let sample := fun (x : K) => limit + a*x + b*x^2 + c*x^3
    extrapolate (sample (1/4)) (sample (1/16)) (sample (1/36)) =
      limit + c/2304 := by
  dsimp [extrapolate]
  grind

-- The normalised component test implies the requested absolute bound
-- on the estimated difference, independent of the integration method.
section Ordered
variable [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K] [OrderedRing K]

omit [IsCharP K 0] in
theorem accepted_component (diff scale : K) (pos : 0 < scale)
    (within : diff/scale ≤ 1) : diff ≤ scale := by
  have h := OrderedRing.mul_le_mul_of_nonneg_right within (show 0 ≤ scale by grind)
  have nz : scale ≠ 0 := by grind
  rw [Field.div_mul_cancel nz] at h
  grind

end Ordered
end MathKit.Adaptive

namespace MathKit.Adaptive.Tableau

-- Padded with implicit trailing zeros. Only earlier stages are used.
abbrev Column := List Rat
abbrev Rows := List Column
def mul (u v : Column) := List.zipWith (· * ·) u v
def dot (u v : Column) := (mul u v).sum
def applyRows (a : Rows) (v : Column) := a.map (dot · v)
def dp : Rows := [
  [], [1/5], [3/40,9/40], [44/45,-56/15,32/9],
  [19372/6561,-25360/2187,64448/6561,-212/729],
  [9017/3168,-355/33,46732/5247,49/176,-5103/18656],
  [35/384,0,500/1113,125/192,-2187/6784,11/84]]
def dp5 : Column := [35/384,0,500/1113,125/192,-2187/6784,11/84,0]
def dp4 : Column := [5179/57600,0,7571/16695,393/640,-92097/339200,187/2100,1/40]
def rkf : Rows := [
  [], [1/4], [3/32,9/32], [1932/2197,-7200/2197,7296/2197],
  [439/216,-8,3680/513,-845/4104],
  [-8/27,2,-3544/2565,1859/4104,-11/40]]
def rkf5 : Column := [16/135,0,6656/12825,28561/56430,-9/50,2/55]
def rkf4 : Column := [25/216,0,1408/2565,2197/4104,-1/5,0]

-- Group the rooted-tree order conditions by degree. With c = A·1
-- they include the quadrature conditions for time-dependent forcing.
def throughFour (a : Rows) (w : Column) : Column :=
  let c := a.map List.sum
  let c₂ := mul c c
  let ac := applyRows a c
  [w.sum, dot w c, dot w c₂, dot w ac, dot w (mul c c₂),
   dot w (mul c ac), dot w (applyRows a c₂), dot w (applyRows a ac)]

def fifth (a : Rows) (w : Column) : Column :=
  let c := a.map List.sum
  let c₂ := mul c c
  let ac := applyRows a c
  let ac₂ := applyRows a c₂
  let aac := applyRows a ac
  [dot w (mul c₂ c₂), dot w (mul c₂ ac), dot w (mul c ac₂),
   dot w (mul c aac), dot w (mul ac ac), dot w (applyRows a (mul c c₂)),
   dot w (applyRows a (mul c ac)), dot w (applyRows a ac₂), dot w (applyRows a aac)]

def lower : Column := [1,1/2,1/3,1/6,1/4,1/8,1/12,1/24]
def higher : Column := [1/5,1/10,1/15,1/30,1/20,1/20,1/40,1/60,1/120]

set_option maxHeartbeats 4000000
theorem dormand_prince_times :
    dp.map List.sum = [0,1/5,3/10,4/5,8/9,1,1] := by decide +kernel
theorem fehlberg_times :
    rkf.map List.sum = [0,1/4,3/8,12/13,1,1/2] := by decide +kernel
theorem dormand_prince_main :
    throughFour dp dp5 = lower ∧ fifth dp dp5 = higher := by decide +kernel
theorem dormand_prince_embedded :
    throughFour dp dp4 = lower ∧ fifth dp dp4 ≠ higher := by decide +kernel
theorem fehlberg_main :
    throughFour rkf rkf5 = lower ∧ fifth rkf rkf5 = higher := by decide +kernel
theorem fehlberg_embedded :
    throughFour rkf rkf4 = lower ∧ fifth rkf rkf4 ≠ higher := by decide +kernel

end MathKit.Adaptive.Tableau
