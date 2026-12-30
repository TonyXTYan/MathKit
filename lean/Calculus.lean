import Std

/- Exact algorithm models for ascending polynomial coefficients, Horner
   derivatives and divided differences. No floating-point error bound is
   implied. The structural recursion terminates on every finite list. -/
namespace MathKit.Calculus
open Lean.Grind
variable {K : Type} [Field K]
attribute [local instance] Semiring.natCast

def evalPoly (x : K) : List K → K
  | [] => 0
  | c :: cs => c + x * evalPoly x cs

def weighted (n : Nat) (x : K) : List K → K
  | [] => 0
  | c :: cs => (n : K)*c + x*weighted (n+1) x cs

def weighted2 (n : Nat) (x : K) : List K → K
  | [] => 0
  | c :: cs => (n : K)*((n+1 : Nat) : K)*c + x*weighted2 (n+1) x cs

def derivative (x : K) : List K → K
  | [] => 0
  | _ :: cs => weighted 1 x cs

def secondDerivative (x : K) : List K → K
  | [] => 0
  | [_] => 0
  | _ :: _ :: cs => weighted2 1 x cs

-- Exactly the three descending Horner updates of the numerical backends.
def jet (x : K) : List K → K × K × K
  | [] => (0,0,0)
  | c :: cs =>
    let (v,d,e) := jet x cs
    (x*v+c, x*d+v, x*e+2*d)

theorem weighted_step (x : K) (cs : List K) (n : Nat) :
    weighted (n+1) x cs = weighted n x cs + evalPoly x cs := by
  induction cs generalizing n with
  | nil => simp [weighted, evalPoly]; grind
  | cons c cs ih =>
    simp only [weighted, evalPoly, ih (n+1), Semiring.natCast_succ]
    grind

theorem weighted2_step (x : K) (cs : List K) (n : Nat) :
    weighted2 (n+1) x cs = weighted2 n x cs + 2*weighted (n+1) x cs := by
  induction cs generalizing n with
  | nil => simp [weighted2, weighted]; grind
  | cons c cs ih =>
    simp only [weighted2, weighted, ih (n+1), Semiring.natCast_succ]
    grind

theorem derivative_cons (x c : K) (cs : List K) :
    derivative x (c::cs) = x*derivative x cs + evalPoly x cs := by
  cases cs with
  | nil => simp [derivative, weighted, evalPoly]; grind
  | cons b bs =>
    simp only [derivative, weighted, evalPoly, weighted_step x bs 1]
    grind

theorem second_cons (x c : K) (cs : List K) :
    secondDerivative x (c::cs) = x*secondDerivative x cs + 2*derivative x cs := by
  cases cs with
  | nil => simp [secondDerivative, derivative]; grind
  | cons b bs =>
    cases bs with
    | nil => simp [secondDerivative, derivative, weighted, weighted2]; grind
    | cons d ds =>
      simp only [secondDerivative, derivative, weighted, weighted2,
        weighted2_step x ds 1]
      grind

-- Independent reference semantics: coefficient-weighted p' and p''.
theorem jet_correct (x : K) (cs : List K) :
    jet x cs = (evalPoly x cs, derivative x cs, secondDerivative x cs) := by
  induction cs with
  | nil => rfl
  | cons c cs ih =>
    simp only [jet, ih, evalPoly, derivative_cons, second_cons]
    congr 1
    grind

-- Each Horner step visits exactly one coefficient.
def visits : List K → Nat
  | [] => 0
  | _ :: cs => 1 + visits cs

omit [Field K] in
theorem linear_visits (cs : List K) : visits cs = cs.length := by
  induction cs with
  | nil => rfl
  | cons c cs ih => simp [visits, ih, Nat.add_comm]

-- Divided difference of the primitive: q <- a*q + P_tail(b).
def difference (a b : K) : List K → K
  | [] => 0
  | _ :: cs => a*difference a b cs + evalPoly b cs

theorem difference_correct (a b : K) (cs : List K) :
    (b-a)*difference a b cs = evalPoly b cs - evalPoly a cs := by
  induction cs with
  | nil => simp [difference, evalPoly]; grind
  | cons c cs ih =>
    simp only [difference, evalPoly]
    calc
      (b-a)*(a*difference a b cs + evalPoly b cs) =
          a*((b-a)*difference a b cs) + (b-a)*evalPoly b cs := by grind
      _ = (c+b*evalPoly b cs) - (c+a*evalPoly a cs) := by rw [ih]; grind

section CharZero
variable [IsCharP K 0]

-- Coefficient normalisation for the zero-constant primitive. The reference
-- coefficient relation below does not imply any numerical rounding bound.
def primitiveFrom (n : Nat) : List K → List K
  | [] => []
  | c :: cs => c/(n:K) :: primitiveFrom (n+1) cs

def scaleFrom (n : Nat) : List K → List K
  | [] => []
  | c :: cs => (n:K)*c :: scaleFrom (n+1) cs

theorem primitive_coefficients (n : Nat) (cs : List K)
    (nonzero : ∀ k : Nat, n ≤ k → (k : K) ≠ 0) :
    scaleFrom n (primitiveFrom n cs) = cs := by
  induction cs generalizing n with
  | nil => rfl
  | cons c cs ih =>
    simp only [scaleFrom, primitiveFrom]
    have hn := nonzero n (by omega)
    have ht := ih (n+1) (by intro k hk; exact nonzero k (by omega))
    rw [ht]
    congr 1
    grind

-- One Newton difference update and its invariant at both interpolation nodes.
def dividedDifference (a b u v : K) : K := (v-u)/(b-a)
omit [IsCharP K 0] in
theorem interpolate_two_nodes (a b u v : K) (hn : b-a ≠ 0) :
    u + (a-a)*dividedDifference a b u v = u ∧
    u + (b-a)*dividedDifference a b u v = v := by
  unfold dividedDifference
  grind

-- Nested Newton evaluation: coefficient and origin pairs. The last
-- numerical update omits the final multiplication by zero.
def newtonEval (t : K) : List (K × K) → K
  | [] => 0
  | (x,c) :: rest => c + (t-x)*newtonEval t rest

def newtonProduct (t : K) : List (K × K) → K
  | [] => 1
  | (x,_) :: rest => (t-x)*newtonProduct t rest

omit [IsCharP K 0] in
theorem newton_append (t : K) (prior suffix : List (K × K)) :
    newtonEval t (prior++suffix) =
      newtonEval t prior + newtonProduct t prior*newtonEval t suffix := by
  induction prior with
  | nil => simp [newtonEval, newtonProduct]; grind
  | cons p rest ih =>
    obtain ⟨x,c⟩ := p
    simp only [List.cons_append, newtonEval, newtonProduct, ih]
    grind

omit [IsCharP K 0] in
theorem product_zero (t c : K) (pairs : List (K × K)) (hm : (t,c) ∈ pairs) :
    newtonProduct t pairs = 0 := by
  induction pairs with
  | nil => simp at hm
  | cons p rest ih =>
    obtain ⟨x,d⟩ := p
    simp only [List.mem_cons] at hm
    rcases hm with h | h
    · have eq : t = x := congrArg Prod.fst h
      subst x
      simp [newtonProduct]
      grind
    · simp only [newtonProduct, ih h]
      grind

-- Extending the Newton basis leaves all prior interpolation nodes fixed.
omit [IsCharP K 0] in
theorem newton_preserve_previous (t c : K) (prior suffix : List (K × K))
    (hm : (t,c) ∈ prior) : newtonEval t (prior++suffix) = newtonEval t prior := by
  rw [newton_append, product_zero t c prior hm]
  grind

-- The independent exact Newton extension certifier: choose the next
-- coefficient by its residual divided by the old basis product.
omit [IsCharP K 0] in
theorem newton_extend (t y : K) (prior : List (K × K))
    (hn : newtonProduct t prior ≠ 0) :
    newtonEval t (prior++[(t,(y-newtonEval t prior)/newtonProduct t prior)]) = y := by
  rw [newton_append]
  simp only [newtonEval]
  grind

-- The triangular divided-difference table performs k updates on the
-- extension from k to k+1 nodes (count excludes input validation).
def triangularUpdates : Nat → Nat
  | 0 => 0
  | n+1 => triangularUpdates n+n

theorem twice_updates (n : Nat) :
    2*triangularUpdates (n+1) = n*(n+1) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [triangularUpdates]
    calc
      2*(triangularUpdates (n+1)+(n+1)) =
          2*triangularUpdates (n+1)+2*(n+1) := by omega
      _ = n*(n+1)+2*(n+1) := by rw [ih]
      _ = (n+1)*(n+1+1) := by
        simp only [Nat.mul_add, Nat.add_mul]
        omega

-- Local panel algorithms, exact for their supported polynomial degrees.
def trapezoidPanel (f : K → K) (a h : K) := h*(f a + f (a+h))/2
def simpsonPanel (f : K → K) (a h : K) := h*(f a+4*f (a+h)+f (a+2*h))/3

theorem trapezoid_linear (a h u v : K) :
    trapezoidPanel (fun x => u*x+v) a h =
      u*((a+h)^2-a^2)/2+v*h := by
  unfold trapezoidPanel
  grind

theorem simpson_cubic (a h p q r s : K) :
    simpsonPanel (fun x => p*x^3+q*x^2+r*x+s) a h =
      p*((a+2*h)^4-a^4)/4 + q*((a+2*h)^3-a^3)/3 +
      r*((a+2*h)^2-a^2)/2+s*(2*h) := by
  unfold simpsonPanel
  grind

-- Composite panel sums are a structurally recursive exact specification
-- of the equally spaced grids. The runtime uses equivalent shared nodal
-- weights and compensated averaging rather than repeating endpoints.
def panels (rule : K → K) (a step : K) : Nat → K
  | 0 => 0
  | n+1 => rule a + panels rule (a+step) step n

theorem panels_difference (F rule : K → K) (a step err : K) (n : Nat)
    (h : ∀ x, rule x = F (x+step) - F x + err) :
    panels rule a step n = F (a+(n:K)*step)-F a+(n:K)*err := by
  induction n generalizing a with
  | zero => simp [panels, Semiring.natCast_zero]; grind
  | succ n ih =>
    simp only [panels, h a, ih, Semiring.natCast_succ]
    have eq : a+step+(n:K)*step = a+((n:K)+1)*step := by grind
    rw [eq]
    grind

theorem trapezoid_composite_linear (a h u v : K) (n : Nat) :
    panels (fun x => trapezoidPanel (fun t => u*t+v) x h) a h n =
      u*((a+(n:K)*h)^2-a^2)/2+v*((n:K)*h) := by
  have hh : ∀ x : K, trapezoidPanel (fun t => u*t+v) x h =
      (u*(x+h)^2/2+v*(x+h))-(u*x^2/2+v*x)+0 := by
    intro x
    rw [trapezoid_linear]
    grind
  rw [panels_difference (fun t => u*t^2/2+v*t) _ a h 0 n hh]
  grind

theorem trapezoid_quadratic_error (a h p q r : K) :
    trapezoidPanel (fun x => p*x^2+q*x+r) a h =
      p*((a+h)^3-a^3)/3+q*((a+h)^2-a^2)/2+r*h+p*h^3/6 := by
  unfold trapezoidPanel
  grind

-- On a quadratic the total error is exactly n*p*h^3/6; refining
-- n -> 2n and h -> h/2 gives one quarter of that exact error.
theorem trapezoid_composite_quadratic (a h p q r : K) (n : Nat) :
    panels (fun x => trapezoidPanel (fun t => p*t^2+q*t+r) x h) a h n =
      p*((a+(n:K)*h)^3-a^3)/3+q*((a+(n:K)*h)^2-a^2)/2+r*((n:K)*h)
        +(n:K)*p*h^3/6 := by
  have hh : ∀ x : K, trapezoidPanel (fun t => p*t^2+q*t+r) x h =
      (p*(x+h)^3/3+q*(x+h)^2/2+r*(x+h))-
      (p*x^3/3+q*x^2/2+r*x)+p*h^3/6 := by
    intro x
    rw [trapezoid_quadratic_error]
    grind
  rw [panels_difference (fun t => p*t^3/3+q*t^2/2+r*t) _ a h (p*h^3/6) n hh]
  grind

theorem trapezoid_refinement (n : Nat) (p h : K) :
    ((2*n : Nat) : K)*p*(h/2)^3/6 = ((n:K)*p*h^3/6)/4 := by
  rw [Semiring.natCast_mul]
  grind

theorem simpson_composite_cubic (a h p q r s : K) (n : Nat) :
    panels (fun x => simpsonPanel (fun t => p*t^3+q*t^2+r*t+s) x h) a (2*h) n =
      p*((a+(n:K)*(2*h))^4-a^4)/4 + q*((a+(n:K)*(2*h))^3-a^3)/3 +
      r*((a+(n:K)*(2*h))^2-a^2)/2+s*((n:K)*(2*h)) := by
  have hh : ∀ x : K, simpsonPanel (fun t => p*t^3+q*t^2+r*t+s) x h =
      (p*(x+2*h)^4/4+q*(x+2*h)^3/3+r*(x+2*h)^2/2+s*(x+2*h))-
      (p*x^4/4+q*x^3/3+r*x^2/2+s*x)+0 := by
    intro x
    rw [simpson_cubic]
    grind
  rw [panels_difference (fun t => p*t^4/4+q*t^3/3+r*t^2/2+s*t) _ a (2*h) 0 n hh]
  grind

theorem simpson_quartic_error (a h : K) :
    simpsonPanel (fun x => x^4) a h = ((a+2*h)^5-a^5)/5+4*h^5/15 := by
  unfold simpsonPanel
  grind

theorem simpson_composite_quartic (a h : K) (n : Nat) :
    panels (fun x => simpsonPanel (fun t => t^4) x h) a (2*h) n =
      ((a+(n:K)*(2*h))^5-a^5)/5+(n:K)*4*h^5/15 := by
  have hh : ∀ x : K, simpsonPanel (fun t => t^4) x h =
      (x+2*h)^5/5-x^5/5+4*h^5/15 := by
    intro x
    rw [simpson_quartic_error]
    grind
  rw [panels_difference (fun t => t^5/5) _ a (2*h) (4*h^5/15) n hh]
  grind

theorem simpson_refinement (n : Nat) (h : K) :
    ((2*n : Nat) : K)*4*(h/2)^5/15 = ((n:K)*4*h^5/15)/16 := by
  rw [Semiring.natCast_mul]
  grind

end CharZero
end MathKit.Calculus
