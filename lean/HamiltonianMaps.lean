import Std
namespace MathKit.HamiltonianMaps
open Lean.Grind

/- Formal monomial coefficient of {q^i p^j, q^u p^v}.
   Integer exponents allow writing the formal product-rule identity;
   admitted runtime exponents are nonnegative and nonzero terms never
   have negative output exponent. -/
def bracketFactor (i j u v : Int) := i*v-j*u
def monomialBracket (i j c u v d : Int) := (i+u-1,j+v-1,c*d*bracketFactor i j u v)
theorem bracket_antisymmetric (i j u v : Int) : bracketFactor i j u v = -bracketFactor u v i j := by
  unfold bracketFactor;grind
theorem bracket_safe_exponents (i j u v : Int) (hi : 0≤i) (hj : 0≤j) (hu : 0≤u) (hv : 0≤v)
    (h : bracketFactor i j u v≠0) : 0≤i+u-1 ∧ 0≤j+v-1 := by
  constructor
  · by_cases hh : 0≤i+u-1
    · exact hh
    ·
      have h1 : i=0 := by omega
      have h2 : u=0 := by omega
      simp [bracketFactor,h1,h2] at h
  · by_cases hh : 0≤j+v-1
    · exact hh
    ·
      have h1 : j=0 := by omega
      have h2 : v=0 := by omega
      simp [bracketFactor,h1,h2] at h
theorem bracket_degree (i j u v : Int) (h1 : i+j≤4) (h2 : u+v≤4) :
    i+u-1+(j+v-1)≤6 := by omega
theorem bracket_coefficient_antisym (i j c u v d : Int) :
    (monomialBracket i j c u v d).2.2 = -(monomialBracket u v d i j c).2.2 := by
  simp [monomialBracket,bracketFactor];grind
theorem bracket_jacobi_factor (i j u v x y : Int) :
    bracketFactor i j u v * bracketFactor (i+u-1) (j+v-1) x y +
    bracketFactor u v x y * bracketFactor (u+x-1) (v+y-1) i j +
    bracketFactor x y i j * bracketFactor (x+i-1) (y+j-1) u v=0 := by
  unfold bracketFactor;grind

structure State where
  q : Int
  p : Int
  deriving DecidableEq,Repr
structure Mat where
  a : Int
  b : Int
  c : Int
  d : Int
  deriving DecidableEq,Repr
def mul (m n : Mat) : Mat := ⟨m.a*n.a+m.b*n.c,m.a*n.b+m.b*n.d,m.c*n.a+m.d*n.c,m.c*n.b+m.d*n.d⟩
def determinant (m : Mat) := m.a*m.d-m.b*m.c
def traceGram (m : Mat) := m.a*m.a+m.b*m.b+m.c*m.c+m.d*m.d
def ident : Mat := ⟨1,0,0,1⟩
def shear (k : Int) (x : State) : State := ⟨x.q+x.p+k*x.q*x.q,x.p+k*x.q*x.q⟩
def unshear (k : Int) (x : State) : State := ⟨x.q-x.p,x.p-k*(x.q-x.p)*(x.q-x.p)⟩
def tangent (k : Int) (x : State) : Mat := ⟨1+2*k*x.q,1,2*k*x.q,1⟩
def tangentStep (k : Int) (x : State) (J : Mat) := mul (tangent k x) J
def orbit (k : Int) : Nat → State → Mat → State × Mat
  | 0,x,J => (x,J)
  | n+1,x,J => orbit k n (shear k x) (tangentStep k x J)
theorem shear_inverse (k : Int) (x : State) : unshear k (shear k x)=x := by
  cases x;simp [unshear,shear] <;> grind
theorem shear_reverse_inverse (k : Int) (x : State) : shear k (unshear k x)=x := by
  cases x;simp [unshear,shear] <;> grind
theorem tangent_det (k : Int) (x : State) : determinant (tangent k x)=1 := by
  simp [determinant,tangent]
theorem det_mul (a b : Mat) : determinant (mul a b)=determinant a*determinant b := by
  cases a;cases b;simp [determinant,mul];grind
theorem tangent_step_det (k : Int) (x : State) (J : Mat) :
    determinant (tangentStep k x J)=determinant J := by
  rw [tangentStep,det_mul,tangent_det,Int.one_mul]
theorem orbit_det (k : Int) (n : Nat) (x : State) (J : Mat) :
    determinant (orbit k n x J).2=determinant J := by
  induction n generalizing x J with
  | zero => rfl
  | succ n ih => simp [orbit,ih,tangent_step_det]
theorem orbit_area (k : Int) (n : Nat) (x : State) :
    determinant (orbit k n x ident).2=1 := by
  rw [orbit_det];rfl
/- Exact first-order tangent and quadratic remainder (both coordinates). -/
theorem shear_polynomial_increment (k : Int) (x v : State) :
    let y:=shear k ⟨x.q+v.q,x.p+v.p⟩
    let w:=shear k x
    y.q-w.q=(1+2*k*x.q)*v.q+v.p+k*v.q*v.q ∧
    y.p-w.p=2*k*x.q*v.q+v.p+k*v.q*v.q := by
  simp [shear];constructor <;> grind
theorem gram_trace_identity (m : Mat) :
    traceGram m-2*determinant m=(m.a-m.d)*(m.a-m.d)+(m.b+m.c)*(m.b+m.c) := by
  unfold traceGram determinant;grind
theorem square_nonneg (a : Int) : 0≤a*a := by
  by_cases h : 0≤a
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
theorem gram_trace_bound (m : Mat) (h : determinant m=1) : 2≤traceGram m := by
  have he:=gram_trace_identity m
  have h1 : 0≤(m.a-m.d)*(m.a-m.d) := square_nonneg _
  have h2 : 0≤(m.b+m.c)*(m.b+m.c) := square_nonneg _
  omega

/- h=1/2, scaled integer numerators. Verlet V/32, Euler E/2. -/
def verlet (x : State) : State := ⟨28*x.q+16*x.p,-15*x.q+28*x.p⟩
def euler (x : State) : State := ⟨2*x.q+x.p,-x.q+2*x.p⟩
def shadow (x : State) := 15*x.q*x.q+16*x.p*x.p
def energy (x : State) := x.q*x.q+x.p*x.p
def iterate (f : State→State) : Nat→State→State
  | 0,x => x
  | n+1,x => iterate f n (f x)
theorem verlet_shadow_step (x : State) : shadow (verlet x)=1024*shadow x := by
  unfold shadow verlet;grind
theorem euler_energy_step (x : State) : energy (euler x)=5*energy x := by
  unfold energy euler;grind
theorem verlet_det_scaled : determinant ⟨28,16,-15,28⟩=32*32 := by decide
theorem euler_det_scaled : determinant ⟨2,1,-1,2⟩=5 := by decide
theorem verlet_shadow_iteration (x : State) (n : Nat) :
    shadow (iterate verlet n x)=1024^n*shadow x := by
  induction n generalizing x with
  | zero => simp [iterate]
  | succ n ih => rw [iterate,ih,verlet_shadow_step,Int.pow_succ];grind
theorem euler_energy_iteration (x : State) (n : Nat) :
    energy (iterate euler n x)=5^n*energy x := by
  induction n generalizing x with
  | zero => simp [iterate]
  | succ n ih => rw [iterate,ih,euler_energy_step,Int.pow_succ];grind
theorem shadow_energy_lower (x : State) : 15*energy x≤shadow x := by
  unfold shadow energy;have h:=square_nonneg x.p;grind
theorem shadow_energy_upper (x : State) : shadow x≤16*energy x := by
  unfold shadow energy;have h:=square_nonneg x.q;grind
theorem verlet_energy_bounds (x : State) (n : Nat) :
    15*energy (iterate verlet n x)≤1024^n*shadow x ∧
    1024^n*shadow x≤16*energy (iterate verlet n x) := by
  rw [←verlet_shadow_iteration]
  exact ⟨shadow_energy_lower _,shadow_energy_upper _⟩
end MathKit.HamiltonianMaps
