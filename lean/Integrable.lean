import Std
/- Exact arithmetic certificates for 2–4-site Toda (zero-padded 4×4
   reference for trace identities) and the KdV tanh-coordinate profile. -/
namespace MathKit.Integrable
open Lean.Grind
abbrev M4 := Fin 4 → Fin 4 → Int

def mul (A B : M4) : M4 := fun i j =>
  A i 0*B 0 j+A i 1*B 1 j+A i 2*B 2 j+A i 3*B 3 j
def sub (A B : M4) : M4 := fun i j=>A i j-B i j
def tr (A : M4) : Int := A 0 0+A 1 1+A 2 2+A 3 3
def comm (B L : M4) : M4 := sub (mul B L) (mul L B)

theorem mul_assoc (A B C : M4) : mul (mul A B) C=mul A (mul B C) := by
  funext i j
  simp only [mul]
  grind

theorem mul_sub (A B C : M4) : mul A (sub B C)=sub (mul A B) (mul A C) := by
  funext i j
  simp only [mul,sub]
  grind

theorem trace_sub (A B : M4) : tr (sub A B)=tr A-tr B := by
  simp only [tr,sub]
  grind

theorem trace_cyclic (A B : M4) : tr (mul A B)=tr (mul B A) := by
  simp only [tr,mul]
  grind

theorem trace_comm (A B : M4) : tr (comm A B)=0 := by
  rw [comm,trace_sub,trace_cyclic]
  omega

-- Power m+1 (positive powers only). Padding a 2- or 3-site chain
-- with zero rows/columns adds zero to every positive trace moment.
def posPower (L : M4) : Nat → M4
  | 0 => L
  | m+1 => mul (posPower L m) L

theorem power_commutes (L : M4) (m : Nat) :
    mul (posPower L m) L=mul L (posPower L m) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    simp only [posPower]
    rw [←mul_assoc L (posPower L m) L,←ih]

theorem trace_lax_direction (P B L : M4) (h : mul P L=mul L P) :
    tr (mul P (comm B L))=0 := by
  rw [comm,mul_sub,trace_sub]
  have hh : tr (mul P (mul B L))=tr (mul P (mul L B)) := calc
    tr (mul P (mul B L)) = tr (mul (mul P B) L) := by rw [mul_assoc]
    _ = tr (mul L (mul P B)) := trace_cyclic _ _
    _ = tr (mul (mul L P) B) := by rw [mul_assoc]
    _ = tr (mul (mul P L) B) := by rw [h]
    _ = tr (mul P (mul L B)) := by rw [mul_assoc]
  omega

-- m+2 moment directional derivative; first moment handled by trace_comm.
theorem trace_power_direction (L B : M4) (m : Nat) :
    (Int.ofNat (m+2))*tr (mul (posPower L m) (comm B L))=0 := by
  rw [trace_lax_direction _ _ _ (power_commutes L m)]
  simp

def row (x0 x1 x2 x3 : Int) (j : Fin 4) : Int :=
  if j=0 then x0 else if j=1 then x1 else if j=2 then x2 else x3
def mat (r0 r1 r2 r3 : Fin 4 → Int) (i : Fin 4) : Fin 4 → Int :=
  if i=0 then r0 else if i=1 then r1 else if i=2 then r2 else r3

def laxL (a c e b d f h : Int) : M4 :=
  mat (row b a 0 0) (row a d c 0) (row 0 c f e) (row 0 0 e h)
def laxB (a c e : Int) : M4 :=
  mat (row 0 a 0 0) (row (-a) 0 c 0) (row 0 (-c) 0 e) (row 0 0 (-e) 0)
def aDot (a b d : Int) : Int := a*(d-b)
def bDot (aLeft aRight : Int) : Int := 2*(aRight*aRight-aLeft*aLeft)

theorem fin4_cases (i : Fin 4) : i=0 ∨ i=1 ∨ i=2 ∨ i=3 := by omega

theorem lax_symmetric (a c e b d f h : Int) (i j : Fin 4) :
    laxL a c e b d f h i j=laxL a c e b d f h j i := by
  rcases fin4_cases i with h0|h1|h2|h3 <;>
    rcases fin4_cases j with g0|g1|g2|g3 <;>
    subst i <;> subst j <;> simp [laxL,mat,row]

theorem lax_skew (a c e : Int) (i j : Fin 4) :
    laxB a c e i j= -laxB a c e j i := by
  rcases fin4_cases i with h0|h1|h2|h3 <;>
    rcases fin4_cases j with g0|g1|g2|g3 <;>
    subst i <;> subst j <;> simp [laxB,mat,row]

theorem lax_flaschka (a c e b d f h : Int) :
    comm (laxB a c e) (laxL a c e b d f h) =
    laxL (aDot a b d) (aDot c d f) (aDot e f h)
         (bDot 0 a) (bDot a c) (bDot c e) (bDot e 0) := by
  funext i j
  rcases fin4_cases i with h0|h1|h2|h3 <;>
    rcases fin4_cases j with g0|g1|g2|g3 <;>
    subst i <;> subst j <;>
    simp [comm,sub,mul,laxL,laxB,mat,row,aDot,bDot] <;> grind

-- Dual-number leading principal determinant recurrence: value and
-- derivative encodings match the exact bounded port (scale omitted).
def detStep (prev cur : Int × Int) (a b ad bd : Int) : Int × Int :=
  (b*cur.1-a*a*prev.1,
   bd*cur.1+b*cur.2-2*a*ad*prev.1-a*a*prev.2)

def det2 (a b d : Int) : Int × Int :=
  detStep (1,0) (b,bDot 0 a) a d (aDot a b d) (bDot a 0)
def det3 (a c b d f : Int) : Int × Int :=
  let p:=(b,bDot 0 a)
  let q:=detStep (1,0) p a d (aDot a b d) (bDot a c)
  detStep p q c f (aDot c d f) (bDot c 0)
def det4 (a c e b d f h : Int) : Int × Int :=
  let p:=(b,bDot 0 a)
  let q:=detStep (1,0) p a d (aDot a b d) (bDot a c)
  let r:=detStep p q c f (aDot c d f) (bDot c e)
  detStep q r e h (aDot e f h) (bDot e 0)

theorem det2_conserved (a b d : Int) : (det2 a b d).2=0 := by
  simp only [det2,detStep,aDot,bDot];grind

theorem det3_conserved (a c b d f : Int) : (det3 a c b d f).2=0 := by
  simp only [det3,detStep,aDot,bDot];grind

theorem det4_conserved (a c e b d f h : Int) : (det4 a c e b d f h).2=0 := by
  simp only [det4,detStep,aDot,bDot];grind

theorem det2_value (a b d : Int) : (det2 a b d).1=b*d-a*a := by
  simp only [det2,detStep];grind

theorem det3_value (a c b d f : Int) :
    (det3 a c b d f).1=b*d*f-a*a*f-c*c*b := by
  simp only [det3,detStep];grind

theorem det4_value (a c e b d f h : Int) :
    (det4 a c e b d f h).1=h*(b*d*f-a*a*f-c*c*b)-e*e*(b*d-a*a) := by
  simp only [det4,detStep];grind

theorem det_example : det3 2 3 (-1) 2 4=(-15,0) := by decide

-- KdV coefficients in the common-denominator rational tanh coordinate.
def w (q s : Int) : Int := s*s-q*q
def uNum (p q s : Int) : Int := 2*p*p*w q s
def uxNum (p q s : Int) : Int := -4*p^3*q*w q s
def uxxNum (p q s : Int) : Int := -4*p^4*w q s*(s*s-3*q*q)
def utNum (p q s : Int) : Int := 16*p^5*q*w q s
def uxxxNum (p q s : Int) : Int := 16*p^5*q*w q s*(2*s*s-3*q*q)
def nonlinearNum (p q s : Int) : Int := -48*p^5*q*w q s*w q s

theorem kdv_nonlinearity (p q s : Int) :
    nonlinearNum p q s=6*uNum p q s*uxNum p q s := by
  simp only [nonlinearNum,uNum,uxNum];grind

theorem kdv_travelling_speed (p q s : Int) :
    utNum p q s= -4*p*p*uxNum p q s := by
  simp only [utNum,uxNum];grind

-- Denominators: ut s^8, uxxx and 6u ux s^10.
theorem kdv_residual_zero (p q s : Int) :
    utNum p q s*s*s+uxxxNum p q s+nonlinearNum p q s=0 := by
  simp only [utNum,uxxxNum,nonlinearNum,w];grind

theorem kdv_profile_nonnegative (p q s : Int) (h₁ : -s≤q) (h₂ : q≤s) :
    0≤uNum p q s := by
  have hw : 0≤(s-q)*(s+q) := Int.mul_nonneg (by omega) (by omega)
  have hw' : 0≤w q s := by
    simp only [w]
    grind
  have hp : 0≤p*p := by simpa [Int.pow_succ] using Int.sq_nonneg p
  have hpp := Int.mul_nonneg (show (0:Int)≤2 by decide) hp
  have result := Int.mul_nonneg hpp hw'
  simp only [uNum]
  grind

theorem kdv_tail_zero (p s : Int) :
    uNum p s s=0 ∧ uNum p (-s) s=0 ∧
    uxNum p s s=0 ∧ uxNum p (-s) s=0 := by
  simp only [uNum,uxNum,w];grind

theorem kdv_centre (p s : Int) : uNum p 0 s=2*p*p*s*s ∧ uxNum p 0 s=0 := by
  simp [uNum,uxNum,w] <;> grind

-- After the z=tanh θ substitution, integer-scaled antiderivative
-- endpoint differences; calculus of the substitution is checked by SymPy.
def massPrimitive (p z : Int) : Int := 2*p*z
def l2Primitive3 (p z : Int) : Int := 4*p^3*(3*z-z^3)
def hamiltonianPrimitive5 (p z : Int) : Int := 8*p^5*(-5*z+5*z^3-2*z^5)

theorem mass_endpoints (p : Int) : massPrimitive p 1-massPrimitive p (-1)=4*p := by
  simp only [massPrimitive];grind
theorem l2_endpoints (p : Int) : l2Primitive3 p 1-l2Primitive3 p (-1)=16*p^3 := by
  simp only [l2Primitive3];grind
theorem hamiltonian_endpoints (p : Int) :
    hamiltonianPrimitive5 p 1-hamiltonianPrimitive5 p (-1)= -32*p^5 := by
  simp only [hamiltonianPrimitive5];grind
theorem kdv_sample : uNum 3 1 2=54 ∧ uxNum 3 1 2= -324 ∧ uxxxNum 3 1 2=58320 := by decide

end MathKit.Integrable
