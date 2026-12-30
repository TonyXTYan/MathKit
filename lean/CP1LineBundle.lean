import Std
namespace MathKit.CP1LineBundle
open Lean.Grind

/- Integer homogeneous chart (a+ib)/d. All returned rational quantities
   use a common positive denominator under d>0, with overlap if N>0. -/
def normSq (a b : Int) := a*a+b*b
def Q (d : Int) := d*d
def total (a b d : Int) := normSq a b+Q d
def derivRe (a b d : Int) := Q d*(b*b-a*a)
def derivIm (a b d : Int) := 2*Q d*a*b
def chartImage (a b d : Int) : Int×Int×Int := (d*a,-d*b,normSq a b)
def metricZ (a b d : Int) : Int×Int := (Q d*Q d,total a b d*total a b d)
def metricW (a b d : Int) : Int×Int := (normSq a b*normSq a b,total a b d*total a b d)
def jacDet (a b d : Int) : Int×Int := (Q d*Q d,normSq a b*normSq a b)
def sameRatio (x y : Int×Int) : Prop := x.1*y.2=y.1*x.2
def mulRatio (x y : Int×Int) : Int×Int := (x.1*y.1,x.2*y.2)
theorem square_nonnegative (x : Int) : 0≤x*x := by
  by_cases h : 0≤x
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
theorem norm_nonnegative (a b : Int) : 0≤normSq a b := by
  unfold normSq;have h:=square_nonnegative a;have h2:=square_nonnegative b;omega
theorem total_positive (a b d : Int) (hd : 0<d) : 0<total a b d := by
  have h:=norm_nonnegative a b;have h2:=Int.mul_pos hd hd
  unfold total Q;omega
theorem overlap_norm_positive (a b : Int) (h : a≠0 ∨ b≠0) : 0<normSq a b := by
  have hn:=norm_nonnegative a b
  by_cases hz : normSq a b=0
  · have h1:=square_nonnegative a;have h2:=square_nonnegative b
    unfold normSq at hz
    have he1 : a*a=0 := by omega
    have he2 : b*b=0 := by omega
    have ha : a=0 := (Int.mul_eq_zero.mp he1).elim id id
    have hb : b=0 := (Int.mul_eq_zero.mp he2).elim id id
    exact False.elim (h.elim (fun h=>h ha) (fun h=>h hb))
  · omega
theorem reciprocal_norm (a b d : Int) :
    normSq (chartImage a b d).1 (chartImage a b d).2.1=Q d*normSq a b := by
  unfold normSq chartImage Q;simp;grind
theorem reciprocal_inverse_x (a b d : Int) :
    (chartImage a b d).1*normSq a b*d=a*normSq (chartImage a b d).1 (chartImage a b d).2.1 := by
  rw [reciprocal_norm];unfold chartImage Q;simp;grind
theorem reciprocal_inverse_y (a b d : Int) :
    -(chartImage a b d).2.1*normSq a b*d=b*normSq (chartImage a b d).1 (chartImage a b d).2.1 := by
  rw [reciprocal_norm];unfold chartImage Q;simp;grind
theorem derivative_norm (a b d : Int) :
    derivRe a b d*derivRe a b d+derivIm a b d*derivIm a b d =
    Q d*Q d*normSq a b*normSq a b := by
  unfold derivRe derivIm Q normSq;grind
/- Cauchy-Riemann real derivative matrix [[A,-B],[B,A]] is
   conformal; the signed determinant equals its squared scale. -/
theorem cr_column_orthogonality (a b d : Int) :
    derivRe a b d*(-derivIm a b d)+derivIm a b d*derivRe a b d=0 := by grind
theorem cr_column_equal (a b d : Int) :
    derivRe a b d*derivRe a b d+derivIm a b d*derivIm a b d=
    (-derivIm a b d)*(-derivIm a b d)+derivRe a b d*derivRe a b d := by grind
theorem metric_covariance (a b d : Int) :
    sameRatio (metricZ a b d) (mulRatio (metricW a b d) (jacDet a b d)) := by
  unfold sameRatio mulRatio metricZ metricW jacDet;grind

/- Local potentials A_Z, A_W with common D=N+d²; pullback uses
   the integer CR numerator matrix divided by N². -/
def axZ (_a b d k : Int) := -k*b*d
def ayZ (a _b d k : Int) := k*a*d
def axW (_a b d k : Int) := k*b*d
def ayW (a _b d k : Int) := k*a*d
def pullX (a b d k : Int) := axW a b d k*derivRe a b d+ayW a b d k*derivIm a b d
def pullY (a b d k : Int) := -axW a b d k*derivIm a b d+ayW a b d k*derivRe a b d
theorem gauge_difference_x (a b d k : Int) :
    (axZ a b d k*(normSq a b*normSq a b)-pullX a b d k)*normSq a b=
    axZ a b d k*(total a b d*(normSq a b*normSq a b)) := by
  simp only [axZ,pullX,axW,ayW,derivRe,derivIm,total,Q,normSq];grind
theorem gauge_difference_y (a b d k : Int) :
    (ayZ a b d k*(normSq a b*normSq a b)-pullY a b d k)*normSq a b=
    ayZ a b d k*(total a b d*(normSq a b*normSq a b)) := by
  simp only [ayZ,pullY,axW,ayW,derivRe,derivIm,total,Q,normSq];grind
def curvatureZ (a b d k : Int) : Int×Int := (2*k*Q d*Q d,total a b d*total a b d)
def curvatureW (a b d k : Int) : Int×Int := (2*k*normSq a b*normSq a b,total a b d*total a b d)
theorem curvature_covariance (a b d k : Int) :
    sameRatio (curvatureZ a b d k) (mulRatio (curvatureW a b d k) (jacDet a b d)) := by
  unfold sameRatio mulRatio curvatureZ curvatureW jacDet;grind
/- Cleared derivative relation: ∂x A_y − ∂y A_x, on real chart
   with N=x²+y², denominator (1+N)². -/
theorem curvature_derivative_numerator (x y k : Int) :
    k*((1+x*x+y*y)-2*x*x)+k*((1+x*x+y*y)-2*y*y)=2*k := by grind
/-- Gaussian curvature of the conformal metric is 4 after cancelling
    the conformal denominator; this is its cleared Laplacian identity. -/
theorem conformal_laplacian_numerator (x y : Int) :
    (-2*(1+x*x+y*y)+4*x*x)+(-2*(1+x*x+y*y)+4*y*y) = -4 := by grind
def capFlux (a b d k : Int) : Int×Int := (k*normSq a b,total a b d)
def complementFlux (a b d k : Int) : Int×Int := (k*Q d,total a b d)
theorem flux_split (a b d k : Int) :
    (capFlux a b d k).1+(complementFlux a b d k).1=k*total a b d := by
  unfold capFlux complementFlux total;grind
theorem reciprocal_cap_is_complement (a b d k : Int) :
    sameRatio (capFlux (d*a) (-d*b) (normSq a b) k) (complementFlux a b d k) := by
  unfold sameRatio capFlux complementFlux total normSq Q;grind

/- Analytic equator monomial e^{isθ} sampled at m points. Use
   exact lifted principal increments of modular integer phase residues.
   Strict -m<2s<m excludes aliasing and half-turn ties. -/
def phase (s m j : Int) := (s*j)%m
def lift (m raw : Int) : Int := if 2*raw>m then raw-m else if 2*raw< -m then raw+m else raw
theorem phase_step (s m j : Int) :
    phase s m (j+1)=(phase s m j+s)%m := by
  unfold phase
  have he : s*(j+1)=s*j+s := by grind
  rw [he,Int.emod_add_emod]
theorem lift_small (m s a : Int) (_hm : 0<m) (hs1 : -m<2*s) (hs2 : 2*s<m)
    (ha1 : 0≤a) (ha2 : a<m) : lift m (((a+s)%m)-a)=s := by
  by_cases h0 : a+s<0
  · have he : (a+s)%m=a+s+m := by
      rw [←Int.add_emod_right (a+s) m]
      exact Int.emod_eq_of_lt (by omega) (by omega)
    rw [he]
    unfold lift
    split <;> omega
  · by_cases h1 : a+s≥m
    · have he : (a+s)%m=a+s-m := by
        rw [←Int.sub_emod_right (a+s) m]
        exact Int.emod_eq_of_lt (by omega) (by omega)
      rw [he]
      unfold lift
      split
      · omega
      · split <;> omega
    · rw [Int.emod_eq_of_lt (show 0≤a+s by omega) (show a+s<m by omega)]
      unfold lift
      split
      · omega
      · split <;> omega
theorem monomial_lift (s m j : Int) (hm : 0<m) (h1 : -m<2*s) (h2 : 2*s<m) :
    lift m (phase s m (j+1)-phase s m j)=s := by
  rw [phase_step]
  exact lift_small m s (phase s m j) hm h1 h2 (Int.emod_nonneg _ (by omega)) (Int.emod_lt_of_pos _ hm)
def accumulated (s m : Int) : Nat→Int→Int
  | 0,_ => 0
  | n+1,j => lift m (phase s m (j+1)-phase s m j)+accumulated s m n (j+1)
theorem accumulated_lift (s m : Int) (n : Nat) (j : Int) (_hm : 0<m) (h1 : -m<2*s) (h2 : 2*s<m) :
    accumulated s m n j=Int.ofNat n*s := by
  induction n generalizing j with
  | zero => simp [accumulated]
  | succ n ih => rw [accumulated,monomial_lift s m j _hm h1 h2,ih];grind
theorem phase_closure (s m : Int) : phase s m m=0 := by
  unfold phase;rw [Int.mul_comm,Int.mul_emod_right]
theorem clutching_degree (s : Int) (m : Nat) (_hm : 0<m) (h1 : -(Int.ofNat m)<2*s) (h2 : 2*s<Int.ofNat m) :
    accumulated s (Int.ofNat m) m 0 / Int.ofNat m=s := by
  have hp : 0<Int.ofNat m := by omega
  rw [accumulated_lift s (Int.ofNat m) m 0 hp h1 h2]
  exact Int.mul_ediv_cancel_left s (by omega)
end MathKit.CP1LineBundle
