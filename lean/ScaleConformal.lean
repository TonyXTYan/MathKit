import Std
namespace MathKit.ScaleConformal
open Lean.Grind

/- Rational normalized transfer state, n/d=t. The unnormalized matrix
   has entries d+n,d−n and common denominator 2d. -/
structure ScaleState where
  n : Int
  d : Int
  block : Nat
  deriving DecidableEq,Repr
def step (s : ScaleState) : ScaleState := ⟨s.n*s.n,s.d*s.d,2*s.block⟩
def iterate : Nat→ScaleState→ScaleState
  | 0,s => s
  | k+1,s => iterate k (step s)
def diag (s : ScaleState) := s.d+s.n
def off (s : ScaleState) := s.d-s.n
def den (s : ScaleState) := 2*s.d
theorem transfer_diagonal_square (s : ScaleState) :
    diag s*diag s+off s*off s=2*diag (step s) := by
  unfold diag off step;simp;grind
theorem transfer_offdiagonal_square (s : ScaleState) :
    2*diag s*off s=2*off (step s) := by
  unfold diag off step;simp;grind
theorem transfer_denominator_square (s : ScaleState) :
    den s*den s=2*den (step s) := by
  unfold den step;simp;grind
theorem normalized_row_sum (s : ScaleState) : diag s+off s=den s := by
  unfold diag off den;omega
theorem normalized_second_eigenvalue (s : ScaleState) : diag s-off s=2*s.n := by
  unfold diag off;omega
theorem transfer_nonnegative (s : ScaleState) (h1 : -s.d≤s.n) (h2 : s.n≤s.d) :
    0≤diag s ∧ 0≤off s := by unfold diag off;omega
theorem square_nonnegative (x : Int) : 0≤x*x := by
  by_cases h : 0≤x
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
theorem decimation_domain (s : ScaleState) (hd : 0<s.d) (h1 : -s.d≤s.n) (h2 : s.n≤s.d) :
    0<(step s).d ∧ 0≤(step s).n ∧ (step s).n≤(step s).d := by
  have hp:=Int.mul_pos hd hd
  have hq:=square_nonnegative s.n
  have hh:=Int.mul_nonneg (show 0≤s.d-s.n by omega) (show 0≤s.d+s.n by omega)
  have he : (s.d-s.n)*(s.d+s.n)=s.d*s.d-s.n*s.n := by grind
  simp only [step];omega
theorem ratio_strict_decrease (s : ScaleState) (h1 : 0<s.n) (h2 : s.n<s.d) :
    (step s).n*s.d<s.n*(step s).d := by
  have hp:=Int.mul_pos (Int.mul_pos h1 (show 0<s.d by omega)) (show 0<s.d-s.n by omega)
  have he : s.n*s.d*(s.d-s.n)=s.n*(s.d*s.d)-(s.n*s.n)*s.d := by grind
  simp only [step];omega
theorem fixed_point_classification (s : ScaleState) (hd : 0<s.d) :
    (step s).n*s.d=s.n*(step s).d ↔ s.n=0 ∨ s.n=s.d := by
  constructor
  · intro h
    have he : (s.n*s.d)*(s.n-s.d)=0 := by simp only [step] at h;grind
    rcases Int.mul_eq_zero.mp he with h0|h0
    · rcases Int.mul_eq_zero.mp h0 with h1|h1
      · exact Or.inl h1
      · omega
    · exact Or.inr (by omega)
  · intro h
    rcases h with h|h <;> simp [step,h,Int.mul_assoc]
theorem boundary_minus_one (d : Int) : (step ⟨-d,d,1⟩).n=(step ⟨-d,d,1⟩).d := by simp [step,Int.neg_mul_neg]
theorem polynomial_linearization (t h : Int) : (t+h)*(t+h)-t*t=2*t*h+h*h := by grind
theorem linearization_at_zero (h : Int) : (0+h)*(0+h)-0*0=h*h := by simp
theorem linearization_at_one (h : Int) : (1+h)*(1+h)-1=2*h+h*h := by grind
theorem iterate_block (k : Nat) (s : ScaleState) : (iterate k s).block=2^k*s.block := by
  induction k generalizing s with
  | zero => simp [iterate]
  | succ k ih => rw [iterate,ih];simp [step,Nat.pow_succ,Nat.mul_assoc]
theorem iterate_numerator (k : Nat) (s : ScaleState) : (iterate k s).n=s.n^(2^k) := by
  induction k generalizing s with
  | zero => simp [iterate,Int.pow_succ]
  | succ k ih =>
    rw [iterate,ih]
    simp only [step,Nat.pow_succ]
    rw [Nat.mul_comm (2^k) 2,Int.pow_mul]
    have he : s.n^2=s.n*s.n := by simp [Int.pow_succ]
    rw [he]
theorem iterate_denominator (k : Nat) (s : ScaleState) : (iterate k s).d=s.d^(2^k) := by
  induction k generalizing s with
  | zero => simp [iterate,Int.pow_succ]
  | succ k ih =>
    rw [iterate,ih]
    simp only [step,Nat.pow_succ]
    rw [Nat.mul_comm (2^k) 2,Int.pow_mul]
    have he : s.d^2=s.d*s.d := by simp [Int.pow_succ]
    rw [he]
/- Exact derivative coefficients for the four admitted block powers.
   The composition derivative is obtained by multiplying by 2t at every
   squaring step. Exact algebraic identities cover the four admitted
   powers, after clearing normalized denominators. -/
def sensitivity (n : Int) (k : Nat) : Int :=
    Int.ofNat (2^k)*n^(2^k-1)
theorem sensitivity_zero (n : Int) : sensitivity n 0=1 := by simp [sensitivity]
theorem sensitivity_one (n : Int) : sensitivity n 1=2*n := by simp [sensitivity,Int.pow_succ]
theorem sensitivity_two (n : Int) : sensitivity n 2=2*n*n*sensitivity n 1 := by
  simp [sensitivity,Int.pow_succ];grind
theorem sensitivity_three (n : Int) : sensitivity n 3=2*n^4*sensitivity n 2 := by
  simp [sensitivity,Int.pow_succ];grind

/- Homogeneous projective reference. -/
structure Point where
  x : Int
  y : Int
  deriving DecidableEq,Repr
structure Mat where
  a : Int
  b : Int
  c : Int
  d : Int
  deriving DecidableEq,Repr
def det (m : Mat) : Int := m.a*m.d-m.b*m.c
def image (m : Mat) (p : Point) : Point := ⟨m.a*p.x+m.b*p.y,m.c*p.x+m.d*p.y⟩
def wedge (p q : Point) := p.x*q.y-p.y*q.x
def scale (s : Int) (p : Point) : Point := ⟨s*p.x,s*p.y⟩
def equalRatio (p q : Int×Int) : Prop := p.1*q.2=q.1*p.2
def crossRatio (a b c d : Point) : Int×Int := ⟨wedge a c*wedge b d,wedge a d*wedge b c⟩
theorem wedge_transform (m : Mat) (p q : Point) :
    wedge (image m p) (image m q)=det m*wedge p q := by
  cases m;cases p;cases q;simp [wedge,image,det];grind
theorem wedge_distinct_preserved (m : Mat) (p q : Point) (hm : det m≠0) (hp : wedge p q≠0) :
    wedge (image m p) (image m q)≠0 := by
  rw [wedge_transform];intro h
  exact (Int.mul_eq_zero.mp h).elim hm hp
theorem wedge_rescale (a b : Int) (p q : Point) :
    wedge (scale a p) (scale b q)=a*b*wedge p q := by
  cases p;cases q;simp [wedge,scale];grind
theorem cross_ratio_invariant (m : Mat) (a b c d : Point) :
    equalRatio (crossRatio a b c d) (crossRatio (image m a) (image m b) (image m c) (image m d)) := by
  unfold equalRatio crossRatio
  simp only [wedge_transform]
  grind
theorem cross_ratio_rescale (i j k l : Int) (a b c d : Point) :
    equalRatio (crossRatio a b c d) (crossRatio (scale i a) (scale j b) (scale k c) (scale l d)) := by
  unfold equalRatio crossRatio
  simp only [wedge_rescale]
  grind
theorem cross_ratio_admissible (m : Mat) (a b c d : Point)
    (hm : det m≠0) (h1 : wedge a d≠0) (h2 : wedge b c≠0) :
    (crossRatio (image m a) (image m b) (image m c) (image m d)).2≠0 := by
  intro h
  exact (Int.mul_eq_zero.mp h).elim (wedge_distinct_preserved m a d hm h1) (wedge_distinct_preserved m b c hm h2)
/- Cleared-denominator finite increment identity underlying f'(x)=det M/(cx+d)^2. -/
theorem mobius_increment (m : Mat) (x h : Int) :
    (m.a*(x+h)+m.b)*(m.c*x+m.d)-(m.a*x+m.b)*(m.c*(x+h)+m.d)=det m*h := by
  unfold det;grind
def correlator (p q : Point) : Int×Int := ⟨(p.y*q.y)*(p.y*q.y),wedge p q*wedge p q⟩
def derivative (m : Mat) (p : Point) : Int×Int := ⟨det m*p.y*p.y,(image m p).y*(image m p).y⟩
def ratioMul (a b : Int×Int) : Int×Int := ⟨a.1*b.1,a.2*b.2⟩
def weighted (m : Mat) (p q : Point) := ratioMul (ratioMul (correlator (image m p) (image m q)) (derivative m p)) (derivative m q)
theorem weight_one_covariance (m : Mat) (p q : Point) :
    equalRatio (correlator p q) (weighted m p q) := by
  unfold weighted equalRatio correlator ratioMul derivative
  simp only [wedge_transform]
  grind
theorem weight_admissible (m : Mat) (p q : Point) (hm : det m≠0) (hp : wedge p q≠0)
    (h1 : (image m p).y≠0) (h2 : (image m q).y≠0) : (weighted m p q).2≠0 := by
  have hz:=wedge_distinct_preserved m p q hm hp
  unfold weighted ratioMul correlator derivative
  intro h
  rcases Int.mul_eq_zero.mp h with h|h
  · rcases Int.mul_eq_zero.mp h with h|h
    · exact (Int.mul_eq_zero.mp h).elim hz hz
    · exact (Int.mul_eq_zero.mp h).elim h1 h1
  · exact (Int.mul_eq_zero.mp h).elim h2 h2
end MathKit.ScaleConformal
