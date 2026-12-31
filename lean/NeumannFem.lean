import Std
namespace MathKit.NeumannFem
def total (f : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => total f n+f n
theorem total_add (f g : Nat → Int) (n : Nat) :
    total (fun i => f i+g i) n=total f n+total g n := by
  induction n with
  | zero => rfl
  | succ n ih => simp [total,ih]; omega
theorem total_sub (f g : Nat → Int) (n : Nat) :
    total (fun i => f i-g i) n=total f n-total g n := by
  induction n with
  | zero => rfl
  | succ n ih => simp [total,ih]; omega
theorem total_scale (k : Int) (f : Nat → Int) (n : Nat) :
    total (fun i => k*f i) n=k*total f n := by
  induction n with
  | zero => simp [total]
  | succ n ih => simp [total,ih]; grind
theorem total_const (k : Int) (n : Nat) : total (fun _ => k) n=(n:Int)*k := by
  induction n with
  | zero => simp [total]
  | succ n ih => simp [total,ih]; grind
theorem total_congr (f g : Nat → Int) (n : Nat) (h : ∀ i<n, f i=g i) :
    total f n=total g n := by
  induction n with
  | zero => rfl
  | succ n ih => rw [total,total,ih (fun i hi => h i (by omega)),h n (by omega)]
def loadLeft (a b : Int) := 2*a+b
def loadRight (a b : Int) := a+2*b
theorem load_partition (a b : Int) : loadLeft a b+loadRight a b=3*(a+b) := by simp [loadLeft,loadRight]; omega
theorem load_moment_left (a b : Int) : loadLeft a b=3*a+(b-a) := by simp [loadLeft]; omega
theorem load_moment_right (a b : Int) : loadRight a b=3*a+2*(b-a) := by simp [loadRight]; omega
def prefix (B : Nat → Int) (i : Nat) : Int := -total B (i+1)
def suffix (B : Nat → Int) (n i : Nat) : Int := total B (n+1)-total B (i+1)
def W (S : Nat → Int) (i : Nat) := total S i
def meanNumer (U : Nat → Int) (n : Nat) := U 0+U n+2*total (fun i => U (i+1)) (n-1)
def gauge (S : Nat → Int) (n i : Nat) := 2*(n:Int)*W S i-meanNumer (W S) n
theorem prefix_first (B : Nat → Int) : -prefix B 0=B 0 := by simp [prefix,total]
theorem prefix_interior (B : Nat → Int) (i : Nat) : prefix B i-prefix B (i+1)=B (i+1) := by simp [prefix,total]; omega
theorem prefix_total_zero (B : Nat → Int) (n : Nat) (h : total B (n+1)=0) :
    prefix B n=0 := by simp [prefix,h]
-- Last element slope is prefix at n-1, equal to the right load for compatible NN.
theorem compatibility_last (B : Nat → Int) (n : Nat) (h : total B (n+2)=0) :
    prefix B n=B (n+1) := by simp [total] at h; simp [prefix]; omega
theorem suffix_last (B : Nat → Int) (n : Nat) : suffix B (n+1) n=B (n+1) := by simp [suffix,total]; omega
theorem suffix_interior (B : Nat → Int) (n i : Nat) :
    suffix B n i-suffix B n (i+1)=B (i+1) := by simp [suffix,total]; omega
theorem gauge_step (S : Nat → Int) (n i : Nat) :
    gauge S n (i+1)-gauge S n i=2*(n:Int)*S i := by simp [gauge,W,total]; grind
theorem gauge_mean (S : Nat → Int) (n : Nat) (hn : 0<n) :
    meanNumer (gauge S n) n=0 := by
  unfold meanNumer gauge
  rw [total_sub,total_scale,total_const]
  -- Normalize the cast of the natural predecessor.
  have hc : ((n-1 : Nat):Int)=(n:Int)-1 := by omega
  rw [hc]
  unfold meanNumer
  grind
theorem summation_by_parts (S V : Nat → Int) (n : Nat) :
    total (fun i => S i*(V (i+1)-V i)) (n+1)=
      -S 0*V 0+S n*V (n+1)+total (fun i => (S i-S (i+1))*V (i+1)) n := by
  induction n with
  | zero => simp [total]; grind
  | succ n ih => rw [total,ih,total]; grind
theorem stationary_work (S B V : Nat → Int) (n : Nat)
    (hl : (-S 0-B 0)*V 0=0)
    (hr : (S n-B (n+1))*V (n+1)=0)
    (hi : ∀ i<n, S i-S (i+1)=B (i+1)) :
    total (fun i => S i*(V (i+1)-V i)) (n+1)=total (fun i => B i*V i) (n+2) := by
  rw [summation_by_parts]
  have hc := total_congr (fun i => (S i-S (i+1))*V (i+1)) (fun i => B (i+1)*V (i+1)) n (by intro i h; rw [hi i h])
  rw [hc]
  have ht : total (fun i => B i*V i) (n+1)=B 0*V 0+total (fun i => B (i+1)*V (i+1)) n := by
    induction n with
    | zero => simp [total]
    | succ n ih => rw [total,ih,total]; grind
  rw [total,ht]
  grind
def E (N : Int) (S B U : Nat → Int) (n : Nat) :=
  N*total (fun i => S i*S i) n-total (fun i => B i*U i) (n+1)
theorem square_expansion (S T : Nat → Int) (n : Nat) :
    total (fun i => T i*T i) n-total (fun i => S i*S i) n=
      total (fun i => (T i-S i)*(T i-S i)) n+2*total (fun i => S i*(T i-S i)) n := by
  induction n with
  | zero => simp [total]
  | succ n ih => simp [total] at *; grind
theorem work_diff (B U V : Nat → Int) (n : Nat) :
    total (fun i => B i*V i) n-total (fun i => B i*U i) n=total (fun i => B i*(V i-U i)) n := by
  induction n with
  | zero => simp [total]
  | succ n ih => simp [total] at *; grind
theorem energy_gap (N : Int) (S T B U V : Nat → Int) (n : Nat)
    (hw : total (fun i => B i*(V i-U i)) (n+1)=2*N*total (fun i => S i*(T i-S i)) n) :
    E N T B V n-E N S B U n=N*total (fun i => (T i-S i)*(T i-S i)) n := by
  have hs := square_expansion S T n
  have hb := work_diff B U V (n+1)
  unfold E
  grind
theorem total_square_nonneg (S : Nat → Int) (n : Nat) : 0≤total (fun i => S i*S i) n := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    rw [total]
    have hs : 0≤S n*S n := by simpa [Int.pow_succ] using Int.sq_nonneg (S n)
    omega
theorem total_square_zero (S : Nat → Int) (n : Nat) (h : total (fun i => S i*S i) n=0) :
    ∀ i<n, S i=0 := by
  induction n with
  | zero => intro i hi; omega
  | succ n ih =>
    rw [total] at h
    have h1 := total_square_nonneg S n
    have h2 : 0≤S n*S n := by simpa [Int.pow_succ] using Int.sq_nonneg (S n)
    have h3 : total (fun i => S i*S i) n=0 := by omega
    have h4 : S n*S n=0 := by omega
    have hz : S n=0 := (Int.mul_eq_zero.mp h4).elim id id
    intro i hi
    by_cases he : i=n
    · rwa [he]
    · exact ih h3 i (by omega)
theorem constant_from_edges (V : Nat → Int) (n : Nat)
    (h : ∀ i<n, V (i+1)-V i=0) : V n=V 0 := by
  induction n with
  | zero => rfl
  | succ n ih =>
    have h1 := ih (fun i hi => h i (by omega))
    have h2 := h n (by omega)
    omega
theorem error_moment (a b : Int) :
    let c0:=2*a+b; let c1:= -6*a; let c2:=3*(a-b)
    30*c0*c0+30*c0*c1+10*(2*c0*c2+c1*c1)+15*c1*c2+6*c2*c2=6*(4*a*a+7*a*b+4*b*b) := by grind
theorem error_positive (a b : Int) : 0≤4*a*a+7*a*b+4*b*b := by
  have h1 : 0≤(a+b)*(a+b) := by simpa [Int.pow_succ] using Int.sq_nonneg (a+b)
  have h2 : 0≤a*a := by simpa [Int.pow_succ] using Int.sq_nonneg a
  have h3 : 0≤b*b := by simpa [Int.pow_succ] using Int.sq_nonneg b
  have h : 2*(4*a*a+7*a*b+4*b*b)=7*(a+b)*(a+b)+a*a+b*b := by grind
  grind
theorem cubic_end (a b : Int) : (2*a+b)-3*a+(a-b)=0 := by omega
theorem cubic_mean (a b : Int) : 6*(2*a+b)+4*(-3*a)+3*(a-b)=3*(a+b) := by omega
theorem derivative_continuity (s t a b c : Int) (h : s-t=a+4*b+c) :
    s-a-2*b=t+2*b+c := by omega
example : prefix (fun i => if i=0 then 1 else -1) 0 = -1 := by decide
example : meanNumer (fun i => if i=0 then -1 else 1) 1=0 := by decide
end MathKit.NeumannFem
