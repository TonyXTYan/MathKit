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
def loadPrefix (B : Nat → Int) (i : Nat) : Int := -total B (i+1)
def suffix (B : Nat → Int) (n i : Nat) : Int := total B (n+1)-total B (i+1)
def W (S : Nat → Int) (i : Nat) := total S i
def meanNumer (U : Nat → Int) (n : Nat) := U 0+U n+2*total (fun i => U (i+1)) (n-1)
def gauge (S : Nat → Int) (n i : Nat) := 2*(n:Int)*W S i-meanNumer (W S) n
theorem prefix_first (B : Nat → Int) : -loadPrefix B 0=B 0 := by simp [loadPrefix,total]
theorem prefix_interior (B : Nat → Int) (i : Nat) : loadPrefix B i-loadPrefix B (i+1)=B (i+1) := by simp [loadPrefix,total]; omega
theorem prefix_total_zero (B : Nat → Int) (n : Nat) (h : total B (n+1)=0) :
    loadPrefix B n=0 := by simp [loadPrefix,h]
-- Last element slope is loadPrefix at n-1, equal to the right load for compatible NN.
theorem compatibility_last (B : Nat → Int) (n : Nat) (h : total B (n+2)=0) :
    loadPrefix B n=B (n+1) := by
  change total B (n+1)+B (n+1)=0 at h
  unfold loadPrefix
  omega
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
theorem total_shift (F : Nat → Int) (n : Nat) :
    total F (n+1)=F 0+total (fun i => F (i+1)) n := by
  induction n with
  | zero => simp [total]
  | succ n ih => rw [total,ih,total]; omega
theorem stationary_work (S B V : Nat → Int) (n : Nat)
    (hl : (-S 0-B 0)*V 0=0)
    (hr : (S n-B (n+1))*V (n+1)=0)
    (hi : ∀ i<n, S i-S (i+1)=B (i+1)) :
    total (fun i => S i*(V (i+1)-V i)) (n+1)=total (fun i => B i*V i) (n+2) := by
  rw [summation_by_parts]
  have hc := total_congr (fun i => (S i-S (i+1))*V (i+1)) (fun i => B (i+1)*V (i+1)) n (by intro i h; rw [hi i h])
  rw [hc]
  have ht := total_shift (fun i => B i*V i) n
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
theorem energy_gap_from_stationarity (N : Int) (S T B U V : Nat → Int) (n : Nat)
    (hl : (-S 0-B 0)*(V 0-U 0)=0)
    (hr : (S n-B (n+1))*(V (n+1)-U (n+1))=0)
    (hi : ∀ i<n, S i-S (i+1)=B (i+1))
    (hd : ∀ i<n+1, (V (i+1)-U (i+1))-(V i-U i)=2*N*(T i-S i)) :
    E N T B V (n+1)-E N S B U (n+1)=N*total (fun i => (T i-S i)*(T i-S i)) (n+1) := by
  apply energy_gap
  have hw := stationary_work S B (fun i => V i-U i) n hl hr hi
  have hc := total_congr (fun i => S i*((V (i+1)-U (i+1))-(V i-U i))) (fun i => (2*N)*(S i*(T i-S i))) (n+1) (by intro i h; rw [hd i h]; grind)
  rw [total_scale] at hc
  rw [←hw, hc]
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
theorem edge_nullspace (V : Nat → Int) (n : Nat)
    (h : total (fun i => (V (i+1)-V i)*(V (i+1)-V i)) n=0) :
    ∀ j≤n, V j=V 0 := by
  have hz := total_square_zero (fun i => V (i+1)-V i) n h
  intro j hj
  exact constant_from_edges V j (fun i hi => hz i (by omega))
theorem anchored_nullspace_zero (V : Nat → Int) (n : Nat)
    (h : total (fun i => (V (i+1)-V i)*(V (i+1)-V i)) n=0)
    (ha : V 0=0 ∨ V n=0) : ∀ j≤n, V j=0 := by
  have hc := edge_nullspace V n h
  have h0 : V 0=0 := by
    rcases ha with h0 | hn
    · exact h0
    · have h1 := hc n (Nat.le_refl n)
      omega
  intro j hj
  rw [hc j hj,h0]
theorem mean_zero_nullspace_zero (V : Nat → Int) (n : Nat) (hn : 0<n)
    (h : total (fun i => (V (i+1)-V i)*(V (i+1)-V i)) n=0)
    (hm : meanNumer V n=0) : ∀ j≤n, V j=0 := by
  have hc := edge_nullspace V n h
  have ht := total_congr (fun i => V (i+1)) (fun _ => V 0) (n-1) (by intro i hi; exact hc (i+1) (by omega))
  rw [total_const] at ht
  unfold meanNumer at hm
  rw [hc n (Nat.le_refl n), ht] at hm
  have hs : ((n-1 : Nat):Int)=(n:Int)-1 := by omega
  rw [hs] at hm
  have hz : (2*(n:Int))*V 0=0 := by grind
  have hpos : 0<2*(n:Int) := by omega
  have hv : V 0=0 := (Int.mul_eq_zero.mp hz).resolve_left (by omega)
  intro j hj
  rw [hc j hj,hv]
theorem variation_nonnegative (N : Int) (S T : Nat → Int) (n : Nat) (hN : 0≤N) :
    0≤N*total (fun i => (T i-S i)*(T i-S i)) n :=
  Int.mul_nonneg hN (total_square_nonneg (fun i => T i-S i) n)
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
example : loadPrefix (fun i => if i=0 then 1 else -1) 0 = -1 := by decide
example : meanNumer (fun i => if i=0 then -1 else 1) 1=0 := by decide
end MathKit.NeumannFem
