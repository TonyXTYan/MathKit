import Std
/- Exact finite modular geometry, linear transform/adjoint and ridge certificates.
   No Euclidean FBP, clinical reconstruction or floating-point error claim. -/
namespace MathKit.FiniteRadon
open Lean.Grind

def sumOver (xs : List Nat) (f : Nat → Int) : Int := (xs.map f).sum

theorem sum_add (xs : List Nat) (f g : Nat → Int) :
    sumOver xs (fun i=>f i+g i)=sumOver xs f+sumOver xs g := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp only [sumOver,List.map_cons,List.sum_cons] at ih ⊢; omega

theorem sum_mul_right (xs : List Nat) (f : Nat → Int) (c : Int) :
    sumOver xs (fun i=>f i*c)=sumOver xs f*c := by
  induction xs with
  | nil => simp [sumOver]
  | cons x xs ih => simp only [sumOver,List.map_cons,List.sum_cons] at ih ⊢; grind

theorem sum_mul_left (xs : List Nat) (f : Nat → Int) (c : Int) :
    sumOver xs (fun i=>c*f i)=c*sumOver xs f := by
  induction xs with
  | nil => simp [sumOver]
  | cons x xs ih => simp only [sumOver,List.map_cons,List.sum_cons] at ih ⊢; grind

theorem sum_const (xs : List Nat) (c : Int) :
    sumOver xs (fun _=>c)=Int.ofNat xs.length*c := by
  induction xs with
  | nil => simp [sumOver]
  | cons x xs ih => simp only [sumOver,List.map_cons,List.sum_cons,List.length_cons] at ih ⊢; grind

theorem sum_congr (xs : List Nat) (f g : Nat → Int) (h : ∀ i∈xs, f i=g i) :
    sumOver xs f=sumOver xs g := by
  unfold sumOver
  congr 1
  exact List.map_congr_left h

theorem sum_swap (xs ys : List Nat) (f : Nat → Nat → Int) :
    sumOver xs (fun x=>sumOver ys (f x))=sumOver ys (fun y=>sumOver xs (fun x=>f x y)) := by
  induction xs with
  | nil =>
    change 0=sumOver ys (fun _=>0)
    rw [sum_const]
    simp
  | cons x xs ih =>
    change sumOver ys (f x)+sumOver xs (fun a=>sumOver ys (f a)) =
      sumOver ys (fun y=>f x y+sumOver xs (fun a=>f a y))
    rw [sum_add,ih]

-- General finite linear forward and adjoint over a shared incidence weight.
def forward (pixels : List Nat) (weight : Nat → Nat → Int) (f : Nat → Int) (r : Nat) : Int :=
  sumOver pixels (fun i=>weight r i*f i)
def adjoint (rays : List Nat) (weight : Nat → Nat → Int) (g : Nat → Int) (i : Nat) : Int :=
  sumOver rays (fun r=>weight r i*g r)

theorem finite_adjoint (pixels rays : List Nat) (weight : Nat → Nat → Int) (f g : Nat → Int) :
    sumOver rays (fun r=>forward pixels weight f r*g r)=
    sumOver pixels (fun i=>f i*adjoint rays weight g i) := by
  unfold forward adjoint
  calc
    _ = sumOver rays (fun r=>sumOver pixels (fun i=>(weight r i*f i)*g r)) := by
      apply sum_congr
      intro r _
      exact (sum_mul_right pixels _ _).symm
    _ = sumOver pixels (fun i=>sumOver rays (fun r=>(weight r i*f i)*g r)) := sum_swap rays pixels _
    _ = _ := by
      apply sum_congr
      intro i _
      rw [←sum_mul_left]
      apply sum_congr
      intro r _
      grind

-- Pixel index i=y*p+x. Direction p is vertical; other directions m
-- use y-m*x mod p, encoded without negative natural arithmetic.
def bin (p d i : Nat) : Nat := if d=p then i%p else (i/p+p-(d*(i%p))%p)%p
def rayForward (p d b : Nat) (f : Nat → Int) : Int :=
  sumOver (List.range (p*p)) (fun i=>if bin p d i=b then f i else 0)
def rayAdjoint (p : Nat) (directions : List Nat) (rays : Nat → Nat → Int) (i : Nat) : Int :=
  sumOver directions (fun d=>rays d (bin p d i))

def overlap (p i j : Nat) : Int :=
  sumOver (List.range (p+1)) (fun d=>if bin p d i=bin p d j then 1 else 0)

def geometryCheck (p : Nat) : Bool :=
  (List.range (p*p)).all (fun i=>(List.range (p*p)).all (fun j=>
    decide (overlap p i j=(if i=j then Int.ofNat (p+1) else 1))))

theorem geometry2 : geometryCheck 2=true := by decide
theorem geometry3 : geometryCheck 3=true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 4000000 in
theorem geometry5 : geometryCheck 5=true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 8000000 in
theorem geometry7 : geometryCheck 7=true := by decide

def supported (p : Nat) : Prop := p=2 ∨ p=3 ∨ p=5 ∨ p=7

theorem geometry_supported (p : Nat) (h:supported p) : geometryCheck p=true := by
  rcases h with h|h|h|h <;> subst p
  · exact geometry2
  · exact geometry3
  · exact geometry5
  · exact geometry7

theorem overlap_supported (p i j : Nat) (hp:supported p) (hi:i<p*p) (hj:j<p*p) :
    overlap p i j=(if i=j then Int.ofNat (p+1) else 1) := by
  have h := geometry_supported p hp
  unfold geometryCheck at h
  rw [List.all_eq_true] at h
  have h1:=h i (List.mem_range.mpr hi)
  rw [List.all_eq_true] at h1
  have h2:=h1 j (List.mem_range.mpr hj)
  exact of_decide_eq_true h2

theorem range_indicator (n i : Nat) (c : Int) :
    sumOver (List.range n) (fun j=>if j=i then c else 0)=(if i<n then c else 0) := by
  induction n with
  | zero => simp [sumOver]
  | succ n ih =>
    rw [List.range_succ]
    simp only [sumOver,List.map_append,List.sum_append,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil] at ih ⊢
    rw [ih]
    by_cases h : n=i
    · subst i; simp
    · simp only [h,ite_false,Int.add_zero]
      by_cases hi:i<n
      · have hh:i<n+1:=by omega
        simp [hi,hh]
      · have hh:¬i<n+1:=by omega
        simp [hi,hh]

-- Direct line implementation obeys the same adjoint identity for any
-- selected direction list, with each bin in range. No full-coverage
-- assumption is needed for this finite inner-product equality.
theorem ray_dot_adjoint (p : Nat) (ds : List Nat) (f : Nat → Int)
    (g : Nat → Nat → Int) (hp:0<p) :
    sumOver ds (fun d=>sumOver (List.range p) (fun b=>rayForward p d b f*g d b))=
    sumOver (List.range (p*p)) (fun i=>f i*rayAdjoint p ds g i) := by
  unfold rayForward rayAdjoint
  calc
    _ = sumOver ds (fun d=>sumOver (List.range p) (fun b=>
      sumOver (List.range (p*p)) (fun i=>(if bin p d i=b then f i else 0)*g d b))) := by
      apply sum_congr
      intro d _
      apply sum_congr
      intro b _
      exact (sum_mul_right _ _ _).symm
    _ = sumOver ds (fun d=>sumOver (List.range (p*p)) (fun i=>
      sumOver (List.range p) (fun b=>(if bin p d i=b then f i else 0)*g d b))) := by
      apply sum_congr
      intro d _
      exact sum_swap _ _ _
    _ = sumOver (List.range (p*p)) (fun i=>sumOver ds (fun d=>
      sumOver (List.range p) (fun b=>(if bin p d i=b then f i else 0)*g d b))) := sum_swap _ _ _
    _ = _ := by
      apply sum_congr
      intro i _
      rw [←sum_mul_left]
      apply sum_congr
      intro d _
      have h : sumOver (List.range p) (fun b=>(if bin p d i=b then f i else 0)*g d b)=
          sumOver (List.range p) (fun b=>if b=bin p d i then f i*g d (bin p d i) else 0) := by
        apply sum_congr
        intro b _
        by_cases hb:b=bin p d i
        · subst b; simp
        · have hn:¬bin p d i=b := Ne.symm hb; simp [hb,hn]
      rw [h,range_indicator]
      have hr : bin p d i<p := by unfold bin;split <;> exact Nat.mod_lt _ hp
      simp [hr]

def normal (p : Nat) (f : Nat → Int) (i : Nat) : Int :=
  rayAdjoint p (List.range (p+1)) (fun d b=>rayForward p d b f) i

theorem normal_overlap (p : Nat) (f : Nat → Int) (i : Nat) :
    normal p f i=sumOver (List.range (p*p)) (fun j=>overlap p j i*f j) := by
  unfold normal rayAdjoint rayForward overlap
  rw [sum_swap]
  apply sum_congr
  intro j _
  rw [←sum_mul_right]
  apply sum_congr
  intro d _
  by_cases h:bin p d j=bin p d i <;> simp [h]

-- The full supported finite normal operator is pI+J.
theorem normal_formula (p : Nat) (f : Nat → Int) (i : Nat) (hp:supported p) (hi:i<p*p) :
    normal p f i=Int.ofNat p*f i+sumOver (List.range (p*p)) f := by
  rw [normal_overlap]
  calc
    _ = sumOver (List.range (p*p)) (fun j=>(if j=i then Int.ofNat p*f i else 0)+f j) := by
      apply sum_congr
      intro j hj
      rw [overlap_supported p j i hp (List.mem_range.mp hj) hi]
      by_cases h:j=i
      · subst j; simp; grind
      · simp [h]
    _ = _ := by rw [sum_add,range_indicator];simp [hi]

-- Slice frequency residues, no floating FFT. Each p-th root coefficient
-- is grouped by phase index k*bin mod p or by the direct image phase.
def frequency (p d k : Nat) : Nat × Nat :=
  if d=p then (k,0) else ((p-(k*d)%p)%p,k)
def imagePhase (p d k i : Nat) : Nat :=
  ((frequency p d k).1*(i%p)+(frequency p d k).2*(i/p))%p
def projectionPhase (p d k i : Nat) : Nat := (k*bin p d i)%p

def sliceCheck (p : Nat) : Bool :=
  (List.range (p+1)).all (fun d=>(List.range p).all (fun k=>
    (List.range (p*p)).all (fun i=>decide (projectionPhase p d k i=imagePhase p d k i))))

theorem slice2 : sliceCheck 2=true := by decide
theorem slice3 : sliceCheck 3=true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 4000000 in
theorem slice5 : sliceCheck 5=true := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 8000000 in
theorem slice7 : sliceCheck 7=true := by decide

theorem slice_supported (p : Nat) (hp:supported p) : sliceCheck p=true := by
  rcases hp with hp|hp|hp|hp <;> subst p
  · exact slice2
  · exact slice3
  · exact slice5
  · exact slice7

theorem slice_phase_equal (p d k i : Nat) (hp:supported p) (hd:d<p+1) (hk:k<p) (hi:i<p*p) :
    projectionPhase p d k i=imagePhase p d k i := by
  have h:=slice_supported p hp
  unfold sliceCheck at h
  rw [List.all_eq_true] at h
  have h1:=h d (List.mem_range.mpr hd)
  rw [List.all_eq_true] at h1
  have h2:=h1 k (List.mem_range.mpr hk)
  rw [List.all_eq_true] at h2
  exact of_decide_eq_true (h2 i (List.mem_range.mpr hi))

theorem bin_in_range (p d i : Nat) (hp:0<p) : bin p d i<p := by
  unfold bin
  split <;> exact Nat.mod_lt _ hp

def projectionBucket (p d k h : Nat) (f : Nat → Int) : Int :=
  sumOver (List.range p) (fun b=>if (k*b)%p=h then rayForward p d b f else 0)
def imageBucket (p d k h : Nat) (f : Nat → Int) : Int :=
  sumOver (List.range (p*p)) (fun i=>if imagePhase p d k i=h then f i else 0)

theorem finite_slice (p d k h : Nat) (f : Nat → Int) (hp:supported p) (hd:d<p+1) (hk:k<p) :
    projectionBucket p d k h f=imageBucket p d k h f := by
  unfold projectionBucket imageBucket rayForward
  have hpos:0<p := by rcases hp with hp|hp|hp|hp <;> omega
  calc
    _ = sumOver (List.range p) (fun b=>sumOver (List.range (p*p)) (fun i=>
        if bin p d i=b then (if (k*b)%p=h then f i else 0) else 0)) := by
      apply sum_congr
      intro b _
      by_cases hb:(k*b)%p=h
      · simp [hb]
      · simp only [hb,ite_false,ite_self]
        rw [sum_const]
        simp
    _ = sumOver (List.range (p*p)) (fun i=>sumOver (List.range p) (fun b=>
        if bin p d i=b then (if (k*b)%p=h then f i else 0) else 0)) := sum_swap _ _ _
    _ = _ := by
      apply sum_congr
      intro i hi
      have hi':i<p*p:=List.mem_range.mp hi
      have he : sumOver (List.range p) (fun b=>if bin p d i=b then (if (k*b)%p=h then f i else 0) else 0)=
          sumOver (List.range p) (fun b=>if b=bin p d i then (if projectionPhase p d k i=h then f i else 0) else 0) := by
        apply sum_congr
        intro b _
        by_cases hb:b=bin p d i
        · subst b; simp [projectionPhase] <;> rfl
        · have hn:¬bin p d i=b := Ne.symm hb; simp [hb,hn]
      rw [he,range_indicator]
      simp [bin_in_range p d i hpos,slice_phase_equal p d k i hp hd hk hi']

-- Ridge solver over finite exact numerators. N is the number of pixels,
-- a=p+lambda, T=sum of actual backprojection.
def reconstructionNumerator (a N T b : Int) : Int := (a+N)*b-T
def reconstructionDenominator (a N : Int) : Int := a*(a+N)

theorem reconstruction_sum (xs : List Nat) (b : Nat → Int) (a : Int) :
    let N:=Int.ofNat xs.length
    let T:=sumOver xs b
    sumOver xs (fun i=>reconstructionNumerator a N T (b i))=a*T := by
  dsimp only [reconstructionNumerator]
  have hh : sumOver xs (fun i=>(a+Int.ofNat xs.length)*b i-sumOver xs b)=
      sumOver xs (fun i=>(a+Int.ofNat xs.length)*b i+ -(sumOver xs b)) := by
    apply sum_congr;intro i _;omega
  rw [hh,sum_add,sum_mul_left,sum_const]
  grind

theorem reconstruction_normal_certificate (xs : List Nat) (b : Nat → Int) (a : Int) (i : Nat) :
    let N:=Int.ofNat xs.length
    let T:=sumOver xs b
    let num:=fun j=>reconstructionNumerator a N T (b j)
    a*num i+sumOver xs num=reconstructionDenominator a N*b i := by
  dsimp only
  rw [reconstruction_sum]
  simp only [reconstructionNumerator,reconstructionDenominator]
  grind

theorem denominator_positive (a N : Int) (ha:0<a) (hN:0≤N) :
    0<reconstructionDenominator a N := by
  unfold reconstructionDenominator
  exact Int.mul_pos ha (by omega)

-- Exact noiseless inversion: the sum of the normal image is
-- (p+N) times the original total; substitution into the ridge=0
-- formula yields the original image numerator.
theorem normal_total (p : Nat) (f : Nat → Int) (hp:supported p) :
    sumOver (List.range (p*p)) (normal p f)=
      (Int.ofNat p+Int.ofNat (p*p))*sumOver (List.range (p*p)) f := by
  have h : sumOver (List.range (p*p)) (normal p f)=
    sumOver (List.range (p*p)) (fun i=>Int.ofNat p*f i+sumOver (List.range (p*p)) f) := by
    apply sum_congr
    intro i hi
    exact normal_formula p f i hp (List.mem_range.mp hi)
  rw [h,sum_add,sum_mul_left,sum_const,List.length_range]
  grind

theorem noiseless_exact_reconstruction (p i : Nat) (f : Nat → Int) (hp:supported p) (hi:i<p*p) :
    reconstructionNumerator (Int.ofNat p) (Int.ofNat (p*p))
      (sumOver (List.range (p*p)) (normal p f)) (normal p f i)=
      reconstructionDenominator (Int.ofNat p) (Int.ofNat (p*p))*f i := by
  rw [normal_total p f hp,normal_formula p f i hp hi]
  simp only [reconstructionNumerator,reconstructionDenominator]
  grind

-- Consistent regularised data: separate exact mean-zero and constant
-- components through the closed numerator identity. Division gives the
-- shrink factors p/(p+lambda) and (p+N)/(p+lambda+N).
theorem ridge_consistent_numerator (p i : Nat) (lambda : Int) (f : Nat → Int)
    (hp:supported p) (hi:i<p*p) :
    reconstructionNumerator (Int.ofNat p+lambda) (Int.ofNat (p*p))
      (sumOver (List.range (p*p)) (normal p f)) (normal p f i)=
      Int.ofNat p*(Int.ofNat p+lambda+Int.ofNat (p*p))*f i+
      lambda*sumOver (List.range (p*p)) f := by
  rw [normal_total p f hp,normal_formula p f i hp hi]
  simp only [reconstructionNumerator]
  grind

theorem ridge_homogeneous_unique (xs : List Nat) (x : Nat → Int) (a : Int)
    (ha : 0<a) (h : ∀ i∈xs, a*x i+sumOver xs x=0) (i : Nat) (hi:i∈xs) :
    x i=0 := by
  have hs : sumOver xs (fun j=>a*x j+sumOver xs x)=sumOver xs (fun _=>0) := by
    apply sum_congr
    exact h
  rw [sum_add,sum_mul_left,sum_const,sum_const] at hs
  have hprod : (a+Int.ofNat xs.length)*sumOver xs x=0 := by grind
  have hn : 0≤Int.ofNat xs.length := Int.natCast_nonneg _
  have hpos : 0<a+Int.ofNat xs.length := by omega
  have hz : sumOver xs x=0 := by
    rcases Int.mul_eq_zero.mp hprod with hzero|hzero
    · omega
    · exact hzero
  have hx:=h i hi
  rw [hz,Int.add_zero] at hx
  rcases Int.mul_eq_zero.mp hx with hzero|hzero
  · omega
  · exact hzero

-- Noise bound in a full grid: q=p+1 selected rays, p^2-1 unselected.
-- With each error |e|≤delta the selected sum S is bounded by q*delta,
-- the unselected sum U by (p^2-1)*delta. The unregularised inverse
-- error numerator (p*S-U) has the following exact two-sided bound.
theorem noise_numerator_bound (p delta S U : Int) (hp:0<p) (_hd:0≤delta)
    (hS: -(p+1)*delta≤S ∧ S≤(p+1)*delta)
    (hU: -(p*p-1)*delta≤U ∧ U≤(p*p-1)*delta) :
    -(2*p-1)*(p+1)*delta≤p*S-U ∧ p*S-U≤(2*p-1)*(p+1)*delta := by
  have h1:=Int.mul_le_mul_of_nonneg_left hS.1 (show 0≤p by omega)
  have h2:=Int.mul_le_mul_of_nonneg_left hS.2 (show 0≤p by omega)
  grind

def diskSquaredNumerator (r u : Int) : Int :=
  if r≤u then 0 else 4*(r-u)*(r+u)

theorem disk_chord_squared (r u : Int) (h: u<r) :
    diskSquaredNumerator r u=4*(r*r-u*u) := by
  simp [diskSquaredNumerator,show ¬r≤u by omega]
  grind

theorem disk_tangent_zero (r : Int) : diskSquaredNumerator r r=0 := by simp [diskSquaredNumerator]

end MathKit.FiniteRadon
