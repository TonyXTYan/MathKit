import Std

namespace MathKit.InferenceSoftmax
open Lean.Grind

/- Exact arithmetic algorithms; the floating ports use compensated
   sums. This module does not formalise exp/log rounding or probability
   spaces, only explicit rational statistics/derivatives under stated
   model moment and calculus hypotheses. -/
def total (f : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n+1 => total f n+f n

theorem total_scale (c : Rat) (f : Nat → Rat) (n : Nat) :
    total (fun i => c*f i) n=c*total f n := by
  induction n with
  | zero => simp [total]
  | succ n ih => simp [total,ih]; grind

theorem total_add (f g : Nat → Rat) (n : Nat) :
    total (fun i => f i+g i) n=total f n+total g n := by
  induction n with
  | zero => simp [total]; grind
  | succ n ih => simp [total,ih]; grind

theorem total_const (c : Rat) (n : Nat) : total (fun _ => c) n=(n:Rat)*c := by
  induction n with
  | zero => simp [total]
  | succ n ih => simp [total,ih]; grind

theorem total_congr (f g : Nat → Rat) (n : Nat) (h : ∀ i<n, f i=g i) :
    total f n=total g n := by
  induction n with
  | zero => rfl
  | succ n ih => rw [total,total,ih (fun i hi => h i (by omega)),h n (by omega)]

theorem total_nonneg (f : Nat → Rat) (n : Nat) (h : ∀ i<n, 0≤f i) :
    0≤total f n := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    rw [total]
    have h1 := ih (fun i hi => h i (by omega))
    have h2 := h n (by omega)
    grind

theorem total_mono (f g : Nat → Rat) (n : Nat) (h : ∀ i<n,f i≤g i) :
    total f n≤total g n := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    rw [total,total]
    have h1 := ih (fun i hi => h i (by omega))
    have h2 := h n (by omega)
    grind

theorem square_nonneg (x : Rat) : 0≤x*x := by
  by_cases hx : 0≤x
  · exact Rat.mul_nonneg hx hx
  · have h := Rat.mul_nonneg (show 0≤-x by grind) (show 0≤-x by grind)
    grind

def mean (x : Nat → Rat) (n : Nat) := total x n/(n:Rat)
def centered (x : Nat → Rat) (m : Rat) (n : Nat) := total (fun i => x i-m) n
def sse (x : Nat → Rat) (m : Rat) (n : Nat) := total (fun i => (x i-m)*(x i-m)) n

theorem centered_formula (x : Nat → Rat) (m : Rat) (n : Nat) :
    centered x m n=total x n-(n:Rat)*m := by
  unfold centered
  induction n with
  | zero => simp [total]; grind
  | succ n ih => simp [total,ih]; grind

theorem mean_sum (x : Nat → Rat) (n : Nat) (hn : 0<n) :
    (n:Rat)*mean x n=total x n := by
  unfold mean
  have hn' : (0:Rat)<(n:Rat) := Rat.natCast_lt_natCast.mpr hn
  grind

theorem centered_mean_zero (x : Nat → Rat) (n : Nat) (hn : 0<n) :
    centered x (mean x n) n=0 := by
  rw [centered_formula,mean_sum x n hn]
  grind

theorem sse_shift (x : Nat → Rat) (m c : Rat) (n : Nat) :
    sse x m n=sse x c n+(n:Rat)*(c-m)*(c-m)+2*(c-m)*centered x c n := by
  unfold sse centered
  induction n with
  | zero => simp [total]; grind
  | succ n ih => simp [total,ih]; grind

theorem gaussian_sse_minimum (x : Nat → Rat) (mu : Rat) (n : Nat) (hn : 0<n) :
    sse x mu n=sse x (mean x n) n+(n:Rat)*(mean x n-mu)*(mean x n-mu) := by
  rw [sse_shift x mu (mean x n) n,centered_mean_zero x n hn]
  grind

theorem gaussian_mle (x : Nat → Rat) (mu : Rat) (n : Nat) (hn : 0<n) :
    sse x (mean x n) n≤sse x mu n := by
  rw [gaussian_sse_minimum x mu n hn]
  have h := Rat.mul_nonneg (show 0≤(n:Rat) by grind) (square_nonneg (mean x n-mu))
  grind

def gaussianScore (x : Nat → Rat) (mu sigma : Rat) (n : Nat) :=
  centered x mu n/(sigma*sigma)
def gaussianFisher (sigma : Rat) (n : Nat) := (n:Rat)/(sigma*sigma)
def gaussianEstimatorVariance (sigma : Rat) (n : Nat) := sigma*sigma/(n:Rat)

theorem gaussian_score_formula (x : Nat → Rat) (mu sigma : Rat) (n : Nat) :
    gaussianScore x mu sigma n=(total x n-(n:Rat)*mu)/(sigma*sigma) := by
  unfold gaussianScore
  rw [centered_formula]

theorem gaussian_score_at_mle (x : Nat → Rat) (sigma : Rat) (n : Nat) (hn : 0<n) :
    gaussianScore x (mean x n) sigma n=0 := by
  unfold gaussianScore
  rw [centered_mean_zero x n hn]
  grind

theorem gaussian_fisher_variance (sigma : Rat) (n : Nat) (hn : 0<n) (hs : sigma≠0) :
    gaussianFisher sigma n * gaussianEstimatorVariance sigma n=1 := by
  unfold gaussianFisher gaussianEstimatorVariance
  have hn' : (0:Rat)<(n:Rat) := Rat.natCast_lt_natCast.mpr hn
  have hss : sigma*sigma≠0 := by grind
  grind

/- Under known-variance independent Gaussian observations, Var(total)
   is n sigma² and E(total)=n mu; show the exact score moments. -/
theorem gaussian_score_mean_zero (mu sigma sumExpectation : Rat) (n : Nat)
    (h : sumExpectation=(n:Rat)*mu) :
    (sumExpectation-(n:Rat)*mu)/(sigma*sigma)=0 := by rw [h]; grind

theorem gaussian_score_variance (sigma : Rat) (n : Nat) (hs : sigma≠0) :
    ((n:Rat)*(sigma*sigma))/((sigma*sigma)*(sigma*sigma))=gaussianFisher sigma n := by
  unfold gaussianFisher
  have hss : sigma*sigma≠0 := by grind
  grind

def poissonScore (countSum lambda : Rat) (n : Nat) := countSum/lambda-(n:Rat)
def poissonFisher (lambda : Rat) (n : Nat) := (n:Rat)/lambda
def poissonMLE (countSum : Rat) (n : Nat) := countSum/(n:Rat)

theorem poisson_score_formula (countSum lambda : Rat) (n : Nat) (hn : 0<n) (hl : lambda≠0) :
    poissonScore countSum lambda n=(n:Rat)*(poissonMLE countSum n-lambda)/lambda := by
  unfold poissonScore poissonMLE
  have hn' : (0:Rat)<(n:Rat) := Rat.natCast_lt_natCast.mpr hn
  grind

theorem poisson_score_at_mle (countSum : Rat) (n : Nat) (hn : 0<n) (h : countSum≠0) :
    poissonScore countSum (poissonMLE countSum n) n=0 := by
  unfold poissonScore poissonMLE
  have hn' : (0:Rat)<(n:Rat) := Rat.natCast_lt_natCast.mpr hn
  grind

theorem poisson_score_positive (countSum lambda : Rat) (n : Nat) (hn : 0<n) (hl : 0<lambda)
    (h : lambda<poissonMLE countSum n) : 0<poissonScore countSum lambda n := by
  rw [poisson_score_formula countSum lambda n hn (by grind)]
  have hn' : (0:Rat)<(n:Rat) := Rat.natCast_lt_natCast.mpr hn
  have hp := Rat.mul_lt_mul_of_pos_left (show 0<poissonMLE countSum n-lambda by grind) hn'
  have he := Rat.div_mul_cancel (a:=(n:Rat)*(poissonMLE countSum n-lambda)) (b:=lambda) (by grind)
  by_cases ht : 0<(n:Rat)*(poissonMLE countSum n-lambda)/lambda
  · exact ht
  · have hbad := Rat.mul_le_mul_of_nonneg_right (show (n:Rat)*(poissonMLE countSum n-lambda)/lambda≤0 by grind) (Rat.le_of_lt hl)
    grind

theorem poisson_score_negative (countSum lambda : Rat) (n : Nat) (hn : 0<n) (hl : 0<lambda)
    (h : poissonMLE countSum n<lambda) : poissonScore countSum lambda n<0 := by
  rw [poisson_score_formula countSum lambda n hn (by grind)]
  have hn' : (0:Rat)<(n:Rat) := Rat.natCast_lt_natCast.mpr hn
  have hp := Rat.mul_lt_mul_of_pos_left (show poissonMLE countSum n-lambda<0 by grind) hn'
  have he := Rat.div_mul_cancel (a:=(n:Rat)*(poissonMLE countSum n-lambda)) (b:=lambda) (by grind)
  by_cases ht : (n:Rat)*(poissonMLE countSum n-lambda)/lambda<0
  · exact ht
  · have hbad := Rat.mul_le_mul_of_nonneg_right (show 0≤(n:Rat)*(poissonMLE countSum n-lambda)/lambda by grind) (Rat.le_of_lt hl)
    grind

theorem poisson_score_variance (lambda : Rat) (n : Nat) (hl : lambda≠0) :
    ((n:Rat)*lambda)/(lambda*lambda)=poissonFisher lambda n := by
  unfold poissonFisher
  grind

/- Stable softmax is normalisation of positive shifted exp weights.
   The finite rational reference works directly with supplied weights. -/
def normalized (w : Nat → Rat) (n i : Nat) := w i/total w n

theorem normalized_sum (w : Nat → Rat) (n : Nat) (h : total w n≠0) :
    total (normalized w n) n=1 := by
  unfold normalized
  have he : total (fun i => w i/total w n) n=total (fun i => (1/total w n)*w i) n := by
    apply total_congr
    intro i hi
    grind
  rw [he,total_scale]
  grind

theorem normalization_shift_scale (w : Nat → Rat) (n i : Nat) (c : Rat)
    (hc : c≠0) (h : total w n≠0) :
    normalized (fun j => c*w j) n i=normalized w n i := by
  unfold normalized
  rw [total_scale]
  have h2 : c*total w n≠0 := by grind
  grind

theorem normalized_nonneg (w : Nat → Rat) (n i : Nat) (hw : 0≤w i) (h : 0<total w n) :
    0≤normalized w n i := by
  unfold normalized
  have he := Rat.div_mul_cancel (a:=w i) (b:=total w n) (by grind)
  by_cases hp : 0≤w i/total w n
  · exact hp
  · have hh := Rat.mul_lt_mul_of_pos_right (show w i/total w n<0 by grind) h
    grind

def onehot (label i : Nat) : Rat := if i=label then 1 else 0

theorem onehot_sum (label n : Nat) (h : label<n) :
    total (onehot label) n=1 := by
  induction n with
  | zero => omega
  | succ n ih =>
    rw [total]
    by_cases he : label=n
    · subst label
      have hz : total (onehot n) n=0 := by
        have h1 : total (onehot n) n=total (fun _ => 0) n := by
          apply total_congr
          intro i hi
          simp [onehot,show i≠n by omega]
        rw [h1,total_const]
        grind
      rw [hz]
      simp [onehot]
      grind
    · have hl : label<n := by omega
      rw [ih hl]
      simp [onehot,show n≠label by omega]
      grind

def logitGradient (w : Nat → Rat) (n label i : Nat) := normalized w n i-onehot label i

theorem logit_gradient_sum (w : Nat → Rat) (n label : Nat) (h : total w n≠0) (hl : label<n) :
    total (logitGradient w n label) n=0 := by
  have he : total (logitGradient w n label) n =
      total (fun i => normalized w n i+(-1)*onehot label i) n := by
    apply total_congr
    intro i hi
    unfold logitGradient
    grind
  rw [he,total_add,total_scale,normalized_sum w n h,onehot_sum label n hl]
  grind

/- Conditional derivative chain: w_i'=w_i for the chosen logit
   and zero for the rest. Derivative of log(sum w)-log(w_label)
   is p_i-onehot; logarithm and exp calculus are explicit hypotheses. -/
theorem cross_entropy_derivative (wi wl S : Rat) (same : Bool)
    (_hS : S≠0) (hl : wl≠0) (h : same=true → wi=wl) :
    wi/S-(if same then wi/wl else 0)=wi/S-(if same then 1 else 0) := by
  cases hs : same with
  | false => simp
  | true => simp [h hs]; grind

def affineRow (w x : Nat → Rat) (d : Nat) (b : Rat) := b+total (fun j => w j*x j) d
def relu (x : Rat) := if x<0 then 0 else x

theorem affine_difference (w dw x : Nat → Rat) (d : Nat) (b db : Rat) :
    affineRow (fun j => w j+dw j) x d (b+db)-affineRow w x d b =
      affineRow dw x d db := by
  unfold affineRow
  have he : total (fun j => (w j+dw j)*x j) d =
      total (fun j => w j*x j+dw j*x j) d := by
    apply total_congr
    intro j hj
    grind
  rw [he,total_add]
  grind

theorem relu_nonneg (x : Rat) : 0≤relu x := by unfold relu; split <;> grind

/- Exact covariance quadratic form bound used for the safe step.
   Since 0<=p_i<=1, Var_p(v) <= sum v_i²; this is the softmax
   Hessian bound in logit space, once derivative formula is assumed. -/
def varianceForm (p v : Nat → Rat) (n : Nat) :=
  total (fun i => p i*(v i*v i)) n - (total (fun i => p i*v i) n)^2

theorem covariance_upper (p v : Nat → Rat) (n : Nat) (hp : ∀ i<n,p i≤1) :
    varianceForm p v n≤total (fun i => v i*v i) n := by
  unfold varianceForm
  have h1 := total_mono (fun i => p i*(v i*v i)) (fun i => v i*v i) n (by
    intro i hi
    have h := Rat.mul_le_mul_of_nonneg_right (hp i hi) (square_nonneg (v i))
    grind)
  have h2 := square_nonneg (total (fun i=>p i*v i) n)
  grind

/- If L is a valid smoothness bound (mean augmented feature-norm
   square in the ports), then the stated gradient step decreases
   the loss under the exact descent-lemma hypothesis. No claim of
   floating arithmetic or training generalisation. -/
theorem safe_gradient_decrease (old next eta L g2 : Rat) (he : 0<eta) (_hL : 0<L)
    (hg : 0≤g2) (hrad : L*eta≤1)
    (h : next≤old-eta*g2+(L/2)*eta*eta*g2) :
    next≤old-(eta/2)*g2 := by
  have h1 := Rat.mul_le_mul_of_nonneg_right hrad (show 0≤eta*g2 by exact Rat.mul_nonneg (Rat.le_of_lt he) hg)
  grind

theorem total_ge_entry (w : Nat → Rat) (n i : Nat) (hi : i<n) (hw : ∀ j<n, 0≤w j) :
    w i≤total w n := by
  induction n with
  | zero => omega
  | succ n ih =>
    rw [total]
    by_cases h : i=n
    · subst i
      have hc := total_nonneg w n (fun j hj => hw j (by omega))
      grind
    · have hc := ih (by omega) (fun j hj => hw j (by omega))
      have hn := hw n (by omega)
      grind

theorem normalized_at_most_one (w : Nat → Rat) (n i : Nat) (hi : i<n)
    (hw : ∀ j<n, 0≤w j) (h : 0<total w n) : normalized w n i≤1 := by
  unfold normalized
  have hm := total_ge_entry w n i hi hw
  have he := Rat.div_mul_cancel (a:=w i) (b:=total w n) (by grind)
  by_cases ht : w i/total w n≤1
  · exact ht
  · have hh := Rat.mul_lt_mul_of_pos_right (show 1<w i/total w n by grind) h
    grind

theorem covariance_nonnegative (p v : Nat → Rat) (n : Nat)
    (hp : ∀ i<n, 0≤p i) (hs : total p n=1) : 0≤varianceForm p v n := by
  let m := total (fun i=>p i*v i) n
  have h := total_nonneg (fun i=>p i*((v i-m)*(v i-m))) n (by
    intro i hi
    exact Rat.mul_nonneg (hp i hi) (square_nonneg (v i-m)))
  have he : total (fun i=>p i*((v i-m)*(v i-m))) n =
    total (fun i=>p i*(v i*v i)) n+(-2*m)*total (fun i=>p i*v i) n+(m*m)*total p n := by
    have hx : total (fun i=>p i*((v i-m)*(v i-m))) n =
      total (fun i=>p i*(v i*v i)+(-2*m)*(p i*v i)+(m*m)*p i) n := by
      apply total_congr
      intro i hi
      grind
    rw [hx,total_add,total_add,total_scale,total_scale]
  rw [he,hs] at h
  unfold varianceForm
  change 0≤total (fun i=>p i*(v i*v i)) n-m^2
  change 0≤total (fun i=>p i*(v i*v i)) n+(-2*m)*m+m*m*1 at h
  grind

/- One-example affine-layer derivative in an arbitrary parameter direction.
   The logit derivative g is supplied by the proved conditional
   cross-entropy chain identity; this computes all actual matrix/bias
   gradient coordinates used by the ports, with Fin-shaped indexing. -/
def weightGrad (g : Nat → Rat) (x : Nat → Rat) (k j : Nat) := g k*x j
def biasGrad (g : Nat → Rat) (k : Nat) := g k

theorem sample_affine_gradient (g x : Nat → Rat) (dw : Nat → Nat → Rat) (db : Nat → Rat) (K d : Nat) :
    total (fun k=>g k*affineRow (dw k) x d (db k)) K =
    total (fun k=>biasGrad g k*db k+total (fun j=>weightGrad g x k j*dw k j) d) K := by
  apply total_congr
  intro k hk
  unfold affineRow biasGrad weightGrad
  have he : total (fun j=>g k*x j*dw k j) d =
    total (fun j=>g k*(dw k j*x j)) d := by
    apply total_congr
    intro j hj
    grind
  rw [he,total_scale]
  grind

theorem total_swap (f : Nat → Nat → Rat) (n K : Nat) :
    total (fun i=>total (f i) K) n=total (fun k=>total (fun i=>f i k) n) K := by
  induction n with
  | zero =>
    have he : total (fun k=>total (fun i=>f i k) 0) K=total (fun _=>0) K := by
      apply total_congr
      intro k hk
      rfl
    rw [he,total_const,total]
    grind
  | succ n ih =>
    rw [total,ih]
    have he : total (fun k=>total (fun i=>f i k) (n+1)) K =
        total (fun k=>total (fun i=>f i k) n+f n k) K := by
      apply total_congr
      intro k hk
      rfl
    rw [he,total_add]

def batchWeightGrad (g X : Nat → Nat → Rat) (n k j : Nat) :=
  total (fun i => g i k*X i j) n/(n:Rat)
def batchBiasGrad (g : Nat → Nat → Rat) (n k : Nat) := total (fun i=>g i k) n/(n:Rat)

theorem batch_gradient_direction (g X : Nat → Nat → Rat) (dw : Nat → Nat → Rat) (db : Nat → Rat)
    (n K d : Nat) :
    total (fun i=>total (fun k=>g i k*affineRow (dw k) (X i) d (db k)) K) n/(n:Rat) =
    total (fun k=>batchBiasGrad g n k*db k+total (fun j=>batchWeightGrad g X n k j*dw k j) d) K := by
  have he : total (fun i=>total (fun k=>g i k*affineRow (dw k) (X i) d (db k)) K) n =
      total (fun i=>total (fun k=>g i k*db k+total (fun j=>g i k*X i j*dw k j) d) K) n := by
    apply total_congr
    intro i hi
    exact sample_affine_gradient (g i) (X i) dw db K d
  rw [he,total_swap]
  have hF : total (fun k=>total (fun i=>g i k*db k+total (fun j=>g i k*X i j*dw k j) d) n) K =
      total (fun k=>db k*total (fun i=>g i k) n+total (fun j=>dw k j*total (fun i=>g i k*X i j) n) d) K := by
    apply total_congr
    intro k hk
    rw [total_add,total_swap]
    have h1 : total (fun i=>g i k*db k) n=total (fun i=>db k*g i k) n := by
      apply total_congr
      intro i hi
      grind
    rw [h1,total_scale]
    have h2 : total (fun j=>total (fun i=>g i k*X i j*dw k j) n) d =
        total (fun j=>dw k j*total (fun i=>g i k*X i j) n) d := by
      apply total_congr
      intro j hj
      have hh : total (fun i=>g i k*X i j*dw k j) n=total (fun i=>dw k j*(g i k*X i j)) n := by
        apply total_congr
        intro i hi
        grind
      rw [hh,total_scale]
    rw [h2]
  rw [hF]
  have hdiv : total (fun k=>batchBiasGrad g n k*db k+total (fun j=>batchWeightGrad g X n k j*dw k j) d) K =
      total (fun k=>(1/(n:Rat))*(db k*total (fun i=>g i k) n+total (fun j=>dw k j*total (fun i=>g i k*X i j) n) d)) K := by
    apply total_congr
    intro k hk
    unfold batchBiasGrad batchWeightGrad
    have h1 : total (fun j=>total (fun i=>g i k*X i j) n/(n:Rat)*dw k j) d =
      total (fun j=>(1/(n:Rat))*(dw k j*total (fun i=>g i k*X i j) n)) d := by
      apply total_congr
      intro j hj
      grind
    rw [h1,total_scale]
    grind
  rw [hdiv,total_scale]
  grind

theorem poisson_zero_boundary (lambda : Rat) (n : Nat) (hl : 0≤lambda) :
    -(n:Rat)*lambda≤0 := by
  have h := Rat.mul_nonneg (show 0≤(n:Rat) by grind) hl
  grind

def dot (x w : Nat → Rat) (d : Nat) := total (fun j=>x j*w j) d
def norm2 (x : Nat → Rat) (d : Nat) := dot x x d

theorem norm2_nonneg (x : Nat → Rat) (d : Nat) : 0≤norm2 x d :=
  total_nonneg _ d (fun j _hj=>square_nonneg (x j))

theorem zero_norm_entry (x : Nat → Rat) (d j : Nat) (hj : j<d)
    (h : norm2 x d=0) : x j=0 := by
  have he := total_ge_entry (fun i=>x i*x i) d j hj (fun i hi=>square_nonneg (x i))
  change x j*x j≤norm2 x d at he
  rw [h] at he
  have hn := square_nonneg (x j)
  have heq : x j*x j=0 := by grind
  by_cases hz : x j=0
  · exact hz
  · have hmul : x j*x j≠0 := by grind
    exact False.elim (hmul heq)

theorem cauchy_squared (x w : Nat → Rat) (d : Nat) :
    (dot x w d)^2≤norm2 x d*norm2 w d := by
  by_cases hz : norm2 w d=0
  · have he : dot x w d=0 := by
      unfold dot
      have h : total (fun j=>x j*w j) d=total (fun _=>0) d := by
        apply total_congr
        intro j hj
        rw [zero_norm_entry w d j hj hz]
        grind
      rw [h,total_const]
      grind
    rw [he,hz]
    grind
  · have hp : 0<norm2 w d := by have h:=norm2_nonneg w d; grind
    let c := dot x w d/norm2 w d
    have hN := norm2_nonneg (fun j=>x j-c*w j) d
    have he : norm2 (fun j=>x j-c*w j) d =
        norm2 x d+(-2*c)*dot x w d+(c*c)*norm2 w d := by
      unfold norm2 dot
      have h : total (fun j=>(x j-c*w j)*(x j-c*w j)) d =
          total (fun j=>x j*x j+(-2*c)*(x j*w j)+(c*c)*(w j*w j)) d := by
        apply total_congr
        intro j hj
        grind
      rw [h,total_add,total_add,total_scale,total_scale]
    rw [he] at hN
    have hc : c*norm2 w d=dot x w d := Rat.div_mul_cancel hz
    have hm := Rat.mul_le_mul_of_nonneg_right hN (Rat.le_of_lt hp)
    have hh : (norm2 x d+(-2*c)*dot x w d+(c*c)*norm2 w d)*norm2 w d =
        norm2 x d*norm2 w d-(dot x w d)^2 := by grind
    rw [hh] at hm
    grind

theorem affine_hessian_direction_bound (p : Nat → Rat) (X : Nat → Rat) (DW : Nat → Nat → Rat)
    (K d : Nat) (hp : ∀ i<K,p i≤1) :
    varianceForm p (fun k=>dot X (DW k) d) K≤
      norm2 X d*total (fun k=>norm2 (DW k) d) K := by
  have h1 := covariance_upper p (fun k=>dot X (DW k) d) K hp
  have h2 := total_mono (fun k=>dot X (DW k) d*dot X (DW k) d)
    (fun k=>norm2 X d*norm2 (DW k) d) K (by
      intro k hk
      have h:=cauchy_squared X (DW k) d
      grind)
  rw [total_scale] at h2
  exact Rat.le_trans h1 h2

def augment (x : Nat → Rat) (d j : Nat) := if j<d then x j else 1
theorem augmented_norm (x : Nat → Rat) (d : Nat) :
    norm2 (augment x d) (d+1)=norm2 x d+1 := by
  unfold norm2 dot
  rw [total]
  have he : total (fun j=>augment x d j*augment x d j) d=total (fun j=>x j*x j) d := by
    apply total_congr
    intro j hj
    simp [augment,hj]
  rw [he]
  simp [augment]

def batchNormSum (X : Nat → Nat → Rat) (n d : Nat) :=
  total (fun i=>1+norm2 (X i) d) n
def batchSmoothness (X : Nat → Nat → Rat) (n d : Nat) := batchNormSum X n d/(n:Rat)
def batchSafeRate (X : Nat → Nat → Rat) (n d : Nat) := (n:Rat)/batchNormSum X n d

theorem batch_norm_positive (X : Nat → Nat → Rat) (n d : Nat) (hn : 0<n) :
    0<batchNormSum X n d := by
  unfold batchNormSum
  have h := total_mono (fun _=>1) (fun i=>1+norm2 (X i) d) n (by
    intro i hi
    have h := norm2_nonneg (X i) d
    grind)
  rw [total_const] at h
  have hn' : (0:Rat)<(n:Rat) := Rat.natCast_lt_natCast.mpr hn
  grind

theorem safe_rate_identity (X : Nat → Nat → Rat) (n d : Nat) (hn : 0<n) :
    batchSmoothness X n d*batchSafeRate X n d=1 := by
  unfold batchSmoothness batchSafeRate
  have hp := batch_norm_positive X n d hn
  have hn' : (0:Rat)<(n:Rat) := Rat.natCast_lt_natCast.mpr hn
  have hne : batchNormSum X n d≠0 := by grind
  grind

theorem batch_hessian_bound (P X DW : Nat → Nat → Rat) (n K d : Nat) (hn : 0<n)
    (hp : ∀ i<n, ∀ k<K,P i k≤1) :
    (total (fun i=>varianceForm (P i) (fun k=>dot (augment (X i) d) (DW k) (d+1)) K) n)/(n:Rat) ≤
       batchSmoothness X n d*total (fun k=>norm2 (DW k) (d+1)) K := by
  let Wnorm := total (fun k=>norm2 (DW k) (d+1)) K
  have h1 := total_mono
    (fun i=>varianceForm (P i) (fun k=>dot (augment (X i) d) (DW k) (d+1)) K)
    (fun i=>Wnorm*(1+norm2 (X i) d)) n (by
      intro i hi
      have h := affine_hessian_direction_bound (P i) (augment (X i) d) DW K (d+1) (hp i hi)
      rw [augmented_norm] at h
      change varianceForm (P i) (fun k=>dot (augment (X i) d) (DW k) (d+1)) K ≤ Wnorm*(1+norm2 (X i) d)
      grind)
  rw [total_scale] at h1
  have hn' : (0:Rat)<(n:Rat) := Rat.natCast_lt_natCast.mpr hn
  have hp' : 0≤(1:Rat)/(n:Rat) := by
    have h := Rat.div_mul_cancel (a:=1) (b:=(n:Rat)) (by grind)
    by_cases hc : 0≤(1:Rat)/(n:Rat)
    · exact hc
    · have hbad := Rat.mul_lt_mul_of_pos_right (show (1:Rat)/(n:Rat)<0 by grind) hn'
      grind
  have h2 := Rat.mul_le_mul_of_nonneg_right h1 hp'
  unfold batchSmoothness batchNormSum
  change total (fun i=>varianceForm (P i) (fun k=>dot (augment (X i) d) (DW k) (d+1)) K) n/(n:Rat) ≤
    total (fun i=>1+norm2 (X i) d) n/(n:Rat)*Wnorm
  grind

theorem mean_unbiased_given_sum (mu sumExpectation : Rat) (n : Nat) (hn : 0<n)
    (h : sumExpectation=(n:Rat)*mu) : sumExpectation/(n:Rat)=mu := by
  rw [h]
  have hn' : (0:Rat)<(n:Rat) := Rat.natCast_lt_natCast.mpr hn
  grind

theorem gaussian_mean_variance_given_sum (sigma sumVariance : Rat) (n : Nat) (hn : 0<n)
    (h : sumVariance=(n:Rat)*sigma*sigma) :
    sumVariance/((n:Rat)*(n:Rat))=gaussianEstimatorVariance sigma n := by
  rw [h]
  unfold gaussianEstimatorVariance
  have hn' : (0:Rat)<(n:Rat) := Rat.natCast_lt_natCast.mpr hn
  have hpp := Rat.mul_lt_mul_of_pos_right hn' hn'
  have hnz : (n:Rat)*(n:Rat)≠0 := by grind
  grind

theorem poisson_mean_variance_given_sum (lambda sumVariance : Rat) (n : Nat) (hn : 0<n)
    (h : sumVariance=(n:Rat)*lambda) :
    sumVariance/((n:Rat)*(n:Rat))=lambda/(n:Rat) := by
  rw [h]
  have hn' : (0:Rat)<(n:Rat) := Rat.natCast_lt_natCast.mpr hn
  have hpp := Rat.mul_lt_mul_of_pos_right hn' hn'
  have hnz : (n:Rat)*(n:Rat)≠0 := by grind
  grind

theorem poisson_fisher_variance (lambda : Rat) (n : Nat) (hn : 0<n) (hl : lambda≠0) :
    poissonFisher lambda n*(lambda/(n:Rat))=1 := by
  unfold poissonFisher
  have hn' : (0:Rat)<(n:Rat) := Rat.natCast_lt_natCast.mpr hn
  grind

/- Exact reformulations of the cancellation-sensitive implementations.
   These identities are not a floating-point error bound. -/
theorem poisson_score_numerator (s lambda : Rat) (n : Nat) (hl : lambda≠0) :
    poissonScore s lambda n=(s-(n:Rat)*lambda)/lambda := by
  unfold poissonScore
  grind

def otherProbability (w : Nat → Rat) (n label : Nat) :=
  total (fun i => if i=label then 0 else normalized w n i) n

theorem target_gradient_complement (w : Nat → Rat) (n label : Nat)
    (h : total w n≠0) (hl : label<n) :
    logitGradient w n label label = -otherProbability w n label := by
  have he : total (fun i => normalized w n i) n =
      total (fun i => (if i=label then 0 else normalized w n i)
                       + normalized w n label * onehot label i) n := by
    apply total_congr
    intro i hi
    by_cases hi' : i=label
    · subst i; simp [onehot] <;> grind
    · simp [onehot,hi'] <;> grind
  rw [total_add,total_scale,onehot_sum label n hl,normalized_sum w n h] at he
  unfold logitGradient otherProbability
  simp [onehot] <;> grind

theorem anchored_weight_total (w : Nat → Rat) (n label : Nat)
    (hl : label<n) (ha : w label=1) :
    total w n = 1+total (fun i => if i=label then 0 else w i) n := by
  have he : total w n =
      total (fun i => (if i=label then 0 else w i)+onehot label i) n := by
    apply total_congr
    intro i hi
    by_cases hi' : i=label
    · subst i; simp [onehot,ha] <;> grind
    · simp [onehot,hi'] <;> grind
  rw [he,total_add,onehot_sum label n hl]
  grind

end MathKit.InferenceSoftmax
