import Std

/- Exact finite conditional-moment and OU recurrence specification.
   Coefficients are exact rational reference inputs; probability/normal/IID
   assumptions are external, no Float64 or general SDE convergence theorem. -/
namespace MathKit.OuSde
open Lean.Grind

def total (f : Nat→Rat) : Nat→Rat
  | 0=>0
  | n+1=>total f n+f n

theorem total_congr (f g : Nat→Rat) (n : Nat) (h : ∀ i,i<n→f i=g i) :
    total f n=total g n := by
  induction n with
  | zero=>rfl
  | succ n ih=>rw [total,total,ih (by intro i hi;exact h i (by omega)),h n (by omega)]

theorem total_add (f g : Nat→Rat) (n : Nat) :
    total (fun i=>f i+g i) n=total f n+total g n := by
  induction n with
  | zero=>simp [total];grind
  | succ n ih=>simp only [total,ih];grind

theorem total_scale (a : Rat) (f : Nat→Rat) (n : Nat) :
    total (fun i=>a*f i) n=a*total f n := by
  induction n with
  | zero=>simp [total]
  | succ n ih=>simp only [total,ih];grind

def E (w f : Nat→Rat) (n : Nat) : Rat := total (fun i=>w i*f i) n

theorem expect_add (w f g : Nat→Rat) (n : Nat) :
    E w (fun i=>f i+g i) n=E w f n+E w g n := by
  unfold E
  rw [←total_add]
  apply total_congr
  intro i _
  grind

theorem expect_scale (w f : Nat→Rat) (n : Nat) (a : Rat) :
    E w (fun i=>a*f i) n=a*E w f n := by
  unfold E
  rw [←total_scale]
  apply total_congr
  intro i _
  grind

theorem expect_const (w : Nat→Rat) (n : Nat) (a : Rat) (hn:total w n=1) :
    E w (fun _=>a) n=a := by
  unfold E
  have h:=total_congr (fun i=>w i*a) (fun i=>a*w i) n (by intro i _;grind)
  rw [h,total_scale,hn]
  grind

theorem expect_linear_noise (w z b : Nat→Rat) (n : Nat)
    (c s : Rat) (hz:E w z n=0) (hb:E w b n=0) :
    E w (fun i=>c*z i+s*b i) n=0 := by
  rw [expect_add,expect_scale,expect_scale,hz,hb]
  grind

theorem expect_square_noise (w z b : Nat→Rat) (n : Nat)
    (c s : Rat) (hzz:E w (fun i=>z i*z i) n=1)
    (hbb:E w (fun i=>b i*b i) n=1) (hzb:E w (fun i=>z i*b i) n=0) :
    E w (fun i=>(c*z i+s*b i)*(c*z i+s*b i)) n=c*c+s*s := by
  unfold E at *
  have h:=total_congr
    (fun i=>w i*((c*z i+s*b i)*(c*z i+s*b i)))
    (fun i=>((c*c)*(w i*(z i*z i))+(2*c*s)*(w i*(z i*b i)))+(s*s)*(w i*(b i*b i))) n
    (by intro i _;grind)
  rw [h,total_add,total_add,total_scale,total_scale,total_scale,hzz,hbb,hzb]
  grind

def dw (rt z : Rat) : Rat := rt*z
def integral (rt c s z b : Rat) : Rat := rt*(c*z+s*b)

theorem integral_conditional_mean (w z b : Nat→Rat) (n : Nat) (rt c s : Rat)
    (hz:E w z n=0) (hb:E w b n=0) :
    E w (fun i=>integral rt c s (z i) (b i)) n=0 := by
  unfold integral
  rw [expect_scale,expect_linear_noise w z b n c s hz hb]
  grind

theorem integral_variance (w z b : Nat→Rat) (n : Nat) (rt c s v : Rat)
    (hvv:v=c*c+s*s) (hzz:E w (fun i=>z i*z i) n=1)
    (hbb:E w (fun i=>b i*b i) n=1) (hzb:E w (fun i=>z i*b i) n=0) :
    E w (fun i=>integral rt c s (z i) (b i)*integral rt c s (z i) (b i)) n=rt*rt*v := by
  unfold integral E at *
  have h:=total_congr
    (fun i=>w i*((rt*(c*z i+s*b i))*(rt*(c*z i+s*b i))))
    (fun i=>(rt*rt)*(w i*((c*z i+s*b i)*(c*z i+s*b i)))) n
    (by intro i _;grind)
  rw [h,total_scale]
  change rt*rt*E w (fun i=>(c*z i+s*b i)*(c*z i+s*b i)) n=rt*rt*v
  rw [expect_square_noise w z b n c s hzz hbb hzb,hvv]

theorem integral_dw_covariance (w z b : Nat→Rat) (n : Nat) (rt c s : Rat)
    (hzz:E w (fun i=>z i*z i) n=1) (hzb:E w (fun i=>z i*b i) n=0) :
    E w (fun i=>dw rt (z i)*integral rt c s (z i) (b i)) n=rt*rt*c := by
  unfold dw integral E at *
  have h:=total_congr
    (fun i=>w i*((rt*z i)*(rt*(c*z i+s*b i))))
    (fun i=>(rt*rt*c)*(w i*(z i*z i))+(rt*rt*s)*(w i*(z i*b i))) n
    (by intro i _;grind)
  rw [h,total_add,total_scale,total_scale,hzz,hzb]
  grind

theorem residual_variance_nonneg (rt s : Rat) : 0≤(rt*s)*(rt*s) := by
  have h:0≤rt*s ∨ 0≤-(rt*s):=Rat.nonneg_total _
  rcases h with h|h
  · exact Rat.mul_nonneg h h
  · have q:=Rat.mul_nonneg h h
    grind

def ouStep (a theta sigma x i : Rat) := a*x+(1-a)*theta+sigma*i
def euler (h theta sigma x d : Rat) := x+h*(theta-x)+sigma*d

theorem compose_step (a b theta sigma x i j : Rat) :
    ouStep b theta sigma (ouStep a theta sigma x i) j =
      ouStep (a*b) theta sigma x (b*i+j) := by unfold ouStep;grind

def integralFold (a : Rat) (is : List Rat) : Rat :=
  is.foldl (fun acc i=>a*acc+i) 0

def exactFold (a theta sigma x : Rat) (is : List Rat) : Rat :=
  is.foldl (ouStep a theta sigma) x

theorem fold_integral_append (a : Rat) (is : List Rat) (i : Rat) :
    integralFold a (is++[i])=a*integralFold a is+i := by
  simp [integralFold,List.foldl_append]

theorem fold_step_append (a theta sigma x : Rat) (is : List Rat) (i : Rat) :
    exactFold a theta sigma x (is++[i])=ouStep a theta sigma (exactFold a theta sigma x is) i := by
  simp [exactFold,List.foldl_append]

theorem integral_fold_initial (a x : Rat) (is : List Rat) :
    is.foldl (fun acc i=>a*acc+i) x=a^is.length*x+integralFold a is := by
  induction is generalizing x with
  | nil => simp [integralFold];grind
  | cons i is ih =>
    simp only [List.foldl_cons,List.length_cons,integralFold] at *
    rw [ih (a*x+i),ih (a*0+i),Rat.pow_succ]
    grind

theorem block_composition (a theta sigma x : Rat) (is : List Rat) :
    exactFold a theta sigma x is=ouStep (a^is.length) theta sigma x (integralFold a is) := by
  induction is generalizing x with
  | nil => simp [exactFold,integralFold,ouStep];grind
  | cons i is ih =>
    unfold exactFold
    simp only [List.foldl_cons,List.length_cons]
    change exactFold a theta sigma (ouStep a theta sigma x i) is=
      ouStep (a^(is.length+1)) theta sigma x (integralFold a (i::is))
    rw [ih,compose_step,Rat.pow_succ]
    have h:integralFold a (i::is)=a^is.length*i+integralFold a is := by
      unfold integralFold
      simp only [List.foldl_cons]
      rw [integral_fold_initial]
      unfold integralFold
      grind
    rw [h]
    have eq:a*a^is.length=a^is.length*a:=by grind
    rw [eq]

theorem exact_step_mean (w i : Nat→Rat) (n : Nat) (a theta sigma x : Rat)
    (hn:total w n=1) (hi:E w i n=0) :
    E w (fun j=>ouStep a theta sigma x (i j)) n=a*x+(1-a)*theta := by
  unfold ouStep
  rw [expect_add,expect_const w n _ hn,expect_scale,hi]
  grind

theorem exact_step_centered_variance (w i : Nat→Rat) (n : Nat) (a theta sigma x q : Rat)
    (hi:E w (fun j=>i j*i j) n=q) :
    E w (fun j=>(ouStep a theta sigma x (i j)-(a*x+(1-a)*theta))*
      (ouStep a theta sigma x (i j)-(a*x+(1-a)*theta))) n=sigma*sigma*q := by
  unfold E at *
  have h:=total_congr
    (fun j=>w j*((ouStep a theta sigma x (i j)-(a*x+(1-a)*theta))*
      (ouStep a theta sigma x (i j)-(a*x+(1-a)*theta))))
    (fun j=>(sigma*sigma)*(w j*(i j*i j))) n (by intro j _;unfold ouStep;grind)
  rw [h,total_scale,hi]

theorem stationary_variance (a sigma q V : Rat) (h:sigma*sigma*q=(1-a*a)*V) :
    a*a*V+sigma*sigma*q=V := by rw [h];grind

theorem paired_error_algebra (a h theta sigma x d i : Rat) :
    euler h theta sigma x d-ouStep a theta sigma x i =
      (1-h-a)*(x-theta)+sigma*(d-i) := by unfold euler ouStep;grind

theorem paired_local_mean (w z b : Nat→Rat) (n : Nat) (a h theta sigma x rt c s : Rat)
    (hn:total w n=1) (hz:E w z n=0) (hb:E w b n=0) :
    E w (fun j=>euler h theta sigma x (dw rt (z j))-
      ouStep a theta sigma x (integral rt c s (z j) (b j))) n=(1-h-a)*(x-theta) := by
  let m:=(1-h-a)*(x-theta)
  have H:=total_congr
    (fun j=>w j*(euler h theta sigma x (dw rt (z j))-ouStep a theta sigma x (integral rt c s (z j) (b j))))
    (fun j=>w j*(m+(sigma*rt*(1-c))*z j+(-sigma*rt*s)*b j)) n
    (by intro j _;rw [paired_error_algebra];unfold dw integral m;grind)
  unfold E
  rw [H]
  change E w (fun j=>m+(sigma*rt*(1-c))*z j+(-sigma*rt*s)*b j) n=(1-h-a)*(x-theta)
  rw [expect_add,expect_add,expect_const w n _ hn,expect_scale,expect_scale,hz,hb]
  unfold m
  grind

theorem affine_noise_second (w z b : Nat→Rat) (n : Nat) (m c s : Rat)
    (hn:total w n=1) (hz:E w z n=0) (hb:E w b n=0)
    (hzz:E w (fun i=>z i*z i) n=1) (hbb:E w (fun i=>b i*b i) n=1)
    (hzb:E w (fun i=>z i*b i) n=0) :
    E w (fun j=>(m+c*z j+s*b j)*(m+c*z j+s*b j)) n=m*m+c*c+s*s := by
  have H:=total_congr
    (fun j=>w j*((m+c*z j+s*b j)*(m+c*z j+s*b j)))
    (fun j=>w j*(((m*m+2*m*c*z j)+2*m*s*b j)+(c*c)*(z j*z j)+(2*c*s)*(z j*b j)+(s*s)*(b j*b j))) n
    (by intro j _;grind)
  unfold E
  rw [H]
  change E w (fun j=>((m*m+2*m*c*z j)+2*m*s*b j)+(c*c)*(z j*z j)+(2*c*s)*(z j*b j)+(s*s)*(b j*b j)) n=_
  rw [expect_add,expect_add,expect_add,expect_add,expect_add,expect_const w n _ hn,
    expect_scale,expect_scale,expect_scale,expect_scale,expect_scale,hz,hb,hzz,hbb,hzb]
  grind

theorem paired_local_second (w z b : Nat→Rat) (n : Nat) (a h theta sigma x rt c s : Rat)
    (hn:total w n=1) (hz:E w z n=0) (hb:E w b n=0)
    (hzz:E w (fun i=>z i*z i) n=1) (hbb:E w (fun i=>b i*b i) n=1)
    (hzb:E w (fun i=>z i*b i) n=0) :
    let err j:=euler h theta sigma x (dw rt (z j))-
      ouStep a theta sigma x (integral rt c s (z j) (b j))
    E w (fun j=>err j*err j) n=
      ((1-h-a)*(x-theta))*((1-h-a)*(x-theta))+
      sigma*sigma*rt*rt*((1-c)*(1-c)+s*s) := by
  dsimp only
  let m:=(1-h-a)*(x-theta)
  let u:=sigma*rt*(1-c)
  let v:=-sigma*rt*s
  have H:=total_congr
    (fun j=>w j*((euler h theta sigma x (dw rt (z j))-ouStep a theta sigma x (integral rt c s (z j) (b j)))*
      (euler h theta sigma x (dw rt (z j))-ouStep a theta sigma x (integral rt c s (z j) (b j)))))
    (fun j=>w j*((m+u*z j+v*b j)*(m+u*z j+v*b j))) n
    (by intro j _;rw [paired_error_algebra];unfold dw integral m u v;grind)
  unfold E
  rw [H]
  change E w (fun j=>(m+u*z j+v*b j)*(m+u*z j+v*b j)) n=_
  rw [affine_noise_second w z b n m u v hn hz hb hzz hbb hzb]
  unfold m u v
  grind

theorem driftless_same_step (theta sigma x rt z b : Rat) :
    euler 0 theta sigma x (dw rt z)=ouStep 1 theta sigma x (integral rt 1 0 z b) := by
  unfold euler ouStep dw integral
  grind

end MathKit.OuSde
