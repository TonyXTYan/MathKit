import Std
namespace MathKit.StochasticReference
open Lean.Grind

def sumR {α : Type} (f : α→Rat) : List α→Rat
  | []=>0
  | x::xs=>f x+sumR f xs
theorem sum_append {α : Type} (f : α→Rat) (xs ys : List α) :
    sumR f (xs++ys)=sumR f xs+sumR f ys := by induction xs with
  | nil=>simp [sumR];grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_add {α : Type} (f g : α→Rat) (xs : List α) :
    sumR (fun x=>f x+g x) xs=sumR f xs+sumR g xs := by induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_sub {α : Type} (f g : α→Rat) (xs : List α) :
    sumR (fun x=>f x-g x) xs=sumR f xs-sumR g xs := by induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_scale {α : Type} (c : Rat) (f : α→Rat) (xs : List α) :
    sumR (fun x=>c*f x) xs=c*sumR f xs := by induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_congr {α : Type} (f g : α→Rat) (xs : List α) (h : ∀ x∈xs,f x=g x) :
    sumR f xs=sumR g xs := by induction xs with
  | nil=>rfl
  | cons x xs ih=>simp [sumR,h x (by simp),ih (fun y hy=>h y (by simp [hy]))]
theorem sum_nonneg {α : Type} (f : α→Rat) (xs : List α) (h : ∀ x∈xs,0≤f x) :
    0≤sumR f xs := by
  induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>
    have h1:=h x (by simp);have h2:=ih (fun y hy=>h y (by simp [hy]))
    simp [sumR];grind
theorem sum_flatmap {α β : Type} (f : β→Rat) (g : α→List β) (xs : List α) :
    sumR f (xs.flatMap g)=sumR (fun x=>sumR f (g x)) xs := by induction xs with
  | nil=>rfl
  | cons x xs ih=>simp [sumR,sum_append,ih]
theorem sum_const {α : Type} (c : Rat) (xs : List α) :
    sumR (fun _=>c) xs=(xs.length:Rat)*c := by
  induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>simp [sumR,ih];grind

theorem square_nonneg (x : Rat) : 0≤x*x := by
  by_cases h:0≤x
  · exact Rat.mul_nonneg h h
  · have hn : 0≤ -x:=by grind
    have hm:=Rat.mul_nonneg hn hn
    grind

-- Exact path reference: arbitrary starting point, left/right sums and quadratic variation.
structure Trace where
  final : Rat
  qv : Rat
  left : Rat
  right : Rat
def trace (w : Rat) : List Rat→Trace
  | []=>⟨w,0,0,0⟩
  | d::ds=>let z:=trace (w+d) ds;⟨z.final,d*d+z.qv,w*d+z.left,(w+d)*d+z.right⟩

theorem path_final (w : Rat) (ds : List Rat) : (trace w ds).final=w+sumR id ds := by
  induction ds generalizing w with
  | nil=>simp [trace,sumR] <;> grind
  | cons d ds ih=>simp [trace,ih,sumR];grind
theorem path_qv (w : Rat) (ds : List Rat) : (trace w ds).qv=sumR (fun x=>x*x) ds := by
  induction ds generalizing w with
  | nil=>rfl
  | cons d ds ih=>simp [trace,ih,sumR]
theorem ito_telescope (w : Rat) (ds : List Rat) :
    2*(trace w ds).left+(trace w ds).qv=(trace w ds).final^2-w^2 := by
  induction ds generalizing w with
  | nil=>simp [trace];grind
  | cons d ds ih=>have h:=ih (w+d);simp [trace];grind
theorem right_left (w : Rat) (ds : List Rat) :
    (trace w ds).right-(trace w ds).left=(trace w ds).qv := by
  induction ds generalizing w with
  | nil=>simp [trace];grind
  | cons d ds ih=>have h:=ih (w+d);simp [trace];grind
theorem midpoint_telescope (w : Rat) (ds : List Rat) :
    (trace w ds).left+(trace w ds).right=(trace w ds).final^2-w^2 := by
  have h:=ito_telescope w ds;have h2:=right_left w ds;grind
theorem qv_nonnegative (w : Rat) (ds : List Rat) : 0≤(trace w ds).qv := by
  rw [path_qv];exact sum_nonneg _ _ (fun x _=>square_nonneg x)

-- Coarse blocks are formed by a contiguous partition in the imperative ports.
-- Here the actual aggregate algorithm maps each block to its sum.
def coarsen (blocks : List (List Rat)) := blocks.map (sumR id)
theorem coarsen_total (blocks : List (List Rat)) :
    sumR id (coarsen blocks)=sumR id blocks.flatten := by
  induction blocks with
  | nil=>rfl
  | cons b bs ih=>simp [coarsen,sumR,sum_append,←ih]
theorem coarsen_endpoint (w : Rat) (blocks : List (List Rat)) :
    (trace w (coarsen blocks)).final=(trace w blocks.flatten).final := by rw [path_final,path_final,coarsen_total]
theorem coarsen_midpoint (w : Rat) (blocks : List (List Rat)) :
    (trace w (coarsen blocks)).left+(trace w (coarsen blocks)).right=
      (trace w blocks.flatten).left+(trace w blocks.flatten).right := by
  rw [midpoint_telescope,midpoint_telescope,coarsen_endpoint]
theorem two_increment_qv (a b : Rat) :
    (trace 0 [a+b]).qv-(trace 0 [a,b]).qv=2*a*b := by simp [trace];grind
-- QV is not monotone under arbitrary coarsening: coarsen can raise or lower it.
example : (trace 0 [2]).qv>(trace 0 [1,1]).qv := by decide +kernel
example : (trace 0 [0]).qv<(trace 0 [1,-1]).qv := by decide +kernel

-- The dyadic integer numerators are the exact Euler/Milstein factors.
def emFactor (mu sigma dt dw : Rat) := 1+mu*dt+sigma*dw
def milFactor (mu sigma dt dw : Rat) := emFactor mu sigma dt dw+sigma*sigma*(dw*dw-dt)/2
def emNum (B m s t d : Rat) := B*B+m*t+s*d
def milNum (B m s t d : Rat) := 2*B*B*emNum B m s t d+s*s*(d*d-t*B)
theorem em_dyadic (B m s t d : Rat) (h:B≠0) :
    emNum B m s t d/(B*B)=emFactor (m/B) (s/B) (t/B) (d/B) := by simp [emNum,emFactor];grind
theorem mil_dyadic (B m s t d : Rat) (h:B≠0) :
    milNum B m s t d/(2*(B*B)*(B*B))=milFactor (m/B) (s/B) (t/B) (d/B) := by
  simp [milNum,emNum,milFactor,emFactor];grind
def pathSteps (factor : Rat→Rat) (x : Rat) : List Rat→List Rat
  | []=>[x]
  | d::ds=>x::pathSteps factor (x*factor d) ds
theorem path_steps_length (factor : Rat→Rat) (x : Rat) (ds : List Rat) :
    (pathSteps factor x ds).length=ds.length+1 := by
  induction ds generalizing x with
  | nil=>rfl
  | cons d ds ih=>simp [pathSteps,ih]
theorem path_steps_initial (factor : Rat→Rat) (x : Rat) (ds : List Rat) :
    (pathSteps factor x ds).head?=some x := by cases ds <;> rfl
theorem em_mil_difference (x mu sigma dt dw : Rat) :
    x*milFactor mu sigma dt dw-x*emFactor mu sigma dt dw=x*sigma*sigma*(dw*dw-dt)/2 := by
  simp [milFactor];grind
theorem no_noise_factor (mu dt dw : Rat) : milFactor mu 0 dt dw=emFactor mu 0 dt dw := by
  simp [milFactor];grind
theorem exact_log_dyadic (B m s t w : Rat) (h:B≠0) :
    (2*B*(m*t+s*w)-s*s*t)/(2*B^3)=(m/B-(s/B)^2/2)*(t/B)+(s/B)*(w/B) := by grind

-- Moment consistency under explicit increment moment assumptions.
def expect (w : α→Rat) (v : α→Rat) (xs : List α) := sumR (fun x=>w x*v x) xs
theorem expect_add (w f g : α→Rat) (xs : List α) :
    expect w (fun x=>f x+g x) xs=expect w f xs+expect w g xs := by
  simp [expect,←sum_add];apply sum_congr;intro x _;grind
theorem expect_sub (w f g : α→Rat) (xs : List α) :
    expect w (fun x=>f x-g x) xs=expect w f xs-expect w g xs := by
  simp [expect,←sum_sub];apply sum_congr;intro x _;grind
theorem expect_scale (w f : α→Rat) (c : Rat) (xs : List α) :
    expect w (fun x=>c*f x) xs=c*expect w f xs := by
  simp [expect,←sum_scale];apply sum_congr;intro x _;grind
theorem expect_const (w : α→Rat) (c : Rat) (xs : List α) (h : sumR w xs=1) :
    expect w (fun _=>c) xs=c := by
  have he : expect w (fun _=>c) xs=c*sumR w xs:=by
    simp [expect,←sum_scale];apply sum_congr;intro x _;grind
  rw [he,h];grind
theorem em_mean (w d : α→Rat) (xs : List α) (x mu sigma dt : Rat)
    (mass : sumR w xs=1) (mean0 : expect w d xs=0) :
    expect w (fun i=>x*emFactor mu sigma dt (d i)) xs=x*(1+mu*dt) := by
  have he : (fun i=>x*emFactor mu sigma dt (d i))=(fun i=>x*(1+mu*dt)+x*sigma*d i) := by
    funext i;simp [emFactor];grind
  rw [he,expect_add,expect_const _ _ _ mass,expect_scale,mean0];grind
theorem mil_mean (w d : α→Rat) (xs : List α) (x mu sigma dt : Rat)
    (mass : sumR w xs=1) (mean0 : expect w d xs=0) (var : expect w (fun i=>d i*d i) xs=dt) :
    expect w (fun i=>x*milFactor mu sigma dt (d i)) xs=x*(1+mu*dt) := by
  have he : (fun i=>x*milFactor mu sigma dt (d i))=
      (fun i=>x*emFactor mu sigma dt (d i)+(x*sigma*sigma/2)*(d i*d i-dt)) := by
    funext i;simp [milFactor];grind
  rw [he,expect_add,em_mean w d xs x mu sigma dt mass mean0,expect_scale,expect_sub,var,expect_const _ _ _ mass];grind
theorem em_second_moment (w d : α→Rat) (xs : List α) (x mu sigma dt : Rat)
    (mass : sumR w xs=1) (mean0 : expect w d xs=0) (var : expect w (fun i=>d i*d i) xs=dt) :
    expect w (fun i=>(x*emFactor mu sigma dt (d i))^2) xs=x*x*((1+mu*dt)^2+sigma*sigma*dt) := by
  have he : (fun i=>(x*emFactor mu sigma dt (d i))^2)=
      (fun i=>x*x*(1+mu*dt)^2+(2*x*x*(1+mu*dt)*sigma)*d i+(x*x*sigma*sigma)*(d i*d i)) := by
    funext i;simp [emFactor];grind
  rw [he,expect_add,expect_add,expect_const _ _ _ mass,expect_scale,mean0,expect_scale,var];grind
theorem mil_correction_second (w d : α→Rat) (xs : List α) (x sigma dt : Rat)
    (mass : sumR w xs=1) (var : expect w (fun i=>d i*d i) xs=dt)
    (fourth : expect w (fun i=>(d i*d i)^2) xs=3*dt*dt) :
    expect w (fun i=>(x*sigma*sigma*(d i*d i-dt)/2)^2) xs=x*x*sigma^4*dt*dt/2 := by
  have he : (fun i=>(x*sigma*sigma*(d i*d i-dt)/2)^2)=
      (fun i=>(x*x*sigma^4/4)*((d i*d i)^2-(2*dt)*(d i*d i)+dt*dt)) := by
    funext i;grind
  rw [he,expect_scale,expect_add,expect_sub,fourth,expect_scale,var,expect_const _ _ _ mass];grind

theorem mil_cross_correction (w d : α→Rat) (xs : List α) (x mu sigma dt : Rat)
    (mass : sumR w xs=1) (mean0 : expect w d xs=0)
    (var : expect w (fun i=>d i*d i) xs=dt) (third : expect w (fun i=>d i*(d i*d i)) xs=0) :
    expect w (fun i=>x*emFactor mu sigma dt (d i)*(x*sigma*sigma*(d i*d i-dt)/2)) xs=0 := by
  have he : (fun i=>x*emFactor mu sigma dt (d i)*(x*sigma*sigma*(d i*d i-dt)/2))=
      (fun i=>(x*x*sigma*sigma/2)*((1+mu*dt)*(d i*d i-dt)+sigma*(d i*(d i*d i)-dt*d i))) := by
    funext i;simp [emFactor];grind
  rw [he,expect_scale,expect_add,expect_scale,expect_sub,var,expect_const _ _ _ mass,
    expect_scale,expect_sub,third,expect_scale,mean0];grind

theorem mil_second_moment (w d : α→Rat) (xs : List α) (x mu sigma dt : Rat)
    (mass : sumR w xs=1) (mean0 : expect w d xs=0)
    (var : expect w (fun i=>d i*d i) xs=dt)
    (third : expect w (fun i=>d i*(d i*d i)) xs=0)
    (fourth : expect w (fun i=>(d i*d i)^2) xs=3*dt*dt) :
    expect w (fun i=>(x*milFactor mu sigma dt (d i))^2) xs=
      x*x*((1+mu*dt)^2+sigma*sigma*dt)+x*x*sigma^4*dt*dt/2 := by
  have he : (fun i=>(x*milFactor mu sigma dt (d i))^2)=
    (fun i=>(x*emFactor mu sigma dt (d i))^2+
      2*(x*emFactor mu sigma dt (d i)*(x*sigma*sigma*(d i*d i-dt)/2))+
      (x*sigma*sigma*(d i*d i-dt)/2)^2) := by
    funext i;simp [milFactor];grind
  rw [he,expect_add,expect_add,expect_scale,em_second_moment w d xs x mu sigma dt mass mean0 var,
    mil_cross_correction w d xs x mu sigma dt mass mean0 var third,
    mil_correction_second w d xs x sigma dt mass var fourth];grind

-- Importance estimator for a supplied finite proposal and target. No PRNG assumption.
theorem importance_identity (p q f : α→Rat) (xs : List α) (h : ∀ i∈xs,q i≠0) :
    expect q (fun i=>p i/q i*f i) xs=expect p f xs := by
  apply sum_congr;intro i hi;have hn:=h i hi;grind
theorem self_normalized_constant (w : α→Rat) (xs : List α) (c : Rat) (h : sumR w xs≠0) :
    expect w (fun _=>c) xs/sumR w xs=c := by
  have he : expect w (fun _=>c) xs=c*sumR w xs := by
    simp [expect,←sum_scale];apply sum_congr;intro i _;grind
  rw [he];grind

-- Exact centered variance numerator used by the ports: n*sum z²−(sum z)².
theorem centered_sum (z : α→Rat) (xs : List α) (m : Rat) :
    sumR (fun i=>(z i-m)^2) xs=sumR (fun i=>z i*z i) xs-2*m*sumR z xs+(xs.length:Rat)*m*m := by
  have he : (fun i=>(z i-m)^2)=(fun i=>z i*z i-(2*m)*z i+m*m) := by funext i;grind
  rw [he,sum_add,sum_sub,sum_scale,sum_const];grind
theorem variance_numerator_nonnegative (z : α→Rat) (xs : List α) (n : Rat)
    (hn : n=(xs.length:Rat)) (hp:0<n) :
    0≤n*sumR (fun i=>z i*z i) xs-(sumR z xs)^2 := by
  have h:=centered_sum z xs (sumR z xs/n)
  have h1:=sum_nonneg (fun i=>(z i-sumR z xs/n)^2) xs (fun i _=>by
    have hh:=square_nonneg (z i-sumR z xs/n)
    simpa [Semiring.pow_succ] using hh)
  have h2:=Rat.mul_nonneg (Rat.le_of_lt hp) h1
  rw [←hn] at h
  calc
    0≤n*sumR (fun i=>(z i-sumR z xs/n)^2) xs:=h2
    _=n*sumR (fun i=>z i*z i) xs-(sumR z xs)^2:=by rw [h];grind
theorem variance_constant (xs : List α) (c : Rat) :
    (xs.length:Rat)*sumR (fun _=>c*c) xs-(sumR (fun _=>c) xs)^2=0 := by rw [sum_const,sum_const];grind
theorem ess_equal_weights (xs : List α) (c : Rat) (hn:(xs.length:Rat)≠0) (hc:c≠0) :
    (sumR (fun _=>c) xs)^2/sumR (fun _=>c*c) xs=(xs.length:Rat) := by rw [sum_const,sum_const];grind
theorem ess_upper (w : α→Rat) (xs : List α) (hn:0<(xs.length:Rat)) (hq:0<sumR (fun i=>w i*w i) xs) :
    (sumR w xs)^2/sumR (fun i=>w i*w i) xs≤(xs.length:Rat) := by
  have h:=variance_numerator_nonnegative w xs _ rfl hn
  apply Rat.le_of_mul_le_mul_right _ hq
  have he : (sumR w xs)^2/sumR (fun i=>w i*w i) xs*sumR (fun i=>w i*w i) xs=(sumR w xs)^2 := by
    have hn : sumR (fun i=>w i*w i) xs≠0:=by grind
    exact Field.div_mul_cancel hn
  rw [he];grind

theorem sum_square_ge_sum_squares (w : α→Rat) (xs : List α) (h : ∀ i∈xs,0≤w i) :
    sumR (fun i=>w i*w i) xs≤(sumR w xs)^2 := by
  induction xs with
  | nil=>simp [sumR];grind
  | cons x xs ih=>
    have hx:=h x (by simp)
    have ht:=sum_nonneg w xs (fun i hi=>h i (by simp [hi]))
    have hh:=Rat.mul_nonneg hx ht
    have h2:=ih (fun i hi=>h i (by simp [hi]))
    simp [sumR];grind

theorem ess_lower (w : α→Rat) (xs : List α) (h : ∀ i∈xs,0≤w i)
    (hq:0<sumR (fun i=>w i*w i) xs) :
    1≤(sumR w xs)^2/sumR (fun i=>w i*w i) xs := by
  have h1:=sum_square_ge_sum_squares w xs h
  apply Rat.le_of_mul_le_mul_right _ hq
  have he : (sumR w xs)^2/sumR (fun i=>w i*w i) xs*sumR (fun i=>w i*w i) xs=(sumR w xs)^2 :=
    Field.div_mul_cancel (by grind)
  rw [he];grind

theorem independent_cross (w f : α→Rat) (xs : List α) :
    expect w (fun i=>expect w (fun j=>f i*f j) xs) xs=(expect w f xs)^2 := by
  have he : (fun i=>expect w (fun j=>f i*f j) xs)=(fun i=>expect w f xs*f i) := by
    funext i;rw [expect_scale];grind
  rw [he,expect_scale];grind

theorem independent_two_mean_variance (m v cross : Rat) (h:cross=m*m) :
    (2*(v+m*m)+2*cross)/4-m*m=v/2 := by grind

end MathKit.StochasticReference
