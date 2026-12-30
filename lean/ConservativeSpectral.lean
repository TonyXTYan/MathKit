import Std

namespace MathKit.ConservativeSpectral
open Lean.Grind

/- Exact rational Rusanov stencil and finite checks. Fixed alpha and CFL
   hypotheses are stated explicitly. Not a continuum entropy convergence proof. -/
def total (f : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n+1 => total f n+f n

theorem total_sub (f g : Nat → Rat) (n : Nat) :
    total (fun i => f i-g i) n=total f n-total g n := by
  induction n with
  | zero => simp [total]; grind
  | succ n ih => simp [total,ih]; grind

theorem total_scale (a : Rat) (f : Nat → Rat) (n : Nat) :
    total (fun i => a*f i) n=a*total f n := by
  induction n with
  | zero => simp [total]
  | succ n ih => simp [total,ih]; grind

theorem total_congr (f g : Nat → Rat) (n : Nat) (h : ∀ i<n,f i=g i) :
    total f n=total g n := by
  induction n with
  | zero => rfl
  | succ n ih => rw [total,total,ih (fun i hi => h i (by omega)),h n (by omega)]

theorem total_mono (f g : Nat → Rat) (n : Nat) (h : ∀ i<n,f i≤g i) :
    total f n≤total g n := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    rw [total,total]
    have h1 := ih (fun i hi => h i (by omega))
    have h2 := h n (by omega)
    grind

def flux (alpha a b : Rat) := (a*a+b*b)/4-alpha*(b-a)/2
def update (alpha lam l c r : Rat) := c-lam*(flux alpha c r-flux alpha l c)

theorem flux_consistent (alpha u : Rat) : flux alpha u u=u*u/2 := by
  unfold flux; grind

theorem update_constant (alpha lam u : Rat) : update alpha lam u u u=u := by
  unfold update; grind

/- Runtime flux numerator uses scale s, M=alpha*s, and values a/s,b/s. -/
def fluxNumerator (M a b : Rat) := a*a+b*b-2*M*(b-a)
theorem flux_scale (M a b s : Rat) (hs : s≠0) :
    flux (M/s) (a/s) (b/s)=fluxNumerator M a b/(4*s*s) := by
  unfold flux fluxNumerator; grind

theorem update_scale (M a b c s p q : Rat) (hs : s≠0) (hq : q≠0) :
    update (M/s) (p/q) (a/s) (b/s) (c/s) =
      (4*q*s*b-p*(fluxNumerator M b c-fluxNumerator M a b))/(4*q*s*s) := by
  unfold update
  rw [flux_scale M b c s hs,flux_scale M a b s hs]
  grind

def plus (alpha x : Rat) := alpha*x+x*x/2
def minus (alpha x : Rat) := alpha*x-x*x/2

theorem update_split (alpha lam l c r : Rat) :
    update alpha lam l c r=(1-lam*alpha)*c+lam/2*plus alpha l+lam/2*minus alpha r := by
  unfold update flux plus minus; grind

theorem plus_mono (alpha x y : Rat) (hx : -alpha≤x) (hxy : x≤y) :
    plus alpha x≤plus alpha y := by
  have h := Rat.mul_nonneg (show 0≤y-x by grind) (show 0≤alpha+(x+y)/2 by grind)
  unfold plus
  grind

theorem minus_mono (alpha x y : Rat) (hy : y≤alpha) (hxy : x≤y) :
    minus alpha x≤minus alpha y := by
  have h := Rat.mul_nonneg (show 0≤y-x by grind) (show 0≤alpha-(x+y)/2 by grind)
  unfold minus
  grind

theorem update_monotone (alpha lam l c r L C R : Rat)
    (hlam : 0≤lam) (hcfl : lam*alpha≤1)
    (hlo : -alpha≤l) (hhi : R≤alpha) (hl : l≤L) (hc : c≤C) (hr : r≤R) :
    update alpha lam l c r≤update alpha lam L C R := by
  rw [update_split,update_split]
  have h1 := plus_mono alpha l L hlo hl
  have h2 := minus_mono alpha r R hhi hr
  have hl' := Rat.mul_nonneg (show 0≤lam/2 by grind) (show 0≤plus alpha L-plus alpha l by grind)
  have hr' := Rat.mul_nonneg (show 0≤lam/2 by grind) (show 0≤minus alpha R-minus alpha r by grind)
  have hc' := Rat.mul_nonneg (show 0≤1-lam*alpha by grind) (show 0≤C-c by grind)
  grind

theorem update_range (alpha lam l c r lo hi : Rat)
    (hlam : 0≤lam) (hcfl : lam*alpha≤1)
    (hlo : -alpha≤lo) (hhi : hi≤alpha)
    (h1 : lo≤l) (h2 : lo≤c) (h3 : lo≤r)
    (h4 : l≤hi) (h5 : c≤hi) (h6 : r≤hi) :
    lo≤update alpha lam l c r ∧ update alpha lam l c r≤hi := by
  have hd := update_monotone alpha lam lo lo lo l c r hlam hcfl hlo (by grind) h1 h2 h3
  have hu := update_monotone alpha lam l c r hi hi hi hlam hcfl (by grind) hhi h4 h5 h6
  rw [update_constant] at hd hu
  exact ⟨hd,hu⟩

/- n+1 periodic cells; incoming and outgoing face use the same flux. -/
def nextIndex (n i : Nat) := if i=n then 0 else i+1
def prevIndex (n i : Nat) := if i=0 then n else i-1
def edge (alpha : Rat) (u : Nat → Rat) (n i : Nat) := flux alpha (u i) (u (nextIndex n i))
def incoming (F : Nat → Rat) (n i : Nat) := if i=0 then F n else F (i-1)
def step (alpha lam : Rat) (u : Nat → Rat) (n i : Nat) :=
  u i-lam*(edge alpha u n i-incoming (edge alpha u n) n i)

theorem incoming_sum (F : Nat → Rat) (n : Nat) :
    total (incoming F n) (n+1)=total F (n+1) := by
  have he : ∀ k, total (incoming F n) (k+1)=F n+total F k := by
    intro k
    induction k with
    | zero => simp [total,incoming]; grind
    | succ k ih => rw [total,ih,total]; simp [incoming]; grind
  rw [he,total]; grind

theorem step_conservative (alpha lam : Rat) (u : Nat → Rat) (n : Nat) :
    total (step alpha lam u n) (n+1)=total u (n+1) := by
  unfold step
  rw [total_sub,total_scale,total_sub,incoming_sum]; grind

theorem step_local (alpha lam : Rat) (u : Nat → Rat) (n i : Nat) (hi : i≤n) :
    step alpha lam u n i=update alpha lam (u (prevIndex n i)) (u i) (u (nextIndex n i)) := by
  unfold step update incoming edge prevIndex nextIndex
  by_cases h : i=0
  · subst i; simp
  · have hni : i-1≠n := by omega
    have he : i-1+1=i := by omega
    simp [h,hni,he]

theorem step_monotone (alpha lam : Rat) (u v : Nat → Rat) (n i : Nat)
    (hi : i≤n) (hlam : 0≤lam) (hcfl : lam*alpha≤1)
    (hb : ∀ j≤n, -alpha≤u j ∧ v j≤alpha ∧ u j≤v j) :
    step alpha lam u n i≤step alpha lam v n i := by
  rw [step_local alpha lam u n i hi,step_local alpha lam v n i hi]
  have hp : prevIndex n i≤n := by unfold prevIndex; split <;> omega
  have hn : nextIndex n i≤n := by unfold nextIndex; split <;> omega
  exact update_monotone alpha lam _ _ _ _ _ _ hlam hcfl (hb _ hp).1 (hb _ hn).2.1
    (hb _ hp).2.2 (hb _ hi).2.2 (hb _ hn).2.2

theorem step_constant (alpha lam c : Rat) (n i : Nat) (hi : i≤n) :
    step alpha lam (fun _ => c) n i=c := by
  rw [step_local alpha lam (fun _ => c) n i hi]; exact update_constant alpha lam c

def maxi (a b : Rat) := if a≤b then b else a
def mini (a b : Rat) := if a≤b then a else b
def absolute (a : Rat) := if a<0 then -a else a
theorem max_min_abs (a b : Rat) : maxi a b-mini a b=absolute (a-b) := by
  unfold maxi mini absolute
  split <;> split <;> grind

theorem abs_between (a b l r : Rat) (hal : l≤a) (hbl : l≤b) (har : a≤r) (hbr : b≤r) :
    absolute (a-b)≤r-l := by unfold absolute; split <;> grind

/- Monotonicity + conservation => finite L1 contraction (fixed common
   alpha). Taking one input constant gives a discrete Kruzhkov entropy
   inequality, with no continuum entropy convergence implication. -/
theorem l1_contraction (alpha lam : Rat) (u v : Nat → Rat) (n : Nat)
    (hlam : 0≤lam) (hcfl : lam*alpha≤1)
    (hu : ∀ i≤n, -alpha≤u i ∧ u i≤alpha)
    (hv : ∀ i≤n, -alpha≤v i ∧ v i≤alpha) :
    total (fun i => absolute (step alpha lam u n i-step alpha lam v n i)) (n+1)
      ≤ total (fun i => absolute (u i-v i)) (n+1) := by
  let lo := fun i => mini (u i) (v i)
  let hi := fun i => maxi (u i) (v i)
  have hmono : ∀ i<n+1, absolute (step alpha lam u n i-step alpha lam v n i)≤
      step alpha lam hi n i-step alpha lam lo n i := by
    intro i hii
    have ii : i≤n := by omega
    have hloU : ∀ j≤n, -alpha≤lo j ∧ u j≤alpha ∧ lo j≤u j := by
      intro j hj; have ha:=hu j hj; have hb:=hv j hj
      dsimp [lo,mini]; split <;> grind
    have hloV : ∀ j≤n, -alpha≤lo j ∧ v j≤alpha ∧ lo j≤v j := by
      intro j hj; have ha:=hu j hj; have hb:=hv j hj
      dsimp [lo,mini]; split <;> grind
    have hUhi : ∀ j≤n, -alpha≤u j ∧ hi j≤alpha ∧ u j≤hi j := by
      intro j hj; have ha:=hu j hj; have hb:=hv j hj
      dsimp [hi,maxi]; split <;> grind
    have hVhi : ∀ j≤n, -alpha≤v j ∧ hi j≤alpha ∧ v j≤hi j := by
      intro j hj; have ha:=hu j hj; have hb:=hv j hj
      dsimp [hi,maxi]; split <;> grind
    exact abs_between _ _ _ _ (step_monotone alpha lam lo u n i ii hlam hcfl hloU)
      (step_monotone alpha lam lo v n i ii hlam hcfl hloV)
      (step_monotone alpha lam u hi n i ii hlam hcfl hUhi)
      (step_monotone alpha lam v hi n i ii hlam hcfl hVhi)
  have hsum := total_mono _ _ (n+1) hmono
  rw [total_sub,step_conservative,step_conservative,←total_sub] at hsum
  have he : total (fun i => hi i-lo i) (n+1)=total (fun i => absolute (u i-v i)) (n+1) := by
    apply total_congr; intro i _
    exact max_min_abs (u i) (v i)
  rwa [he] at hsum

theorem discrete_entropy (alpha lam : Rat) (u : Nat → Rat) (n : Nat) (k : Rat)
    (hlam : 0≤lam) (hcfl : lam*alpha≤1)
    (hu : ∀ i≤n, -alpha≤u i ∧ u i≤alpha)
    (hk : -alpha≤k ∧ k≤alpha) :
    total (fun i => absolute (step alpha lam u n i-k)) (n+1)
      ≤ total (fun i => absolute (u i-k)) (n+1) := by
  have h := l1_contraction alpha lam u (fun _ => k) n hlam hcfl hu (fun _ _ => hk)
  have he : total (fun i => absolute (step alpha lam u n i-step alpha lam (fun _ => k) n i)) (n+1) =
      total (fun i => absolute (step alpha lam u n i-k)) (n+1) := by
    apply total_congr; intro i hi
    rw [step_constant alpha lam k n i (by omega)]
  rwa [he] at h

/- Exact grid modal coefficient folding, separately for real/imag. -/
def isum (f : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => isum f n+f n

theorem isum_congr (f g : Nat → Int) (n : Nat) (h : ∀ i<n,f i=g i) :
    isum f n=isum g n := by
  induction n with
  | zero => rfl
  | succ n ih => rw [isum,isum,ih (fun i hi => h i (by omega)),h n (by omega)]

theorem isum_single (f : Nat → Int) (n j : Nat) :
    isum (fun i => if i=j then f i else 0) n=if j<n then f j else 0 := by
  induction n with
  | zero => simp [isum]
  | succ n ih =>
    rw [isum,ih]
    by_cases h : n=j
    · subst j; simp
    · by_cases h' : j<n
      · have hn : j<n+1 := by omega
        simp [h,h',hn]
      · have hn : ¬j<n+1 := by omega
        simp [h,h',hn]

def mode (K i : Nat) : Int := (i:Int)-2*(K:Int)
def fold (coeff : Int → Int) (K : Nat) (N k : Int) :=
  isum (fun i => if (mode K i-k)%N=0 then coeff (mode K i) else 0) (4*K+1)

/- If N>3K, a full product mode in [-2K,2K] and retained mode
   in [-K,K] cannot differ by a nonzero multiple of N. -/
theorem no_alias_index (K N m k : Int) (_hK : 0≤K) (hN : 3*K<N)
    (hm : -2*K≤m ∧ m≤2*K) (hk : -K≤k ∧ k≤K)
    (hmod : (m-k)%N=0) : m=k := by
  have hlo : -N<m-k := by omega
  have hhi : m-k<N := by omega
  by_cases h : 0≤m-k
  · have he := Int.emod_eq_of_lt h hhi
    omega
  · have ha : 0≤m-k+N := by omega
    have hb : m-k+N<N := by omega
    have he := Int.emod_eq_of_lt ha hb
    have hc : (m-k+N)%N=(m-k)%N := by simp
    omega

theorem padded_fold_exact (coeff : Int → Int) (K : Nat) (N k : Int)
    (hN : 3*(K:Int)<N) (hk : -(K:Int)≤k ∧ k≤(K:Int)) :
    fold coeff K N k=coeff k := by
  let j := (k+2*(K:Int)).toNat
  have hj : (j:Int)=k+2*(K:Int) := Int.toNat_of_nonneg (by omega)
  have hjb : j<4*K+1 := by omega
  have hmj : mode K j=k := by unfold mode; omega
  unfold fold
  have he : isum (fun i => if (mode K i-k)%N=0 then coeff (mode K i) else 0) (4*K+1) =
    isum (fun i => if i=j then coeff (mode K i) else 0) (4*K+1) := by
    apply isum_congr
    intro i hi
    by_cases hij : i=j
    · subst i; simp [hmj]
    · have hnot : (mode K i-k)%N≠0 := by
        intro hh
        have hr : -2*(K:Int)≤mode K i ∧ mode K i≤2*(K:Int) := by unfold mode; omega
        have eq := no_alias_index (K:Int) N (mode K i) k (by omega) hN hr hk hh
        unfold mode at eq
        exact hij (by omega)
      simp [hij,hnot]
  rw [he,isum_single,ite_eq_left hjb,hmj]

/- Complex product components used in the finite modal convolution.
   Input is zero outside [-K,K], so sum visits the 2K+1 retained modes. -/
def realProduct (ar ai br bi : Rat) := ar*br-ai*bi
def imagProduct (ar ai br bi : Rat) := ar*bi+ai*br
theorem product_commutes (a b c d : Rat) :
    realProduct a b c d=realProduct c d a b ∧ imagProduct a b c d=imagProduct c d a b := by
  unfold realProduct imagProduct; constructor <;> grind

/- Finite convolution mirrors the runtime's bounded sum over retained input
   modes, with a zero-extension for the other factor. -/
def zeroOutside (K : Nat) (f : Int → Int) (k : Int) :=
  if -(K:Int)≤k ∧ k≤(K:Int) then f k else 0
def inputMode (K i : Nat) : Int := (i:Int)-(K:Int)
def convolutionReal (K : Nat) (ar ai br bi : Int → Int) (m : Int) :=
  isum (fun i => ar (inputMode K i)*zeroOutside K br (m-inputMode K i)-
    ai (inputMode K i)*zeroOutside K bi (m-inputMode K i)) (2*K+1)
def convolutionImag (K : Nat) (ar ai br bi : Int → Int) (m : Int) :=
  isum (fun i => ar (inputMode K i)*zeroOutside K bi (m-inputMode K i)+
    ai (inputMode K i)*zeroOutside K br (m-inputMode K i)) (2*K+1)
theorem isum_zero (n : Nat) : isum (fun _ => 0) n=0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [isum,ih]
theorem convolution_support (K : Nat) (ar ai br bi : Int → Int) (m : Int)
    (hm : m < -2*(K:Int) ∨ 2*(K:Int)<m) :
    convolutionReal K ar ai br bi m=0 ∧ convolutionImag K ar ai br bi m=0 := by
  have h : ∀ i<2*K+1, ¬(-(K:Int)≤m-inputMode K i ∧ m-inputMode K i≤(K:Int)) := by
    intro i hi
    unfold inputMode
    omega
  constructor
  · unfold convolutionReal
    rw [←isum_zero (2*K+1)]
    apply isum_congr
    intro i hi
    simp [zeroOutside,h i hi]
  · unfold convolutionImag
    rw [←isum_zero (2*K+1)]
    apply isum_congr
    intro i hi
    simp [zeroOutside,h i hi]
theorem padded_convolution (K : Nat) (ar ai br bi : Int → Int) (N k : Int)
    (hN : 3*(K:Int)<N) (hk : -(K:Int)≤k ∧ k≤(K:Int)) :
    fold (convolutionReal K ar ai br bi) K N k = convolutionReal K ar ai br bi k ∧
    fold (convolutionImag K ar ai br bi) K N k = convolutionImag K ar ai br bi k := by
  exact ⟨padded_fold_exact _ K N k hN hk,padded_fold_exact _ K N k hN hk⟩
example : fold (convolutionReal 1 (fun k => if k=1 then 1 else 0) (fun _ => 0)
    (fun k => if k=1 then 1 else 0) (fun _ => 0)) 1 3 (-1)=1 := by decide

example : fold (fun m => if m=2 then 1 else 0) 1 3 (-1)=1 := by decide
example : fold (fun m => if m=2 then 1 else 0) 1 4 (-1)=0 := by decide

/- Boundary-layer stable formula algebra. z=e^{-(1-x)/epsilon},
   w=e^{-x/epsilon}; exponential existence/ODE not formalized in Rat. -/
def layerValue (z w : Rat) := z*(1-w)/(1-z*w)
theorem layer_left (z : Rat) (_hz : z≠1) : layerValue z 1=0 := by
  unfold layerValue; grind
theorem layer_right (w : Rat) (hw : w≠1) : layerValue 1 w=1 := by
  unfold layerValue; grind
theorem layer_scaled_identity (z w : Rat) (hz : z≠0) (hw : w≠0) (hp : z*w≠1) :
    layerValue z w=(1/w-1)/(1/(z*w)-1) := by
  unfold layerValue; grind

theorem layer_nonneg_bound (z w : Rat) (hz : 0≤z ∧ z≤1) (hw : 0≤w ∧ w≤1)
    (hp : z*w<1) : 0≤layerValue z w ∧ layerValue z w≤z := by
  unfold layerValue
  have h1 := Rat.mul_nonneg hz.1 (show 0≤1-w by grind)
  have h2 := Rat.mul_nonneg (show 0≤1-z by grind) hw.1
  have hd : 0<1-z*w := by grind
  have hinv : 0≤(1-z*w)⁻¹ := by have hp := Rat.inv_pos.mpr hd; grind
  have h3 : 0≤z*(1-z*w)-z*(1-w) := by
    have h := Rat.mul_nonneg hz.1 h2
    grind
  have h4 := Rat.mul_nonneg h3 hinv
  have h5 := Rat.mul_nonneg h1 hinv
  have he : (1-z*w)*(1-z*w)⁻¹=1 := by grind
  have hf : z*(1-z*w)*(1-z*w)⁻¹=z := by rw [Rat.mul_assoc,he]; simp
  constructor
  · exact h5
  · have hg : (z*(1-z*w)-z*(1-w))*(1-z*w)⁻¹=z*(1-z*w)*(1-z*w)⁻¹-z*(1-w)*(1-z*w)⁻¹ := by grind
    rw [hg,hf] at h4
    grind

def fullCells (p q n : Nat) := n*p/q
theorem full_cells_lower (p q n : Nat) : fullCells p q n*q≤n*p := by
  unfold fullCells
  exact Nat.div_mul_le_self _ _
theorem full_cells_upper (p q n : Nat) (hq : 0<q) : n*p<(fullCells p q n+1)*q := by
  unfold fullCells
  simpa only [Nat.mul_comm q (n*p/q+1)] using Nat.lt_mul_div_succ (n*p) hq

end MathKit.ConservativeSpectral
