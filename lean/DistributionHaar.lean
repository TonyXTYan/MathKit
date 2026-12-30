import Std
open Lean.Grind
namespace MathKit.DistributionHaar

def total (f : Nat → Rat) : Nat → Rat
  | 0=>0
  | k+1=>total f k+f k

theorem total_add (f g : Nat → Rat) (n : Nat) :
    total (fun j=>f j+g j) n=total f n+total g n := by
  induction n with
  | zero=>simp [total] <;> grind
  | succ n ih=>simp only [total];rw [ih];grind

theorem total_scale (f : Nat → Rat) (a : Rat) (n : Nat) :
    total (fun j=>a*f j) n=a*total f n := by
  induction n with
  | zero=>simp [total] <;> grind
  | succ n ih=>simp only [total];rw [ih];grind

-- Ascending polynomial coefficients. Zero-extension defines the exact evaluation.
def coefficient (p : List Rat) (j : Nat) : Rat := p[j]?.getD 0
def polyEval (p : List Rat) (x : Rat) : Rat := total (fun j=>coefficient p j*x^j) p.length
def derivative (p : List Rat) : List Rat :=
  (List.range (p.length-1)).map (fun (j : Nat)=>((j:Rat)+1)*coefficient p (j+1))
def iterateDerivative (p : List Rat) : Nat → List Rat
  | 0=>p
  | n+1=>derivative (iterateDerivative p n)

theorem derivative_length (p : List Rat) :
    (derivative p).length=p.length-1 := by simp [derivative]

def deltaPair (p : List Rat) (a : Rat) (k : Nat) : Rat :=
    (-1)^k*polyEval (iterateDerivative p k) a

-- Actual derivative sign convention: delta^(k+1)(p)=-delta^k(p').
theorem derivative_commute (p : List Rat) (k : Nat) :
    iterateDerivative (derivative p) k=iterateDerivative p (k+1) := by
  induction k with
  | zero=>rfl
  | succ k ih=>simp [iterateDerivative,ih]

theorem delta_differentiation (p : List Rat) (a : Rat) (k : Nat) :
    deltaPair p a (k+1)= -deltaPair (derivative p) a k := by
  unfold deltaPair
  rw [derivative_commute]
  grind

-- Pascal algorithm, used in the finite symmetric box moment sum.
def choose : Nat → Nat → Nat
  | 0,0=>1
  | 0,_+1=>0
  | _+1,0=>1
  | n+1,k+1=>choose n k+choose n (k+1)
def evenMoment (h : Rat) (k : Nat) : Rat := if k%2=0 then h^k/((k:Rat)+1) else 0
def boxMoment (x h : Rat) (j : Nat) : Rat :=
    total (fun k=>(choose j k:Rat)*x^(j-k)*evenMoment h k) (j+1)
def boxEval (p : List Rat) (x h : Rat) : Rat :=
    total (fun j=>coefficient p j*boxMoment x h j) p.length
def boxPair (p : List Rat) (x h : Rat) (k : Nat) : Rat :=
    (-1)^k*boxEval (iterateDerivative p k) x h

theorem box_differentiation (p : List Rat) (x h : Rat) (k : Nat) :
    boxPair p x h (k+1) = -boxPair (derivative p) x h k := by
  unfold boxPair;rw [derivative_commute];grind

theorem moment0 (x h : Rat) : boxMoment x h 0=1 := by simp [boxMoment,total,choose,evenMoment];grind
theorem moment1 (x h : Rat) : boxMoment x h 1=x := by simp [boxMoment,total,choose,evenMoment];grind
theorem moment2 (x h : Rat) : boxMoment x h 2=x^2+h^2/3 := by simp [boxMoment,total,choose,evenMoment];grind
theorem moment3 (x h : Rat) : boxMoment x h 3=x^3+x*h^2 := by simp [boxMoment,total,choose,evenMoment];grind
theorem moment4 (x h : Rat) : boxMoment x h 4=x^4+2*x^2*h^2+h^4/5 := by simp [boxMoment,total,choose,evenMoment];grind
theorem moment5 (x h : Rat) : boxMoment x h 5=x^5+10*x^3*h^2/3+x*h^4 := by simp [boxMoment,total,choose,evenMoment];grind
theorem moment6 (x h : Rat) : boxMoment x h 6=x^6+5*x^4*h^2+3*x^2*h^4+h^6/7 := by simp [boxMoment,total,choose,evenMoment];grind

-- For every supported monomial, the error contains h² exactly.
def remainder (x h : Rat) : Nat → Rat
  | 0=>0
  | 1=>0
  | 2=>1/3
  | 3=>x
  | 4=>2*x^2+h^2/5
  | 5=>10*x^3/3+x*h^2
  | 6=>5*x^4+3*x^2*h^2+h^4/7
  | _=>0
theorem monomial_error_factor (x h : Rat) (n : Nat) (hn : n≤6) :
    boxMoment x h n-x^n=h*h*remainder x h n := by
  have hn' : n=0∨n=1∨n=2∨n=3∨n=4∨n=5∨n=6 := by omega
  rcases hn' with rfl|rfl|rfl|rfl|rfl|rfl|rfl <;>
    simp [moment0,moment1,moment2,moment3,moment4,moment5,moment6,remainder] <;> grind

theorem total_congr (f g : Nat → Rat) (n : Nat) (h : ∀ j,j<n→f j=g j) :
    total f n=total g n := by
  induction n with
  | zero=>rfl
  | succ n ih=>simp only [total];rw [ih (fun j hj=>h j (by omega)),h n (by omega)]

theorem box_polynomial_error_factor (p : List Rat) (x h : Rat) (hp : p.length≤7) :
    boxEval p x h-polyEval p x =
    h*h*total (fun j=>coefficient p j*remainder x h j) p.length := by
  unfold boxEval polyEval
  have h1 := total_add (fun j=>coefficient p j*x^j) (fun j=>coefficient p j*(boxMoment x h j-x^j)) p.length
  have h2 := total_congr (fun j=>coefficient p j*boxMoment x h j)
      (fun j=>coefficient p j*x^j+coefficient p j*(boxMoment x h j-x^j)) p.length
      (fun j _=>by grind)
  rw [h2,h1,←total_scale]
  have h3:=total_congr (fun j=>coefficient p j*(boxMoment x h j-x^j))
    (fun j=>h*h*(coefficient p j*remainder x h j)) p.length
    (fun j hj=>by rw [monomial_error_factor x h j (by omega)];grind)
  rw [h3];grind

-- Certificate of the exact implemented bound; proven sound by exact arithmetic.
def secondBound (p : List Rat) : Rat :=
    total (fun j=>if j≥2 then (coefficient p j).abs*(j:Rat)*((j:Rat)-1)*5^(j-2) else 0) p.length
def rateCheck (p : List Rat) (x h : Rat) : Bool :=
    decide ((boxEval p x h-polyEval p x).abs≤h*h*secondBound p/6)
theorem rate_check_sound (p : List Rat) (x h : Rat) :
    rateCheck p x h=true ↔ (boxEval p x h-polyEval p x).abs≤h*h*secondBound p/6 := by simp [rateCheck]

theorem weak_jump_boundary (left right pL pA pR : Rat) :
    -(left*(pA-pL)+right*(pR-pA))=(right-left)*pA+(left*pL-right*pR) := by grind
theorem weak_jump_vanishing_boundary (left right pA : Rat) :
    -(left*pA+right*(-pA))=(right-left)*pA := by grind

-- Finite Haar pair algorithm. Stage is unnormalized (sum,difference).
def splitPairs : List Rat → List Rat × List Rat
  | a::b::rest=>let (s,d):=splitPairs rest; ((a+b)::s,(a-b)::d)
  | _=>([],[])
def mergePairs : List Rat → List Rat → List Rat
  | s::ss,d::ds=>(s+d)/2::(s-d)/2::mergePairs ss ds
  | _,_=>[]
theorem pair_inverse (a b : Rat) :
    (a+b+(a-b))/2=a ∧ (a+b-(a-b))/2=b := by grind
theorem pair_energy (a b : Rat) : (a+b)^2+(a-b)^2=2*(a^2+b^2) := by grind

theorem split_length (xs : List Rat) (m : Nat) (h : xs.length=2*m) :
    (splitPairs xs).1.length=m ∧ (splitPairs xs).2.length=m := by
  induction m generalizing xs with
  | zero=>have hz : xs=[] := List.length_eq_zero_iff.mp (by omega);subst xs;simp [splitPairs]
  | succ m ih=>
    cases xs with
    | nil=>simp at h
    | cons a xs=>
      cases xs with
      | nil=>simp at h;omega
      | cons b rest=>
        have hrest : rest.length=2*m := by simp at h;omega
        have hr:=ih rest hrest
        cases hs:splitPairs rest with
        | mk s d => simp [hs] at hr;simp [splitPairs,hs,hr.1,hr.2]

theorem merge_split (xs : List Rat) (m : Nat) (h : xs.length=2*m) :
    mergePairs (splitPairs xs).1 (splitPairs xs).2=xs := by
  induction m generalizing xs with
  | zero=>have hz : xs=[] := List.length_eq_zero_iff.mp (by omega);subst xs;rfl
  | succ m ih=>
    cases xs with
    | nil=>simp at h
    | cons a xs=>
      cases xs with
      | nil=>simp at h;omega
      | cons b rest=>
        have hrest : rest.length=2*m := by simp at h;omega
        have hr:=ih rest hrest
        cases hs:splitPairs rest with
        | mk s d => simp [hs] at hr;simp [splitPairs,hs,mergePairs,pair_inverse,hr]

def squares : List Rat → Rat
  | []=>0
  | a::as=>a^2+squares as

theorem split_energy (xs : List Rat) (m : Nat) (h : xs.length=2*m) :
    squares (splitPairs xs).1+squares (splitPairs xs).2=2*squares xs := by
  induction m generalizing xs with
  | zero=>have hz : xs=[] := List.length_eq_zero_iff.mp (by omega);subst xs;simp [splitPairs,squares];grind
  | succ m ih=>
    cases xs with
    | nil=>simp at h
    | cons a xs=>
      cases xs with
      | nil=>simp at h;omega
      | cons b rest=>
        have hrest : rest.length=2*m := by simp at h;omega
        have he:=ih rest hrest
        cases hs:splitPairs rest with
        | mk s d => simp [hs] at he;simp [splitPairs,hs,squares];grind

structure Pack where
  root : List Rat
  levels : List (List Rat)

def analyze : Nat → List Rat → Pack
  | 0,xs=>⟨xs,[]⟩
  | k+1,xs=>let (s,d):=splitPairs xs;let q:=analyze k s;⟨q.root,q.levels++[d]⟩

def decode : List Rat → List (List Rat) → List Rat
  | p,[]=>p
  | p,d::ds=>decode (mergePairs p d) ds

theorem decode_append (p : List Rat) (ls : List (List Rat)) (d : List Rat) :
    decode p (ls++[d])=mergePairs (decode p ls) d := by
  induction ls generalizing p with
  | nil=>rfl
  | cons l ls ih=>simp [decode,ih]

theorem analyze_depth (k : Nat) (xs : List Rat) : (analyze k xs).levels.length=k := by
  induction k generalizing xs with
  | zero=>rfl
  | succ k ih=>simp [analyze,ih]

theorem analyze_reconstruct (k : Nat) (xs : List Rat) (h : xs.length=2^k) :
    decode (analyze k xs).root (analyze k xs).levels=xs := by
  induction k generalizing xs with
  | zero=>rfl
  | succ k ih=>
    have h2 : xs.length=2*2^k := by rw [h,Nat.pow_succ,Nat.mul_comm]
    have hl := (split_length xs (2^k) h2).1
    have hr := ih (splitPairs xs).1 hl
    simp [analyze,decode_append,hr,merge_split xs (2^k) h2]

def weightedLevels (weight : Rat) : List (List Rat) → Rat
  | []=>0
  | l::ls=>weight*squares l+weightedLevels (2*weight) ls

def packedEnergy (p : Pack) : Rat := squares p.root+weightedLevels 1 p.levels

theorem weighted_append (w : Rat) (ls : List (List Rat)) (d : List Rat) :
    weightedLevels w (ls++[d])=weightedLevels w ls+w*2^ls.length*squares d := by
  induction ls generalizing w with
  | nil=>simp [weightedLevels];grind
  | cons l ls ih=>simp [weightedLevels,ih];grind

theorem analyze_parseval (k : Nat) (xs : List Rat) (h : xs.length=2^k) :
    packedEnergy (analyze k xs)=2^k*squares xs := by
  induction k generalizing xs with
  | zero=>simp [packedEnergy,analyze,weightedLevels];grind
  | succ k ih=>
    have h2 : xs.length=2*2^k := by rw [h,Nat.pow_succ,Nat.mul_comm]
    have hl := (split_length xs (2^k) h2).1
    have he := split_energy xs (2^k) h2
    have hi := ih (splitPairs xs).1 hl
    unfold packedEnergy at *
    simp [analyze,weighted_append,analyze_depth]
    grind


theorem abs_bound (x r : Rat) : x.abs≤r ↔ -r≤x ∧ x≤r := by
  by_cases hx : 0≤x
  · rw [Rat.abs_of_nonneg hx];grind
  · have h : x≤0 := by grind
    rw [Rat.abs_of_nonpos h];grind

theorem abs_mul (x y : Rat) : (x*y).abs=x.abs*y.abs := by
  by_cases hx : 0≤x <;> by_cases hy : 0≤y
  · rw [Rat.abs_of_nonneg hx,Rat.abs_of_nonneg hy,Rat.abs_of_nonneg (Rat.mul_nonneg hx hy)]
  · have hy' : y≤0 := by grind
    have h := Rat.mul_nonneg hx (show 0≤-y by grind)
    rw [Rat.abs_of_nonneg hx,Rat.abs_of_nonpos hy',Rat.abs_of_nonpos (show x*y≤0 by grind)]
    grind
  · have hx' : x≤0 := by grind
    have h := Rat.mul_nonneg (show 0≤-x by grind) hy
    rw [Rat.abs_of_nonpos hx',Rat.abs_of_nonneg hy,Rat.abs_of_nonpos (show x*y≤0 by grind)]
    grind
  · have hx' : x≤0 := by grind
    have hy' : y≤0 := by grind
    have h := Rat.mul_nonneg (show 0≤-x by grind) (show 0≤-y by grind)
    rw [Rat.abs_of_nonpos hx',Rat.abs_of_nonpos hy',Rat.abs_of_nonneg (show 0≤x*y by grind)]
    grind

theorem abs_add_bound (x y : Rat) : (x+y).abs≤x.abs+y.abs := by
  have a := (abs_bound x x.abs).mp (by grind : x.abs≤x.abs)
  have b := (abs_bound y y.abs).mp (by grind : y.abs≤y.abs)
  apply (abs_bound _ _).mpr
  grind

theorem abs_pow (x : Rat) (n : Nat) : (x^n).abs=x.abs^n := by
  induction n with
  | zero=>simp;decide
  | succ k ih=>rw [Semiring.pow_succ,Semiring.pow_succ,abs_mul,ih]

theorem nonneg_pow (x : Rat) (n : Nat) (hx : 0≤x) : 0≤x^n := by
  induction n with
  | zero=>simp <;> grind
  | succ k ih=>rw [Semiring.pow_succ];exact Rat.mul_nonneg ih hx
theorem pow_le_pow (x y : Rat) (n : Nat) (hx : 0≤x) (hxy : x≤y) : x^n≤y^n := by
  induction n with
  | zero=>simp <;> grind
  | succ k ih=>
    rw [Semiring.pow_succ,Semiring.pow_succ]
    have h1 := Rat.mul_le_mul_of_nonneg_right ih hx
    have hy : 0≤y := by grind
    have h2 := Rat.mul_le_mul_of_nonneg_left hxy (nonneg_pow y k hy)
    grind

def monomialBound (j : Nat) : Rat := if j≥2 then (j:Rat)*((j:Rat)-1)*5^(j-2)/6 else 0
theorem remainder_bound (x h : Rat) (j : Nat) (hj : j≤6)
    (hx : x.abs≤4) (hh : h.abs≤1) :
    (remainder x h j).abs≤monomialBound j := by
  have x2 : (x^2).abs≤16 := by rw [abs_pow];have hx2:=pow_le_pow x.abs 4 2 Rat.abs_nonneg hx;grind
  have x3 : (x^3).abs≤64 := by rw [abs_pow];have hx3:=pow_le_pow x.abs 4 3 Rat.abs_nonneg hx;grind
  have x4 : (x^4).abs≤256 := by rw [abs_pow];have hx4:=pow_le_pow x.abs 4 4 Rat.abs_nonneg hx;grind
  have h2 : (h^2).abs≤1 := by rw [abs_pow];have hh2:=pow_le_pow h.abs 1 2 Rat.abs_nonneg hh;grind
  have h4 : (h^4).abs≤1 := by rw [abs_pow];have hh4:=pow_le_pow h.abs 1 4 Rat.abs_nonneg hh;grind
  have hxh : (x*h^2).abs≤4 := by
    rw [abs_mul]
    have h1:=Rat.mul_le_mul_of_nonneg_right hx (Rat.abs_nonneg (x:=h^2))
    have h2':=Rat.mul_le_mul_of_nonneg_left h2 (by decide : (0:Rat)≤4)
    grind
  have hx2h : (x^2*h^2).abs≤16 := by
    rw [abs_mul]
    have h1:=Rat.mul_le_mul_of_nonneg_right x2 (Rat.abs_nonneg (x:=h^2))
    have h2':=Rat.mul_le_mul_of_nonneg_left h2 (by decide : (0:Rat)≤16)
    grind
  have hs : j=0∨j=1∨j=2∨j=3∨j=4∨j=5∨j=6 := by omega
  rcases hs with rfl|rfl|rfl|rfl|rfl|rfl|rfl
  · simp [remainder,monomialBound] <;> grind
  · simp [remainder,monomialBound] <;> grind
  · simp [remainder,monomialBound]
    decide +kernel
  · simp [remainder,monomialBound] <;> grind
  · simp [remainder,monomialBound]
    have a:=abs_add_bound (2*x^2) (h^2/5)
    rw [abs_mul,Rat.abs_of_nonneg (by decide : (0:Rat)≤2)] at a
    have b : (h^2/5).abs=(h^2).abs/5 := by rw [Rat.div_def,abs_mul,Rat.abs_of_nonneg (by decide +kernel : (0:Rat)≤(5:Rat)⁻¹)];rfl
    rw [b] at a
    grind
  · simp [remainder,monomialBound]
    have a:=abs_add_bound (10*x^3/3) (x*h^2)
    have b : (10*x^3/3).abs=10*(x^3).abs/3 := by rw [Rat.div_def,abs_mul,abs_mul,Rat.abs_of_nonneg (by decide : (0:Rat)≤10),Rat.abs_of_nonneg (by decide +kernel : (0:Rat)≤(3:Rat)⁻¹)];rfl
    rw [b] at a
    grind
  · simp [remainder,monomialBound]
    have a:=abs_add_bound (5*x^4+3*x^2*h^2) (h^4/7)
    have b:=abs_add_bound (5*x^4) (3*x^2*h^2)
    have b1 : (5*x^4).abs=5*(x^4).abs := by rw [abs_mul,Rat.abs_of_nonneg (by decide : (0:Rat)≤5)]
    have b2 : (3*x^2*h^2).abs=3*(x^2*h^2).abs := by rw [show 3*x^2*h^2=3*(x^2*h^2) by grind,abs_mul,Rat.abs_of_nonneg (by decide : (0:Rat)≤3)]
    have b3 : (h^4/7).abs=(h^4).abs/7 := by rw [Rat.div_def,abs_mul,Rat.abs_of_nonneg (by decide +kernel : (0:Rat)≤(7:Rat)⁻¹)];rfl
    rw [b1,b2] at b;rw [b3] at a
    grind

theorem abs_total_bound (f g : Nat → Rat) (n : Nat) (h : ∀ j,j<n→(f j).abs≤g j) :
    (total f n).abs≤total g n := by
  induction n with
  | zero=>simp [total] <;> grind
  | succ n ih=>
    have h1:=ih (fun j hj=>h j (by omega))
    have h2:=h n (by omega)
    simp only [total]
    have h3:=abs_add_bound (total f n) (f n)
    grind

theorem exact_box_rate (p : List Rat) (x h : Rat) (hp : p.length≤7)
    (hx : x.abs≤4) (hh : h.abs≤1) :
    (boxEval p x h-polyEval p x).abs≤h*h*secondBound p/6 := by
  rw [box_polynomial_error_factor p x h hp,abs_mul]
  have hsq : 0≤h*h := by
    by_cases hh0 : 0≤h
    · exact Rat.mul_nonneg hh0 hh0
    · have h1:=Rat.mul_nonneg (show 0≤-h by grind) (show 0≤-h by grind)
      grind
  rw [Rat.abs_of_nonneg hsq]
  have hb:=abs_total_bound (fun j=>coefficient p j*remainder x h j)
      (fun j=>(coefficient p j).abs*monomialBound j) p.length
      (fun j hj=>by
        rw [abs_mul]
        exact Rat.mul_le_mul_of_nonneg_left (remainder_bound x h j (by omega) hx hh) Rat.abs_nonneg)
  have heq : total (fun j=>(coefficient p j).abs*monomialBound j) p.length=secondBound p/6 := by
    unfold secondBound
    rw [Rat.div_def,show total (fun j => if j ≥ 2 then (coefficient p j).abs * (j:Rat) * ((j:Rat)-1) * 5^(j-2) else 0) p.length * (6:Rat)⁻¹ =
        (6:Rat)⁻¹ * total (fun j => if j ≥ 2 then (coefficient p j).abs * (j:Rat) * ((j:Rat)-1) * 5^(j-2) else 0) p.length by grind,←total_scale]
    apply total_congr
    intro j hj
    unfold monomialBound
    by_cases h:j≥2 <;> simp [h] <;> grind
  rw [heq] at hb
  have hm:=Rat.mul_le_mul_of_nonneg_left hb hsq
  grind


-- Match integer scaled reconstruction step: factor doubles at each level.
def scaleList (k : Rat) (xs : List Rat) : List Rat := xs.map (fun x=>k*x)
def mergeScaled (k : Rat) : List Rat → List Rat → List Rat
  | s::ss,d::ds=>(s+k*d)::(s-k*d)::mergeScaled k ss ds
  | _,_=>[]

theorem merge_scaled_correct (k : Rat) (s d : List Rat) :
    mergeScaled k (scaleList k s) d=scaleList (2*k) (mergePairs s d) := by
  induction s generalizing d with
  | nil=>cases d <;> rfl
  | cons x xs ih=>
    cases d with
    | nil=>rfl
    | cons y ys=>
      have ht:=ih ys
      simp [scaleList] at ht
      simp [mergeScaled,scaleList,mergePairs,ht,show (2*k*((x+y)/2))=k*x+k*y by grind,show (2*k*((x-y)/2))=k*x-k*y by grind]

def scaledDecode (k : Rat) : List Rat → List (List Rat) → List Rat
  | p,[]=>p
  | p,d::ds=>scaledDecode (2*k) (mergeScaled k p d) ds

theorem scaled_decode_correct (k : Rat) (p : List Rat) (ls : List (List Rat)) :
    scaledDecode k (scaleList k p) ls=scaleList (k*2^ls.length) (decode p ls) := by
  induction ls generalizing p k with
  | nil=>simp [scaledDecode,decode,scaleList] <;> grind
  | cons d ds ih=>
    simp only [scaledDecode,decode,merge_scaled_correct,ih,List.length_cons]
    rw [show 2*k*2^ds.length=k*2^(ds.length+1) by grind]

theorem merge_length (s d : List Rat) (h : s.length=d.length) :
    (mergePairs s d).length=2*s.length := by
  induction s generalizing d with
  | nil=>cases d with | nil=>rfl | cons y ys=>simp at h
  | cons x xs ih=>
    cases d with
    | nil=>simp at h
    | cons y ys=>simp [mergePairs,ih ys (by simp at h;exact h)];omega

theorem merge_energy (s d : List Rat) (h : s.length=d.length) :
    2*squares (mergePairs s d)=squares s+squares d := by
  induction s generalizing d with
  | nil=>cases d with | nil=>simp [mergePairs,squares];grind | cons y ys=>simp at h
  | cons x xs ih=>
    cases d with
    | nil=>simp at h
    | cons y ys=>
      have ht:=ih ys (by simp at h;exact h)
      simp [mergePairs,squares]
      grind

def ValidLevels (n : Nat) : List (List Rat) → Prop
  | []=>True
  | d::ds=>d.length=n∧ValidLevels (2*n) ds

theorem weighted_scale (a w : Rat) (ls : List (List Rat)) :
    weightedLevels (a*w) ls=a*weightedLevels w ls := by
  induction ls generalizing w with
  | nil=>simp [weightedLevels] <;> grind
  | cons d ds ih=>
    simp only [weightedLevels]
    rw [show 2*(a*w)=a*(2*w) by grind,ih]
    grind

-- Parseval applies even to arbitrary well-shaped coefficient inputs, not just original integer samples.
theorem decode_energy (p : List Rat) (ls : List (List Rat)) (h : ValidLevels p.length ls) :
    2^ls.length*squares (decode p ls)=squares p+weightedLevels 1 ls := by
  induction ls generalizing p with
  | nil=>simp [decode,weightedLevels];grind
  | cons d ds ih=>
    have hl : d.length=p.length := h.1
    have hm : (mergePairs p d).length=2*p.length := merge_length p d hl.symm
    have hv : ValidLevels (mergePairs p d).length ds := by rw [hm];exact h.2
    have hi := ih (mergePairs p d) hv
    have he := merge_energy p d hl.symm
    simp [decode,weightedLevels]
    have hw:=weighted_scale 2 1 ds
    simp at hw
    rw [hw]
    grind

def keep (support : Nat) (threshold c : Rat) : Rat :=
    if c*c<threshold*threshold*(support:Rat) then 0 else c

theorem threshold_coefficient_energy (support : Nat) (threshold c : Rat) :
    c*c=keep support threshold c*keep support threshold c+
      (c-keep support threshold c)*(c-keep support threshold c) := by
  unfold keep
  split <;> grind

def pruneLevels (support : Nat) (threshold : Rat) : List (List Rat) → List (List Rat)
  | []=>[]
  | d::ds=>d.map (keep support threshold)::pruneLevels (support/2) threshold ds

def lossLevels (support : Nat) (threshold : Rat) : List (List Rat) → List (List Rat)
  | []=>[]
  | d::ds=>d.map (fun c=>c-keep support threshold c)::lossLevels (support/2) threshold ds

theorem threshold_level_energy (support : Nat) (threshold : Rat) (xs : List Rat) :
    squares xs=squares (xs.map (keep support threshold))+squares (xs.map (fun c=>c-keep support threshold c)) := by
  induction xs with
  | nil=>simp [squares];grind
  | cons x xs ih=>
    have h:=threshold_coefficient_energy support threshold x
    simp [squares]
    grind

theorem threshold_levels_energy (support : Nat) (threshold weight : Rat) (ls : List (List Rat)) :
    weightedLevels weight ls=weightedLevels weight (pruneLevels support threshold ls)+
      weightedLevels weight (lossLevels support threshold ls) := by
  induction ls generalizing support weight with
  | nil=>simp [weightedLevels,pruneLevels,lossLevels];grind
  | cons d ds ih=>
    have h:=threshold_level_energy support threshold d
    have ht:=ih (support/2) (2*weight)
    simp only [weightedLevels,pruneLevels,lossLevels]
    grind

theorem prune_valid (support n : Nat) (threshold : Rat) (ls : List (List Rat))
    (h : ValidLevels n ls) : ValidLevels n (pruneLevels support threshold ls) := by
  induction ls generalizing support n with
  | nil=>trivial
  | cons d ds ih=>exact ⟨by simpa [pruneLevels] using h.1,ih (support/2) (2*n) h.2⟩

theorem loss_valid (support n : Nat) (threshold : Rat) (ls : List (List Rat))
    (h : ValidLevels n ls) : ValidLevels n (lossLevels support threshold ls) := by
  induction ls generalizing support n with
  | nil=>trivial
  | cons d ds ih=>exact ⟨by simpa [lossLevels] using h.1,ih (support/2) (2*n) h.2⟩

theorem loss_depth (support : Nat) (threshold : Rat) (ls : List (List Rat)) :
    (lossLevels support threshold ls).length=ls.length := by
  induction ls generalizing support with
  | nil=>rfl
  | cons d ds ih=>simp [lossLevels,ih]

theorem prune_depth (support : Nat) (threshold : Rat) (ls : List (List Rat)) :
    (pruneLevels support threshold ls).length=ls.length := by
  induction ls generalizing support with
  | nil=>rfl
  | cons d ds ih=>simp [pruneLevels,ih]

def subtract (a b : List Rat) := List.zipWith (·-·) a b
def subtractLevels (a b : List (List Rat)) := List.zipWith subtract a b

theorem subtract_length (a b : List Rat) (h : a.length=b.length) :
    (subtract a b).length=a.length := by simp [subtract,h]

theorem merge_subtract (a b c d : List Rat)
    (h1 : a.length=b.length) (h2 : a.length=c.length) (h3 : a.length=d.length) :
    subtract (mergePairs a b) (mergePairs c d)=mergePairs (subtract a c) (subtract b d) := by
  induction a generalizing b c d with
  | nil=>
    have hb : b=[] := List.length_eq_zero_iff.mp (by simp at h1;omega)
    have hc : c=[] := List.length_eq_zero_iff.mp (by simp at h2;omega)
    have hd : d=[] := List.length_eq_zero_iff.mp (by simp at h3;omega)
    subst b;subst c;subst d;rfl
  | cons x xs ih=>
    cases b with
    | nil=>simp at h1
    | cons y ys=>
      cases c with
      | nil=>simp at h2
      | cons z zs=>
        cases d with
        | nil=>simp at h3
        | cons w ws=>
          have h1' : xs.length=ys.length := by simp at h1;exact h1
          have h2' : xs.length=zs.length := by simp at h2;exact h2
          have h3' : xs.length=ws.length := by simp at h3;exact h3
          have h:=ih ys zs ws h1' h2' h3'
          simp [subtract,mergePairs] at *
          constructor
          · grind
          · constructor <;> grind

theorem decode_subtract (p q : List Rat) (ls rs : List (List Rat))
    (h0 : p.length=q.length) (h1 : ValidLevels p.length ls)
    (h2 : ValidLevels q.length rs) (h3 : ls.length=rs.length) :
    subtract (decode p ls) (decode q rs)=decode (subtract p q) (subtractLevels ls rs) := by
  induction ls generalizing p q rs with
  | nil=>
    have hr : rs=[] := List.length_eq_zero_iff.mp (by simp at h3;omega)
    subst rs;rfl
  | cons d ds ih=>
    cases rs with
    | nil=>simp at h3
    | cons e es=>
      have hd : d.length=p.length := h1.1
      have he : e.length=q.length := h2.1
      have hp:=merge_length p d hd.symm
      have hq:=merge_length q e he.symm
      have hl : (mergePairs p d).length=(mergePairs q e).length := by rw [hp,hq,h0]
      have h1':ValidLevels (mergePairs p d).length ds := by rw [hp];exact h1.2
      have h2':ValidLevels (mergePairs q e).length es := by rw [hq];exact h2.2
      have h3':ds.length=es.length := by simp at h3;exact h3
      simp [decode,subtractLevels,←merge_subtract p d q e hd.symm h0 (by omega)]
      exact ih (mergePairs p d) (mergePairs q e) es hl h1' h2' h3'

theorem subtract_prune (support : Nat) (threshold : Rat) (xs : List Rat) :
    subtract xs (xs.map (keep support threshold))=xs.map (fun c=>c-keep support threshold c) := by
  induction xs with
  | nil=>rfl
  | cons x xs ih=>simp [subtract] at *;exact ih

theorem subtract_prune_levels (support : Nat) (threshold : Rat) (ls : List (List Rat)) :
    subtractLevels ls (pruneLevels support threshold ls)=lossLevels support threshold ls := by
  induction ls generalizing support with
  | nil=>rfl
  | cons d ds ih=>
    have ht:=ih (support/2)
    simp [subtractLevels] at ht
    simp [subtractLevels,pruneLevels,lossLevels,subtract_prune,ht]

theorem root_subtract_self (p : List Rat) : subtract p p=p.map (fun _=>0) := by
  induction p with
  | nil=>rfl
  | cons x xs ih=>simp [subtract] at *;grind

theorem zero_squares (p : List Rat) : squares (p.map (fun _=>0))=0 := by
  induction p with
  | nil=>rfl
  | cons x xs ih=>simp [squares,ih];grind

-- Actual reconstruction error from discarded details equals exact discarded energy / n
-- when n is 2^depth (root of length one).
theorem threshold_reconstruction_error (support : Nat) (threshold : Rat) (p : List Rat)
    (ls : List (List Rat)) (h : ValidLevels p.length ls) :
    2^ls.length*squares (subtract (decode p ls) (decode p (pruneLevels support threshold ls))) =
      weightedLevels 1 (lossLevels support threshold ls) := by
  rw [decode_subtract p p ls (pruneLevels support threshold ls) rfl h (prune_valid support p.length threshold ls h) (by rw [prune_depth])]
  rw [subtract_prune_levels,root_subtract_self]
  have hv : ValidLevels (p.map (fun _=>(0:Rat))).length (lossLevels support threshold ls) := by
    simp;exact loss_valid support p.length threshold ls h
  have he := decode_energy (p.map (fun _=>0)) (lossLevels support threshold ls) hv
  rw [loss_depth,zero_squares] at he
  grind


theorem derivative_iterate_length (p : List Rat) (k : Nat) :
    (iterateDerivative p k).length≤p.length := by
  induction k with
  | zero=>simp [iterateDerivative]
  | succ k ih=>simp [iterateDerivative,derivative_length];omega

theorem sign_abs (k : Nat) : ((-1:Rat)^k).abs=1 := by
  rw [abs_pow]
  have h : (-1:Rat).abs=1 := by decide
  rw [h]
  induction k with
  | zero=>rfl
  | succ k ih=>rw [Semiring.pow_succ,ih];grind

theorem derivative_box_rate (p : List Rat) (x h : Rat) (k : Nat) (hp : p.length≤7)
    (hx : x.abs≤4) (hh : h.abs≤1) :
    (boxPair p x h k-deltaPair p x k).abs≤h*h*secondBound (iterateDerivative p k)/6 := by
  unfold boxPair deltaPair
  rw [show (-1)^k*boxEval (iterateDerivative p k) x h-(-1)^k*polyEval (iterateDerivative p k) x =
      (-1)^k*(boxEval (iterateDerivative p k) x h-polyEval (iterateDerivative p k) x) by grind,abs_mul,sign_abs]
  have hl:=derivative_iterate_length p k
  have h:=exact_box_rate (iterateDerivative p k) x h (by omega) hx hh
  grind

theorem box_moment_antiderivative (x h : Rat) (j : Nat) (hj : j≤6) (hh : h≠0) :
    boxMoment x h j=((x+h)^(j+1)-(x-h)^(j+1))/(2*h*((j:Rat)+1)) := by
  have hs : j=0∨j=1∨j=2∨j=3∨j=4∨j=5∨j=6 := by omega
  rcases hs with rfl|rfl|rfl|rfl|rfl|rfl|rfl <;>
    simp [moment0,moment1,moment2,moment3,moment4,moment5,moment6] <;> grind

end MathKit.DistributionHaar
