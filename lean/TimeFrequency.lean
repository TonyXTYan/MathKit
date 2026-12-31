import Std
namespace MathKit.TimeFrequency
open Lean.Grind
variable {K : Type} [Field K]
attribute [local instance] Semiring.natCast
/- Exact finite reference for weighted overlap-add, root-character convolution,
   and frame power. No transcendental or binary64 error theorem. -/
def total (f : Nat→K) : Nat→K
  | 0=>0
  | n+1=>total f n+f n
theorem total_add (f g : Nat→K) (n : Nat) :
  total (fun i=>f i+g i) n=total f n+total g n := by
  induction n with
  | zero=>simp [total];grind
  | succ n ih=>simp only [total,ih];grind
theorem total_scale (f : Nat→K) (a : K) (n : Nat) :
  total (fun i=>a*f i) n=a*total f n := by
  induction n with
  | zero=>simp [total];grind
  | succ n ih=>simp only [total,ih];grind
theorem total_right (f : Nat→K) (a : K) (n : Nat) :
  total (fun i=>f i*a) n=total f n*a := by
  induction n with
  | zero=>simp [total];grind
  | succ n ih=>simp only [total,ih];grind
theorem total_congr (f g : Nat→K) (n : Nat) (h:∀ i<n,f i=g i) :
  total f n=total g n := by
  induction n with
  | zero=>rfl
  | succ n ih=>rw [total,total,ih (fun i hi=>h i (by omega)),h n (by omega)]
theorem total_zero (n : Nat) : total (fun _=>(0:K)) n=0 := by
  induction n with
  | zero=>rfl
  | succ n ih=>simp only [total,ih];grind
theorem total_swap (f : Nat→Nat→K) (m n : Nat) :
  total (fun i=>total (f i) n) m=total (fun j=>total (fun i=>f i j) m) n := by
  induction n with
  | zero=>simp only [total];exact total_zero m
  | succ n ih=>simp only [total,total_add,ih]
theorem total_split (f : Nat→K) (m n : Nat) :
  total f (m+n)=total f m+total (fun i=>f (m+i)) n := by
  induction n with
  | zero=>simp [total];grind
  | succ n ih=>rw [Nat.add_succ,total,total,ih];grind
theorem total_indicator (f : Nat→K) (k n : Nat) :
  total (fun i=>if i=k then f i else 0) n=if k<n then f k else 0 := by
  induction n with
  | zero=>simp [total]
  | succ n ih=>
    rw [total,ih]
    by_cases h:n=k
    · subst n;simp;grind
    · have he:k<n+1↔k<n:=by omega
      simp [h,he];grind
theorem total_reverse (f : Nat→K) (n : Nat) :
  total (fun i=>f (n-1-i)) n=total f n := by
  induction n generalizing f with
  | zero=>rfl
  | succ n ih=>
    rw [total]
    have he:total (fun i=>f (n+1-1-i)) n=total (fun i=> (fun j=>f (j+1)) (n-1-i)) n := by
      apply total_congr;intro i hi;dsimp only;congr 1;omega
    rw [he,ih (fun j=>f (j+1))]
    have hn:n+1=1+n:=by omega
    rw [hn,total_split f 1 n]
    simp only [total]
    have h:total (fun i=>f (i+1)) n=total (fun i=>f (1+i)) n := by
      apply total_congr;intro i _;congr 1;omega
    rw [h];grind

-- Actual sample-index window lookup, including zero boundary padding.
def frameWeight (starts : Nat→Int) (w : Nat→K) (l f i : Nat) : K :=
  let j := (i:Int)-starts f
  if 0≤j ∧ j<(l:Int) then w j.toNat else 0
def frameSample (x : Nat→K) (starts : Nat→Int) (w : Nat→K) (l f i : Nat) : K :=
  x i*frameWeight starts w l f i
def coverage (w : Nat→Nat→K) (frames i : Nat) : K :=
  total (fun f=>w f i*w f i) frames
def overlapNumerator (y w : Nat→Nat→K) (frames i : Nat) : K :=
  total (fun f=>y f i*w f i) frames
def overlapAdd [DecidableEq K] (y w : Nat→Nat→K) (frames i : Nat) : Option K :=
  if coverage w frames i=0 then none else some (overlapNumerator y w frames i/coverage w frames i)
theorem frame_outside_zero (starts : Nat→Int) (w : Nat→K) (l f i : Nat)
    (h:¬(0≤(i:Int)-starts f ∧ (i:Int)-starts f<(l:Int))) :
  frameWeight starts w l f i=0 := by
  change (if 0≤(i:Int)-starts f ∧ (i:Int)-starts f<(l:Int) then w ((i:Int)-starts f).toNat else 0)=0
  rw [ite_eq_right h]
theorem numerator_coverage (x : Nat→K) (y w : Nat→Nat→K) (frames i : Nat)
    (h:∀ f<frames,y f i=x i*w f i) :
    overlapNumerator y w frames i=x i*coverage w frames i := by
  unfold overlapNumerator coverage;rw [←total_scale];apply total_congr;intro f hf;rw [h f hf];grind
theorem overlap_reconstruct [DecidableEq K] (x : Nat→K) (y w : Nat→Nat→K) (frames i : Nat)
    (h:∀ f<frames,y f i=x i*w f i) (hc:coverage w frames i≠0) :
    overlapAdd y w frames i=some (x i) := by
  unfold overlapAdd;simp [hc];rw [numerator_coverage _ _ _ _ _ h];grind
theorem overlap_uncovered [DecidableEq K] (y w : Nat→Nat→K) (frames i : Nat)
    (hc:coverage w frames i=0) : overlapAdd y w frames i=none := by simp [overlapAdd,hc]
theorem total_nonneg (f : Nat→Rat) (n : Nat) (h:∀ i<n,0≤f i) : 0≤total f n := by
  induction n with
  | zero=>simp [total]
  | succ n ih=>rw [total];have a:=ih (fun i hi=>h i (by omega));have b:=h n (by omega);grind
theorem rat_square_nonneg (x : Rat) : 0≤x*x := by
  rcases Rat.le_total (a:=0) (b:=x) with h|h
  · exact Rat.mul_nonneg h h
  · have hn:0≤ -x:=by grind
    have hh:=Rat.mul_nonneg hn hn
    grind
theorem coverage_nonnegative (w : Nat→Nat→Rat) (frames i : Nat) :
    0≤coverage w frames i := by
  unfold coverage;apply total_nonneg;intro f _;exact rat_square_nonneg (w f i)
theorem total_le (f g : Nat→Rat) (n : Nat) (h:∀ i<n,f i≤g i) : total f n≤total g n := by
  induction n with
  | zero=>simp [total]
  | succ n ih=>
    rw [total,total]
    have ha:=ih (fun i hi=>h i (by omega))
    have hb:=h n (by omega)
    exact Rat.le_trans (Rat.add_le_add_right.mpr ha) (Rat.add_le_add_left.mpr hb)
theorem coverage_positive_of_hit (w : Nat→Nat→Rat) (frames i h : Nat) (hh:h<frames) (hw:w h i≠0) :
    0<coverage w frames i := by
  have hs:0<w h i*w h i := by
    have hg:=rat_square_nonneg (w h i)
    by_cases he:w h i*w h i=0 <;> grind
  unfold coverage
  have hle:total (fun f=>if f=h then w f i*w f i else 0) frames≤total (fun f=>w f i*w f i) frames := by
    apply total_le;intro f _
    by_cases h:f=h <;> simp [h]
    exact rat_square_nonneg _
  rw [total_indicator] at hle;simp [hh] at hle;grind

-- Exact pair-accumulation convolution coefficients and character evaluation.
def pairConvolution (a b : Nat→K) (m n _out : Nat) (index : Nat→Nat→Nat) (k : Nat) : K :=
    total (fun i=>total (fun j=>if index i j=k then a i*b j else 0) n) m
def linearPair (a b : Nat→K) (m n : Nat) : Nat→K :=
    pairConvolution a b m n (m+n-1) (fun i j=>i+j)
def circularPair (a b : Nat→K) (n : Nat) : Nat→K :=
    pairConvolution a b n n n (fun i j=>(i+j)%n)
def weighted (a w : Nat→K) (n : Nat) : K := total (fun i=>a i*w i) n
theorem convolution_character (a b w : Nat→K) (m n out : Nat) (index : Nat→Nat→Nat)
    (hb:∀ i<m,∀ j<n,index i j<out)
    (hc:∀ i<m,∀ j<n,w (index i j)=w i*w j) :
    weighted (pairConvolution a b m n out index) w out=weighted a w m*weighted b w n := by
  unfold weighted pairConvolution
  calc
    _ = total (fun k=>total (fun i=>total (fun j=>(if index i j=k then a i*b j else 0)*w k) n) m) out := by
      apply total_congr;intro k _;rw [←total_right];apply total_congr;intro i _;rw [←total_right]
    _ = total (fun i=>total (fun k=>total (fun j=>(if index i j=k then a i*b j else 0)*w k) n) out) m := total_swap _ out m
    _ = total (fun i=>total (fun j=>total (fun k=>(if index i j=k then a i*b j else 0)*w k) out) n) m := by
      apply total_congr;intro i _;exact total_swap _ out n
    _ = total (fun i=>total (fun j=>a i*b j*w (index i j)) n) m := by
      apply total_congr;intro i hi;apply total_congr;intro j hj
      have he:total (fun k=>(if index i j=k then a i*b j else 0)*w k) out=
        total (fun k=>if k=index i j then a i*b j*w k else 0) out := by
        apply total_congr;intro k _;by_cases h:k=index i j <;> simp [h,eq_comm] <;> grind
      rw [he,total_indicator];simp [hb i hi j hj]
    _ = total (fun i=>total (fun j=>(a i*w i)*(b j*w j)) n) m := by
      apply total_congr;intro i hi;apply total_congr;intro j hj;rw [hc i hi j hj];grind
    _ = _ := by
      have he:total (fun i=>total (fun j=>(a i*w i)*(b j*w j)) n) m=
        total (fun i=>(a i*w i)*total (fun j=>b j*w j) n) m := by
        apply total_congr;intro i _;rw [total_scale]
      rw [he,total_right]
theorem circular_character (a b w : Nat→K) (n : Nat) (hn:0<n)
    (hc:∀ i<n,∀ j<n,w ((i+j)%n)=w i*w j) :
    weighted (circularPair a b n) w n=weighted a w n*weighted b w n := by
  exact convolution_character _ _ _ _ _ _ _ (fun i _ j _=>Nat.mod_lt _ hn) hc
def normalized (a w : Nat→K) (n : Nat) : K := weighted a w n/(Nat.cast n:K)
theorem normalized_circular (a b w : Nat→K) (n : Nat) (hn:0<n) (hnk:(Nat.cast n:K)≠0)
    (hc:∀ i<n,∀ j<n,w ((i+j)%n)=w i*w j) :
    normalized (circularPair a b n) w n=(Nat.cast n:K)*normalized a w n*normalized b w n := by
  unfold normalized;rw [circular_character _ _ _ _ hn hc];grind
-- Direct valid-index convolution, the exact specification of the optional
-- compensated small-work reference. Verify equality with pair aggregation.
def linearDirect (a b : Nat→K) (m n k : Nat) : K :=
  total (fun i=>if i≤k ∧ k-i<n then a i*b (k-i) else 0) m
theorem linear_pair_direct (a b : Nat→K) (m n k : Nat) :
    linearPair a b m n k=linearDirect a b m n k := by
  unfold linearPair pairConvolution linearDirect;apply total_congr;intro i _
  by_cases hi:i≤k
  · have he:total (fun j=>if i+j=k then a i*b j else 0) n =
      total (fun j=>if j=k-i then a i*b j else 0) n := by
      apply total_congr;intro j _
      have h:i+j=k↔j=k-i:=by omega
      by_cases hj:j=k-i
      · simp only [ite_eq_left (h.mpr hj),ite_eq_left hj]
      · simp [hj,mt h.mp hj]
    rw [he,total_indicator];simp [hi]
  · have he:total (fun j=>if i+j=k then a i*b j else 0) n=0 := by
      calc
        _ = total (fun _=> (0:K)) n := by
          apply total_congr;intro j _
          have hh:¬i+j=k:=by omega
          simp [hh]
        _ = 0 := total_zero n
    rw [he];simp [hi]
-- Real and imaginary phases are a finite orthogonal Fourier matrix.
def rawCoeff (x : Nat→K) (phase : Nat→Nat→K) (n k : Nat) : K :=
  total (fun j=>x j*phase k j) n
def rawPower (x : Nat→K) (r q : Nat→Nat→K) (n k : Nat) : K :=
  (rawCoeff x r n k)^2+(rawCoeff x q n k)^2
theorem total_square (f : Nat→K) (n : Nat) :
    (total f n)^2=total (fun i=>total (fun j=>f i*f j) n) n := by
  have h:total (fun i=>total (fun j=>f i*f j) n) n=
    total (fun i=>f i*total f n) n := by
    apply total_congr;intro i _;rw [total_scale]
  rw [h,total_right];grind
theorem power_expand (x : Nat→K) (r q : Nat→Nat→K) (n k : Nat) :
    rawPower x r q n k=
      total (fun i=>total (fun j=>x i*x j*(r k i*r k j+q k i*q k j)) n) n := by
  unfold rawPower rawCoeff;rw [total_square,total_square,←total_add]
  apply total_congr;intro i _;rw [←total_add];apply total_congr;intro j _;grind
theorem raw_parseval (x : Nat→K) (r q : Nat→Nat→K) (n : Nat)
    (h:∀ i<n,∀ j<n,total (fun k=>r k i*r k j+q k i*q k j) n=
      if i=j then (Nat.cast n:K) else 0) :
    total (rawPower x r q n) n=(Nat.cast n:K)*total (fun i=>x i*x i) n := by
  calc
    _ = total (fun k=>total (fun i=>total (fun j=>x i*x j*(r k i*r k j+q k i*q k j)) n) n) n := by
      apply total_congr;intro k _;exact power_expand _ _ _ _ _
    _ = total (fun i=>total (fun k=>total (fun j=>x i*x j*(r k i*r k j+q k i*q k j)) n) n) n := total_swap _ n n
    _ = total (fun i=>total (fun j=>total (fun k=>x i*x j*(r k i*r k j+q k i*q k j)) n) n) n := by
      apply total_congr;intro i _;exact total_swap _ n n
    _ = total (fun i=>total (fun j=>x i*x j*(if i=j then (Nat.cast n:K) else 0)) n) n := by
      apply total_congr;intro i hi;apply total_congr;intro j hj;rw [total_scale,h i hi j hj]
    _ = _ := by
      have he:total (fun i=>total (fun j=>x i*x j*(if i=j then (Nat.cast n:K) else 0)) n) n=
        total (fun i=>(Nat.cast n:K)*(x i*x i)) n := by
        apply total_congr;intro i hi
        have hh:total (fun j=>x i*x j*(if i=j then (Nat.cast n:K) else 0)) n=
          total (fun j=>if j=i then (Nat.cast n:K)*(x j*x j) else 0) n := by
            apply total_congr;intro j _;by_cases h:i=j <;> simp [h,eq_comm] <;> grind
        rw [hh,total_indicator];simp [hi]
      rw [he,total_scale]
def normalizedPower (x : Nat→K) (r q : Nat→Nat→K) (n k : Nat) : K :=
    rawPower x r q n k/((Nat.cast n:K)^2)
theorem normalized_parseval (x : Nat→K) (r q : Nat→Nat→K) (n : Nat) (hn:(Nat.cast n:K)≠0)
    (h:∀ i<n,∀ j<n,total (fun k=>r k i*r k j+q k i*q k j) n=if i=j then (Nat.cast n:K) else 0) :
    total (normalizedPower x r q n) n=total (fun i=>x i*x i) n/(Nat.cast n:K) := by
  unfold normalizedPower
  have he:total (fun k=>rawPower x r q n k/((Nat.cast n:K)^2)) n =
    total (fun k=>1/((Nat.cast n:K)^2)*rawPower x r q n k) n := by
      apply total_congr;intro k _;grind
  rw [he,total_scale,raw_parseval _ _ _ _ h];grind
-- Frame energy in physical PSD convention; given exact normalized
-- Parseval, the FFT length cancels and division by window energy gives
-- the window-weighted mean square.
theorem weighted_power_density (x w : Nat→K) (r q : Nat→Nat→K) (n : Nat) (fs W : K)
    (hn:(Nat.cast n:K)≠0) (hf:fs≠0) (hw:W≠0)
    (h:∀ i<n,∀ j<n,total (fun k=>r k i*r k j+q k i*q k j) n=if i=j then (Nat.cast n:K) else 0) :
    (fs/(Nat.cast n:K))*total (fun k=>(Nat.cast n:K)^2/(fs*W)*normalizedPower (fun j=>x j*w j) r q n k) n=
    total (fun j=>(x j*w j)^2) n/W := by
  rw [total_scale,normalized_parseval _ _ _ _ hn h]
  have he:total (fun j=>x j*w j*(x j*w j)) n=total (fun j=>(x j*w j)^2) n := by
    apply total_congr;intro j _;grind
  -- beta reduce the windowed signal before algebraic simplification.
  have hh:total (fun i=>(fun j=>x j*w j) i*(fun j=>x j*w j) i) n=total (fun j=>(x j*w j)^2) n := he
  rw [hh];grind

-- Modular direct indexing agrees with pair aggregation on the bounded grid.
theorem cyclic_index (n i j k : Nat) (hi:i<n) (hj:j<n) (hk:k<n) :
    (i+j)%n=k ↔ j=(k+n-i)%n := by
  by_cases h:i+j<n
  · have hleft:(i+j)%n=i+j:=Nat.mod_eq_of_lt h
    by_cases g:k+n-i<n
    · rw [hleft,Nat.mod_eq_of_lt g];omega
    · have hright:(k+n-i)%n=(k+n-i)-n := by
        rw [Nat.mod_eq_sub_mod (by omega : n≤k+n-i),Nat.mod_eq_of_lt (by omega : k+n-i-n<n)]
      rw [hleft,hright];omega
  · have hleft:(i+j)%n=(i+j)-n := by
      rw [Nat.mod_eq_sub_mod (by omega : n≤i+j),Nat.mod_eq_of_lt (by omega : i+j-n<n)]
    by_cases g:k+n-i<n
    · rw [hleft,Nat.mod_eq_of_lt g];omega
    · have hright:(k+n-i)%n=(k+n-i)-n := by
        rw [Nat.mod_eq_sub_mod (by omega : n≤k+n-i),Nat.mod_eq_of_lt (by omega : k+n-i-n<n)]
      rw [hleft,hright];omega
def circularDirect (a b : Nat→K) (n k : Nat) : K :=
    total (fun i=>a i*b ((k+n-i)%n)) n
theorem circular_pair_direct (a b : Nat→K) (n k : Nat) (hk:k<n) :
    circularPair a b n k=circularDirect a b n k := by
  unfold circularPair pairConvolution circularDirect;apply total_congr;intro i hi
  have he:total (fun j=>if (i+j)%n=k then a i*b j else 0) n=
      total (fun j=>if j=(k+n-i)%n then a i*b j else 0) n := by
    apply total_congr;intro j hj
    have hh:=cyclic_index n i j k hi hj hk
    by_cases h:j=(k+n-i)%n
    · simp only [ite_eq_left (hh.mpr h),ite_eq_left h]
    · simp [h,mt hh.mp h]
  rw [he,total_indicator];simp [Nat.mod_lt _ (by omega : 0<n)]
-- Pairing of real-signal bins: DC and even Nyquist are not doubled.
def oneSidedEven (p : Nat→K) (m : Nat) : K :=
    p 0+p m+2*total (fun i=>p (i+1)) (m-1)
def oneSidedOdd (p : Nat→K) (m : Nat) : K :=
    p 0+2*total (fun i=>p (i+1)) m
theorem pair_even (p : Nat→K) (m : Nat) (hm:0<m)
    (h:∀ k,0<k→k<2*m→p (2*m-k)=p k) :
    total p (2*m)=oneSidedEven p m := by
  have hn:2*m=(m+1)+(m-1):=by omega
  rw [hn,total_split]
  have htail:total (fun i=>p (m+1+i)) (m-1)=total (fun i=>p (i+1)) (m-1) := by
    rw [←total_reverse (fun i=>p (i+1)) (m-1)]
    apply total_congr;intro i hi
    have hr:2*m-(m+1+i)=m-1-1-i+1:=by omega
    rw [←hr,h _ (by omega) (by omega)]
  rw [htail]
  have hfirst:m+1=1+(m-1)+1:=by omega
  rw [hfirst,total,total_split p 1 (m-1)]
  unfold oneSidedEven
  have he:total (fun i=>p (1+i)) (m-1)=total (fun i=>p (i+1)) (m-1) := by
    apply total_congr;intro i _;congr 1;omega
  rw [he];simp only [total]
  have hh:1+(m-1)=m:=by omega
  rw [hh];grind
theorem pair_odd (p : Nat→K) (m : Nat)
    (h:∀ k,0<k→k<2*m+1→p (2*m+1-k)=p k) :
    total p (2*m+1)=oneSidedOdd p m := by
  have hn:2*m+1=(m+1)+m:=by omega
  rw [hn,total_split]
  have htail:total (fun i=>p (m+1+i)) m=total (fun i=>p (i+1)) m := by
    rw [←total_reverse (fun i=>p (i+1)) m]
    apply total_congr;intro i hi
    have hr:2*m+1-(m+1+i)=m-1-i+1:=by omega
    rw [←hr,h _ (by omega) (by omega)]
  rw [htail]
  have hn2:m+1=1+m:=by omega
  rw [hn2,total_split p 1 m]
  have he:total (fun i=>p (1+i)) m=total (fun i=>p (i+1)) m := by
    apply total_congr;intro i _;congr 1;omega
  rw [he];unfold oneSidedOdd;simp only [total];grind
-- Bounded total frame workload and coverage threshold hypotheses.
theorem direct_work_cap (frames f : Nat) (h:frames*f≤262144) (hf:f≤256) :
    frames*f*f≤67108864 := Nat.mul_le_mul h hf
theorem fft_butterfly_cap (frames f stages butterflies : Nat) (h:frames*f≤262144)
    (hs:stages≤12) (hb:2*butterflies=frames*f*stages) : butterflies≤1572864 := by
  have he:=Nat.mul_le_mul h hs;omega
theorem coverage_threshold_positive (minCov maxCov : Rat)
    (hm:0≤maxCov) (h:minCov>(1/1000000000000:Rat)*maxCov) : 0<minCov := by
  have hp:0≤(1/1000000000000:Rat):=by grind
  have hh:=Rat.mul_nonneg hp hm;grind

theorem root_character (w : K) (n i j : Nat) (root:w^n=1) :
    w^((i+j)%n)=w^i*w^j := by
  have he:=Nat.mod_add_div (i+j) n
  have hp (q : Nat) : (w^n)^q=w^(n*q) := by
    induction q with
    | zero=>simp only [Semiring.pow_zero,Nat.mul_zero]
    | succ q ih=>rw [Semiring.pow_succ,Nat.mul_succ,Semiring.pow_add,ih]
  calc
    _ = w^((i+j)%n)*((w^n)^((i+j)/n)) := by rw [root,Semiring.one_pow];grind
    _ = w^((i+j)%n+n*((i+j)/n)) := by rw [hp,Semiring.pow_add]
    _ = _ := by rw [he,Semiring.pow_add]
theorem normalized_circular_root (a b : Nat→K) (w : K) (n : Nat) (hn:0<n)
    (hnk:(Nat.cast n:K)≠0) (root:w^n=1) :
    normalized (circularPair a b n) (fun i=>w^i) n=
      (Nat.cast n:K)*normalized a (fun i=>w^i) n*normalized b (fun i=>w^i) n := by
  exact normalized_circular _ _ _ _ hn hnk (fun i _ j _=>root_character w n i j root)
theorem linear_character (a b : Nat→K) (w : K) (m n out : Nat)
    (hm:0<m) (hn:0<n) (hout:m+n-1≤out) :
    weighted (pairConvolution a b m n out (fun i j=>i+j)) (fun i=>w^i) out =
      weighted a (fun i=>w^i) m*weighted b (fun i=>w^i) n := by
  exact convolution_character _ _ _ _ _ _ _ (fun i hi j hj=>by omega) (fun i _ j _=>Semiring.pow_add w i j)

def sampleA (i : Nat) : Rat := if i=0 then 1 else 2
def sampleB (i : Nat) : Rat := if i=0 then 3 else 4
theorem exact_linear_example :
    linearDirect sampleA sampleB 2 2 0=3 ∧ linearDirect sampleA sampleB 2 2 1=10 ∧ linearDirect sampleA sampleB 2 2 2=8 := by
  simp [linearDirect,total,sampleA,sampleB] <;> grind
theorem exact_circular_example :
    circularDirect sampleA sampleB 2 0=11 ∧ circularDirect sampleA sampleB 2 1=10 := by
  simp [circularDirect,total,sampleA,sampleB] <;> grind
def sampleWeights (f i : Nat) : Rat := if f=i then 1 else 0
def sampleFrames (f i : Nat) : Rat := sampleA i*sampleWeights f i
theorem exact_overlap_example :
    overlapAdd sampleFrames sampleWeights 2 0=some 1 ∧ overlapAdd sampleFrames sampleWeights 2 1=some 2 := by
  simp [overlapAdd,coverage,overlapNumerator,total,sampleFrames,sampleWeights,sampleA] <;> grind
theorem exact_uncovered_example :
    overlapAdd sampleFrames sampleWeights 2 2=none := by
  simp [overlapAdd,coverage,total,sampleWeights] <;> grind
end MathKit.TimeFrequency
