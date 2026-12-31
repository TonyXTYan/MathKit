import Std
namespace MathKit.FiniteChannel
open Lean.Grind

/- Exact finite tick reference: arrays are represented by bounded index functions.
   The channel implementations validate dimensions, nonnegative tick counts,
   positive common row total, and bounded arithmetic before calling the reference. -/
def totalN (f : Nat→Nat) : Nat→Nat
  | 0 => 0
  | n+1 => totalN f n+f n
def jointTicks (p : Nat→Nat) (W : Nat→Nat→Nat) (i j : Nat) := p i*W i j
def outputTicks (p : Nat→Nat) (W : Nat→Nat→Nat) (m j : Nat) :=
  totalN (fun i=>jointTicks p W i j) m

theorem totalN_scale (a : Nat) (f : Nat→Nat) (n : Nat) :
    totalN (fun i=>a*f i) n=a*totalN f n := by
  induction n with
  | zero=>simp [totalN]
  | succ n ih=>simp only [totalN,ih,Nat.mul_add]

theorem totalN_add (f g : Nat→Nat) (n : Nat) :
    totalN (fun i=>f i+g i) n=totalN f n+totalN g n := by
  induction n with
  | zero=>rfl
  | succ n ih=>simp only [totalN,ih];omega

theorem totalN_congr (f g : Nat→Nat) (n : Nat) (h:∀ i,i<n→f i=g i) :
    totalN f n=totalN g n := by
  induction n with
  | zero=>rfl
  | succ n ih=>rw [totalN,totalN,ih (by intro i hi; exact h i (by omega)),h n (by omega)]

theorem totalN_swap (F : Nat→Nat→Nat) (m n : Nat) :
    totalN (fun i=>totalN (F i) n) m=totalN (fun j=>totalN (fun i=>F i j) m) n := by
  induction m with
  | zero=>
    simp only [totalN]
    induction n with
    | zero=>rfl
    | succ n ih=>rw [totalN,←ih]
  | succ m ih=>rw [totalN,ih,←totalN_add];rfl

theorem joint_row (p : Nat→Nat) (W : Nat→Nat→Nat) (n i D : Nat)
    (h:totalN (W i) n=D) :
    totalN (jointTicks p W i) n=p i*D := by
  unfold jointTicks
  rw [totalN_scale,h]

theorem joint_total (p : Nat→Nat) (W : Nat→Nat→Nat) (m n D : Nat)
    (h:∀ i,i<m→totalN (W i) n=D) :
    totalN (outputTicks p W m) n=totalN p m*D := by
  unfold outputTicks
  rw [←totalN_swap]
  have e:=totalN_congr (fun i=>totalN (jointTicks p W i) n) (fun i=>D*p i) m
    (by intro i hi;rw [joint_row p W n i D (h i hi),Nat.mul_comm])
  rw [e,totalN_scale,Nat.mul_comm]

theorem totalN_member_bound (f : Nat→Nat) (n i : Nat) (h:i<n):
    f i≤totalN f n := by
  induction n with
  | zero=>omega
  | succ n ih=>
    rw [totalN]
    by_cases e:i=n
    · subst i;omega
    · have q:=ih (by omega);omega

theorem positive_prior_support (p : Nat→Nat) (W : Nat→Nat→Nat) (m i j : Nat)
    (hi:i<m) (hp:0<p i) (hw:0<W i j) : 0<outputTicks p W m j := by
  have q:=totalN_member_bound (fun i=>jointTicks p W i j) m i hi
  have s:0<jointTicks p W i j:=Nat.mul_pos hp hw
  unfold outputTicks
  omega

/- Rational reference of the actual common-tick normalization, using
   a finite sum of exact masses, not Float64 arithmetic. -/
def total (f : Nat→Rat) : Nat→Rat
  | 0=>0
  | n+1=>total f n+f n

theorem total_congr (f g : Nat→Rat) (n : Nat) (h:∀ i,i<n→f i=g i):
    total f n=total g n := by
  induction n with
  | zero=>rfl
  | succ n ih=>rw [total,total,ih (by intro i hi;exact h i (by omega)),h n (by omega)]

theorem total_add (f g : Nat→Rat) (n : Nat):total (fun i=>f i+g i) n=total f n+total g n := by
  induction n with
  | zero=>simp [total];grind
  | succ n ih=>simp only [total,ih];grind

theorem total_scale (a : Rat) (f : Nat→Rat) (n : Nat):total (fun i=>a*f i) n=a*total f n := by
  induction n with
  | zero=>simp [total]
  | succ n ih=>simp only [total,ih];grind

theorem total_mono (f g : Nat→Rat) (n : Nat) (h:∀ i,i<n→f i≤g i):total f n≤total g n := by
  induction n with
  | zero=>simp [total]
  | succ n ih=>
    have a:=ih (by intro i hi;exact h i (by omega))
    have b:=h n (by omega)
    simp only [total];grind

theorem total_swap (F : Nat→Nat→Rat) (m n : Nat) :
    total (fun i=>total (F i) n) m=total (fun j=>total (fun i=>F i j) m) n := by
  induction m with
  | zero=>
    simp only [total]
    induction n with
    | zero=>rfl
    | succ n ih=>rw [total,←ih];grind
  | succ m ih=>rw [total,ih,←total_add];rfl

theorem total_cast (f : Nat→Nat) (n : Nat):
    total (fun i=>(f i:Rat)) n=(totalN f n:Rat) := by
  induction n with
  | zero=>rfl
  | succ n ih=>simp only [total,totalN,ih];exact_mod_cast (rfl : totalN f n+f n=totalN f n+f n)

def jointProbability (p : Nat→Nat) (W : Nat→Nat→Nat) (P D i j : Nat) : Rat :=
  (jointTicks p W i j:Rat)/(P*D:Nat)

theorem joint_probability_factor (p : Nat→Nat) (W : Nat→Nat→Nat) (P D i j : Nat):
    jointProbability p W P D i j=(p i:Rat)/P*((W i j:Rat)/D) := by
  unfold jointProbability jointTicks
  have a:((p i*W i j:Nat):Rat)=(p i:Rat)*(W i j:Rat):=by exact_mod_cast (rfl : p i*W i j=p i*W i j)
  have b:((P*D:Nat):Rat)=(P:Rat)*(D:Rat):=by exact_mod_cast (rfl : P*D=P*D)
  rw [a,b]
  grind

theorem output_normalized (p : Nat→Nat) (W : Nat→Nat→Nat) (m n D : Nat)
    (h:∀ i,i<m→totalN (W i) n=D) (hP:totalN p m≠0) (hD:D≠0):
    total (fun j=>(outputTicks p W m j:Rat)/(totalN p m*D:Nat)) n=1 := by
  have e:=total_congr (fun j=>(outputTicks p W m j:Rat)/(totalN p m*D:Nat))
    (fun j=>(((totalN p m*D:Nat):Rat)⁻¹)*(outputTicks p W m j:Rat)) n (by intro j _;grind)
  rw [e,total_scale,total_cast,joint_total p W m n D h]
  have nz:((totalN p m*D:Nat):Rat)≠0:=by exact_mod_cast (Nat.mul_ne_zero hP hD)
  exact Rat.inv_mul_cancel _ nz

-- Numerical MI uses weighted row KL. This exact algebraic reference uses
-- finite rational scores for log ratios under the stated additive log
-- identity and nonnegative KL assumption, not a transcendental FP proof.
def marginal (p : Nat→Rat) (W : Nat→Nat→Rat) (m j : Nat) : Rat :=
  total (fun i=>p i*W i j) m
def rowScore (W : Nat→Nat→Rat) (L : Nat→Nat→Rat) (n i : Nat) : Rat :=
  total (fun j=>W i j*L i j) n
def information (p : Nat→Rat) (W L : Nat→Nat→Rat) (m n : Nat) : Rat :=
  total (fun i=>p i*rowScore W L n i) m

theorem score_split (p : Nat→Rat) (W L : Nat→Nat→Rat) (S : Nat→Rat) (m n : Nat):
    information p W (fun i j=>L i j+S j) m n =
    information p W L m n+total (fun j=>marginal p W m j*S j) n := by
  unfold information
  have step:=total_congr (fun i=>p i*rowScore W (fun i j=>L i j+S j) n i)
    (fun i=>p i*rowScore W L n i+total (fun j=>p i*W i j*S j) n) m (by
      intro i _
      unfold rowScore
      have h:=total_congr (fun j=>W i j*(L i j+S j)) (fun j=>W i j*L i j+W i j*S j) n (by intro j _;grind)
      rw [h,total_add]
      have e:=total_congr (fun j=>p i*W i j*S j) (fun j=>p i*(W i j*S j)) n (by intro j _;grind)
      rw [e,total_scale];grind)
  rw [step,total_add,total_swap]
  congr 1
  apply total_congr
  intro j _
  unfold marginal
  have e:=total_congr (fun i=>p i*W i j*S j) (fun i=>S j*(p i*W i j)) m (by intro i _;grind)
  rw [e,total_scale];grind

theorem weighted_upper (p d : Nat→Rat) (m : Nat) (U : Rat)
    (hp:∀ i,i<m→0≤p i) (hs:total p m=1) (hd:∀ i,i<m→d i≤U):
    total (fun i=>p i*d i) m≤U := by
  have h:=total_mono (fun i=>p i*d i) (fun i=>U*p i) m (by
    intro i hi
    have q:=Rat.mul_le_mul_of_nonneg_left (hd i hi) (hp i hi)
    grind)
  rw [total_scale,hs] at h
  grind

theorem dual_capacity_upper (p : Nat→Rat) (W L : Nat→Nat→Rat) (S : Nat→Rat) (m n : Nat) (U:Rat)
    (hp:∀ i,i<m→0≤p i) (hs:total p m=1)
    (hd:∀ i,i<m→rowScore W (fun i j=>L i j+S j) n i≤U)
    (hKL:0≤total (fun j=>marginal p W m j*S j) n):
    information p W L m n≤U := by
  have h:information p W (fun i j=>L i j+S j) m n≤U :=
    weighted_upper p (rowScore W (fun i j=>L i j+S j) n) m U hp hs hd
  rw [score_split] at h
  grind

-- Exact finite checker and grid-search recurrence, independent of the
-- transcendental score evaluator.
def commonRows (W : Nat→Nat→Nat) (m n D : Nat) : Bool :=
  decide (∀ i:Fin m,totalN (W i.val) n=D)
theorem common_rows_correct (W : Nat→Nat→Nat) (m n D : Nat) :
    commonRows W m n D=true ↔ ∀ i:Fin m,totalN (W i.val) n=D := by
  simp [commonRows]

def gridMax (score : Nat→Rat) : Nat→Rat
  | 0=>score 0
  | n+1=>max (gridMax score n) (score (n+1))

theorem grid_max_upper (score:Nat→Rat) (n:Nat) (U:Rat)
    (h:∀ i,i≤n→score i≤U):gridMax score n≤U := by
  induction n with
  | zero=>exact h 0 (by omega)
  | succ n ih=>
    have a:=ih (by intro i hi;exact h i (by omega))
    have b:=h (n+1) (by omega)
    simp only [gridMax,Rat.max_def]
    split <;> assumption

theorem grid_max_dominates (score:Nat→Rat) (n i:Nat) (h:i≤n):score i≤gridMax score n := by
  induction n with
  | zero=>
    have e:i=0:=by omega
    subst i
    simp [gridMax]
  | succ n ih=>
    simp only [gridMax,Rat.max_def]
    by_cases e:i=n+1
    · subst i;split <;> grind
    · have a:=ih (by omega);split <;> grind

theorem grid_max_attained (score:Nat→Rat) (n:Nat):∃ i,i≤n∧gridMax score n=score i := by
  induction n with
  | zero=>exact ⟨0,by omega,rfl⟩
  | succ n ih=>
    simp only [gridMax,Rat.max_def]
    split
    · exact ⟨n+1,by omega,rfl⟩
    · obtain ⟨i,hi,he⟩:=ih
      exact ⟨i,by omega,he⟩

-- Exact executable Hamming (8,4): positions 1,2,4 parity; 3,5,6,7 data;
-- overall parity position 8. Bounded Nat bitwise arithmetic.
def bit (w i : Nat) : Nat := (w >>> i) &&& 1
def parity (w : Nat) : Nat := (List.range 8).foldl (fun p i=>p ^^^ bit w i) 0
def syndrome (w : Nat) : Nat := (List.range 7).foldl
  (fun s i=>if bit w i=1 then s ^^^ (i+1) else s) 0
def payload (w : Nat) : Nat :=
    bit w 2 ||| (bit w 4 <<< 1) ||| (bit w 5 <<< 2) ||| (bit w 6 <<< 3)
def encode (d : Nat) : Nat :=
  let w := (bit d 0 <<< 2) ||| (bit d 1 <<< 4) ||| (bit d 2 <<< 5) ||| (bit d 3 <<< 6)
  let s := syndrome w
  let v := w ||| bit s 0 ||| (bit s 1 <<< 1) ||| (bit s 2 <<< 3)
  v ||| (parity v <<< 7)
def flip (w i : Nat) : Nat := w ^^^ (1 <<< i)
def decode (w : Nat) : Option (Nat×Nat) :=
  let s:=syndrome w
  let p:=parity w
  if s≠0 ∧ p=0 then none
  else let v:= if p=1 then flip w (if s=0 then 7 else s-1) else w
       some (v,payload v)

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem encode_valid : ∀ d:Fin 16, encode d.val<256 ∧ syndrome (encode d.val)=0 ∧ parity (encode d.val)=0 := by decide

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem clean_roundtrip : ∀ d:Fin 16, decode (encode d.val)=some (encode d.val,d.val) := by decide

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem correct_single : ∀ (d:Fin 16) (i:Fin 8), decode (flip (encode d.val) i.val)=some (encode d.val,d.val) := by decide

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem detect_double : ∀ (d:Fin 16) (i j:Fin 8), i≠j→decode (flip (flip (encode d.val) i.val) j.val)=none := by decide

def distance (a b : Nat) : Nat := (List.range 8).foldl (fun s i=>s+bit (a ^^^ b) i) 0
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem code_min_distance : ∀ (a b:Fin 16),a≠b→4≤distance (encode a.val) (encode b.val) := by decide

end MathKit.FiniteChannel
