import Std
namespace MathKit.Sl2Clifford
open Lean.Grind

/- Polynomial basis e_k=x^(m-k)y^k, with rational scalars.
   Matrix columns E e_k=k e_(k-1), F e_k=(m-k)e_(k+1). -/
def weight (m k : Rat) := m-2*k
def ef (m k : Rat) := (m-k)*(k+1)
def fe (m k : Rat) := k*(m-k+1)
def casimir (m k : Rat) := weight m k*weight m k+2*(ef m k+fe m k)

theorem sl2_commutator (m k : Rat) : ef m k-fe m k=weight m k := by
  unfold ef fe weight;grind
theorem raising_weight (m k : Rat) : weight m (k-1)-weight m k=2 := by
  unfold weight;grind
theorem lowering_weight (m k : Rat) : weight m (k+1)-weight m k= -2 := by
  unfold weight;grind
theorem casimir_constant (m k : Rat) : casimir m k=m*(m+2) := by
  unfold casimir ef fe weight;grind
theorem casimir_distinct (a b : Rat) (ha : 0≤a) (hab : a<b) : a*(a+2)<b*(b+2) := by
  have h := Rat.mul_pos (show 0<b-a by grind) (show 0<b+a+2 by grind)
  grind

/- Multiplicative binomial recurrence (the JS exact reference uses the
   same recurrence; integer ports compute binomial coefficients). -/
def chooseR (m : Nat) : Nat → Rat
  | 0 => 1
  | k+1 => chooseR m k*((m:Rat)-(k:Rat))/((k:Rat)+1)
def signedChoose (m : Nat) : Nat → Rat
  | 0 => 1
  | k+1 => -signedChoose m k*((m:Rat)-(k:Rat))/((k:Rat)+1)

theorem choose_recurrence (m k : Nat) :
    ((k:Rat)+1)*chooseR m (k+1)=((m:Rat)-(k:Rat))*chooseR m k := by
  rw [chooseR]
  have h : (k:Rat)+1≠0 := by grind
  grind
theorem choose_positive (m k : Nat) (hk : k≤m) : 0<chooseR m k := by
  induction k with
  | zero => simp [chooseR];decide
  | succ k ih =>
    rw [chooseR]
    have h1 := ih (by omega)
    have hk' : (k:Rat)<(m:Rat) := Rat.natCast_lt_natCast.mpr (by omega)
    have h2 : 0<(m:Rat)-(k:Rat) := by grind
    have h3 : 0<(k:Rat)+1 := by grind
    exact Rat.mul_pos (Rat.mul_pos h1 h2) (Rat.inv_pos.mpr h3)

def gram (m k : Nat) : Rat := 1/chooseR m k
theorem gram_adjoint (m k : Nat) (hk : k<m) :
    ((k:Rat)+1)*gram m k=((m:Rat)-(k:Rat))*gram m (k+1) := by
  have h1 := choose_positive m k (by omega)
  have h2 := choose_positive m (k+1) (by omega)
  have h := choose_recurrence m k
  unfold gram
  grind
/- Highest tensor vector coefficients are signed binomial coefficients.
   Its adjacent contributions under E cancel. -/
theorem signed_recurrence (k i : Nat) :
    ((i:Rat)+1)*signedChoose k (i+1)+((k:Rat)-(i:Rat))*signedChoose k i=0 := by
  rw [signedChoose]
  have h : (i:Rat)+1≠0 := by grind
  grind

def alternating : Nat → Rat
  | 0 => 1
  | i+1 => -alternating i
theorem signed_choose_eq (m i : Nat) : signedChoose m i=alternating i*chooseR m i := by
  induction i with
  | zero => simp [signedChoose,chooseR,alternating]
  | succ i ih =>
    rw [signedChoose,chooseR,alternating,ih]
    grind

/- Actual tensor action on coefficient functions, with integer indices
   and zero-extension outside the bounded rectangular polynomial grid.
   Using integer indices avoids truncated subtraction at the boundary.
   Factors zero at the boundary keep the same finite support. -/
abbrev State := Int → Int → Rat
def scale (c : Rat) (v : State) : State := fun i j => c*v i j
def add (v w : State) : State := fun i j => v i j+w i j
def raise (v : State) : State := fun i j =>
  ((i:Rat)+1)*v (i+1) j+((j:Rat)+1)*v i (j+1)
def lower (m n : Rat) (v : State) : State := fun i j =>
  (m-(i:Rat)+1)*v (i-1) j+(n-(j:Rat)+1)*v i (j-1)
def H (m n : Rat) (v : State) : State := fun i j =>
  (m+n-2*((i:Rat)+(j:Rat)))*v i j

theorem raise_lower (m n : Rat) (v : State) :
    raise (lower m n v)=add (lower m n (raise v)) (H m n v) := by
  funext i j
  simp [raise,lower,H,add,Int.add_sub_cancel,Int.sub_add_cancel]
  grind
theorem H_lower (m n : Rat) (v : State) :
    H m n (lower m n v)=add (lower m n (H m n v)) (scale (-2) (lower m n v)) := by
  funext i j
  simp [H,lower,add,scale]
  grind
theorem H_raise (m n : Rat) (v : State) :
    H m n (raise v)=add (raise (H m n v)) (scale 2 (raise v)) := by
  funext i j
  simp [H,raise,add,scale]
  grind
theorem lower_scale (m n c : Rat) (v : State) :
    lower m n (scale c v)=scale c (lower m n v) := by
  funext i j;simp [lower,scale];grind
theorem raise_scale (c : Rat) (v : State) :
    raise (scale c v)=scale c (raise v) := by
  funext i j;simp [raise,scale];grind

def supported (m n : Int) (v : State) : Prop :=
  ∀ i j, (i<0 ∨ m<i ∨ j<0 ∨ n<j) → v i j=0
theorem raise_support (m n : Int) (v : State) (hv : supported m n v) :
    supported m n (raise v) := by
  intro i j h
  unfold raise
  have ha : ((i:Rat)+1)*v (i+1) j=0 := by
    by_cases h' : i= -1
    · subst i;grind
    · have he := hv (i+1) j (by omega)
      rw [he];simp
  have hb : ((j:Rat)+1)*v i (j+1)=0 := by
    by_cases h' : j= -1
    · subst j;grind
    · have he := hv i (j+1) (by omega)
      rw [he];simp
  rw [ha,hb];grind
theorem lower_support (m n : Int) (v : State) (hv : supported m n v) :
    supported m n (lower (m:Rat) (n:Rat) v) := by
  intro i j h
  unfold lower
  have ha : ((m:Rat)-(i:Rat)+1)*v (i-1) j=0 := by
    by_cases h' : i=m+1
    · subst i;grind
    · have he := hv (i-1) j (by omega)
      rw [he];simp
  have hb : ((n:Rat)-(j:Rat)+1)*v i (j-1)=0 := by
    by_cases h' : j=n+1
    · subst j;grind
    · have he := hv i (j-1) (by omega)
      rw [he];simp
  rw [ha,hb];grind

def tower (m n : Rat) (v : State) : Nat → State
  | 0 => v
  | r+1 => lower m n (tower m n v r)
theorem tower_weight (m n h : Rat) (v : State) (hv : H m n v=scale h v) (r : Nat) :
    H m n (tower m n v r)=scale (h-2*(r:Rat)) (tower m n v r) := by
  induction r with
  | zero =>
    simp [tower]
    rw [hv]
    funext i j;simp [scale];grind
  | succ r ih =>
    rw [tower,H_lower,ih,lower_scale]
    funext i j;simp [add,scale];grind

theorem tower_raise (m n h : Rat) (v : State) (hv : H m n v=scale h v)
    (he : raise v=scale 0 v) (r : Nat) :
    raise (tower m n v (r+1))=scale (((r:Rat)+1)*(h-(r:Rat))) (tower m n v r) := by
  induction r with
  | zero =>
    change raise (lower m n v)=scale (((0:Rat)+1)*(h-0)) v
    rw [raise_lower,he,hv,lower_scale]
    funext i j;simp [add,scale];grind
  | succ r ih =>
    rw [tower,raise_lower,ih,lower_scale,tower_weight m n h v hv (r+1)]
    funext i j;simp [add,scale,tower];grind

/- Signed binomial highest vector on the diagonal i+j=k, with zero
   coefficients outside the nonnegative lattice. -/
def highest (k : Nat) : State := fun i j =>
  if 0≤i ∧ 0≤j ∧ i+j=(k:Int) then signedChoose k i.toNat else 0

theorem highest_weight (m n : Rat) (k : Nat) :
    H m n (highest k)=scale (m+n-2*(k:Rat)) (highest k) := by
  funext i j
  unfold H scale highest
  split
  · rename_i h
    have hh : (i:Rat)+(j:Rat)=(k:Rat) := by
      have he := congrArg (fun z : Int => (z:Rat)) h.2.2
      rw [Rat.intCast_natCast] at he
      simpa using he
    rw [hh]
  · simp

theorem highest_annihilated (k : Nat) : raise (highest k)=scale 0 (highest k) := by
  funext i j
  simp only [scale]
  have hz : (0:Rat)*highest k i j=0 := by simp
  rw [hz]
  unfold raise highest
  by_cases hi : 0≤i
  · by_cases hj : 0≤j
    · by_cases hsum : i+j+1=(k:Int)
      · have h1 : 0≤i+1 ∧ 0≤j ∧ (i+1)+j=(k:Int) := by omega
        have h2 : 0≤i ∧ 0≤j+1 ∧ i+(j+1)=(k:Int) := by omega
        simp only [h1,h2]
        have hat : (i+1).toNat=i.toNat+1 := by omega
        have hir : (i.toNat:Rat)=(i:Rat) := by
          have hh := congrArg (fun z : Int => (z:Rat)) (Int.toNat_of_nonneg hi)
          rw [Rat.intCast_natCast] at hh
          exact hh
        have hjr : (j:Rat)+1=(k:Rat)-(i:Rat) := by
          have hh := congrArg (fun z : Int => (z:Rat)) hsum
          rw [Rat.intCast_natCast] at hh
          simp at hh
          grind
        rw [hat,hjr,←hir]
        exact signed_recurrence k i.toNat
      · have h1 : ¬(0≤i+1 ∧ 0≤j ∧ (i+1)+j=(k:Int)) := by omega
        have h2 : ¬(0≤i ∧ 0≤j+1 ∧ i+(j+1)=(k:Int)) := by omega
        simp [h1,h2];grind
    · have h1 : ¬(0≤i+1 ∧ 0≤j ∧ (i+1)+j=(k:Int)) := by omega
      by_cases he : j= -1
      · subst j;simp;grind
      · have h2 : ¬(0≤i ∧ 0≤j+1 ∧ i+(j+1)=(k:Int)) := by omega
        simp [h1,h2];grind
  · have h2 : ¬(0≤i ∧ 0≤j+1 ∧ i+(j+1)=(k:Int)) := by omega
    by_cases he : i= -1
    · subst i;simp;grind
    · have h1 : ¬(0≤i+1 ∧ 0≤j ∧ (i+1)+j=(k:Int)) := by omega
      simp [h1,h2];grind

theorem highest_supported (m n : Int) (k : Nat) (hm : (k:Int)≤m) (hn : (k:Int)≤n) :
    supported m n (highest k) := by
  intro i j h
  have hh : ¬(0≤i ∧ 0≤j ∧ i+j=(k:Int)) := by omega
  simp [highest,hh]

theorem highest_nonzero (k : Nat) : highest k 0 (k:Int)=1 := by
  simp [highest,signedChoose]

/- All intermediate lowering tower vectors are nonzero when the
   highest weight is a natural h and the seed is nonzero. -/
theorem tower_nonzero (m n : Rat) (h : Nat) (v : State)
    (hv : H m n v=scale (h:Rat) v) (he : raise v=scale 0 v)
    (hseed : ∃ i j,v i j≠0) (r : Nat) (hr : r≤h) :
    ∃ i j,tower m n v r i j≠0 := by
  induction r with
  | zero => exact hseed
  | succ r ih =>
    obtain ⟨i,j,hprev⟩ := ih (by omega)
    by_cases hz : ∃ i j,tower m n v (r+1) i j≠0
    · exact hz
    · exfalso
      have hz' : ∀ i j,tower m n v (r+1) i j=0 := by
        intro i j
        by_cases e : tower m n v (r+1) i j=0
        · exact e
        · exact False.elim (hz ⟨i,j,e⟩)
      have hh := congrArg (fun z : State => z i j) (tower_raise m n (h:Rat) v hv he r)
      have hlt : (r:Rat)<(h:Rat) := Rat.natCast_lt_natCast.mpr (by omega)
      have hp : 0<((r:Rat)+1)*((h:Rat)-(r:Rat)) := Rat.mul_pos (by grind) (by grind)
      simp [raise,scale,hz'] at hh
      have hprod : ((r:Rat)+1)*((h:Rat)-(r:Rat))*tower m n v r i j=0 := by
        calc
          _ = 0+0 := hh.symm
          _ = 0 := by grind
      rcases Rat.mul_eq_zero.mp hprod with h0 | h0
      · grind
      · exact hprev h0

def dimensionSum (m n : Int) : Nat → Int
  | 0 => 0
  | k+1 => dimensionSum m n k+m+n-2*(k:Int)+1

theorem dimension_sum_closed (m n : Int) (k : Nat) :
    dimensionSum m n k=(k:Int)*(m+n+2-(k:Int)) := by
  induction k with
  | zero => simp [dimensionSum]
  | succ k ih => rw [dimensionSum,ih];grind

theorem decomposition_dimension (m n : Nat) :
    dimensionSum (m:Int) (n:Int) (min m n+1)=((m:Int)+1)*((n:Int)+1) := by
  rw [dimension_sum_closed]
  by_cases h : m≤n
  · rw [Nat.min_eq_left h];grind
  · rw [Nat.min_eq_right (by omega)];grind

/- Clifford blade signs: belowParity counts lower-index factors;
   signParity adds inversion parity and the negative-signature
   intersections. This mirrors bit-mask runtime blade products. -/
def belowParity (b : Nat) : Nat → Bool
  | 0 => false
  | n+1 => belowParity b n ^^ b.testBit n
def signParity (a b neg : Nat) : Nat → Bool
  | 0 => false
  | n+1 => signParity a b neg n ^^
      (a.testBit n && (belowParity b n ^^ (b.testBit n && neg.testBit n)))

theorem below_xor (a b n : Nat) :
    belowParity (a ^^^ b) n= (belowParity a n ^^ belowParity b n) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [belowParity,Nat.testBit_xor,ih]
    cases belowParity a n <;> cases belowParity b n <;> cases a.testBit n <;> cases b.testBit n <;> decide
theorem parity_left (a b c neg n : Nat) :
    signParity (a ^^^ b) c neg n=(signParity a c neg n ^^ signParity b c neg n) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [signParity,Nat.testBit_xor,ih]
    cases signParity a c neg n <;> cases signParity b c neg n <;>
      cases a.testBit n <;> cases b.testBit n <;>
      cases belowParity c n <;> cases c.testBit n <;> cases neg.testBit n <;> decide
theorem parity_right (a b c neg n : Nat) :
    signParity a (b ^^^ c) neg n=(signParity a b neg n ^^ signParity a c neg n) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [signParity,Nat.testBit_xor,below_xor,ih]
    cases signParity a b neg n <;> cases signParity a c neg n <;>
      cases a.testBit n <;> cases belowParity b n <;> cases belowParity c n <;>
      cases b.testBit n <;> cases c.testBit n <;> cases neg.testBit n <;> decide

theorem parity_cocycle (a b c neg n : Nat) :
    (signParity a b neg n ^^ signParity (a ^^^ b) c neg n)=
    (signParity b c neg n ^^ signParity a (b ^^^ c) neg n) := by
  rw [parity_left,parity_right]
  cases signParity a b neg n <;> cases signParity a c neg n <;> cases signParity b c neg n <;> decide

def bladeProduct (neg n : Nat) (a b : Nat × Bool) : Nat × Bool :=
  (a.1 ^^^ b.1,a.2 ^^ b.2 ^^ signParity a.1 b.1 neg n)

theorem blade_assoc (neg n : Nat) (a b c : Nat × Bool) :
    bladeProduct neg n (bladeProduct neg n a b) c=
      bladeProduct neg n a (bladeProduct neg n b c) := by
  rcases a with ⟨a,x⟩;rcases b with ⟨b,y⟩;rcases c with ⟨c,z⟩
  simp only [bladeProduct,Nat.xor_assoc,Prod.mk.injEq,true_and]
  rw [parity_left,parity_right]
  cases x <;> cases y <;> cases z <;>
   cases signParity a b neg n <;> cases signParity a c neg n <;> cases signParity b c neg n <;> decide

theorem below_zero (n : Nat) : belowParity 0 n=false := by
  induction n with
  | zero => rfl
  | succ n ih => simp [belowParity,ih]
theorem parity_zero_left (b neg n : Nat) : signParity 0 b neg n=false := by
  induction n with
  | zero => rfl
  | succ n ih => simp [signParity,ih]
theorem parity_zero_right (a neg n : Nat) : signParity a 0 neg n=false := by
  induction n with
  | zero => rfl
  | succ n ih => simp [signParity,ih,below_zero]
theorem blade_identity (neg n : Nat) (a : Nat × Bool) :
    bladeProduct neg n (0,false) a=a ∧ bladeProduct neg n a (0,false)=a := by
  cases a;simp [bladeProduct,parity_zero_left,parity_zero_right]

/- Concrete Euclidean Pauli/negative-generator sign regression checks
   use kernel reduction, not externally asserted proof. -/
example : bladeProduct 0 3 (1,false) (2,false)=(3,false) := by decide
example : bladeProduct 0 3 (2,false) (1,false)=(3,true) := by decide
example : bladeProduct 1 1 (1,false) (1,false)=(0,true) := by decide

/- The actual dense coefficient product is the finite bilinear sum of
   signed mask-indexed blade products. -/
def bladeIntSign (a b neg n : Nat) : Int := if signParity a b neg n then -1 else 1
def sumInt (f : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => sumInt f n+f n

theorem sumInt_add (f g : Nat → Int) (n : Nat) :
    sumInt (fun i => f i+g i) n=sumInt f n+sumInt g n := by
  induction n with
  | zero => simp [sumInt]
  | succ n ih => simp [sumInt,ih];omega

def productCoeff (a b : Nat → Int) (neg d k : Nat) : Int :=
  sumInt (fun i => sumInt (fun j =>
    if i ^^^ j=k then bladeIntSign i j neg d*a i*b j else 0) (2^d)) (2^d)

theorem product_add_left (a b c : Nat → Int) (neg d k : Nat) :
    productCoeff (fun i => a i+b i) c neg d k=
      productCoeff a c neg d k+productCoeff b c neg d k := by
  unfold productCoeff
  have he (i : Nat) :
      sumInt (fun j => if i ^^^ j=k then bladeIntSign i j neg d*(a i+b i)*c j else 0) (2^d)=
      sumInt (fun j => if i ^^^ j=k then bladeIntSign i j neg d*a i*c j else 0) (2^d)+
      sumInt (fun j => if i ^^^ j=k then bladeIntSign i j neg d*b i*c j else 0) (2^d) := by
    rw [←sumInt_add]
    have h : (fun j => if i ^^^ j=k then bladeIntSign i j neg d*(a i+b i)*c j else 0)=
        (fun j => (if i ^^^ j=k then bladeIntSign i j neg d*a i*c j else 0)+
          (if i ^^^ j=k then bladeIntSign i j neg d*b i*c j else 0)) := by
      funext j; by_cases hh : i ^^^ j=k <;> simp [hh] <;> grind
    rw [h]
  rw [←sumInt_add]
  congr 1
  funext i
  exact he i

theorem product_add_right (a b c : Nat → Int) (neg d k : Nat) :
    productCoeff a (fun i => b i+c i) neg d k=
      productCoeff a b neg d k+productCoeff a c neg d k := by
  unfold productCoeff
  have he (i : Nat) :
      sumInt (fun j => if i ^^^ j=k then bladeIntSign i j neg d*a i*(b j+c j) else 0) (2^d)=
      sumInt (fun j => if i ^^^ j=k then bladeIntSign i j neg d*a i*b j else 0) (2^d)+
      sumInt (fun j => if i ^^^ j=k then bladeIntSign i j neg d*a i*c j else 0) (2^d) := by
    rw [←sumInt_add]
    have h : (fun j => if i ^^^ j=k then bladeIntSign i j neg d*a i*(b j+c j) else 0)=
        (fun j => (if i ^^^ j=k then bladeIntSign i j neg d*a i*b j else 0)+
          (if i ^^^ j=k then bladeIntSign i j neg d*a i*c j else 0)) := by
      funext j; by_cases hh : i ^^^ j=k <;> simp [hh] <;> grind
    rw [h]
  rw [←sumInt_add]
  congr 1
  funext i
  exact he i

/- Exact Gaussian-integer Pauli basis certificate. Matrix products are
   the same row-major complex pair operations as the runtime. -/
abbrev ZC := Int × Int
def cadd (a b : ZC) : ZC := (a.1+b.1,a.2+b.2)
def cmul (a b : ZC) : ZC := (a.1*b.1-a.2*b.2,a.1*b.2+a.2*b.1)
structure Mat where
  a : ZC
  b : ZC
  c : ZC
  d : ZC
  deriving DecidableEq, Repr
def mm (u v : Mat) : Mat :=
  ⟨cadd (cmul u.a v.a) (cmul u.b v.c), cadd (cmul u.a v.b) (cmul u.b v.d),
   cadd (cmul u.c v.a) (cmul u.d v.c), cadd (cmul u.c v.b) (cmul u.d v.d)⟩
def matI : Mat := ⟨(1,0),(0,0),(0,0),(1,0)⟩
def sigmaX : Mat := ⟨(0,0),(1,0),(1,0),(0,0)⟩
def sigmaY : Mat := ⟨(0,0),(0,-1),(0,1),(0,0)⟩
def sigmaZ : Mat := ⟨(1,0),(0,0),(0,0),(-1,0)⟩
def pauliBlade (a : Nat) : Mat :=
  let X := if a.testBit 0 then sigmaX else matI
  let Y := if a.testBit 1 then sigmaY else matI
  let Z := if a.testBit 2 then sigmaZ else matI
  mm (mm X Y) Z
def cscale (s : Int) (a : ZC) : ZC := (s*a.1,s*a.2)
def matScale (s : Int) (m : Mat) : Mat := ⟨cscale s m.a,cscale s m.b,cscale s m.c,cscale s m.d⟩

theorem pauli_blade_hom :
    ∀ a b : Fin 8, mm (pauliBlade a.val) (pauliBlade b.val)=
      matScale (bladeIntSign a.val b.val 0 3) (pauliBlade (a.val ^^^ b.val)) := by decide

def adjoint (m : Mat) : Mat := ⟨(m.a.1,-m.a.2),(m.c.1,-m.c.2),(m.b.1,-m.b.2),(m.d.1,-m.d.2)⟩
def grade3 (a : Nat) : Nat :=
  (if a.testBit 0 then 1 else 0)+(if a.testBit 1 then 1 else 0)+(if a.testBit 2 then 1 else 0)
def revSign3 (a : Nat) : Int := if (grade3 a*(grade3 a-1)/2)%2=0 then 1 else -1
theorem pauli_blade_reversion :
    ∀ a : Fin 8, adjoint (pauliBlade a.val)=matScale (revSign3 a.val) (pauliBlade a.val) := by decide


-- The even Cl(3,0) coordinates R=a-b e23+c e13-d e12.
-- This is a finite coefficient specification of the implementation's sandwich.
abbrev Rotor := Int × Int × Int × Int
def rnorm (q : Rotor) : Int :=
  let (a,b,c,d) := q
  a*a+b*b+c*c+d*d
def rrev (q : Rotor) : Rotor :=
  let (a,b,c,d) := q
  (a,-b,-c,-d)
def rneg (q : Rotor) : Rotor :=
  let (a,b,c,d) := q
  (-a,-b,-c,-d)
def rprod (p q : Rotor) : Rotor :=
  let (a,b,c,d) := p
  let (e,f,g,h) := q
  (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
def rblade (q : Rotor) (i : Nat) : Int :=
  let (a,b,c,d) := q
  if i=0 then a else if i=3 then -d else if i=5 then c else if i=6 then -b else 0
def rrow0 (q : Rotor) : Int × Int × Int :=
  let (a,b,c,d) := q
  (a*a+b*b-c*c-d*d,2*(b*c-a*d),2*(b*d+a*c))
def rrow1 (q : Rotor) : Int × Int × Int :=
  let (a,b,c,d) := q
  (2*(b*c+a*d),a*a-b*b+c*c-d*d,2*(c*d-a*b))
def rrow2 (q : Rotor) : Int × Int × Int :=
  let (a,b,c,d) := q
  (2*(b*d-a*c),2*(c*d+a*b),a*a-b*b-c*c+d*d)
def rdot (x y : Int × Int × Int) : Int :=
  let (a,b,c) := x
  let (e,f,g) := y
  a*e+b*f+c*g
def raction (q : Rotor) (v : Int × Int × Int) : Int × Int × Int :=
  (rdot (rrow0 q) v,rdot (rrow1 q) v,rdot (rrow2 q) v)
theorem rnorm_rev (a b c d : Int) : rnorm (rrev (a,b,c,d))=rnorm (a,b,c,d) := by
  simp [rnorm,rrev]; grind
theorem rnorm_product (a b c d e f g h : Int) :
    rnorm (rprod (a,b,c,d) (e,f,g,h))=rnorm (a,b,c,d)*rnorm (e,f,g,h) := by
  simp [rnorm,rprod]; grind
theorem rprod_reverse (a b c d : Int) :
    rprod (a,b,c,d) (rrev (a,b,c,d))=(rnorm (a,b,c,d),0,0,0) := by
  simp [rprod,rrev,rnorm]; grind
theorem rrows_sign (a b c d : Int) :
    rrow0 (rneg (a,b,c,d))=rrow0 (a,b,c,d) ∧
    rrow1 (rneg (a,b,c,d))=rrow1 (a,b,c,d) ∧
    rrow2 (rneg (a,b,c,d))=rrow2 (a,b,c,d) := by
  simp [rrow0,rrow1,rrow2,rneg]; grind
theorem rrow0_norm (a b c d : Int) :
    rdot (rrow0 (a,b,c,d)) (rrow0 (a,b,c,d))=rnorm (a,b,c,d)^2 := by
  simp [rdot,rrow0,rnorm]; grind
theorem rrow1_norm (a b c d : Int) :
    rdot (rrow1 (a,b,c,d)) (rrow1 (a,b,c,d))=rnorm (a,b,c,d)^2 := by
  simp [rdot,rrow1,rnorm]; grind
theorem rrow2_norm (a b c d : Int) :
    rdot (rrow2 (a,b,c,d)) (rrow2 (a,b,c,d))=rnorm (a,b,c,d)^2 := by
  simp [rdot,rrow2,rnorm]; grind
theorem rrows01_orthogonal (a b c d : Int) :
    rdot (rrow0 (a,b,c,d)) (rrow1 (a,b,c,d))=0 := by
  simp [rdot,rrow0,rrow1]; grind
theorem rrows02_orthogonal (a b c d : Int) :
    rdot (rrow0 (a,b,c,d)) (rrow2 (a,b,c,d))=0 := by
  simp [rdot,rrow0,rrow2]; grind
theorem rrows12_orthogonal (a b c d : Int) :
    rdot (rrow1 (a,b,c,d)) (rrow2 (a,b,c,d))=0 := by
  simp [rdot,rrow1,rrow2]; grind
def rdet (q : Rotor) : Int :=
  let (a,b,c) := rrow0 q
  let (d,e,f) := rrow1 q
  let (g,h,i) := rrow2 q
  a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
theorem rdet_norm (a b c d : Int) : rdet (a,b,c,d)=rnorm (a,b,c,d)^3 := by
  simp [rdet,rrow0,rrow1,rrow2,rnorm]; grind
theorem raction_composition (a b c d e f g h x y z : Int) :
    raction (rprod (a,b,c,d) (e,f,g,h)) (x,y,z)=
      raction (a,b,c,d) (raction (e,f,g,h) (x,y,z)) := by
  simp [raction,rprod,rrow0,rrow1,rrow2,rdot]; grind
theorem raction_sign (a b c d x y z : Int) :
    raction (rneg (a,b,c,d)) (x,y,z)=raction (a,b,c,d) (x,y,z) := by
  obtain ⟨h0,h1,h2⟩ := rrows_sign a b c d
  simp only [raction,h0,h1,h2]
theorem raction_inverse (a b c d x y z : Int) :
    raction (rrev (a,b,c,d)) (raction (a,b,c,d) (x,y,z)) =
      (rnorm (a,b,c,d)^2*x,rnorm (a,b,c,d)^2*y,rnorm (a,b,c,d)^2*z) := by
  simp [raction,rrev,rrow0,rrow1,rrow2,rnorm,rdot]; grind

-- Closed eight-mask coefficient reduction from the inherited kernel.
-- Kernel reduction in each change fixes the literal XOR index and sign;
-- only zero terms of the two exact finite sums are subsequently removed.
theorem productCoeff3_0 (f g : Nat → Int) :
    productCoeff f g 0 3 0 = (1:Int)*f 0*g 0+(1:Int)*f 1*g 1+(1:Int)*f 2*g 2+(-1:Int)*f 3*g 3+(1:Int)*f 4*g 4+(-1:Int)*f 5*g 5+(-1:Int)*f 6*g 6+(-1:Int)*f 7*g 7 := by
  change (((((((((0:Int)+(((((((((0:Int)+((1:Int)*f 0*g 0))+(0))+(0))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+((1:Int)*f 1*g 1))+(0))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+((1:Int)*f 2*g 2))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+((-1:Int)*f 3*g 3))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+((1:Int)*f 4*g 4))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+((-1:Int)*f 5*g 5))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+(0))+((-1:Int)*f 6*g 6))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+(0))+(0))+((-1:Int)*f 7*g 7))) = _
  simp only [Int.zero_add,Int.add_zero]
theorem productCoeff3_1 (f g : Nat → Int) :
    productCoeff f g 0 3 1 = (1:Int)*f 0*g 1+(1:Int)*f 1*g 0+(-1:Int)*f 2*g 3+(1:Int)*f 3*g 2+(-1:Int)*f 4*g 5+(1:Int)*f 5*g 4+(-1:Int)*f 6*g 7+(-1:Int)*f 7*g 6 := by
  change (((((((((0:Int)+(((((((((0:Int)+(0))+((1:Int)*f 0*g 1))+(0))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+((1:Int)*f 1*g 0))+(0))+(0))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+((-1:Int)*f 2*g 3))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+((1:Int)*f 3*g 2))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+((-1:Int)*f 4*g 5))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+((1:Int)*f 5*g 4))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+(0))+(0))+((-1:Int)*f 6*g 7)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+(0))+((-1:Int)*f 7*g 6))+(0))) = _
  simp only [Int.zero_add,Int.add_zero]
theorem productCoeff3_2 (f g : Nat → Int) :
    productCoeff f g 0 3 2 = (1:Int)*f 0*g 2+(1:Int)*f 1*g 3+(1:Int)*f 2*g 0+(-1:Int)*f 3*g 1+(-1:Int)*f 4*g 6+(1:Int)*f 5*g 7+(1:Int)*f 6*g 4+(1:Int)*f 7*g 5 := by
  change (((((((((0:Int)+(((((((((0:Int)+(0))+(0))+((1:Int)*f 0*g 2))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+((1:Int)*f 1*g 3))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+((1:Int)*f 2*g 0))+(0))+(0))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+((-1:Int)*f 3*g 1))+(0))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+(0))+((-1:Int)*f 4*g 6))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+(0))+(0))+((1:Int)*f 5*g 7)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+((1:Int)*f 6*g 4))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+((1:Int)*f 7*g 5))+(0))+(0))) = _
  simp only [Int.zero_add,Int.add_zero]
theorem productCoeff3_3 (f g : Nat → Int) :
    productCoeff f g 0 3 3 = (1:Int)*f 0*g 3+(1:Int)*f 1*g 2+(-1:Int)*f 2*g 1+(1:Int)*f 3*g 0+(1:Int)*f 4*g 7+(-1:Int)*f 5*g 6+(1:Int)*f 6*g 5+(1:Int)*f 7*g 4 := by
  change (((((((((0:Int)+(((((((((0:Int)+(0))+(0))+(0))+((1:Int)*f 0*g 3))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+((1:Int)*f 1*g 2))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+((-1:Int)*f 2*g 1))+(0))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+((1:Int)*f 3*g 0))+(0))+(0))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+(0))+(0))+((1:Int)*f 4*g 7)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+(0))+((-1:Int)*f 5*g 6))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+((1:Int)*f 6*g 5))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+((1:Int)*f 7*g 4))+(0))+(0))+(0))) = _
  simp only [Int.zero_add,Int.add_zero]
theorem productCoeff3_4 (f g : Nat → Int) :
    productCoeff f g 0 3 4 = (1:Int)*f 0*g 4+(1:Int)*f 1*g 5+(1:Int)*f 2*g 6+(-1:Int)*f 3*g 7+(1:Int)*f 4*g 0+(-1:Int)*f 5*g 1+(-1:Int)*f 6*g 2+(-1:Int)*f 7*g 3 := by
  change (((((((((0:Int)+(((((((((0:Int)+(0))+(0))+(0))+(0))+((1:Int)*f 0*g 4))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+((1:Int)*f 1*g 5))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+(0))+((1:Int)*f 2*g 6))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+(0))+(0))+((-1:Int)*f 3*g 7)))+(((((((((0:Int)+((1:Int)*f 4*g 0))+(0))+(0))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+((-1:Int)*f 5*g 1))+(0))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+((-1:Int)*f 6*g 2))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+((-1:Int)*f 7*g 3))+(0))+(0))+(0))+(0))) = _
  simp only [Int.zero_add,Int.add_zero]
theorem productCoeff3_5 (f g : Nat → Int) :
    productCoeff f g 0 3 5 = (1:Int)*f 0*g 5+(1:Int)*f 1*g 4+(-1:Int)*f 2*g 7+(1:Int)*f 3*g 6+(-1:Int)*f 4*g 1+(1:Int)*f 5*g 0+(-1:Int)*f 6*g 3+(-1:Int)*f 7*g 2 := by
  change (((((((((0:Int)+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+((1:Int)*f 0*g 5))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+((1:Int)*f 1*g 4))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+(0))+(0))+((-1:Int)*f 2*g 7)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+(0))+((1:Int)*f 3*g 6))+(0)))+(((((((((0:Int)+(0))+((-1:Int)*f 4*g 1))+(0))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+((1:Int)*f 5*g 0))+(0))+(0))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+((-1:Int)*f 6*g 3))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+((-1:Int)*f 7*g 2))+(0))+(0))+(0))+(0))+(0))) = _
  simp only [Int.zero_add,Int.add_zero]
theorem productCoeff3_6 (f g : Nat → Int) :
    productCoeff f g 0 3 6 = (1:Int)*f 0*g 6+(1:Int)*f 1*g 7+(1:Int)*f 2*g 4+(-1:Int)*f 3*g 5+(-1:Int)*f 4*g 2+(1:Int)*f 5*g 3+(1:Int)*f 6*g 0+(1:Int)*f 7*g 1 := by
  change (((((((((0:Int)+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+(0))+((1:Int)*f 0*g 6))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+(0))+(0))+((1:Int)*f 1*g 7)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+((1:Int)*f 2*g 4))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+((-1:Int)*f 3*g 5))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+((-1:Int)*f 4*g 2))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+((1:Int)*f 5*g 3))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+((1:Int)*f 6*g 0))+(0))+(0))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+((1:Int)*f 7*g 1))+(0))+(0))+(0))+(0))+(0))+(0))) = _
  simp only [Int.zero_add,Int.add_zero]
theorem productCoeff3_7 (f g : Nat → Int) :
    productCoeff f g 0 3 7 = (1:Int)*f 0*g 7+(1:Int)*f 1*g 6+(-1:Int)*f 2*g 5+(1:Int)*f 3*g 4+(1:Int)*f 4*g 3+(-1:Int)*f 5*g 2+(1:Int)*f 6*g 1+(1:Int)*f 7*g 0 := by
  change (((((((((0:Int)+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+(0))+(0))+((1:Int)*f 0*g 7)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+(0))+((1:Int)*f 1*g 6))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+(0))+((-1:Int)*f 2*g 5))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+(0))+((1:Int)*f 3*g 4))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+(0))+((1:Int)*f 4*g 3))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+(0))+((-1:Int)*f 5*g 2))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+(0))+((1:Int)*f 6*g 1))+(0))+(0))+(0))+(0))+(0))+(0)))+(((((((((0:Int)+((1:Int)*f 7*g 0))+(0))+(0))+(0))+(0))+(0))+(0))+(0))) = _
  simp only [Int.zero_add,Int.add_zero]

def rvector (v : Int × Int × Int) (i : Nat) : Int :=
  let (x,y,z) := v
  if i=1 then x else if i=2 then y else if i=4 then z else 0
def rleft (q : Rotor) (v : Int × Int × Int) (i : Nat) : Int :=
  let (a,b,c,d) := q
  let (x,y,z) := v
  if i=1 then a*x-d*y+c*z else
  if i=2 then a*y+d*x-b*z else
  if i=4 then a*z-c*x+b*y else
  if i=7 then -d*z-c*y-b*x else 0
theorem rprod_coeff0 (a b c d e f g h : Int) :
    productCoeff (rblade (a,b,c,d)) (rblade (e,f,g,h)) 0 3 0 =
      rblade (rprod (a,b,c,d) (e,f,g,h)) 0 := by
  rw [productCoeff3_0]
  simp [rblade,rprod] <;> grind
theorem rleft_coeff0 (a b c d x y z : Int) :
    productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 0 =
      rleft (a,b,c,d) (x,y,z) 0 := by
  rw [productCoeff3_0]
  simp [rblade,rvector,rleft] <;> grind
theorem rprod_coeff1 (a b c d e f g h : Int) :
    productCoeff (rblade (a,b,c,d)) (rblade (e,f,g,h)) 0 3 1 =
      rblade (rprod (a,b,c,d) (e,f,g,h)) 1 := by
  rw [productCoeff3_1]
  simp [rblade,rprod] <;> grind
theorem rleft_coeff1 (a b c d x y z : Int) :
    productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 1 =
      rleft (a,b,c,d) (x,y,z) 1 := by
  rw [productCoeff3_1]
  simp [rblade,rvector,rleft] <;> grind
theorem rprod_coeff2 (a b c d e f g h : Int) :
    productCoeff (rblade (a,b,c,d)) (rblade (e,f,g,h)) 0 3 2 =
      rblade (rprod (a,b,c,d) (e,f,g,h)) 2 := by
  rw [productCoeff3_2]
  simp [rblade,rprod] <;> grind
theorem rleft_coeff2 (a b c d x y z : Int) :
    productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 2 =
      rleft (a,b,c,d) (x,y,z) 2 := by
  rw [productCoeff3_2]
  simp [rblade,rvector,rleft] <;> grind
theorem rprod_coeff3 (a b c d e f g h : Int) :
    productCoeff (rblade (a,b,c,d)) (rblade (e,f,g,h)) 0 3 3 =
      rblade (rprod (a,b,c,d) (e,f,g,h)) 3 := by
  rw [productCoeff3_3]
  simp [rblade,rprod] <;> grind
theorem rleft_coeff3 (a b c d x y z : Int) :
    productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 3 =
      rleft (a,b,c,d) (x,y,z) 3 := by
  rw [productCoeff3_3]
  simp [rblade,rvector,rleft] <;> grind
theorem rprod_coeff4 (a b c d e f g h : Int) :
    productCoeff (rblade (a,b,c,d)) (rblade (e,f,g,h)) 0 3 4 =
      rblade (rprod (a,b,c,d) (e,f,g,h)) 4 := by
  rw [productCoeff3_4]
  simp [rblade,rprod] <;> grind
theorem rleft_coeff4 (a b c d x y z : Int) :
    productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 4 =
      rleft (a,b,c,d) (x,y,z) 4 := by
  rw [productCoeff3_4]
  simp [rblade,rvector,rleft] <;> grind
theorem rprod_coeff5 (a b c d e f g h : Int) :
    productCoeff (rblade (a,b,c,d)) (rblade (e,f,g,h)) 0 3 5 =
      rblade (rprod (a,b,c,d) (e,f,g,h)) 5 := by
  rw [productCoeff3_5]
  simp [rblade,rprod] <;> grind
theorem rleft_coeff5 (a b c d x y z : Int) :
    productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 5 =
      rleft (a,b,c,d) (x,y,z) 5 := by
  rw [productCoeff3_5]
  simp [rblade,rvector,rleft] <;> grind
theorem rprod_coeff6 (a b c d e f g h : Int) :
    productCoeff (rblade (a,b,c,d)) (rblade (e,f,g,h)) 0 3 6 =
      rblade (rprod (a,b,c,d) (e,f,g,h)) 6 := by
  rw [productCoeff3_6]
  simp [rblade,rprod] <;> grind
theorem rleft_coeff6 (a b c d x y z : Int) :
    productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 6 =
      rleft (a,b,c,d) (x,y,z) 6 := by
  rw [productCoeff3_6]
  simp [rblade,rvector,rleft] <;> grind
theorem rprod_coeff7 (a b c d e f g h : Int) :
    productCoeff (rblade (a,b,c,d)) (rblade (e,f,g,h)) 0 3 7 =
      rblade (rprod (a,b,c,d) (e,f,g,h)) 7 := by
  rw [productCoeff3_7]
  simp [rblade,rprod] <;> grind
theorem rleft_coeff7 (a b c d x y z : Int) :
    productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 7 =
      rleft (a,b,c,d) (x,y,z) 7 := by
  rw [productCoeff3_7]
  simp [rblade,rvector,rleft] <;> grind
theorem rsandwich_coeff0 (a b c d x y z : Int) :
    productCoeff (fun i => productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 i)
       (rblade (rrev (a,b,c,d))) 0 3 0 =
       rvector (raction (a,b,c,d) (x,y,z)) 0 := by
  rw [productCoeff3_0]
  simp only [rleft_coeff0,rleft_coeff1,rleft_coeff2,rleft_coeff3,rleft_coeff4,rleft_coeff5,rleft_coeff6,rleft_coeff7]
  simp [rleft,rblade,rrev,rvector,raction,rdot,rrow0,rrow1,rrow2] <;> grind
theorem rsandwich_coeff1 (a b c d x y z : Int) :
    productCoeff (fun i => productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 i)
       (rblade (rrev (a,b,c,d))) 0 3 1 =
       rvector (raction (a,b,c,d) (x,y,z)) 1 := by
  rw [productCoeff3_1]
  simp only [rleft_coeff0,rleft_coeff1,rleft_coeff2,rleft_coeff3,rleft_coeff4,rleft_coeff5,rleft_coeff6,rleft_coeff7]
  simp [rleft,rblade,rrev,rvector,raction,rdot,rrow0,rrow1,rrow2] <;> grind
theorem rsandwich_coeff2 (a b c d x y z : Int) :
    productCoeff (fun i => productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 i)
       (rblade (rrev (a,b,c,d))) 0 3 2 =
       rvector (raction (a,b,c,d) (x,y,z)) 2 := by
  rw [productCoeff3_2]
  simp only [rleft_coeff0,rleft_coeff1,rleft_coeff2,rleft_coeff3,rleft_coeff4,rleft_coeff5,rleft_coeff6,rleft_coeff7]
  simp [rleft,rblade,rrev,rvector,raction,rdot,rrow0,rrow1,rrow2] <;> grind
theorem rsandwich_coeff3 (a b c d x y z : Int) :
    productCoeff (fun i => productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 i)
       (rblade (rrev (a,b,c,d))) 0 3 3 =
       rvector (raction (a,b,c,d) (x,y,z)) 3 := by
  rw [productCoeff3_3]
  simp only [rleft_coeff0,rleft_coeff1,rleft_coeff2,rleft_coeff3,rleft_coeff4,rleft_coeff5,rleft_coeff6,rleft_coeff7]
  simp [rleft,rblade,rrev,rvector,raction,rdot,rrow0,rrow1,rrow2] <;> grind
theorem rsandwich_coeff4 (a b c d x y z : Int) :
    productCoeff (fun i => productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 i)
       (rblade (rrev (a,b,c,d))) 0 3 4 =
       rvector (raction (a,b,c,d) (x,y,z)) 4 := by
  rw [productCoeff3_4]
  simp only [rleft_coeff0,rleft_coeff1,rleft_coeff2,rleft_coeff3,rleft_coeff4,rleft_coeff5,rleft_coeff6,rleft_coeff7]
  simp [rleft,rblade,rrev,rvector,raction,rdot,rrow0,rrow1,rrow2] <;> grind
theorem rsandwich_coeff5 (a b c d x y z : Int) :
    productCoeff (fun i => productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 i)
       (rblade (rrev (a,b,c,d))) 0 3 5 =
       rvector (raction (a,b,c,d) (x,y,z)) 5 := by
  rw [productCoeff3_5]
  simp only [rleft_coeff0,rleft_coeff1,rleft_coeff2,rleft_coeff3,rleft_coeff4,rleft_coeff5,rleft_coeff6,rleft_coeff7]
  simp [rleft,rblade,rrev,rvector,raction,rdot,rrow0,rrow1,rrow2] <;> grind
theorem rsandwich_coeff6 (a b c d x y z : Int) :
    productCoeff (fun i => productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 i)
       (rblade (rrev (a,b,c,d))) 0 3 6 =
       rvector (raction (a,b,c,d) (x,y,z)) 6 := by
  rw [productCoeff3_6]
  simp only [rleft_coeff0,rleft_coeff1,rleft_coeff2,rleft_coeff3,rleft_coeff4,rleft_coeff5,rleft_coeff6,rleft_coeff7]
  simp [rleft,rblade,rrev,rvector,raction,rdot,rrow0,rrow1,rrow2] <;> grind
theorem rsandwich_coeff7 (a b c d x y z : Int) :
    productCoeff (fun i => productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 i)
       (rblade (rrev (a,b,c,d))) 0 3 7 =
       rvector (raction (a,b,c,d) (x,y,z)) 7 := by
  rw [productCoeff3_7]
  simp only [rleft_coeff0,rleft_coeff1,rleft_coeff2,rleft_coeff3,rleft_coeff4,rleft_coeff5,rleft_coeff6,rleft_coeff7]
  simp [rleft,rblade,rrev,rvector,raction,rdot,rrow0,rrow1,rrow2] <;> grind
theorem rprod_all_coefficients (a b c d e f g u : Int) (k : Fin 8) :
    productCoeff (rblade (a,b,c,d)) (rblade (e,f,g,u)) 0 3 k.val = rblade (rprod (a,b,c,d) (e,f,g,u)) k.val := by
  have hk : k.val=0 ∨ k.val=1 ∨ k.val=2 ∨ k.val=3 ∨ k.val=4 ∨ k.val=5 ∨ k.val=6 ∨ k.val=7 := by omega
  rcases hk with h|h|h|h|h|h|h|h <;> rw [h] <;> first
    | exact rprod_coeff0 a b c d e f g u
    | exact rprod_coeff1 a b c d e f g u
    | exact rprod_coeff2 a b c d e f g u
    | exact rprod_coeff3 a b c d e f g u
    | exact rprod_coeff4 a b c d e f g u
    | exact rprod_coeff5 a b c d e f g u
    | exact rprod_coeff6 a b c d e f g u
    | exact rprod_coeff7 a b c d e f g u
theorem rsandwich_all_coefficients (a b c d x y z : Int) (k : Fin 8) :
    productCoeff (fun i => productCoeff (rblade (a,b,c,d)) (rvector (x,y,z)) 0 3 i) (rblade (rrev (a,b,c,d))) 0 3 k.val = rvector (raction (a,b,c,d) (x,y,z)) k.val := by
  have hk : k.val=0 ∨ k.val=1 ∨ k.val=2 ∨ k.val=3 ∨ k.val=4 ∨ k.val=5 ∨ k.val=6 ∨ k.val=7 := by omega
  rcases hk with h|h|h|h|h|h|h|h <;> rw [h] <;> first
    | exact rsandwich_coeff0 a b c d x y z
    | exact rsandwich_coeff1 a b c d x y z
    | exact rsandwich_coeff2 a b c d x y z
    | exact rsandwich_coeff3 a b c d x y z
    | exact rsandwich_coeff4 a b c d x y z
    | exact rsandwich_coeff5 a b c d x y z
    | exact rsandwich_coeff6 a b c d x y z
    | exact rsandwich_coeff7 a b c d x y z
end MathKit.Sl2Clifford
