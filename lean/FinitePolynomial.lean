import Std
namespace MathKit.FinitePolynomial
open Lean.Grind

/- Bounded graded lex ordering x>y. A score with stride 13
   agrees with grlex throughout the admitted total degree ≤12,
   and strictly decreases under an actual division step. -/
structure Monomial where
  x : Nat
  y : Nat
  deriving DecidableEq, Repr
def degree (a : Monomial) := a.x+a.y
def score (a : Monomial) := 13*degree a+a.x
def grlexLess (a b : Monomial) := degree a<degree b ∨ degree a=degree b ∧ a.x<b.x
def shift (a b : Monomial) : Monomial := ⟨a.x+b.x,a.y+b.y⟩
def divides (a b : Monomial) := a.x≤b.x ∧ a.y≤b.y
def difference (a b : Monomial) : Monomial := ⟨b.x-a.x,b.y-a.y⟩
def lcmMon (a b : Monomial) : Monomial := ⟨max a.x b.x,max a.y b.y⟩

theorem score_order (a b : Monomial) (ha : degree a≤12) (hb : degree b≤12) :
    score a<score b ↔ grlexLess a b := by
  unfold score grlexLess degree at *;omega
theorem score_shift (a b : Monomial) : score (shift a b)=score a+score b := by
  simp [score,degree,shift];omega
theorem shift_order (a b c : Monomial) (h : score a<score b) :
    score (shift a c)<score (shift b c) := by rw [score_shift,score_shift];omega
theorem score_bound (a : Monomial) (h : degree a≤12) : score a≤168 := by
  unfold score degree at *;omega
theorem divisor_shift (a b : Monomial) (h : divides a b) : shift a (difference a b)=b := by
  cases a;cases b;unfold divides shift difference at *;simp at *;constructor <;> omega
theorem lcm_divides (a b : Monomial) : divides a (lcmMon a b) ∧ divides b (lcmMon a b) := by
  simp [divides,lcmMon,Nat.le_max_left,Nat.le_max_right]

/- Coefficient arithmetic is represented by raw integers and congruence
   modulo p; runtime stores canonical residues. -/
def congr (p a b : Int) : Prop := p ∣ a-b
theorem congr_refl (p a : Int) : congr p a a := by unfold congr; simp
theorem congr_symm (p a b : Int) (h : congr p a b) : congr p b a := by
  obtain ⟨k,hk⟩ := h
  exact ⟨-k,by grind⟩
theorem congr_trans (p a b c : Int) (h1 : congr p a b) (h2 : congr p b c) : congr p a c := by
  obtain ⟨u,hu⟩ := h1;obtain ⟨v,hv⟩ := h2
  exact ⟨u+v,by grind⟩
theorem congr_add (p a b c d : Int) (h1 : congr p a b) (h2 : congr p c d) : congr p (a+c) (b+d) := by
  obtain ⟨u,hu⟩ := h1;obtain ⟨v,hv⟩ := h2
  exact ⟨u+v,by grind⟩
theorem congr_sub (p a b c d : Int) (h1 : congr p a b) (h2 : congr p c d) : congr p (a-c) (b-d) := by
  obtain ⟨u,hu⟩ := h1;obtain ⟨v,hv⟩ := h2
  exact ⟨u-v,by grind⟩
theorem congr_mul (p a b c d : Int) (h1 : congr p a b) (h2 : congr p c d) : congr p (a*c) (b*d) := by
  obtain ⟨u,hu⟩ := h1;obtain ⟨v,hv⟩ := h2
  exact ⟨u*c+b*v,by grind⟩
theorem congr_emod (p a b : Int) : congr p a b ↔ a%p=b%p := by
  unfold congr
  rw [Int.emod_eq_emod_iff_emod_sub_eq_zero]
  exact ⟨Int.emod_eq_zero_of_dvd,Int.dvd_of_emod_eq_zero⟩
theorem canonical_congr (p a : Int) : congr p (a%p) a := by
  apply (congr_emod p _ _).mpr
  simp

/- Exact formal bivariate coefficient convolution. The finite
   coefficient at (x,y) is a sum over i≤x,j≤y. -/
abbrev Poly := Nat → Nat → Int
def sumInt (f : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => sumInt f n+f n
theorem sum_zero (n : Nat) : sumInt (fun _ => 0) n=0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [sumInt,ih]
theorem sum_add (f g : Nat → Int) (n : Nat) :
    sumInt (fun i => f i+g i) n=sumInt f n+sumInt g n := by
  induction n with
  | zero => simp [sumInt]
  | succ n ih => simp [sumInt,ih];omega
theorem sum_congr (f g : Nat → Int) (n : Nat) (h : ∀ i<n,f i=g i) :
    sumInt f n=sumInt g n := by
  induction n with
  | zero => rfl
  | succ n ih => rw [sumInt,sumInt,ih (fun i hi => h i (by omega)),h n (by omega)]
theorem sum_single (f : Nat → Int) (j n : Nat) :
    sumInt (fun i => if i=j then f i else 0) n=if j<n then f j else 0 := by
  induction n with
  | zero => simp [sumInt]
  | succ n ih =>
    rw [sumInt,ih]
    by_cases h : n=j
    · subst j;simp
    · by_cases h' : j<n
      · have hn : j<n+1 := by omega
        simp [h,h',hn]
      · have hn : ¬j<n+1 := by omega
        simp [h,h',hn]

def monomial (u v : Nat) (c : Int) : Poly :=
  fun x y => if x=u ∧ y=v then c else 0
def addP (a b : Poly) : Poly := fun x y => a x y+b x y
def subP (a b : Poly) : Poly := fun x y => a x y-b x y
def modP (p : Int) (a : Poly) : Poly := fun x y => a x y%p
def conv (a b : Poly) : Poly := fun x y =>
  sumInt (fun i => sumInt (fun j => a i j*b (x-i) (y-j)) (y+1)) (x+1)
def shiftP (g : Poly) (u v : Nat) (c : Int) : Poly :=
  fun x y => if u≤x ∧ v≤y then c*g (x-u) (y-v) else 0

theorem monomial_conv (g : Poly) (u v : Nat) (c : Int) :
    conv (monomial u v c) g=shiftP g u v c := by
  funext x y
  unfold conv shiftP
  have he (i : Nat) :
      sumInt (fun j => monomial u v c i j*g (x-i) (y-j)) (y+1)=
        if i=u then (if v<y+1 then c*g (x-i) (y-v) else 0) else 0 := by
    by_cases h : i=u
    · subst i
      have hh : (fun j => monomial u v c u j*g (x-u) (y-j)) =
          (fun j => if j=v then c*g (x-u) (y-j) else 0) := by
        funext j;by_cases he : j=v <;> simp [monomial,he]
      rw [hh,sum_single];simp
    · have hh : (fun j => monomial u v c i j*g (x-i) (y-j))=(fun _ => 0) := by
        funext j;simp [monomial,h]
      rw [hh,sum_zero];simp [h]
  have heq : (fun i => sumInt (fun j => monomial u v c i j*g (x-i) (y-j)) (y+1))=
      (fun i => if i=u then (if v<y+1 then c*g (x-i) (y-v) else 0) else 0) := by
    funext i;exact he i
  rw [heq,sum_single]
  by_cases hu : u≤x <;> by_cases hv : v≤y <;>
    simp [hu,hv,show (u<x+1)↔u≤x by omega,show (v<y+1)↔v≤y by omega]

theorem conv_add_left (a b g : Poly) : conv (addP a b) g=addP (conv a g) (conv b g) := by
  funext x y
  unfold conv addP
  rw [←sum_add]
  apply sum_congr
  intro i _
  rw [←sum_add]
  apply sum_congr
  intro j _
  grind

def polyCongr (p : Int) (a b : Poly) : Prop := ∀ x y, congr p (a x y) (b x y)
theorem division_step_invariant (p : Int) (h q g rest : Poly) (u v : Nat) (c : Int) :
    polyCongr p
      (addP (addP (modP p (subP h (shiftP g u v c))) (conv (addP q (monomial u v c)) g)) rest)
      (addP (addP h (conv q g)) rest) := by
  intro x y
  have heq := conv_add_left q (monomial u v c) g
  rw [heq,monomial_conv]
  unfold addP modP subP
  have he := canonical_congr p (h x y-shiftP g u v c x y)
  have hh := congr_add p _ _ _ _ he (congr_refl p (conv q g x y+shiftP g u v c x y))
  have hi := congr_add p _ _ _ _ hh (congr_refl p (rest x y))
  have hj : h x y-shiftP g u v c x y+(conv q g x y+shiftP g u v c x y)+rest x y=h x y+conv q g x y+rest x y := by omega
  rwa [hj] at hi

theorem move_remainder_invariant (p : Int) (h r acc : Poly) (u v : Nat) (c : Int) :
    polyCongr p (addP (addP (modP p (subP h (monomial u v c))) (addP r (monomial u v c))) acc)
      (addP (addP h r) acc) := by
  intro x y;unfold addP modP subP
  have he := canonical_congr p (h x y-monomial u v c x y)
  have hh := congr_add p _ _ _ _ he (congr_refl p (r x y+monomial u v c x y))
  have hi := congr_add p _ _ _ _ hh (congr_refl p (acc x y))
  have hj : h x y-monomial u v c x y+(r x y+monomial u v c x y)+acc x y=h x y+r x y+acc x y := by omega
  rwa [hj] at hi

theorem leading_cancel (p c lc factor : Int) (h : c%p=(factor*lc)%p) :
    (c-factor*lc)%p=0 := (Int.emod_eq_emod_iff_emod_sub_eq_zero).mp h

/- Strict leading descent: after canceling the top coefficient and
   shifting a divisor with no higher terms, every nonzero coefficient
   in the updated residual has a strictly smaller graded-lex score. -/
def supportedAtMost (f : Poly) (p : Int) (k : Nat) : Prop :=
    ∀ x y,score ⟨x,y⟩>k → f x y%p=0

theorem shift_support (g : Poly) (p : Int) (u v k : Nat) (c : Int)
    (h : supportedAtMost g p k) :
    supportedAtMost (shiftP g u v c) p (k+score ⟨u,v⟩) := by
  intro x y hxy
  unfold shiftP
  split
  · rename_i hdiv
    have he : score ⟨x-u,y-v⟩+score ⟨u,v⟩=score ⟨x,y⟩ := by
      simp [score,degree]
      omega
    have hz := h (x-u) (y-v) (by omega)
    rw [Int.mul_emod,hz];simp
  · simp

theorem residual_descends (f g : Poly) (p : Int) (m : Monomial)
    (hf : supportedAtMost f p (score m)) (hg : supportedAtMost g p (score m))
    (hc : f m.x m.y%p=g m.x m.y%p)
    (hun : ∀ x y,score ⟨x,y⟩=score m → x=m.x ∧ y=m.y) :
    ∀ x y,score ⟨x,y⟩≥score m → (subP f g x y)%p=0 := by
  intro x y h
  by_cases he : score ⟨x,y⟩=score m
  · obtain ⟨hx,hy⟩ := hun x y he
    subst x;subst y
    exact (Int.emod_eq_emod_iff_emod_sub_eq_zero).mp hc
  · have hgt : score ⟨x,y⟩>score m := by omega
    have ha:=hf x y hgt;have hb:=hg x y hgt
    unfold subP
    apply (Int.emod_eq_emod_iff_emod_sub_eq_zero).mp
    rw [ha,hb]

theorem bounded_score_injective (a b : Monomial) (ha : degree a≤12) (hb : degree b≤12)
    (h : score a=score b) : a=b := by
  cases a;cases b;unfold score degree at *;simp at *;constructor <;> omega

/- A finite formal ideal trace builds exactly from seed polynomials
   using monomial multiplication, addition, subtraction, scalar
   reduction and coefficient congruence. This is the algebra of the
   runtime construction DAG and quotient certificate. -/
inductive IdealTrace (p : Int) (seeds : List Poly) : Poly → Prop where
  | seed (a : Poly) : a∈seeds → IdealTrace p seeds a
  | add (a b : Poly) : IdealTrace p seeds a → IdealTrace p seeds b → IdealTrace p seeds (addP a b)
  | sub (a b : Poly) : IdealTrace p seeds a → IdealTrace p seeds b → IdealTrace p seeds (subP a b)
  | mulMon (a : Poly) (u v : Nat) (c : Int) : IdealTrace p seeds a → IdealTrace p seeds (shiftP a u v c)
  | normalize (a b : Poly) : IdealTrace p seeds a → polyCongr p b a → IdealTrace p seeds b

theorem s_polynomial_trace (p : Int) (seeds : List Poly) (a b : Poly) (u v x y : Nat) (c d : Int)
    (ha : IdealTrace p seeds a) (hb : IdealTrace p seeds b) :
    IdealTrace p seeds (subP (shiftP a u v c) (shiftP b x y d)) :=
  IdealTrace.sub _ _ (IdealTrace.mulMon _ _ _ _ ha) (IdealTrace.mulMon _ _ _ _ hb)
theorem remainder_trace (p : Int) (seeds : List Poly) (s g : Poly) (u v : Nat) (c : Int)
    (hs : IdealTrace p seeds s) (hg : IdealTrace p seeds g) :
    IdealTrace p seeds (subP s (shiftP g u v c)) :=
  IdealTrace.sub _ _ hs (IdealTrace.mulMon _ _ _ _ hg)
theorem monic_trace (p : Int) (seeds : List Poly) (a : Poly) (c : Int) (h : IdealTrace p seeds a) :
    IdealTrace p seeds (modP p (shiftP a 0 0 c)) := by
  apply IdealTrace.normalize _ _ (IdealTrace.mulMon _ _ _ _ h)
  intro x y;exact canonical_congr p _

/- Quadratic quotient t²+u t+v=0 over raw integer coefficients,
   followed by exact coefficient reduction mod p. -/
structure Elem where
  a : Int
  b : Int
  deriving DecidableEq, Repr
def mulE (v u : Int) (a b : Elem) : Elem :=
  ⟨a.a*b.a-v*a.b*b.b,a.a*b.b+a.b*b.a-u*a.b*b.b⟩
def addE (a b : Elem) : Elem := ⟨a.a+b.a,a.b+b.b⟩
def scaleE (a : Elem) (z : Int) : Elem := ⟨a.a*z,a.b*z⟩
def conj (u : Int) (a : Elem) : Elem := ⟨a.a-u*a.b,-a.b⟩
def norm (v u : Int) (a : Elem) : Int := a.a*a.a-u*a.a*a.b+v*a.b*a.b
def trace (u : Int) (a : Elem) : Int := 2*a.a-u*a.b
def reduceE (p : Int) (a : Elem) : Elem := ⟨a.a%p,a.b%p⟩
def congrE (p : Int) (a b : Elem) : Prop := congr p a.a b.a ∧ congr p a.b b.b

theorem quotient_assoc (v u : Int) (a b c : Elem) :
    mulE v u (mulE v u a b) c=mulE v u a (mulE v u b c) := by
  cases a;cases b;cases c;simp [mulE];constructor <;> grind
theorem quotient_comm (v u : Int) (a b : Elem) : mulE v u a b=mulE v u b a := by
  cases a;cases b;simp [mulE];constructor <;> grind
theorem quotient_distrib (v u : Int) (a b c : Elem) :
    mulE v u (addE a b) c=addE (mulE v u a c) (mulE v u b c) := by
  cases a;cases b;cases c;simp [mulE,addE];constructor <;> grind
theorem quotient_relation (v u : Int) :
    mulE v u ⟨0,1⟩ ⟨0,1⟩=⟨-v,-u⟩ := by simp [mulE]
theorem conjugate_twice (u : Int) (a : Elem) : conj u (conj u a)=a := by
  cases a;simp [conj];grind
theorem conjugate_mul (v u : Int) (a b : Elem) :
    conj u (mulE v u a b)=mulE v u (conj u a) (conj u b) := by
  cases a;cases b;simp [conj,mulE];constructor <;> grind
theorem norm_product (v u : Int) (a b : Elem) :
    norm v u (mulE v u a b)=norm v u a*norm v u b := by
  cases a;cases b;simp [norm,mulE];grind
theorem norm_conjugate (v u : Int) (a : Elem) : mulE v u a (conj u a)=⟨norm v u a,0⟩ := by
  cases a;simp [mulE,conj,norm];constructor <;> grind
theorem trace_conjugate (u : Int) (a : Elem) : addE a (conj u a)=⟨trace u a,0⟩ := by
  cases a;simp [addE,conj,trace];constructor <;> grind
theorem reduction_congr (p : Int) (a : Elem) : congrE p (reduceE p a) a := by
  exact ⟨canonical_congr p _,canonical_congr p _⟩
theorem inverse_certificate (p v u z : Int) (a : Elem) (h : congr p (norm v u a*z) 1) :
    congrE p (reduceE p (mulE v u a (scaleE (conj u a) z))) ⟨1,0⟩ := by
  have he : mulE v u a (scaleE (conj u a) z)=⟨norm v u a*z,0⟩ := by
    cases a;simp [mulE,scaleE,conj,norm];constructor <;> grind
  rw [he];exact ⟨congr_trans p _ _ _ (canonical_congr p _) h,congr_trans p _ _ _ (canonical_congr p _) (congr_refl p _)⟩

/- If a norm vanished and the linear coefficient were a unit, the
   root-exclusion guard would be contradicted. The identity is
   b²*(r²+u*r+v)=N+(b*r+a)*(b*r-a+u*b). -/
theorem root_identity (a b u v r : Int) :
    b*b*(r*r+u*r+v)=norm v u ⟨a,b⟩+(b*r+a)*(b*r-a+u*b) := by
  unfold norm;simp;grind
theorem norm_zero_root (p a b u v r z : Int)
    (hn : p ∣ norm v u ⟨a,b⟩) (hr : p ∣ b*r+a) (hb : p ∣ b*z-1) :
    p ∣ r*r+u*r+v := by
  obtain ⟨i,hi⟩ := hn;obtain ⟨j,hj⟩ := hr;obtain ⟨k,hk⟩ := hb
  have he := root_identity a b u v r
  refine ⟨z*z*(i+j*(b*r-a+u*b))-(2*k+p*k*k)*(r*r+u*r+v),?_⟩
  have h1 : b*b*(r*r+u*r+v)=p*(i+j*(b*r-a+u*b)) := by grind
  have h2 : b*z=1+p*k := by grind
  have h3 := congrArg (fun t : Int => z*z*t) h1
  have h4 := congrArg (fun t : Int => t*t*(r*r+u*r+v)) h2
  grind
theorem scalar_norm_unit_nonzero (p a z : Int) (hp : 2≤p) (hb : p∣a*z-1) :
    ¬p∣a*a := by
  intro hn
  obtain ⟨i,hi⟩:=hn;obtain ⟨k,hk⟩:=hb
  have h2 : a*z=1+p*k := by grind
  have h3 := congrArg (fun t : Int => z*z*t) hi
  have h4 := congrArg (fun t : Int => t*t) h2
  have he : p∣1 := ⟨z*z*i-2*k-p*k*k,by grind⟩
  have hh := Int.emod_eq_zero_of_dvd he
  have h1 := Int.emod_eq_of_lt (a:=1) (b:=p) (by omega) (by omega)
  omega

def supportedPrime (p : Nat) : Bool := [2,3,5,7,11,13,17,19,23,29,31].contains p
def invSearch (p a : Nat) : Option Nat := (List.range p).find? (fun i => (a*i)%p==1)
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
def unitCheck (p a : Nat) : Bool :=
  if supportedPrime p && a>0 && a<p then
    match invSearch p a with
    | none => false
    | some i => (a*i)%p==1
  else true

theorem unit_search_certificate : (List.range 32).all (fun p => (List.range 32).all (unitCheck p)) = true := by decide

end MathKit.FinitePolynomial
