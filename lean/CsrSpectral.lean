import Std
open Lean.Grind
namespace MathKit.CsrSpectral

def sumR {α : Type} (f : α→Rat) : List α→Rat
  | []=>0
  | x::xs=>f x+sumR f xs

theorem sum_append {α : Type} (f : α→Rat) (xs ys : List α) :
    sumR f (xs++ys)=sumR f xs+sumR f ys := by
  induction xs with
  | nil=>simp [sumR];grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_add {α : Type} (f g : α→Rat) (xs : List α) :
    sumR (fun x=>f x+g x) xs=sumR f xs+sumR g xs := by
  induction xs with
  | nil=>simp [sumR];grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_sub {α : Type} (f g : α→Rat) (xs : List α) :
    sumR (fun x=>f x-g x) xs=sumR f xs-sumR g xs := by
  induction xs with
  | nil=>simp [sumR];grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_scale {α : Type} (c : Rat) (f : α→Rat) (xs : List α) :
    sumR (fun x=>c*f x) xs=c*sumR f xs := by
  induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_zero {α : Type} (xs : List α) : sumR (fun _=>0) xs=0 := by
  induction xs with
  | nil=>rfl
  | cons x xs ih=>simp [sumR,ih] <;> grind
theorem sum_congr {α : Type} (f g : α→Rat) (xs : List α) (h : ∀ x∈xs,f x=g x) :
    sumR f xs=sumR g xs := by
  induction xs with
  | nil=>rfl
  | cons x xs ih=>simp [sumR,h x (by simp),ih (fun y hy=>h y (by simp [hy]))]
theorem sum_mono {α : Type} (f g : α→Rat) (xs : List α) (h : ∀ x∈xs,f x≤g x) :
    sumR f xs≤sumR g xs := by
  induction xs with
  | nil=>simp [sumR] <;> grind
  | cons x xs ih=>
    have hx:=h x (by simp)
    have ht:=ih (fun y hy=>h y (by simp [hy]))
    simp [sumR];grind
theorem sum_map {α β : Type} (f : β→Rat) (g : α→β) (xs : List α) :
    sumR f (xs.map g)=sumR (fun x=>f (g x)) xs := by
  induction xs with
  | nil=>rfl
  | cons x xs ih=>simp [sumR,ih]
theorem sum_flatmap {α β : Type} (f : β→Rat) (g : α→List β) (xs : List α) :
    sumR f (xs.flatMap g)=sumR (fun x=>sumR f (g x)) xs := by
  induction xs with
  | nil=>rfl
  | cons x xs ih=>simp [sumR,sum_append,ih]
theorem sum_filter {α : Type} (f : α→Rat) (p : α→Bool) (xs : List α) :
    sumR f (xs.filter p)=sumR (fun x=>if p x then f x else 0) xs := by
  induction xs with
  | nil=>rfl
  | cons x xs ih=>cases h:p x <;> simp [sumR,ih,h] <;> grind
theorem sum_swap {α β : Type} (f : α→β→Rat) (xs : List α) (ys : List β) :
    sumR (fun x=>sumR (f x) ys) xs=sumR (fun y=>sumR (fun x=>f x y) xs) ys := by
  induction xs with
  | nil=>simp [sumR,sum_zero]
  | cons x xs ih=>simp [sumR,ih,←sum_add]

-- A CSR row is a slice of the flattened canonical entries.
structure Entry (n : Nat) where
  col : Fin n
  value : Rat
abbrev Row (n : Nat) := List (Entry n)

def canonicalRow {n : Nat} (r : Row n) : Bool :=
    r.all (fun e=>decide (e.value≠0)) && decide (r.Pairwise (fun a b=>a.col<b.col))
theorem canonical_row_correct {n : Nat} (r : Row n) :
    canonicalRow r=true ↔ (∀ e∈r,e.value≠0) ∧ r.Pairwise (fun a b=>a.col<b.col) := by
  simp [canonicalRow,List.all_eq_true]

def rowSlice {n : Nat} (entries : Row n) (lo hi : Nat) : Row n :=
    (entries.drop lo).take (hi-lo)
theorem row_slice_length {n : Nat} (entries : Row n) (lo hi : Nat)
    (hlo : lo≤hi) (hhi : hi≤entries.length) :
    (rowSlice entries lo hi).length=hi-lo := by
  simp [rowSlice];omega

def rowDot {n : Nat} (r : Row n) (x : Fin n→Rat) : Rat :=
    sumR (fun e=>e.value*x e.col) r
def denseValue {n : Nat} (r : Row n) (j : Fin n) : Rat :=
    sumR (fun e=>if e.col=j then e.value else 0) r

theorem single_column {n : Nat} (j : Fin n) (v : Rat) (xs : List (Fin n)) (h : xs.Nodup) :
    sumR (fun i=>if j=i then v else 0) xs=if j∈xs then v else 0 := by
  induction xs with
  | nil=>simp [sumR]
  | cons x xs ih=>
    have hn:=List.nodup_cons.mp h
    by_cases he:j=x
    · have hm : j∉xs := by rw [he];exact hn.1
      have ht:=ih hn.2;simp [hm] at ht
      simp only [sumR]
      rw [show (if j=x then v else 0)=v by simp [he],ht]
      simp [he];grind
    · simp [sumR,he,ih hn.2] <;> grind

theorem row_dot_dense {n : Nat} (r : Row n) (x : Fin n→Rat) :
    rowDot r x=sumR (fun j=>denseValue r j*x j) (List.finRange n) := by
  induction r with
  | nil=>simp [rowDot,denseValue,sumR,sum_zero]
  | cons e r ih=>
    simp only [rowDot,denseValue,sumR] at *
    have h : (fun j=>((if e.col=j then e.value else 0)+sumR (fun a=>if a.col=j then a.value else 0) r)*x j)
        = (fun j=>(if e.col=j then e.value*x e.col else 0)+(sumR (fun a=>if a.col=j then a.value else 0) r)*x j) := by
      funext j
      by_cases he:e.col=j <;> simp [he] <;> grind
    rw [h,sum_add]
    have hz:=single_column e.col (e.value*x e.col) (List.finRange n) (List.nodup_finRange n)
    simp at hz
    rw [hz,←ih]

-- Stable transpose row: count/place is equivalent to this row-order filter/map.
def transposeRow {m n : Nat} (a : Fin m→Row n) (j : Fin n) : Row m :=
    (List.finRange m).flatMap (fun i=>(a i).filter (fun e=>e.col==j) |>.map (fun e=>⟨i,e.value⟩))

theorem transpose_row_dot {m n : Nat} (a : Fin m→Row n) (j : Fin n) (x : Fin m→Rat) :
    rowDot (transposeRow a j) x=sumR (fun i=>denseValue (a i) j*x i) (List.finRange m) := by
  unfold rowDot transposeRow
  rw [sum_flatmap]
  apply sum_congr
  intro i hi
  rw [sum_map,sum_filter]
  unfold denseValue
  have h := sum_scale (x i) (fun e : Entry n=>if e.col=j then e.value else 0) (a i)
  have h' : (fun e : Entry n=>if e.col=j then e.value*x i else 0) =
      (fun e : Entry n=>x i*(if e.col=j then e.value else 0)) := by
    funext e;by_cases he:e.col=j <;> simp [he] <;> grind
  simp only [beq_iff_eq]
  rw [h',h];grind

def dot {n : Nat} (x y : Fin n→Rat) : Rat := sumR (fun i=>x i*y i) (List.finRange n)
def normSq {n : Nat} (x : Fin n→Rat) : Rat := dot x x
def matvec {m n : Nat} (a : Fin m→Row n) (x : Fin n→Rat) (i : Fin m) : Rat := rowDot (a i) x

theorem transpose_adjoint {m n : Nat} (a : Fin m→Row n) (x : Fin n→Rat) (y : Fin m→Rat) :
    dot y (matvec a x)=dot (matvec (transposeRow a) y) x := by
  unfold dot matvec
  have h1 : (fun i=>y i*rowDot (a i) x) =
      (fun i=>sumR (fun j=>y i*(denseValue (a i) j*x j)) (List.finRange n)) := by
    funext i;rw [row_dot_dense,←sum_scale]
  rw [h1,sum_swap]
  apply sum_congr
  intro j hj
  rw [transpose_row_dot]
  have hs:=sum_scale (x j) (fun i=>denseValue (a i) j*y i) (List.finRange m)
  have hh : (fun i=>y i*(denseValue (a i) j*x j)) =
      (fun i=>x j*(denseValue (a i) j*y i)) := by funext i;grind
  rw [hh,hs];grind

theorem dot_comm {n : Nat} (x y : Fin n→Rat) : dot x y=dot y x := by
  unfold dot;apply sum_congr;intro i hi;grind
theorem dot_add_right {n : Nat} (x y z : Fin n→Rat) :
    dot x (fun i=>y i+z i)=dot x y+dot x z := by
  unfold dot
  rw [←sum_add];apply sum_congr;intro i hi;grind
theorem dot_sub_right {n : Nat} (x y z : Fin n→Rat) :
    dot x (fun i=>y i-z i)=dot x y-dot x z := by
  unfold dot
  rw [←sum_sub];apply sum_congr;intro i hi;grind
theorem dot_scale_right {n : Nat} (x y : Fin n→Rat) (a : Rat) :
    dot x (fun i=>a*y i)=a*dot x y := by
  unfold dot
  rw [←sum_scale];apply sum_congr;intro i hi;grind

theorem square_nonneg (x : Rat) : 0≤x*x := by
  by_cases h:0≤x
  · exact Rat.mul_nonneg h h
  · have h1:=Rat.mul_nonneg (show 0≤-x by grind) (show 0≤-x by grind);grind
theorem norm_nonnegative {n : Nat} (x : Fin n→Rat) : 0≤normSq x := by
  unfold normSq dot
  have h:=sum_mono (fun _ : Fin n=>0) (fun i=>x i*x i) (List.finRange n) (fun i _=>square_nonneg (x i))
  rw [sum_zero] at h;exact h

theorem norm_sub {n : Nat} (x y : Fin n→Rat) (c : Rat) :
    normSq (fun i=>y i-c*x i)=normSq y-2*c*dot x y+c*c*normSq x := by
  unfold normSq dot
  have h : (fun i=>(y i-c*x i)*(y i-c*x i)) =
      (fun i=>y i*y i-2*c*(x i*y i)+c*c*(x i*x i)) := by funext i;grind
  rw [h,sum_add,sum_sub,sum_scale,sum_scale]

def rayleigh {n : Nat} (x y : Fin n→Rat) := dot x y/normSq x
def residualSquared {n : Nat} (x y : Fin n→Rat) :=
    normSq (fun i=>y i-rayleigh x y*x i)/normSq x
theorem rayleigh_residual_formula {n : Nat} (x y : Fin n→Rat) (h : normSq x≠0) :
    residualSquared x y=(normSq y*normSq x-dot x y*dot x y)/(normSq x*normSq x) := by
  unfold residualSquared
  rw [norm_sub]
  unfold rayleigh
  grind

theorem cauchy_squared {n : Nat} (x y : Fin n→Rat) (hx : 0<normSq x) :
    dot x y*dot x y≤normSq x*normSq y := by
  have h:=norm_nonnegative (fun i=>y i-rayleigh x y*x i)
  rw [norm_sub] at h
  unfold rayleigh at h
  have h2:=Rat.mul_le_mul_of_nonneg_right h (by grind : 0≤normSq x)
  have hn : normSq x≠0 := by grind
  have he : (dot x y/normSq x)*normSq x=dot x y := by grind
  have h3 : (normSq y-2*(dot x y/normSq x)*dot x y+
      (dot x y/normSq x)*(dot x y/normSq x)*normSq x)*normSq x
      = normSq y*normSq x-dot x y*dot x y := by
    calc
      _ = normSq y*normSq x-2*((dot x y/normSq x)*normSq x)*dot x y+
          ((dot x y/normSq x)*normSq x)*((dot x y/normSq x)*normSq x) := by grind
      _ = _ := by rw [he];grind
  rw [h3] at h2
  grind

-- Conditional spectral residual certificate given an orthonormal eigenbasis expansion.
theorem spectral_distance_bound {n : Nat} (c eig : Fin n→Rat) (lambda delta : Rat)
    (hn : normSq c=1) (h : ∀ i,delta*delta≤(eig i-lambda)*(eig i-lambda)) :
    delta*delta≤sumR (fun i=>((eig i-lambda)*(eig i-lambda))*(c i*c i)) (List.finRange n) := by
  have hm:=sum_mono (fun i=>delta*delta*(c i*c i))
    (fun i=>((eig i-lambda)*(eig i-lambda))*(c i*c i)) (List.finRange n)
    (fun i _=>Rat.mul_le_mul_of_nonneg_right (h i) (square_nonneg (c i)))
  rw [sum_scale] at hm
  unfold normSq dot at hn
  rw [hn] at hm;grind

theorem spectral_nearby {n : Nat} (c eig : Fin n→Rat) (lambda delta : Rat)
    (hn : normSq c=1)
    (hr : sumR (fun i=>((eig i-lambda)*(eig i-lambda))*(c i*c i)) (List.finRange n)<delta*delta) :
    ∃ i,(eig i-lambda)*(eig i-lambda)<delta*delta := by
  by_cases h : ∃ i,(eig i-lambda)*(eig i-lambda)<delta*delta
  · exact h
  · have ha : ∀ i,delta*delta≤(eig i-lambda)*(eig i-lambda) := by
      intro i;by_cases h':delta*delta≤(eig i-lambda)*(eig i-lambda)
      · exact h'
      · have hlt:(eig i-lambda)*(eig i-lambda)<delta*delta := by grind
        exact False.elim (h ⟨i,hlt⟩)
    have hb:=spectral_distance_bound c eig lambda delta hn ha
    grind

-- Actual algebraic unnormalized power step in an eigenbasis; normalization cancels component ratios.
def modalPower (lambda a : Rat) : Nat→Rat
  | 0=>a
  | k+1=>lambda*modalPower lambda a k
theorem modal_power_exact (lambda a : Rat) (k : Nat) : modalPower lambda a k=lambda^k*a := by
  induction k with
  | zero=>simp [modalPower] <;> grind
  | succ k ih=>simp [modalPower,ih];grind
theorem pow_nonzero (x : Rat) (k : Nat) (h : x≠0) : x^k≠0 := by
  induction k with
  | zero=>simp
  | succ k ih=>rw [Semiring.pow_succ];grind

theorem power_ratio (lambda mu a b : Rat) (k : Nat) (hl : lambda≠0) (ha : a≠0) :
    modalPower mu b k/modalPower lambda a k=(mu/lambda)^k*(b/a) := by
  induction k with
  | zero=>simp [modalPower] <;> grind
  | succ k ih=>
    have hn : modalPower lambda a k≠0 := by
      rw [modal_power_exact]
      have hp := pow_nonzero lambda k hl
      grind
    simp only [modalPower]
    rw [show (mu*modalPower mu b k)/(lambda*modalPower lambda a k)=(mu/lambda)*(modalPower mu b k/modalPower lambda a k) by grind,ih]
    grind

-- Exact CG step and algebraic invariants, under positive denominator and prior orthogonality.
def cgAlpha {n : Nat} (r p ap : Fin n→Rat) : Rat := normSq r/dot p ap
def cgResidual {n : Nat} (r p ap : Fin n→Rat) (i : Fin n) : Rat := r i-cgAlpha r p ap*ap i
def cgDirection {n : Nat} (r p ap : Fin n→Rat) (i : Fin n) : Rat :=
    cgResidual r p ap i+(normSq (cgResidual r p ap)/normSq r)*p i

theorem cg_residual_orthogonal {n : Nat} (r p ap : Fin n→Rat) (h : dot p ap≠0)
    (hr : dot p r=normSq r) : dot p (cgResidual r p ap)=0 := by
  unfold cgResidual cgAlpha
  rw [dot_sub_right,dot_scale_right,hr];grind

theorem cg_energy_step (a rp pp : Rat) :
    pp*a*a/2-rp*a=(pp*(a-rp/pp)^2/2-rp*rp/(2*pp)) ∨ pp=0 := by
  by_cases h:pp=0
  · exact Or.inr h
  · left;grind

theorem coercive_error_bound {n : Nat} (e r : Fin n→Rat) (lower : Rat)
    (hl : 0<lower) (he : 0<normSq e)
    (hc : lower*normSq e≤dot e r) :
    lower*lower*normSq e≤normSq r := by
  have h0:=cauchy_squared e r he
  have h1:=Rat.mul_nonneg (show 0≤lower by grind) (show 0≤normSq e by grind)
  have h2 : 0≤dot e r := by grind
  have h3:=Rat.mul_le_mul_of_nonneg_right hc h1
  have h4:=Rat.mul_le_mul_of_nonneg_left hc h2
  have h5 : lower*lower*normSq e*normSq e≤normSq e*normSq r := by grind
  have h6 : (lower*lower*normSq e)*normSq e≤normSq r*normSq e := by grind
  exact Rat.le_of_mul_le_mul_right h6 he


theorem sum_nonnegative {α : Type} (f : α→Rat) (xs : List α) (h : ∀ x∈xs,0≤f x) :
    0≤sumR f xs := by
  have h1:=sum_mono (fun _ : α=>0) f xs (fun x hx=>h x hx)
  rw [sum_zero] at h1;exact h1

theorem term_zero_of_sum_zero {α : Type} (f : α→Rat) (xs : List α)
    (h : ∀ x∈xs,0≤f x) (hz : sumR f xs=0) (x : α) (hx : x∈xs) : f x=0 := by
  induction xs with
  | nil=>simp at hx
  | cons y ys ih=>
    have hy:=h y (by simp)
    have ht:=sum_nonnegative f ys (fun i hi=>h i (by simp [hi]))
    simp only [sumR] at hz
    have hy0 : f y=0 := by grind
    have ht0 : sumR f ys=0 := by grind
    rcases List.mem_cons.mp hx with he|hx'
    · rw [he];exact hy0
    · exact ih (fun i hi=>h i (by simp [hi])) ht0 hx'

theorem norm_zero_iff {n : Nat} (x : Fin n→Rat) : normSq x=0 ↔ ∀ i,x i=0 := by
  constructor
  · intro h i
    unfold normSq dot at h
    have ht:=term_zero_of_sum_zero (fun j=>x j*x j) (List.finRange n) (fun j _=>square_nonneg (x j)) h i (by simp)
    grind
  · intro h
    unfold normSq dot
    have hs:=sum_congr (fun i=>x i*x i) (fun _=>0) (List.finRange n) (fun i _=>by rw [h i];grind)
    rw [hs,sum_zero]

theorem zero_residual_eigenpair {n : Nat} (x y : Fin n→Rat) (hx : normSq x≠0) :
    residualSquared x y=0 ↔ ∀ i,y i=rayleigh x y*x i := by
  unfold residualSquared
  constructor
  · intro h i
    have hn : normSq (fun j=>y j-rayleigh x y*x j)=0 := by grind
    have hh:=(norm_zero_iff _).mp hn i
    grind
  · intro h
    have hn:(∀ i,y i-rayleigh x y*x i=0) := by intro i;rw [h i];grind
    rw [(norm_zero_iff _).mpr hn];grind

-- Gershgorin coercivity for a symmetric finite matrix.
theorem crossed_lower (a x y : Rat) :
    -(a.abs)*(x*x+y*y)/2≤a*x*y := by
  by_cases h:0≤a
  · rw [Rat.abs_of_nonneg h]
    have hs:=square_nonneg (x+y)
    have hp:=Rat.mul_nonneg h hs
    grind
  · have ha : a≤0 := by grind
    rw [Rat.abs_of_nonpos ha]
    have hs:=square_nonneg (x-y)
    have hp:=Rat.mul_nonneg (show 0≤-a by grind) hs
    grind

def offRadius {n : Nat} (A : Fin n→Fin n→Rat) (i : Fin n) : Rat :=
    sumR (fun j=>if i=j then 0 else (A i j).abs) (List.finRange n)
def off {n : Nat} (A : Fin n→Fin n→Rat) (i j : Fin n) : Rat :=
    if i=j then 0 else (A i j).abs
def diagTerm {n : Nat} (A : Fin n→Fin n→Rat) (x : Fin n→Rat) (i j : Fin n) : Rat :=
    if i=j then A i i*x i*x i else 0
def quadratic {n : Nat} (A : Fin n→Fin n→Rat) (x : Fin n→Rat) : Rat :=
    sumR (fun i=>sumR (fun j=>A i j*x i*x j) (List.finRange n)) (List.finRange n)

theorem off_symmetric {n : Nat} (A : Fin n→Fin n→Rat) (h : ∀ i j,A i j=A j i) (i j : Fin n) :
    off A i j=off A j i := by
  unfold off
  by_cases he:i=j
  · simp [he]
  · simp [he,Ne.symm he,h i j]

theorem lower_entry {n : Nat} (A : Fin n→Fin n→Rat) (x : Fin n→Rat) (i j : Fin n) :
    diagTerm A x i j-off A i j*(x i*x i+x j*x j)/2≤A i j*x i*x j := by
  by_cases h:i=j
  · subst j;simp [diagTerm,off];grind
  · simp [diagTerm,off,h]
    have hh:=crossed_lower (A i j) (x i) (x j);grind

theorem gershgorin_quadratic {n : Nat} (A : Fin n→Fin n→Rat) (x : Fin n→Rat)
    (hs : ∀ i j,A i j=A j i) (lower : Rat)
    (hd : ∀ i,lower≤A i i-offRadius A i) :
    lower*normSq x≤quadratic A x := by
  let r:=List.finRange n
  have hentry := sum_mono
    (fun i=>sumR (fun j=>diagTerm A x i j-off A i j*(x i*x i+x j*x j)/2) r)
    (fun i=>sumR (fun j=>A i j*x i*x j) r) r
    (fun i _=>sum_mono _ _ r (fun j _=>lower_entry A x i j))
  have hdiag : sumR (fun i=>sumR (diagTerm A x i) r) r =
      sumR (fun i=>A i i*x i*x i) r := by
    apply sum_congr;intro i hi
    unfold diagTerm
    have h:=single_column i (A i i*x i*x i) r (List.nodup_finRange n)
    simp [r] at h
    exact h
  have hrow : ∀ i,sumR (fun j=>off A i j*(x i*x i)) r=(x i*x i)*offRadius A i := by
    intro i;unfold offRadius
    rw [←sum_scale]
    apply sum_congr;intro j hj;unfold off;grind
  have hcol : sumR (fun i=>sumR (fun j=>off A i j*(x j*x j)) r) r =
       sumR (fun i=>(x i*x i)*offRadius A i) r := by
    rw [sum_swap]
    apply sum_congr;intro j hj
    rw [←hrow j]
    apply sum_congr;intro i hi
    rw [off_symmetric A hs i j]
  have hsplit : (fun i=>sumR (fun j=>diagTerm A x i j-off A i j*(x i*x i+x j*x j)/2) r) =
      (fun i=>sumR (diagTerm A x i) r-
        ((1/2:Rat)*(sumR (fun j=>off A i j*(x i*x i)) r+sumR (fun j=>off A i j*(x j*x j)) r))) := by
    funext i
    rw [←sum_add,←sum_scale,←sum_sub]
    apply sum_congr;intro j hj;grind
  rw [hsplit,sum_sub,sum_scale,sum_add,hdiag,hcol] at hentry
  have hrow' : (fun i=>sumR (fun j=>off A i j*(x i*x i)) r) =
      (fun i=>(x i*x i)*offRadius A i) := by funext i;exact hrow i
  rw [hrow'] at hentry
  have hcomb : sumR (fun i=>A i i*x i*x i) r-
      (1/2:Rat)*(sumR (fun i=>x i*x i*offRadius A i) r+sumR (fun i=>x i*x i*offRadius A i) r) =
      sumR (fun i=>(A i i-offRadius A i)*(x i*x i)) r := by
    have hh : (1/2:Rat)*(sumR (fun i=>x i*x i*offRadius A i) r+sumR (fun i=>x i*x i*offRadius A i) r)=sumR (fun i=>x i*x i*offRadius A i) r := by grind
    rw [hh,←sum_sub]
    apply sum_congr;intro i hi;grind
  rw [hcomb] at hentry
  have hbound:=sum_mono (fun i=>lower*(x i*x i))
    (fun i=>(A i i-offRadius A i)*(x i*x i)) r
    (fun i _=>Rat.mul_le_mul_of_nonneg_right (hd i) (square_nonneg (x i)))
  rw [sum_scale] at hbound
  unfold quadratic normSq dot
  exact Rat.le_trans hbound hentry

theorem cg_direction_conjugate {n : Nat} (r p ap : Fin n→Rat)
    (h : dot p ap≠0) (hr : normSq r≠0)
    (orth : dot (cgResidual r p ap) r=0) :
    dot (cgDirection r p ap) ap=0 := by
  let rn:=cgResidual r p ap
  have hself : normSq rn = dot rn (fun i=>r i-cgAlpha r p ap*ap i) := rfl
  rw [dot_sub_right,dot_scale_right,orth] at hself
  have hdir : cgDirection r p ap=(fun i=>rn i+(normSq rn/normSq r)*p i) := rfl
  rw [hdir,dot_comm _ ap,dot_add_right,dot_scale_right,dot_comm ap rn,dot_comm ap p]
  unfold cgAlpha at hself
  grind

theorem cg_alpha_minimizes (a rp pp : Rat) (hp : 0<pp) :
    -(rp*rp/(2*pp))≤pp*a*a/2-rp*a := by
  have e:=cg_energy_step a rp pp
  rcases e with h|h
  · rw [h]
    have hc:=Rat.mul_nonneg (show 0≤pp by grind) (square_nonneg (a-rp/pp))
    grind
  · grind


-- Count/place transpose preserves the actual dense entry and hence double transpose.
theorem row_dot_basis {n : Nat} (r : Row n) (i : Fin n) :
    rowDot r (fun j=>if j=i then 1 else 0)=denseValue r i := by
  unfold rowDot denseValue
  apply sum_congr
  intro e he
  by_cases h:e.col=i <;> simp [h] <;> grind
theorem transpose_entry {m n : Nat} (a : Fin m→Row n) (j : Fin n) (i : Fin m) :
    denseValue (transposeRow a j) i=denseValue (a i) j := by
  rw [←row_dot_basis,transpose_row_dot]
  have h : (fun k=>denseValue (a k) j*(if k=i then 1 else 0)) =
      (fun k=>if i=k then denseValue (a i) j else 0) := by
    funext k;by_cases he:i=k
    · simp [he] <;> grind
    · simp [he,Ne.symm he] <;> grind
  rw [h,single_column i (denseValue (a i) j) (List.finRange m) (List.nodup_finRange m)]
  simp
theorem transpose_twice_entry {m n : Nat} (a : Fin m→Row n) (i : Fin m) (j : Fin n) :
    denseValue (transposeRow (transposeRow a) i) j=denseValue (a i) j := by
  rw [transpose_entry,transpose_entry]

def pointerSpan (ptr : Nat→Nat) : Nat→Nat
  | 0=>0
  | n+1=>pointerSpan ptr n+(ptr (n+1)-ptr n)
theorem pointer_span_count (ptr : Nat→Nat) (n : Nat) (h : ∀ i,i<n→ptr i≤ptr (i+1)) :
    pointerSpan ptr n=ptr n-ptr 0 := by
  induction n with
  | zero=>simp [pointerSpan]
  | succ n ih=>
    have h0 : ∀ i,i<n→ptr i≤ptr (i+1) := fun i hi=>h i (by omega)
    have hn:=ih h0
    have h1:=h n (by omega)
    have h2 : ptr 0≤ptr n := by
      have aux : ∀ k≤n,ptr 0≤ptr k := by
        intro k hk
        induction k with
        | zero=>omega
        | succ k ihk=>have h3:=h0 k (by omega);have h4:=ihk (by omega);omega
      exact aux n (by omega)
    simp [pointerSpan,hn];omega

theorem row_dot_linear {n : Nat} (r : Row n) (u v : Fin n→Rat) (alpha : Rat) :
    rowDot r (fun i=>u i+alpha*v i)=rowDot r u+alpha*rowDot r v := by
  unfold rowDot
  rw [←sum_scale,←sum_add]
  apply sum_congr;intro e he;grind

theorem cg_residual_update {n : Nat} (A : Fin n→Row n) (x p b : Fin n→Rat) (alpha : Rat) (i : Fin n) :
    b i-matvec A (fun j=>x j+alpha*p j) i=(b i-matvec A x i)-alpha*matvec A p i := by
  unfold matvec
  rw [row_dot_linear];grind

theorem dense_quadratic_matches_csr {n : Nat} (A : Fin n→Row n) (x : Fin n→Rat) :
    dot x (matvec A x)=quadratic (fun i j=>denseValue (A i) j) x := by
  unfold dot quadratic matvec
  apply sum_congr
  intro i hi
  rw [row_dot_dense,←sum_scale]
  apply sum_congr;intro j hj;grind

-- The actual CSR symmetric/Gershgorin gate supplies the coercivity assumption.
theorem csr_coercivity {n : Nat} (A : Fin n→Row n) (x : Fin n→Rat) (lower : Rat)
    (hs : ∀ i j,denseValue (A i) j=denseValue (A j) i)
    (hd : ∀ i,lower≤denseValue (A i) i-offRadius (fun j k=>denseValue (A j) k) i) :
    lower*normSq x≤dot x (matvec A x) := by
  rw [dense_quadratic_matches_csr]
  exact gershgorin_quadratic _ x hs lower hd

theorem csr_residual_error {n : Nat} (A : Fin n→Row n) (e : Fin n→Rat) (lower : Rat)
    (hl : 0<lower) (he : 0<normSq e)
    (hs : ∀ i j,denseValue (A i) j=denseValue (A j) i)
    (hd : ∀ i,lower≤denseValue (A i) i-offRadius (fun j k=>denseValue (A j) k) i) :
    lower*lower*normSq e≤normSq (matvec A e) :=
  coercive_error_bound e (matvec A e) lower hl he (csr_coercivity A e lower hs hd)

-- Actual unnormalized power vector in finite dimensions, with a modal expansion
-- hypothesis for the convergence ratio rather than a claimed eigendecomposition.
def powerVector {n : Nat} (A : Fin n→Row n) (x : Fin n→Rat) : Nat→Fin n→Rat
  | 0=>x
  | k+1=>matvec A (powerVector A x k)
theorem power_vector_modal {n : Nat} (A : Fin n→Row n) (x v : Fin n→Rat)
    (lambda : Rat) (hx : x=v) (h : ∀ i,matvec A v i=lambda*v i) (k : Nat) (i : Fin n) :
    powerVector A x k i=lambda^k*v i := by
  induction k generalizing i with
  | zero=>simp [powerVector,hx] <;> grind
  | succ k ih=>
    have hfun : powerVector A x k=(fun j=>lambda^k*v j) := by funext j;exact ih j
    simp only [powerVector]
    rw [hfun]
    unfold matvec rowDot
    have hh:=sum_scale (lambda^k) (fun e : Entry n=>e.value*v e.col) (A i)
    have hh' : (fun e : Entry n=>e.value*(lambda^k*v e.col))=(fun e=>lambda^k*(e.value*v e.col)) := by funext e;grind
    rw [hh',hh]
    have hv:=h i
    unfold matvec rowDot at hv
    rw [hv];grind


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
theorem abs_pow (x : Rat) (k : Nat) : (x^k).abs=x.abs^k := by
  induction k with
  | zero=>simp;decide
  | succ k ih=>rw [Semiring.pow_succ,Semiring.pow_succ,abs_mul,ih]
theorem pow_nonneg (x : Rat) (k : Nat) (h : 0≤x) : 0≤x^k := by
  induction k with
  | zero=>simp <;> grind
  | succ k ih=>rw [Semiring.pow_succ];exact Rat.mul_nonneg ih h
theorem pow_bound (x y : Rat) (k : Nat) (hx : 0≤x) (hxy : x≤y) : x^k≤y^k := by
  induction k with
  | zero=>simp
  | succ k ih=>
    rw [Semiring.pow_succ,Semiring.pow_succ]
    have h1:=Rat.mul_le_mul_of_nonneg_right ih hx
    have hy : 0≤y := by grind
    have h2:=Rat.mul_le_mul_of_nonneg_left hxy (pow_nonneg y k hy)
    grind
theorem modal_gap_bound (lambda mu a b rho : Rat) (k : Nat) (hl : lambda≠0) (ha : a≠0)
    (hr : (mu/lambda).abs≤rho) :
    (modalPower mu b k/modalPower lambda a k).abs≤rho^k*(b/a).abs := by
  rw [power_ratio lambda mu a b k hl ha,abs_mul,abs_pow]
  exact Rat.mul_le_mul_of_nonneg_right (pow_bound _ _ k Rat.abs_nonneg hr) Rat.abs_nonneg

theorem off_radius_neg {n : Nat} (A : Fin n→Fin n→Rat) (i : Fin n) :
    offRadius (fun i j=>-A i j) i=offRadius A i := by
  unfold offRadius
  apply sum_congr
  intro j hj
  by_cases h:i=j <;> simp [h,Rat.abs_neg]

theorem quadratic_neg {n : Nat} (A : Fin n→Fin n→Rat) (x : Fin n→Rat) :
    quadratic (fun i j=>-A i j) x= -quadratic A x := by
  unfold quadratic
  rw [show -(sumR (fun i=>sumR (fun j=>A i j*x i*x j) (List.finRange n)) (List.finRange n))
      =(-1:Rat)*sumR (fun i=>sumR (fun j=>A i j*x i*x j) (List.finRange n)) (List.finRange n) by grind,←sum_scale]
  apply sum_congr;intro i hi
  rw [←sum_scale]
  apply sum_congr;intro j hj;grind

theorem gershgorin_upper {n : Nat} (A : Fin n→Fin n→Rat) (x : Fin n→Rat)
    (hs : ∀ i j,A i j=A j i) (upper : Rat) (hu : ∀ i,A i i+offRadius A i≤upper) :
    quadratic A x≤upper*normSq x := by
  have hc:=gershgorin_quadratic (fun i j=>-A i j) x (fun i j=>by rw [hs i j]) (-upper)
    (fun i=>by rw [off_radius_neg];have h:=hu i;grind)
  rw [quadratic_neg] at hc;grind

-- The initial integer nullspace check precedes normalization; an exact zero image
-- cannot generate any later direction. This is not a floating-point proof.
theorem power_zero_image {n : Nat} (A : Fin n→Row n) (x : Fin n→Rat)
    (h : ∀ i,matvec A x i=0) (k : Nat) (i : Fin n) :
    powerVector A x (k+1) i=0 := by
  have h0 : ∀ j,matvec A x j=(0:Rat)*x j := by intro j;rw [h j];grind
  rw [power_vector_modal A x x 0 rfl h0,Semiring.pow_succ]
  grind

-- Fresh residual is one signed row sum, including the RHS (not a rounded
-- matrix-vector result subsequently subtracted). Exact algebra only.
theorem residual_signed_row {n : Nat} (A : Fin n→Row n) (x b : Fin n→Rat) (i : Fin n) :
    b i+sumR (fun e=>-e.value*x e.col) (A i)=b i-matvec A x i := by
  unfold matvec rowDot
  have h : (fun e : Entry n=>-e.value*x e.col)=(fun e=>(-1:Rat)*(e.value*x e.col)) := by funext e;grind
  rw [h,sum_scale]
  grind

end MathKit.CsrSpectral
