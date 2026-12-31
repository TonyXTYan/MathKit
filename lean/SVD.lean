import Std

/- Exact reference certificates for one-sided Jacobi rotations, orthonormal
   projection, retained singular-mode pseudoinverse and gradient descent.
   No floating iteration convergence or rank-threshold theorem is assumed. -/
namespace MathKit.SVD
open Lean.Grind
variable {K : Type} [Field K]
attribute [local instance] Semiring.natCast

def rotate (c s : K) (p : K × K) : K × K :=
    (c*p.1-s*p.2,s*p.1+c*p.2)

theorem row_energy (c s a b : K) (h : c^2+s^2=1) :
    (rotate c s (a,b)).1^2+(rotate c s (a,b)).2^2=a^2+b^2 := by
  simp [rotate];grind

theorem rotation_inverse (c s : K) (p : K × K) (h : c^2+s^2=1) :
    rotate c (-s) (rotate c s p)=p := by
  rcases p with ⟨a,b⟩
  simp [rotate];constructor <;> grind

-- Moment accumulation for a pair of columns B_i,B_j, represented rowwise.
def gram : List (K × K) → K × K × K
  | [] => (0,0,0)
  | (a,b)::rs =>
      let g := gram rs
      (a*a+g.1,b*b+g.2.1,a*b+g.2.2)

theorem rotated_gram (rs : List (K × K)) (c s : K) :
    let g:=gram rs
    gram (rs.map (rotate c s)) =
      (c^2*g.1+s^2*g.2.1-2*c*s*g.2.2,
       s^2*g.1+c^2*g.2.1+2*c*s*g.2.2,
       c*s*(g.1-g.2.1)+(c^2-s^2)*g.2.2) := by
  induction rs with
  | nil => simp [gram,Prod.mk.injEq] <;> grind
  | cons p rs ih =>
    rcases p with ⟨a,b⟩
    simp only [List.map_cons,rotate,gram]
    rw [ih]
    simp
    constructor
    · grind
    · constructor <;> grind

theorem gram_energy (rs : List (K × K)) (c s : K) (h : c^2+s^2=1) :
    (gram (rs.map (rotate c s))).1+(gram (rs.map (rotate c s))).2.1 =
      (gram rs).1+(gram rs).2.1 := by
  rw [rotated_gram]
  grind

/-- The exact Jacobi quadratic annihilates the new off-diagonal moment.
    The numerical port computes a stable root t then c,s with s=c*t. -/
theorem jacobi_cross (alpha beta gamma t c s : K)
    (h : gamma*t^2+(beta-alpha)*t=gamma) (hs : s=c*t) :
    c*s*(alpha-beta)+(c^2-s^2)*gamma=0 := by grind

theorem jacobi_tau (alpha beta gamma tau t : K) (hτ : 2*gamma*tau=beta-alpha)
    (ht : t^2+2*tau*t=1) :
    gamma*t^2+(beta-alpha)*t=gamma := by grind

theorem jacobi_orthogonal (rs : List (K × K)) (c s t : K)
    (ht : (gram rs).2.2*t^2+((gram rs).2.1-(gram rs).1)*t=(gram rs).2.2)
    (hs : s=c*t) :
    (gram (rs.map (rotate c s))).2.2=0 := by
  rw [rotated_gram]
  exact jacobi_cross _ _ _ t c s ht hs

-- Rotate two V columns by the same pair operation as B columns.
def dotList : List K → List K → K
  | a::as,b::bs => a*b+dotList as bs
  | _,_ => 0

def rotateCols (c s : K) (u v : List K) : List K × List K :=
    (List.zipWith (fun a b => c*a-s*b) u v,List.zipWith (fun a b => s*a+c*b) u v)

theorem rotate_cols_action (a u v : List K) (c s : K) (h : u.length=v.length) :
    (dotList a (rotateCols c s u v).1,dotList a (rotateCols c s u v).2) =
      rotate c s (dotList a u,dotList a v) := by
  induction u generalizing a v with
  | nil =>
    cases v with
    | nil => cases a <;> simp [rotateCols,rotate,dotList] <;> constructor <;> grind
    | cons b v => simp at h
  | cons u us ih =>
    cases v with
    | nil => simp at h
    | cons v vs =>
      cases a with
      | nil => simp [rotate,dotList];constructor <;> grind
      | cons a as =>
        have h' : us.length=vs.length := by simpa using h
        have e := ih as vs h'
        have e1 := congrArg Prod.fst e
        have e2 := congrArg Prod.snd e
        simp [rotate] at e1 e2
        change (a*(c*u-s*v)+dotList as (rotateCols c s us vs).1,
                a*(s*u+c*v)+dotList as (rotateCols c s us vs).2) =
          (c*(a*u+dotList as us)-s*(a*v+dotList as vs),
           s*(a*u+dotList as us)+c*(a*v+dotList as vs))
        rw [e1,e2]
        apply Prod.ext <;> simp <;> grind

-- Finite coordinate sums and orthonormal projection certificates.
def total (f : Nat → K) : Nat → K
  | 0 => 0
  | n+1 => total f n+f n

theorem total_add (f g : Nat → K) (n : Nat) :
    total (fun i => f i+g i) n=total f n+total g n := by
  induction n with
  | zero => simp [total];grind
  | succ n ih => simp only [total,ih];grind

theorem total_scale (f : Nat → K) (c : K) (n : Nat) :
    total (fun i => c*f i) n=c*total f n := by
  induction n with
  | zero => simp [total];grind
  | succ n ih => simp only [total,ih];grind

theorem total_sub (f g : Nat → K) (n : Nat) :
    total (fun i => f i-g i) n=total f n-total g n := by
  induction n with
  | zero => simp [total];grind
  | succ n ih => simp only [total,ih];grind

def dotN (a b : Nat → K) (n : Nat) := total (fun j => a j*b j) n
def normSq (a : Nat → K) (n : Nat) := dotN a a n
def synth (v : Nat → Nat → K) (c : Nat → K) (r : Nat) (j : Nat) :=
    total (fun i => c i*v i j) r

theorem dot_symm (a b : Nat → K) (n : Nat) : dotN a b n=dotN b a n := by
  unfold dotN;congr 1;funext j;grind

theorem dot_add (a b c : Nat → K) (n : Nat) :
    dotN (fun j => a j+b j) c n=dotN a c n+dotN b c n := by
  unfold dotN
  rw [← total_add]
  congr 1;funext j;grind

theorem dot_sub (a b c : Nat → K) (n : Nat) :
    dotN (fun j => a j-b j) c n=dotN a c n-dotN b c n := by
  unfold dotN
  rw [← total_sub]
  congr 1;funext j;grind

theorem dot_scale (a b : Nat → K) (c : K) (n : Nat) :
    dotN (fun j => c*a j) b n=c*dotN a b n := by
  unfold dotN
  rw [← total_scale]
  congr 1;funext j;grind

theorem dot_synth (v : Nat → Nat → K) (c b : Nat → K) (r n : Nat) :
    dotN (synth v c r) b n=total (fun i => c i*dotN (v i) b n) r := by
  induction r with
  | zero =>
    unfold dotN synth
    simp [total]
    induction n with
    | zero => rfl
    | succ n ih => simp [total,ih];grind
  | succ r ih =>
    have eq : synth v c (r+1)=(fun j => synth v c r j+c r*v r j) := by
      funext j;rfl
    rw [eq,dot_add,dot_scale,ih,total]

def orthonormal (v : Nat → Nat → K) (r n : Nat) : Prop :=
    ∀ i j, i<r → j<r → dotN (v i) (v j) n=if i=j then 1 else 0

theorem coeff_recovery (v : Nat → Nat → K) (c : Nat → K) (r n i : Nat)
    (h : orthonormal v r n) (hi : i<r) :
    dotN (synth v c r) (v i) n=c i := by
  rw [dot_synth]
  have select (m : Nat) (hm : m≤r) :
      total (fun k => c k*dotN (v k) (v i) n) m = if i<m then c i else 0 := by
    induction m with
    | zero => simp [total]
    | succ m ih =>
      rw [total,ih (by omega),h m i (by omega) hi]
      by_cases he : m=i
      · subst m;simp <;> grind
      · have eq : i<m+1 ↔ i<m := by omega
        simp [he,eq];grind
  rw [select r (by omega),ite_eq_left hi]

theorem orthonormal_energy (v : Nat → Nat → K) (c : Nat → K) (r n : Nat)
    (h : orthonormal v r n) :
    normSq (synth v c r) n=total (fun i => (c i)^2) r := by
  unfold normSq
  rw [dot_synth]
  have eq (m : Nat) (hm : m≤r) :
      total (fun i => c i*dotN (v i) (synth v c r) n) m = total (fun i => (c i)^2) m := by
    induction m with
    | zero => rfl
    | succ m ih =>
      rw [total,total,ih (by omega),dot_symm (v m) (synth v c r),coeff_recovery v c r n m h (by omega)]
      grind
  exact eq r (by omega)

def projection (v : Nat → Nat → K) (b : Nat → K) (r n : Nat) :=
    synth v (fun i => dotN b (v i) n) r

theorem projection_residual (v : Nat → Nat → K) (b : Nat → K) (r n i : Nat)
    (h : orthonormal v r n) (hi : i<r) :
    dotN (fun j => b j-projection v b r n j) (v i) n=0 := by
  rw [dot_sub]
  unfold projection
  rw [coeff_recovery _ _ _ _ _ h hi]
  grind

theorem pythagoras (a b : Nat → K) (n : Nat) (h : dotN a b n=0) :
    normSq (fun j => a j+b j) n=normSq a n+normSq b n := by
  unfold normSq
  rw [dot_add,dot_symm a (fun j => a j+b j),dot_add,
      dot_symm b (fun j => a j+b j),dot_add,dot_symm b a,h]
  grind

/-- Retained-subspace pseudoinverse, one row of A acting on the reconstructed
    coefficient vector. Assumes the supplied singular expansion certificate. -/
theorem pseudoinverse_action (a : Nat → K) (v : Nat → Nat → K)
    (sigma y u : Nat → K) (r n : Nat)
    (nz : ∀ i, i<r → sigma i≠0)
    (action : ∀ i, i<r → dotN a (v i) n=sigma i*u i) :
    dotN a (synth v (fun i => y i/sigma i) r) n =
      total (fun i => y i*u i) r := by
  rw [dot_symm,dot_synth]
  have eq (m : Nat) (hm : m≤r) :
      total (fun i => y i/sigma i*dotN (v i) a n) m=total (fun i => y i*u i) m := by
    induction m with
    | zero => rfl
    | succ m ih =>
      rw [total,total,ih (by omega),dot_symm (v m) a,action m (by omega)]
      have h := nz m (by omega)
      grind
  exact eq r (by omega)

theorem retained_minimum_norm (a b : Nat → Rat) (n : Nat) (h : dotN a b n=0) :
    normSq a n ≤ normSq (fun j => a j+b j) n := by
  rw [pythagoras a b n h]
  have nonneg : 0≤normSq b n := by
    clear h
    unfold normSq dotN
    induction n with
    | zero => simp [total]
    | succ n ih =>
      rw [total]
      have h : 0≤b n*b n := by
        rcases (Rat.le_total (a:=0) (b:=b n)) with h|h
        · exact Rat.mul_nonneg h h
        · have hn : 0≤ -(b n) := by grind
          have h' := Rat.mul_nonneg hn hn
          grind
      exact Rat.add_nonneg ih h
  grind

/-- Centering around a reference: the difference-of-offset construction
    equals subtraction of the exact mean, avoiding cancellation in practice. -/
theorem centred_offset (x reference delta : K) :
    (x-reference)-delta=x-(reference+delta) := by grind

-- Gradient descent for half-mean-square loss, conditional on the normal
-- gradient identity and step-size/curvature hypotheses.
theorem dot_difference_square (r d : Nat → K) (eta : K) (n : Nat) :
    normSq (fun j => r j-eta*d j) n =
      normSq r n-2*eta*dotN r d n+eta^2*normSq d n := by
  unfold normSq dotN
  induction n with
  | zero => simp [total];grind
  | succ n ih => simp only [total,ih];grind

theorem loss_step [IsCharP K 0] (r d : Nat → K) (eta m g2 : K) (n : Nat)
    (hm : m≠0) (normal : dotN r d n=m*g2) :
    normSq (fun j => r j-eta*d j) n/(2*m)-normSq r n/(2*m) =
      -eta*g2+eta^2*normSq d n/(2*m) := by
  rw [dot_difference_square,normal]
  grind

theorem descent_bound (eta m g2 d2 : Rat)
    (he : 0≤eta) (hm : 0<m) (_hg : 0≤g2) (curvature : eta*d2≤m*g2) :
    -eta*g2+eta^2*d2/(2*m) ≤ -(eta*g2)/2 := by
  have h2 : 0≤(2*m)⁻¹ := Rat.le_of_lt (Rat.inv_pos.mpr (by grind))
  have hh := Rat.mul_le_mul_of_nonneg_left curvature he
  have bound := Rat.mul_le_mul_of_nonneg_right hh h2
  have eq1 : (eta*(eta*d2))*((2*m)⁻¹)=eta^2*d2/(2*m) := by grind
  have eq2 : (eta*(m*g2))*((2*m)⁻¹)=eta*g2/2 := by
    have nz : m≠0 := by grind
    grind
  rw [eq1,eq2] at bound
  grind


def modeIterate (lambda eta : K) : Nat → K → K
  | 0,e => e
  | n+1,e => (1-eta*lambda)*modeIterate lambda eta n e

theorem geometric_mode (lambda eta e : K) (n : Nat) :
    modeIterate lambda eta n e=(1-eta*lambda)^n*e := by
  induction n with
  | zero => simp [modeIterate];grind
  | succ n ih => rw [modeIterate,ih,Semiring.pow_succ];grind

theorem total_congr (f g : Nat → K) (n : Nat) (h : ∀ i, i<n → f i=g i) :
    total f n=total g n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [total,total,ih (fun i hi => h i (by omega)),h n (by omega)]

theorem total_zero (n : Nat) : total (fun _ => (0:K)) n=0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [total,ih];grind

theorem synth_sub (v : Nat → Nat → K) (a b : Nat → K) (r j : Nat) :
    synth v a r j-synth v b r j=synth v (fun i => a i-b i) r j := by
  unfold synth
  rw [← total_sub]
  congr 1;funext i;grind

theorem residual_span_orthogonal (v : Nat → Nat → K) (b d : Nat → K) (r n : Nat)
    (h : orthonormal v r n) :
    dotN (fun j => b j-projection v b r n j) (synth v d r) n=0 := by
  rw [dot_symm,dot_synth,← total_zero r]
  apply total_congr
  intro i hi
  rw [dot_symm,projection_residual v b r n i h hi]
  grind

theorem norm_nonnegative (a : Nat → Rat) (n : Nat) : 0≤normSq a n := by
  unfold normSq dotN
  induction n with
  | zero => simp [total]
  | succ n ih =>
    rw [total]
    have h : 0≤a n*a n := by
      rcases (Rat.le_total (a:=0) (b:=a n)) with h|h
      · exact Rat.mul_nonneg h h
      · have hn : 0≤ -(a n) := by grind
        have h' := Rat.mul_nonneg hn hn
        grind
    exact Rat.add_nonneg ih h

/-- The exact projection minimizes residual within the certified subspace. -/
theorem projection_minimizer (v : Nat → Nat → Rat) (b d : Nat → Rat) (r n : Nat)
    (h : orthonormal v r n) :
    normSq (fun j => b j-projection v b r n j) n ≤
      normSq (fun j => b j-synth v d r j) n := by
  let c := fun i => dotN b (v i) n
  let residual := fun j => b j-projection v b r n j
  let diff := synth v (fun i => c i-d i) r
  have eq : (fun j => b j-synth v d r j) =
      (fun j => residual j+diff j) := by
    funext j
    unfold residual diff c projection
    rw [← synth_sub]
    grind
  rw [eq]
  exact retained_minimum_norm residual diff n (residual_span_orthogonal v b _ r n h)

-- Mask the tail of the full orthonormal expansion to obtain its prefix.
theorem prefix_mask (v : Nat → Nat → K) (c : Nat → K) (r k j : Nat) (hk : k≤r) :
    synth v (fun i => if i<k then c i else 0) r j=synth v c k j := by
  induction r generalizing k with
  | zero =>
    have e : k=0 := by omega
    subst k;rfl
  | succ r ih =>
    by_cases he : k=r+1
    · subst k
      unfold synth
      apply total_congr
      intro i hi
      simp [hi]
    · have hkr : k≤r := by omega
      have hf : ¬r<k := by omega
      unfold synth at *
      rw [total,ih k hkr]
      simp [hf]
      grind

theorem truncated_energy (v : Nat → Nat → K) (c : Nat → K) (r k n : Nat)
    (hk : k≤r) (h : orthonormal v r n) :
    normSq (fun j => synth v c r j-synth v c k j) n =
      total (fun i => if i<k then 0 else (c i)^2) r := by
  have eq : (fun j => synth v c r j-synth v c k j) =
      synth v (fun i => c i-(if i<k then c i else 0)) r := by
    funext j
    rw [← prefix_mask v c r k j hk,synth_sub]
  rw [eq,orthonormal_energy _ _ _ _ h]
  apply total_congr
  intro i hi
  by_cases h : i<k <;> simp [h] <;> grind

theorem total_swap (f : Nat → Nat → K) (m n : Nat) :
    total (fun i => total (f i) n) m=total (fun j => total (fun i => f i j) m) n := by
  induction n with
  | zero =>
    simp only [total]
    exact total_zero m
  | succ n ih =>
    simp only [total,total_add,ih]

/-- Aggregate rowwise truncation error: for exact orthonormal left and right
    singular bases the Frobenius residual is the sum of squared tail values. -/
theorem frobenius_tail (u v : Nat → Nat → K) (sigma : Nat → K) (m n r k : Nat)
    (hk : k≤r) (hu : orthonormal u r m) (hv : orthonormal v r n) :
    total (fun row => normSq (fun j =>
      synth v (fun i => sigma i*u i row) r j-synth v (fun i => sigma i*u i row) k j) n) m =
      total (fun i => if i<k then 0 else (sigma i)^2) r := by
  have rowEq : (fun row => normSq (fun j =>
      synth v (fun i => sigma i*u i row) r j-synth v (fun i => sigma i*u i row) k j) n) =
      (fun row => total (fun i => if i<k then 0 else (sigma i*u i row)^2) r) := by
    funext row
    exact truncated_energy v _ r k n hk hv
  rw [rowEq,total_swap]
  apply total_congr
  intro i hi
  by_cases h : i<k
  · simp [h,total_zero]
  · simp [h]
    have eq : (fun row => (sigma i*u i row)^2) =
        (fun row => (sigma i)^2*(u i row*u i row)) := by funext row;grind
    rw [eq,total_scale]
    have unit : total (fun row => u i row*u i row) m=1 := by
      have q:=hu i i hi hi
      simpa [dotN] using q
    rw [unit];grind

/-- Sorted prefix is optimal among selections of the same number of supplied
    orthogonal modes. This is not the general Eckart–Young theorem. -/
theorem ordered_selection (energy : Nat → Rat) (idx : Nat → Nat) (k : Nat)
    (ordered : ∀ i j, i≤j → energy j≤energy i)
    (indices : ∀ i, i<k → i≤idx i) :
    total (fun i => energy (idx i)) k≤total energy k := by
  induction k with
  | zero => simp [total]
  | succ k ih =>
    rw [total,total]
    have h1:=ih (fun i hi=>indices i (by omega))
    have h2:=ordered k (idx k) (indices k (by omega))
    exact Rat.le_trans (Rat.add_le_add_right.mpr h1) (Rat.add_le_add_left.mpr h2)

def multiply (A : Nat → Nat → K) (x : Nat → K) (n : Nat) : Nat → K :=
    fun i=>dotN (A i) x n

def gradient (A : Nat → Nat → K) (r : Nat → K) (m : Nat) : Nat → K :=
    fun j=>dotN (fun i=>A i j) r m/(Nat.cast m:K)

/-- The actual normal-gradient identity follows by swapping finite sums;
    no normal-equation solve is introduced. -/
theorem normal_gradient [IsCharP K 0] (A : Nat → Nat → K) (r : Nat → K) (m n : Nat)
    (hm : m≠0) :
    dotN r (multiply A (gradient A r m) n) m =
      (Nat.cast m:K)*normSq (gradient A r m) n := by
  let g:=gradient A r m
  change dotN r (multiply A g n) m=(Nat.cast m:K)*normSq g n
  simp only [dotN,multiply,normSq]
  rw [← total_scale]
  have eq : (fun i => r i*total (fun j => A i j*g j) n) =
      (fun i => total (fun j => r i*A i j*g j) n) := by
    funext i
    rw [← total_scale]
    congr 1;funext j;grind
  rw [eq,total_swap]
  apply total_congr
  intro j hj
  have ex : (fun i => r i*A i j*g j) = (fun i => g j*(A i j*r i)) := by funext i;grind
  rw [ex,total_scale]
  have hn : (Nat.cast m:K)≠0 := by
    intro h
    have hh:=(IsCharP.natCast_eq_zero_iff (α:=K) 0 m).mp h
    simp at hh;exact hm hh
  have h : g j=total (fun i => A i j*r i) m/(Nat.cast m:K) := rfl
  grind

theorem cauchy_schwarz_positive (u v : Nat → Rat) (n : Nat) (hv : 0<normSq v n) :
    (dotN u v n)^2≤normSq u n*normSq v n := by
  let a:=dotN u v n/normSq v n
  have hn:=norm_nonnegative (fun j=>u j-a*v j) n
  have prod:=Rat.mul_nonneg hn (Rat.le_of_lt hv)
  rw [dot_difference_square] at prod
  have eq : (normSq u n-2*a*dotN u v n+a^2*normSq v n)*normSq v n =
      normSq u n*normSq v n-(dotN u v n)^2 := by
    have nz : normSq v n≠0 := by grind
    unfold a
    grind
  rw [eq] at prod
  grind

def frobeniusSq (A : Nat → Nat → K) (m n : Nat) :=
    total (fun i=>normSq (A i) n) m

theorem frobenius_action_bound (A : Nat → Nat → Rat) (g : Nat → Rat) (m n : Nat)
    (hg : 0<normSq g n) :
    normSq (multiply A g n) m≤frobeniusSq A m n*normSq g n := by
  unfold normSq multiply dotN frobeniusSq
  have eq : (fun i => (total (fun j => A i j*g j) n)^2) =
      (fun i => total (fun j => A i j*g j) n * total (fun j => A i j*g j) n) := by
    funext i;grind
  have h : total (fun i => (total (fun j => A i j*g j) n)^2) m ≤
      total (fun i => normSq (A i) n*normSq g n) m := by
    induction m with
    | zero => simp [total]
    | succ m ih =>
      rw [total,total]
      have cs:=cauchy_schwarz_positive (A m) g n hg
      unfold dotN at cs
      exact Rat.le_trans (Rat.add_le_add_right.mpr ih) (Rat.add_le_add_left.mpr cs)
  rw [eq] at h
  have scale : total (fun i => normSq (A i) n*normSq g n) m =
      total (fun i => normSq (A i) n) m*normSq g n := by
    clear h
    induction m with
    | zero => simp [total]
    | succ m ih => rw [total,total,ih];grind
  rw [scale] at h
  exact h

theorem safe_frobenius_step (A : Nat → Nat → Rat) (g : Nat → Rat) (m n : Nat)
    (eta : Rat) (he : 0≤eta) (hg : 0<normSq g n)
    (bound : eta*frobeniusSq A m n≤(Nat.cast m:Rat)) :
    eta*normSq (multiply A g n) m≤(Nat.cast m:Rat)*normSq g n := by
  have h1:=Rat.mul_le_mul_of_nonneg_left (frobenius_action_bound A g m n hg) he
  have h2:=Rat.mul_le_mul_of_nonneg_right bound (Rat.le_of_lt hg)
  have eq : eta*(frobeniusSq A m n*normSq g n) = (eta*frobeniusSq A m n)*normSq g n := by grind
  rw [eq] at h1
  exact Rat.le_trans h1 h2

theorem contraction_factor (eta lambda : Rat)
    (h0:0<eta*lambda) (h2:eta*lambda<2) :
    -1<1-eta*lambda ∧ 1-eta*lambda<1 := by grind

theorem total_constant (x : K) (n : Nat) :
    total (fun _=>x) n=(Nat.cast n:K)*x := by
  induction n with
  | zero => rw [total,Semiring.natCast_zero];grind
  | succ n ih => rw [total,ih,Semiring.natCast_succ];grind

theorem exact_centered_sum (x : Nat → K) (m : Nat) (hm : (Nat.cast m:K)≠0) :
    total (fun i=>x i-total x m/(Nat.cast m:K)) m=0 := by
  rw [total_sub,total_constant]
  grind

theorem pseudoinverse_null_orthogonal (v : Nat → Nat → Rat) (c z : Nat → Rat) (r n : Nat)
    (h : ∀ i, i<r → dotN (v i) z n=0) :
    dotN (synth v c r) z n=0 := by
  rw [dot_synth,← total_zero r]
  apply total_congr
  intro i hi
  rw [h i hi];grind

theorem pseudoinverse_retained_minimum_norm (v : Nat → Nat → Rat) (c z : Nat → Rat) (r n : Nat)
    (h : ∀ i, i<r → dotN (v i) z n=0) :
    normSq (synth v c r) n≤normSq (fun j=>synth v c r j+z j) n := by
  exact retained_minimum_norm _ _ n (pseudoinverse_null_orthogonal v c z r n h)

theorem gradient_descent_certificate (A : Nat → Nat → Rat) (r : Nat → Rat) (m n : Nat)
    (eta : Rat) (hm : m≠0) (hmpos : 0<(Nat.cast m:Rat)) (he : 0≤eta)
    (hg : 0<normSq (gradient A r m) n)
    (bound : eta*frobeniusSq A m n≤(Nat.cast m:Rat)) :
    let g:=gradient A r m
    normSq (fun j=>r j-eta*multiply A g n j) m/(2*(Nat.cast m:Rat))-
      normSq r m/(2*(Nat.cast m:Rat)) ≤ -(eta*normSq g n)/2 := by
  dsimp
  have hn : (Nat.cast m:Rat)≠0 := by grind
  have normal := normal_gradient A r m n hm
  rw [loss_step r (multiply A (gradient A r m) n) eta (Nat.cast m:Rat)
    (normSq (gradient A r m) n) m hn normal]
  exact descent_bound eta (Nat.cast m:Rat) (normSq (gradient A r m) n)
    (normSq (multiply A (gradient A r m) n) m) he hmpos (Rat.le_of_lt hg)
    (safe_frobenius_step A (gradient A r m) m n eta he hg bound)

-- Exact covariance numerator for offset coordinates; no floating expansion theorem.
theorem centered_cross_expand (u v : Nat → K) (a b : K) (m : Nat) :
    dotN (fun i => u i-a) (fun i => v i-b) m =
      dotN u v m-a*total v m-b*total u m+(Nat.cast m:K)*a*b := by
  simp only [dotN]
  induction m with
  | zero => simp [total];grind
  | succ m ih => simp only [total,Semiring.natCast_succ];rw [ih];grind

theorem covariance_numerator (u v : Nat → K) (m : Nat) (hm : (Nat.cast m:K)≠0) :
    (Nat.cast m:K)*dotN (fun i => u i-total u m/(Nat.cast m:K))
      (fun i => v i-total v m/(Nat.cast m:K)) m =
      (Nat.cast m:K)*dotN u v m-total u m*total v m := by
  rw [centered_cross_expand];grind

-- Residual low components must contribute to the same normal gradient.
theorem gradient_split_residual (A : Nat → Nat → K) (h l : Nat → K) (m j : Nat) :
    gradient A (fun i => h i+l i) m j =
      gradient A h m j+gradient A l m j := by
  simp only [gradient]
  rw [dot_symm (fun i => A i j),dot_add]
  rw [dot_symm h,dot_symm l]
  grind


-- Wide economy depth: the existing exact SVD identities extend by transpose.
abbrev MatrixRef (K : Type) := Nat→Nat→K
def transposeRef (a : MatrixRef K) : MatrixRef K := fun i j=>a j i
def svdEntries (u v : MatrixRef K) (sigma : Nat→K) (r : Nat) : MatrixRef K :=
  fun i j=>synth v (fun k=>sigma k*u k i) r j
theorem svd_transpose (u v : MatrixRef K) (sigma : Nat→K) (r : Nat) :
    transposeRef (svdEntries u v sigma r)=svdEntries v u sigma r := by
  funext i j;unfold transposeRef svdEntries synth
  apply total_congr;intro k _;grind
theorem frobenius_transpose (a : MatrixRef K) (m n : Nat) :
    frobeniusSq (transposeRef a) n m=frobeniusSq a m n := by
  unfold frobeniusSq transposeRef normSq dotN
  exact total_swap (fun j i=>a i j*a i j) n m
def entriesCheck [DecidableEq K] (m n : Nat) (a b : MatrixRef K) : Bool :=
  (List.range m).all (fun i=>(List.range n).all (fun j=>decide (a i j=b i j)))
def orthCheck [DecidableEq K] (p n : Nat) (u : MatrixRef K) : Bool :=
  entriesCheck p p (fun i j=>dotN (u i) (u j) n) (fun i j=>if i=j then 1 else 0)
def economyCheck [DecidableEq K] (m n p : Nat) (a u v : MatrixRef K) (sigma : Nat→K) : Bool :=
  decide (p=min m n) && orthCheck p m u && orthCheck p n v &&
  entriesCheck m n a (svdEntries u v sigma p)
omit [Field K] in
theorem entries_check_sound [DecidableEq K] (m n : Nat) (a b : MatrixRef K)
    (h:entriesCheck m n a b=true) (i j : Nat) (hi:i<m) (hj:j<n) : a i j=b i j := by
  unfold entriesCheck at h;rw [List.all_eq_true] at h
  have hh:=h i (List.mem_range.mpr hi);rw [List.all_eq_true] at hh
  exact of_decide_eq_true (hh j (List.mem_range.mpr hj))
theorem orth_check_sound [DecidableEq K] (p n : Nat) (u : MatrixRef K)
    (h:orthCheck p n u=true) : orthonormal u p n := by
  unfold orthonormal orthCheck at *
  intro i j hi hj
  exact entries_check_sound _ _ _ _ h i j hi hj
theorem economy_checker_sound [DecidableEq K] (m n p : Nat) (a u v : MatrixRef K) (sigma : Nat→K)
    (h:economyCheck m n p a u v sigma=true) :
    p=min m n ∧ orthonormal u p m ∧ orthonormal v p n ∧
    (∀ i<m,∀ j<n,a i j=svdEntries u v sigma p i j) := by
  unfold economyCheck at h;simp only [Bool.and_eq_true] at h
  exact ⟨of_decide_eq_true h.1.1.1,orth_check_sound _ _ _ h.1.1.2,
    orth_check_sound _ _ _ h.1.2,fun i hi j hj=>entries_check_sound _ _ _ _ h.2 i j hi hj⟩
theorem certified_tail [DecidableEq K] (m n p k : Nat) (a u v : MatrixRef K) (sigma : Nat→K)
    (h:economyCheck m n p a u v sigma=true) (hk:k≤p) :
    frobeniusSq (fun i j=>a i j-svdEntries u v sigma k i j) m n=
      total (fun i=>if i<k then 0 else (sigma i)^2) p := by
  have hcert:=economy_checker_sound _ _ _ _ _ _ _ h
  unfold frobeniusSq
  calc
    _ = total (fun i=>normSq (fun j=>svdEntries u v sigma p i j-svdEntries u v sigma k i j) n) m := by
      apply total_congr;intro i hi;unfold normSq dotN;apply total_congr;intro j hj;dsimp only;rw [hcert.2.2.2 i hi j hj]
    _ = _ := frobenius_tail u v sigma m n p k hk hcert.2.1 hcert.2.2.1
theorem certified_transposed_tail [DecidableEq K] (m n p k : Nat) (a u v : MatrixRef K) (sigma : Nat→K)
    (h:economyCheck m n p a u v sigma=true) (hk:k≤p) :
    frobeniusSq (fun i j=>transposeRef a i j-svdEntries v u sigma k i j) n m=
      total (fun i=>if i<k then 0 else (sigma i)^2) p := by
  have he:(fun i j=>transposeRef a i j-svdEntries v u sigma k i j)=
      transposeRef (fun i j=>a i j-svdEntries u v sigma k i j) := by
    funext i j;have hh:=congrFun (congrFun (svd_transpose u v sigma k) i) j
    unfold transposeRef at *;rw [←hh]
  rw [he,frobenius_transpose,certified_tail _ _ _ _ _ _ _ _ h hk]
-- A zero-weight discarded direction can be any orthogonal complement.
theorem zeroed_mode_invariant (u v u' v' : MatrixRef K) (sigma : Nat→K) (p k i j : Nat)
    (_hk:k≤p) (hz:∀ q, k≤q→q<p→sigma q=0)
    (hu:∀ q<k,u q i=u' q i) (hv:∀ q<k,v q j=v' q j) :
    svdEntries u v sigma p i j=svdEntries u' v' sigma p i j := by
  unfold svdEntries synth;apply total_congr;intro q hq;dsimp only
  by_cases hh:q<k
  · rw [hu q hh,hv q hh]
  · rw [hz q (by omega) hq];grind
-- The normalized residual of a projection is an orthogonal completion step.
def completeStep (v : MatrixRef K) (b : Nat→K) (r n : Nat) (s : K) : Nat→K :=
    fun j=>(b j-projection v b r n j)/s
theorem completion_orthogonal (v : MatrixRef K) (b : Nat→K) (r n i : Nat) (s : K)
    (h:orthonormal v r n) (hi:i<r) :
    dotN (completeStep v b r n s) (v i) n=0 := by
  have he:completeStep v b r n s=(fun j=>(1/s)*(b j-projection v b r n j)) := by
    funext j;unfold completeStep;grind
  rw [he,dot_scale,projection_residual _ _ _ _ _ h hi];grind
theorem completion_unit (v : MatrixRef K) (b : Nat→K) (r n : Nat) (s : K) (hs:s≠0)
    (hn:normSq (fun j=>b j-projection v b r n j) n=s*s) :
    normSq (completeStep v b r n s) n=1 := by
  have he:completeStep v b r n s=(fun j=>(1/s)*(b j-projection v b r n j)) := by
    funext j;unfold completeStep;grind
  unfold normSq at *;rw [he,dot_scale,dot_symm _ (fun j=>(1/s)*(b j-projection v b r n j)),dot_scale,hn];grind
-- Standardization divides the centered column by its sample standard deviation.
def standardized [DecidableEq K] (x : Nat→K) (mean sd : K) : Nat→K :=
    fun i=>if sd=0 then 0 else (x i-mean)/sd
theorem standardize_constant [DecidableEq K] (x : Nat→K) (mean : K) (i : Nat) :
    standardized x mean 0 i=0 := by simp [standardized]
theorem standardize_sample_energy [DecidableEq K] (x : Nat→K) (mean sd : K) (m : Nat)
    (hs:sd≠0) (h:normSq (fun i=>x i-mean) m=(Nat.cast (m-1):K)*sd*sd) :
    normSq (standardized x mean sd) m=(Nat.cast (m-1):K) := by
  have he:standardized x mean sd=(fun i=>(1/sd)*(x i-mean)) := by
    funext i;unfold standardized;simp [hs];grind
  unfold normSq at *;rw [he,dot_scale,dot_symm _ (fun i=>(1/sd)*(x i-mean)),dot_scale,h];grind
-- Conditional best-approximation energy bound: the supplied capture weights
-- belong to [0,1], have sum ≤ k, and the energies straddle threshold t.
-- This is the finite spectral weight inequality, not a proof that an
-- arbitrary matrix competitor automatically supplies the required weights.
theorem total_le_rat (a b : Nat→Rat) (n : Nat) (h:∀ i<n,a i≤b i) : total a n≤total b n := by
  induction n with
  | zero=>simp [total]
  | succ n ih=>
    rw [total,total]
    have ha:=ih (fun i hi=>h i (by omega));have hb:=h n (by omega)
    exact Rat.le_trans (Rat.add_le_add_right.mpr ha) (Rat.add_le_add_left.mpr hb)
theorem total_prefix_mask (f : Nat→K) (r k : Nat) (hk:k≤r) :
    total (fun i=>if i<k then f i else 0) r=total f k := by
  induction r generalizing k with
  | zero=>
    have h:k=0:=by omega
    subst k;rfl
  | succ r ih=>
    by_cases h:k=r+1
    · subst k;apply total_congr;intro i hi;simp [hi]
    · have hr:k≤r:=by omega
      rw [total,ih k hr]
      have hn:¬r<k:=by omega
      simp [hn];grind
theorem weighted_capture_bound (energy weight : Nat→Rat) (r k : Nat) (t : Rat)
    (hk:k≤r) (ht:0≤t) (hw:total weight r≤(Nat.cast k:Rat))
    (h01:∀ i<r,0≤weight i ∧ weight i≤1)
    (he:∀ i<r,if i<k then t≤energy i else energy i≤t) :
    total (fun i=>energy i*weight i) r≤total energy k := by
  have hterm:∀ i<r,(energy i-t)*weight i≤if i<k then energy i-t else 0 := by
    intro i hi;have hwi:=h01 i hi;have hei:=he i hi
    by_cases h:i<k
    · simp [h] at hei ⊢
      have hp:0≤energy i-t:=by grind
      have hq:0≤1-weight i:=by grind
      have hh:=Rat.mul_nonneg hp hq
      grind
    · simp [h] at hei ⊢
      have hp:0≤t-energy i:=by grind
      have hh:=Rat.mul_nonneg hp hwi.1
      grind
  have hb:=total_le_rat _ _ r hterm
  rw [total_prefix_mask _ r k hk] at hb
  have hl:total (fun i=>(energy i-t)*weight i) r=
      total (fun i=>energy i*weight i) r-t*total weight r := by
    rw [←total_scale,←total_sub];apply total_congr;intro i _;grind
  have hr:total (fun i=>energy i-t) k=total energy k-(Nat.cast k:Rat)*t := by
    rw [total_sub,total_constant]
  rw [hl,hr] at hb
  have hh:=Rat.mul_nonneg ht (show 0≤(Nat.cast k:Rat)-total weight r from by grind)
  grind
-- Concrete wide 2x3 matrix, exact economy basis, rank-one tail.
def wideA : MatrixRef Rat := fun i j=>if i=j then (if i=0 then 3 else 2) else 0
def wideBasis : MatrixRef Rat := fun i j=>if i=j then 1 else 0
def wideSigma : Nat→Rat := fun i=>if i=0 then 3 else 2
theorem economy_example : economyCheck 2 3 2 wideA wideBasis wideBasis wideSigma=true := by
  simp [economyCheck,orthCheck,entriesCheck,wideA,wideBasis,wideSigma,svdEntries,synth,dotN,List.range_succ,total] <;> grind
theorem economy_example_tail : frobeniusSq (fun i j=>wideA i j-svdEntries wideBasis wideBasis wideSigma 1 i j) 2 3=4 := by
  rw [certified_tail 2 3 2 1 _ _ _ _ economy_example (by decide)]
  simp [total,wideSigma] <;> grind


-- A genuine ordered nonnegative spectrum checker over exact rationals,
-- not only an orthogonal signed diagonal factorization.
def orderedSpectrumCheck (p : Nat) (sigma : Nat→Rat) : Bool :=
  (List.range p).all (fun i=>decide (0≤sigma i) &&
    (List.range p).all (fun j=>decide (i≤j → sigma j≤sigma i)))
def economySpectralCheck (m n p : Nat) (a u v : MatrixRef Rat) (sigma : Nat→Rat) : Bool :=
  economyCheck m n p a u v sigma && orderedSpectrumCheck p sigma
theorem ordered_spectrum_sound (p : Nat) (sigma : Nat→Rat)
    (h:orderedSpectrumCheck p sigma=true) (i j : Nat) (hi:i<p) (hj:j<p) :
    0≤sigma i ∧ (i≤j→sigma j≤sigma i) := by
  unfold orderedSpectrumCheck at h;rw [List.all_eq_true] at h
  have hh:=h i (List.mem_range.mpr hi);simp only [Bool.and_eq_true] at hh
  have hh2:=hh.2;rw [List.all_eq_true] at hh2
  exact ⟨of_decide_eq_true hh.1,of_decide_eq_true (hh2 j (List.mem_range.mpr hj))⟩
theorem spectral_checker_sound (m n p : Nat) (a u v : MatrixRef Rat) (sigma : Nat→Rat)
    (h:economySpectralCheck m n p a u v sigma=true) :
    p=min m n ∧ orthonormal u p m ∧ orthonormal v p n ∧
    (∀ i<m,∀ j<n,a i j=svdEntries u v sigma p i j) ∧
    (∀ i<p,∀ j<p,0≤sigma i ∧ (i≤j→sigma j≤sigma i)) := by
  unfold economySpectralCheck at h;simp only [Bool.and_eq_true] at h
  have hc:=economy_checker_sound _ _ _ _ _ _ _ h.1
  exact ⟨hc.1,hc.2.1,hc.2.2.1,hc.2.2.2,fun i hi j hj=>ordered_spectrum_sound _ _ h.2 i j hi hj⟩
theorem spectral_example : economySpectralCheck 2 3 2 wideA wideBasis wideBasis wideSigma=true := by
  simp [economySpectralCheck,economy_example,orderedSpectrumCheck,wideSigma,List.range_succ] <;> grind
def candidatePairs : Nat→Nat
  | 0=>0
  | n+1=>candidatePairs n+n
theorem candidate_pair_count (n : Nat) : 2*candidatePairs n+n=n*n := by
  induction n with
  | zero=>decide
  | succ n ih=>simp only [candidatePairs,Nat.succ_mul,Nat.mul_succ,Nat.mul_add];omega
theorem candidate_sweep_cap (n sweeps : Nat) (hn:n≤16) (hs:sweeps≤64) :
    sweeps*candidatePairs n≤7680 := by
  have hp:=candidate_pair_count n
  have hpair:candidatePairs n≤120 := by
    by_cases h:n≤15
    · have hnn:n*n≤15*15 := Nat.mul_le_mul h h
      omega
    · have he:n=16:=by omega
      subst n;decide
  exact Nat.mul_le_mul hs hpair
theorem completion_cap (r p : Nat) (hr:r≤p) (hp:p≤16) : p-r≤16 ∧ r+(p-r)=p := by omega

end MathKit.SVD
