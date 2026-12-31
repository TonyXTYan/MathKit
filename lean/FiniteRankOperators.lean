import Std
namespace MathKit.FiniteRankOperators
open Lean.Grind

def sumN : Nat → (Nat→Rat) → Rat
 | 0,_=>0
 | n+1,f=>sumN n f+f n
theorem sumN_zero (f : Nat→Rat) : sumN 0 f=0 := rfl
theorem sumN_step (n : Nat) (f : Nat→Rat) : sumN (n+1) f=sumN n f+f n := rfl
theorem sumN_congr (n : Nat) (f g : Nat→Rat) (h : ∀ i, i<n → f i=g i) : sumN n f=sumN n g := by
 induction n with
 | zero=>rfl
 | succ n ih =>
   rw [sumN_step,sumN_step,ih (fun i hi=>h i (by omega)),h n (by omega)]
theorem sumN_add (n : Nat) (f g : Nat→Rat) :
 sumN n (fun i=>f i+g i)=sumN n f+sumN n g := by
 induction n with
 | zero=>simp [sumN];grind
 | succ n ih=>simp only [sumN_step,ih];grind
theorem sumN_scale (n : Nat) (c : Rat) (f : Nat→Rat) :
 sumN n (fun i=>c*f i)=c*sumN n f := by
 induction n with
 | zero=>simp [sumN]
 | succ n ih=>simp only [sumN_step,ih];grind
theorem sumN_neg (n : Nat) (f : Nat→Rat) :
 sumN n (fun i=>-f i)= -sumN n f := by
 induction n with
 | zero=>simp [sumN]
 | succ n ih=>simp only [sumN_step,ih];grind
theorem sumN_sub (n : Nat) (f g : Nat→Rat) :
 sumN n (fun i=>f i-g i)=sumN n f-sumN n g := by
 have he : sumN n (fun i=>f i-g i)=sumN n (fun i=>f i+ -g i) := by
   apply sumN_congr;intro i _;grind
 rw [he,sumN_add,sumN_neg];grind
theorem sumN_swap (m n : Nat) (f : Nat→Nat→Rat) :
 sumN m (fun i=>sumN n (f i))=sumN n (fun j=>sumN m (fun i=>f i j)) := by
 induction m with
 | zero=>
   simp only [sumN_zero];induction n with
   | zero=>rfl
   | succ n ih=>rw [sumN_step,ih];grind
 | succ m ih=>
   rw [sumN_step,ih]
   have he : sumN n (fun j=>sumN (m+1) (fun i=>f i j))=
     sumN n (fun j=>sumN m (fun i=>f i j)+f m j) := by
     apply sumN_congr;intro j _;rfl
   rw [he,sumN_add]
theorem sumN_le (n : Nat) (f g : Nat→Rat) (h : ∀ i, i<n → f i≤g i) :
 sumN n f≤sumN n g := by
 induction n with
 | zero=>simp [sumN]
 | succ n ih=>
   have h1:=ih (fun i hi=>h i (by omega))
   have h2:=h n (by omega)
   rw [sumN_step,sumN_step];grind

theorem square_nonneg (x : Rat) : 0≤x*x := by
 by_cases h : 0≤x
 · exact Rat.mul_nonneg h h
 · have hn : 0≤-x := by grind
   have hh := Rat.mul_nonneg hn hn
   grind

def weightedInner (n : Nat) (w f g : Nat→Rat) :=
 sumN n (fun i=>w i*f i*g i)
def action (n : Nat) (C : Nat→Nat→Rat) (f w : Nat→Rat) (i : Nat) :=
 sumN n (fun j=>C i j*f j*w j)
def transpose (C : Nat→Nat→Rat) (i j : Nat) := C j i

theorem action_linear (n : Nat) (C : Nat→Nat→Rat) (f g w : Nat→Rat) (i : Nat) :
 action n C (fun j=>f j+g j) w i=action n C f w i+action n C g w i := by
 unfold action
 have he : sumN n (fun j=>C i j*(f j+g j)*w j)=
   sumN n (fun j=>C i j*f j*w j+C i j*g j*w j) := by
   apply sumN_congr;intro j _;grind
 rw [he,sumN_add]

theorem action_kernel_linear (n : Nat) (C B : Nat→Nat→Rat) (f w : Nat→Rat) (i : Nat) :
 action n (fun i j=>C i j-B i j) f w i=action n C f w i-action n B f w i := by
 unfold action
 have he : sumN n (fun j=>(C i j-B i j)*f j*w j)=
   sumN n (fun j=>C i j*f j*w j-B i j*f j*w j) := by
   apply sumN_congr;intro j _;grind
 rw [he,sumN_sub]

theorem adjoint_pairing (n : Nat) (C : Nat→Nat→Rat) (f g w : Nat→Rat) :
 weightedInner n w g (action n C f w)=weightedInner n w (action n (transpose C) g w) f := by
 unfold weightedInner
 have hleft : sumN n (fun i=>w i*g i*action n C f w i)=
   sumN n (fun i=>sumN n (fun j=>w i*g i*C i j*f j*w j)) := by
   apply sumN_congr;intro i _
   unfold action
   rw [←sumN_scale]
   apply sumN_congr;intro j _;grind
 have hright : sumN n (fun j=>w j*action n (transpose C) g w j*f j)=
   sumN n (fun j=>sumN n (fun i=>w i*g i*C i j*f j*w j)) := by
   apply sumN_congr;intro j _
   unfold action transpose
   calc
    w j*sumN n (fun i=>C i j*g i*w i)*f j=
      (w j*f j)*sumN n (fun i=>C i j*g i*w i) := by grind
    _=sumN n (fun i=>(w j*f j)*(C i j*g i*w i)) := by rw [sumN_scale]
    _=sumN n (fun i=>w i*g i*C i j*f j*w j) := by
       apply sumN_congr;intro i _;grind
 rw [hleft,hright,sumN_swap]

theorem transpose_involutive (C : Nat→Nat→Rat) (i j : Nat) : transpose (transpose C) i j=C i j := rfl
theorem selfAdjoint_coeff (C : Nat→Nat→Rat) :
 (∀ i j, C i j=transpose C i j) ↔ (∀ i j, C i j=C j i) := by rfl

def retain (m : Nat) (C : Nat→Nat→Rat) (i j : Nat) :=
 if i<m ∧ j<m then C i j else 0
def residual (m : Nat) (C : Nat→Nat→Rat) (i j : Nat) := C i j-retain m C i j

theorem retain_idempotent (m : Nat) (C : Nat→Nat→Rat) (i j : Nat) :
 retain m (retain m C) i j=retain m C i j := by unfold retain;split <;> simp_all
theorem retain_transpose (m : Nat) (C : Nat→Nat→Rat) (i j : Nat) :
 retain m (transpose C) i j=transpose (retain m C) i j := by
 unfold retain transpose;by_cases h : i<m ∧ j<m <;> simp_all [And.comm]
theorem split_coefficient (m : Nat) (C : Nat→Nat→Rat) (i j : Nat) :
 C i j=retain m C i j+residual m C i j := by unfold residual;grind
theorem squared_split (m : Nat) (C : Nat→Nat→Rat) (i j : Nat) :
 C i j*C i j=retain m C i j*retain m C i j+residual m C i j*residual m C i j := by
 unfold residual retain;split <;> grind

def hsSquared (n : Nat) (w : Nat→Rat) (C : Nat→Nat→Rat) :=
 sumN n (fun i=>sumN n (fun j=>w i*w j*C i j*C i j))

theorem hs_split (n m : Nat) (w : Nat→Rat) (C : Nat→Nat→Rat) :
 hsSquared n w C=hsSquared n w (retain m C)+hsSquared n w (residual m C) := by
 unfold hsSquared
 rw [←sumN_add]
 apply sumN_congr;intro i _
 rw [←sumN_add];apply sumN_congr;intro j _
 have h:=squared_split m C i j
 grind

theorem residual_square_decreases (m k : Nat) (C : Nat→Nat→Rat) (i j : Nat) (h : m≤k) :
 residual k C i j*residual k C i j≤residual m C i j*residual m C i j := by
 unfold residual retain
 by_cases hm : i<m ∧ j<m
 · have hk : i<k ∧ j<k := by omega
   simp [hm,hk]
 · by_cases hk : i<k ∧ j<k
   · simp [hm,hk];have hs:=square_nonneg (C i j);grind
   · simp [hm,hk]
theorem hs_monotone (n m k : Nat) (w : Nat→Rat) (C : Nat→Nat→Rat) (h : m≤k) (hw : ∀ i,0≤w i) :
 hsSquared n w (residual k C)≤hsSquared n w (residual m C) := by
 unfold hsSquared;apply sumN_le;intro i _
 apply sumN_le;intro j _
 have hsq:=residual_square_decreases m k C i j h
 have hp:=Rat.mul_nonneg (hw i) (hw j)
 have hb:=Rat.mul_le_mul_of_nonneg_left hsq hp
 grind

theorem residual_full (n : Nat) (C : Nat→Nat→Rat) (i j : Nat) (hi : i<n) (hj : j<n) :
 residual n C i j=0 := by simp [residual,retain,hi,hj];grind

structure Entry where
 w : Rat
 c : Rat
 f : Rat

structure Stats where
 a : Rat
 b : Rat
 d : Rat

def stats : List Entry→Stats
 | []=>⟨0,0,0⟩
 | t::l=>let s:=stats l;⟨s.a+t.w*t.c*t.c,s.b+t.w*t.f*t.f,s.d+t.w*t.c*t.f⟩
def crossRow (t : Entry) : List Entry→Rat
 | []=>0
 | u::l=>t.w*u.w*(t.c*u.f-u.c*t.f)^2+crossRow t l
def pairSquares : List Entry→Rat
 | []=>0
 | t::l=>crossRow t l+pairSquares l

theorem cross_formula (t : Entry) (l : List Entry) :
 crossRow t l=t.w*(t.c*t.c*(stats l).b+t.f*t.f*(stats l).a-2*t.c*t.f*(stats l).d) := by
 induction l with
 | nil=>simp [crossRow,stats];grind
 | cons u l ih=>simp only [crossRow,stats,ih];grind

theorem row_slack_identity (l : List Entry) :
 (stats l).a*(stats l).b-(stats l).d*(stats l).d=pairSquares l := by
 induction l with
 | nil=>simp [stats,pairSquares];grind
 | cons t l ih=>
   simp only [stats,pairSquares,cross_formula]
   grind

theorem cross_nonnegative (t : Entry) (l : List Entry) (ht : 0≤t.w) (hl : ∀ u∈l,0≤u.w) :
 0≤crossRow t l := by
 induction l with
 | nil=>simp [crossRow]
 | cons u l ih=>
   have hu:=hl u (by simp)
   have hp:=Rat.mul_nonneg ht hu
   have hsq:=square_nonneg (t.c*u.f-u.c*t.f)
   have hterm:=Rat.mul_nonneg hp hsq
   have hi:=ih (fun v hv=>hl v (by simp [hv]))
   simp [crossRow];grind

theorem pair_nonnegative (l : List Entry) (h : ∀ t∈l,0≤t.w) : 0≤pairSquares l := by
 induction l with
 | nil=>simp [pairSquares]
 | cons t l ih=>
   have ht:=h t (by simp)
   have hl : ∀ u∈l,0≤u.w := fun u hu=>h u (by simp [hu])
   have hc:=cross_nonnegative t l ht hl
   have hp:=ih hl
   simp [pairSquares];grind

theorem weighted_cauchy (l : List Entry) (h : ∀ t∈l,0≤t.w) :
 (stats l).d*(stats l).d≤(stats l).a*(stats l).b := by
 have h1:=row_slack_identity l
 have h2:=pair_nonnegative l h
 grind

structure KernelRow where
 w : Rat
 entries : List Entry

def rowSums : List KernelRow → Rat × Rat × Rat
 | [] => (0,0,0)
 | r::l=>let (a,b,c):=rowSums l;let s:=stats r.entries;(a+r.w*s.a,b+r.w*s.d*s.d,c+r.w*pairSquares r.entries)

theorem total_slack (rows : List KernelRow) (nf : Rat)
 (h : ∀ r∈rows, (stats r.entries).b=nf) :
 (rowSums rows).1*nf-(rowSums rows).2.1=(rowSums rows).2.2 := by
 induction rows with
 | nil=>simp [rowSums];grind
 | cons r l ih=>
   have hrow:=h r (by simp)
   have hl:=ih (fun t ht=>h t (by simp [ht]))
   have hc:=row_slack_identity r.entries
   simp [rowSums];grind

theorem total_slack_nonnegative (rows : List KernelRow)
 (hw : ∀ r∈rows,0≤r.w ∧ ∀ t∈r.entries,0≤t.w) :
 0≤(rowSums rows).2.2 := by
 induction rows with
 | nil=>simp [rowSums]
 | cons r l ih=>
   have hr:=hw r (by simp)
   have hp:=pair_nonnegative r.entries hr.2
   have hm:=Rat.mul_nonneg hr.1 hp
   have hl:=ih (fun t ht=>hw t (by simp [ht]))
   simp [rowSums];grind

theorem total_bound (rows : List KernelRow) (nf : Rat)
 (h : ∀ r∈rows, (stats r.entries).b=nf)
 (hw : ∀ r∈rows,0≤r.w ∧ ∀ t∈r.entries,0≤t.w) :
 (rowSums rows).2.1≤(rowSums rows).1*nf := by
 have hs:=total_slack rows nf h
 have hn:=total_slack_nonnegative rows hw
 grind

def entryList : Nat → (Nat→Rat) → (Nat→Rat) → (Nat→Rat) → List Entry
 | 0,_,_,_=>[]
 | n+1,c,f,w=>⟨w n,c n,f n⟩::entryList n c f w

theorem stats_bridge (n : Nat) (c f w : Nat→Rat) :
 (stats (entryList n c f w)).a=weightedInner n w c c ∧
 (stats (entryList n c f w)).b=weightedInner n w f f ∧
 (stats (entryList n c f w)).d=weightedInner n w c f := by
 induction n with
 | zero=>simp [entryList,stats,weightedInner,sumN]
 | succ n ih=>
   simp only [entryList,stats,weightedInner,sumN_step] at *
   grind

theorem row_action_bridge (n : Nat) (C : Nat→Nat→Rat) (f w : Nat→Rat) (i : Nat) :
 (stats (entryList n (C i) f w)).d=action n C f w i := by
 rw [(stats_bridge n (C i) f w).2.2]
 unfold weightedInner action;apply sumN_congr;intro j _;grind

theorem action_decomposition (n m : Nat) (C : Nat→Nat→Rat) (f w : Nat→Rat) (i : Nat) :
 action n C f w i=action n (retain m C) f w i+action n (residual m C) f w i := by
 unfold residual
 rw [action_kernel_linear]
 grind

def tick (i : Nat) : Nat := 45045/(2*i+1)
def tickCheck (i : Nat) : Bool := decide ((tick i:Rat)/45045=1/(2*(i:Rat)+1))
theorem tick_check_correct (i : Nat) :
 tickCheck i=true ↔ (tick i:Rat)/45045=1/(2*(i:Rat)+1) := by simp [tickCheck]
theorem all_bounded_ticks : (List.range 8).all tickCheck=true := by decide +kernel
def pairCount (n : Nat) := n*(n-1)/2
theorem bounded_pair_count : pairCount 8=28 := rfl

end MathKit.FiniteRankOperators
